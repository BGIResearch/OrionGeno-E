"""Add descriptive tissue expression profiles to an existing annotation."""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import math
import os
import shlex
import shutil
import subprocess
import tempfile
from dataclasses import asdict
from pathlib import Path

from . import __version__
from .evidence_tools.bam_preflight import (
    compare_reference_dictionaries, parse_sam_header, read_fasta_dictionary,
)
from .tissue_profiles import (
    expression_tables, long_read_support, prepare_reference, read_gene_abundance, write_tsv,
)
from .tissue_samples import read_sample_sheet

LOG = logging.getLogger(__name__)
RULE_VERSION = "oriongeno-tissue-v1"
SAMPLE_COLUMNS = ["gene_id", "library_id", "tissue", "assay", "TPM", "quant_status"]
TISSUE_COLUMNS = ["gene_id", "tissue", "assay", "mean_TPM", "median_TPM", "sd_TPM",
                  "n_libraries", "n_quantified_libraries", "n_detected_libraries", "expression_label",
                  "fold_vs_max_other", "fold_is_lower_bound", "reference_status"]
SUMMARY_COLUMNS = ["gene_id", "assay", "specificity_class", "enriched_tissue", "tau", "tau_transform",
                   "fold_vs_second", "fold_is_lower_bound", "n_tissues_tested", "tissues_tested",
                   "n_tissues_evaluable", "evidence_level", "summary"]
SUPPORT_COLUMNS = ["gene_id", "library_id", "tissue", "data_type", "exact_intron_chain_records",
                   "single_exon_overlap_records", "support_definition"]


def file_identity(path, *, hash_content=False):
    path = Path(path).resolve()
    info = path.stat()
    result = {"path": str(path), "size": info.st_size, "mtime_ns": info.st_mtime_ns}
    if hash_content:
        digest = hashlib.sha256()
        with path.open("rb") as handle:
            for block in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(block)
        result["sha256"] = digest.hexdigest()
    return result


def write_json(path, value):
    path = Path(path)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(temporary, path)


class ToolRunner:
    def __init__(self, work, tools):
        self.work, self.tools = work, tools
        self.versions = {}
        for name, executable in tools.items():
            if shutil.which(executable) is None:
                raise ValueError(f"Required tool is unavailable: {executable} ({name})")
            check = subprocess.run([executable, "--version"], capture_output=True, text=True, errors="replace")
            version = (check.stdout or check.stderr).strip()
            if check.returncode or not version:
                raise ValueError(f"Cannot identify tool version: {executable}")
            self.versions[name] = version.splitlines()[0]

    def stage(self, name, commands, inputs, outputs):
        checkpoint = self.work / f"{name}.done.json"
        log = self.work / f"{name}.log"
        used = {command[0] for command in commands}
        versions = {name: self.versions[name] for name, executable in self.tools.items() if executable in used}
        signature = {"commands": commands, "inputs": [file_identity(p) for p in inputs], "versions": versions}
        if checkpoint.exists():
            saved = json.loads(checkpoint.read_text(encoding="utf-8"))
            if (saved.get("signature") == signature and all(Path(p).exists() for p in outputs)
                    and saved.get("outputs") == [file_identity(p) for p in outputs]):
                LOG.info("Reusing %s", name)
                return
        checkpoint.unlink(missing_ok=True)
        LOG.info("Running %s", name)
        with log.open("w", encoding="utf-8") as handle:
            handle.write("\n".join(shlex.join(command) for command in commands) + "\n")
            handle.flush()
            if len(commands) == 1:
                result = subprocess.run(commands[0], stdout=handle, stderr=handle)
                codes = [result.returncode]
            else:
                first = subprocess.Popen(commands[0], stdout=subprocess.PIPE, stderr=handle)
                try:
                    result = subprocess.run(commands[1], stdin=first.stdout, stdout=handle, stderr=handle)
                    first.stdout.close()
                    codes = [first.wait(), result.returncode]
                finally:
                    if first.poll() is None:
                        first.kill()
                        first.wait()
                    if first.stdout:
                        first.stdout.close()
        if any(codes) or any(not Path(p).is_file() or not Path(p).stat().st_size for p in outputs):
            raise RuntimeError(f"Stage {name} failed (exit codes {codes}); see {log}")
        write_json(checkpoint, {"signature": signature, "outputs": [file_identity(p) for p in outputs]})


def validate_alignment(bam, lengths, samtools):
    checked = subprocess.run([samtools, "quickcheck", "-v", str(bam)], capture_output=True, text=True)
    if checked.returncode:
        raise ValueError(f"Invalid BAM {bam}: {checked.stderr or checked.stdout}")
    header = subprocess.run([samtools, "view", "-H", str(bam)], capture_output=True, text=True, check=True)
    dictionary, order = parse_sam_header(header.stdout.splitlines())
    compare_reference_dictionaries(dictionary, lengths, require_complete_dictionary=True)
    return order


def sam_records(bam, samtools, log):
    with open(log, "w", encoding="utf-8") as errors:
        process = subprocess.Popen([samtools, "view", str(bam)], stdout=subprocess.PIPE, stderr=errors, text=True)
        try:
            yield from process.stdout
            if process.wait():
                raise RuntimeError(f"Cannot read long-read BAM {bam}; see {log}")
        finally:
            process.stdout.close()
            if process.poll() is None:
                process.kill()
                process.wait()


def build_parser():
    parser = argparse.ArgumentParser(
        prog="oriongeno tissue-annotate",
        description="Annotate every reference gene with descriptive tissue TPM, log1p Tau and enrichment.",
    )
    parser.add_argument("--annotation", required=True, help="Final GFF3/GTF for this assembly; explicit exons are required.")
    parser.add_argument("--genome", required=True, help="Uncompressed assembly FASTA.")
    parser.add_argument("--samples", required=True, help="TSV: sample_path, tissue; optional data_type, library_id, strandedness.")
    parser.add_argument("--output-dir", required=True, help="Dedicated results/cache directory; inputs are never modified.")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--hisat2-index", help="Existing HISAT2 prefix, otherwise build a reusable index in output-dir.")
    parser.add_argument("--max-intron", type=int, help="Default: at least 500 kb and enough for the longest reference intron.")
    parser.add_argument("--strandedness", choices=["unstranded", "forward", "reverse"], default="unstranded",
                        help="Default short-read protocol; a sample-sheet strandedness column can override it.")
    parser.add_argument("--long-read-preset", choices=["splice", "splice:hq"], default="splice:hq",
                        help="Minimap2: splice:hq for accurate cDNA; splice for noisy long reads.")
    parser.add_argument("--detection-tpm", type=float, default=1.0)
    parser.add_argument("--low-tpm", type=float, default=5.0)
    parser.add_argument("--enrichment-fold", type=float, default=4.0)
    parser.add_argument("--dry-run", action="store_true", help="Validate sample files/pairing and print the plan; do not run tools.")
    for name in ["samtools", "stringtie", "hisat2", "hisat2-build", "minimap2"]:
        parser.add_argument("--" + name, default=name, help=f"{name} executable.")
    return parser


def run(args):
    if args.threads < 1 or (args.max_intron is not None and args.max_intron < 1):
        raise ValueError("Threads and maximum intron length must be positive.")
    thresholds = (args.detection_tpm, args.low_tpm, args.enrichment_fold)
    if (not all(math.isfinite(v) for v in thresholds) or not 0 < thresholds[0] <= thresholds[1]
            or thresholds[2] <= 1):
        raise ValueError("Require finite thresholds: 0 < detection TPM <= low TPM and enrichment fold > 1.")
    annotation, genome, sheet = (Path(value).expanduser().resolve() for value in (args.annotation, args.genome, args.samples))
    for path in (annotation, genome, sheet):
        if not path.is_file() or not path.stat().st_size:
            raise ValueError(f"Missing or empty input: {path}")
    if genome.suffix.lower() == ".gz":
        raise ValueError("Provide an uncompressed genome FASTA; compressed reads are supported.")
    libraries = read_sample_sheet(sheet, args.strandedness)
    plan = {"annotation": str(annotation), "genome": str(genome), "libraries": [asdict(lib) for lib in libraries],
            "quantification": "StringTie on a fixed annotation; assays kept separate",
            "isoform_policy": "structure_only", "biological_replicates": "not_inferred"}
    if args.dry_run:
        return plan
    out = Path(args.output_dir).expanduser().resolve()
    inputs = [annotation, genome, sheet, *(Path(p) for lib in libraries for p in lib.paths + lib.mates)]
    if any(path.is_relative_to(out) for path in inputs):
        raise ValueError("Keep input files outside the dedicated output directory.")
    marker = out / ".oriongeno-tissue"
    if out.exists() and any(out.iterdir()) and not marker.is_file():
        raise ValueError(f"Output directory must be empty or an existing tissue-annotate run: {out}")
    out.mkdir(parents=True, exist_ok=True)
    marker.write_text(RULE_VERSION + "\n", encoding="utf-8")
    work = out / "work"
    work.mkdir(exist_ok=True)
    tools = {"samtools": args.samtools}
    if any(lib.data_type != "isoform" for lib in libraries):
        tools["stringtie"] = args.stringtie
    need_short_mapping = any(lib.data_type == "short" and lib.layout != "bam" for lib in libraries)
    if need_short_mapping:
        tools["hisat2"] = args.hisat2
        if not args.hisat2_index:
            tools["hisat2-build"] = args.hisat2_build
    if any(lib.data_type != "short" and lib.layout != "bam" for lib in libraries):
        tools["minimap2"] = args.minimap2
    runner = ToolRunner(work, tools)
    genome_identity = file_identity(genome)
    dictionary_path = work / "genome.dictionary.json"
    cached = json.loads(dictionary_path.read_text()) if dictionary_path.exists() else {}
    if cached.get("genome") == genome_identity:
        lengths = cached["lengths"]
    else:
        lengths = read_fasta_dictionary(genome)
        write_json(dictionary_path, {"genome": genome_identity, "lengths": lengths})
    reference = work / "reference.gtf"
    genes, chains, single_exons, longest = prepare_reference(annotation, reference, lengths)
    max_intron = args.max_intron or max(500000, longest + 1)
    if max_intron < longest:
        raise ValueError(f"--max-intron {max_intron} is shorter than reference intron {longest}.")
    index_files, index = [], None
    if need_short_mapping:
        index = str(Path(args.hisat2_index).expanduser().resolve()) if args.hisat2_index else str(work / "hisat2_index")
        ext = "ht2l" if genome.stat().st_size >= 2**32 else "ht2"
        if args.hisat2_index:
            valid_sets = [[Path(f"{index}.{number}.{kind}") for number in range(1, 9)] for kind in ("ht2", "ht2l")]
            valid_sets = [items for items in valid_sets if all(p.is_file() and p.stat().st_size for p in items)]
            if len(valid_sets) != 1:
                raise ValueError(f"Expected one complete eight-file HISAT2 index: {index}")
            index_files = valid_sets[0]
        else:
            index_files = [Path(f"{index}.{number}.{ext}") for number in range(1, 9)]
            command = [args.hisat2_build, "-p", str(args.threads)]
            if ext == "ht2l":
                command.append("--large-index")
            runner.stage("hisat2_index", [command + [str(genome), index]], [genome], index_files)
    abundances, support_rows = {}, []
    for library in libraries:
        key = library.library_id
        bam = work / f"{key}.sorted.bam"
        sources = [*library.paths, *library.mates]
        if library.layout == "bam":
            orders = [validate_alignment(path, lengths, args.samtools) for path in library.paths]
            if len(library.paths) == 1 and orders == ["coordinate"]:
                bam = Path(library.paths[0])
            elif len(library.paths) == 1:
                runner.stage(key + ".sort", [[args.samtools, "sort", "-@", str(args.threads - 1), "-o", str(bam), *library.paths]], sources, [bam])
            else:
                if any(order != "coordinate" for order in orders):
                    raise ValueError(f"Multiple BAM lanes must be coordinate sorted: {key}")
                runner.stage(key + ".merge", [[args.samtools, "merge", "-f", "-@", str(args.threads - 1), str(bam), *library.paths]], sources, [bam])
        else:
            if library.data_type == "short":
                command = [args.hisat2, "--dta", "-p", str(max(1, args.threads - 1)), "--max-intronlen", str(max_intron), "-x", index]
                if library.strandedness != "unstranded":
                    strand = "RF" if library.strandedness == "reverse" else "FR"
                    command += ["--rna-strandness", strand if library.layout == "paired" else strand[0]]
                command += (["-1", ",".join(library.paths), "-2", ",".join(library.mates)] if library.mates else ["-U", ",".join(library.paths)])
            else:
                command = [args.minimap2, "-ax", args.long_read_preset, "--secondary=no", "-G", str(max_intron),
                           "-t", str(max(1, args.threads - 1)), str(genome), *library.paths]
            sort = [args.samtools, "sort", "-@", "0", "-o", str(bam), "-"]
            runner.stage(key + ".align", [command, sort], [genome, *sources, *index_files] if library.data_type == "short" else [genome, *sources], [bam])
            validate_alignment(bam, lengths, args.samtools)
        if library.data_type != "isoform":
            gtf, abundance = work / f"{key}.quant.gtf", work / f"{key}.genes.tsv"
            command = [args.stringtie, str(bam), "-e", "-G", str(reference), "-p", str(args.threads),
                       "-A", str(abundance), "-o", str(gtf)]
            if library.data_type == "long":
                command.append("-L")
            elif library.strandedness != "unstranded":
                command.append("--rf" if library.strandedness == "reverse" else "--fr")
            runner.stage(key + ".quant", [command], [reference, bam], [gtf, abundance])
            abundances[key] = read_gene_abundance(abundance, genes)
            if not any(value is not None and value > 0 for value in abundances[key].values()):
                raise ValueError(f"No quantifiable reference expression in {key}; check reads, mapping and annotation before assigning absence labels.")
        if library.data_type != "short":
            support = long_read_support(sam_records(bam, args.samtools, work / f"{key}.support.log"), chains, single_exons)
            for gid in sorted(genes):
                support_rows.append({"gene_id": gid, "library_id": key, "tissue": library.tissue,
                                     "data_type": library.data_type,
                                     **support.get(gid, {"exact_intron_chain_records": 0, "single_exon_overlap_records": 0}),
                                     "support_definition": "primary_MAPQ20_strand_known;ends_not_validated;not_expression"})
    sample_rows, tissue_rows, summary_rows = expression_tables(
        genes, libraries, abundances, detection_tpm=args.detection_tpm,
        low_tpm=args.low_tpm, enrichment_fold=args.enrichment_fold,
    )
    manifest = {"status": "complete", "oriongeno_version": __version__, "rule_version": RULE_VERSION,
                "annotation": file_identity(annotation, hash_content=True), "samples": file_identity(sheet, hash_content=True),
                "genome": genome_identity, "read_inputs": [file_identity(p) for lib in libraries for p in lib.paths + lib.mates],
                "tools": runner.versions, "plan": plan, "parameters": vars(args), "resolved_max_intron": max_intron,
                "gene_count": len(genes), "library_count": len(libraries),
                "expression_scale": "StringTie TPM; not HPA nTPM; no cross-assay pooling",
                "tau_transform": "log1p(mean_TPM)", "biological_replicates": "not_inferred",
                "limitations": ["descriptive labels within sampled tissues; no differential-expression significance test",
                                "library identity must be explicit to combine technical lanes",
                                "file-size/mtime identities cache large inputs; annotation and sample-sheet use SHA256"]}
    with tempfile.TemporaryDirectory(prefix=".publish-", dir=out) as temporary:
        stage = Path(temporary)
        for filename, rows, columns in [
            ("gene_sample_expression.tsv", sample_rows, SAMPLE_COLUMNS),
            ("gene_tissue_expression.tsv", tissue_rows, TISSUE_COLUMNS),
            ("gene_tissue_summary.tsv", summary_rows, SUMMARY_COLUMNS),
            ("gene_long_read_support.tsv", support_rows, SUPPORT_COLUMNS),
        ]:
            write_tsv(stage / filename, rows, columns)
        resolved_rows = [{**asdict(lib), "paths": ";".join(lib.paths), "mates": ";".join(lib.mates)} for lib in libraries]
        write_tsv(stage / "samples.resolved.tsv", resolved_rows, ["library_id", "tissue", "data_type", "layout", "paths", "mates", "strandedness"])
        manifest["outputs"] = {path.name: file_identity(path, hash_content=True)["sha256"] for path in stage.iterdir()}
        (out / "tissue_annotation.manifest.json").unlink(missing_ok=True)
        for path in stage.iterdir():
            os.replace(path, out / path.name)
        write_json(out / "tissue_annotation.manifest.json", manifest)
    return {"output_dir": str(out), "genes": len(genes), "libraries": len(libraries), "status": "complete"}


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        result = run(args)
    except (ValueError, OSError, RuntimeError, subprocess.SubprocessError) as exc:
        parser.exit(2, f"tissue-annotate: {exc}\n")
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
