"""Exercise the RNA-list tissue stage with real existing alignment rules."""

import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

from test_tissue_integration import fixture_inputs, read_table


ROOT = Path(__file__).resolve().parents[1]
TOOLS = ("hisat2", "hisat2-build", "samtools", "stringtie")


@pytest.mark.skipif(sys.platform == "win32" or any(shutil.which(t) is None for t in TOOLS),
                    reason="requires Linux workflow and RNA tools")
def test_inline_tissues_quantify_once_and_reuse_alignments_when_renamed(tmp_path):
    pytest.importorskip("snakemake")
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    genome, annotation, sheet, _transcripts = fixture_inputs(inputs)
    records = list(csv.DictReader(sheet.open(), delimiter="\t"))
    manifest = inputs / "rnaseq.list"
    libraries = [(inputs / records[i]["sample_path"], inputs / records[i + 1]["sample_path"], records[i]["tissue"])
                 for i in range(0, len(records), 2)]

    def write_manifest(brain="brain"):
        manifest.write_text("".join(f"{r1} {r2} fastq {brain if tissue == 'brain' else tissue}\n"
                                    for r1, r2, tissue in libraries))
    write_manifest()
    proteins = inputs / "proteins.fa"
    proteins.write_text(">protein\n" + "M" * 100 + "\n")
    run = tmp_path / "run"
    run.mkdir()
    config = dict(base_dir=str(run), genome=str(genome), enable_oriongeno_prediction=False,
                  oriongeno_gff=str(annotation), evidence_merge={"mode": "Original"},
                  oriongeno_splice_qc={"enabled": False},
                  external_evidence=dict(rnaseq_list=str(manifest), proteins=str(proteins),
                                         max_intron=1000, tool_threads={"stringtie": 1}))
    configfile = run / "config.json"
    configfile.write_text(json.dumps(config))
    target = str(annotation) + ".tissue/tissue_annotation.manifest.json"
    command = [sys.executable, "-m", "snakemake", "-s", str(ROOT / "workflow/Snakefile"),
               "--configfile", str(configfile), "--cores", "2"]

    def execute(*args):
        result = subprocess.run([*command, *args], cwd=run, capture_output=True, text=True, timeout=180)
        assert result.returncode == 0, result.stdout + result.stderr
        return result.stdout + result.stderr

    # The normal default target includes tissue outputs for the merged annotation.
    plan = execute("-n")
    assert "oriongeno_tissue_annotation" in plan
    assert "oriongeno_evidence.merged.gff.tissue/tissue_annotation.manifest.json" in plan
    assert "oriongeno_evidence.merged.global.gff" in plan
    assert "global_oriongeno_evidence_rnaseq" not in plan
    execute(target)
    output = Path(str(annotation) + ".tissue")
    resolved = read_table(output / "samples.resolved.tsv")
    assert len(resolved) == 4
    assert {row["layout"] for row in resolved} == {"bam"}
    assert {row["tissue"] for row in resolved} == {"brain", "liver", "heart"}
    assert not list((output / "work").glob("*.sorted.bam"))
    assert not list((output / "work").glob("*.align.log"))
    summary = {row["gene_id"]: row for row in read_table(output / "gene_tissue_summary.tsv")}
    assert summary["G1"]["enriched_tissue"] == "brain"
    assert summary["G5"]["specificity_class"] == "not_evaluable"
    bams = [Path(row["paths"]) for row in resolved]
    cached = [*bams, *(output / "work").glob("*.genes.tsv")]
    stamps = {p: p.stat().st_mtime_ns for p in cached}
    assert "Nothing to be done" in execute(target)
    write_manifest("cortex")
    execute(target)
    assert all(p.stat().st_mtime_ns == stamp for p, stamp in stamps.items())
    assert {row["tissue"] for row in read_table(output / "samples.resolved.tsv")} == {"cortex", "liver", "heart"}
    summary = {row["gene_id"]: row for row in read_table(output / "gene_tissue_summary.tsv")}
    assert summary["G1"]["enriched_tissue"] == "cortex"


@pytest.mark.skipif(sys.platform == "win32" or not shutil.which("gffcompare"),
                    reason="requires Linux workflow and gffcompare")
def test_labelled_merge_filters_one_assembly_panel_twice(tmp_path):
    pytest.importorskip("snakemake")
    work = tmp_path / "work/evidence"
    work.mkdir(parents=True)
    (work / "transcripts_assemble.success").touch()
    for name in ("genome.fa", "proteins.fa", "prediction.gff"):
        (tmp_path / name).touch()
    manifest = tmp_path / "rnaseq.list"
    manifest.write_text("reads1.fq fastq brain\n" + "".join(
        f"reads{i}.fq fastq\n" for i in range(2, 12)
    ))
    config = dict(base_dir=str(tmp_path), runner=sys.executable, genome="genome.fa",
                  enable_oriongeno_prediction=False, oriongeno_gff="prediction.gff",
                  external_evidence=dict(rnaseq_list="rnaseq.list", proteins="proteins.fa"))
    (tmp_path / "config.json").write_text(json.dumps(config))

    def transcript(start, tpm):
        attrs = f'gene_id "g{start}"; transcript_id "t{start}";'
        return (f'chr1\tRNA\ttranscript\t{start}\t{start+499}\t.\t+\t.\t{attrs} TPM "{tpm}";\n'
                f'chr1\tRNA\texon\t{start}\t{start+149}\t.\t+\t.\t{attrs}\n'
                f'chr1\tRNA\texon\t{start+350}\t{start+499}\t.\t+\t.\t{attrs}\n')

    for i in range(1, 12):
        content = transcript(100, 1)
        if i == 1:
            content += transcript(1100, 5) + transcript(2100, 100)
        if i == 2:
            content += transcript(3100, 5)
        (work / f"tissue{i}.bam.sorted.bam.gtf").write_text(content)

    rule = "oriongeno_evidence_transcript_merge"
    result = subprocess.run(
        [sys.executable, "-m", "snakemake", "-s", str(ROOT / "workflow/Snakefile"),
         "--configfile", "config.json", "--cores", "1", "--allowed-rules", rule, "--", rule],
        cwd=tmp_path, env=dict(os.environ, PYTHONPATH=os.pathsep.join((str(ROOT), os.getenv("PYTHONPATH", "")))),
        capture_output=True, text=True, timeout=90,
    )
    assert result.returncode == 0, result.stdout + result.stderr

    def starts(path):
        return {int(line.split("\t")[3]) for line in path.read_text().splitlines() if "\ttranscript\t" in line}

    assert starts(work / "genome.fa.merged.gtf") == {100, 1100, 2100}
    assert starts(work / "global/genome.fa.merged.gtf") == {100, 2100}
    for directory, expected in [(work, {100, 1100, 2100}), (work / "global", {100, 2100})]:
        labels, *records = (directory / "genome.fa.merged.gtf.tissue.tsv").read_text().splitlines()
        assert json.loads(labels) == ["brain"] + [""] * 10
        assert {int(line.split("\t")[2].split(",")[0]) for line in records} == expected
        assert all(line.endswith("\t1") for line in records)
