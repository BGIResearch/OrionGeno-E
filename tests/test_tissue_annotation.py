"""Tissue input contracts, numerical evidence, and reference identity safeguards."""

import csv
import hashlib
import json
import math
import subprocess
import sys

import pytest

from oriongeno.tissue_annotation import ToolRunner, build_parser, run
from oriongeno.tissue_profiles import (
    expression_tables, long_read_support, prepare_reference, read_gene_abundance, tissue_metrics,
)
from oriongeno.tissue_samples import TissueLibrary, read_sample_sheet


def sheet(tmp_path, rows, extra=()):
    path = tmp_path / "samples.tsv"
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample_path", "tissue", *extra])
        writer.writerows(rows)
    for row in rows:
        source = tmp_path / row[0]
        source.parent.mkdir(exist_ok=True, parents=True)
        source.write_text("@read\nACGT\n+\nIIII\n")
    return path


def test_eight_fastqs_are_four_libraries_not_eight_samples(tmp_path):
    rows = [(f"{name}_R{side}.fastq.gz", tissue) for name, tissue in
            [("brain_1", "brain"), ("brain_2", "brain"), ("liver_1", "liver"), ("heart_1", "heart")]
            for side in (2, 1)]
    path = sheet(tmp_path, rows)
    libraries = read_sample_sheet(path)
    assert len(libraries) == 4
    assert sorted(lib.tissue for lib in libraries) == ["brain", "brain", "heart", "liver"]
    assert all(lib.layout == "paired" and "_R1" in lib.paths[0] and "_R2" in lib.mates[0] for lib in libraries)
    ids = {lib.library_id for lib in libraries}
    sheet(tmp_path, list(reversed(rows)))
    assert {lib.library_id for lib in read_sample_sheet(path)} == ids


@pytest.mark.parametrize("rows,error", [
    ([("a_R1.fq", "brain")], "Missing"),
    ([("a_R1.fq", "brain"), ("a_R2.fq", "liver")], "conflict"),
    ([("a_R1.fq", "brain"), ("a_R1.fq", "brain")], "Duplicate"),
    ([("a_R1.fq", "brain"), ("a_R2.fq", "brain"), ("a_1.fq", "brain")], "Ambiguous"),
    ([("brain.polished.fa", "brain")], "data_type"),
])
def test_bad_sample_records_fail_before_any_tools(tmp_path, rows, error):
    with pytest.raises(ValueError, match=error):
        read_sample_sheet(sheet(tmp_path, rows))


def test_illumina_lanes_merge_only_with_explicit_library_id(tmp_path):
    rows = [(f"brain_L00{lane}_R{mate}_001.fq", "brain", "brain_1", "reverse")
            for lane in (1, 2) for mate in (1, 2)]
    libraries = read_sample_sheet(sheet(tmp_path, rows, ["library_id", "strandedness"]))
    assert len(libraries) == 1
    assert len(libraries[0].paths) == len(libraries[0].mates) == 2
    assert libraries[0].strandedness == "reverse"


def test_long_reads_and_consensus_isoforms_have_distinct_roles(tmp_path):
    rows = [("raw.fq.gz", "brain", "long"), ("polished.fasta", "brain", "isoform")]
    libraries = read_sample_sheet(sheet(tmp_path, rows, ["data_type"]))
    assert {lib.data_type for lib in libraries} == {"long", "isoform"}
    assert all(lib.layout == "single" for lib in libraries)


def test_duplicate_sheet_headers_are_rejected(tmp_path):
    path = tmp_path / "samples.tsv"
    path.write_text("sample_path\ttissue\ttissue\na.fq\tbrain\tliver\n")
    with pytest.raises(ValueError, match="duplicate column"):
        read_sample_sheet(path)


def test_tau_and_fold_match_the_documented_example():
    result = tissue_metrics({"brain": 50, "liver": 2, "heart": 0.2})
    expected = ((1 - math.log(3) / math.log(51)) + (1 - math.log(1.2) / math.log(51))) / 2
    assert result["tau"] == pytest.approx(expected)
    assert result["tau"] == pytest.approx(0.8371069873)
    assert result["fold_vs_second"] == 25
    assert result["labels"] == {"brain": "enriched", "liver": "low", "heart": "not_detected"}


def test_zero_missing_and_single_tissue_are_not_high_specificity():
    assert tissue_metrics({"a": 0, "b": 0})["tau"] is None
    assert tissue_metrics({"a": 50})["specificity_class"] == "insufficient_tissues"
    missing = tissue_metrics({"a": 50, "b": None})
    assert missing["tau"] is None and missing["specificity_class"] == "not_evaluable"
    low_other = tissue_metrics({"a": 50, "b": 0})
    assert low_other["fold_vs_second"] == 50 and low_other["fold_is_lower_bound"]
    assert tissue_metrics({"a": 10, "b": 10})["tau"] == 0


def test_assays_are_not_pooled_and_unequal_replicates_are_averaged_by_tissue():
    genes = {"G": {"status": "quantifiable"}}
    libraries = [TissueLibrary("s1", "brain", "short", "paired"),
                 TissueLibrary("s2", "brain", "short", "paired"),
                 TissueLibrary("s3", "liver", "short", "paired"),
                 TissueLibrary("l1", "brain", "long", "single"),
                 TissueLibrary("i1", "brain", "isoform", "single")]
    abundances = {name: {"G": value} for name, value in [("s1", 40), ("s2", 60), ("s3", 2), ("l1", 1000)]}
    samples, tissues, summaries = expression_tables(genes, libraries, abundances,
        detection_tpm=1, low_tpm=5, enrichment_fold=4)
    assert len(samples) == 4
    short = next(row for row in summaries if row["assay"] == "short_read")
    long = next(row for row in summaries if row["assay"] == "long_read")
    assert short["fold_vs_second"] == 25 and short["n_tissues_tested"] == 2
    assert long["specificity_class"] == "insufficient_tissues" and long["tau"] is None
    assert next(row for row in tissues if row["assay"] == "short_read" and row["tissue"] == "brain")["mean_TPM"] == 50


def reference_fixture(tmp_path):
    annotation = tmp_path / "reference.gff3"
    annotation.write_text(
        "##gff-version 3\n"
        "chr1\ttest\tgene\t1\t300\t.\t+\t.\tID=G1\n"
        "chr1\ttest\tmRNA\t1\t300\t.\t+\t.\tID=T1;Parent=G1\n"
        "chr1\ttest\texon\t1\t100\t.\t+\t.\tParent=T1\n"
        "chr1\ttest\texon\t201\t300\t.\t+\t.\tParent=T1\n"
        "chr1\ttest\tgene\t400\t500\t.\t+\t.\tID=G2\n"
        "chr1\ttest\tmRNA\t400\t500\t.\t+\t.\tID=T2;Parent=G2\n"
        "chr1\ttest\tCDS\t400\t500\t.\t+\t0\tParent=T2\n"
        "chr1\ttest\tgene\t600\t800\t.\t+\t.\tID=G3\n"
        "chr1\ttest\tmRNA\t600\t800\t.\t+\t.\tID=T3;Parent=G3\n"
        "chr1\ttest\texon\t600\t800\t.\t+\t.\tParent=T3\n"
    )
    return annotation


def test_reference_identity_and_unquantifiable_models_are_retained(tmp_path):
    source = reference_fixture(tmp_path)
    original = source.read_bytes()
    genes, chains, single, max_intron = prepare_reference(source, tmp_path / "quant.gtf", {"chr1": 1000})
    assert source.read_bytes() == original
    assert genes["G2"]["status"] == "incomplete_exon_models"
    assert genes["G1"]["status"] == "quantifiable" and max_intron == 100
    assert chains[("chr1", "+", ((101, 200),))] == {"G1"}
    assert single[("chr1", "+")] == [(600, 800, "G3")]
    assert 'gene_id "G1"; transcript_id "T1";' in (tmp_path / "quant.gtf").read_text()
    with pytest.raises(ValueError, match="absent"):
        prepare_reference(source, tmp_path / "bad.gtf", {"wrong_assembly": 1000})


def test_missing_quantification_is_na_and_explicit_zero_is_zero(tmp_path):
    table = tmp_path / "genes.tsv"
    table.write_text("Gene ID\tTPM\nG1\t0\n")
    genes = {gid: {"status": "quantifiable"} for gid in ["G1", "G2"]}
    assert read_gene_abundance(table, genes) == {"G1": 0.0, "G2": None}
    table.write_text("Gene ID\tTPM\nG1\tnan\n")
    with pytest.raises(ValueError, match="Invalid TPM"):
        read_gene_abundance(table, genes)


def test_shared_gff_exons_are_assigned_to_all_parents(tmp_path):
    source = tmp_path / "shared.gff3"
    source.write_text(
        "chr1\ttest\tmRNA\t1\t300\t.\t+\t.\tID=T1;Parent=G1\n"
        "chr1\ttest\tmRNA\t1\t300\t.\t+\t.\tID=T2;Parent=G1\n"
        "chr1\ttest\texon\t1\t100\t.\t+\t.\tParent=T1,T2\n"
        "chr1\ttest\texon\t201\t300\t.\t+\t.\tParent=T1,T2\n"
    )
    output = tmp_path / "reference.gtf"
    genes, chains, _, _ = prepare_reference(source, output, {"chr1": 300})
    assert genes["G1"]["status"] == "quantifiable"
    assert output.read_text().count('transcript_id "T2"') == 3
    assert chains[("chr1", "+", ((101, 200),))] == {"G1"}


def sam(name, cigar, *, flag=0, tag="ts:A:+", pos=1, mapq=60):
    return f"{name}\t{flag}\tchr1\t{pos}\t{mapq}\t{cigar}\t*\t0\t0\t*\t*\t{tag}\n"


def test_long_read_chain_requires_one_record_and_correct_strand():
    chains = {("chr1", "+", ((101, 200), (301, 400))): {"G"}}
    halves = [sam("a", "100M100N100M"), sam("b", "100M100N100M", pos=201)]
    assert long_read_support(halves, chains, {}) == {}
    full = sam("full", "100M100N100M100N100M")
    reverse = sam("reverse", "100M100N100M100N100M", flag=16, tag="ts:A:-")
    excluded = sam("secondary", "100M100N100M100N100M", flag=256)
    result = long_read_support([full, reverse, excluded], chains, {})
    assert result["G"]["exact_intron_chain_records"] == 2


def test_single_exon_support_requires_reciprocal_span_overlap():
    exons = {("chr1", "+"): [(1, 200, "G")]}
    assert long_read_support([sam("large_deletion", "100M1000D100M")], {}, exons) == {}
    result = long_read_support([sam("complete", "200M")], {}, exons)
    assert result["G"]["single_exon_overlap_records"] == 1


def test_dry_run_needs_no_tools_and_does_not_create_results(tmp_path):
    source = reference_fixture(tmp_path)
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr1\n" + "A" * 1000 + "\n")
    samples = sheet(tmp_path, [("a_R1.fq", "brain"), ("a_R2.fq", "brain")])
    output = tmp_path / "results"
    args = build_parser().parse_args(["--annotation", str(source), "--genome", str(genome),
        "--samples", str(samples), "--output-dir", str(output), "--dry-run"])
    result = run(args)
    assert len(result["libraries"]) == 1 and not output.exists()


def test_public_entrypoint_is_lightweight():
    code = "from oriongeno.cli import main; main(['tissue-annotate', '--help'])"
    result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert "--samples" in result.stdout and "--annotation" in result.stdout


def test_failed_command_does_not_publish_a_completion_marker(tmp_path):
    runner = ToolRunner(tmp_path, {"python": sys.executable})
    output = tmp_path / "partial.txt"
    with pytest.raises(RuntimeError, match="failed"):
        runner.stage("bad", [[sys.executable, "-c", "import sys; sys.exit(3)"]], [], [output])
    assert not (tmp_path / "bad.done.json").exists()


def test_cache_checks_output_integrity_and_input_changes(tmp_path):
    runner = ToolRunner(tmp_path, {"python": sys.executable})
    source, output = tmp_path / "input.txt", tmp_path / "output.txt"
    source.write_text("one")
    command = [sys.executable, "-c", "import pathlib,sys; pathlib.Path(sys.argv[2]).write_bytes(pathlib.Path(sys.argv[1]).read_bytes())", str(source), str(output)]
    runner.stage("copy", [command], [source], [output])
    modified = output.stat().st_mtime_ns
    runner.stage("copy", [command], [source], [output])
    assert output.stat().st_mtime_ns == modified
    source.write_text("different")
    runner.stage("copy", [command], [source], [output])
    assert hashlib.sha256(output.read_bytes()).digest() == hashlib.sha256(source.read_bytes()).digest()
    assert json.loads((tmp_path / "copy.done.json").read_text())["outputs"][0]["size"] == 9


def test_cache_tracks_only_tools_used_by_each_stage(tmp_path):
    runner = ToolRunner(tmp_path, {"python": sys.executable})
    output = tmp_path / "count.txt"
    command = [sys.executable, "-c",
               "from pathlib import Path; import sys; p=Path(sys.argv[1]); "
               "p.write_text(str(int(p.read_text())+1) if p.exists() else '1')", str(output)]
    runner.stage("count", [command], [], [output])
    assert output.read_text() == "1"
    runner.tools["minimap2"] = "minimap2"
    runner.versions["minimap2"] = "new unrelated tool"
    runner.stage("count", [command], [], [output])
    assert output.read_text() == "1"
    runner.versions["python"] = "changed used tool"
    runner.stage("count", [command], [], [output])
    assert output.read_text() == "2"


def test_indexed_single_exon_support_matches_exhaustive_overlap_checks():
    from collections import Counter
    import random

    randomizer = random.Random(17)
    intervals = [(start, start + randomizer.randrange(30, 500), f"G{i % 40}")
                 for i, start in enumerate(randomizer.randrange(1, 3000) for _ in range(200))]
    intervals.extend(intervals[:10])
    lines, expected = [], Counter()
    for number in range(500):
        start, length = randomizer.randrange(1, 3500), randomizer.randrange(30, 500)
        lines.append(sam(f"r{number}", f"{length}M", pos=start))
        end = start + length - 1
        matches = {gid for left, right, gid in intervals
                   if min(end, right) - max(start, left) + 1 >= 0.8 * max(length, right - left + 1)}
        expected.update(matches)
    result = long_read_support(lines, {}, {("chr1", "+"): intervals, ("chr1", "-"): [(1, 4000, "opposite")]})
    assert {gid: row["single_exon_overlap_records"] for gid, row in result.items()} == dict(expected)


def test_single_exon_candidates_are_indexed_once_for_many_reads():
    class Intervals:
        visits = 0

        def __iter__(self):
            for number in range(2000):
                self.visits += 1
                yield (1000 + number * 100, 1050 + number * 100, f"G{number}")
    intervals = Intervals()
    assert long_read_support((sam(f"r{i}", "100M") for i in range(1000)),
                             {}, {("chr1", "+"): intervals}) == {}
    assert intervals.visits == 2000
