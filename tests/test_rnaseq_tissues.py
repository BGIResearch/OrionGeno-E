import json
from dataclasses import asdict
from pathlib import Path

import pytest

from oriongeno.evidence_tools.rnaseq_manifest import RnaseqManifestError, parse_rnaseq_records
from oriongeno.tissue_samples import tissue_bam_rows, write_tissue_bam_sheet
from oriongeno.evidence_runner import build_evidence_parser, run_evidence


@pytest.mark.parametrize("record", [
    "reads.fq.gz fastq", "r1.fq.gz r2.fq.gz fastq", "reads.fa fasta", "reads.bam bam",
    "long.fa isoseq", "long.bam bam_isoseq", "r1.fq r2.fq long.fa mix",
    "short.bam long.bam bam_mix",
])
def test_inline_tissue_is_metadata_and_preserves_library_products(record):
    original = parse_rnaseq_records([record])[0]
    labelled = parse_rnaseq_records([record + " brain"])[0]
    assert labelled.tissue == "brain"
    expected = asdict(original)
    expected["tissue"] = "brain"
    assert asdict(labelled) == expected
    assert "brain" not in labelled.files
    renamed = parse_rnaseq_records([record + " liver"])[0]
    assert labelled.sample_id == renamed.sample_id and labelled.expected == renamed.expected


def test_old_records_comments_and_unlabelled_samples():
    samples = parse_rnaseq_records(["\ufeff# heading", "", "single.fq", "r1.fq r2.fq", "b.bam bam brain"])
    assert [s.tissue for s in samples] == ["", "", "brain"]
    assert [s.sample_id for s in samples] == ["tissue1", "tissue2", "tissue3"]


@pytest.mark.parametrize("line", ["a.fq fastq brain extra", "a.fq mix brain", "a.fq fastq #brain"])
def test_invalid_labelled_records_are_not_silently_ignored(line):
    with pytest.raises(RnaseqManifestError, match="optional tissue label"):
        parse_rnaseq_records([line])


def test_workflow_sheet_reuses_bams_and_keeps_consensus_out_of_expression(tmp_path):
    samples = [asdict(sample) for sample in parse_rnaseq_records([
        "r1.fq r2.fq fastq brain", "short.bam long.bam bam_mix liver", "unlabelled.bam bam",
        "polished.fa isoseq brain",
    ])]
    rows = tissue_bam_rows(samples, tmp_path / "evidence")
    assert [(r["tissue"], r["data_type"], r["library_id"]) for r in rows] == [
        ("brain", "short", "tissue1"), ("liver", "short", "tissue2"),
        ("liver", "isoform", "tissue2_long"), ("brain", "isoform", "tissue4"),
    ]
    assert all(Path(r["sample_path"]).suffix == ".bam" for r in rows)
    assert rows[2]["sample_path"].endswith("tissue2_lr.bam.sorted.bam")
    path = tmp_path / "tissue.samples.tsv"
    write_tissue_bam_sheet(path, rows)
    before, stamp = path.read_bytes(), path.stat().st_mtime_ns
    write_tissue_bam_sheet(path, rows)
    assert path.stat().st_mtime_ns == stamp
    rows[0]["tissue"] = "cortex"
    write_tissue_bam_sheet(path, rows)
    assert path.read_bytes() != before and "cortex" in path.read_text()


def test_tissue_input_cannot_be_recounted_under_two_library_labels(tmp_path):
    samples = [asdict(s) for s in parse_rnaseq_records(["same.bam bam brain", "same.bam bam liver"])]
    with pytest.raises(ValueError, match="multiple tissue-labelled libraries"):
        tissue_bam_rows(samples, tmp_path)


def test_evidence_cli_requests_tissue_outputs_when_the_list_has_labels(tmp_path):
    genome, listing = tmp_path / "genome.fa", tmp_path / "rna.list"
    genome.write_text(">chr\nACGT\n")
    listing.write_text("reads.fq.gz fastq brain\n")
    output = tmp_path / "evidence.gff3"
    args = build_evidence_parser().parse_args([
        "--genome", str(genome), "--rnaseq-list", str(listing), "--output-gff", str(output),
        "--output-proteins", str(tmp_path / "proteins.fa"),
        "--output-transcripts", str(tmp_path / "transcripts.fa"),
        "--work-dir", str(tmp_path / "work"), "--dry-run",
    ])
    result = run_evidence(args)
    assert str(output) + ".tissue/tissue_annotation.manifest.json" in result["command"]
    assert result["outputs"]["tissue_manifest"] == str(output) + ".tissue/tissue_annotation.manifest.json"
    config = json.loads(Path(result["execution_config"]).read_text())
    assert config["external_evidence"]["rnaseq_list"] == str(listing)
