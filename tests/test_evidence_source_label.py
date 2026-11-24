"""Regression checks for source labels in the merged GFF."""

import csv
from io import StringIO
from pathlib import Path

import pytest

from oriongeno.merge import merge_annotation_files
from oriongeno.merge.annotation import read_annotation
from oriongeno.merge.config import MergePolicy
from oriongeno.merge.constants import EVIDENCE_SOURCE_LABEL
from oriongeno.merge.models import SourceAnnotation
from oriongeno.merge.request import MergeInputs, MergeOutputs, MergeRequest
from oriongeno.merge.writer import write_clustered_annotation_records


@pytest.mark.integration
def test_merged_gff_uses_evidence_source_label(tmp_path: Path) -> None:
    """External-evidence records retain the neutral ``Evidence`` GFF source."""
    oriongeno_path = tmp_path / "oriongeno.gff3"
    evidence_path = tmp_path / "evidence.gff3"
    output_path = tmp_path / "merged.gff3"
    oriongeno_path.write_text(
        "chr1\tOrionGeno\tmRNA\t1\t100\t.\t+\t.\tID=og1;Parent=og_gene\n"
        "chr1\tOrionGeno\tCDS\t10\t90\t.\t+\t0\tID=og1.cds;Parent=og1\n",
        encoding="utf-8",
    )
    evidence_path.write_text(
        "chr1\tEvidence\tmRNA\t200\t300\t.\t+\t.\tID=ev1;Parent=ev_gene\n"
        "chr1\tEvidence\tCDS\t210\t290\t.\t+\t0\tID=ev1.cds;Parent=ev1\n",
        encoding="utf-8",
    )

    merge_annotation_files(
        MergeRequest(
            MergeInputs(oriongeno_path=oriongeno_path, evidence_path=evidence_path),
            MergeOutputs(output_path=output_path),
            MergePolicy(mode="Original"),
        )
    )

    output_text = output_path.read_text(encoding="utf-8")
    feature_sources = {
        line.split("\t")[1]
        for line in output_text.splitlines()
        if line and not line.startswith("#")
    }
    assert EVIDENCE_SOURCE_LABEL == "Evidence"
    assert feature_sources == {"OrionGeno", "Evidence"}
    assert [line.split("\t")[1] for line in output_text.splitlines() if "\tgene\t" in line] == [
        "OrionGeno", "Evidence",
    ]


def test_mixed_gene_lists_each_retained_source_once(tmp_path: Path) -> None:
    primary, evidence, output = (tmp_path / name for name in ("og.gff", "ev.gff", "out.gff"))
    primary.write_text(
        "chr1\tO\tmRNA\t1\t120\t.\t+\t.\tID=a\n"
        "chr1\tO\tCDS\t1\t120\t.\t+\t0\tParent=a\n"
        "chr1\tO\tmRNA\t1\t150\t.\t+\t.\tID=b\n"
        "chr1\tO\tCDS\t1\t150\t.\t+\t0\tParent=b\n"
    )
    evidence.write_text(
        "chr1\tE\tmRNA\t31\t150\t.\t+\t.\tID=c\n"
        "chr1\tE\tCDS\t31\t150\t.\t+\t0\tParent=c\n"
    )
    merge_annotation_files(MergeRequest(
        MergeInputs(primary, evidence), MergeOutputs(output), MergePolicy(mode="Original"),
    ))
    records = [line.split("\t") for line in output.read_text().splitlines() if not line.startswith("#")]
    assert [row[1] for row in records if row[2] == "gene"] == ["Evidence,OrionGeno"]
    assert sorted(row[1] for row in records if row[2] == "mRNA") == ["Evidence", "OrionGeno", "OrionGeno"]
    with open(f"{output}.attributes.tsv", encoding="utf-8", newline="") as handle:
        gene = next(row for row in csv.DictReader(handle, delimiter="\t") if row["feature"] == "gene")
    assert gene["source"] == "Evidence,OrionGeno"
    assert "merged_sources=Evidence,OrionGeno" in gene["attributes"]
    assert "evidence_source=Evidence,OrionGeno" in gene["attributes"]


@pytest.mark.parametrize("explicit_parent", [True, False])
def test_transcript_sources_are_specific_to_each_isoform(tmp_path, explicit_parent):
    path = tmp_path / "predictions.gff"
    parent = "c\tB\ttranscript\t1\t90\t.\t+\t.\tID=a\n" if explicit_parent else ""
    path.write_text(
        parent
        + "c\tB\texon\t1\t90\t.\t+\t.\tParent=a\n"
        "c\tB\tfive_prime_UTR\t1\t9\t.\t+\t.\tParent=a\n"
        "c\tB\tCDS\t10\t90\t.\t+\t0\tParent=a\n"
        "c\tB\tmRNA\t10\t120\t.\t+\t.\tID=b\n"
        "c\tB\tCDS\t10\t120\t.\t+\t0\tParent=b\n"
    )
    source = SourceAnnotation("b", "BRAKER", "", read_annotation(path))
    out = StringIO()
    write_clustered_annotation_records(
        sources=[source], output_handle=out,
        source_overrides_by_transcript={("b", "a"): {"five_prime_UTR": "Evidence"}},
    )
    rows = [line.split("\t") for line in out.getvalue().splitlines()]
    assert [(row[2], row[1]) for row in rows if row[2] in {"gene", "transcript", "mRNA"}] == [
        ("gene", "BRAKER,Evidence"),
        ("transcript" if explicit_parent else "mRNA", "BRAKER,Evidence"),
        ("mRNA", "BRAKER"),
    ]
