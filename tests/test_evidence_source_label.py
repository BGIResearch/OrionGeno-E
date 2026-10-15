"""Regression checks for the public external-evidence GFF source label."""

from pathlib import Path

import pytest

from oriongeno.merge import merge_annotation_files
from oriongeno.merge.config import MergePolicy
from oriongeno.merge.constants import EVIDENCE_SOURCE_LABEL
from oriongeno.merge.request import MergeInputs, MergeOutputs, MergeRequest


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
