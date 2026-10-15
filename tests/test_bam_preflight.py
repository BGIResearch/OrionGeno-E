from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from oriongeno.evidence_tools import bam_preflight


def test_read_fasta_dictionary_and_parse_sam_header(tmp_path: Path) -> None:
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr1 description\nACGT\nAC\n>chr2\nNNN\n", encoding="utf-8")

    assert bam_preflight.read_fasta_dictionary(genome) == {"chr1": 6, "chr2": 3}
    references, sort_order = bam_preflight.parse_sam_header(
        ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:6"]
    )
    assert references == {"chr1": 6}
    assert sort_order == "coordinate"


def test_reference_dictionary_rejects_unknown_and_length_mismatch() -> None:
    with pytest.raises(ValueError, match="absent from the genome"):
        bam_preflight.compare_reference_dictionaries({"other": 4}, {"chr1": 4})
    with pytest.raises(ValueError, match="lengths differ"):
        bam_preflight.compare_reference_dictionaries({"chr1": 5}, {"chr1": 4})


def test_missing_genome_contigs_are_reported_but_optional() -> None:
    report = bam_preflight.compare_reference_dictionaries(
        {"chr1": 4}, {"chr1": 4, "chr2": 3}
    )
    assert report["missing_genome_references"] == ["chr2"]
    with pytest.raises(ValueError, match="missing genome references"):
        bam_preflight.compare_reference_dictionaries(
            {"chr1": 4},
            {"chr1": 4, "chr2": 3},
            require_complete_dictionary=True,
        )


def test_validate_bam_runs_quickcheck_and_writes_versioned_report(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    bam = tmp_path / "reads.bam"
    bam.write_bytes(b"bam")
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr1\nACGT\n", encoding="utf-8")
    calls: list[list[str]] = []

    def fake_run(command: list[str], **_kwargs: object) -> SimpleNamespace:
        calls.append(command)
        if command[1] == "quickcheck":
            return SimpleNamespace(returncode=0, stdout="", stderr="")
        return SimpleNamespace(
            returncode=0,
            stdout="@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:4\n",
            stderr="",
        )

    monkeypatch.setattr(bam_preflight.subprocess, "run", fake_run)
    report = bam_preflight.validate_bam(str(bam), str(genome))

    assert [call[1] for call in calls] == ["quickcheck", "view"]
    assert "schema_version" not in report
    assert report["oriongeno_version"]
    assert report["bam_sort_order"] == "unsorted"
    assert json.loads(json.dumps(report))["status"] == "passed"
