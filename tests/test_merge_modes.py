from __future__ import annotations

import pytest

from oriongeno.merge.cli import build_evidence_merge_parser
from oriongeno.merge_modes import (
    MERGE_MODE_LINEAR,
    MERGE_MODE_ORIGINAL,
    normalize_merge_mode,
)


@pytest.mark.parametrize(
    ("value", "expected"),
    [
        ("Linear", MERGE_MODE_LINEAR),
        ("Original", MERGE_MODE_ORIGINAL),
        ("nonLINEAR", "Nonlinear"),
        (" LINEAR ", MERGE_MODE_LINEAR),
    ],
)
def test_normalize_merge_mode_accepts_canonical_names(
    value: str,
    expected: str,
) -> None:
    assert normalize_merge_mode(value) == expected


@pytest.mark.parametrize("value", ["decision", "conservative", "unknown", "arbitration", "structure_preserving"])
def test_normalize_merge_mode_rejects_other_names(value: str) -> None:
    with pytest.raises(ValueError, match="Unsupported merge mode"):
        normalize_merge_mode(value)


@pytest.mark.parametrize(
    ("value", "expected"),
    [
        ("Linear", MERGE_MODE_LINEAR),
        ("Original", MERGE_MODE_ORIGINAL),
        ("nonLINEAR", "Nonlinear"),
    ],
)
def test_evidence_merge_parser_accepts_canonical_modes(
    value: str,
    expected: str,
) -> None:
    parser = build_evidence_merge_parser()
    args = parser.parse_args(
        [
            "--oriongeno",
            "oriongeno.gff",
            "--evidence",
            "evidence.gff",
            "--output",
            "merged.gff",
            "--mode",
            value,
        ]
    )
    assert args.mode == expected


@pytest.mark.parametrize("value", ["decision", "conservative", "arbitration", "structure_preserving"])
def test_evidence_merge_parser_rejects_old_mode_names(value: str) -> None:
    parser = build_evidence_merge_parser()
    with pytest.raises(SystemExit):
        parser.parse_args(
            [
                "--oriongeno",
                "oriongeno.gff",
                "--evidence",
                "evidence.gff",
                "--output",
                "merged.gff",
                "--mode",
                value,
            ]
        )
