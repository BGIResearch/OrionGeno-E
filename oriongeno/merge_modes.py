"""Canonical public names for annotation merge modes."""

from __future__ import annotations


MERGE_MODE_ORIGINAL = "Original"
MERGE_MODE_LINEAR = "Linear"
MERGE_MODE_NONLINEAR = "Nonlinear"
LEARNED_MERGE_MODES = frozenset({MERGE_MODE_LINEAR, MERGE_MODE_NONLINEAR})
MERGE_MODES = frozenset({MERGE_MODE_ORIGINAL, *LEARNED_MERGE_MODES})


def normalize_merge_mode(value: object) -> str:
    """Accept case variations, but never alias a removed algorithm name."""
    modes = {mode.lower(): mode for mode in MERGE_MODES}
    try:
        return modes[str(value).strip().lower()]
    except KeyError:
        expected = ", ".join(sorted(MERGE_MODES))
        raise ValueError(
            f"Unsupported merge mode: {value}. Expected one of: {expected}. "
            "The old arbitration and structure_preserving mode names were removed; "
            "Original uses the former structure-preserving algorithm."
        ) from None
