"""Shared merge policy defaults for Python, command-line, and workflow callers."""

from __future__ import annotations

from argparse import Namespace
from collections.abc import Mapping
from dataclasses import asdict, dataclass, fields
from types import MappingProxyType

from ..merge_modes import MERGE_MODE_ORIGINAL

DEFAULT_CANDIDATE_MIN_SUPPORT_SOURCES = 2


DEFAULT_DECISION_MIN_SCORE = 2.0


@dataclass(frozen=True)
class DecisionGating:
    """Tunable evidence weights and splice-QC gates for shared structure handling and learned input features."""

    trusted_prior: float = 0.5
    rna_span_bonus: float = 0.5
    rna_full_splice_bonus: float = 2.0
    rna_partial_splice_max_bonus: float = 1.0
    protein_exact_cds_bonus: float = 2.0
    protein_partial_intron_max_bonus: float = 1.0
    cross_source_exact_cds_bonus: float = 1.0
    utr_bonus: float = 0.5
    splice_high_bonus: float = 1.5
    splice_medium_bonus: float = 0.5
    splice_low_penalty: float = -2.0
    splice_unscored_penalty: float = -1.0
    hard_drop_low: bool = True
    rna_splice_rescues_low: bool = True
    candidate_rna_min_introns: int = 2
    # Optional only when a stricter-than-default decision threshold is used.
    # At the default threshold, trusted_prior + splice_high_bonus already equals
    # decision_min_score, so a high-confidence model is selected without rescue.
    model_splice_rescues_low: bool = False


DEFAULT_DECISION_GATING = DecisionGating()


@dataclass(frozen=True)
class OrionGenoCodingQc:
    """Coding-integrity gate applied to raw OrionGeno transcript models."""

    enabled: bool = False
    min_cds_nt: int = 61
    require_start_codon: bool = True
    require_stop_codon: bool = True
    repair_with_evidence: bool = True
    drop_unrepaired: bool = True
    replacement_min_overlap: float = 0.8


DEFAULT_ORIONGENO_CODING_QC = OrionGenoCodingQc()


@dataclass(frozen=True)
class MergePolicy:
    """Computational policy shared by merge entrypoints and selection stages."""

    mode: str = MERGE_MODE_ORIGINAL
    candidate_min_support_sources: int = DEFAULT_CANDIDATE_MIN_SUPPORT_SOURCES
    decision_min_score: float = DEFAULT_DECISION_MIN_SCORE
    decision_gating: DecisionGating = DEFAULT_DECISION_GATING
    oriongeno_coding_qc: OrionGenoCodingQc = DEFAULT_ORIONGENO_CODING_QC
    candidate_processing: str = "rules"


# The workflow and CLI use the same policy values with this one spelling alias.
DECISION_OPTION_NAMES = MappingProxyType(
    {
        field.name: "splice_hard_drop_low" if field.name == "hard_drop_low" else field.name
        for field in fields(DecisionGating)
    }
)
MERGE_DEFAULTS = MappingProxyType(
    {
        "mode": MERGE_MODE_ORIGINAL,
        "candidate_processing": "rules",
        "candidate_min_support_sources": DEFAULT_CANDIDATE_MIN_SUPPORT_SOURCES,
        "decision_min_score": DEFAULT_DECISION_MIN_SCORE,
        **{
            DECISION_OPTION_NAMES[key]: value
            for key, value in asdict(DEFAULT_DECISION_GATING).items()
        },
    }
)
CODING_QC_DEFAULTS = MappingProxyType(asdict(DEFAULT_ORIONGENO_CODING_QC))


def resolve_merge_config(values: Mapping[str, object]) -> dict[str, object]:
    """Overlay configured values without coercing explicit empty values or paths.

    Workflow validation and CLI argument types retain ownership of input
    validation. This function supplies defaults without changing precedence.
    """
    return {**MERGE_DEFAULTS, **values}


def resolve_coding_qc_config(values: Mapping[str, object]) -> dict[str, object]:
    """Supply coding-policy defaults while preserving explicit overrides."""
    return {**CODING_QC_DEFAULTS, **values}


def decision_gating_from_namespace(args: Namespace) -> DecisionGating:
    """Translate parsed command-line options into the scoring policy."""
    return DecisionGating(
        **{field: getattr(args, option) for field, option in DECISION_OPTION_NAMES.items()}
    )


def coding_qc_from_namespace(args: Namespace) -> OrionGenoCodingQc:
    """Translate parsed command-line options into the coding policy."""
    return OrionGenoCodingQc(
        **{
            field: getattr(
                args, "oriongeno_coding_qc" if field == "enabled" else f"coding_qc_{field}"
            )
            for field in CODING_QC_DEFAULTS
        }
    )
