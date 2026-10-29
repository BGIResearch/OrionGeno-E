"""One option schema for CLI parsing and workflow merge command construction."""

from __future__ import annotations

import argparse
import shlex
from collections.abc import Mapping
from dataclasses import dataclass

from .config import (
    DEFAULT_CANDIDATE_MIN_SUPPORT_SOURCES,
    DEFAULT_DECISION_GATING,
    DEFAULT_DECISION_MIN_SCORE,
    DEFAULT_ORIONGENO_CODING_QC,
    resolve_coding_qc_config,
    resolve_merge_config,
)


@dataclass(frozen=True)
class PolicyOption:
    """A scalar policy setting and its spelling in CLI and workflow config."""

    name: str
    config_key: str
    value_type: type
    default: object
    help: str
    coding: bool = False

    @property
    def flag(self) -> str:
        return "--" + self.name.replace("_", "-")


POLICY_OPTIONS = (
    PolicyOption(
        "candidate_processing", "candidate_processing", str, "rules",
        "Candidate handling: rules (default) or full prediction QC, repair and learned selection.",
    ),
    PolicyOption(
        "candidate_min_support_sources",
        "candidate_min_support_sources",
        int,
        DEFAULT_CANDIDATE_MIN_SUPPORT_SOURCES,
        "Minimum total exact-CDS sources for a candidate. The candidate defines the structure but does not count as independent evidence (default 2 therefore requires at least one independent annotation/protein source).",
        coding=False,
    ),
    PolicyOption(
        "decision_min_score",
        "decision_min_score",
        float,
        DEFAULT_DECISION_MIN_SCORE,
        "Minimum decision score needed to select a non-UTR transcript.",
        coding=False,
    ),
    PolicyOption(
        "trusted_prior",
        "trusted_prior",
        float,
        DEFAULT_DECISION_GATING.trusted_prior,
        "Decision-score prior for a trusted annotation source.",
        coding=False,
    ),
    PolicyOption(
        "rna_span_bonus",
        "rna_span_bonus",
        float,
        DEFAULT_DECISION_GATING.rna_span_bonus,
        "Decision-score bonus for broad RNA transcript-span overlap only.",
        coding=False,
    ),
    PolicyOption(
        "rna_full_splice_bonus",
        "rna_full_splice_bonus",
        float,
        DEFAULT_DECISION_GATING.rna_full_splice_bonus,
        "Decision-score bonus when RNA supports the complete intron chain.",
        coding=False,
    ),
    PolicyOption(
        "rna_partial_splice_max_bonus",
        "rna_partial_splice_max_bonus",
        float,
        DEFAULT_DECISION_GATING.rna_partial_splice_max_bonus,
        "Maximum proportional bonus for partial RNA intron-chain support.",
        coding=False,
    ),
    PolicyOption(
        "protein_exact_cds_bonus",
        "protein_exact_cds_bonus",
        float,
        DEFAULT_DECISION_GATING.protein_exact_cds_bonus,
        "Decision-score bonus for an exact protein-supported CDS chain.",
        coding=False,
    ),
    PolicyOption(
        "protein_partial_intron_max_bonus",
        "protein_partial_intron_max_bonus",
        float,
        DEFAULT_DECISION_GATING.protein_partial_intron_max_bonus,
        "Maximum proportional bonus for protein-supported introns without exact CDS.",
        coding=False,
    ),
    PolicyOption(
        "cross_source_exact_cds_bonus",
        "cross_source_exact_cds_bonus",
        float,
        DEFAULT_DECISION_GATING.cross_source_exact_cds_bonus,
        "Decision-score bonus for exact CDS agreement with another annotation source.",
        coding=False,
    ),
    PolicyOption(
        "utr_bonus",
        "utr_bonus",
        float,
        DEFAULT_DECISION_GATING.utr_bonus,
        "Decision-score bonus for explicit or RNA-supported UTR sequence.",
        coding=False,
    ),
    PolicyOption(
        "candidate_rna_min_introns",
        "candidate_rna_min_introns",
        int,
        DEFAULT_DECISION_GATING.candidate_rna_min_introns,
        "Minimum fully RNA-supported introns that can satisfy the candidate strong-structure gate. Default: 2.",
        coding=False,
    ),
    PolicyOption(
        "splice_high_bonus",
        "splice_high_bonus",
        float,
        DEFAULT_DECISION_GATING.splice_high_bonus,
        "Decision-score bonus for high splice-QC confidence.",
        coding=False,
    ),
    PolicyOption(
        "splice_medium_bonus",
        "splice_medium_bonus",
        float,
        DEFAULT_DECISION_GATING.splice_medium_bonus,
        "Decision-score bonus for medium splice-QC confidence.",
        coding=False,
    ),
    PolicyOption(
        "splice_low_penalty",
        "splice_low_penalty",
        float,
        DEFAULT_DECISION_GATING.splice_low_penalty,
        "Decision-score penalty (negative) for low splice-QC confidence.",
        coding=False,
    ),
    PolicyOption(
        "splice_unscored_penalty",
        "splice_unscored_penalty",
        float,
        DEFAULT_DECISION_GATING.splice_unscored_penalty,
        "Decision-score penalty (negative) for unscored/no_feature splice-QC.",
        coding=False,
    ),
    PolicyOption(
        "splice_hard_drop_low",
        "splice_hard_drop_low",
        bool,
        DEFAULT_DECISION_GATING.hard_drop_low,
        "Hard-drop low splice-QC confidence transcripts regardless of decision score (default: enabled; use --no-splice-hard-drop-low to disable).",
        coding=False,
    ),
    PolicyOption(
        "rna_splice_rescues_low",
        "rna_splice_rescues_low",
        bool,
        DEFAULT_DECISION_GATING.rna_splice_rescues_low,
        "Allow full RNA splice-junction support to bypass the low splice-QC hard drop (default: enabled; use --no-rna-splice-rescues-low to disable).",
        coding=False,
    ),
    PolicyOption(
        "model_splice_rescues_low",
        "model_splice_rescues_low",
        bool,
        DEFAULT_DECISION_GATING.model_splice_rescues_low,
        "Keep OrionGeno transcripts whose splice structure the model marks high-confidence even without RNA/protein support and below the decision threshold (default: disabled because it is redundant at decision-min-score=2.0).",
        coding=False,
    ),
    PolicyOption(
        "oriongeno_coding_qc",
        "enabled",
        bool,
        DEFAULT_ORIONGENO_CODING_QC.enabled,
        "Validate raw OrionGeno CDS models, repair compatible CDS coordinates from coding evidence, and classify or replace remaining failures.",
        coding=True,
    ),
    PolicyOption(
        "coding_qc_min_cds_nt",
        "min_cds_nt",
        int,
        DEFAULT_ORIONGENO_CODING_QC.min_cds_nt,
        "Minimum raw OrionGeno CDS length in nucleotides. Default: 61.",
        coding=True,
    ),
    PolicyOption(
        "coding_qc_require_start_codon",
        "require_start_codon",
        bool,
        DEFAULT_ORIONGENO_CODING_QC.require_start_codon,
        "Require a complete ATG start codon for raw OrionGeno coding models.",
        coding=True,
    ),
    PolicyOption(
        "coding_qc_require_stop_codon",
        "require_stop_codon",
        bool,
        DEFAULT_ORIONGENO_CODING_QC.require_stop_codon,
        "Require a complete terminal stop codon for raw OrionGeno coding models.",
        coding=True,
    ),
    PolicyOption(
        "coding_qc_repair_with_evidence",
        "repair_with_evidence",
        bool,
        DEFAULT_ORIONGENO_CODING_QC.repair_with_evidence,
        "Repair failed OrionGeno CDS coordinates from a compatible, coding-QC-passing evidence transcript before replacement or removal.",
        coding=True,
    ),
    PolicyOption(
        "coding_qc_drop_unrepaired",
        "drop_unrepaired",
        bool,
        DEFAULT_ORIONGENO_CODING_QC.drop_unrepaired,
        "Drop failed OrionGeno models when no compatible classified model exists.",
        coding=True,
    ),
    PolicyOption(
        "coding_qc_replacement_min_overlap",
        "replacement_min_overlap",
        float,
        DEFAULT_ORIONGENO_CODING_QC.replacement_min_overlap,
        "Minimum reciprocal-shorter-span overlap for single-exon replacement.",
        coding=True,
    ),
)


def add_policy_arguments(parser: argparse.ArgumentParser) -> None:
    for option in POLICY_OPTIONS:
        kwargs = {"default": option.default, "help": option.help}
        if option.value_type is bool:
            kwargs["action"] = argparse.BooleanOptionalAction
        else:
            kwargs["type"] = option.value_type
        if option.name == "candidate_processing":
            kwargs["choices"] = ("rules", "full")
        parser.add_argument(option.flag, **kwargs)


def _as_bool(value: object) -> bool:
    if isinstance(value, str):
        return value.strip().lower() in {"1", "true", "yes", "y", "on"}
    return bool(value)


def _value_argument(flag: str, value: object) -> str:
    if value is None:
        return ""
    text = str(value).strip()
    return f"{flag} {shlex.quote(text)}" if text else ""


def workflow_policy_arguments(
    merge_values: Mapping[str, object],
    coding_values: Mapping[str, object],
    genome: object,
) -> str:
    """Render policy flags in workflow order, preserving empty-value semantics.

    Candidate source counts are passed as a separate rule parameter. The
    intron-count gate follows the splice gates in the workflow command.
    """
    merge = resolve_merge_config(merge_values)
    coding = resolve_coding_qc_config(coding_values)
    coding_enabled = _as_bool(coding["enabled"])
    options = [
        option
        for option in POLICY_OPTIONS
        if option.name not in {"candidate_min_support_sources", "candidate_rna_min_introns"}
    ]
    intron_gate = next(
        option for option in POLICY_OPTIONS if option.name == "candidate_rna_min_introns"
    )
    coding_start = next(index for index, option in enumerate(options) if option.coding)
    options.insert(coding_start, intron_gate)
    arguments = []
    for option in options:
        if option.coding and option.config_key != "enabled" and not coding_enabled:
            continue
        value = (coding if option.coding else merge)[option.config_key]
        if option.value_type is bool:
            argument = option.flag if _as_bool(value) else "--no-" + option.flag[2:]
        else:
            argument = _value_argument(option.flag, value)
        arguments.append(argument)
        if option.name == "oriongeno_coding_qc" and coding_enabled:
            arguments.append(_value_argument("--coding-qc-genome", genome))
    return " ".join(argument for argument in arguments if argument)
