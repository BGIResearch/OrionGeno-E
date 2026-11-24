"""Validate workflow inputs, stage constraints, and resource settings."""

from __future__ import annotations

import math
import os
from collections.abc import Mapping
from typing import Any

from oriongeno.evidence_tools.config import EVIDENCE_DEFAULTS, JUNCTION_READ_DEFAULTS
from oriongeno.merge.config import CODING_QC_DEFAULTS, MERGE_DEFAULTS
from oriongeno.pseudogene_config import resolve_pseudogene_config
from oriongeno.merge_modes import MERGE_MODE_ORIGINAL, LEARNED_MERGE_MODES, MERGE_MODES, normalize_merge_mode
from workflow.lib.config_values import _bool_value, _is_auto, _is_empty, _is_remote_path
from workflow.lib.learned_inputs import configure_learned_inputs


def format_config_errors(errors: list[str]) -> str:
    """Return a compact Snakemake parse-time error message."""
    return "Invalid OrionGeno workflow configuration:\n- " + "\n- ".join(errors)


def validate_config(config: Mapping[str, Any]) -> list[str]:
    """Validate the user-facing workflow configuration.

    The workflow keeps rule granularity at major-product level, so this
    validation is intentionally centralized. It catches configuration-shape and
    mode errors before Snakemake starts scheduling long evidence jobs. Existence
    checks are opt-in through ``validate_input_files: true`` because the public
    template is also used for documentation and dry-run editing.
    """
    if not isinstance(config, Mapping):
        return ["config must be a mapping loaded from a YAML file."]

    config = configure_learned_inputs(config)

    errors: list[str] = []
    run_prediction = _bool_value(
        config.get("enable_oriongeno_prediction", False),
        "enable_oriongeno_prediction",
        errors,
    )
    run_evidence = _bool_value(
        config.get("enable_external_evidence_run", False),
        "enable_external_evidence_run",
        errors,
    )
    check_files = _bool_value(
        config.get("validate_input_files", False),
        "validate_input_files",
        errors,
    )

    _positive_int(config, "threads", "threads", errors)
    if config.get("memory_mb", "auto") != "auto":
        _positive_int(config, "memory_mb", "memory_mb", errors)
    _positive_int(config, "diagnostic_tail_lines", "diagnostic_tail_lines", errors)
    _optional_nonempty(config, "runner", "runner", errors)
    _optional_nonempty(config, "environment_report", "environment_report", errors)
    _string_list(config, "environment_tools", "environment_tools", errors)
    _required_nonempty(config, "oriongeno_gff", "oriongeno_gff", errors)
    _required_nonempty(config, "merged_output", "merged_output", errors)

    prediction_config = _mapping(config, "prediction", "prediction", errors)
    evidence_config = _mapping(config, "external_evidence", "external_evidence", errors)
    try:
        resolve_pseudogene_config(evidence_config.get("pseudogene", {}))
    except ValueError as exc:
        errors.append(str(exc))
    for key, option in (("debug", "--keep-incomplete"), ("verbose", "--printshellcmds")):
        if key in evidence_config:
            errors.append(
                f"external_evidence.{key} was removed because it did not affect workflow execution; "
                f"pass {option} to Snakemake, or --{key} to the evidence CLI instead."
            )
    splice_qc_config = _mapping(config, "oriongeno_splice_qc", "oriongeno_splice_qc", errors)
    model_qc_config = _mapping(config, "oriongeno_model_qc", "oriongeno_model_qc", errors)
    merge_config = _mapping(config, "evidence_merge", "evidence_merge", errors)
    configured_splice_qc = _bool_value(
        splice_qc_config.get("enabled", run_evidence),
        "oriongeno_splice_qc.enabled",
        errors,
    )
    run_splice_qc = configured_splice_qc
    run_model_qc = _bool_value(
        model_qc_config.get("enabled", CODING_QC_DEFAULTS["enabled"]),
        "oriongeno_model_qc.enabled",
        errors,
    )
    raw_merge_mode = merge_config.get("mode", MERGE_MODE_ORIGINAL)
    try:
        merge_mode = normalize_merge_mode(raw_merge_mode)
    except ValueError:
        merge_mode = str(raw_merge_mode).strip().lower()
        choices = ", ".join(sorted(MERGE_MODES))
        errors.append(f"evidence_merge.mode must be one of: {choices}.")
    _positive_int(
        merge_config,
        "candidate_min_support_sources",
        "evidence_merge.candidate_min_support_sources",
        errors,
        allow_empty=True,
    )
    _annotation_source_list(
        merge_config.get("trusted_annotations", []),
        "evidence_merge.trusted_annotations",
        errors,
    )
    _annotation_source_list(
        merge_config.get("candidate_annotations", []),
        "evidence_merge.candidate_annotations",
        errors,
    )
    candidate_processing = merge_config.get("candidate_processing", "rules")
    if candidate_processing not in ("rules", "full"):
        errors.append("evidence_merge.candidate_processing must be rules or full.")
    if candidate_processing == "full" and merge_mode not in LEARNED_MERGE_MODES:
        errors.append("Full candidate processing requires evidence_merge.mode: Linear or Nonlinear.")
    _annotation_source_list(
        merge_config.get("utr_annotations", []),
        "evidence_merge.utr_annotations",
        errors,
    )
    _annotation_source_list(
        merge_config.get("rna_transcripts", []),
        "evidence_merge.rna_transcripts",
        errors,
    )
    _annotation_source_list(
        merge_config.get("rna_junction_stats", []),
        "evidence_merge.rna_junction_stats",
        errors,
    )
    _annotation_source_list(
        merge_config.get("protein_alignments", []),
        "evidence_merge.protein_alignments",
        errors,
    )
    _nonnegative_float(
        merge_config,
        "decision_min_score",
        "evidence_merge.decision_min_score",
        errors,
        allow_empty=True,
    )
    _positive_int(
        merge_config,
        "candidate_rna_min_introns",
        "evidence_merge.candidate_rna_min_introns",
        errors,
        allow_empty=True,
    )
    for key in (
        "trusted_prior",
        "rna_span_bonus",
        "rna_full_splice_bonus",
        "rna_partial_splice_max_bonus",
        "protein_exact_cds_bonus",
        "protein_partial_intron_max_bonus",
        "cross_source_exact_cds_bonus",
        "utr_bonus",
        "splice_high_bonus",
        "splice_medium_bonus",
    ):
        _nonnegative_float(
            merge_config,
            key,
            f"evidence_merge.{key}",
            errors,
            allow_empty=True,
        )
    for key in ("splice_low_penalty", "splice_unscored_penalty"):
        _finite_float(
            merge_config,
            key,
            f"evidence_merge.{key}",
            errors,
            allow_empty=True,
        )
    for flag, default in (
        ("splice_hard_drop_low", MERGE_DEFAULTS["splice_hard_drop_low"]),
        ("rna_splice_rescues_low", MERGE_DEFAULTS["rna_splice_rescues_low"]),
        ("model_splice_rescues_low", MERGE_DEFAULTS["model_splice_rescues_low"]),
    ):
        _bool_value(merge_config.get(flag, default), f"evidence_merge.{flag}", errors)
    _positive_int(
        model_qc_config,
        "min_cds_nt",
        "oriongeno_model_qc.min_cds_nt",
        errors,
        allow_empty=True,
    )
    for flag, default in (
        ("require_start_codon", CODING_QC_DEFAULTS["require_start_codon"]),
        ("require_stop_codon", CODING_QC_DEFAULTS["require_stop_codon"]),
        ("repair_with_evidence", CODING_QC_DEFAULTS["repair_with_evidence"]),
        ("drop_unrepaired", CODING_QC_DEFAULTS["drop_unrepaired"]),
    ):
        _bool_value(
            model_qc_config.get(flag, default),
            f"oriongeno_model_qc.{flag}",
            errors,
        )
    _positive_float(
        model_qc_config,
        "replacement_min_overlap",
        "oriongeno_model_qc.replacement_min_overlap",
        errors,
        allow_empty=True,
    )
    _unit_interval_float(
        model_qc_config,
        "replacement_min_overlap",
        "oriongeno_model_qc.replacement_min_overlap",
        errors,
        allow_empty=True,
    )
    if merge_mode in LEARNED_MERGE_MODES:
        automatic_features = merge_config.get("_auto_merge_features", False)
        if automatic_features and not run_evidence:
            errors.append("Automatic merge features require enable_external_evidence_run: true; otherwise supply evidence_merge.merge_features.")
        if automatic_features and not run_splice_qc:
            errors.append("Automatic merge features require oriongeno_splice_qc.enabled: true.")
        for key in ("merge_model", "merge_features"):
            _required_nonempty(merge_config, key, f"evidence_merge.{key}", errors)
            if check_files and not _is_empty(merge_config.get(key)) and not (key == "merge_features" and automatic_features):
                path = merge_config[key]
                if isinstance(path, (str, os.PathLike)) and not os.path.isfile(path):
                    errors.append(f"evidence_merge.{key} file does not exist: {path}")
        if not run_model_qc:
            errors.append("Linear/Nonlinear require oriongeno_model_qc.enabled: true.")
    else:
        if any(merge_config.get(key) for key in ("merge_model", "merge_features", "merge_features_manifest")):
            errors.append("Learned model/feature inputs require evidence_merge.mode: Linear or Nonlinear.")
    if merge_mode not in LEARNED_MERGE_MODES:
        if any(
            merge_config.get(key)
            for key in ("trusted_annotations", "candidate_annotations", "utr_annotations")
        ):
            errors.append(
                "extra evidence_merge annotation sources require "
                "evidence_merge.mode: Linear or Nonlinear."
            )
    if merge_mode not in LEARNED_MERGE_MODES:
        if any(
            merge_config.get(key)
            for key in ("rna_transcripts", "rna_junction_stats", "protein_alignments")
        ):
            errors.append(
                "decision evidence source lists require "
                "evidence_merge.mode: Linear or Nonlinear."
            )
        for key in ("splice_qc_scores", "decision_summary"):
            if not _is_empty(merge_config.get(key)):
                errors.append(
                    f"evidence_merge.{key} requires "
                    "evidence_merge.mode: Linear or Nonlinear."
                )
        if run_model_qc:
            errors.append(
                "oriongeno_model_qc.enabled requires evidence_merge.mode: Linear or Nonlinear."
            )

    if run_prediction or run_evidence or run_model_qc:
        _required_nonempty(config, "genome", "genome", errors)

    if run_splice_qc:
        _required_nonempty(config, "genome", "genome", errors)
        _optional_nonempty(splice_qc_config, "scores", "oriongeno_splice_qc.scores", errors)
        _optional_nonempty(splice_qc_config, "summary", "oriongeno_splice_qc.summary", errors)
        _optional_nonempty(splice_qc_config, "annotated_gff", "oriongeno_splice_qc.annotated_gff", errors)
        _optional_nonempty(splice_qc_config, "log", "oriongeno_splice_qc.log", errors)
        _positive_int(splice_qc_config, "training_intron_count", "oriongeno_splice_qc.training_intron_count", errors, allow_empty=True)
        _positive_int(splice_qc_config, "junction_threshold", "oriongeno_splice_qc.junction_threshold", errors, allow_empty=True)
        _nonnegative_float(splice_qc_config, "high_margin", "oriongeno_splice_qc.high_margin", errors, allow_empty=True)
        if not run_evidence:
            _required_nonempty(splice_qc_config, "hmm", "oriongeno_splice_qc.hmm", errors)
            if _is_empty(splice_qc_config.get("training_introns")) and _is_empty(
                splice_qc_config.get("training_intron_count")
            ):
                errors.append(
                    "oriongeno_splice_qc requires training_introns or training_intron_count "
                    "when enable_external_evidence_run is false."
                )

    if run_prediction:
        _required_nonempty(config, "checkpoint", "checkpoint", errors)
        for key in ("threads", "mem_mb", "window_task_size"):
            _positive_int(prediction_config, key, f"prediction.{key}", errors)
        if prediction_config.get("window_sizing", "legacy") not in ("legacy", "compact-short", "compact"):
            errors.append("prediction.window_sizing must be one of: legacy, compact-short, compact.")
        _positive_int(prediction_config, "length", "prediction.length", errors)
        _nonnegative_int(prediction_config, "flank", "prediction.flank", errors)
        _auto_or_positive_int(prediction_config, "batch_size", "prediction.batch_size", errors)
        _auto_or_nonnegative_int(
            prediction_config, "hmm_decode_batch", "prediction.hmm_decode_batch", errors
        )
        _optional_nonempty(prediction_config, "devices", "prediction.devices", errors)
        _bool_value(prediction_config.get("output_gene", True), "prediction.output_gene", errors)
        _bool_value(prediction_config.get("output_repeat", False), "prediction.output_repeat", errors)

    if run_evidence:
        _required_any(
            evidence_config,
            ("rnaseq_list", "est"),
            "external_evidence requires at least one transcript input: rnaseq_list or est.",
            errors,
        )
        _positive_int(evidence_config, "threads", "external_evidence.threads", errors)
        _positive_int(
            evidence_config,
            "min_protein_length",
            "external_evidence.min_protein_length",
            errors,
            allow_empty=True,
        )
        _positive_int(
            evidence_config,
            "splice_exon_bases",
            "external_evidence.splice_exon_bases",
            errors,
            allow_empty=True,
        )
        _finite_float(
            evidence_config,
            "wam_fallback_threshold",
            "external_evidence.wam_fallback_threshold",
            errors,
            allow_empty=True,
        )
        _positive_int(evidence_config, "junction_threshold", "external_evidence.junction_threshold", errors)
        junction_stats_config = _mapping(
            evidence_config,
            "junction_read_stats",
            "external_evidence.junction_read_stats",
            errors,
        )
        _bool_value(
            junction_stats_config.get("enabled", JUNCTION_READ_DEFAULTS["enabled"]),
            "external_evidence.junction_read_stats.enabled",
            errors,
        )
        _positive_int(
            junction_stats_config,
            "samtools_threads",
            "external_evidence.junction_read_stats.samtools_threads",
            errors,
            allow_empty=True,
        )
        for key, default in (
            ("unique_mapq_threshold", JUNCTION_READ_DEFAULTS["unique_mapq_threshold"]),
            ("high_mapq_threshold", JUNCTION_READ_DEFAULTS["high_mapq_threshold"]),
        ):
            _nonnegative_int(
                {key: junction_stats_config.get(key, default)},
                key,
                f"external_evidence.junction_read_stats.{key}",
                errors,
            )
            try:
                if int(junction_stats_config.get(key, default)) > 255:
                    errors.append(
                        f"external_evidence.junction_read_stats.{key} must be <= 255."
                    )
            except (TypeError, ValueError):
                pass
        for key, default in (
            ("exclude_duplicates", JUNCTION_READ_DEFAULTS["exclude_duplicates"]),
            ("include_secondary", JUNCTION_READ_DEFAULTS["include_secondary"]),
            ("include_supplementary", JUNCTION_READ_DEFAULTS["include_supplementary"]),
        ):
            _bool_value(
                junction_stats_config.get(key, default),
                f"external_evidence.junction_read_stats.{key}",
                errors,
            )
        _positive_int(evidence_config, "max_intron", "external_evidence.max_intron", errors, allow_empty=True)
        _positive_int(evidence_config, "ploidy", "external_evidence.ploidy", errors, allow_empty=True)
        if "stringtie_extra_args" in evidence_config and not isinstance(
            evidence_config.get("stringtie_extra_args"),
            str,
        ):
            errors.append("external_evidence.stringtie_extra_args must be a string.")
        _bool_value(
            evidence_config.get("bam_require_complete_dictionary", EVIDENCE_DEFAULTS["bam_require_complete_dictionary"]),
            "external_evidence.bam_require_complete_dictionary",
            errors,
        )
        _nonnegative_float(
            evidence_config,
            "stringtie_min_tpm",
            "external_evidence.stringtie_min_tpm",
            errors,
            allow_empty=True,
        )
        _nonnegative_float(
            evidence_config,
            "lncrna_min_tpm",
            "external_evidence.lncrna_min_tpm",
            errors,
            allow_empty=True,
        )
        for flag in ("functional", "run_snap", "partial"):
            _bool_value(evidence_config.get(flag, EVIDENCE_DEFAULTS[flag]), f"external_evidence.{flag}", errors)
        if "blastp_threads" in evidence_config:
            errors.append(
                "external_evidence.blastp_threads is no longer supported; "
                "use external_evidence.tool_threads.diamond."
            )
        _validate_tool_threads(evidence_config.get("tool_threads", {}), errors)
        _validate_tool_memory_mb(evidence_config.get("tool_memory_mb", {}), errors)

    if check_files:
        _validate_existing_inputs(
            config,
            evidence_config,
            splice_qc_config,
            merge_config,
            run_prediction,
            run_evidence,
            run_splice_qc,
            run_model_qc,
            errors,
        )

    return errors


def _mapping(config: Mapping[str, Any], key: str, path: str, errors: list[str]) -> Mapping[str, Any]:
    value = config.get(key, {})
    if value in (None, ""):
        return {}
    if not isinstance(value, Mapping):
        errors.append(f"{path} must be a mapping.")
        return {}
    return value


def _required_nonempty(config: Mapping[str, Any], key: str, path: str, errors: list[str]) -> None:
    if _is_empty(config.get(key)):
        errors.append(f"{path} is required.")


def _optional_nonempty(config: Mapping[str, Any], key: str, path: str, errors: list[str]) -> None:
    if key in config and _is_empty(config.get(key)):
        errors.append(f"{path} must not be empty when configured.")


def _required_any(config: Mapping[str, Any], keys: tuple[str, ...], message: str, errors: list[str]) -> None:
    if not any(not _is_empty(config.get(key)) for key in keys):
        errors.append(message)


def _string_list(config: Mapping[str, Any], key: str, path: str, errors: list[str]) -> None:
    value = config.get(key)
    if _is_empty(value):
        return
    if not isinstance(value, list):
        errors.append(f"{path} must be a list of non-empty strings.")
        return
    for index, item in enumerate(value):
        if not isinstance(item, str) or not item.strip():
            errors.append(f"{path}[{index}] must be a non-empty string.")


def _annotation_source_list(value: Any, path: str, errors: list[str]) -> None:
    if value in (None, ""):
        return
    if not isinstance(value, list):
        errors.append(f"{path} must be a list of strings or mappings with label/path.")
        return
    for index, item in enumerate(value):
        item_path = f"{path}[{index}]"
        if isinstance(item, str):
            if not item.strip():
                errors.append(f"{item_path} must be a non-empty string.")
            if "=" in item and not item.split("=", 1)[1].strip():
                errors.append(f"{item_path} must include a path after '='.")
            continue
        if isinstance(item, Mapping):
            if _is_empty(item.get("path")):
                errors.append(f"{item_path}.path is required.")
            if "label" in item and _is_empty(item.get("label")):
                errors.append(f"{item_path}.label must not be empty when configured.")
            continue
        errors.append(f"{item_path} must be a string or mapping.")


def _positive_int(
    config: Mapping[str, Any],
    key: str,
    path: str,
    errors: list[str],
    *,
    allow_empty: bool = False,
) -> None:
    value = config.get(key)
    if _is_empty(value):
        if allow_empty or key not in config:
            return
        errors.append(f"{path} is required.")
        return
    try:
        parsed = int(value)
    except (TypeError, ValueError):
        errors.append(f"{path} must be a positive integer.")
        return
    if parsed < 1:
        errors.append(f"{path} must be a positive integer.")


def _nonnegative_int(config: Mapping[str, Any], key: str, path: str, errors: list[str]) -> None:
    value = config.get(key)
    if _is_empty(value):
        return
    try:
        parsed = int(value)
    except (TypeError, ValueError):
        errors.append(f"{path} must be a non-negative integer.")
        return
    if parsed < 0:
        errors.append(f"{path} must be a non-negative integer.")


def _auto_or_positive_int(
    config: Mapping[str, Any],
    key: str,
    path: str,
    errors: list[str],
) -> None:
    value = config.get(key)
    if _is_empty(value) or _is_auto(value):
        return
    try:
        parsed = int(value)
    except (TypeError, ValueError):
        errors.append(f"{path} must be a positive integer or 'auto'.")
        return
    if parsed < 1:
        errors.append(f"{path} must be a positive integer or 'auto'.")


def _auto_or_nonnegative_int(
    config: Mapping[str, Any],
    key: str,
    path: str,
    errors: list[str],
) -> None:
    value = config.get(key)
    if _is_empty(value) or _is_auto(value):
        return
    try:
        parsed = int(value)
    except (TypeError, ValueError):
        errors.append(f"{path} must be a non-negative integer or 'auto'.")
        return
    if parsed < 0:
        errors.append(f"{path} must be a non-negative integer or 'auto'.")


def _nonnegative_float(
    config: Mapping[str, Any],
    key: str,
    path: str,
    errors: list[str],
    *,
    allow_empty: bool = False,
) -> None:
    value = config.get(key)
    if _is_empty(value):
        if allow_empty or key not in config:
            return
        errors.append(f"{path} is required.")
        return
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        errors.append(f"{path} must be a non-negative number.")
        return
    if parsed < 0:
        errors.append(f"{path} must be a non-negative number.")


def _positive_float(
    config: Mapping[str, Any],
    key: str,
    path: str,
    errors: list[str],
    *,
    allow_empty: bool = False,
) -> None:
    value = config.get(key)
    if _is_empty(value):
        if allow_empty or key not in config:
            return
        errors.append(f"{path} is required.")
        return
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        errors.append(f"{path} must be a positive number.")
        return
    if not math.isfinite(parsed) or parsed <= 0:
        errors.append(f"{path} must be a positive number.")


def _unit_interval_float(
    config: Mapping[str, Any],
    key: str,
    path: str,
    errors: list[str],
    *,
    allow_empty: bool = False,
) -> None:
    value = config.get(key)
    if _is_empty(value):
        if allow_empty or key not in config:
            return
        errors.append(f"{path} is required.")
        return
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        errors.append(f"{path} must be a number between 0 and 1.")
        return
    if not math.isfinite(parsed) or not 0.0 <= parsed <= 1.0:
        errors.append(f"{path} must be a number between 0 and 1.")


def _finite_float(
    config: Mapping[str, Any],
    key: str,
    path: str,
    errors: list[str],
    *,
    allow_empty: bool = False,
) -> None:
    value = config.get(key)
    if _is_empty(value):
        if allow_empty or key not in config:
            return
        errors.append(f"{path} is required.")
        return
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        errors.append(f"{path} must be a finite number.")
        return
    if not math.isfinite(parsed):
        errors.append(f"{path} must be a finite number.")


def _validate_tool_threads(value: Any, errors: list[str]) -> None:
    if value in (None, ""):
        return
    if not isinstance(value, Mapping):
        errors.append("external_evidence.tool_threads must be a mapping when configured.")
        return
    for name, threads in value.items():
        if name == "blastp":
            errors.append(
                "external_evidence.tool_threads.blastp is no longer supported; "
                "use external_evidence.tool_threads.diamond."
            )
            continue
        if _is_empty(threads):
            errors.append(f"external_evidence.tool_threads.{name} must not be empty.")
            continue
        try:
            parsed = int(threads)
        except (TypeError, ValueError):
            errors.append(f"external_evidence.tool_threads.{name} must be a positive integer.")
            continue
        if parsed < 1:
            errors.append(f"external_evidence.tool_threads.{name} must be a positive integer.")


def _validate_tool_memory_mb(value: Any, errors: list[str]) -> None:
    if value in (None, ""):
        return
    if not isinstance(value, Mapping):
        errors.append("external_evidence.tool_memory_mb must be a mapping when configured.")
        return
    for name, memory_mb in value.items():
        if _is_empty(memory_mb):
            errors.append(f"external_evidence.tool_memory_mb.{name} must not be empty.")
            continue
        try:
            parsed = int(memory_mb)
        except (TypeError, ValueError):
            errors.append(f"external_evidence.tool_memory_mb.{name} must be a positive integer.")
            continue
        if parsed < 1:
            errors.append(f"external_evidence.tool_memory_mb.{name} must be a positive integer.")


def _validate_existing_inputs(
    config: Mapping[str, Any],
    evidence_config: Mapping[str, Any],
    splice_qc_config: Mapping[str, Any],
    merge_config: Mapping[str, Any],
    run_prediction: bool,
    run_evidence: bool,
    run_splice_qc: bool,
    run_model_qc: bool,
    errors: list[str],
) -> None:
    paths: list[tuple[str, Any]] = []
    if run_prediction or run_evidence or run_model_qc:
        paths.append(("genome", config.get("genome")))
    if run_prediction:
        paths.append(("checkpoint", config.get("checkpoint")))
    else:
        paths.append(("oriongeno_gff", config.get("oriongeno_gff")))
    if not run_evidence:
        paths.append(("evidence_gff", config.get("evidence_gff", "results/evidence/oriongeno_evidence.gff")))

    if run_evidence:
        for key in ("rnaseq_list", "est", "proteins", "protein_domain_evidence", "cds", "swissprot", "mito_contigs", "extra_gff"):
            value = evidence_config.get(key)
            if not _is_empty(value):
                paths.append((f"external_evidence.{key}", value))
    if run_splice_qc:
        if not run_evidence:
            paths.append(("oriongeno_splice_qc.hmm", splice_qc_config.get("hmm")))
        for key in ("training_introns",):
            value = splice_qc_config.get(key)
            if not _is_empty(value):
                paths.append((f"oriongeno_splice_qc.{key}", value))
    for key in (
        "trusted_annotations",
        "candidate_annotations",
        "utr_annotations",
        "rna_transcripts",
        "rna_junction_stats",
        "protein_alignments",
    ):
        for index, item in enumerate(merge_config.get(key, []) or []):
            label = f"evidence_merge.{key}[{index}]"
            if isinstance(item, Mapping):
                paths.append((f"{label}.path", item.get("path")))
            elif isinstance(item, str):
                paths.append((label, item.split("=", 1)[1] if "=" in item else item))
    if not _is_empty(merge_config.get("splice_qc_scores")):
        paths.append(("evidence_merge.splice_qc_scores", merge_config.get("splice_qc_scores")))
    for label, path in paths:
        if _is_empty(path) or _is_remote_path(path):
            continue
        if not os.path.exists(os.fspath(path)):
            errors.append(f"{label} does not exist: {path}")
