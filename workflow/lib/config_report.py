"""Build the resolved workflow configuration report."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

from oriongeno import __version__
from oriongeno.evidence_tools.config import EVIDENCE_DEFAULTS, JUNCTION_READ_DEFAULTS
from oriongeno.merge.config import CODING_QC_DEFAULTS, MERGE_DEFAULTS
from oriongeno.pseudogene_config import resolve_pseudogene_config
from oriongeno.merge_modes import MERGE_MODE_ORIGINAL, normalize_merge_mode
from workflow.lib.config_validation import validate_config
from workflow.lib.config_values import _coerce_bool


def build_config_report(config: Mapping[str, Any]) -> dict[str, Any]:
    """Build a small reproducibility report for each workflow run."""
    evidence_config = config.get("external_evidence", {})
    if not isinstance(evidence_config, Mapping):
        evidence_config = {}
    try:
        pseudogene_options = resolve_pseudogene_config(evidence_config.get("pseudogene", {}))
    except ValueError as exc:
        pseudogene_options = {"error": str(exc)}
    prediction_config = config.get("prediction", {})
    if not isinstance(prediction_config, Mapping):
        prediction_config = {}
    splice_qc_config = config.get("oriongeno_splice_qc", {})
    if not isinstance(splice_qc_config, Mapping):
        splice_qc_config = {}
    merge_config = config.get("evidence_merge", {})
    if not isinstance(merge_config, Mapping):
        merge_config = {}
    junction_stats_config = evidence_config.get("junction_read_stats", {})
    if not isinstance(junction_stats_config, Mapping):
        junction_stats_config = {}

    run_prediction = _coerce_bool(config.get("enable_oriongeno_prediction", False))
    run_evidence = _coerce_bool(config.get("enable_external_evidence_run", False))
    run_splice_qc = _coerce_bool(splice_qc_config.get("enabled", run_evidence))
    model_qc_config = config.get("oriongeno_model_qc", {}) or {}
    run_model_qc = _coerce_bool(model_qc_config.get("enabled", CODING_QC_DEFAULTS["enabled"]))
    evidence_gff = (
        evidence_config.get(
            "output_gff",
            config.get("evidence_gff", "results/evidence/oriongeno_evidence.gff"),
        )
        if run_evidence
        else config.get("evidence_gff", "results/evidence/oriongeno_evidence.gff")
    )
    merged_output = config.get("merged_output", "")
    merge_provenance_tsv = (
        merge_config.get("provenance_tsv")
        or (f"{merged_output}.provenance.tsv" if merged_output else "")
    )
    merge_run_manifest = (
        merge_config.get("run_manifest")
        or (f"{merged_output}.run_manifest.json" if merged_output else "")
    )

    return {
        "oriongeno_version": __version__,
        "base_dir": config.get("base_dir", ""),
        "memory_mb": config.get("memory_mb", "auto"),
        "enabled_stages": {
            "oriongeno_prediction": run_prediction,
            "external_evidence": run_evidence,
            "oriongeno_splice_qc": run_splice_qc,
            "oriongeno_model_qc": run_model_qc,
            "final_merge": True,
        },
        "validation": {
            "validate_input_files": _coerce_bool(config.get("validate_input_files", False)),
            "errors": validate_config(config),
        },
        "runtime": {
            "runner": config.get("runner", "python"),
            "env_prefix": config.get("env_prefix", ""),
            "threads": config.get("threads", EVIDENCE_DEFAULTS["threads"]),
            "external_evidence_threads": evidence_config.get("threads", config.get("threads", EVIDENCE_DEFAULTS["threads"])),
            "tool_threads": dict(evidence_config.get("tool_threads", {}) or {}),
            "tool_memory_mb": dict(evidence_config.get("tool_memory_mb", {}) or {}),
        },
        "inputs": {
            "genome": config.get("genome", ""),
            "checkpoint": config.get("checkpoint", ""),
            "rnaseq_list": evidence_config.get("rnaseq_list", ""),
            "est": evidence_config.get("est", ""),
            "proteins": evidence_config.get("proteins", ""),
            "protein_domain_evidence": evidence_config.get("protein_domain_evidence", ""),
            "cds": evidence_config.get("cds", ""),
            "swissprot": evidence_config.get("swissprot", ""),
            "mito_contigs": evidence_config.get("mito_contigs", ""),
            "extra_gff": evidence_config.get("extra_gff", ""),
        },
        "outputs": {
            "oriongeno_gff": config.get("oriongeno_gff", ""),
            "evidence_gff": evidence_gff,
            "evidence_proteins": evidence_config.get(
                "output_proteins",
                "results/evidence/oriongeno_evidence.proteins.fasta",
            ),
            "evidence_transcripts": evidence_config.get(
                "output_transcripts",
                "results/evidence/oriongeno_evidence.transcripts.fasta",
            ),
            "pseudogene_candidates": evidence_config.get(
                "pseudogene_candidates",
                "results/evidence/oriongeno_evidence.pseudogene_candidates.tsv",
            ),
            "evidence_summary": evidence_config.get(
                "summary",
                "results/evidence/oriongeno_evidence.summary.json",
            ),
            "merged_output": merged_output,
            "merge_summary": config.get("merge_summary", ""),
            "merge_decision_summary": merge_config.get("decision_summary", ""),
            "merge_provenance_tsv": merge_provenance_tsv,
            "merge_run_manifest": merge_run_manifest,
            "workflow_report": config.get("workflow_report", "logs/workflow_config.json"),
            "environment_report": config.get("environment_report", "logs/workflow_environment.tsv"),
            "benchmark_summary": config.get("benchmark_summary", "logs/benchmark_summary.tsv"),
            "failure_diagnostics": config.get("failure_diagnostics", "logs/failure_diagnostics.md"),
            "oriongeno_splice_qc_scores": splice_qc_config.get(
                "scores",
                "logs/oriongeno_prediction_splice_scores.tsv",
            ),
            "oriongeno_splice_qc_summary": splice_qc_config.get(
                "summary",
                "logs/oriongeno_prediction_splice_score_summary.tsv",
            ),
            "oriongeno_splice_qc_annotated_gff": splice_qc_config.get(
                "annotated_gff",
                "results/oriongeno/oriongeno_prediction.splice_scored.gff",
            ),
        },
        "oriongeno_model_qc": {
            "enabled": run_model_qc,
            "min_cds_nt": model_qc_config.get("min_cds_nt", CODING_QC_DEFAULTS["min_cds_nt"]),
            "require_start_codon": _coerce_bool(
                model_qc_config.get("require_start_codon", CODING_QC_DEFAULTS["require_start_codon"])
            ),
            "require_stop_codon": _coerce_bool(
                model_qc_config.get("require_stop_codon", CODING_QC_DEFAULTS["require_stop_codon"])
            ),
            "repair_with_evidence": _coerce_bool(
                model_qc_config.get("repair_with_evidence", CODING_QC_DEFAULTS["repair_with_evidence"])
            ),
            "drop_unrepaired": _coerce_bool(
                model_qc_config.get("drop_unrepaired", CODING_QC_DEFAULTS["drop_unrepaired"])
            ),
            "replacement_min_overlap": model_qc_config.get(
                "replacement_min_overlap", CODING_QC_DEFAULTS["replacement_min_overlap"]
            ),
        },
        "prediction": {
            "threads": prediction_config.get("threads", 4),
            "mem_mb": prediction_config.get("mem_mb", 16000),
            "window_sizing": prediction_config.get("window_sizing", "legacy"),
            "window_task_size": prediction_config.get("window_task_size", 32),
            "devices": prediction_config.get("devices", ""),
            "length": prediction_config.get("length", ""),
            "flank": prediction_config.get("flank", ""),
            "batch_size": prediction_config.get("batch_size", ""),
            "hmm_decode_batch": prediction_config.get("hmm_decode_batch", ""),
            "output_gene": _coerce_bool(prediction_config.get("output_gene", True)),
            "output_repeat": _coerce_bool(prediction_config.get("output_repeat", False)),
            "gene_filter_mode": prediction_config.get("gene_filter_mode", ""),
            "species_name": prediction_config.get("species_name", ""),
        },
        "external_evidence": {
            "pseudogene": pseudogene_options,
            "work_dir": evidence_config.get("work_dir", EVIDENCE_DEFAULTS["work_dir"]),
            "stage_log_dir": evidence_config.get("stage_log_dir", EVIDENCE_DEFAULTS["stage_log_dir"]),
            "functional": _coerce_bool(evidence_config.get("functional", EVIDENCE_DEFAULTS["functional"])),
            "run_snap": _coerce_bool(evidence_config.get("run_snap", EVIDENCE_DEFAULTS["run_snap"])),
            "partial": _coerce_bool(evidence_config.get("partial", EVIDENCE_DEFAULTS["partial"])),
            "stringtie_extra_args": evidence_config.get("stringtie_extra_args", EVIDENCE_DEFAULTS["stringtie_extra_args"]),
            "bam_require_complete_dictionary": _coerce_bool(
                evidence_config.get("bam_require_complete_dictionary", EVIDENCE_DEFAULTS["bam_require_complete_dictionary"])
            ),
            "junction_read_stats": {
                "enabled": _coerce_bool(junction_stats_config.get("enabled", JUNCTION_READ_DEFAULTS["enabled"])),
                "samtools_threads": junction_stats_config.get("samtools_threads", JUNCTION_READ_DEFAULTS["samtools_threads"]),
                "unique_mapq_threshold": junction_stats_config.get(
                    "unique_mapq_threshold", JUNCTION_READ_DEFAULTS["unique_mapq_threshold"]
                ),
                "high_mapq_threshold": junction_stats_config.get(
                    "high_mapq_threshold", JUNCTION_READ_DEFAULTS["high_mapq_threshold"]
                ),
                "exclude_duplicates": _coerce_bool(
                    junction_stats_config.get("exclude_duplicates", JUNCTION_READ_DEFAULTS["exclude_duplicates"])
                ),
                "include_secondary": _coerce_bool(
                    junction_stats_config.get("include_secondary", JUNCTION_READ_DEFAULTS["include_secondary"])
                ),
                "include_supplementary": _coerce_bool(
                    junction_stats_config.get("include_supplementary", JUNCTION_READ_DEFAULTS["include_supplementary"])
                ),
            },
        },
        "oriongeno_splice_qc": {
            "enabled": run_splice_qc,
            "hmm": splice_qc_config.get("hmm", ""),
            "training_introns": splice_qc_config.get("training_introns", ""),
            "training_intron_count": splice_qc_config.get("training_intron_count", ""),
            "junction_threshold": splice_qc_config.get(
                "junction_threshold",
                evidence_config.get("junction_threshold", EVIDENCE_DEFAULTS["junction_threshold"]),
            ),
            "high_margin": splice_qc_config.get("high_margin", 4),
        },
        "evidence_merge": {
            "automatic_features": bool(merge_config.get("_auto_merge_features", False)),
            "feature_work_dir": merge_config.get("feature_work_dir", ""),
            "merge_model": merge_config.get("merge_model", ""),
            "merge_features": merge_config.get("merge_features", ""),
            "merge_features_manifest": merge_config.get("merge_features_manifest", ""),
            "mode": normalize_merge_mode(
                merge_config.get("mode", MERGE_MODE_ORIGINAL)
            ),
            "candidate_min_support_sources": merge_config.get(
                "candidate_min_support_sources",
                MERGE_DEFAULTS["candidate_min_support_sources"],
            ),
            "trusted_annotations": merge_config.get("trusted_annotations", []),
            "candidate_annotations": merge_config.get("candidate_annotations", []),
            "candidate_processing": merge_config.get("candidate_processing", "rules"),
            "utr_annotations": merge_config.get("utr_annotations", []),
            "rna_transcripts": merge_config.get("rna_transcripts", []),
            "rna_junction_stats": merge_config.get("rna_junction_stats", []),
            "protein_alignments": merge_config.get("protein_alignments", []),
            "splice_qc_scores": merge_config.get("splice_qc_scores", ""),
            "decision_summary": merge_config.get("decision_summary", ""),
            "provenance_tsv": merge_provenance_tsv,
            "attributes_tsv": f"{merged_output}.attributes.tsv" if merged_output else "",
            "run_manifest": merge_run_manifest,
            "decision_min_score": merge_config.get("decision_min_score", ""),
            "trusted_prior": merge_config.get("trusted_prior", MERGE_DEFAULTS["trusted_prior"]),
            "rna_span_bonus": merge_config.get("rna_span_bonus", MERGE_DEFAULTS["rna_span_bonus"]),
            "rna_full_splice_bonus": merge_config.get("rna_full_splice_bonus", MERGE_DEFAULTS["rna_full_splice_bonus"]),
            "rna_partial_splice_max_bonus": merge_config.get(
                "rna_partial_splice_max_bonus", MERGE_DEFAULTS["rna_partial_splice_max_bonus"]
            ),
            "protein_exact_cds_bonus": merge_config.get(
                "protein_exact_cds_bonus", MERGE_DEFAULTS["protein_exact_cds_bonus"]
            ),
            "protein_partial_intron_max_bonus": merge_config.get(
                "protein_partial_intron_max_bonus", MERGE_DEFAULTS["protein_partial_intron_max_bonus"]
            ),
            "cross_source_exact_cds_bonus": merge_config.get(
                "cross_source_exact_cds_bonus", MERGE_DEFAULTS["cross_source_exact_cds_bonus"]
            ),
            "utr_bonus": merge_config.get("utr_bonus", MERGE_DEFAULTS["utr_bonus"]),
            "splice_high_bonus": merge_config.get("splice_high_bonus", MERGE_DEFAULTS["splice_high_bonus"]),
            "splice_medium_bonus": merge_config.get("splice_medium_bonus", MERGE_DEFAULTS["splice_medium_bonus"]),
            "splice_low_penalty": merge_config.get("splice_low_penalty", MERGE_DEFAULTS["splice_low_penalty"]),
            "splice_unscored_penalty": merge_config.get(
                "splice_unscored_penalty", MERGE_DEFAULTS["splice_unscored_penalty"]
            ),
            "splice_hard_drop_low": merge_config.get("splice_hard_drop_low", MERGE_DEFAULTS["splice_hard_drop_low"]),
            "rna_splice_rescues_low": merge_config.get("rna_splice_rescues_low", MERGE_DEFAULTS["rna_splice_rescues_low"]),
            "model_splice_rescues_low": merge_config.get(
                "model_splice_rescues_low",
                MERGE_DEFAULTS["model_splice_rescues_low"],
            ),
        },
    }
