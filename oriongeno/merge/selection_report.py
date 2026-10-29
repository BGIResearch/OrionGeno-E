"""Finalize decision rows and summarize selection statistics."""

from __future__ import annotations

from .constants import (
    SOURCE_ROLES,
)
from .scoring import (
    decision_confidence_tier,
)
from .transcripts import (
    transcript_ref_key,
)
from .predictions import is_prediction_source


def finalize_decision_rows(sources, refs, metrics_by_key, selected):
    selected_by_source: dict[str, set[str]] = {source.key: set() for source in sources}
    decision_rows: list[dict[str, object]] = []
    for ref in sorted(
        refs,
        key=lambda item: (item.source.order, item.source.key, item.transcript.transcript_id),
    ):
        key = transcript_ref_key(ref)
        metrics = metrics_by_key[key]
        is_selected = key in selected
        is_deferred_model = (
            not is_selected
            and metrics.get("reason") == "decision_score_below_threshold"
            and is_prediction_source(ref.source)
            and not bool(metrics.get("rna_support"))
            and not bool(metrics.get("protein_support"))
            and not bool(metrics.get("cross_source_cds_support"))
            and metrics.get("splice_qc_confidence") != "low"
        )
        if is_deferred_model:
            metrics["reason"] = "model_only_deferred"
        metrics["selected"] = str(is_selected).lower()
        metrics["confidence_tier"] = decision_confidence_tier(
            metrics,
            selected=is_selected,
        )
        if is_selected:
            selected_by_source[ref.source.key].add(ref.transcript.transcript_id)
        decision_rows.append(metrics)

    return selected_by_source, decision_rows


def summarize_selection(refs, selected, decision_rows, coding, arbitration, evidence, policy):
    locus_clusters, same_cds_duplicates_dropped, utr_decorations, exact_cds_hybrid_attributions = (
        arbitration
    )
    min_score = policy.decision_min_score
    gating = policy.decision_gating
    coding_qc = policy.oriongeno_coding_qc
    coding_qc_repairs = coding.repairs
    coding_qc_by_key = coding.results
    coding_qc_replacements = coding.replacements
    prediction_qc = {}
    if evidence.prediction_scope:
        for ref in refs:
            if not ref.source.prediction or ref.source.key in prediction_qc:
                continue
            key = ref.source.key
            results = {k: result for k, result in coding.results.items() if k[0] == key}
            prediction_qc[key] = {
                "source_label": ref.source.label,
                "passed": sum(result.status == "pass" for result in results.values()),
                "failed": sum(result.status == "fail" for result in results.values()),
                "repaired": sum(k[0] == key for k in coding.repairs),
                "replaced": sum(k[0] == key for k in coding.replacements),
            }
        primary = {ref.source.key for ref in refs if ref.source.order == 0}
        coding_qc_repairs = {key: value for key, value in coding_qc_repairs.items() if key[0] in primary}
        coding_qc_by_key = {key: value for key, value in coding_qc_by_key.items() if key[0] in primary}
        coding_qc_replacements = {key: value for key, value in coding_qc_replacements.items() if key[0] in primary}
    selected_count_by_role = {
        role: sum(
            1 for ref in refs if ref.source.role == role and transcript_ref_key(ref) in selected
        )
        for role in sorted(SOURCE_ROLES)
    }
    dropped_count_by_role = {
        role: sum(
            1 for ref in refs if ref.source.role == role and transcript_ref_key(ref) not in selected
        )
        for role in sorted(SOURCE_ROLES)
    }
    confidence_tier_counts = {
        tier: sum(1 for row in decision_rows if row.get("confidence_tier") == tier)
        for tier in ("high", "medium", "supported", "deferred", "rejected")
    }
    support_level_counts = {
        "protein_alignment": {
            level: sum(1 for row in decision_rows if row.get("protein_alignment_level") == level)
            for level in ("no_cds_overlap", "cds_overlap", "exact_cds")
        },
        "rna": {
            level: sum(1 for row in decision_rows if row.get("rna_support_level") == level)
            for level in ("none", "span", "partial_splice", "complete_splice")
        },
        "protein": {
            level: sum(1 for row in decision_rows if row.get("protein_support_level") == level)
            for level in ("none", "partial_intron", "exact_cds")
        },
    }
    contribution_columns = (
        "source_prior_score_contribution",
        "rna_score_contribution",
        "protein_score_contribution",
        "cross_source_score_contribution",
        "utr_score_contribution",
        "splice_score_contribution",
    )
    score_contribution_totals = {
        column: round(sum(float(row.get(column, 0.0)) for row in decision_rows), 3)
        for column in contribution_columns
    }
    integration_stats: dict[str, object] = {
        "merge_mode": policy.mode,
        "decision_min_score": min_score,
        "selected_transcripts_by_role": selected_count_by_role,
        "dropped_transcripts_by_role": dropped_count_by_role,
        "selected_transcripts": sum(selected_count_by_role.values()),
        "dropped_transcripts": sum(dropped_count_by_role.values()),
        "confidence_tier_counts": confidence_tier_counts,
        "deferred_transcripts": confidence_tier_counts["deferred"],
        "rejected_transcripts": confidence_tier_counts["rejected"],
        "support_level_counts": support_level_counts,
        "score_contribution_totals": score_contribution_totals,
        "decision_loci": len(locus_clusters),
        "same_cds_duplicates_dropped": same_cds_duplicates_dropped,
        "utr_decorations": utr_decorations,
        "exact_cds_hybrid_attributions": exact_cds_hybrid_attributions,
        "decision_registry_rows": len(decision_rows),
        "rna_evidence_introns": len(evidence.rna_introns),
        "rna_evidence_spans": len(evidence.rna_spans),
        "rna_splice_rescues_low": gating.rna_splice_rescues_low,
        "candidate_strong_structure_gate": True,
        "candidate_rna_min_introns": gating.candidate_rna_min_introns,
        "candidate_structure_hard_drops": sum(
            1
            for row in decision_rows
            if row.get("reason") == "candidate_structure_support_below_minimum"
        ),
        "declared_annotation_transcripts_selected": sum(
            1
            for row in decision_rows
            if row.get("selected") == "true" and row.get("annotation_class")
        ),
        "model_splice_rescues_low": gating.model_splice_rescues_low,
        "model_splice_high_rescues": sum(
            1
            for row in decision_rows
            if row.get("selected") == "true" and row.get("model_splice_high_rescue")
        ),
        "oriongeno_coding_qc_enabled": coding_qc.enabled,
        "oriongeno_coding_qc_repair_enabled": (
            coding_qc.enabled and coding_qc.repair_with_evidence
        ),
        "oriongeno_coding_qc_initial_failed": (
            len(coding_qc_repairs)
            + sum(1 for result in coding_qc_by_key.values() if result.status == "fail")
        ),
        "oriongeno_coding_qc_repaired": len(coding_qc_repairs),
        "oriongeno_coding_qc_passed": sum(
            1 for result in coding_qc_by_key.values() if result.status == "pass"
        ),
        "oriongeno_coding_qc_failed": sum(
            1 for result in coding_qc_by_key.values() if result.status == "fail"
        ),
        "oriongeno_coding_qc_replaced": len(coding_qc_replacements),
        "oriongeno_coding_qc_unrepaired": sum(
            1
            for key, result in coding_qc_by_key.items()
            if result.status == "fail" and key not in coding_qc_replacements
        ),
        "oriongeno_coding_qc_replacement_classes": {
            replacement_class: sum(
                1
                for _replacement_key, current_class in coding_qc_replacements.values()
                if current_class == replacement_class
            )
            for replacement_class in ("protein_coding", "pseudogene", "noncoding_rna")
        },
        "protein_evidence_cds_signatures": len(evidence.protein_cds),
        "protein_evidence_introns": len(evidence.protein_introns),
        "splice_qc_transcripts": len(evidence.splice_qc),
    }
    if evidence.prediction_scope:
        integration_stats.update(candidate_processing="full", prediction_coding_qc_by_source=prediction_qc,
                                 splice_qc_transcripts=len(evidence.prediction_splice_qc))
    return integration_stats
