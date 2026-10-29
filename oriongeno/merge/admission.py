"""Apply per-transcript admission, rescue, and rejection gates."""

from __future__ import annotations

from .constants import (
    SOURCE_ROLE_CANDIDATE,
    SOURCE_ROLE_UTR,
)
from .selection_coding import attach_coding_metrics
from .transcripts import (
    transcript_ref_key,
)
from .predictions import is_prediction_source


def admit_transcript(ref, metrics, selected, coding, policy, *, learned=None):
    key = transcript_ref_key(ref)
    candidate_min_support_sources = policy.candidate_min_support_sources
    min_score = policy.decision_min_score
    gating = policy.decision_gating
    coding_qc = policy.oriongeno_coding_qc
    coding_qc_replacements = coding.replacements
    annotation_class, coding_result, replacement, replacement_origins, repair = (
        attach_coding_metrics(ref, metrics, coding)
    )
    candidate_required_independent_sources = max(
        1,
        candidate_min_support_sources - 1,
    )
    candidate_exact_cds_support = (
        int(metrics.get("evidence_independent_source_count", 0))
        >= candidate_required_independent_sources
    )
    candidate_rna_structure_support = bool(metrics.get("rna_splice_support")) and (
        int(metrics.get("intron_count", 0)) >= gating.candidate_rna_min_introns
    )
    candidate_strong_structure_support = (
        candidate_exact_cds_support or candidate_rna_structure_support
    )
    candidate_structure_hard_drop = (
        ref.source.role == SOURCE_ROLE_CANDIDATE and ref.source.prediction is not True
        and not candidate_strong_structure_support
    )
    metrics["candidate_exact_cds_support"] = candidate_exact_cds_support
    metrics["candidate_required_independent_sources"] = candidate_required_independent_sources
    metrics["candidate_rna_structure_support"] = candidate_rna_structure_support
    metrics["candidate_strong_structure_support"] = candidate_strong_structure_support
    is_low_conf = str(metrics.get("splice_qc_confidence", "")) == "low"
    low_conf_rescued_by_rna = (
        is_low_conf and gating.rna_splice_rescues_low and bool(metrics.get("rna_splice_support"))
    )
    metrics["rna_splice_low_rescue"] = low_conf_rescued_by_rna
    hard_drop_low_conf = gating.hard_drop_low and is_low_conf and not low_conf_rescued_by_rna
    # Model-splice rescue: an OrionGeno-predicted transcript whose splice
    # structure the model confirms (splice_qc == "high") is kept even without
    # RNA/protein support and below the score threshold.  Recovers the
    # low-expression genes that RNA-seq/StringTie never covered.
    is_high_conf = str(metrics.get("splice_qc_confidence", "")) == "high"
    model_high_rescue = (
        gating.model_splice_rescues_low
        and is_high_conf
        and ref.source.role != SOURCE_ROLE_UTR
        and is_prediction_source(ref.source)
        and not bool(metrics.get("rna_support"))
        and not bool(metrics.get("protein_support"))
        and float(metrics["decision_score"]) < min_score
    )
    metrics["model_splice_high_rescue"] = model_high_rescue
    coding_qc_failed = coding_result is not None and coding_result.status == "fail"
    is_coding_qc_replacement = bool(replacement_origins)
    coding_prefix = "prediction" if ref.source.prediction is True and ref.source.order != 0 else "oriongeno"
    if coding_qc_failed and coding_qc.drop_unrepaired:
        metrics["action"] = "drop"
        if replacement is not None:
            metrics["reason"] = coding_prefix + "_coding_qc_replaced"
        else:
            metrics["reason"] = coding_prefix + "_coding_qc_unrepaired"
    elif repair is not None:
        selected.add(key)
        metrics["action"] = "select"
        metrics["reason"] = coding_prefix + "_coding_qc_repaired"
    elif is_coding_qc_replacement:
        selected.add(key)
        metrics["action"] = "select"
        replacement_classes = sorted(
            {coding_qc_replacements[origin_key][1] for origin_key in replacement_origins}
        )
        metrics["coding_qc_replacement_class"] = ",".join(replacement_classes)
        metrics["reason"] = "oriongeno_coding_qc_" + "_".join(replacement_classes) + "_replacement"
    elif learned is not None and learned.applies(ref, coding_result, repair):
        # This branch precedes all manual score gates, regardless of exon count.
        # External/shared/repaired structures retain the frozen structural policy.
        learned.admit(ref, metrics, selected)
    elif annotation_class and ref.source.role != SOURCE_ROLE_UTR:
        selected.add(key)
        metrics["action"] = "select"
        metrics["reason"] = f"declared_{annotation_class}"
    elif (
        ref.source.role != SOURCE_ROLE_UTR
        and float(metrics["decision_score"]) >= min_score
        and not hard_drop_low_conf
        and not candidate_structure_hard_drop
    ):
        selected.add(key)
        metrics["action"] = "select"
        metrics["reason"] = (
            "rna_splice_rescue_score_pass" if low_conf_rescued_by_rna else "decision_score_pass"
        )
    elif model_high_rescue:
        selected.add(key)
        metrics["action"] = "select"
        metrics["reason"] = "model_splice_high_rescue"
    elif hard_drop_low_conf:
        metrics["action"] = "drop"
        metrics["reason"] = "splice_low_hard_drop"
    elif candidate_structure_hard_drop:
        metrics["action"] = "drop"
        metrics["reason"] = "candidate_structure_support_below_minimum"
    else:
        metrics["action"] = "drop"
        metrics["reason"] = "decision_score_below_threshold"
