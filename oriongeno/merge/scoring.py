"""Compute transcript support scores and confidence tiers."""

from __future__ import annotations

from ..evidence_tools.junction_read_stats import transcript_junction_metrics
from .annotation import (
    prefix_one_identifier,
)
from .config import (
    DEFAULT_DECISION_GATING,
    DecisionGating,
)
from .constants import (
    PSEUDOGENE_CDS_CONFLICT,
    SOURCE_ROLE_TRUSTED,
)
from .evidence import (
    find_protein_cds_overlap_records,
    find_rna_span_records,
    rna_span_supports_transcript,
)
from .models import (
    DecisionEvidenceIndex,
    EvidenceRecordRef,
    TranscriptRef,
)
from .provenance import (
    evidence_relationship,
    label_text,
    record_ids,
    record_support_fractions,
    stable_provenance_id,
)
from .transcripts import (
    phase_signature_text,
    signature_text,
    transcript_has_utr,
    transcript_intron_set,
    transcript_intron_signature,
    transcript_orf_signature,
    transcript_phase_signature,
    transcript_ref_key,
)
from .predictions import is_prediction_source


def decision_metrics_for_ref(
    ref: TranscriptRef,
    *,
    source_cds_support: dict[tuple[tuple[str, str, int, int], ...], set[str]],
    source_cds_records: dict[tuple[tuple[str, str, int, int], ...], set[EvidenceRecordRef]],
    source_intron_support: dict[tuple[tuple[str, str, int, int], ...], set[str]],
    source_labels: dict[str, str],
    evidence: DecisionEvidenceIndex,
    gating: DecisionGating = DEFAULT_DECISION_GATING,
) -> dict[str, object]:
    transcript = ref.transcript
    cds_signature = transcript_orf_signature(transcript)
    cds_phase_signature = transcript_phase_signature(transcript)
    intron_signature = transcript_intron_signature(transcript)
    introns = transcript_intron_set(transcript)
    junction_metrics = (
        transcript_junction_metrics(introns, evidence.rna_junction_stats)
        if evidence.rna_junction_stats_available
        else transcript_junction_metrics([], {})
    )

    cds_labels: set[str] = set()
    annotation_cds_support_keys: set[str] = set()
    protein_cds_labels: set[str] = set()
    annotation_cds_records: set[EvidenceRecordRef] = set()
    protein_cds_records: set[EvidenceRecordRef] = set()
    if cds_signature is not None:
        annotation_cds_support_keys.update(source_cds_support.get(cds_signature, set()))
        annotation_cds_records.update(source_cds_records.get(cds_signature, set()))
        cds_labels.update(
            source_labels[source_key]
            for source_key in annotation_cds_support_keys
            if source_key in source_labels
        )
        protein_cds_labels.update(evidence.protein_cds.get(cds_signature, set()))
        protein_cds_records.update(evidence.protein_cds_records.get(cds_signature, set()))
        cds_labels.update(protein_cds_labels)

    independent_annotation_cds_support_keys = {
        source_key for source_key in annotation_cds_support_keys if source_key != ref.source.key
    }
    if evidence.prediction_scope:
        own_vote = evidence.source_vote_groups.get(ref.source.key)
        independent_annotation_cds_support_keys = {
            key for key in independent_annotation_cds_support_keys
            if evidence.source_vote_groups.get(key, key) != own_vote
        }
    cross_source_cds_support = bool(independent_annotation_cds_support_keys)
    protein_cds_support = bool(protein_cds_labels)
    nonredundant_annotation_cds_support_keys = set(independent_annotation_cds_support_keys)
    if protein_cds_support:
        # The primary Evidence annotation is synthesized from the raw RNA/protein
        # inputs. When an exact raw protein CDS is already present, its matching
        # Evidence model is not another independent vote for an OrionGeno model.
        nonredundant_annotation_cds_support_keys = {
            source_key
            for source_key in nonredundant_annotation_cds_support_keys
            if not source_key.endswith("evidence")
        }
    cross_source_exact_cds_score_support = bool(nonredundant_annotation_cds_support_keys)
    cds_support_source_count = len(annotation_cds_support_keys) + len(protein_cds_labels)
    evidence_independent_source_count = len(nonredundant_annotation_cds_support_keys) + len(
        protein_cds_labels
    )
    if evidence.prediction_scope:
        cds_support_source_count = len({
            evidence.source_vote_groups.get(key, key) for key in annotation_cds_support_keys
        }) + len(protein_cds_labels)
        evidence_independent_source_count = len({
            evidence.source_vote_groups.get(key, key) for key in nonredundant_annotation_cds_support_keys
        }) + len(protein_cds_labels)

    supported_introns = 0
    rna_supported_introns = 0
    protein_supported_introns = 0
    intron_labels: set[str] = set()
    rna_intron_supported = False
    protein_intron_supported = False
    for intron in introns:
        labels_for_intron = set()
        rna_labels_for_intron = evidence.rna_introns.get(intron, set())
        labels_for_intron.update(rna_labels_for_intron)
        labels_for_intron.update(evidence.protein_introns.get(intron, set()))
        if labels_for_intron:
            supported_introns += 1
            intron_labels.update(labels_for_intron)
        if rna_labels_for_intron:
            rna_supported_introns += 1
            rna_intron_supported = True
        if evidence.protein_introns.get(intron):
            protein_intron_supported = True
            protein_supported_introns += 1

    if intron_signature is not None:
        intron_labels.update(
            source_labels[source_key]
            for source_key in source_intron_support.get(intron_signature, set())
            if source_key in source_labels and source_key != ref.source.key
        )

    intron_support_fraction = None if not introns else supported_introns / len(introns)
    rna_splice_support_fraction = None if not introns else rna_supported_introns / len(introns)
    protein_intron_support_fraction = (
        None if not introns else protein_supported_introns / len(introns)
    )
    rna_splice_support = bool(introns) and rna_supported_introns == len(introns)
    rna_exact_chain_records = set(
        evidence.rna_intron_chains.get(intron_signature, set())
        if intron_signature is not None
        else set()
    )
    rna_record_fractions = record_support_fractions(
        introns,
        evidence.rna_intron_records,
    )
    protein_record_fractions = record_support_fractions(
        introns,
        evidence.protein_intron_records,
    )
    rna_span_supported, rna_utr_supported, rna_span_labels = rna_span_supports_transcript(
        transcript,
        evidence,
    )
    rna_span_record_matches = find_rna_span_records(transcript, evidence)

    protein_support = protein_cds_support or protein_intron_supported
    protein_overlap_records = find_protein_cds_overlap_records(transcript, evidence)
    best_protein = min(
        protein_overlap_records,
        key=lambda record: (
            -protein_overlap_records[record][1], -protein_overlap_records[record][2],
            record.source_key, record.transcript_id,
        ),
        default=None,
    )
    best_overlap = protein_overlap_records.get(best_protein, (0, 0.0, 0.0))
    rna_support = rna_intron_supported or rna_span_supported
    utr_support = transcript_has_utr(transcript) or rna_utr_supported
    splice_qc = (
        evidence.prediction_splice_qc.get(transcript_ref_key(ref), {})
        if evidence.prediction_scope else evidence.splice_qc.get(transcript.transcript_id, {})
    )
    splice_confidence = splice_qc.get("confidence", "")

    if rna_splice_support:
        rna_support_level = "complete_splice"
        rna_score_contribution = gating.rna_full_splice_bonus
    elif rna_intron_supported:
        rna_support_level = "partial_splice"
        rna_score_contribution = gating.rna_partial_splice_max_bonus * float(
            rna_splice_support_fraction or 0.0
        )
    elif rna_span_supported:
        rna_support_level = "span"
        rna_score_contribution = gating.rna_span_bonus
    else:
        rna_support_level = "none"
        rna_score_contribution = 0.0

    if protein_cds_support:
        protein_support_level = "exact_cds"
        protein_score_contribution = gating.protein_exact_cds_bonus
    elif protein_intron_supported:
        protein_support_level = "partial_intron"
        protein_score_contribution = gating.protein_partial_intron_max_bonus * float(
            protein_intron_support_fraction or 0.0
        )
    else:
        protein_support_level = "none"
        protein_score_contribution = 0.0

    source_prior_score_contribution = (
        gating.trusted_prior if ref.source.role == SOURCE_ROLE_TRUSTED or ref.source.prediction is True else 0.0
    )
    cross_source_score_contribution = (
        gating.cross_source_exact_cds_bonus if cross_source_exact_cds_score_support else 0.0
    )
    utr_score_contribution = gating.utr_bonus if utr_support else 0.0
    splice_score_contribution = 0.0
    if splice_confidence in {"training_insufficient", "training_unknown"}:
        # Unreliable training is not evidence against (or for) this transcript.
        # Preserve the raw score in the QC report, without scoring or low gating.
        splice_score_contribution = 0.0
    elif splice_confidence == "high":
        splice_score_contribution = gating.splice_high_bonus
    elif splice_confidence == "medium":
        splice_score_contribution = gating.splice_medium_bonus
    elif splice_confidence == "low":
        # A completely observed RNA intron chain is direct structural evidence
        # and supersedes a conflicting model-only splice score.
        splice_score_contribution = (
            0.0
            if gating.rna_splice_rescues_low and rna_splice_support
            else gating.splice_low_penalty
        )
    elif splice_confidence in {"unscored", "no_feature"}:
        splice_score_contribution = gating.splice_unscored_penalty

    score = sum(
        (
            source_prior_score_contribution,
            rna_score_contribution,
            protein_score_contribution,
            cross_source_score_contribution,
            utr_score_contribution,
            splice_score_contribution,
        )
    )
    model_score_contribution = (
        splice_score_contribution if is_prediction_source(ref.source) else 0.0
    )

    relationships: list[dict[str, object]] = []
    independent_annotation_records = {
        record
        for record in annotation_cds_records
        if not (
            record.source_key == ref.source.key and record.transcript_id == transcript.transcript_id
        )
    }
    for record in sorted(
        independent_annotation_records,
        key=lambda item: (item.source_key, item.transcript_id),
    ):
        counted = record.source_key in nonredundant_annotation_cds_support_keys
        relationships.append(
            evidence_relationship(
                "annotation_exact_cds",
                record,
                match_fraction=1.0,
                score_counted=counted,
                note=(
                    "derived annotation agreement retained for traceability but not "
                    "counted again because exact raw protein support is present"
                    if not counted and protein_cds_support
                    else ""
                ),
            )
        )
    for record in sorted(
        protein_cds_records,
        key=lambda item: (item.source_key, item.transcript_id),
    ):
        relationships.append(
            evidence_relationship(
                "protein_exact_cds",
                record,
                match_fraction=1.0,
                score_counted=True,
            )
        )
    if not protein_cds_support:
        for record, fraction in sorted(
            protein_record_fractions.items(),
            key=lambda item: (item[0].source_key, item[0].transcript_id),
        ):
            relationships.append(
                evidence_relationship(
                    "protein_partial_intron",
                    record,
                    match_fraction=fraction,
                    score_counted=True,
                )
            )

    for record in sorted(
        rna_exact_chain_records,
        key=lambda item: (item.source_key, item.transcript_id),
    ):
        relationships.append(
            evidence_relationship(
                "rna_exact_intron_chain",
                record,
                match_fraction=1.0,
                score_counted=True,
            )
        )
    for record, fraction in sorted(
        rna_record_fractions.items(),
        key=lambda item: (item[0].source_key, item[0].transcript_id),
    ):
        if record in rna_exact_chain_records:
            continue
        relationships.append(
            evidence_relationship(
                "rna_partial_intron_chain",
                record,
                match_fraction=fraction,
                score_counted=True,
                note=(
                    "complete_splice may be supported collectively by multiple RNA "
                    "transcripts; this row records one concrete contributor"
                    if rna_splice_support
                    else ""
                ),
            )
        )
    if not rna_intron_supported:
        for record, fraction in sorted(
            rna_span_record_matches.items(),
            key=lambda item: (item[0].source_key, item[0].transcript_id),
        ):
            relationships.append(
                evidence_relationship(
                    "rna_span_overlap",
                    record,
                    match_fraction=fraction,
                    score_counted=True,
                )
            )
    if splice_qc:
        relationships.append(
            evidence_relationship(
                "splice_qc_assessment",
                EvidenceRecordRef(
                    source_key="splice_qc",
                    source_label="OrionGeno_splice_QC",
                    source_path=evidence.splice_qc_path,
                    transcript_id=transcript.transcript_id,
                ),
                score_counted=bool(splice_score_contribution) or splice_confidence == "low",
                note=f"confidence={splice_confidence};selected_score={splice_qc.get('selected_score', '')}",
            )
        )

    for record, (overlap_nt, query_fraction, alignment_fraction) in sorted(
        protein_overlap_records.items(), key=lambda item: (item[0].source_key, item[0].transcript_id)
    ):
        relationships.append(evidence_relationship(
            "protein_cds_overlap", record, match_fraction=query_fraction,
            score_counted=False,
            note=f"overlap_nt={overlap_nt};alignment_cds_fraction={alignment_fraction:.6f};"
                 "frame_and_full_protein_coverage_not_assessed",
        ))

    return {
        "source_key": ref.source.key,
        "source_label": ref.source.label,
        "source_role": ref.source.role,
        "transcript_id": transcript.transcript_id,
        "gene_id": transcript.gene_id,
        "provenance_id": stable_provenance_id(ref.source.key, transcript),
        "origin_source_path": ref.source.annotation.path,
        "final_transcript_id": prefix_one_identifier(
            transcript.transcript_id,
            ref.source.id_prefix,
        ),
        "decision_score": score,
        "intron_count": len(introns),
        "intron_support_fraction": intron_support_fraction,
        "rna_splice_support_fraction": rna_splice_support_fraction,
        "protein_intron_support_fraction": protein_intron_support_fraction,
        "cds_support_sources": label_text(cds_labels),
        "cds_support_source_count": cds_support_source_count,
        "evidence_independent_source_count": evidence_independent_source_count,
        "intron_support_sources": label_text(intron_labels),
        "rna_span_support_sources": label_text(rna_span_labels),
        "cross_source_cds_support": cross_source_cds_support,
        "cross_source_exact_cds_score_support": (cross_source_exact_cds_score_support),
        "protein_cds_support": protein_cds_support,
        "protein_support": protein_support,
        "protein_support_level": protein_support_level,
        "protein_alignment_level": (
            "exact_cds" if protein_cds_support else
            "cds_overlap" if protein_overlap_records else "no_cds_overlap"
        ),
        "protein_alignment_overlap_nt": best_overlap[0],
        "protein_alignment_query_cds_fraction": best_overlap[1],
        "protein_alignment_record_cds_fraction": best_overlap[2],
        "protein_alignment_best_evidence_id": record_ids([best_protein]) if best_protein else "",
        "protein_alignment_evidence_ids": record_ids(protein_overlap_records),
        "protein_score_contribution": protein_score_contribution,
        "rna_intron_support": rna_intron_supported,
        "rna_span_support": rna_span_supported,
        "rna_support": rna_support,
        "rna_splice_support": rna_splice_support,
        "rna_exact_chain_support": bool(rna_exact_chain_records),
        "rna_exact_chain_evidence_ids": record_ids(rna_exact_chain_records),
        "rna_contributing_evidence_ids": record_ids(rna_record_fractions),
        "protein_exact_cds_evidence_ids": record_ids(protein_cds_records),
        "protein_contributing_evidence_ids": record_ids(protein_record_fractions),
        "rna_support_level": rna_support_level,
        "rna_score_contribution": rna_score_contribution,
        "source_prior_score_contribution": source_prior_score_contribution,
        "model_score_contribution": model_score_contribution,
        "cross_source_score_contribution": cross_source_score_contribution,
        "utr_score_contribution": utr_score_contribution,
        "splice_score_contribution": splice_score_contribution,
        "utr_support": utr_support,
        "splice_qc_confidence": splice_confidence,
        "splice_qc_score": splice_qc.get("selected_score", ""),
        "has_utr": transcript_has_utr(transcript),
        "cds_signature": signature_text(cds_signature),
        "cds_phase_signature": phase_signature_text(cds_phase_signature),
        "intron_signature": signature_text(intron_signature),
        "_evidence_relationships": relationships,
        **junction_metrics,
    }


def decision_confidence_tier(
    metrics: dict[str, object],
    *,
    selected: bool,
) -> str:
    """Assign an interpretable tier without promoting deferred models to the final GFF."""
    if not selected:
        return "deferred" if metrics.get("reason") in {
            "model_only_deferred", PSEUDOGENE_CDS_CONFLICT,
        } else "rejected"

    rna_complete = metrics.get("rna_support_level") == "complete_splice"
    protein_exact = metrics.get("protein_support_level") == "exact_cds"
    cross_source_exact = bool(metrics.get("cross_source_cds_support"))
    independent_exact_sources = int(metrics.get("evidence_independent_source_count", 0))
    if independent_exact_sources >= 2 or (rna_complete and (protein_exact or cross_source_exact)):
        return "high"
    if (
        rna_complete
        or protein_exact
        or cross_source_exact
        or (
            str(metrics.get("source_key", "")).endswith("oriongeno")
            and metrics.get("splice_qc_confidence") == "high"
        )
    ):
        return "medium"
    return "supported"
