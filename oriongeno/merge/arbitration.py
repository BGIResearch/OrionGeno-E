"""Resolve same-CDS duplicates and contribution attribution within gene loci."""

from __future__ import annotations

from .constants import (
    EVIDENCE_SOURCE_LABEL,
    ORIONGENO_SOURCE_LABEL,
    SOURCE_ROLE_CANDIDATE,
    SOURCE_ROLE_TRUSTED,
    SOURCE_ROLE_UTR,
)
from .loci import (
    cluster_transcript_refs,
    transcript_cluster_span,
)
from .models import (
    ClusterTranscript,
    TranscriptRef,
)
from .transcripts import (
    signature_text,
    transcript_exon_intron_signature,
    transcript_has_utr,
    transcript_orf_signature,
    transcript_phase_signature,
    transcript_ref_key,
)


def _decision_ref_sort_key(
    ref: TranscriptRef,
    metrics_by_key: dict[tuple[str, str], dict[str, object]],
) -> tuple[int, float, int, int, int, str]:
    metrics = metrics_by_key[transcript_ref_key(ref)]
    role_rank = {
        SOURCE_ROLE_TRUSTED: 0,
        SOURCE_ROLE_CANDIDATE: 1,
        SOURCE_ROLE_UTR: 2,
    }.get(ref.source.role, 9)
    return (
        0 if bool(metrics.get("coding_qc_repair_applied")) else 1,
        -float(metrics["decision_score"]),
        0 if bool(metrics["utr_support"]) else 1,
        role_rank,
        ref.source.order,
        ref.transcript.transcript_id,
    )


def _strict_exact_cds_hybrid_pair(
    refs: list[TranscriptRef],
    metrics_by_key: dict[tuple[str, str], dict[str, object]],
) -> tuple[TranscriptRef, TranscriptRef] | None:
    """Return the Evidence structure and OrionGeno CDS contributors, if strict."""
    oriongeno_refs = [
        ref
        for ref in refs
        if ref.source.label == ORIONGENO_SOURCE_LABEL
        and (ref.source.prediction is None or ref.source.order == 0)
        and metrics_by_key[transcript_ref_key(ref)].get("coding_qc_status") == "pass"
        and not bool(metrics_by_key[transcript_ref_key(ref)].get("coding_qc_repair_applied"))
    ]
    evidence_refs = [
        ref
        for ref in refs
        if ref.source.label == EVIDENCE_SOURCE_LABEL and transcript_has_utr(ref.transcript)
        and (ref.source.prediction is None or ref.source.order == 1)
    ]
    if not oriongeno_refs or not evidence_refs:
        return None

    compatible_pairs: list[tuple[TranscriptRef, TranscriptRef]] = []
    for evidence_ref in evidence_refs:
        evidence_cds = transcript_orf_signature(evidence_ref.transcript)
        evidence_phase = transcript_phase_signature(evidence_ref.transcript)
        if evidence_cds is None or evidence_phase is None:
            continue
        for oriongeno_ref in oriongeno_refs:
            if transcript_orf_signature(oriongeno_ref.transcript) != evidence_cds:
                continue
            if transcript_phase_signature(oriongeno_ref.transcript) != evidence_phase:
                continue
            compatible_pairs.append((evidence_ref, oriongeno_ref))

    if not compatible_pairs:
        return None
    return sorted(
        compatible_pairs,
        key=lambda pair: (
            _decision_ref_sort_key(pair[0], metrics_by_key),
            _decision_ref_sort_key(pair[1], metrics_by_key),
        ),
    )[0]


def _set_exact_cds_hybrid_attribution(
    *,
    evidence_ref: TranscriptRef,
    oriongeno_ref: TranscriptRef,
    metrics_by_key: dict[tuple[str, str], dict[str, object]],
) -> None:
    attributes: dict[str, object] = {
        "attribution_mode": "oriongeno_cds_evidence_utr",
        "agreement_type": "exact_cds",
        "contributing_sources": (f"{ORIONGENO_SOURCE_LABEL},{EVIDENCE_SOURCE_LABEL}"),
        "cds_source": ORIONGENO_SOURCE_LABEL,
        "utr_source": EVIDENCE_SOURCE_LABEL,
        "oriongeno_transcript_id": oriongeno_ref.transcript.transcript_id,
        "evidence_transcript_id": evidence_ref.transcript.transcript_id,
    }
    metrics_by_key[transcript_ref_key(evidence_ref)].update(attributes)
    metrics_by_key[transcript_ref_key(oriongeno_ref)].update(
        {
            **attributes,
            "hybrid_contribution_role": "cds",
        }
    )


def _decision_locus_clusters(
    refs: list[TranscriptRef],
) -> list[tuple[str, tuple[str, str, int, int] | None, list[TranscriptRef]]]:
    clustered_refs: list[ClusterTranscript] = []
    ref_by_key: dict[tuple[str, str], TranscriptRef] = {}
    unclustered_refs: list[TranscriptRef] = []
    for ref in refs:
        span = transcript_cluster_span(ref.transcript)
        if span is None:
            unclustered_refs.append(ref)
            continue
        clustered_refs.append(
            ClusterTranscript(source=ref.source, transcript=ref.transcript, span=span)
        )
        ref_by_key[transcript_ref_key(ref)] = ref

    clusters: list[tuple[str, tuple[str, str, int, int] | None, list[TranscriptRef]]] = []
    for index, (span, cluster_refs) in enumerate(
        cluster_transcript_refs(clustered_refs),
        start=1,
    ):
        locus_refs = [
            ref_by_key[transcript_ref_key(TranscriptRef(item.source, item.transcript))]
            for item in cluster_refs
        ]
        clusters.append((f"DL{index:06d}", span, locus_refs))

    for index, ref in enumerate(
        sorted(
            unclustered_refs,
            key=lambda item: (item.source.order, item.source.key, item.transcript.transcript_id),
        ),
        start=1,
    ):
        clusters.append((f"UNCLUSTERED{index:06d}", None, [ref]))
    return clusters


def resolve_locus_duplicates(refs, metrics_by_key, selected):
    same_cds_duplicates_dropped = 0
    utr_decorations = 0
    exact_cds_hybrid_attributions = 0
    locus_clusters = _decision_locus_clusters(refs)
    for locus_id, _span, locus_refs in locus_clusters:
        for ref in locus_refs:
            metrics_by_key[transcript_ref_key(ref)]["decision_locus"] = locus_id

    for _locus_id, _span, locus_refs in locus_clusters:
        refs_by_cds: dict[tuple[tuple[str, str, int, int], ...], list[TranscriptRef]] = {}
        for ref in locus_refs:
            signature = transcript_orf_signature(ref.transcript)
            if signature is not None:
                refs_by_cds.setdefault(signature, []).append(ref)

        for signature in sorted(refs_by_cds, key=signature_text):
            signature_refs = refs_by_cds[signature]
            refs_by_isoform: dict[
                tuple[str, tuple[tuple[str, str, int, int], ...]],
                list[TranscriptRef],
            ] = {}
            for ref in signature_refs:
                exon_intron_signature = transcript_exon_intron_signature(ref.transcript)
                if exon_intron_signature is not None:
                    isoform_key = ("exon_intron", exon_intron_signature)
                else:
                    isoform_key = ("cds", signature)
                refs_by_isoform.setdefault(isoform_key, []).append(ref)

            for _isoform_key, isoform_refs in sorted(
                refs_by_isoform.items(),
                key=lambda item: (item[0][0], signature_text(item[0][1])),
            ):
                selected_refs = [ref for ref in isoform_refs if transcript_ref_key(ref) in selected]
                if not selected_refs:
                    continue
                decorator_refs = [
                    ref
                    for ref in isoform_refs
                    if bool(metrics_by_key[transcript_ref_key(ref)]["utr_support"])
                    and (ref.source.role == SOURCE_ROLE_UTR or transcript_ref_key(ref) in selected)
                ]
                hybrid_pair = _strict_exact_cds_hybrid_pair(
                    selected_refs,
                    metrics_by_key,
                )
                if hybrid_pair is not None:
                    best_ref, oriongeno_ref = hybrid_pair
                    _set_exact_cds_hybrid_attribution(
                        evidence_ref=best_ref,
                        oriongeno_ref=oriongeno_ref,
                        metrics_by_key=metrics_by_key,
                    )
                else:
                    best_refs = decorator_refs or selected_refs
                    best_ref = sorted(
                        best_refs,
                        key=lambda ref: _decision_ref_sort_key(ref, metrics_by_key),
                    )[0]
                best_key = transcript_ref_key(best_ref)
                if best_key not in selected:
                    selected.add(best_key)
                preserve_coding_qc_reason = bool(
                    metrics_by_key[best_key].get("coding_qc_replacement_for")
                    or metrics_by_key[best_key].get("coding_qc_repair_applied")
                )
                if hybrid_pair is not None:
                    utr_decorations += 1
                    exact_cds_hybrid_attributions += 1
                    metrics_by_key[best_key]["action"] = "select_utr_decorator"
                    metrics_by_key[best_key]["reason"] = (
                        "exact_cds_oriongeno_cds_evidence_utr_hybrid"
                    )
                elif bool(metrics_by_key[best_key]["utr_support"]):
                    utr_decorations += 1
                    if not preserve_coding_qc_reason:
                        metrics_by_key[best_key]["action"] = "select_utr_decorator"
                        metrics_by_key[best_key]["reason"] = (
                            "best_same_cds_same_exon_intron_utr_supported_model"
                        )
                elif not preserve_coding_qc_reason:
                    metrics_by_key[best_key]["action"] = "select_best_same_cds"
                    metrics_by_key[best_key]["reason"] = (
                        "best_same_cds_same_exon_intron_decision_score"
                    )
                for ref in selected_refs:
                    key = transcript_ref_key(ref)
                    if key == best_key:
                        continue
                    selected.discard(key)
                    same_cds_duplicates_dropped += 1
                    metrics_by_key[key]["action"] = "drop_same_cds_duplicate"
                    metrics_by_key[key]["reason"] = "lower_same_cds_same_exon_intron_score"
                    metrics_by_key[key]["replaced_by_provenance_id"] = str(
                        metrics_by_key[best_key]["provenance_id"]
                    )
                    metrics_by_key[key]["replaced_by_source_key"] = best_ref.source.key
                    metrics_by_key[key]["replaced_by_transcript_id"] = (
                        best_ref.transcript.transcript_id
                    )

    return (
        locus_clusters,
        same_cds_duplicates_dropped,
        utr_decorations,
        exact_cds_hybrid_attributions,
    )
