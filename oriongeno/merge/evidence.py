"""Index RNA, protein, and splice-QC evidence for transcript support queries."""

from __future__ import annotations

import csv
import os

from ..evidence_tools.junction_read_stats import load_junction_read_stats
from .annotation import (
    normalize_annotation_spec,
    read_source_annotation,
)
from .constants import (
    SOURCE_ROLE_UTR,
)
from .loci import (
    transcript_cluster_span,
)
from .models import (
    AnnotationInputSpec,
    DecisionEvidenceIndex,
    EvidenceRecordRef,
    SourceAnnotation,
    TranscriptBundle,
    TranscriptRef,
)
from .representatives import index_library_support
from .transcripts import (
    transcript_cds_bounds,
    transcript_intron_set,
    transcript_intron_signature,
    transcript_orf_signature,
)


def collect_transcript_refs(sources: list[SourceAnnotation]) -> list[TranscriptRef]:
    refs: list[TranscriptRef] = []
    for source in sources:
        for transcript in source.annotation.transcripts.values():
            refs.append(TranscriptRef(source=source, transcript=transcript))
    return refs


def source_support_by_signature(
    refs: list[TranscriptRef],
    signature_getter,
) -> dict[tuple[tuple[str, str, int, int], ...], set[str]]:
    support: dict[tuple[tuple[str, str, int, int], ...], set[str]] = {}
    for ref in refs:
        if ref.source.role == SOURCE_ROLE_UTR:
            continue
        signature = signature_getter(ref.transcript)
        if signature is None:
            continue
        support.setdefault(signature, set()).add(ref.source.key)
    return support


def source_records_by_signature(
    refs: list[TranscriptRef],
    signature_getter,
) -> dict[tuple[tuple[str, str, int, int], ...], set[EvidenceRecordRef]]:
    records: dict[tuple[tuple[str, str, int, int], ...], set[EvidenceRecordRef]] = {}
    for ref in refs:
        if ref.source.role == SOURCE_ROLE_UTR:
            continue
        signature = signature_getter(ref.transcript)
        if signature is None:
            continue
        records.setdefault(signature, set()).add(
            EvidenceRecordRef(
                source_key=ref.source.key,
                source_label=ref.source.label,
                source_path=ref.source.annotation.path,
                transcript_id=ref.transcript.transcript_id,
                gene_id=ref.transcript.gene_id,
            )
        )
    return records


def _load_splice_qc_scores(path: str | os.PathLike[str] | None) -> dict[str, dict[str, str]]:
    if not path:
        return {}
    path_text = os.fspath(path)
    if not os.path.exists(path_text) or os.path.getsize(path_text) == 0:
        return {}
    rows: dict[str, dict[str, str]] = {}
    with open(path_text, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            transcript_id = row.get("transcript_id", "")
            if transcript_id:
                rows[transcript_id] = dict(row)
    return rows


def _add_label_set(
    mapping: dict[object, set[str]],
    key: object,
    label: str,
) -> None:
    mapping.setdefault(key, set()).add(label)


def _add_record_set(
    mapping: dict[object, set[EvidenceRecordRef]],
    key: object,
    record: EvidenceRecordRef,
) -> None:
    mapping.setdefault(key, set()).add(record)


def _evidence_record_ref(
    spec: AnnotationInputSpec,
    transcript: TranscriptBundle,
) -> EvidenceRecordRef:
    return EvidenceRecordRef(
        source_key=spec.key,
        source_label=spec.label,
        source_path=os.fspath(spec.path),
        transcript_id=transcript.transcript_id,
        gene_id=transcript.gene_id,
    )


def build_decision_evidence_index(
    *,
    rna_transcripts: list[AnnotationInputSpec],
    rna_junction_stats: list[AnnotationInputSpec],
    protein_alignments: list[AnnotationInputSpec],
    splice_qc_scores: str | os.PathLike[str] | None,
) -> DecisionEvidenceIndex:
    index = DecisionEvidenceIndex(
        splice_qc=_load_splice_qc_scores(splice_qc_scores),
        splice_qc_path=os.fspath(splice_qc_scores) if splice_qc_scores else "",
    )

    if rna_junction_stats:
        index.rna_junction_stats = load_junction_read_stats(
            ((spec.label, spec.path) for spec in rna_junction_stats),
            long_chain_reads=index.long_chain_reads,
        )
        index.rna_junction_stats_available = True

    for spec in rna_transcripts:
        normalized = normalize_annotation_spec(
            spec,
            fallback_key="rna",
            fallback_label="RNA",
            fallback_prefix="RNA",
            order=0,
        )
        annotation = read_source_annotation(normalized, order=0).annotation
        for transcript in annotation.transcripts.values():
            index_library_support(index.rna_chain_support, transcript)
            record_ref = _evidence_record_ref(normalized, transcript)
            span = transcript_cluster_span(transcript)
            if span is not None:
                index.rna_spans.append((*span, normalized.label))
                index.rna_span_index.setdefault((span[0], span[1]), []).append(
                    (span[2], span[3], normalized.label)
                )
                index.rna_span_record_index.setdefault((span[0], span[1]), []).append(
                    (span[2], span[3], record_ref)
                )
            intron_signature = transcript_intron_signature(transcript)
            if intron_signature is not None:
                _add_record_set(index.rna_intron_chains, intron_signature, record_ref)
            for intron in set(intron_signature or ()):
                _add_label_set(index.rna_introns, intron, normalized.label)
                _add_record_set(index.rna_intron_records, intron, record_ref)

    for spec in protein_alignments:
        normalized = normalize_annotation_spec(
            spec,
            fallback_key="protein",
            fallback_label="PROTEIN",
            fallback_prefix="PROTEIN",
            order=0,
        )
        annotation = read_source_annotation(normalized, order=0).annotation
        for transcript in annotation.transcripts.values():
            record_ref = _evidence_record_ref(normalized, transcript)
            cds_signature = transcript_orf_signature(transcript)
            if cds_signature is not None:
                _add_label_set(index.protein_cds, cds_signature, normalized.label)
                _add_record_set(index.protein_cds_records, cds_signature, record_ref)
                index.protein_alignment_segments[record_ref] = _merged_intervals(
                    [(start, end) for _, _, start, end in cds_signature]
                )
                for seq, strand, start, end in cds_signature:
                    for bucket in range(start // 16384, end // 16384 + 1):
                        index.protein_alignment_bins.setdefault((seq, strand, bucket), set()).add(
                            record_ref
                        )
            for intron in transcript_intron_set(transcript):
                _add_label_set(index.protein_introns, intron, normalized.label)
                _add_record_set(index.protein_intron_records, intron, record_ref)

    for spans in index.rna_span_index.values():
        spans.sort()
    for spans in index.rna_span_record_index.values():
        spans.sort(key=lambda item: (item[0], item[1], item[2].source_key, item[2].transcript_id))
    return index


def _merged_intervals(intervals: list[tuple[int, int]]) -> tuple[tuple[int, int], ...]:
    merged: list[tuple[int, int]] = []
    for start, end in sorted(set(intervals)):
        if merged and start <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
        else:
            merged.append((start, end))
    return tuple(merged)


def find_protein_cds_overlap_records(
    transcript: TranscriptBundle,
    evidence: DecisionEvidenceIndex,
) -> dict[EvidenceRecordRef, tuple[int, float, float]]:
    """Same-strand aligned CDS overlap, not proof of a complete or in-frame ORF.

    Coverage denominators are query CDS and this one alignment's CDS blocks;
    the latter is not coverage of the full source protein. Never pool proteins.
    """
    signature = transcript_orf_signature(transcript)
    if not signature or len({(s, strand) for s, strand, _, _ in signature}) != 1:
        return {}
    candidates: set[EvidenceRecordRef] = set()
    for seq, strand, start, end in signature:
        if strand not in {"+", "-"}:
            return {}
        for bucket in range(start // 16384, end // 16384 + 1):
            candidates.update(evidence.protein_alignment_bins.get((seq, strand, bucket), set()))
    query = _merged_intervals([(a, b) for _, _, a, b in signature])
    query_nt = sum(b - a + 1 for a, b in query)
    matches = {}
    for record in candidates:
        aligned = evidence.protein_alignment_segments[record]
        i = j = overlap = 0
        while i < len(query) and j < len(aligned):
            a, b = query[i]
            c, d = aligned[j]
            overlap += max(0, min(b, d) - max(a, c) + 1)
            if b <= d:
                i += 1
            else:
                j += 1
        if overlap:
            matches[record] = (
                overlap, overlap / query_nt,
                overlap / sum(b - a + 1 for a, b in aligned),
            )
    return matches


def rna_span_supports_transcript(
    transcript: TranscriptBundle,
    evidence: DecisionEvidenceIndex,
) -> tuple[bool, bool, set[str]]:
    span = transcript_cluster_span(transcript)
    cds_bounds = transcript_cds_bounds(transcript)
    if span is None:
        return False, False, set()

    rna_support = False
    utr_support = False
    labels: set[str] = set()
    for rna_start, rna_end, label in evidence.rna_span_index.get((span[0], span[1]), []):
        if rna_start > span[3]:
            break
        if rna_end < span[2]:
            continue
        rna_support = True
        labels.add(label)
        if cds_bounds is not None and (rna_start < cds_bounds[2] or rna_end > cds_bounds[3]):
            utr_support = True
    return rna_support, utr_support, labels


def find_rna_span_records(
    transcript: TranscriptBundle,
    evidence: DecisionEvidenceIndex,
) -> dict[EvidenceRecordRef, float]:
    span = transcript_cluster_span(transcript)
    if span is None:
        return {}
    transcript_length = max(1, span[3] - span[2] + 1)
    matches: dict[EvidenceRecordRef, float] = {}
    for rna_start, rna_end, record in evidence.rna_span_record_index.get((span[0], span[1]), []):
        if rna_start > span[3]:
            break
        if rna_end < span[2]:
            continue
        overlap = min(rna_end, span[3]) - max(rna_start, span[2]) + 1
        matches[record] = max(matches.get(record, 0.0), overlap / transcript_length)
    return matches
