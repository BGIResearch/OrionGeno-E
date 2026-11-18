"""Cluster retained transcripts into genomic gene loci."""

from __future__ import annotations

from bisect import bisect_left
from collections import defaultdict

from ..annotation_io import parse_attributes
from ..lncrna_candidates import merged_intervals
from .biotypes import explicit_annotation_class
from .constants import (
    LOCUS_CLUSTER_CDS_TRIM_BP,
    TRANSCRIPT_FEATURES,
)
from .models import (
    ClusterTranscript,
    ParsedAnnotation,
    SourceAnnotation,
    TranscriptBundle,
    TranscriptRef,
)

def pseudogene_cds_conflicts(
    refs: list[ClusterTranscript] | list[TranscriptRef],
) -> set[tuple[str, str]]:
    """Find supported pseudogene blocks that intersect selected coding CDS."""
    candidates = []
    coding = defaultdict(list)
    for ref in refs:
        transcript = ref.transcript
        if transcript.cds_segments and not explicit_annotation_class(ref):
            for seqid, strand, start, end in transcript.cds_segments:
                coding[seqid, strand].append((start, end))
        elif transcript.exon_segments:
            records = ref.source.annotation.records
            for i in transcript.record_indices - ref.source.drop_indices:
                fields = records[i].fields
                if fields[2] in TRANSCRIPT_FEATURES and (
                    parse_attributes(fields[8]).get("candidate_status") == "supported_pseudogene"
                ):
                    candidates.append(ref)
                    break

    if not candidates:
        return set()

    index = {}
    for key, blocks in coding.items():
        starts, ends = zip(*merged_intervals(blocks))
        index[key] = starts, ends
    conflicts = set()
    for ref in candidates:
        for seqid, strand, start, end in ref.transcript.exon_segments:
            starts, ends = index.get((seqid, strand), ((), ()))
            i = bisect_left(ends, start)
            if i < len(starts) and starts[i] <= end:
                conflicts.add((ref.source.key, ref.transcript.transcript_id))
                break
    return conflicts


def transcript_cluster_span(transcript: TranscriptBundle) -> tuple[str, str, int, int] | None:
    if transcript.transcript_span is not None:
        return transcript.transcript_span
    if not transcript.cds_segments:
        return None
    seq_name, strand = transcript.cds_segments[0][0], transcript.cds_segments[0][1]
    segments = [
        (start, end)
        for cds_seq, cds_strand, start, end in transcript.cds_segments
        if cds_seq == seq_name and cds_strand == strand
    ]
    if len(segments) != len(transcript.cds_segments):
        return None
    return (
        seq_name,
        strand,
        min(start for start, _ in segments),
        max(end for _, end in segments),
    )


def kept_transcript_refs(sources: list[SourceAnnotation]) -> list[ClusterTranscript]:
    refs: list[ClusterTranscript] = []
    for source in sources:
        for transcript in source.annotation.transcripts.values():
            kept_indices = transcript.record_indices - source.drop_indices
            if not kept_indices:
                continue
            span = transcript_cluster_span(transcript)
            if span is None:
                continue
            refs.append(ClusterTranscript(source=source, transcript=transcript, span=span))
    return refs


def _trimmed_cds_segments(
    transcript: TranscriptBundle,
) -> list[tuple[str, str, int, int]]:
    segments: list[tuple[str, str, int, int]] = []
    for seq_name, strand, start, end in transcript.cds_segments:
        if end - start > LOCUS_CLUSTER_CDS_TRIM_BP * 2:
            start += LOCUS_CLUSTER_CDS_TRIM_BP
            end -= LOCUS_CLUSTER_CDS_TRIM_BP
        if start <= end:
            segments.append((seq_name, strand, start, end))
    return segments


def _cds_cluster_bounds(
    segments: list[tuple[str, str, int, int]],
) -> tuple[str, str, int, int] | None:
    if not segments:
        return None
    seq_name, strand = segments[0][0], segments[0][1]
    compatible_segments = [
        (start, end)
        for segment_seq, segment_strand, start, end in segments
        if segment_seq == seq_name and segment_strand == strand
    ]
    if not compatible_segments:
        return None
    return (
        seq_name,
        strand,
        min(start for start, _ in compatible_segments),
        max(end for _, end in compatible_segments),
    )


def _cds_segments_overlap(
    left_segments: list[tuple[str, str, int, int]],
    right_segments: list[tuple[str, str, int, int]],
) -> bool:
    for left_seq, left_strand, left_start, left_end in left_segments:
        for right_seq, right_strand, right_start, right_end in right_segments:
            if left_seq != right_seq or left_strand != right_strand:
                continue
            if max(left_start, right_start) <= min(left_end, right_end):
                return True
    return False


def cluster_transcript_refs(
    refs: list[ClusterTranscript],
) -> list[tuple[tuple[str, str, int, int], list[ClusterTranscript]]]:
    parent = list(range(len(refs)))
    segments_by_index = {
        index: _trimmed_cds_segments(ref.transcript) for index, ref in enumerate(refs)
    }
    bounds_by_index = {
        index: _cds_cluster_bounds(segments) for index, segments in segments_by_index.items()
    }

    def find(index: int) -> int:
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    def union(left: int, right: int) -> None:
        left_root = find(left)
        right_root = find(right)
        if left_root != right_root:
            parent[right_root] = left_root

    noncoding_gene_roots: dict[tuple[str, str], int] = {}
    for index, ref in enumerate(refs):
        if bounds_by_index[index] is not None or not ref.transcript.gene_id:
            continue
        gene_key = (ref.source.key, ref.transcript.gene_id)
        previous_index = noncoding_gene_roots.setdefault(gene_key, index)
        union(previous_index, index)

    sorted_indices = sorted(
        range(len(refs)),
        key=lambda index: (
            (bounds_by_index[index] or refs[index].span)[0],
            (bounds_by_index[index] or refs[index].span)[1],
            (bounds_by_index[index] or refs[index].span)[2],
            (bounds_by_index[index] or refs[index].span)[3],
            refs[index].source.key,
            refs[index].transcript.transcript_id,
        ),
    )
    active: list[int] = []
    for index in sorted_indices:
        bounds = bounds_by_index[index]
        if bounds is None:
            continue
        seq_name, strand, start, _end = bounds
        active = [
            active_index
            for active_index in active
            if bounds_by_index[active_index] is not None
            and bounds_by_index[active_index][0] == seq_name
            and bounds_by_index[active_index][1] == strand
            and bounds_by_index[active_index][3] >= start
        ]
        for active_index in active:
            if _cds_segments_overlap(
                segments_by_index[active_index],
                segments_by_index[index],
            ):
                union(active_index, index)
        active.append(index)

    grouped: dict[int, list[ClusterTranscript]] = {}
    for index, ref in enumerate(refs):
        grouped.setdefault(find(index), []).append(ref)

    # RNA UTR extension can give distinct CDS components identical outer
    # bounds. Emit one gene for each exact locus, retaining every transcript
    # (including distinct CDS models) under that gene. Do this after computing
    # component bounds: equal transcript spans alone do not cover all cases.
    clusters_by_span: dict[tuple[str, str, int, int], list[ClusterTranscript]] = {}
    for cluster_refs in grouped.values():
        seq_name, strand = cluster_refs[0].span[0], cluster_refs[0].span[1]
        start = min(ref.span[2] for ref in cluster_refs)
        end = max(ref.span[3] for ref in cluster_refs)
        clusters_by_span.setdefault((seq_name, strand, start, end), []).extend(cluster_refs)
    clusters = list(clusters_by_span.items())

    return sorted(
        clusters,
        key=lambda item: (
            item[0][0],
            item[0][1],
            item[0][2],
            item[0][3],
            item[1][0].source.key,
            item[1][0].transcript.transcript_id,
        ),
    )


def gene_record_count(annotation: ParsedAnnotation, drop_indices: set[int]) -> int:
    return sum(
        1
        for indices in annotation.gene_records.values()
        for index in indices
        if index not in drop_indices
    )
