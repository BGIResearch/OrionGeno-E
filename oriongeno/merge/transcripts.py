"""Transcript coordinate, splice-chain, and CDS signatures."""

from __future__ import annotations

from .models import (
    TranscriptBundle,
    TranscriptRef,
)


def transcript_orf_signature(
    transcript: TranscriptBundle,
) -> tuple[tuple[str, str, int, int], ...] | None:
    if not transcript.cds_segments:
        return None
    return tuple(
        sorted(transcript.cds_segments, key=lambda item: (item[0], item[2], item[3], item[1]))
    )


def transcript_phase_signature(
    transcript: TranscriptBundle,
) -> tuple[tuple[str, str, int, int, str], ...] | None:
    if not transcript.cds_phase_segments:
        return None
    return tuple(
        sorted(
            transcript.cds_phase_segments,
            key=lambda item: (item[0], item[2], item[3], item[1], item[4]),
        )
    )


def transcript_has_utr(transcript: TranscriptBundle) -> bool:
    if transcript.has_explicit_utr:
        return True
    if transcript.transcript_span is None or not transcript.cds_segments:
        return False
    seq_name, strand, tx_start, tx_end = transcript.transcript_span
    cds_on_transcript = [
        (start, end)
        for cds_seq, cds_strand, start, end in transcript.cds_segments
        if cds_seq == seq_name and cds_strand == strand
    ]
    if not cds_on_transcript:
        return False
    cds_start = min(start for start, _ in cds_on_transcript)
    cds_end = max(end for _, end in cds_on_transcript)
    return tx_start < cds_start or tx_end > cds_end


def same_molecule_segments(
    segments: list[tuple[str, str, int, int]],
) -> list[tuple[str, str, int, int]]:
    if not segments:
        return []
    seq_name, strand = segments[0][0], segments[0][1]
    same_molecule = [
        segment for segment in segments if segment[0] == seq_name and segment[1] == strand
    ]
    if len(same_molecule) != len(segments):
        return []
    return sorted(same_molecule, key=lambda item: (item[2], item[3]))


def transcript_intron_signature(
    transcript: TranscriptBundle,
) -> tuple[tuple[str, str, int, int], ...] | None:
    segments = same_molecule_segments(transcript.cds_segments)
    if len(segments) < 2:
        segments = same_molecule_segments(transcript.exon_segments)
    if len(segments) < 2:
        return None

    introns: list[tuple[str, str, int, int]] = []
    for left, right in zip(segments, segments[1:]):
        seq_name, strand = left[0], left[1]
        intron_start = left[3] + 1
        intron_end = right[2] - 1
        if intron_start <= intron_end:
            introns.append((seq_name, strand, intron_start, intron_end))
    return tuple(introns) if introns else None


def transcript_exon_intron_signature(
    transcript: TranscriptBundle,
) -> tuple[tuple[str, str, int, int], ...] | None:
    segments = same_molecule_segments(transcript.exon_segments)
    if len(segments) < 2:
        return None

    introns: list[tuple[str, str, int, int]] = []
    for left, right in zip(segments, segments[1:]):
        seq_name, strand = left[0], left[1]
        intron_start = left[3] + 1
        intron_end = right[2] - 1
        if intron_start <= intron_end:
            introns.append((seq_name, strand, intron_start, intron_end))
    return tuple(introns) if introns else None


def signature_text(signature: tuple[tuple[str, str, int, int], ...] | None) -> str:
    if signature is None:
        return ""
    return "|".join(
        f"{seq_name}:{strand}:{start}-{end}" for seq_name, strand, start, end in signature
    )


def phase_signature_text(
    signature: tuple[tuple[str, str, int, int, str], ...] | None,
) -> str:
    if signature is None:
        return ""
    return "|".join(
        f"{seq_name}:{strand}:{start}-{end}:{phase}"
        for seq_name, strand, start, end, phase in signature
    )


def transcript_ref_key(ref: TranscriptRef) -> tuple[str, str]:
    return ref.source.key, ref.transcript.transcript_id


def transcript_intron_set(transcript: TranscriptBundle) -> set[tuple[str, str, int, int]]:
    signature = transcript_intron_signature(transcript)
    return set(signature or ())


def transcript_cds_bounds(transcript: TranscriptBundle) -> tuple[str, str, int, int] | None:
    segments = same_molecule_segments(transcript.cds_segments)
    if not segments:
        return None
    seq_name, strand = segments[0][0], segments[0][1]
    return (
        seq_name,
        strand,
        min(start for _seq, _strand, start, _end in segments),
        max(end for _seq, _strand, _start, end in segments),
    )
