"""Coding-integrity checks and structure-compatible CDS repair."""

from __future__ import annotations

from ..evidence_tools.codon_utils import valid_start, valid_stop
from .biotypes import (
    explicit_annotation_class,
)
from .config import (
    OrionGenoCodingQc,
)
from .constants import (
    CDS_FEATURE,
    SOURCE_ROLE_UTR,
)
from .models import (
    AnnotationRecord,
    CodingQcRepair,
    TranscriptBundle,
    TranscriptCodingQc,
    TranscriptRef,
)
from .transcripts import (
    same_molecule_segments,
    transcript_exon_intron_signature,
    transcript_intron_signature,
    transcript_ref_key,
)
from .predictions import coding_prediction, is_prediction_source

_REVERSE_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _reverse_complement(sequence: str) -> str:
    return sequence.translate(_REVERSE_COMPLEMENT)[::-1]


def _assemble_cds_sequence(
    transcript: TranscriptBundle,
    genome: dict[str, str],
) -> tuple[str, tuple[str, ...]]:
    segments = same_molecule_segments(transcript.cds_segments)
    if not segments:
        return "", ("missing_cds",)

    seq_name, strand = segments[0][0], segments[0][1]
    chromosome = genome.get(seq_name)
    if chromosome is None:
        return "", ("sequence_not_found",)

    ordered = list(reversed(segments)) if strand == "-" else segments
    parts: list[str] = []
    for _seq_name, _strand, start, end in ordered:
        if start < 1 or end < start or end > len(chromosome):
            return "", ("cds_out_of_bounds",)
        part = chromosome[start - 1 : end]
        parts.append(_reverse_complement(part) if strand == "-" else part)
    return "".join(parts).upper(), ()


def evaluate_transcript_coding_qc(
    transcript: TranscriptBundle,
    genome: dict[str, str],
    config: OrionGenoCodingQc,
) -> TranscriptCodingQc:
    sequence, assembly_reasons = _assemble_cds_sequence(transcript, genome)
    reasons = list(assembly_reasons)
    cds_nt = len(sequence)
    start_codon = sequence[:3] if cds_nt >= 3 else ""
    stop_codon = sequence[-3:] if cds_nt >= 3 else ""
    internal_stop_count = 0

    if sequence:
        if cds_nt < config.min_cds_nt:
            reasons.append("cds_too_short")
        if cds_nt % 3:
            reasons.append("cds_not_multiple_of_three")
        else:
            codons = [sequence[index : index + 3] for index in range(0, cds_nt, 3)]
            internal_stop_count = sum(valid_stop(codon, 0) for codon in codons[:-1])
            if internal_stop_count:
                reasons.append("internal_stop")
        if config.require_start_codon and not valid_start(start_codon):
            reasons.append("missing_start_codon")
        if config.require_stop_codon and not valid_stop(stop_codon, 0):
            reasons.append("missing_stop_codon")

    unique_reasons = tuple(dict.fromkeys(reasons))
    terminal_stop = bool(sequence) and valid_stop(stop_codon, 0)
    cds_aa = max(0, cds_nt // 3 - (1 if terminal_stop else 0))
    return TranscriptCodingQc(
        status="pass" if not unique_reasons else "fail",
        reasons=unique_reasons,
        cds_nt=cds_nt,
        cds_aa=cds_aa,
        start_codon=start_codon,
        stop_codon=stop_codon,
        internal_stop_count=internal_stop_count,
    )


def _replacement_class(
    ref: TranscriptRef,
    *,
    genome: dict[str, str],
    config: OrionGenoCodingQc,
) -> str:
    annotation_class = explicit_annotation_class(ref)
    if annotation_class:
        return annotation_class
    if ref.transcript.cds_segments:
        coding_qc = evaluate_transcript_coding_qc(ref.transcript, genome, config)
        if coding_qc.status == "pass":
            return "protein_coding"
    return ""


def _transcript_span_overlap_fraction(
    first: TranscriptBundle,
    second: TranscriptBundle,
) -> float:
    if first.transcript_span is None or second.transcript_span is None:
        return 0.0
    first_seq, first_strand, first_start, first_end = first.transcript_span
    second_seq, second_strand, second_start, second_end = second.transcript_span
    if first_seq != second_seq or first_strand != second_strand:
        return 0.0
    overlap = min(first_end, second_end) - max(first_start, second_start) + 1
    if overlap <= 0:
        return 0.0
    shorter = min(first_end - first_start + 1, second_end - second_start + 1)
    return overlap / max(1, shorter)


def _replacement_compatibility(
    original: TranscriptBundle,
    replacement: TranscriptBundle,
    *,
    min_overlap: float,
) -> tuple[int, float] | None:
    overlap_fraction = _transcript_span_overlap_fraction(original, replacement)
    if overlap_fraction <= 0:
        return None

    original_introns = transcript_exon_intron_signature(original) or transcript_intron_signature(
        original
    )
    replacement_introns = transcript_exon_intron_signature(
        replacement
    ) or transcript_intron_signature(replacement)
    if original_introns is not None or replacement_introns is not None:
        if original_introns is not None and original_introns == replacement_introns:
            return 2, overlap_fraction
        return None
    if overlap_fraction >= min_overlap:
        return 1, overlap_fraction
    return None


def _cds_segments_within_exons(
    transcript: TranscriptBundle,
    donor: TranscriptBundle,
) -> bool:
    """Require a donor CDS to remain inside the original transcript exons."""
    exons = transcript.exon_segments
    if not exons:
        return False
    for seq_name, strand, start, end in donor.cds_segments:
        if not any(
            seq_name == exon_seq
            and strand == exon_strand
            and start >= exon_start
            and end <= exon_end
            for exon_seq, exon_strand, exon_start, exon_end in exons
        ):
            return False
    return bool(donor.cds_segments)


def _recomputed_cds_phase_segments(
    segments: list[tuple[str, str, int, int]],
) -> list[tuple[str, str, int, int, str]]:
    """Return GFF3 phases for CDS segments in genomic record order."""
    ordered = same_molecule_segments(segments)
    if not ordered:
        return []
    if ordered[0][1] == "-":
        transcript_order = list(reversed(ordered))
    else:
        transcript_order = ordered
    phase_by_segment: dict[tuple[str, str, int, int], str] = {}
    assembled_nt = 0
    for segment in transcript_order:
        phase_by_segment[segment] = str((3 - (assembled_nt % 3)) % 3)
        assembled_nt += segment[3] - segment[2] + 1
    return [(*segment, phase_by_segment[segment]) for segment in ordered]


def _apply_coding_qc_repair(
    ref: TranscriptRef,
    donor: TranscriptRef,
    *,
    original_qc: TranscriptCodingQc,
    genome: dict[str, str],
    config: OrionGenoCodingQc,
    compatibility: str,
    overlap_fraction: float,
) -> CodingQcRepair | None:
    """Transplant a validated donor CDS while preserving the OrionGeno model."""
    if not _cds_segments_within_exons(ref.transcript, donor.transcript):
        return None
    repaired_segments = list(donor.transcript.cds_segments)
    repaired_phases = _recomputed_cds_phase_segments(repaired_segments)
    repaired_transcript = TranscriptBundle(
        transcript_id=ref.transcript.transcript_id,
        gene_id=ref.transcript.gene_id,
        exon_segments=list(ref.transcript.exon_segments),
        cds_segments=repaired_segments,
        cds_phase_segments=repaired_phases,
        transcript_span=ref.transcript.transcript_span,
        has_explicit_utr=ref.transcript.has_explicit_utr,
    )
    repaired_qc = evaluate_transcript_coding_qc(
        repaired_transcript,
        genome,
        config,
    )
    if repaired_qc.status != "pass":
        return None

    annotation = ref.source.annotation
    original_cds_indices = {
        index
        for index in ref.transcript.record_indices
        if annotation.records[index].fields[2] == CDS_FEATURE
    }
    ref.source.drop_indices.update(original_cds_indices)
    ref.transcript.record_indices.difference_update(original_cds_indices)
    ref.transcript.cds_segments = repaired_segments
    ref.transcript.cds_phase_segments = repaired_phases

    repair_number = sum(
        1
        for record in annotation.records
        if record.fields[2] == CDS_FEATURE
        and record.transcript_id == ref.transcript.transcript_id
        and "coding_qc_repair=true" in record.fields[8]
    )
    for segment_index, (*segment, phase) in enumerate(repaired_phases, start=1):
        seq_name, strand, start, end = segment
        transcript_id = ref.transcript.transcript_id
        record_id = f"{transcript_id}.cds_repair{repair_number + segment_index}"
        fields = [
            seq_name,
            ref.source.label,
            CDS_FEATURE,
            str(start),
            str(end),
            ".",
            strand,
            phase,
            (
                f"ID={record_id};Parent={transcript_id};"
                "coding_qc_repair=true;"
                f"coding_qc_repair_source={donor.source.label};"
                f"coding_qc_repair_transcript={donor.transcript.transcript_id}"
            ),
        ]
        record = AnnotationRecord(
            fields=fields,
            line_number=len(annotation.records) + 1,
            record_id=record_id,
            parents=(transcript_id,),
            gene_id=ref.transcript.gene_id,
            transcript_id=transcript_id,
        )
        annotation.records.append(record)
        new_index = len(annotation.records) - 1
        ref.transcript.record_indices.add(new_index)

    return CodingQcRepair(
        original_qc=original_qc,
        repaired_qc=repaired_qc,
        donor_source_key=donor.source.key,
        donor_source_label=donor.source.label,
        donor_source_path=donor.source.annotation.path,
        donor_transcript_id=donor.transcript.transcript_id,
        donor_gene_id=donor.transcript.gene_id,
        compatibility=compatibility,
        overlap_fraction=overlap_fraction,
    )


def repair_coding_models(
    refs: list[TranscriptRef],
    *,
    genome: dict[str, str],
    config: OrionGenoCodingQc,
) -> dict[tuple[str, str], CodingQcRepair]:
    """Repair failed prediction CDS records from compatible coding evidence."""
    candidates_by_intron: dict[tuple[tuple[str, str, int, int], ...], list[TranscriptRef]] = {}
    candidates_by_bucket: dict[tuple[str, str, int], list[TranscriptRef]] = {}
    for candidate in refs:
        if is_prediction_source(candidate.source) or candidate.source.role == SOURCE_ROLE_UTR:
            continue
        if _replacement_class(candidate, genome=genome, config=config) != "protein_coding":
            continue
        introns = transcript_exon_intron_signature(
            candidate.transcript
        ) or transcript_intron_signature(candidate.transcript)
        if introns is not None:
            candidates_by_intron.setdefault(introns, []).append(candidate)
            continue
        span = candidate.transcript.transcript_span
        if span is None:
            continue
        seq_name, strand, start, end = span
        for bucket in range(start // 100_000, end // 100_000 + 1):
            candidates_by_bucket.setdefault((seq_name, strand, bucket), []).append(candidate)

    repairs: dict[tuple[str, str], CodingQcRepair] = {}
    for ref in refs:
        if not coding_prediction(ref):
            continue
        original_qc = evaluate_transcript_coding_qc(ref.transcript, genome, config)
        if original_qc.status == "pass":
            continue
        original_introns = transcript_exon_intron_signature(
            ref.transcript
        ) or transcript_intron_signature(ref.transcript)
        if original_introns is not None:
            pool = candidates_by_intron.get(original_introns, [])
        elif ref.transcript.transcript_span is not None:
            seq_name, strand, start, end = ref.transcript.transcript_span
            pool = []
            seen: set[tuple[str, str]] = set()
            for bucket in range(start // 100_000, end // 100_000 + 1):
                for candidate in candidates_by_bucket.get((seq_name, strand, bucket), []):
                    key = transcript_ref_key(candidate)
                    if key not in seen:
                        pool.append(candidate)
                        seen.add(key)
        else:
            pool = []

        ranked: list[tuple[int, float, int, TranscriptRef, str]] = []
        for candidate in pool:
            compatibility_result = _replacement_compatibility(
                ref.transcript,
                candidate.transcript,
                min_overlap=config.replacement_min_overlap,
            )
            if compatibility_result is None or not _cds_segments_within_exons(
                ref.transcript,
                candidate.transcript,
            ):
                continue
            structure_rank, overlap_fraction = compatibility_result
            ranked.append(
                (
                    structure_rank,
                    overlap_fraction,
                    -candidate.source.order,
                    candidate,
                    "same_intron_chain" if structure_rank == 2 else "single_exon_overlap",
                )
            )
        if not ranked:
            continue
        _structure, _overlap, _order, donor, compatibility = max(
            ranked,
            key=lambda item: item[:3],
        )
        repair = _apply_coding_qc_repair(
            ref,
            donor,
            original_qc=original_qc,
            genome=genome,
            config=config,
            compatibility=compatibility,
            overlap_fraction=_overlap,
        )
        if repair is not None:
            repairs[transcript_ref_key(ref)] = repair
    return repairs


def find_coding_replacements(
    refs: list[TranscriptRef],
    *,
    genome: dict[str, str],
    config: OrionGenoCodingQc,
) -> tuple[
    dict[tuple[str, str], TranscriptCodingQc],
    dict[tuple[str, str], tuple[tuple[str, str], str]],
    dict[tuple[str, str], list[tuple[str, str]]],
]:
    qc_by_key: dict[tuple[str, str], TranscriptCodingQc] = {}
    replacements: dict[tuple[str, str], tuple[tuple[str, str], str]] = {}
    replacement_origins: dict[tuple[str, str], list[tuple[str, str]]] = {}
    orion_refs = [ref for ref in refs if coding_prediction(ref)]
    intron_index: dict[tuple[tuple[str, str, int, int], ...], list[tuple[TranscriptRef, str]]] = {}
    single_exon_index: dict[tuple[str, str, int], list[tuple[TranscriptRef, str]]] = {}
    interval_bucket_bp = 100_000
    for candidate in refs:
        if is_prediction_source(candidate.source) or candidate.source.role == SOURCE_ROLE_UTR:
            continue
        replacement_class = _replacement_class(
            candidate,
            genome=genome,
            config=config,
        )
        if not replacement_class:
            continue
        introns = transcript_exon_intron_signature(
            candidate.transcript
        ) or transcript_intron_signature(candidate.transcript)
        if introns is not None:
            intron_index.setdefault(introns, []).append((candidate, replacement_class))
            continue
        span = candidate.transcript.transcript_span
        if span is None:
            continue
        seq_name, strand, start, end = span
        for bucket in range(start // interval_bucket_bp, end // interval_bucket_bp + 1):
            single_exon_index.setdefault((seq_name, strand, bucket), []).append(
                (candidate, replacement_class)
            )

    for ref in orion_refs:
        key = transcript_ref_key(ref)
        qc = evaluate_transcript_coding_qc(ref.transcript, genome, config)
        qc_by_key[key] = qc
        if qc.status == "pass":
            continue

        original_introns = transcript_exon_intron_signature(
            ref.transcript
        ) or transcript_intron_signature(ref.transcript)
        candidate_pool: list[tuple[TranscriptRef, str]] = []
        if original_introns is not None:
            candidate_pool = intron_index.get(original_introns, [])
        elif ref.transcript.transcript_span is not None:
            seq_name, strand, start, end = ref.transcript.transcript_span
            seen_candidates: set[tuple[str, str]] = set()
            for bucket in range(start // interval_bucket_bp, end // interval_bucket_bp + 1):
                for candidate, replacement_class in single_exon_index.get(
                    (seq_name, strand, bucket), []
                ):
                    candidate_key = transcript_ref_key(candidate)
                    if candidate_key in seen_candidates:
                        continue
                    seen_candidates.add(candidate_key)
                    candidate_pool.append((candidate, replacement_class))

        ranked: list[tuple[int, float, int, int, TranscriptRef, str]] = []
        for candidate, replacement_class in candidate_pool:
            compatibility = _replacement_compatibility(
                ref.transcript,
                candidate.transcript,
                min_overlap=config.replacement_min_overlap,
            )
            if compatibility is None:
                continue
            structure_rank, overlap_fraction = compatibility
            class_rank = {
                "protein_coding": 3,
                "pseudogene": 2,
                "noncoding_rna": 1,
            }[replacement_class]
            ranked.append(
                (
                    structure_rank,
                    overlap_fraction,
                    class_rank,
                    -candidate.source.order,
                    candidate,
                    replacement_class,
                )
            )
        if not ranked:
            continue
        _structure, _overlap, _class_rank, _order, replacement, replacement_class = max(
            ranked,
            key=lambda item: item[:4],
        )
        replacement_key = transcript_ref_key(replacement)
        replacements[key] = (replacement_key, replacement_class)
        replacement_origins.setdefault(replacement_key, []).append(key)
    return qc_by_key, replacements, replacement_origins
