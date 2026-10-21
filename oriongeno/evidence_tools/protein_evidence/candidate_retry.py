"""Retry failed RNA models against independently projected protein CDS candidates."""

from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import defaultdict
import math

from ...annotation_io import parse_attributes
from .coding_support import (
    build_transcript_sequences, compute_cds_start_on_transcript, protein_cds_length,
)
from .models import CombineState


def protein_origin(protein_id: str) -> str:
    return (
        "rna_orf" if protein_id.startswith(("XLOC_", "RLOC_", "MSTRG", "STRG"))
        else "external_protein_alignment"
    )


def intervals(lines: list[str]) -> tuple[tuple[int, int], ...]:
    return tuple(sorted(
        (int(fields[3]), int(fields[4]))
        for line in lines if (fields := line.split("\t"))
    ))


def compatible_cds(
    rna_exons: tuple[tuple[int, int], ...], cds_exons: tuple[tuple[int, int], ...]
) -> bool:
    if not cds_exons:
        return False
    if not all(
        any(left <= start <= end <= right for left, right in rna_exons)
        for start, end in cds_exons
    ):
        return False
    rna_junctions = {(first[1], second[0]) for first, second in zip(rna_exons, rna_exons[1:])}
    return all(
        (first[1], second[0]) in rna_junctions
        for first, second in zip(cds_exons, cds_exons[1:])
    )


def external_support_details(
    rna_exons: tuple[tuple[int, int], ...], cds_exons: tuple[tuple[int, int], ...]
) -> dict[str, object]:
    if not cds_exons:
        return {}
    rna_junctions = {(first[1], second[0]) for first, second in zip(rna_exons, rna_exons[1:])}
    if not all(
        (first[1], second[0]) in rna_junctions
        for first, second in zip(cds_exons, cds_exons[1:])
    ):
        return {}
    covered = 0
    for start, end in cds_exons:
        overlaps = [
            min(end, right) - max(start, left) + 1
            for left, right in rna_exons if left <= end and right >= start
        ]
        if len(overlaps) != 1:
            return {}
        covered += overlaps[0]
    total = sum(end - start + 1 for start, end in cds_exons)
    if covered * 5 < total * 4:
        return {}
    return {
        "CDS_nt": total, "RNA_covered_CDS_nt": covered,
        "CDS_coverage": covered / total, "terminal_overhang_nt": total - covered,
        "retry_compatible": compatible_cds(rna_exons, cds_exons),
        "CDS_coordinates": [[start, end] for start, end in cds_exons],
    }


def protein_quality(
    record: str, quality_metadata: dict[str, object] | None = None,
) -> dict[str, object]:
    if quality_metadata is not None:
        return {
            key: quality_metadata.get(key)
            for key in (
                "quality_status", "conservative_identity", "query_coverage", "frameshifts", "stops",
            )
        }
    attributes = parse_attributes(record.split("\t")[8])

    def numeric(*names: str) -> float | None:
        for name in names:
            try:
                value = float(attributes[name])
                if math.isfinite(value) and value >= 0:
                    return value
            except (KeyError, ValueError):
                continue
        return None

    values = []
    for key in ("identity", "similarity"):
        value = numeric(key)
        if value is not None and value <= 100:
            values.append(value / 100)
    for key in ("Identity", "Positive"):
        value = numeric(key)
        if value is not None and value <= 1:
            values.append(value)
    identity = min(values) if values else None
    coverage = numeric("query_coverage", "querycoverage", "protein_query_coverage")
    if coverage is not None and coverage > 100:
        coverage = None
    if coverage is not None and coverage > 1:
        coverage /= 100
    frameshifts = numeric("Frameshift", "frameshift", "frameshifts", "fs")
    stops = numeric("StopCodon", "stopcodon", "stop_count", "stops", "st")
    defects = bool((frameshifts is not None and frameshifts > 0) or (stops is not None and stops > 0))
    status = (
        "defective" if defects else "weak" if (
            (identity is not None and identity < 0.8) or (coverage is not None and coverage < 0.8)
        ) else "strong" if all(
            value is not None for value in (identity, coverage, frameshifts, stops)
        ) else "unknown"
    )
    return {
        "quality_status": status, "conservative_identity": identity,
        "query_coverage": coverage, "frameshifts": frameshifts, "stops": stops,
    }


class ProteinIntervalIndex:
    def __init__(self, state: CombineState):
        self.ends = state.protein_end
        self.members: dict[tuple[str, str], list[str]] = defaultdict(list)
        for protein_id, record in state.protein.items():
            if protein_origin(protein_id) == "rna_orf":
                continue
            fields = record.split("\t")
            self.members[(fields[0], fields[6])].append(protein_id)
        self.starts: dict[tuple[str, str], list[int]] = {}
        self.maximum_ends: dict[tuple[str, str], list[int]] = {}
        for group, members in self.members.items():
            members.sort(key=lambda protein_id: (state.protein_start[protein_id], protein_id))
            self.starts[group] = [state.protein_start[protein_id] for protein_id in members]
            maximum = 0
            ends = []
            for protein_id in members:
                maximum = max(maximum, state.protein_end[protein_id])
                ends.append(maximum)
            self.maximum_ends[group] = ends

    def overlapping(self, seqid: str, strand: str, start: int, end: int) -> list[str]:
        group = (seqid, strand)
        if group not in self.members:
            return []
        left = bisect_left(self.maximum_ends[group], start)
        right = bisect_right(self.starts[group], end)
        return [protein_id for protein_id in self.members[group][left:right] if self.ends[protein_id] >= start]


def candidate_state(
    state: CombineState, transcript_id: str, protein_id: str, record: str, exons: list[str]
) -> CombineState:
    attempt = CombineState(
        ext_length=state.ext_length, keep_contains=state.keep_contains,
        discard_contains=state.discard_contains, final_pass=state.final_pass,
        output_partial=state.output_partial, lncRNA_TPM=state.lncRNA_TPM,
    )
    fields = record.split("\t")
    attributes = parse_attributes(fields[8])
    attributes.update({"cmp_ref": protein_id, "class_code": "k"})
    fields[8] = ";".join(f"{key}={value}" for key, value in attributes.items())
    attempt.transcript[transcript_id] = "\t".join(fields)
    attempt.transcript_gff[transcript_id] = list(exons)
    attempt.transcript_cds[transcript_id] = protein_id
    attempt.transcript_class[transcript_id] = "k"
    attempt.transcript_source[transcript_id] = state.transcript_source[transcript_id]
    attempt.transcript_contained[transcript_id] = state.transcript_contained.get(transcript_id, 0)
    attempt.transcript_ori[transcript_id] = fields[6]
    attempt.transcript_original_bounds[transcript_id] = (int(fields[3]), int(fields[4]))
    attempt.transcript_cds_start[transcript_id] = state.protein_start[protein_id]
    attempt.transcript_cds_end[transcript_id] = state.protein_end[protein_id]
    attempt.transcript_cds_start_codon[transcript_id] = "MISSING"
    attempt.transcript_cds_end_codon[transcript_id] = "MISSING"
    attempt.transcript_cds_modified[transcript_id] = 0
    attempt.protein[protein_id] = state.protein[protein_id]
    attempt.protein_cds[protein_id] = state.protein_cds[protein_id]
    attempt.protein_start[protein_id] = state.protein_start[protein_id]
    attempt.protein_end[protein_id] = state.protein_end[protein_id]
    attempt.genome_seqs = state.genome_seqs
    attempt.mito_contigs = state.mito_contigs
    attempt.start_pwm = state.start_pwm
    attempt.donor_freq = state.donor_freq
    attempt.acceptor_freq = state.acceptor_freq
    attempt.donor_length = state.donor_length
    attempt.acceptor_length = state.acceptor_length
    attempt.pwms_defined = state.pwms_defined
    attempt.original_transcript_name = state.original_transcript_name
    build_transcript_sequences(attempt)
    return attempt


def accept_candidate(state: CombineState, attempt: CombineState, transcript_id: str) -> None:
    for name in (
        "transcript", "transcript_gff", "transcript_cds", "transcript_class",
        "transcript_source", "transcript_contained", "transcript_ori", "transcript_original_bounds",
        "transcript_cds_start", "transcript_cds_end", "transcript_cds_start_codon",
        "transcript_cds_end_codon", "transcript_cds_modified", "transcript_seqs",
        "transcript_seqs_5pext", "transcript_seqs_3pext", "transcript_seqs_5pext_actual",
        "transcript_seqs_3pext_actual",
    ):
        getattr(state, name)[transcript_id] = getattr(attempt, name)[transcript_id]
    state.transcript_cds_start_on_transcript.pop(transcript_id, None)
    state.transcript_cds_stop_on_transcript.pop(transcript_id, None)


def retry_failed_coding_transcripts(state: CombineState) -> None:
    from .coding import complete_cds_projection, process_coding_transcripts

    for transcript_id, failure in state.coding_failures.items():
        failure.setdefault("origin", protein_origin(str(failure["protein_id"])))
        failure.setdefault("strong_support", False)
        failure.setdefault("structural_support", False)
        failure.setdefault("quality_status", "unknown")
        failure.setdefault("supporting_protein_ids", [])
        failure.setdefault("boundary_overlap", [])
        failure.setdefault("attempts", [])
    failed_ids = [
        transcript_id for transcript_id in state.coding_rna_originals
        if state.transcript_class.get(transcript_id) == "NA" and transcript_id in state.coding_failures
    ]
    if not failed_ids:
        return
    index = ProteinIntervalIndex(state)
    copied_fields = ("frameshifts", "stops", "conservative_identity", "query_coverage")
    quality_order = {"strong": 0, "unknown": 1, "defective": 2, "weak": 3}
    for transcript_id in failed_ids:
        record, exons, _ = state.coding_rna_originals[transcript_id]
        fields = record.split("\t")
        rna_exons = intervals(exons)
        failure = state.coding_failures[transcript_id]
        primary_protein = str(failure["protein_id"])
        failure["primary_origin"] = protein_origin(primary_protein)
        candidates = index.overlapping(fields[0], fields[6], rna_exons[0][0], rna_exons[-1][1])
        if primary_protein not in candidates and protein_origin(primary_protein) == "rna_orf":
            candidates.insert(0, primary_protein)
        compatible = []
        external_qualities = []
        for protein_id in candidates:
            cds_exons = intervals(state.protein_cds.get(protein_id, []))
            quality = protein_quality(
                state.protein[protein_id], state.protein_alignment_quality.get(protein_id),
            )
            retry_compatible = compatible_cds(rna_exons, cds_exons)
            if retry_compatible:
                compatible.append((protein_id, cds_exons, quality))
            support = external_support_details(rna_exons, cds_exons)
            if support and protein_origin(protein_id) == "external_protein_alignment":
                external_qualities.append(quality["quality_status"])
                failure["supporting_protein_ids"].append(protein_id)
                failure["structural_support"] = True
                if not retry_compatible:
                    failure["boundary_overlap"].append({"protein_id": protein_id, **support})
                if quality["quality_status"] == "strong":
                    failure["strong_support"] = True
                if quality["quality_status"] == "defective":
                    failure.setdefault("alignment_disabling_evidence", []).append({
                        "protein_id": protein_id, "frameshifts": quality["frameshifts"], "stops": quality["stops"],
                    })
        if external_qualities:
            failure["quality_status"] = min(external_qualities, key=quality_order.__getitem__)
        compatible.sort(key=lambda item: (
            item[0] != primary_protein, quality_order[item[2]["quality_status"]],
            -sum(end - start + 1 for start, end in item[1]), item[0],
        ))
        for phase in ("original_projection", "candidate_repair"):
            attempted_chains = set()
            for protein_id, cds_exons, quality in compatible:
                phase_signature = tuple(
                    line.split("\t")[7]
                    for line in sorted(state.protein_cds[protein_id], key=lambda line: int(line.split("\t")[3]))
                )
                signature = (cds_exons, phase_signature)
                if signature in attempted_chains:
                    continue
                attempted_chains.add(signature)
                attempt = candidate_state(state, transcript_id, protein_id, record, exons)
                start_offset = compute_cds_start_on_transcript(attempt, transcript_id, fields[6] == "+")
                end_offset = start_offset + protein_cds_length(attempt, protein_id)
                projection_valid = complete_cds_projection(
                    attempt.transcript_seqs[transcript_id], start_offset, end_offset,
                    1 if fields[0] in state.mito_contigs else 0,
                )
                if phase == "original_projection" and not projection_valid:
                    accepted = False
                    attempt_failure = {"reason": "original_projection_not_complete_ORF"}
                else:
                    process_coding_transcripts(attempt, prefer_complete_projection=True)
                    accepted = attempt.transcript_class[transcript_id] != "NA"
                    attempt_failure = attempt.coding_failures.get(transcript_id, {})
                result = {
                    "protein_id": protein_id, "origin": protein_origin(protein_id),
                    "phase": phase, "accepted": accepted,
                    "reason": "accepted" if accepted else attempt_failure.get("reason", "CDS_validation_failed"),
                    "failure_reasons": attempt_failure.get("failure_reasons", []),
                    "override_applied": False, "override_skip_reason": "unbound_candidate",
                    "quality_status": quality["quality_status"],
                    **{key: quality[key] for key in copied_fields},
                }
                if accepted:
                    start = attempt.transcript_cds_start[transcript_id]
                    end = attempt.transcript_cds_end[transcript_id]
                    projected = [
                        (max(start, left), min(end, right))
                        for left, right in intervals(attempt.transcript_gff[transcript_id])
                        if left <= end and right >= start
                    ]
                    result.update({
                        "CDS_nt": sum(right - left + 1 for left, right in projected),
                        "CDS_coordinates": [[left, right] for left, right in projected],
                        "start_codon": attempt.transcript_cds_start_codon[transcript_id],
                        "stop_codon": attempt.transcript_cds_end_codon[transcript_id],
                    })
                failure["attempts"].append(result)
                state.stdout.append(
                    f"DEBUG coding candidate retry transcript {transcript_id} protein {protein_id} "
                    f"phase {phase} result {'accepted' if accepted else 'rejected'} reason {result['reason']}\n"
                )
                if accepted:
                    accept_candidate(state, attempt, transcript_id)
                    failure.update({"resolved": True, "winner_protein_id": protein_id})
                    break
            if failure.get("winner_protein_id"):
                break
