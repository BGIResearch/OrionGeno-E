"""Shared, side-effect-free primitives for evidence CDS processing."""

from __future__ import annotations

from dataclasses import dataclass
from collections.abc import Callable, Iterable

from ..annotation_io import parse_attributes
from .codon_utils import valid_stop
from .sequence_utils import compat_substr, reverse_complement


@dataclass(frozen=True)
class ProteinCdsIndex:
    records: dict[str, str]
    cds_lines: dict[str, list[str]]
    starts: dict[str, int]
    ends: dict[str, int]


def load_protein_cds(lines: Iterable[str]) -> ProteinCdsIndex:
    """Index protein-alignment genes and their contiguous CDS records."""
    records: dict[str, str] = {}
    cds_lines: dict[str, list[str]] = {}
    starts: dict[str, int] = {}
    ends: dict[str, int] = {}
    protein_id = ""
    current_cds: list[str] = []
    start = 0
    end = 0

    for raw_line in lines:
        line = raw_line.rstrip("\n")
        fields = line.split("\t")
        if len(fields) < 9:
            continue
        attributes = parse_attributes(fields[8])
        if fields[2] == "gene":
            if protein_id:
                cds_lines[protein_id] = list(current_cds)
                starts[protein_id] = start
                ends[protein_id] = end
            current_cds = []
            protein_id = attributes.get("ID", "")
            start = int(fields[3])
            end = int(fields[4])
            if protein_id in records:
                raise RuntimeError(
                    f"error in line {line}, protein ID {protein_id} already exists in {records[protein_id]}"
                )
            records[protein_id] = line
        elif fields[2].upper() == "CDS":
            current_cds.append(line)

    if protein_id:
        cds_lines[protein_id] = list(current_cds)
        starts[protein_id] = start
        ends[protein_id] = end
    return ProteinCdsIndex(records, cds_lines, starts, ends)


def replace_exon_coords(template_fields: list[str], start: int, end: int) -> str:
    return "\t".join(template_fields[:3] + [str(start), str(end)] + template_fields[5:])


def finalize_annotated_transcript(
    transcript_id: str,
    exons: list[str],
    *,
    transcript: dict[str, str],
    transcript_u: dict[str, str],
    transcript_cds: dict[str, str],
    protein_cds: dict[str, list[str]],
    protein_starts: dict[str, int],
    protein_ends: dict[str, int],
    transcript_gff: dict[str, list[str]],
    transcript_gff_u: dict[str, list[str]],
    transcript_orientations: dict[str, str],
    orientation: str,
    output: list[str],
    final_record: bool,
    keep_unclassified: Callable[[bool, list[str]], bool],
    updated_message: Callable[[str], str],
) -> None:
    """Finalize one annotated transcript shared by CDS checking and combining."""
    if transcript_id in transcript:
        if not exons:
            transcript_gff[transcript_id] = []
            transcript_orientations[transcript_id] = orientation
            return

        protein_id = transcript_cds[transcript_id]
        if final_record:
            fields = exons[0].split("\t")
            if int(fields[3]) > protein_starts[protein_id]:
                fields[3] = str(protein_starts[protein_id])
            exons[0] = "\t".join(fields)
            fields = exons[-1].split("\t")
            if int(fields[4]) < protein_ends[protein_id]:
                fields[4] = str(protein_ends[protein_id])
            exons[-1] = "\t".join(fields)
        else:
            transcript_fields = transcript[transcript_id].split("\t")
            fields = exons[0].split("\t")
            protein_fields = protein_cds[protein_id][0].split("\t")
            if int(fields[3]) > int(protein_fields[3]):
                output.append(f"DEBUG longer 5' for {transcript[transcript_id]}\n")
                output.extend(line + "\n" for line in protein_cds[protein_id])
                output.extend(line + "\n" for line in exons)
                if int(fields[3]) <= int(protein_fields[4]):
                    fields[3] = protein_fields[3]
                    transcript_fields[3] = fields[3]
                    exons[0] = "\t".join(fields)
                else:
                    output.append(f"DEBUG extra exons 5' for {transcript_id}\n")
                    starts = [int(protein_fields[3])]
                    ends = [int(protein_fields[4])]
                    found_junction = False
                    for protein_exon in protein_cds[protein_id][1:]:
                        protein_fields = protein_exon.split("\t")
                        starts.append(int(protein_fields[3]))
                        ends.append(int(protein_fields[4]))
                        if int(protein_fields[4]) == int(fields[4]):
                            found_junction = True
                            break
                    if found_junction:
                        replacement = [
                            replace_exon_coords(fields, starts[index], ends[index])
                            for index in range(len(starts))
                        ]
                        exons[:] = replacement + exons[1:]
                        output.append(f"DEBUG fixed 5' for {transcript_id}\n")
                        output.extend(line + "\n" for line in exons)
                        transcript_fields[3] = str(starts[0])

            fields = exons[-1].split("\t")
            protein_fields = protein_cds[protein_id][-1].split("\t")
            if int(fields[4]) < int(protein_fields[4]):
                output.append(f"DEBUG longer 3' for {transcript[transcript_id]}\n")
                output.extend(line + "\n" for line in protein_cds[protein_id])
                output.extend(line + "\n" for line in exons)
                if int(fields[4]) >= int(protein_fields[3]):
                    fields[4] = protein_fields[4]
                    transcript_fields[4] = fields[4]
                    exons[-1] = "\t".join(fields)
                else:
                    output.append(f"DEBUG extra exons 3' for {transcript_id}\n")
                    starts = [int(protein_fields[3])]
                    ends = [int(protein_fields[4])]
                    found_junction = False
                    for protein_exon in reversed(protein_cds[protein_id][:-1]):
                        protein_fields = protein_exon.split("\t")
                        starts.insert(0, int(protein_fields[3]))
                        ends.insert(0, int(protein_fields[4]))
                        if int(protein_fields[3]) == int(fields[3]):
                            found_junction = True
                            break
                    if found_junction:
                        replacement = [
                            replace_exon_coords(fields, starts[index], ends[index])
                            for index in range(len(starts))
                        ]
                        exons[:] = exons[:-1] + replacement
                        output.append(f"DEBUG fixed 3' for {transcript_id}\n")
                        output.extend(line + "\n" for line in exons)
                        transcript_fields[4] = str(ends[-1])

            transcript[transcript_id] = "\t".join(transcript_fields)
            output.append(updated_message(transcript_id))

        transcript_gff[transcript_id] = list(exons)
        transcript_orientations[transcript_id] = orientation
    elif transcript_id in transcript_u and keep_unclassified(final_record, exons):
        transcript_gff_u[transcript_id] = list(exons)


def cds_length(cds_lines: Iterable[str]) -> int:
    return sum(int(fields[4]) - int(fields[3]) + 1 for line in cds_lines if (fields := line.split("\t")))


def assemble_transcript_sequence(exons: Iterable[str], genome: dict[str, str], transcript_id: str) -> str:
    """Assemble exons in transcript order, including reverse-complement handling."""
    sequence: list[str] = []
    strand = ""
    for exon in exons:
        fields = exon.split("\t")
        chromosome = fields[0]
        if chromosome not in genome:
            raise RuntimeError(f"Genome sequence {chromosome} needed for transcript {transcript_id} not found!")
        sequence.append(compat_substr(genome[chromosome], int(fields[3]) - 1, int(fields[4]) - int(fields[3]) + 1))
        strand = fields[6]
    assembled = "".join(sequence)
    return reverse_complement(assembled) if strand == "-" else assembled


def transcript_offset_for_genomic_position(exons: list[str], position: int, forward: bool) -> int:
    """Convert a genomic CDS start/end coordinate to a transcript offset."""
    offset = 0
    previous_fields: list[str] | None = None
    for exon in exons if forward else reversed(exons):
        fields = exon.split("\t")
        exon_start = int(fields[3])
        exon_end = int(fields[4])
        if forward:
            if exon_start <= position <= exon_end:
                return offset + position - exon_start
            previous_end = int(previous_fields[4]) if previous_fields is not None else 0
            if previous_end < position < exon_start:
                return offset + position - exon_start - 1
        else:
            if exon_start <= position <= exon_end:
                return offset + exon_end - position
            previous_start = int(previous_fields[3]) if previous_fields is not None else 0
            if exon_end < position < previous_start:
                return offset + exon_end - position - 1
        offset += exon_end - exon_start + 1
        previous_fields = fields
    return offset


def transcript_cds_bounds(exons: list[str], start_offset: int, end_offset: int, forward: bool) -> tuple[int, int]:
    """Map transcript-relative half-open CDS coordinates back to genome coordinates."""
    ordered_exons = exons if forward else list(reversed(exons))
    covered = 0
    first = 0
    second = 0
    for exon in ordered_exons:
        fields = exon.split("\t")
        exon_start = int(fields[3])
        exon_end = int(fields[4])
        covered += exon_end - exon_start + 1
        if covered > start_offset:
            first = exon_end - (covered - start_offset) + 1 if forward else exon_start + (covered - start_offset) - 1
            break
    covered = 0
    for exon in ordered_exons:
        fields = exon.split("\t")
        exon_start = int(fields[3])
        exon_end = int(fields[4])
        covered += exon_end - exon_start + 1
        if covered >= end_offset:
            second = exon_end - (covered - end_offset) if forward else exon_start + (covered - end_offset)
            break
    return (first, second) if forward else (second, first)


def first_in_frame_stop(sequence: str, start_offset: int, end_offset: int, genetic_code: int) -> int | None:
    """Return the first internal stop-codon offset, if any."""
    for offset in range(start_offset, end_offset - 3, 3):
        if valid_stop(compat_substr(sequence, offset, 3), genetic_code):
            return offset
    return None
