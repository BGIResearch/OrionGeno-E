"""Readthrough detection and removal tools."""

from __future__ import annotations

import re
import sys
from pathlib import Path
from typing import Iterable, TextIO


# --- detect_readthrough_exons ---

TRANSCRIPT_RE = re.compile(
    r'^transcript_id "(\S+)"; gene_id (.+); cmp_ref "(\S+)"; class_code "(k|=|j|c|m|n|o|i|y)"'
)


def _load_protein_bounds(lines: Iterable[str]) -> tuple[dict[str, int], dict[str, int]]:
    starts: dict[str, int] = {}
    ends: dict[str, int] = {}
    for raw_line in lines:
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) < 9 or fields[2] != "gene":
            continue
        attrs = fields[8].split(";")
        protein_id = attrs[0][3:]
        starts[protein_id] = int(fields[3])
        ends[protein_id] = int(fields[4])
    return starts, ends


def _format_transcript_name(transcript_id: str) -> str:
    parts = transcript_id.split(".")
    return ".".join(parts[:-1]) + " " + parts[-1]


def detect_readthrough_exon_lines(
    protein_gff_lines: Iterable[str],
    annotated_gtf_lines: Iterable[str],
) -> list[str]:
    protein_starts, protein_ends = _load_protein_bounds(protein_gff_lines)
    output: list[str] = []
    protein_id = ""
    transcript_id = ""
    transcript_name = ""
    flag = False

    for raw_line in annotated_gtf_lines:
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) < 9:
            continue

        if fields[2] == "transcript":
            flag = False
            match = TRANSCRIPT_RE.match(fields[8])
            if match:
                transcript_id = match.group(1)
                protein_id = match.group(3)
                transcript_name = _format_transcript_name(transcript_id)
                protein_start = protein_starts.get(protein_id, 0)
                protein_end = protein_ends.get(protein_id, 0)
                transcript_start = int(fields[3])
                transcript_end = int(fields[4])
                if fields[6] == "+":
                    flag = (
                        transcript_id.endswith("5p") and protein_end <= transcript_end
                    ) or (
                        transcript_id.endswith("3p") and protein_start >= transcript_start
                    )
                elif fields[6] == "-":
                    flag = (
                        transcript_id.endswith("5p") and protein_start >= transcript_start
                    ) or (
                        transcript_id.endswith("3p") and protein_end <= transcript_end
                    )
        elif fields[2] == "exon" and flag:
            protein_start = protein_starts.get(protein_id, 0)
            protein_end = protein_ends.get(protein_id, 0)
            exon_start = int(fields[3])
            exon_end = int(fields[4])
            if fields[6] == "+" and (
                (transcript_id.endswith("5p") and protein_end >= exon_start)
                or (transcript_id.endswith("3p") and protein_start <= exon_end)
            ):
                output.append(
                    f"{transcript_name} {fields[3]} {fields[4]} {fields[6]} {protein_start} {protein_end}\n"
                )
            if fields[6] == "-" and (
                (transcript_id.endswith("5p") and protein_start <= exon_end)
                or (transcript_id.endswith("3p") and protein_end >= exon_start)
            ):
                output.append(
                    f"{transcript_name} {fields[3]} {fields[4]} {fields[6]} {protein_start} {protein_end}\n"
                )

    return output


def detect_readthrough_exons_main(argv: list[str] | None = None, stdin: TextIO | None = None, stdout: TextIO | None = None) -> None:
    args = sys.argv[1:] if argv is None else list(argv)
    if len(args) != 1:
        raise SystemExit("Usage: detect_readthrough_exons PROTEIN_GFF < ANNOTATED_GTF")
    input_handle = sys.stdin if stdin is None else stdin
    output_handle = sys.stdout if stdout is None else stdout
    with Path(args[0]).open(encoding="utf-8") as protein_handle:
        for line in detect_readthrough_exon_lines(protein_handle, input_handle):
            output_handle.write(line)


# --- detect_readthroughs ---

LOCUS_RE = re.compile(r"^ID=(\S+);locus=(\S+)$")


def _get(mapping: dict[str, int], transcript_id: str) -> int:
    return mapping.get(transcript_id, 0)


def _check_readthroughs(
    transcripts: list[str],
    start_cds: dict[str, int],
    end_cds: dict[str, int],
    start_exon: dict[str, int],
    end_exon: dict[str, int],
) -> list[str]:
    output: list[str] = []
    for skip_index, skipped_transcript in enumerate(transcripts):
        first_index = 1 if skip_index == 0 else 0
        if first_index < 0 or first_index >= len(transcripts):
            continue
        first_transcript = transcripts[first_index]
        last_cds_end = _get(end_cds, first_transcript)
        last_exon_end = _get(end_exon, first_transcript)

        # Earlier isoforms may connect intervals separated among later models.
        for index, transcript_id in enumerate(transcripts):
            if index == skip_index:
                continue
            if (
                _get(start_exon, transcript_id) > last_exon_end
                and _get(start_cds, transcript_id) > last_cds_end
            ):
                output.append(f"{skipped_transcript}\n")
                break
            last_cds_end = max(last_cds_end, _get(end_cds, transcript_id))
            last_exon_end = max(last_exon_end, _get(end_exon, transcript_id))
    return output


def detect_readthrough_lines(lines: Iterable[str]) -> list[str]:
    transcript_id = ""
    gene_id = ""
    current_gene = ""
    transcripts: list[str] = []
    start_cds: dict[str, int] = {}
    end_cds: dict[str, int] = {}
    start_exon: dict[str, int] = {}
    end_exon: dict[str, int] = {}
    output: list[str] = []

    for raw_line in lines:
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) < 3:
            continue

        feature = fields[2]
        if feature in {"mRNA", "gene"}:
            match = LOCUS_RE.match(fields[8]) if len(fields) > 8 else None
            if not match:
                transcript_id = ""
                gene_id = ""
                continue
            transcript_id = match.group(1)
            gene_id = match.group(2)

            end_cds[transcript_id] = 0
            end_exon[transcript_id] = 0
            if gene_id != current_gene:
                if len(transcripts) > 4:
                    output.extend(
                        _check_readthroughs(transcripts, start_cds, end_cds, start_exon, end_exon)
                    )
                transcripts = []
                current_gene = gene_id
            transcripts.append(transcript_id)
        elif feature == "CDS" and transcript_id:
            if transcript_id not in start_cds:
                start_cds[transcript_id] = int(fields[3])
            end_cds[transcript_id] = max(_get(end_cds, transcript_id), int(fields[4]))
        elif feature == "exon" and transcript_id:
            if transcript_id not in start_exon:
                start_exon[transcript_id] = int(fields[3])
            end_exon[transcript_id] = max(_get(end_exon, transcript_id), int(fields[4]))

    if len(transcripts) > 4:
        output.extend(_check_readthroughs(transcripts, start_cds, end_cds, start_exon, end_exon))
    return output


def detect_readthroughs_main(stdin: TextIO | None = None, stdout: TextIO | None = None) -> None:
    input_handle = sys.stdin if stdin is None else stdin
    output_handle = sys.stdout if stdout is None else stdout
    for line in detect_readthrough_lines(input_handle):
        output_handle.write(line)


# --- remove_readthrough_exons ---

TRANSCRIPT_ID_RE = re.compile(r'transcript_id "(\S+)";')


def _load_readthrough_edits(lines: Iterable[str]) -> tuple[set[str], dict[str, str]]:
    removed_exons: set[str] = set()
    cut_exons: dict[str, str] = {}

    for raw_line in lines:
        fields = re.split(r"\s", raw_line.rstrip("\n"))
        if len(fields) < 5:
            continue

        transcript_id, side, start, end, strand = fields[:5]
        removed_exons.add(f"{transcript_id} {start} {end} {strand}")
        if (side == "5p" and strand == "+") or (side == "3p" and strand == "-"):
            cut_exons[f"{transcript_id} {start}"] = end
        else:
            cut_exons[f"{transcript_id} {end}"] = start

    return removed_exons, cut_exons


def remove_readthrough_exon_lines(gtf_lines: Iterable[str], readthrough_lines: Iterable[str]) -> list[str]:
    removed_exons, cut_exons = _load_readthrough_edits(readthrough_lines)
    output: list[str] = []
    transcript_id = ""

    for raw_line in gtf_lines:
        fields = raw_line.split("\t")
        if len(fields) > 8:
            match = TRANSCRIPT_ID_RE.search(fields[8])
            if match:
                transcript_id = match.group(1)

        if len(fields) > 6 and fields[2] == "exon":
            if f"{transcript_id} {fields[3]} {fields[4]} {fields[6]}" in removed_exons:
                continue
            fields[4] = cut_exons.get(f"{transcript_id} {fields[4]}", fields[4])
            fields[3] = cut_exons.get(f"{transcript_id} {fields[3]}", fields[3])
            output.append("\t".join(fields))
        else:
            output.append(raw_line)

    return output


def remove_readthrough_exons_main(argv: list[str] | None = None, stdin: TextIO | None = None, stdout: TextIO | None = None) -> None:
    args = sys.argv[1:] if argv is None else list(argv)
    if len(args) != 1:
        raise SystemExit("Usage: remove_readthrough_exons GTF_FILE < READTHROUGH_EXONS")
    input_handle = sys.stdin if stdin is None else stdin
    output_handle = sys.stdout if stdout is None else stdout
    with Path(args[0]).open(encoding="utf-8") as gtf_handle:
        for line in remove_readthrough_exon_lines(gtf_handle, input_handle):
            output_handle.write(line)
