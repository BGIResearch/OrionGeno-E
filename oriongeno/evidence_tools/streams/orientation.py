"""Orientation operations for streams."""

from __future__ import annotations

import re
from typing import Iterable

from .records import (
    TRANSCRIPT_ID_RE,
    emit,
    line_fields,
)


def reverse_single_exon_tlf_lines(lines: Iterable[str]) -> list[str]:
    output: list[str] = []
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9 or fields[6] == ".":
            continue
        if "exonCount=1;" in fields[8]:
            fields[6] = "-" if fields[6] == "+" else "+"
            output.append(emit(fields))
    return output


def compatible_single_exon_id_lines(lines: Iterable[str]) -> list[str]:
    """Return single-exon transcript IDs not conflicting with multi-exon loci."""
    output: list[str] = []
    pattern = re.compile(r'transcript_id "(\S+)";.*class_code "([emipux])";')
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9 or fields[2] != "transcript":
            continue
        match = pattern.search(fields[8])
        if match:
            output.append(match.group(1) + "\n")
    return output


def extract_misoriented_id_lines(lines: Iterable[str]) -> list[str]:
    output: list[str] = []
    pattern = re.compile(r'transcript_id "(\S+)";.+ class_code "(=|k)";')
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9:
            continue
        match = pattern.search(fields[8])
        if match:
            output.append(match.group(1) + "\n")
    return output


def apply_misoriented_orientation_lines(
    annotated_lines: Iterable[str], misoriented_lines: Iterable[str], merged_lines: Iterable[str]
) -> list[str]:
    misoriented = {line.strip() for line in misoriented_lines if line.strip()}
    orientation: dict[str, str] = {}
    for raw_line in annotated_lines:
        fields = line_fields(raw_line)
        if len(fields) < 9:
            continue
        match = re.search(r'^transcript_id "(\S+)"; gene_id', fields[8])
        if fields[2] == "transcript" and match:
            orientation[match.group(1)] = fields[6]
    output: list[str] = []
    for raw_line in merged_lines:
        fields = line_fields(raw_line)
        if len(fields) < 9:
            continue
        match = TRANSCRIPT_ID_RE.search(fields[8])
        if not match:
            continue
        transcript_id = match.group(1)
        if transcript_id in misoriented:
            fields[6] = "-" if fields[6] == "+" else "+"
        if transcript_id in orientation and fields[6] == ".":
            fields[6] = orientation[transcript_id]
        if fields[6] != ".":
            output.append(emit(fields))
    return output
