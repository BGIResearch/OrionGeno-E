"""Readthrough operations for streams."""

from __future__ import annotations

import re
from typing import Iterable

from .records import (
    emit,
    line_fields,
)


def readthrough_equal_transcript_lines(lines: Iterable[str]) -> list[str]:
    output: list[str] = []
    flag = False
    transcript_id = ""
    pattern = re.compile(r'^transcript_id "(\S+)";(.+)class_code "="')
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9:
            continue
        if fields[2] == "transcript":
            flag = False
            match = pattern.search(fields[8])
            if match:
                parts = match.group(1).split(":")
                if len(parts) >= 3:
                    suffix = parts[-1][-2:]
                    transcript_id = f"{parts[0]}.{suffix}:{parts[1]}:{parts[2][:-3]}"
                    fields[8] = f'transcript_id "{transcript_id}"; gene_id "{transcript_id}"'
                    flag = True
                    output.append(emit(fields))
        elif fields[2] == "exon" and flag:
            fields[8] = f'transcript_id "{transcript_id}"; gene_id "{transcript_id}"'
            output.append(emit(fields))
    return output


def k_gff_readthrough_input_lines(lines: Iterable[str]) -> list[str]:
    output: list[str] = []
    transcript_id = ""
    pattern = re.compile(
        r"^ID=(\S+);Parent=(\S+);EvidenceProteinID=(\S+);EvidenceTranscriptID=(\S+);StartCodon"
    )
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9 or fields[0].startswith("#") or fields[2] == "gene":
            continue
        match = pattern.search(fields[8])
        if match:
            transcript_id = match.group(4)
            fields[8] = f"ID={transcript_id}"
        else:
            fields[8] = f"Parent={transcript_id}"
        output.append(emit(fields))
    return output
