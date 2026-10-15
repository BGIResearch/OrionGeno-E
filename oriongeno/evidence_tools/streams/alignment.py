"""Alignment operations for streams."""

from __future__ import annotations

import math
import os
from typing import Iterable

from .records import (
    to_float,
    to_int,
)


def auto_max_intron_text(lines: Iterable[str], ploidy: str) -> str:
    p = to_int(ploidy)
    if p <= 0:
        p = 2
    for raw_line in lines:
        fields = raw_line.split()
        if len(fields) < 2:
            continue
        max_intron = int(math.sqrt(to_float(fields[1]) / 1000 / p * 2) * 1000)
        if max_intron < 100000:
            max_intron = 100000
        return str(max_intron)
    return "100000"


def kmer_value_for_file(path: str) -> str:
    return "6" if os.stat(path).st_size > 1_000_000_000 else "5"


def filter_alt_est_sam_lines(lines: Iterable[str]) -> list[str]:
    seen: dict[str, int] = {}
    output: list[str] = []
    for raw_line in lines:
        fields = raw_line.split()
        if len(fields) < 5:
            continue
        count = seen.get(fields[0], 0)
        if count < 2 or to_float(fields[4]) > 0:
            seen[fields[0]] = count + 1
            output.append(raw_line if raw_line.endswith("\n") else raw_line + "\n")
    return output


def duplicate_alt_est_sam_lines(lines: Iterable[str], copies: int = 6) -> list[str]:
    output: list[str] = []
    for raw_line in lines:
        line = raw_line.rstrip("\n")
        if line.startswith("@"):
            output.append(line + "\n")
            continue
        fields = line.split("\t")
        if not fields:
            continue
        for index in range(1, copies + 1):
            output.append(fields[0] + f".{index}\t" + "\t".join(fields[1:]) + "\n")
    return output


def filter_by_contig_lines(lines: Iterable[str], contig_lines: Iterable[str]) -> list[str]:
    keep = {line.strip() for line in contig_lines if line.strip()}
    output: list[str] = []
    for raw_line in lines:
        fields = raw_line.split()
        if fields and fields[0] in keep:
            output.append(raw_line if raw_line.endswith("\n") else raw_line + "\n")
    return output


def sam_read_ids_for_contig_lines(lines: Iterable[str], contig_lines: Iterable[str]) -> list[str]:
    keep = {line.strip() for line in contig_lines if line.strip()}
    output: list[str] = []
    for raw_line in lines:
        fields = raw_line.split()
        if len(fields) > 2 and fields[2] in keep:
            output.append(fields[0] + "\n")
    return output
