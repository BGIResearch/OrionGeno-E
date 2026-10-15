"""Miniprot operations for protein evidence."""

from __future__ import annotations

import sys
from collections.abc import Iterable
from decimal import Decimal
from typing import TextIO

from .constants import (
    MRNA_ATTR_RE,
)


def _format_decimal(value: str) -> str:
    result = Decimal(value) * Decimal(100)
    text = format(result.normalize(), "f")
    if "." in text:
        text = text.rstrip("0").rstrip(".")
    return text


def _format_position(start: str, end: str) -> str:
    numerator = int(start) + int(end)
    if numerator % 2 == 0:
        return str(numerator // 2)
    return f"{numerator // 2}.5"


def convert_miniprot_lines(lines: Iterable[str]) -> list[str]:
    output_buffer: list[str] = []
    emitted: list[str] = []
    already_output: set[str] = set()
    count = 1
    parent = ""
    flag = False
    last_base = 0

    def flush() -> None:
        nonlocal output_buffer
        if len(output_buffer) > 1:
            emitted.extend(output_buffer)
        output_buffer = []

    for raw_line in lines:
        line = raw_line.rstrip("\n")
        fields = line.split("\t")
        if len(fields) < 9:
            continue

        feature = fields[2]
        if feature == "mRNA":
            flush()
            fields[2] = "gene"
            match = MRNA_ATTR_RE.match(fields[8])
            if not match:
                flag = False
                continue

            count = 1
            chrom = fields[0].replace(";", "_")
            target = match.group(5)
            identity = _format_decimal(match.group(4))
            similarity = _format_decimal(match.group(3))
            position = _format_position(fields[3], fields[4])
            parent = f"{target}:{chrom}:{position}"
            flag = parent not in already_output
            if flag:
                already_output.add(parent)
                output_buffer.append(
                    "\t".join(fields[:8])
                    + f"\tID={parent};geneID={parent};identity={identity};similarity={similarity}\n"
                )
            continue

        if feature.upper() != "CDS":
            continue

        if count > 1:
            if fields[6] == "+":
                intron_start = last_base + 1
                intron_stop = int(fields[3]) - 1
            else:
                intron_start = int(fields[4]) + 1
                intron_stop = last_base - 1
            if flag:
                output_buffer.append(
                    "\t".join(fields[:2])
                    + f"\tintron\t{intron_start}\t{intron_stop}\t"
                    + "\t".join(fields[5:8])
                    + f"\tID=intron-{parent}-{count - 1};Parent={parent}\n"
                )

        if flag:
            cds_fields = list(fields)
            cds_fields[2] = "cds"
            output_buffer.append(
                "\t".join(cds_fields[:8]) + f"\tID=cds-{parent}-{count};Parent={parent}\n"
            )
            exon_fields = list(fields)
            exon_fields[2] = "exon"
            output_buffer.append(
                "\t".join(exon_fields[:8]) + f"\tID=exon-{parent}-{count};Parent={parent}\n"
            )
        count += 1
        last_base = int(fields[4]) if fields[6] == "+" else int(fields[3])

    flush()
    return emitted


def convert_miniprot_gff_main(stdin: TextIO | None = None, stdout: TextIO | None = None) -> None:
    input_handle = sys.stdin if stdin is None else stdin
    output_handle = sys.stdout if stdout is None else stdout
    for line in convert_miniprot_lines(input_handle):
        output_handle.write(line)
