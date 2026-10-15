"""Deduplication operations for protein evidence."""

from __future__ import annotations

import argparse
import sys
from collections.abc import Iterable
from typing import TextIO

from ..fasta_tool import FastaRecord, _open_text, iter_fasta_records


# --- deduplicate_proteins ---
def _deduplicated_records(records: Iterable[FastaRecord]) -> list[tuple[str, str]]:
    pairs = [(record.header.split()[0], record.sequence) for record in records if record.header]
    pairs.sort(key=lambda item: (item[1], item[0]))

    output: list[tuple[str, str]] = []
    seen_sequences: set[str] = set()
    for header, sequence in pairs:
        if sequence in seen_sequences:
            continue
        seen_sequences.add(sequence)
        output.append((header.replace(":", "_"), sequence.replace(":", "_")))
    return output


def deduplicate_protein_lines(lines: Iterable[str]) -> list[str]:
    output: list[str] = []
    for header, sequence in _deduplicated_records(iter_fasta_records(lines)):
        output.append(header + "\n")
        output.append(sequence + "\n")
    return output


def deduplicate_proteins_main(argv: list[str] | None = None, stdout: TextIO | None = None) -> None:
    parser = argparse.ArgumentParser(description="Deduplicate protein FASTA records by sequence.")
    parser.add_argument("fasta", help="Input protein FASTA.")
    args = parser.parse_args(argv)

    output_handle = sys.stdout if stdout is None else stdout
    with _open_text(args.fasta) as fasta_handle:
        for line in deduplicate_protein_lines(fasta_handle):
            output_handle.write(line)
