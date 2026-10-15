"""Small FASTA utilities used by the OrionGeno evidence workflow."""

from __future__ import annotations

import argparse
import sys
from collections.abc import Iterable, Iterator
from typing import TextIO

from ..fasta_io import FastaEntry as FastaRecord
from ..fasta_io import iter_fasta_entries, open_fasta_text


_open_text = open_fasta_text
iter_fasta_records = iter_fasta_entries


def _load_ids(path: str) -> set[str]:
    ids: set[str] = set()
    with _open_text(path) as handle:
        for raw_line in handle:
            fields = raw_line.strip().split()
            if not fields:
                continue
            ids.add(fields[0].lstrip(">"))
    return ids


def _write_one_line(records: Iterable[FastaRecord], stdout: TextIO) -> None:
    for record in records:
        stdout.write(f"{record.header}\n{record.sequence}\n")


def _write_sizes(records: Iterable[FastaRecord], stdout: TextIO) -> None:
    for record in records:
        stdout.write(f"{record.identifier} {len(record.sequence)}\n")


def _write_total_size(records: Iterable[FastaRecord], stdout: TextIO) -> None:
    stdout.write(f"Sequence {sum(len(record.sequence) for record in records)}\n")


def _write_extracted(records: Iterable[FastaRecord], keep_ids: set[str], stdout: TextIO) -> None:
    for record in records:
        identifier = record.identifier
        if not identifier or identifier not in keep_ids:
            continue
        stdout.write(f"{record.header}\n")
        for line in record.sequence_lines:
            stdout.write(f"{line}\n")


def _records_from_path(path: str | None) -> Iterator[FastaRecord]:
    with _open_text(path) as handle:
        yield from iter_fasta_records(handle)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="OrionGeno FASTA helper utilities.")
    subparsers = parser.add_subparsers(dest="command", required=True)

    one = subparsers.add_parser("one", help="Write FASTA records with one sequence line per record.")
    one.add_argument("fasta", nargs="?", help="FASTA input. Reads stdin when omitted.")

    sizes = subparsers.add_parser("sizes", help="Write sequence identifiers and lengths.")
    sizes.add_argument("fasta", help="FASTA input.")

    n50 = subparsers.add_parser("n50", help="Write total sequence size for workflow sizing.")
    n50.add_argument("fasta", help="FASTA input.")

    extract = subparsers.add_parser("extract", help="Extract records whose identifiers are listed in a file.")
    extract.add_argument("-f", "--ids", required=True, help="Whitespace-delimited record ID list.")
    extract.add_argument("fasta", nargs="?", help="FASTA input. Reads stdin when omitted.")
    return parser


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    records = _records_from_path(getattr(args, "fasta", None))
    if args.command == "one":
        _write_one_line(records, sys.stdout)
    elif args.command == "sizes":
        _write_sizes(records, sys.stdout)
    elif args.command == "n50":
        _write_total_size(records, sys.stdout)
    elif args.command == "extract":
        _write_extracted(records, _load_ids(args.ids), sys.stdout)
    else:
        raise SystemExit(f"Unknown FASTA helper command: {args.command}")


if __name__ == "__main__":
    main()
