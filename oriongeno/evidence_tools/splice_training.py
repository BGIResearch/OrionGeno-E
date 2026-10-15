"""Native junction aggregation and positive/negative splice-model training."""

from __future__ import annotations

import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Iterable, TextIO


TLF_EXONS_RE = re.compile(r"^ID=\S+;exonCount=\S+;exons=([^;]+);")


def _intron_boundaries(exons_text: str) -> list[tuple[int, int]]:
    introns: list[tuple[int, int]] = []
    for part in exons_text.split("-")[1:-1]:
        coordinates = part.split(",")
        if len(coordinates) == 2:
            introns.append((int(coordinates[0]), int(coordinates[1]) - 1))
    return introns


def _half_intron_text(left: int, right: int) -> str:
    value = (right - left) / 2
    return str(int(value)) if value.is_integer() else str(value)


def aggregate_junction_lines(lines: Iterable[str]) -> list[str]:
    """Sum per-BAM junction BED rows by coordinate and strand."""
    counts: dict[tuple[str, int, int, str], int] = defaultdict(int)
    for raw_line in lines:
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) < 6:
            continue
        try:
            key = (fields[0], int(fields[1]), int(fields[2]), fields[5])
            counts[key] += int(fields[4])
        except ValueError:
            continue
    return [
        f"{chrom}\t{start}\t{end}\tJUNC\t{counts[(chrom, start, end, strand)]}\t{strand}\n"
        for chrom, start, end, strand in sorted(counts)
    ]


def positive_wam_site_lines(lines: Iterable[str]) -> list[str]:
    """Emit the positive donor/acceptor WAM training sites from coding TLF."""
    sites: dict[tuple[str, str, int, str], str] = {}
    for raw_line in lines:
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) < 9 or "Class==;Evidence=complete;" not in fields[8]:
            continue
        match = TLF_EXONS_RE.search(fields[8])
        if not match:
            continue
        chrom, strand = fields[0], fields[6]
        for left, right in _intron_boundaries(match.group(1)):
            half = _half_intron_text(left, right)
            if strand == "+":
                sites[("don", chrom, left, strand)] = half
                sites[("acc", chrom, right, strand)] = half
            else:
                sites[("don", chrom, right, strand)] = half
                sites[("acc", chrom, left, strand)] = half
    return [
        f"{kind}\t{chrom}\t{position}\t{strand}\t{sites[(kind, chrom, position, strand)]}\n"
        for kind, chrom, position, strand in sorted(sites)
    ]


def negative_wam_site_lines(
    transcript_lines: Iterable[str], junction_lines: Iterable[str]
) -> list[str]:
    """Emit low-support junction sites absent from assembled transcripts."""
    observed_donors: set[tuple[str, int, str]] = set()
    observed_acceptors: set[tuple[str, int, str]] = set()
    for raw_line in transcript_lines:
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) < 9:
            continue
        match = TLF_EXONS_RE.search(fields[8])
        if not match:
            continue
        chrom, strand = fields[0], fields[6]
        for left, right in _intron_boundaries(match.group(1)):
            if strand == "+":
                observed_donors.add((chrom, left, strand))
                observed_acceptors.add((chrom, right, strand))
            else:
                observed_donors.add((chrom, right, strand))
                observed_acceptors.add((chrom, left, strand))

    sites: dict[tuple[object, ...], str] = {}
    for raw_line in junction_lines:
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) < 6:
            continue
        try:
            chrom, left, right = fields[0], int(fields[1]), int(fields[2])
            count = int(fields[4])
        except ValueError:
            continue
        strand = fields[5]
        if strand not in {"+", "-"} or count > 2:
            continue
        half = _half_intron_text(left, right)
        if strand == "+":
            donor, acceptor = (chrom, left, strand), (chrom, right, strand)
            pair = ("pair", chrom, left, right, strand)
        else:
            donor, acceptor = (chrom, right, strand), (chrom, left, strand)
            pair = ("pair", chrom, right, left, strand)
        if donor not in observed_donors:
            sites[("don", *donor)] = half
        if acceptor not in observed_acceptors:
            sites[("acc", *acceptor)] = half
        if donor not in observed_donors and acceptor not in observed_acceptors:
            sites[pair] = half

    output: list[str] = []
    for key in sorted(sites, key=lambda item: tuple(str(value) for value in item)):
        if key[0] == "pair":
            kind, chrom, donor, acceptor, strand = key
            output.append(
                f"{kind}\t{chrom}\t{donor}\t{acceptor}\t{strand}\t{sites[key]}\n"
            )
        else:
            kind, chrom, position, strand = key
            output.append(f"{kind}\t{chrom}\t{position}\t{strand}\t{sites[key]}\n")
    return output


def training_site_count(lines: Iterable[str], *, all_sites: bool = False) -> int:
    """Count distinct splice sites, paired conservatively unless all_sites is set.

    Shared boundaries are counted once. The default returns the smaller donor
    or acceptor count; all_sites sums both sets for evidence model selection.
    """
    sites: dict[str, set[tuple[str, str, str]]] = {"don": set(), "acc": set()}
    for line in lines:
        fields = line.split()
        if len(fields) >= 4 and fields[0] in sites:
            sites[fields[0]].add(tuple(fields[1:4]))
    counts = [len(sites["don"]), len(sites["acc"])]
    return sum(counts) if all_sites else min(counts)


def _write(lines: Iterable[str], output: TextIO) -> None:
    for line in lines:
        output.write(line)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(prog="splice-training")
    subparsers = parser.add_subparsers(dest="command", required=True)
    subparsers.add_parser("aggregate-junctions")
    subparsers.add_parser("positive-wam-sites")
    count = subparsers.add_parser("count-training-sites")
    count.add_argument("--all-sites", action="store_true",
                       help="Count donor and acceptor observations together for model order selection.")
    negative = subparsers.add_parser("negative-wam-sites")
    negative.add_argument("junctions")
    args = parser.parse_args(argv)

    if args.command == "aggregate-junctions":
        _write(aggregate_junction_lines(sys.stdin), sys.stdout)
    elif args.command == "positive-wam-sites":
        _write(positive_wam_site_lines(sys.stdin), sys.stdout)
    elif args.command == "count-training-sites":
        print(training_site_count(sys.stdin, all_sites=args.all_sites))
    else:
        with Path(args.junctions).open(encoding="utf-8") as junction_handle:
            _write(negative_wam_site_lines(sys.stdin, junction_handle), sys.stdout)


if __name__ == "__main__":
    main()
