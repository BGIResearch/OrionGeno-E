"""Native format adapters for training and applying the SNAP gene finder."""

from __future__ import annotations

import argparse
import re
import sys
from collections import OrderedDict
from pathlib import Path
from typing import Iterable

from .fasta_io import load_genome


DEFAULT_SNAP_MAX_MODEL_SPAN = 7_000_000


def snap_training_gff_lines(lines: Iterable[str]) -> list[str]:
    """Keep complete protein-supported models and add SNAP training parents."""
    output: list[str] = []
    keep = False
    pattern = re.compile(
        r"^ID=(\S+)-mRNA-1;Parent=(\S+);EvidenceProteinID=\S+;"
        r"EvidenceTranscriptID=\S+;StartCodon=\S{3};StopCodon=\S{3};Class=(=|k);"
    )
    for raw_line in lines:
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) < 9:
            continue
        if fields[2] == "mRNA":
            match = pattern.search(fields[8])
            keep = match is not None
            if keep and match:
                gene = list(fields)
                gene[2] = "gene"
                gene[8] = f"ID={match.group(2)};geneID={match.group(2)}"
                output.append("\t".join(gene) + "\n")
                output.append(raw_line if raw_line.endswith("\n") else raw_line + "\n")
        elif keep and fields[2] != "gene":
            output.append(raw_line if raw_line.endswith("\n") else raw_line + "\n")
    return output


def gff3_to_zff_lines(fasta_lines: Iterable[str], gff_lines: Iterable[str]) -> list[str]:
    """Convert CDS records to SNAP's ZFF training annotation format."""
    contig_order = [
        line[1:].split()[0]
        for line in fasta_lines
        if line.startswith(">") and line[1:].split()
    ]
    records: dict[str, OrderedDict[str, list[tuple[int, int]]]] = {}
    parent_re = re.compile(r"Parent=([^;\s]+)")
    for raw_line in gff_lines:
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) < 9 or fields[2] != "CDS":
            continue
        match = parent_re.search(fields[8])
        if not match:
            continue
        start, end = int(fields[3]), int(fields[4])
        if fields[6] == "-":
            start, end = end, start
        records.setdefault(fields[0], OrderedDict()).setdefault(match.group(1), []).append(
            (start, end)
        )
    output: list[str] = []
    for contig in contig_order:
        output.append(f">{contig}\n")
        for gene, exons in records.get(contig, {}).items():
            output.extend(f"Exon {start} {end} {gene}\n" for start, end in exons)
    return output


def mask_fasta_around_loci_lines(
    fasta_lines: Iterable[str], locus_lines: Iterable[str], padding: int = 2000
) -> list[str]:
    return list(iter_masked_fasta(fasta_lines, locus_lines, padding))


def iter_masked_fasta(fasta_lines, locus_lines, padding=2000):
    """Mask the genome except for transcript-free loci plus flanking sequence."""
    genome = load_genome(fasta_lines)
    intervals: dict[str, list[tuple[int, int]]] = {}
    for raw_line in locus_lines:
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) < 5 or fields[2] != "locus" or fields[0] not in genome:
            continue
        start = max(1, int(fields[3]) - padding)
        end = min(len(genome[fields[0]]), int(fields[4]) + padding)
        intervals.setdefault(fields[0], []).append((start, end))
    for contig, sequence in genome.items():
        yield f">{contig}\n"
        regions = sorted(intervals.get(contig, []))
        region_index = 0
        for left in range(0, len(sequence), 1024 * 1024):
            right = min(len(sequence), left + 1024 * 1024)
            masked = bytearray(b"N" * (right - left))
            while region_index < len(regions) and regions[region_index][1] <= left:
                region_index += 1
            for start, end in regions[region_index:]:
                if start > right:
                    break
                a, b = max(left, start - 1), min(right, end)
                masked[a - left:b - left] = sequence[a:b].encode("ascii")
            yield masked.decode("ascii") + "\n"


def snap_prediction_gtf_lines(lines: Iterable[str], suffix: str) -> list[str]:
    """Normalize one-strand SNAP GFF output before gffread consolidation."""
    output: list[str] = []
    for raw_line in lines:
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) < 9:
            continue
        fields[0] = fields[0].split()[0]
        fields[2] = "exon"
        fields[8] = f'transcript_id "{fields[8]}{suffix}"'
        output.append("\t".join(fields) + "\n")
    return output


def renumber_transcript_gtf_lines(lines: Iterable[str]) -> list[str]:
    output: list[str] = []
    transcript_number = 0
    pattern = re.compile(r'transcript_id "(\S+)"')
    for raw_line in lines:
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) < 9:
            continue
        if fields[2] == "transcript":
            transcript_number += 1
        match = pattern.search(fields[8])
        if match:
            fields[8] = f'transcript_id "{match.group(1)}.{transcript_number}"'
            output.append("\t".join(fields) + "\n")
    return output


def filter_snap_models_by_span_lines(
    lines: Iterable[str], max_span: int = DEFAULT_SNAP_MAX_MODEL_SPAN
) -> tuple[list[str], list[tuple[str, int]]]:
    """Discard complete SNAP transcript blocks whose genomic span is too large."""
    if max_span < 1:
        raise ValueError("max_span must be a positive integer")

    output: list[str] = []
    dropped: list[tuple[str, int]] = []
    keep_current = True
    transcript_re = re.compile(r'transcript_id "([^"\s]+)"')
    gff_id_re = re.compile(r"(?:^|;)ID=([^;\s]+)")

    for raw_line in lines:
        line = raw_line if raw_line.endswith("\n") else raw_line + "\n"
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) >= 9 and fields[2] == "transcript":
            start, end = int(fields[3]), int(fields[4])
            span = end - start + 1
            transcript = transcript_re.search(fields[8]) or gff_id_re.search(fields[8])
            transcript_id = transcript.group(1) if transcript else "<unknown>"
            keep_current = span <= max_span
            if not keep_current:
                dropped.append((transcript_id, span))
        if keep_current:
            output.append(line)
    return output, dropped


def evidence_transcript_id_lines(lines: Iterable[str]) -> list[str]:
    """Return assembled transcript IDs already represented by final gene models."""
    pattern = re.compile(r"EvidenceTranscriptID=([^;\s]+);StartCodon=")
    output: list[str] = []
    for raw_line in lines:
        match = pattern.search(raw_line)
        if match:
            output.append(f"{match.group(1)}\n")
    return output


def snap_filtered_gff_lines(lines: Iterable[str]) -> list[str]:
    """Convert selected SNAP transcript/exon records to the combine-stage GFF."""
    output: list[str] = []
    for raw_line in lines:
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) < 9:
            continue
        if fields[2] == "transcript":
            fields[2] = "gene"
        elif fields[2] == "exon":
            fields[2] = "CDS"
            output.append("\t".join(fields) + "\n")
            fields[2] = "exon"
        output.append("\t".join(fields) + "\n")
    return output


def validate_unique_snap_gene_ids_lines(lines: Iterable[str]) -> list[str]:
    """Pass GFF records through while rejecting duplicate SNAP gene IDs."""
    output: list[str] = []
    seen: dict[str, str] = {}
    id_re = re.compile(r"(?:^|;)ID=([^;\s]+)")
    for raw_line in lines:
        line = raw_line if raw_line.endswith("\n") else raw_line + "\n"
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) >= 9 and fields[2] == "gene":
            match = id_re.search(fields[8])
            if not match:
                raise RuntimeError(f"SNAP gene record is missing an ID: {raw_line.rstrip()}")
            gene_id = match.group(1)
            if gene_id in seen:
                raise RuntimeError(
                    f"duplicate SNAP gene ID {gene_id}: {seen[gene_id]} | {raw_line.rstrip()}"
                )
            seen[gene_id] = raw_line.rstrip()
        output.append(line)
    return output


def snapref_matched_id_lines(lines: Iterable[str]) -> list[str]:
    """Return transcript IDs whose unmatched RNA model equals a SNAP model."""
    transcript_re = re.compile(r'transcript_id "([^"\s]+)"')
    class_re = re.compile(r'class_code[ =]"?([=k])')
    output: list[str] = []
    for raw_line in lines:
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) < 9 or fields[2] != "transcript":
            continue
        transcript = transcript_re.search(fields[8])
        class_code = class_re.search(fields[8])
        if transcript and class_code:
            output.append(f"{transcript.group(1)}\n")
    return output


def snapref_supported_annotation_lines(lines: Iterable[str]) -> list[str]:
    """Keep SNAP-supported RNA groups and move their locus namespace to AXLOC."""
    class_re = re.compile(r'class_code(?: |=)"?([=k])')
    output: list[str] = []
    keep = False
    for raw_line in lines:
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) < 9:
            continue
        if fields[2] == "transcript":
            keep = class_re.search(fields[8]) is not None
        if keep:
            fields[8] = fields[8].replace("geneID=XLOC_", "geneID=AXLOC_")
            fields[8] = fields[8].replace("xloc=XLOC_", "xloc=AXLOC_")
            output.append("\t".join(fields) + "\n")
    return output


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(prog="snap-tools")
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("training-gff")
    p = sub.add_parser("gff3-to-zff")
    p.add_argument("fasta")
    p.add_argument("gff")
    p = sub.add_parser("mask-fasta")
    p.add_argument("fasta")
    p.add_argument("loci")
    p.add_argument("--padding", type=int, default=2000)
    p = sub.add_parser("prediction-gtf")
    p.add_argument("suffix")
    sub.add_parser("renumber-gtf")
    p = sub.add_parser("model-span-qc")
    p.add_argument("--max-span", type=int, default=DEFAULT_SNAP_MAX_MODEL_SPAN)
    sub.add_parser("evidence-transcript-ids")
    sub.add_parser("filtered-gff")
    sub.add_parser("validate-unique-gene-ids")
    sub.add_parser("snapref-matched-ids")
    sub.add_parser("snapref-supported-annotation")
    args = parser.parse_args(argv)

    output: list[str]
    if args.command == "training-gff":
        output = snap_training_gff_lines(sys.stdin)
    elif args.command == "gff3-to-zff":
        with Path(args.fasta).open(encoding="utf-8") as fasta, Path(args.gff).open(
            encoding="utf-8"
        ) as gff:
            output = gff3_to_zff_lines(fasta, gff)
    elif args.command == "mask-fasta":
        with Path(args.fasta).open(encoding="utf-8") as fasta, Path(args.loci).open(
            encoding="utf-8"
        ) as loci:
            sys.stdout.writelines(iter_masked_fasta(fasta, loci, args.padding))
            return
    elif args.command == "prediction-gtf":
        output = snap_prediction_gtf_lines(sys.stdin, args.suffix)
    elif args.command == "model-span-qc":
        output, dropped = filter_snap_models_by_span_lines(sys.stdin, args.max_span)
        for transcript_id, span in dropped:
            print(
                f"Dropped SNAP model {transcript_id}: span {span} exceeds {args.max_span}",
                file=sys.stderr,
            )
    elif args.command == "evidence-transcript-ids":
        output = evidence_transcript_id_lines(sys.stdin)
    elif args.command == "filtered-gff":
        output = snap_filtered_gff_lines(sys.stdin)
    elif args.command == "validate-unique-gene-ids":
        output = validate_unique_snap_gene_ids_lines(sys.stdin)
    elif args.command == "snapref-matched-ids":
        output = snapref_matched_id_lines(sys.stdin)
    elif args.command == "snapref-supported-annotation":
        output = snapref_supported_annotation_lines(sys.stdin)
    else:
        output = renumber_transcript_gtf_lines(sys.stdin)
    sys.stdout.writelines(output)


if __name__ == "__main__":
    main()
