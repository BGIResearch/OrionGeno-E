"""Stream read-level splice-junction statistics from SAM/BAM alignments."""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import subprocess
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

from .config import JUNCTION_READ_DEFAULTS, STANDALONE_JUNCTION_THREADS

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
REFERENCE_CONSUMING = {"M", "D", "N", "=", "X"}
ANCHOR_OPS = {"M", "=", "X"}
FILTER_UNMAPPED = 0x4
FILTER_SECONDARY = 0x100
FILTER_QC_FAIL = 0x200
FILTER_DUPLICATE = 0x400
FILTER_SUPPLEMENTARY = 0x800

JUNCTION_STATS_COLUMNS = [
    "sample_label",
    "library_type",
    "seq_name",
    "intron_start_1based",
    "intron_end_1based",
    "alignment_count",
    "unique_mapping_alignment_count",
    "high_mapq_alignment_count",
    "mapq_sum",
    "mean_mapq",
    "min_anchor_bp",
    "max_anchor_bp",
    "anchor_sum_bp",
    "mean_min_anchor_bp",
    "plus_strand_alignment_count",
    "minus_strand_alignment_count",
    "unknown_strand_alignment_count",
]


@dataclass
class JunctionAccumulator:
    alignment_count: int = 0
    unique_mapping_alignment_count: int = 0
    high_mapq_alignment_count: int = 0
    mapq_sum: int = 0
    min_anchor_bp: int | None = None
    max_anchor_bp: int = 0
    anchor_sum_bp: int = 0
    plus_strand_alignment_count: int = 0
    minus_strand_alignment_count: int = 0
    unknown_strand_alignment_count: int = 0

    def add(self, *, mapq: int, unique_mapping: bool, high_mapq: bool, anchor: int, strand: str) -> None:
        self.alignment_count += 1
        self.unique_mapping_alignment_count += int(unique_mapping)
        self.high_mapq_alignment_count += int(high_mapq)
        self.mapq_sum += mapq
        self.min_anchor_bp = anchor if self.min_anchor_bp is None else min(self.min_anchor_bp, anchor)
        self.max_anchor_bp = max(self.max_anchor_bp, anchor)
        self.anchor_sum_bp += anchor
        if strand == "+":
            self.plus_strand_alignment_count += 1
        elif strand == "-":
            self.minus_strand_alignment_count += 1
        else:
            self.unknown_strand_alignment_count += 1


@dataclass(frozen=True)
class JunctionReadObservation:
    sample_label: str
    library_type: str
    alignment_count: int
    unique_mapping_alignment_count: int
    high_mapq_alignment_count: int
    mapq_sum: int
    min_anchor_bp: int
    max_anchor_bp: int
    anchor_sum_bp: int
    plus_strand_alignment_count: int
    minus_strand_alignment_count: int
    unknown_strand_alignment_count: int


def _cigar_operations(cigar: str) -> list[tuple[int, str]]:
    operations = [(int(length), operation) for length, operation in CIGAR_RE.findall(cigar)]
    if not operations or "".join(f"{length}{operation}" for length, operation in operations) != cigar:
        return []
    return operations


def _tag_value(fields: list[str], prefix: str) -> str | None:
    for field in fields[11:]:
        if field.startswith(prefix):
            return field[len(prefix) :]
    return None


def _junctions_from_alignment(
    seq_name: str,
    position_1based: int,
    operations: list[tuple[int, str]],
) -> list[tuple[str, int, int, int]]:
    reference_position = position_1based
    junctions: list[tuple[str, int, int, int]] = []
    for index, (length, operation) in enumerate(operations):
        if operation == "N":
            left_anchor = operations[index - 1][0] if index > 0 and operations[index - 1][1] in ANCHOR_OPS else 0
            right_anchor = (
                operations[index + 1][0]
                if index + 1 < len(operations) and operations[index + 1][1] in ANCHOR_OPS
                else 0
            )
            junctions.append(
                (seq_name, reference_position, reference_position + length - 1, min(left_anchor, right_anchor))
            )
        if operation in REFERENCE_CONSUMING:
            reference_position += length
    return junctions


def collect_junction_stats(
    sam_lines: Iterable[str],
    *,
    unique_mapq_threshold: int = JUNCTION_READ_DEFAULTS["unique_mapq_threshold"],
    high_mapq_threshold: int = JUNCTION_READ_DEFAULTS["high_mapq_threshold"],
    exclude_duplicates: bool = JUNCTION_READ_DEFAULTS["exclude_duplicates"],
    include_secondary: bool = JUNCTION_READ_DEFAULTS["include_secondary"],
    include_supplementary: bool = JUNCTION_READ_DEFAULTS["include_supplementary"],
) -> tuple[dict[tuple[str, int, int], JunctionAccumulator], dict[str, int]]:
    junctions: dict[tuple[str, int, int], JunctionAccumulator] = defaultdict(JunctionAccumulator)
    counters: dict[str, int] = defaultdict(int)
    for line in sam_lines:
        counters["sam_rows"] += 1
        if not line.strip() or line.startswith("@"):
            counters["header_or_empty_rows"] += 1
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 11:
            counters["malformed_rows"] += 1
            continue
        try:
            flag = int(fields[1])
            position = int(fields[3])
            mapq = int(fields[4])
        except ValueError:
            counters["malformed_rows"] += 1
            continue
        if flag & (FILTER_UNMAPPED | FILTER_QC_FAIL):
            counters["filtered_unmapped_or_qcfail"] += 1
            continue
        if not include_secondary and flag & FILTER_SECONDARY:
            counters["filtered_secondary"] += 1
            continue
        if not include_supplementary and flag & FILTER_SUPPLEMENTARY:
            counters["filtered_supplementary"] += 1
            continue
        if exclude_duplicates and flag & FILTER_DUPLICATE:
            counters["filtered_duplicate"] += 1
            continue
        operations = _cigar_operations(fields[5])
        if not operations or not any(operation == "N" for _, operation in operations):
            counters["unspliced_alignments"] += 1
            continue
        nh_text = _tag_value(fields, "NH:i:")
        try:
            nh = int(nh_text) if nh_text is not None else None
        except ValueError:
            nh = None
        unique_mapping = nh == 1 if nh is not None else mapq >= unique_mapq_threshold
        strand = _tag_value(fields, "XS:A:") or "."
        alignment_junctions = set(_junctions_from_alignment(fields[2], position, operations))
        if not alignment_junctions:
            continue
        counters["accepted_spliced_alignments"] += 1
        counters["junction_observations"] += len(alignment_junctions)
        for seq_name, start, end, anchor in alignment_junctions:
            junctions[(seq_name, start, end)].add(
                mapq=mapq,
                unique_mapping=unique_mapping,
                high_mapq=mapq >= high_mapq_threshold,
                anchor=anchor,
                strand=strand,
            )
    counters["junctions"] = len(junctions)
    return dict(junctions), dict(counters)


def _render_float(value: float) -> str:
    return f"{value:.6f}".rstrip("0").rstrip(".")


def write_junction_stats(
    output_path: str | os.PathLike[str],
    junctions: dict[tuple[str, int, int], JunctionAccumulator],
    *,
    sample_label: str,
    library_type: str,
) -> None:
    Path(output_path).parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=JUNCTION_STATS_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for (seq_name, start, end), stats in sorted(junctions.items()):
            writer.writerow(
                {
                    "sample_label": sample_label,
                    "library_type": library_type,
                    "seq_name": seq_name,
                    "intron_start_1based": start,
                    "intron_end_1based": end,
                    "alignment_count": stats.alignment_count,
                    "unique_mapping_alignment_count": stats.unique_mapping_alignment_count,
                    "high_mapq_alignment_count": stats.high_mapq_alignment_count,
                    "mapq_sum": stats.mapq_sum,
                    "mean_mapq": _render_float(stats.mapq_sum / stats.alignment_count),
                    "min_anchor_bp": stats.min_anchor_bp or 0,
                    "max_anchor_bp": stats.max_anchor_bp,
                    "anchor_sum_bp": stats.anchor_sum_bp,
                    "mean_min_anchor_bp": _render_float(stats.anchor_sum_bp / stats.alignment_count),
                    "plus_strand_alignment_count": stats.plus_strand_alignment_count,
                    "minus_strand_alignment_count": stats.minus_strand_alignment_count,
                    "unknown_strand_alignment_count": stats.unknown_strand_alignment_count,
                }
            )


def load_junction_read_stats(
    specs: Iterable[tuple[str, str | os.PathLike[str]]],
) -> dict[tuple[str, int, int], list[JunctionReadObservation]]:
    index: dict[tuple[str, int, int], list[JunctionReadObservation]] = defaultdict(list)
    required = {
        "seq_name",
        "intron_start_1based",
        "intron_end_1based",
        "alignment_count",
        "unique_mapping_alignment_count",
        "high_mapq_alignment_count",
        "mapq_sum",
        "min_anchor_bp",
        "max_anchor_bp",
        "anchor_sum_bp",
        "plus_strand_alignment_count",
        "minus_strand_alignment_count",
        "unknown_strand_alignment_count",
    }
    for source_label, path in specs:
        with open(path, encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            missing = required - set(reader.fieldnames or [])
            if missing:
                raise ValueError(f"Junction stats TSV {path} lacks columns: {', '.join(sorted(missing))}")
            for row in reader:
                count = int(row["alignment_count"])
                if count <= 0:
                    continue
                row_sample = row.get("sample_label", "").strip()
                sample_label = f"{source_label}:{row_sample}" if row_sample else source_label
                observation = JunctionReadObservation(
                    sample_label=sample_label,
                    library_type=row.get("library_type", "unknown").strip().lower() or "unknown",
                    alignment_count=count,
                    unique_mapping_alignment_count=int(row["unique_mapping_alignment_count"]),
                    high_mapq_alignment_count=int(row["high_mapq_alignment_count"]),
                    mapq_sum=int(row["mapq_sum"]),
                    min_anchor_bp=int(row["min_anchor_bp"]),
                    max_anchor_bp=int(row["max_anchor_bp"]),
                    anchor_sum_bp=int(row["anchor_sum_bp"]),
                    plus_strand_alignment_count=int(row["plus_strand_alignment_count"]),
                    minus_strand_alignment_count=int(row["minus_strand_alignment_count"]),
                    unknown_strand_alignment_count=int(row["unknown_strand_alignment_count"]),
                )
                key = (row["seq_name"], int(row["intron_start_1based"]), int(row["intron_end_1based"]))
                index[key].append(observation)
    return dict(index)


def transcript_junction_metrics(
    introns: Iterable[tuple[str, str, int, int]],
    index: dict[tuple[str, int, int], list[JunctionReadObservation]],
) -> dict[str, float | int | None]:
    intron_list = list(introns)
    empty = {
        "rna_junction_stats_intron_fraction": None,
        "rna_junction_alignment_count_min": None,
        "rna_junction_alignment_count_mean": None,
        "rna_junction_unique_alignment_count_min": None,
        "rna_junction_unique_alignment_count_mean": None,
        "rna_junction_high_mapq_fraction": None,
        "rna_junction_mean_mapq": None,
        "rna_junction_min_anchor_bp": None,
        "rna_junction_mean_anchor_bp": None,
        "rna_junction_sample_breadth_min": None,
        "rna_junction_sample_breadth_mean": None,
        "rna_junction_strand_consistency": None,
        "rna_short_junction_alignment_count_min": None,
        "rna_long_junction_alignment_count_min": None,
    }
    if not intron_list:
        return empty

    counts: list[int] = []
    unique_counts: list[int] = []
    sample_breadths: list[int] = []
    short_counts: list[int] = []
    long_counts: list[int] = []
    total_alignments = total_high_mapq = total_mapq = total_anchor = 0
    min_anchor: int | None = None
    matching_strand = known_strand = 0
    supported_introns = 0
    for seq_name, strand, start, end in intron_list:
        observations = index.get((seq_name, start, end), [])
        count = sum(item.alignment_count for item in observations)
        unique_count = sum(item.unique_mapping_alignment_count for item in observations)
        counts.append(count)
        unique_counts.append(unique_count)
        sample_breadths.append(len({item.sample_label for item in observations if item.alignment_count > 0}))
        short_counts.append(sum(item.alignment_count for item in observations if item.library_type == "short"))
        long_counts.append(sum(item.alignment_count for item in observations if item.library_type == "long"))
        supported_introns += int(count > 0)
        for item in observations:
            total_alignments += item.alignment_count
            total_high_mapq += item.high_mapq_alignment_count
            total_mapq += item.mapq_sum
            total_anchor += item.anchor_sum_bp
            min_anchor = item.min_anchor_bp if min_anchor is None else min(min_anchor, item.min_anchor_bp)
            plus = item.plus_strand_alignment_count
            minus = item.minus_strand_alignment_count
            known_strand += plus + minus
            matching_strand += plus if strand == "+" else minus if strand == "-" else 0

    return {
        "rna_junction_stats_intron_fraction": supported_introns / len(intron_list),
        "rna_junction_alignment_count_min": min(counts),
        "rna_junction_alignment_count_mean": sum(counts) / len(counts),
        "rna_junction_unique_alignment_count_min": min(unique_counts),
        "rna_junction_unique_alignment_count_mean": sum(unique_counts) / len(unique_counts),
        "rna_junction_high_mapq_fraction": total_high_mapq / total_alignments if total_alignments else None,
        "rna_junction_mean_mapq": total_mapq / total_alignments if total_alignments else None,
        "rna_junction_min_anchor_bp": min_anchor,
        "rna_junction_mean_anchor_bp": total_anchor / total_alignments if total_alignments else None,
        "rna_junction_sample_breadth_min": min(sample_breadths),
        "rna_junction_sample_breadth_mean": sum(sample_breadths) / len(sample_breadths),
        "rna_junction_strand_consistency": matching_strand / known_strand if known_strand else None,
        "rna_short_junction_alignment_count_min": min(short_counts),
        "rna_long_junction_alignment_count_min": min(long_counts),
    }


def _sam_lines(bam_path: str, *, samtools: str, threads: int) -> Iterable[str]:
    command = [samtools, "view", "-@", str(threads), bam_path]
    process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    assert process.stdout is not None
    yield from process.stdout
    stderr = process.stderr.read() if process.stderr is not None else ""
    return_code = process.wait()
    if return_code:
        raise RuntimeError(f"samtools view failed for {bam_path}: {stderr.strip()}")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Write standardized read-level splice-junction statistics.")
    parser.add_argument("--bam", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--summary")
    parser.add_argument("--sample-label", required=True)
    parser.add_argument("--library-type", choices=["short", "long"], required=True)
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--threads", type=int, default=STANDALONE_JUNCTION_THREADS)
    parser.add_argument("--unique-mapq-threshold", type=int, default=JUNCTION_READ_DEFAULTS["unique_mapq_threshold"])
    parser.add_argument("--high-mapq-threshold", type=int, default=JUNCTION_READ_DEFAULTS["high_mapq_threshold"])
    parser.add_argument("--exclude-duplicates", action=argparse.BooleanOptionalAction, default=JUNCTION_READ_DEFAULTS["exclude_duplicates"])
    parser.add_argument("--include-secondary", action="store_true")
    parser.add_argument("--include-supplementary", action="store_true")
    return parser


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    if args.threads < 1:
        raise SystemExit("--threads must be >= 1")
    for name in ("unique_mapq_threshold", "high_mapq_threshold"):
        value = getattr(args, name)
        if not 0 <= value <= 255:
            raise SystemExit(f"--{name.replace('_', '-')} must be in [0, 255]")
    junctions, counters = collect_junction_stats(
        _sam_lines(args.bam, samtools=args.samtools, threads=args.threads),
        unique_mapq_threshold=args.unique_mapq_threshold,
        high_mapq_threshold=args.high_mapq_threshold,
        exclude_duplicates=args.exclude_duplicates,
        include_secondary=args.include_secondary,
        include_supplementary=args.include_supplementary,
    )
    write_junction_stats(
        args.output,
        junctions,
        sample_label=args.sample_label,
        library_type=args.library_type,
    )
    if args.summary:
        Path(args.summary).parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "bam": os.path.abspath(args.bam),
            "output": os.path.abspath(args.output),
            "sample_label": args.sample_label,
            "library_type": args.library_type,
            "unique_mapq_threshold": args.unique_mapq_threshold,
            "high_mapq_threshold": args.high_mapq_threshold,
            "exclude_duplicates": args.exclude_duplicates,
            "include_secondary": args.include_secondary,
            "include_supplementary": args.include_supplementary,
            **counters,
        }
        with open(args.summary, "w", encoding="utf-8") as handle:
            json.dump(payload, handle, indent=2, sort_keys=True)
            handle.write("\n")


if __name__ == "__main__":
    main()
