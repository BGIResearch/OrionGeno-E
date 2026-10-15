"""Export OrionGeno transcripts dropped outright by learned-mode evidence merge."""

from __future__ import annotations

import argparse
import json
import os
from collections import defaultdict
from pathlib import Path

from .annotation_io import parse_attributes


def _abs_path(path: str) -> str:
    return os.path.abspath(os.fspath(path))


def _parse_gff3_attr(attr_text: str, key: str) -> str | None:
    return parse_attributes(attr_text).get(key)


def _parse_gtf_attr(attr_text: str, key: str) -> str | None:
    return parse_attributes(attr_text).get(key)


def _parse_signature(sig_text: str) -> tuple[tuple[str, str, int, int], ...] | None:
    """Parse the ``merge.transcripts.signature_text`` coordinate representation."""
    if not sig_text:
        return None
    intervals: list[tuple[str, str, int, int]] = []
    for segment in sig_text.split("|"):
        parts = segment.split(":")
        if len(parts) != 3:
            return None
        chrom, strand, span = parts
        start_text, end_text = span.split("-")
        intervals.append((chrom, strand, int(start_text), int(end_text)))
    return tuple(sorted(intervals))


def load_dropped_rows(decision_tsv: str) -> list[dict[str, str]]:
    """OrionGeno-sourced rows the merge dropped outright (not deduped same-CDS isoforms)."""
    rows: list[dict[str, str]] = []
    with open(decision_tsv, encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            record = dict(zip(header, fields))
            if not record.get("source_key", "").endswith("oriongeno"):
                continue
            if record.get("action") != "drop":
                continue
            rows.append(record)
    return rows


def load_gff3_blocks(
    path: str,
) -> tuple[dict[str, str], dict[str, str], dict[str, str], dict[str, list[str]]]:
    """Return gene_line[gene_id], mrna_line[tid], mrna_parent[tid], children[tid] -> [lines]."""
    gene_line: dict[str, str] = {}
    mrna_line: dict[str, str] = {}
    mrna_parent: dict[str, str] = {}
    children: dict[str, list[str]] = defaultdict(list)
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            feature_type = fields[2].lower()
            attrs = fields[8]
            if feature_type == "gene":
                gene_id = _parse_gff3_attr(attrs, "ID")
                if gene_id:
                    gene_line[gene_id] = line
            elif feature_type == "mrna":
                transcript_id = _parse_gff3_attr(attrs, "ID")
                parent = _parse_gff3_attr(attrs, "Parent")
                if transcript_id:
                    mrna_line[transcript_id] = line
                    mrna_parent[transcript_id] = parent or ""
            else:
                parent = _parse_gff3_attr(attrs, "Parent")
                if parent:
                    children[parent].append(line)
    return gene_line, mrna_line, mrna_parent, children


def _build_gold_orfs(gold_gtf: str) -> set[tuple[tuple[str, str, int, int], ...]]:
    transcripts: dict[str, list[tuple[str, str, int, int]]] = defaultdict(list)
    with open(gold_gtf, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "CDS":
                continue
            chrom, _, _, start, end, _, strand, _, attrs = fields[:9]
            transcript_id = _parse_gtf_attr(attrs, "transcript_id")
            if not transcript_id:
                continue
            transcripts[transcript_id].append((chrom, strand, int(start), int(end)))
    return {tuple(sorted(intervals)) for intervals in transcripts.values()}


def _build_gold_introns(gold_gtf: str) -> set[tuple[str, int, int, str]]:
    """1-based inclusive introns: (chrom, prev_exon_end + 1, next_exon_start - 1, strand).

    This is the GTF/decision.tsv signature convention, not the project's own
    0-based ``junction-bed`` convention used elsewhere
    (oriongeno/evidence_tools/junction_tools.py) -- mixing the two silently
    mismatches every comparison by one base.
    """
    transcripts: dict[str, list[tuple[str, str, int, int]]] = defaultdict(list)
    with open(gold_gtf, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "exon":
                continue
            chrom, _, _, start, end, _, strand, _, attrs = fields[:9]
            transcript_id = _parse_gtf_attr(attrs, "transcript_id")
            if not transcript_id:
                continue
            transcripts[transcript_id].append((chrom, strand, int(start), int(end)))
    introns: set[tuple[str, int, int, str]] = set()
    for exons in transcripts.values():
        if len(exons) < 2:
            continue
        exons.sort(key=lambda exon: exon[2])
        chrom, strand = exons[0][0], exons[0][1]
        for index in range(len(exons) - 1):
            prev_end = exons[index][3]
            next_start = exons[index + 1][2]
            if next_start - 1 < prev_end + 1:
                continue
            introns.add((chrom, prev_end + 1, next_start - 1, strand))
    return introns


def _classify_against_gold(
    cds_signature: str,
    intron_signature: str,
    gold_orfs: set[tuple[tuple[str, str, int, int], ...]],
    gold_introns: set[tuple[str, int, int, str]],
) -> str:
    orf_key = _parse_signature(cds_signature)
    exact_match = orf_key is not None and orf_key in gold_orfs
    parsed_introns = _parse_signature(intron_signature)
    introns = (
        {(chrom, start, end, strand) for chrom, strand, start, end in parsed_introns}
        if parsed_introns
        else set()
    )
    if not introns:
        return "exact_match" if exact_match else "no_introns"
    if exact_match:
        return "exact_match"
    hits = sum(1 for intron in introns if intron in gold_introns)
    if hits == len(introns):
        return "all_introns_real_diff_boundary"
    if hits > 0:
        return f"partial_real_{hits}_of_{len(introns)}_introns"
    return "no_real_introns"


def run_dropped_transcripts_export(args: argparse.Namespace) -> dict[str, object]:
    decision_tsv = _abs_path(args.decision_tsv)
    oriongeno_gff = _abs_path(args.oriongeno)
    output_path = _abs_path(args.output)

    rows = load_dropped_rows(decision_tsv)
    gene_line, mrna_line, mrna_parent, children = load_gff3_blocks(oriongeno_gff)

    gold_orfs: set[tuple[tuple[str, str, int, int], ...]] = set()
    gold_introns: set[tuple[str, int, int, str]] = set()
    if args.gold:
        gold_path = _abs_path(args.gold)
        gold_orfs = _build_gold_orfs(gold_path)
        gold_introns = _build_gold_introns(gold_path)

    reason_counts: dict[str, int] = defaultdict(int)
    gold_status_counts: dict[str, int] = defaultdict(int)
    written_genes: set[str] = set()
    missing_transcripts = 0

    output_dir = os.path.dirname(output_path)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)

    with open(output_path, "w", encoding="utf-8") as out:
        out.write(
            "# OrionGeno-sourced transcripts dropped outright by learned-mode "
            "evidence-merge (action=drop; drop_same_cds_duplicate isoforms excluded).\n"
        )
        if args.gold:
            out.write(
                "# gold_status: exact_match | all_introns_real_diff_boundary | "
                "partial_real_N_of_M_introns | no_real_introns | no_introns\n"
            )
        for record in sorted(rows, key=lambda item: item["transcript_id"]):
            transcript_id = record["transcript_id"]
            reason = record.get("reason", "")
            reason_counts[reason] += 1
            if transcript_id not in mrna_line:
                missing_transcripts += 1
                continue
            parent_gene = mrna_parent.get(transcript_id)
            if parent_gene and parent_gene not in written_genes:
                gene_text = gene_line.get(parent_gene)
                if gene_text:
                    out.write(gene_text)
                written_genes.add(parent_gene)
            mrna_fields = mrna_line[transcript_id].rstrip("\n").split("\t")
            extra_attrs = f"drop_reason={reason};decision_score={record.get('decision_score', '')}"
            if args.gold:
                status = _classify_against_gold(
                    record.get("cds_signature", ""),
                    record.get("intron_signature", ""),
                    gold_orfs,
                    gold_introns,
                )
                gold_status_counts[status] += 1
                extra_attrs += f";gold_status={status}"
            mrna_fields[8] = mrna_fields[8].rstrip(";") + ";" + extra_attrs
            out.write("\t".join(mrna_fields) + "\n")
            for child_line in children.get(transcript_id, []):
                out.write(child_line)

    summary: dict[str, object] = {
        "operation": "oriongeno_dropped_transcripts_export",
        "decision_tsv": decision_tsv,
        "oriongeno_gff": oriongeno_gff,
        "output": output_path,
        "total_dropped": len(rows),
        "by_reason": dict(reason_counts),
        "missing_from_oriongeno_gff": missing_transcripts,
    }
    if args.gold:
        summary["gold"] = _abs_path(args.gold)
        summary["by_gold_status"] = dict(gold_status_counts)

    if args.summary:
        summary_path = _abs_path(args.summary)
        summary_dir = os.path.dirname(summary_path)
        if summary_dir:
            os.makedirs(summary_dir, exist_ok=True)
        with open(summary_path, "w", encoding="utf-8") as summary_handle:
            json.dump(summary, summary_handle, indent=2, sort_keys=True)
            summary_handle.write("\n")

    if not args.quiet:
        print(
            f"Exported {len(rows)} dropped OrionGeno transcripts -> {Path(output_path).name} "
            f"(by_reason={dict(reason_counts)})"
        )
    return summary


def build_dropped_transcripts_parser(
    prog: str = "oriongeno dropped-transcripts",
) -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog=prog,
        description=(
            "Export OrionGeno-sourced transcripts dropped outright by learned-mode "
            "evidence-merge, for review or downstream research."
        ),
    )
    parser.add_argument(
        "--decision-tsv",
        required=True,
        help="Arbitration-mode transcript scoring/selection TSV from evidence-merge.",
    )
    parser.add_argument("--oriongeno", required=True, help="OrionGeno model prediction GFF3.")
    parser.add_argument("--output", required=True, help="Dropped-transcripts GFF3 output path.")
    parser.add_argument(
        "--gold",
        default="",
        help=(
            "Optional gold-standard GTF (benchmarking only). When given, tags each "
            "dropped transcript with how much of its splice structure is real."
        ),
    )
    parser.add_argument("--summary", default="", help="Optional summary JSON path.")
    parser.add_argument("--quiet", action="store_true", help="Suppress export summary logging.")
    return parser


if __name__ == "__main__":
    run_dropped_transcripts_export(build_dropped_transcripts_parser().parse_args())
