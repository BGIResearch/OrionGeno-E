"""Unused operations for protein evidence."""

from __future__ import annotations

import sys
from collections.abc import Iterable
from pathlib import Path
from typing import TextIO

from ..codon_utils import valid_start, valid_stop
from ..sequence_utils import compat_substr, reverse_complement
from .constants import (
    CLUSTER_RE,
    EXT,
    OUTPUT_GENE_RE,
    UNUSED_GENE_RE,
)


def _read_fasta(lines: Iterable[str]) -> dict[str, str]:
    contigs: dict[str, str] = {}
    seq = ""
    name = ""
    for raw_line in lines:
        line = raw_line.rstrip("\n")
        if line.startswith(">"):
            if seq:
                contigs[name] = seq
            name = line.split()[0][1:]
            seq = ""
        else:
            seq += line
    if seq:
        contigs[name] = seq
    return contigs


def _load_similarity(lines: Iterable[str]) -> tuple[list[str], dict[str, float]]:
    unused_lines: list[str] = []
    similarity: dict[str, float] = {}
    for line in lines:
        unused_lines.append(line)
        fields = line.split("\t")
        if len(fields) > 8 and fields[2] == "gene":
            match = UNUSED_GENE_RE.match(fields[8])
            if match:
                similarity[match.group(1)] = (float(match.group(4)) + float(match.group(3))) / 2
    return unused_lines, similarity


def _load_counts(lines: Iterable[str]) -> dict[str, float]:
    counts: dict[str, float] = {}
    for raw_line in lines:
        parts = raw_line.strip().split()
        if len(parts) >= 2:
            counts[parts[0]] = float(parts[1])
    return counts


def _count_complete(lines: Iterable[str]) -> int:
    return sum(1 for line in lines if "Evidence=complete" in line)


def _find_codons(
    contigs: dict[str, str], chrom: str, start: int, end: int, strand: str, gcode: int
) -> int:
    seq = contigs.get(chrom, "")
    start_codon = ""
    stop_codon = ""
    if strand == "+":
        for offset in range(-15, EXT, 3):
            start_codon = compat_substr(seq, start - 1 - offset, 3).upper()
            if valid_start(start_codon):
                break
        for offset in range(-15, EXT, 3):
            stop_codon = compat_substr(seq, end - 3 + offset, 3).upper()
            if valid_stop(stop_codon, gcode):
                break
    else:
        for offset in range(-15, EXT, 3):
            start_codon = reverse_complement(compat_substr(seq, end - 3 + offset, 3)).upper()
            if valid_start(start_codon):
                break
        for offset in range(-15, EXT, 3):
            stop_codon = reverse_complement(compat_substr(seq, start - 1 - offset, 3)).upper()
            if valid_stop(stop_codon, gcode):
                break

    score = 0
    if valid_start(start_codon):
        score += 1
    if valid_stop(stop_codon, gcode):
        score += 1
    return score


def _choose_scores(
    scores: list[tuple[float, str, str, int]], add_thresh: float, minimum_score: float
) -> set[str]:
    keep: set[str] = set()
    highest: dict[str, float] = {}
    counts: dict[str, int] = {}
    for score, gene_id, transcript_id, _codon_score in scores:
        if score < minimum_score or transcript_id.endswith("_EXTERNAL"):
            continue
        if counts.get(gene_id, 0) < 1 or score > highest.get(gene_id, 0) * add_thresh:
            counts[gene_id] = counts.get(gene_id, 0) + 1
            if gene_id not in highest:
                highest[gene_id] = score
            keep.add(transcript_id)
    return keep


def _score_clustered_transcripts(
    lines: Iterable[str],
    contigs: dict[str, str],
    similarity: dict[str, float],
    protein_counts: dict[str, float],
    mito_contigs: set[str],
) -> tuple[list[tuple[float, str, str, int]], dict[str, str]]:
    scores: list[tuple[float, str, str, int]] = []
    intron_chains: dict[str, str] = {}
    for raw_line in lines:
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) < 9:
            continue
        gcode = 1 if fields[0] in mito_contigs else 0
        if fields[2] != "gene":
            continue
        match = CLUSTER_RE.match(fields[8])
        if not match:
            continue
        transcript_id = match.group(1)
        exons = match.group(3)
        gene_id = match.group(6)
        if gcode > 0 and transcript_id not in protein_counts:
            protein_counts[transcript_id] = 1
        intron_chains[transcript_id] = f"{fields[0]}:{fields[6]}:{exons}"
        if transcript_id not in protein_counts:
            continue
        codon_score = _find_codons(
            contigs,
            fields[0],
            int(fields[3]),
            int(fields[4]),
            fields[6],
            gcode,
        )
        if codon_score > 1:
            score = 100 - (100 - similarity.get(transcript_id, 0)) / protein_counts[transcript_id]
            scores.append((score, gene_id, transcript_id, codon_score))
    return sorted(scores, key=lambda item: item[0], reverse=True), intron_chains


def filter_unused_protein_lines(
    genome_lines: Iterable[str],
    unused_protein_lines: Iterable[str],
    count_lines: Iterable[str],
    complete_lines: Iterable[str],
    clustered_lines: Iterable[str],
    mito_lines: Iterable[str] | None = None,
) -> list[str]:
    contigs = _read_fasta(genome_lines)
    unused_lines, similarity = _load_similarity(unused_protein_lines)
    protein_counts = _load_counts(count_lines)
    num_complete = _count_complete(complete_lines)
    mito_contigs = {line.rstrip("\n") for line in mito_lines} if mito_lines is not None else set()

    scores, intron_chains = _score_clustered_transcripts(
        clustered_lines,
        contigs,
        similarity,
        protein_counts,
        mito_contigs,
    )
    add_thresh = 0.9999
    score_threshold = scores[(len(scores) - 1) // 2][0] - 5 if scores else 0.0
    if score_threshold > 80:
        score_threshold = 0.0
    first_keep = _choose_scores(scores, add_thresh, score_threshold)
    add_thresh -= len(first_keep) / (num_complete + 1) / 150
    keep = _choose_scores(scores, add_thresh, score_threshold + 5)

    output: list[str] = []
    used_intron_chains: set[str] = set()
    flag = False
    for raw_line in unused_lines:
        line = raw_line.rstrip("\n")
        fields = line.split("\t")
        if len(fields) > 2 and fields[2] == "gene":
            fields[2] = "transcript"
            transcript_id = ""
            if len(fields) > 8:
                match = OUTPUT_GENE_RE.search(fields[8])
                if match:
                    transcript_id = match.group(1)
            intron_chain = intron_chains.get(transcript_id, "")
            flag = (
                transcript_id in keep or transcript_id.endswith("_EXTERNAL")
            ) and intron_chain not in used_intron_chains
            if flag:
                used_intron_chains.add(intron_chain)
        if flag:
            output.append("\t".join(fields) + "\n")
    return output


def _open_optional_mito_file(value: str) -> TextIO | None:
    value = value.strip()
    if not value or value.lower() == "na":
        return None
    path = Path(value)
    if not path.exists():
        return None
    return path.open(encoding="utf-8")


def filter_unused_proteins_main(
    argv: list[str] | None = None, stdin: TextIO | None = None, stdout: TextIO | None = None
) -> None:
    args = sys.argv[1:] if argv is None else list(argv)
    if len(args) not in {4, 5}:
        raise SystemExit(
            "Usage: filter_unused_proteins.py GENOME UNUSED_PROTEINS COUNTS COMPLETE_GFF [MITO_CONTIGS] < CLUSTERED_TLF"
        )

    input_handle = sys.stdin if stdin is None else stdin
    output_handle = sys.stdout if stdout is None else stdout
    mito_handle: TextIO | None = None
    try:
        if len(args) == 5:
            mito_handle = _open_optional_mito_file(args[4])
        with (
            Path(args[0]).open(encoding="utf-8") as genome_handle,
            Path(args[1]).open(encoding="utf-8") as unused_handle,
            Path(args[2]).open(encoding="utf-8") as count_handle,
            Path(args[3]).open(encoding="utf-8") as complete_handle,
        ):
            for line in filter_unused_protein_lines(
                genome_handle,
                unused_handle,
                count_handle,
                complete_handle,
                input_handle,
                mito_handle,
            ):
                output_handle.write(line)
    finally:
        if mito_handle is not None:
            mito_handle.close()
