"""Splice operations for streams."""

from __future__ import annotations

import re
from collections import OrderedDict
from typing import Iterable

from ..config import EVIDENCE_DEFAULTS
from .records import (
    emit,
    line_fields,
    to_float,
)


def _score_index(num_introns: int) -> int:
    index = 2
    if num_introns >= 1024:
        index += 1
    if num_introns >= 4096:
        index += 1
    return index


def _read_scores(lines: Iterable[str], index: int) -> tuple[dict[str, float], dict[str, float]]:
    scores: dict[str, float] = {}
    exon_scores: dict[str, float] = {}
    for raw_line in lines:
        fields = raw_line.split()
        if not fields:
            continue
        if len(fields) > index:
            scores[fields[0]] = to_float(fields[index])
        if len(fields) > 1:
            exon_scores[fields[0]] = to_float(fields[1])
    return scores, exon_scores


def junction_bed_from_tlf_lines(
    lines: Iterable[str], mode: str, numbered: bool = False, name: str = "JUNC"
) -> list[str]:
    patterns = {
        "training": re.compile(
            r"^ID=(\S+);exonCount=(\S+);exons=([^;]+);(.+);EvidenceTranscriptID=(\S+);StartCodon=(.+);Class==;"
        ),
        "gene": re.compile(r"^ID=(\S+);exonCount=(\S+);exons=([^;]+);geneID="),
        "cds": re.compile(r"^ID=(\S+);exonCount=(\S+);exons=([^;]+);CDS="),
    }
    pattern = patterns[mode]
    seen: set[str] = set()
    output: list[str] = []
    counter = 1
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9:
            continue
        match = pattern.search(fields[8])
        if not match:
            continue
        parts = match.group(3).split("-")
        for part in parts[1:-1]:
            coords = part.split(",")
            if len(coords) != 2:
                continue
            c1 = coords[0]
            c2 = str(int(coords[1]) - 1)
            key = f"{fields[0]}\t{c1}\t{c2}\t{fields[6]}"
            if key in seen:
                continue
            junction_name = f"{name}{counter}" if numbered else name
            output.append(f"{fields[0]}\t{c1}\t{c2}\t{junction_name}\t1\t{fields[6]}\n")
            seen.add(key)
            counter += 1
    return output


def reliable_transcript_protein_lines(lines: Iterable[str]) -> list[str]:
    output: list[str] = []
    pattern = re.compile(
        r'^transcript_id "(\S+)"; gene_id "(\S+)"; xloc "(\S+)"; cmp_ref "(\S+)"; class_code "(k|=|c)"; tss_id'
    )
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9:
            continue
        match = pattern.search(fields[8])
        if match:
            output.append(f"{match.group(1)} {match.group(4)} {match.group(5)}\n")
    return output


def filter_tlf_by_splice_score_lines(
    lines: Iterable[str],
    score_lines: Iterable[str],
    reliable_lines: Iterable[str],
    num_introns: int,
    junction_threshold: float,
) -> list[str]:
    scores, exon_scores = _read_scores(score_lines, _score_index(num_introns))
    reliable = {raw_line.split()[0]: 30 for raw_line in reliable_lines if raw_line.split()}
    output: list[str] = []
    output_keys: set[str] = set()
    grouped: OrderedDict[str, list[tuple[str, str, str, int, int, str]]] = OrderedDict()
    pattern = re.compile(r"^ID=(\S+);exonCount=(\S+);exons=([^;]+);geneID=(\S+)")
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9:
            continue
        fields[8] = fields[8].rstrip("\n")
        match = pattern.search(fields[8])
        if not match:
            continue
        transcript_id = match.group(1)
        exons = match.group(3)
        gene_id = match.group(4)
        parts_id = transcript_id.split(":")
        name = parts_id[0] if parts_id else ""
        samples = parts_id[1] if len(parts_id) > 1 else "0"
        tpm = parts_id[2] if len(parts_id) > 2 else "0"
        if transcript_id not in scores or name.startswith("REFSTRG"):
            scores[transcript_id] = int(junction_threshold) + 1
        scores[transcript_id] += 2 if to_float(tpm) > 10 or to_float(samples) > 1 else 0
        scores[transcript_id] += (
            2 if exon_scores.get(transcript_id, 0.0) > junction_threshold else 0
        )
        scores[transcript_id] += reliable.get(transcript_id, 0)
        if scores[transcript_id] <= int(junction_threshold):
            continue
        exon_parts = exons.split("-")
        if len(exon_parts) > 2:
            key = "-".join(exon_parts[1:-1])
            grouped.setdefault(key, []).append(
                (
                    transcript_id,
                    fields[0],
                    fields[6],
                    int(exon_parts[0]),
                    int(exon_parts[-1]),
                    gene_id,
                )
            )
        else:
            key = f"{fields[0]} {fields[6]} {exons}"
            if key not in output_keys:
                output_keys.add(key)
                output.append(emit(fields))
    for key, transcripts in grouped.items():
        exon_count = len(key.split(","))
        start = int(sum(item[3] for item in transcripts) / len(transcripts))
        end = int(sum(item[4] for item in transcripts) / len(transcripts))
        first = transcripts[0]
        output.append(
            f"{first[1]}\tStringTie\ttranscript\t{start}\t{end}\t.\t{first[2]}\t.\t"
            f"ID={first[0]};exonCount={exon_count};exons={start}-{key}-{end};geneID={first[5]}\n"
        )
    return output


def filter_tlf_by_dynamic_splice_score_lines(
    lines: Iterable[str],
    score_lines: Iterable[str],
    reliable_lines: Iterable[str],
    num_introns: int,
    fallback_threshold: float = EVIDENCE_DEFAULTS["wam_fallback_threshold"],
) -> tuple[list[str], float]:
    """Filter transcripts with a threshold learned from exact protein matches."""
    scores, _exon_scores = _read_scores(score_lines, _score_index(num_introns))
    exact_matches = {
        fields[0]
        for raw_line in reliable_lines
        if (fields := raw_line.split()) and fields[-1] == "="
    }
    pattern = re.compile(r"^ID=(\S+);exonCount=(\S+);exons=([^;]+);geneID=(\S+)")
    records: list[tuple[list[str], str, str, str]] = []
    training_scores: list[float] = []
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9:
            continue
        match = pattern.search(fields[8])
        if not match:
            continue
        transcript_id, exons, gene_id = match.group(1), match.group(3), match.group(4)
        records.append((fields, transcript_id, exons, gene_id))
        if transcript_id in exact_matches and transcript_id in scores:
            training_scores.append(scores[transcript_id])

    if training_scores:
        ordered = sorted(training_scores, reverse=True)
        threshold = ordered[int((len(ordered) - 1) * 0.999)]
    else:
        threshold = fallback_threshold

    output: list[str] = []
    output_keys: set[str] = set()
    grouped: OrderedDict[str, list[tuple[str, str, str, int, int, str]]] = OrderedDict()
    for fields, transcript_id, exons, gene_id in records:
        name, *metadata = transcript_id.split(":")
        samples = to_float(metadata[0]) if metadata else 0.0
        score = scores.get(transcript_id, 30.0)
        if name.startswith("REFSTRG"):
            score = 30.0
        if samples > 1:
            score += samples
        if transcript_id in exact_matches:
            score += 30
        if score <= threshold:
            continue
        exon_parts = exons.split("-")
        if len(exon_parts) > 2:
            key = "-".join(exon_parts[1:-1])
            grouped.setdefault(key, []).append(
                (
                    transcript_id,
                    fields[0],
                    fields[6],
                    int(exon_parts[0]),
                    int(exon_parts[-1]),
                    gene_id,
                )
            )
        else:
            key = f"{fields[0]} {fields[6]} {exons}"
            if key not in output_keys:
                output_keys.add(key)
                output.append(emit(fields))

    for key, transcripts in grouped.items():
        exon_count = len(key.split(","))
        start = int(sum(item[3] for item in transcripts) / len(transcripts))
        end = int(sum(item[4] for item in transcripts) / len(transcripts))
        first = transcripts[0]
        output.append(
            f"{first[1]}\tStringTie\ttranscript\t{start}\t{end}\t.\t{first[2]}\t.\t"
            f"ID={first[0]};exonCount={exon_count};exons={start}-{key}-{end};geneID={first[5]}\n"
        )
    return output, threshold


def filter_unused_by_splice_score_lines(
    lines: Iterable[str], score_lines: Iterable[str], num_introns: int, junction_threshold: float
) -> list[str]:
    scores, exon_scores = _read_scores(score_lines, _score_index(num_introns))
    output: list[str] = []
    flag = False
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9:
            continue
        if fields[2] == "gene":
            match = re.search(r"^ID=(\S+);geneID", fields[8])
            protein_id = match.group(1) if match else ""
            flag = protein_id.endswith("_EXTERNAL") or (
                scores.get(protein_id, 0.0) > junction_threshold
                and exon_scores.get(protein_id, 0.0) > junction_threshold
            )
        if flag:
            output.append(raw_line if raw_line.endswith("\n") else raw_line + "\n")
    return output
