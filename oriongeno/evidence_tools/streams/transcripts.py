"""Transcripts operations for streams."""

from __future__ import annotations

import json
import re
from collections import Counter
from typing import Iterable, Sequence

from .records import (
    TRANSCRIPT_ID_RE,
    emit,
    line_fields,
    to_float,
    tracking_transcript_id,
)


def write_tissue_support(path, lines, labels, queries=None):
    """Save filtered exon chains and their library indices before tracking cleanup."""
    if (not isinstance(labels, (list, tuple)) or not all(isinstance(t, str) for t in labels)
            or not any(labels) or (queries is None and len(labels) != 1)):
        raise ValueError("Tissue support requires labels in assembly order")
    with open(path, "w", encoding="utf-8") as out:
        out.write(json.dumps(labels) + "\n")
        members = ""
        coords = []

        def flush():
            if members and coords:
                print(seqid, strand, ",".join(coords), members, sep="\t", file=out)

        for line in lines:
            fields = line_fields(line)
            if fields[2] == "transcript":
                flush()
                coords.clear()
                seqid, strand = fields[0], fields[6]
                match = TRANSCRIPT_ID_RE.search(fields[8])
                if not match:
                    raise ValueError("Missing transcript ID in tissue support input")
                tid = match.group(1)
                members = "1" if queries is None else queries[tid]
            elif fields[2] == "exon" and members:
                if (fields[0], fields[6]) != (seqid, strand) or f'transcript_id "{tid}";' not in fields[8]:
                    raise ValueError(f"Exon does not match tissue support transcript {tid}")
                coords.extend(fields[3:5])
        flush()


def single_tissue_merge_gtf_lines(lines: Iterable[str]) -> list[str]:
    output: list[str] = []
    transcript = ""
    new_transcript_id = ""
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9:
            continue
        if fields[2] == "transcript":
            match = TRANSCRIPT_ID_RE.search(fields[8])
            if match:
                transcript = match.group(1)
                tpm = "1"
                tpm_match = re.search(r'TPM "(\S+)";', fields[8])
                if tpm_match:
                    tpm = tpm_match.group(1)
                new_transcript_id = f"M{transcript}:1:{tpm}"
        if transcript:
            fields[8] = fields[8].replace(
                f'transcript_id "{transcript}";', f'transcript_id "{new_transcript_id}";'
            )
        output.append(emit(fields))
    return output


def multi_tissue_merge_gtf_lines(
    lines: Iterable[str], sample_lines: Iterable[str], num_tissues: int,
    tissue_labels: Sequence[str] = (),
    *, global_only: bool = False, support_path: str = "",
) -> list[str]:
    """Keep transcripts with 20% support in any labelled tissue, 10% globally, or TPM >= 100."""
    # Query order includes an optional leading EST. Only RNA libraries have labels.
    if not isinstance(tissue_labels, (list, tuple)) or not all(isinstance(x, str) for x in tissue_labels):
        raise ValueError("Expected an array of tissue labels in gffcompare query order")
    if tissue_labels and len(tissue_labels) != num_tissues and not (
        len(tissue_labels) == num_tissues + 1 and not tissue_labels[0]
    ):
        raise ValueError("Tissue labels do not match the number of RNA libraries")
    labels = {f"q{i}": label for i, label in enumerate(tissue_labels, 1)}
    sizes = Counter(label for label in tissue_labels if label)
    if support_path and not sizes:
        raise ValueError("Tissue support requires at least one labelled library")
    retained: dict[str, str] = {}
    memberships = {}
    for raw_line in sample_lines:
        fields = raw_line.split()
        if len(fields) < 3:
            continue
        transcript_id = tracking_transcript_id(fields[0])
        tpm, count = fields[1:3]
        keep = to_float(count) * 10 >= num_tissues or to_float(tpm) >= 100
        if sizes:
            queries = fields[3:]
            if (len(queries) != int(count) or len(set(queries)) != len(queries)
                    or any(q not in labels for q in queries)):
                raise ValueError(f"Invalid gffcompare query IDs for {transcript_id}")
            if not keep and not global_only:
                support = Counter(labels[q] for q in queries if labels[q])
                keep = any(n * 5 >= sizes[tissue] for tissue, n in support.items())
        if keep:
            retained[transcript_id] = f"{transcript_id}:{count}:{tpm}"
            if support_path:
                memberships[retained[transcript_id]] = ",".join(q[1:] for q in fields[3:] if labels[q])
    output: list[str] = []
    transcript = ""
    new_transcript_id = ""
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9:
            continue
        if fields[2] == "transcript":
            match = TRANSCRIPT_ID_RE.search(fields[8])
            if not match:
                raise ValueError("no transcript id found on line " + "\t".join(fields))
            transcript = match.group(1)
            new_transcript_id = retained.get(transcript, "")
        if new_transcript_id:
            fields[8] = fields[8].replace(
                f'transcript_id "{transcript}";', f'transcript_id "{new_transcript_id}";'
            )
            output.append(emit(fields))
    if support_path:
        write_tissue_support(support_path, output, tissue_labels, memberships)
    return output


def filter_annotated_by_ids_lines(lines: Iterable[str], id_lines: Iterable[str]) -> list[str]:
    keep = {line.strip() for line in id_lines if line.strip()}
    output: list[str] = []
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9:
            continue
        match = TRANSCRIPT_ID_RE.search(fields[8])
        if match and match.group(1) in keep:
            output.append(raw_line if raw_line.endswith("\n") else raw_line + "\n")
    return output


def junction_protein_id_lines(lines: Iterable[str]) -> list[str]:
    """Return protein references assigned class j against filtered transcripts."""
    output: list[str] = []
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9 or fields[2] != "transcript":
            continue
        cmp_ref = re.search(r'cmp_ref "([^"\s]+)";', fields[8])
        class_code = re.search(r'class_code "([^"\s]+)";', fields[8])
        if cmp_ref and class_code and class_code.group(1) == "j":
            output.append(f"{cmp_ref.group(1)}\n")
    return output


def _attribute_float(attributes: str, name: str) -> float:
    match = re.search(rf'{re.escape(name)} "([^"]+)";', attributes)
    return to_float(match.group(1) if match else 0.0)


def filter_stringtie_tpm_lines(lines: Iterable[str], min_tpm: float) -> list[str]:
    output: list[str] = []
    keep_current = False
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) >= 9 and fields[2] == "transcript":
            tpm = _attribute_float(fields[8], "TPM")
            fpkm = _attribute_float(fields[8], "FPKM")
            keep_current = fpkm > min_tpm or tpm > min_tpm
        if keep_current:
            output.append(raw_line if raw_line.endswith("\n") else raw_line + "\n")
    return output
