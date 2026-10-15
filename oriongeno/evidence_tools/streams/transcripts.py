"""Transcripts operations for streams."""

from __future__ import annotations

import re
from typing import Iterable

from .records import (
    TRANSCRIPT_ID_RE,
    emit,
    line_fields,
    to_float,
    tracking_transcript_id,
)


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
    lines: Iterable[str], sample_lines: Iterable[str], num_tissues: int
) -> list[str]:
    tpm: dict[str, str] = {}
    samples: dict[str, str] = {}
    for raw_line in sample_lines:
        fields = raw_line.split()
        if len(fields) >= 3:
            transcript_id = tracking_transcript_id(fields[0])
            tpm[transcript_id] = fields[1]
            samples[transcript_id] = fields[2]
    threshold = int(num_tissues) / 10
    output: list[str] = []
    transcript = ""
    new_transcript_id = ""
    flag = False
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9:
            continue
        if fields[2] == "transcript":
            flag = False
            match = TRANSCRIPT_ID_RE.search(fields[8])
            if not match:
                raise ValueError("no transcript id found on line " + "\t".join(fields))
            transcript = match.group(1)
            sample_text = samples.get(transcript, "")
            tpm_text = tpm.get(transcript, "")
            new_transcript_id = f"{transcript}:{sample_text}:{tpm_text}"
            if to_float(sample_text) >= threshold or to_float(tpm_text) >= 100:
                flag = True
        if transcript:
            fields[8] = fields[8].replace(
                f'transcript_id "{transcript}";', f'transcript_id "{new_transcript_id}";'
            )
        if flag:
            output.append(emit(fields))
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
