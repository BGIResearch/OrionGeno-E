"""OrionGeno evidence helper for check_cds."""

from __future__ import annotations

from dataclasses import dataclass
import sys
from pathlib import Path
from typing import Iterable, TextIO

from ..annotation_io import parse_attributes
from .sequence_utils import compat_substr
from .fasta_io import load_genome
from .codon_utils import valid_start, valid_stop
from .cds_core import (
    assemble_transcript_sequence,
    cds_length,
    finalize_annotated_transcript,
    first_in_frame_stop,
    load_protein_cds,
    transcript_cds_bounds,
    transcript_offset_for_genomic_position,
)

LENGTH_FRACTION = 0.75

@dataclass
class CheckCdsResult:
    stdout: list[str]
    good_cds: list[str]
    broken_cds: list[str]
    broken_ref: list[str]

def _load_protein_cds(
    lines: Iterable[str],
) -> tuple[dict[str, str], dict[str, list[str]], dict[str, int], dict[str, int]]:
    index = load_protein_cds(lines)
    return index.records, index.cds_lines, index.starts, index.ends

def _finalize_previous_transcript(
    transcript_id: str,
    exons: list[str],
    transcript: dict[str, str],
    transcript_u: dict[str, str],
    transcript_cds: dict[str, str],
    protein_cds: dict[str, list[str]],
    protein_start: dict[str, int],
    protein_end: dict[str, int],
    transcript_gff: dict[str, list[str]],
    transcript_gff_u: dict[str, list[str]],
    transcript_ori: dict[str, str],
    transcript_ori_value: str,
    output: list[str],
    final_record: bool,
) -> None:
    finalize_annotated_transcript(
        transcript_id,
        exons,
        transcript=transcript,
        transcript_u=transcript_u,
        transcript_cds=transcript_cds,
        protein_cds=protein_cds,
        protein_starts=protein_start,
        protein_ends=protein_end,
        transcript_gff=transcript_gff,
        transcript_gff_u=transcript_gff_u,
        transcript_orientations=transcript_ori,
        orientation=transcript_ori_value,
        output=output,
        final_record=final_record,
        keep_unclassified=lambda is_final, values: (is_final and bool(values))
        or (not is_final and len(values) > 1),
        updated_message=lambda current_id: f"DEBUG updated transcript {transcript[current_id]}\n",
    )

def load_transcripts_gff(
    lines: Iterable[str],
    protein: dict[str, str],
    protein_cds: dict[str, list[str]],
    protein_start: dict[str, int],
    protein_end: dict[str, int],
    output: list[str],
) -> tuple[dict[str, str], dict[str, list[str]], dict[str, str], dict[str, str], dict[str, str]]:
    transcript: dict[str, str] = {}
    transcript_u: dict[str, str] = {}
    transcript_gff: dict[str, list[str]] = {}
    transcript_gff_u: dict[str, list[str]] = {}
    transcript_cds: dict[str, str] = {}
    transcript_ori: dict[str, str] = {}
    transcript_source: dict[str, str] = {}
    exons: list[str] = []
    transcript_id = ""
    transcript_ori_value = ""

    for raw_line in lines:
        line = raw_line.rstrip("\n")
        fields = line.split("\t")
        if len(fields) < 9:
            continue
        attributes = parse_attributes(fields[8])
        if fields[2] == "transcript":
            _finalize_previous_transcript(
                transcript_id,
                exons,
                transcript,
                transcript_u,
                transcript_cds,
                protein_cds,
                protein_start,
                protein_end,
                transcript_gff,
                transcript_gff_u,
                transcript_ori,
                transcript_ori_value,
                output,
                final_record=False,
            )
            exons = []
            transcript_id = attributes.get("ID", "")
            transcript_ori_value = fields[6]
            class_code = attributes.get("class_code", "")[:1]
            prot_id = attributes.get("cmp_ref", "")
            loc_id = attributes.get("xloc", attributes.get("geneID", ""))
            if fields[1] == "EvidenceP" and transcript_id.endswith("_EXTERNAL"):
                prot_id = transcript_id
            output.append(
                f"DEBUG read transcript {transcript_id} class {class_code} protein {prot_id} locus {loc_id}\n"
            )
            if any(code in class_code for code in "iyuox"):
                transcript_u[transcript_id] = line
            elif (prot_id.endswith("_EXTERNAL") and any(code in class_code for code in "k=")) or not prot_id.endswith(
                "_EXTERNAL"
            ):
                if prot_id not in protein:
                    raise RuntimeError(f"Protein {prot_id} is not defined for protein coding transcript {transcript_id}")
                transcript[transcript_id] = line
                transcript_cds[transcript_id] = prot_id
                transcript_source[transcript_id] = fields[1]
        elif fields[2] == "exon" and (transcript_id in transcript or transcript_id in transcript_u):
            exons.append(line)

    _finalize_previous_transcript(
        transcript_id,
        exons,
        transcript,
        transcript_u,
        transcript_cds,
        protein_cds,
        protein_start,
        protein_end,
        transcript_gff,
        transcript_gff_u,
        transcript_ori,
        transcript_ori_value,
        output,
        final_record=True,
    )
    return transcript, transcript_gff, transcript_cds, transcript_ori, transcript_source

def _check_in_frame_stops(
    cds_start_on_transcript: int,
    cds_end_on_transcript: int,
    transcript_seq: str,
    code_type: int,
    output: list[str],
) -> int:
    output.append(f"DEBUG checking for in-frame stops {cds_start_on_transcript} {cds_end_on_transcript}\n")
    in_frame_stop = first_in_frame_stop(
        transcript_seq, cds_start_on_transcript, cds_end_on_transcript, code_type
    )
    if in_frame_stop is not None:
        output.append(f"DEBUG found in-frame stop at {in_frame_stop}\n")
        cds_end_on_transcript = in_frame_stop + 3
    return cds_end_on_transcript

def _fix_start_stop_codon(
    cds_start_on_transcript: int,
    cds_end_on_transcript: int,
    transcript_seq: str,
    code_type: int,
    output: list[str],
) -> tuple[int, int]:
    first_codon = compat_substr(transcript_seq, cds_start_on_transcript, 3)
    last_codon = compat_substr(transcript_seq, cds_end_on_transcript - 3, 3)
    output.append(
        "DEBUG fixing start and stop starting at "
        f"{cds_start_on_transcript} {cds_end_on_transcript} {first_codon} {last_codon}\n"
    )
    if valid_start(first_codon) and valid_stop(last_codon, code_type):
        output.append("DEBUG both codons are OK\n")
        return cds_start_on_transcript, cds_end_on_transcript
    if valid_start(first_codon):
        output.append("DEBUG stop broken\n")
        found_stop = -1
        for index in range(cds_start_on_transcript + 3, len(transcript_seq) - 3 + 1, 3):
            codon = compat_substr(transcript_seq, index, 3)
            if valid_stop(codon, code_type):
                output.append(f"DEBUG found new stop codon downstream at {index}, {codon}\n")
                cds_end_on_transcript = index + 3
                found_stop = index
                break
        if found_stop == -1:
            output.append("DEBUG failed to find new stop codon\n")
    elif valid_stop(last_codon, code_type):
        output.append("DEBUG start broken\n")
        found_start = -1
        for index in range(cds_end_on_transcript - 6, -1, -3):
            if valid_stop(compat_substr(transcript_seq, index, 3), code_type):
                break
            if valid_start(compat_substr(transcript_seq, index, 3)):
                found_start = index
        if found_start > -1:
            output.append(f"DEBUG found new start codon upstream at {found_start}\n")
            cds_start_on_transcript = found_start
    else:
        output.append("DEBUG both start and stop broken\n")
        found_upstream = -1
        for index in range(cds_start_on_transcript, -1, -3):
            if valid_stop(compat_substr(transcript_seq, index, 3), code_type):
                break
            if valid_start(compat_substr(transcript_seq, index, 3)):
                found_upstream = index
        if found_upstream > -1:
            cds_start_on_transcript = found_upstream
            output.append(f"DEBUG found new start codon upstream at {cds_start_on_transcript}\n")
        else:
            output.append("DEBUG failed to find new start codon, looking downstream\n")
            found_downstream = -1
            for index in range(cds_start_on_transcript + 3, cds_end_on_transcript - 3, 3):
                if valid_stop(compat_substr(transcript_seq, index, 3), code_type):
                    break
                if valid_start(compat_substr(transcript_seq, index, 3)):
                    found_downstream = index
                    break
            if found_downstream > -1:
                output.append(f"DEBUG found new start codon downstream at {found_downstream}\n")
                cds_start_on_transcript = found_downstream
            else:
                output.append("DEBUG failed to find new start codon\n")
        found_stop = -1
        for index in range(cds_start_on_transcript + 3, len(transcript_seq) - 3 + 1, 3):
            codon = compat_substr(transcript_seq, index, 3)
            if valid_stop(codon, code_type):
                output.append(f"DEBUG found new stop codon downstream at {index}, {codon}\n")
                cds_end_on_transcript = index + 3
                found_stop = index
                break
        if found_stop == -1:
            output.append("DEBUG failed to find new stop codon\n")
    return cds_start_on_transcript, cds_end_on_transcript

def _protein_cds_length(cds_lines: list[str]) -> int:
    return cds_length(cds_lines)

def _write_broken(
    transcript_id: str,
    protein_id: str,
    transcript_seq: str,
    result: CheckCdsResult,
) -> None:
    result.broken_cds.append(f">{transcript_id}\n{transcript_seq}\n")
    result.broken_ref.append(f"{protein_id.split(':')[0]}\n")

def _build_transcript_sequences(
    transcript_gff: dict[str, list[str]],
    genome: dict[str, str],
) -> dict[str, str]:
    return {
        transcript_id: assemble_transcript_sequence(exons, genome, transcript_id)
        for transcript_id, exons in transcript_gff.items()
    }

def _process_transcript(
    transcript_id: str,
    protein_id: str,
    transcript_line: str,
    transcript_exons: list[str],
    protein_cds: dict[str, list[str]],
    protein_start: dict[str, int],
    protein_end: dict[str, int],
    transcript_seq: str,
    code_type: int,
    forward: bool,
    result: CheckCdsResult,
) -> None:
    fields_t = transcript_line.split("\t")
    tstart = fields_t[3]
    cds_position = protein_start[protein_id] if forward else protein_end[protein_id]
    cds_start_on_transcript = transcript_offset_for_genomic_position(
        transcript_exons, cds_position, forward
    )
    cds_length = _protein_cds_length(protein_cds[protein_id])
    cds_end_on_transcript = cds_start_on_transcript + cds_length
    _finish_transcript(
        transcript_id,
        protein_id,
        transcript_exons,
        transcript_seq,
        code_type,
        tstart,
        protein_start[protein_id],
        protein_end[protein_id],
        fields_t[6],
        cds_start_on_transcript,
        cds_end_on_transcript,
        cds_length,
        forward=forward,
        result=result,
    )

def _finish_transcript(
    transcript_id: str,
    protein_id: str,
    transcript_exons: list[str],
    transcript_seq: str,
    code_type: int,
    tstart: str,
    protein_start_value: int,
    protein_end_value: int,
    transcript_ori: str,
    cds_start_on_transcript: int,
    cds_end_on_transcript: int,
    cds_length: int,
    forward: bool,
    result: CheckCdsResult,
) -> None:
    first_codon = compat_substr(transcript_seq, cds_start_on_transcript, 3)
    last_codon = compat_substr(transcript_seq, cds_end_on_transcript - 3, 3)
    result.stdout.append(
        f"DEBUG {first_codon} {last_codon} start_cds {cds_start_on_transcript} "
        f"end_cds {cds_end_on_transcript} protein {protein_id} transcript {transcript_id} "
        f"cds_length {cds_length} transcript length {len(transcript_seq)} tstart {tstart} "
        f"pstart {protein_start_value} pend {protein_end_value} tori {transcript_ori}\n"
    )

    cds_start_original = cds_start_on_transcript
    cds_end_original = cds_end_on_transcript
    cds_end_on_transcript = _check_in_frame_stops(cds_start_original, cds_end_original, transcript_seq, code_type, result.stdout)

    if (
        (
            (cds_start_original < 0 or cds_start_original > len(transcript_seq))
            and (cds_end_on_transcript < 0 or cds_end_on_transcript > len(transcript_seq))
        )
        or cds_length % 3 > 0
    ):
        _write_broken(transcript_id, protein_id, transcript_seq, result)
        result.stdout.append(f"DEBUG broken CDS start and stop outside or non divisible or in-frame stop {transcript_id}\n")
        return

    cds_start_on_transcript, cds_end_on_transcript = _fix_start_stop_codon(
        cds_start_on_transcript, cds_end_on_transcript, transcript_seq, code_type, result.stdout
    )
    first_codon = compat_substr(transcript_seq, cds_start_on_transcript, 3)
    last_codon = compat_substr(transcript_seq, cds_end_on_transcript - 3, 3)
    cds_length = cds_end_on_transcript - cds_start_on_transcript
    if (
        cds_end_on_transcript < cds_start_original
        or cds_start_on_transcript > cds_end_original
        or (not valid_stop(last_codon, code_type) or not valid_start(first_codon))
        or cds_length < LENGTH_FRACTION * (cds_end_original - cds_start_original)
    ):
        _write_broken(transcript_id, protein_id, transcript_seq, result)
        result.stdout.append(
            "DEBUG broken CDS no start and stop or too short "
            f"{transcript_id} {first_codon} {last_codon} {cds_start_on_transcript} "
            f"{cds_end_on_transcript} {cds_start_original} {cds_end_original}\n"
        )
        return

    transcript_cds_start, transcript_cds_end = transcript_cds_bounds(
        transcript_exons, cds_start_on_transcript, cds_end_on_transcript, forward
    )
    result.stdout.append(
        f"DEBUG CDS OK {first_codon} {last_codon} start_cds {cds_start_on_transcript} "
        f"end_cds {cds_end_on_transcript} protein {protein_id} transcript {transcript_id} "
        f"cds_length {cds_length} transcript length {len(transcript_seq)} tstart {tstart} "
        f"pstart {transcript_cds_start} pend {transcript_cds_end} tori {transcript_ori}\n"
    )
    result.good_cds.append(f">{transcript_id} {transcript_cds_start} {transcript_cds_end}\n{transcript_seq}\n")

def check_cds_lines(
    protein_gff_lines: Iterable[str],
    annotated_gff_lines: Iterable[str],
    genome_lines: Iterable[str],
    mito_lines: Iterable[str] | None = None,
) -> CheckCdsResult:
    result = CheckCdsResult(stdout=[], good_cds=[], broken_cds=[], broken_ref=[])
    protein, protein_cds, protein_start, protein_end = _load_protein_cds(protein_gff_lines)
    transcript, transcript_gff, transcript_cds, transcript_ori, transcript_source = load_transcripts_gff(
        annotated_gff_lines, protein, protein_cds, protein_start, protein_end, result.stdout
    )
    genome = load_genome(genome_lines)
    mito_contigs = {line.rstrip("\n") for line in mito_lines} if mito_lines is not None else set()
    transcript_seqs = _build_transcript_sequences(transcript_gff, genome)

    for transcript_id, protein_id in transcript_cds.items():
        transcript_fields = transcript[transcript_id].split("\t")
        code_type = 1 if transcript_fields[0] in mito_contigs else 0
        transcript_seq = transcript_seqs.get(transcript_id, "")
        result.stdout.append(f"\nDEBUG protein {protein_id} transript {transcript_id} length {len(transcript_seq)}\n")
        if transcript_id.endswith("_EXTERNAL") or (
            transcript_source.get(transcript_id, "") == "EvidenceP" and protein_id.endswith("_EXTERNAL")
        ):
            continue
        result.stdout.append(f"DEBUG examining protein {protein_id} {protein_start[protein_id]} {protein_end[protein_id]}\n")
        _process_transcript(
            transcript_id,
            protein_id,
            transcript[transcript_id],
            transcript_gff[transcript_id],
            protein_cds,
            protein_start,
            protein_end,
            transcript_seq,
            code_type,
            transcript_ori.get(transcript_id, "") == "+",
            result,
        )
    return result

def _open_optional_mito_file(value: str) -> TextIO | None:
    value = value.strip()
    if not value or value.lower() == "na":
        return None
    path = Path(value)
    if not path.exists():
        return None
    return path.open(encoding="utf-8")

def main(argv: list[str] | None = None, stdin: TextIO | None = None, stdout: TextIO | None = None) -> None:
    args = sys.argv[1:] if argv is None else list(argv)
    if len(args) not in {3, 4}:
        raise SystemExit("Usage: check_cds.py OUTPUT_PREFIX ANNOTATED_GFF GENOME_FASTA [MITO_CONTIGS] < PROTEIN_GFF")

    input_handle = sys.stdin if stdin is None else stdin
    output_handle = sys.stdout if stdout is None else stdout
    mito_handle: TextIO | None = None
    try:
        if len(args) == 4:
            mito_handle = _open_optional_mito_file(args[3])
        with Path(args[1]).open(encoding="utf-8") as annotated_handle, Path(args[2]).open(
            encoding="utf-8"
        ) as genome_handle:
            result = check_cds_lines(input_handle, annotated_handle, genome_handle, mito_handle)
        prefix = Path(args[0])
        (prefix.parent / f"{prefix.name}.good_cds.fa.tmp").write_text("".join(result.good_cds), encoding="utf-8")
        (prefix.parent / f"{prefix.name}.broken_cds.fa.tmp").write_text("".join(result.broken_cds), encoding="utf-8")
        (prefix.parent / f"{prefix.name}.broken_ref.txt.tmp").write_text("".join(result.broken_ref), encoding="utf-8")
        for line in result.stdout:
            output_handle.write(line)
    finally:
        if mito_handle is not None:
            mito_handle.close()

if __name__ == "__main__":
    main()
