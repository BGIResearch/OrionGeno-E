"""Junction counting, scoring, filtering, and splice-site tools."""

from __future__ import annotations

import math
import re
import subprocess
import sys
from pathlib import Path
from typing import Iterable, TextIO

from ..annotation_io import parse_attributes
from .fasta_io import load_genome, load_transcripts_gff
from .sequence_utils import reverse_complement


# --- compute_junction_scores_bed ---

BASES = ("A", "C", "G", "T")
CODE = {base: index for index, base in enumerate(BASES)}
CODE2 = {a + b: index for index, (a, b) in enumerate((a, b) for a in BASES for b in BASES)}
CODE3 = {
    a + b + c: index
    for index, (a, b, c) in enumerate((a, b, c) for a in BASES for b in BASES for c in BASES)
}
DONOR_LENGTH = 16
ACCEPTOR_LENGTH = 30
SCORE_FLOOR = 1e-10

def _format_signal(value: float) -> str:
    return f"{value:.15g}"

def _empty_matrices() -> dict[str, object]:
    return {
        "donor_pwm": [[0.0] * 4 for _ in range(ACCEPTOR_LENGTH)],
        "acceptor_pwm": [[0.0] * 4 for _ in range(ACCEPTOR_LENGTH)],
        "donor2_pwm": [[0.0] * 16 for _ in range(DONOR_LENGTH - 1)],
        "acceptor2_pwm": [[0.0] * 16 for _ in range(ACCEPTOR_LENGTH - 1)],
        "donor3_pwm": [[0.0] * 64 for _ in range(DONOR_LENGTH - 2)],
        "acceptor3_pwm": [[0.0] * 64 for _ in range(ACCEPTOR_LENGTH - 2)],
        "start_pwm": [[0.0] * 4 for _ in range(15)],
        "donor7": {},
        "acceptor7": {},
    }

def _add_donor_observation(matrices: dict[str, object], donor_seq: str) -> None:
    donor7: dict[str, int] = matrices["donor7"]  # type: ignore[assignment]
    donor7[donor_seq[2:9]] = donor7.get(donor_seq[2:9], 0) + 1
    donor_pwm: list[list[float]] = matrices["donor_pwm"]  # type: ignore[assignment]
    donor2_pwm: list[list[float]] = matrices["donor2_pwm"]  # type: ignore[assignment]
    donor3_pwm: list[list[float]] = matrices["donor3_pwm"]  # type: ignore[assignment]
    for index in range(DONOR_LENGTH):
        code = CODE.get(donor_seq[index])
        if code is not None:
            donor_pwm[index][code] += 1
    for index in range(DONOR_LENGTH - 1):
        code = CODE2.get(donor_seq[index : index + 2])
        if code is not None:
            donor2_pwm[index][code] += 1
    for index in range(DONOR_LENGTH - 2):
        code = CODE3.get(donor_seq[index : index + 3])
        if code is not None:
            donor3_pwm[index][code] += 1


def _add_acceptor_observation(matrices: dict[str, object], acceptor_seq: str) -> None:
    acceptor7: dict[str, int] = matrices["acceptor7"]  # type: ignore[assignment]
    acceptor7[acceptor_seq[ACCEPTOR_LENGTH - 9 : ACCEPTOR_LENGTH - 2]] = (
        acceptor7.get(acceptor_seq[ACCEPTOR_LENGTH - 9 : ACCEPTOR_LENGTH - 2], 0) + 1
    )
    acceptor_pwm: list[list[float]] = matrices["acceptor_pwm"]  # type: ignore[assignment]
    acceptor2_pwm: list[list[float]] = matrices["acceptor2_pwm"]  # type: ignore[assignment]
    acceptor3_pwm: list[list[float]] = matrices["acceptor3_pwm"]  # type: ignore[assignment]
    for index in range(ACCEPTOR_LENGTH):
        code = CODE.get(acceptor_seq[index])
        if code is not None:
            acceptor_pwm[index][code] += 1
    for index in range(ACCEPTOR_LENGTH - 1):
        code = CODE2.get(acceptor_seq[index : index + 2])
        if code is not None:
            acceptor2_pwm[index][code] += 1
    for index in range(ACCEPTOR_LENGTH - 2):
        code = CODE3.get(acceptor_seq[index : index + 3])
        if code is not None:
            acceptor3_pwm[index][code] += 1

def _matrix_lines(matrix: list[list[float]], rows: int, cols: int, weight: int, scale: int) -> list[str]:
    output: list[str] = []
    for row_index in range(rows):
        values = []
        for col_index in range(cols):
            values.append(f"{math.log(matrix[row_index][col_index] / weight * scale + SCORE_FLOOR):.3f} ")
        output.append("".join(values) + "\n")
    return output

def _hmm_lines(
    matrices: dict[str, object],
    donor_weight: int,
    acceptor_weight: int | None = None,
    start_weight: int | None = None,
) -> list[str]:
    if acceptor_weight is None:
        acceptor_weight = donor_weight
    donor_pwm: list[list[float]] = matrices["donor_pwm"]  # type: ignore[assignment]
    acceptor_pwm: list[list[float]] = matrices["acceptor_pwm"]  # type: ignore[assignment]
    donor2_pwm: list[list[float]] = matrices["donor2_pwm"]  # type: ignore[assignment]
    acceptor2_pwm: list[list[float]] = matrices["acceptor2_pwm"]  # type: ignore[assignment]
    donor3_pwm: list[list[float]] = matrices["donor3_pwm"]  # type: ignore[assignment]
    acceptor3_pwm: list[list[float]] = matrices["acceptor3_pwm"]  # type: ignore[assignment]
    output = ["zoeHMM\n", "Donor 0HMM\n"]
    output.extend(_matrix_lines(donor_pwm, DONOR_LENGTH, 4, donor_weight, 4))
    output.append("NN TRM\n")
    output.append("Acceptor 0HMM\n")
    output.extend(_matrix_lines(acceptor_pwm, ACCEPTOR_LENGTH, 4, acceptor_weight, 4))
    output.append("NN TRM\n")
    output.append("Donor 1HMM\n")
    output.extend(_matrix_lines(donor2_pwm, DONOR_LENGTH - 1, 16, donor_weight, 16))
    output.append("NN TRM\n")
    output.append("Acceptor 1HMM\n")
    output.extend(_matrix_lines(acceptor2_pwm, ACCEPTOR_LENGTH - 1, 16, acceptor_weight, 16))
    output.append("NN TRM\n")
    output.append("Donor 2HMM\n")
    output.extend(_matrix_lines(donor3_pwm, DONOR_LENGTH - 2, 64, donor_weight, 64))
    output.append("NN TRM\n")
    output.append("Acceptor 2HMM\n")
    output.extend(_matrix_lines(acceptor3_pwm, ACCEPTOR_LENGTH - 2, 64, acceptor_weight, 64))
    output.append("NN TRM\n")
    if start_weight is not None:
        start_pwm: list[list[float]] = matrices["start_pwm"]  # type: ignore[assignment]
        output.append("Start ATG WMM\n")
        output.extend(_matrix_lines(start_pwm, 15, 4, start_weight, 4))
        output.append("NNN TRM\n")
    donor7: dict[str, int] = matrices["donor7"]  # type: ignore[assignment]
    acceptor7: dict[str, int] = matrices["acceptor7"]  # type: ignore[assignment]
    output.append("SDonor\n")
    for key in sorted(donor7, key=lambda item: donor7[item], reverse=True):
        output.append(f"{key} {_format_signal(math.log(donor7[key] / donor_weight * 8192 + 1e-10))}\n")
    output.append("NNNNNN\n")
    output.append("SAcceptor\n")
    for key in sorted(acceptor7, key=lambda item: acceptor7[item], reverse=True):
        output.append(f"{key} {_format_signal(math.log(acceptor7[key] / acceptor_weight * 8192 + 1e-10))}\n")
    output.append("NNNNNN\n")
    return output

def _training_window(seq: str, start: int, length: int) -> str:
    """Skip incomplete genomic windows; negative coordinates must not wrap."""
    if start < 0 or start + length > len(seq):
        return ""
    return seq[start : start + length]


def compute_junction_score_bed_lines(
    genome_lines: Iterable[str], bed_lines: Iterable[str], exon_bases: int = 3
) -> list[str]:
    genome = load_genome(genome_lines)
    matrices = _empty_matrices()
    donor_weight = 1
    acceptor_weight = 1
    for raw_line in bed_lines:
        line = raw_line.rstrip("\n")
        if not line:
            continue
        fields = line.split("\t")
        if len(fields) < 5:
            continue
        site_format = fields[0] in {"don", "acc", "pair"}
        chrom = fields[1] if site_format else fields[0]
        if chrom not in genome:
            raise RuntimeError(f"Genome sequence {chrom} needed for splice training not found!")
        seq = genome[chrom]
        kind = fields[0] if site_format else "pair"
        strand = fields[3] if site_format and kind != "pair" else (
            fields[4] if site_format else fields[5]
        )
        donor_seq = ""
        acceptor_seq = ""
        if site_format:
            first = int(fields[2])
            second = int(fields[3]) if kind == "pair" else first
            if strand == "+":
                if kind in {"don", "pair"}:
                    donor_seq = _training_window(seq, first - exon_bases, DONOR_LENGTH).upper()
                if kind == "acc":
                    acceptor_seq = _training_window(
                        seq, first - (ACCEPTOR_LENGTH - exon_bases), ACCEPTOR_LENGTH
                    ).upper()
                elif kind == "pair":
                    acceptor_seq = _training_window(
                        seq, second - (ACCEPTOR_LENGTH - exon_bases), ACCEPTOR_LENGTH
                    ).upper()
            else:
                if kind == "don":
                    donor_seq = reverse_complement(
                        _training_window(seq, first - (DONOR_LENGTH - exon_bases), DONOR_LENGTH)
                    ).upper()
                elif kind == "pair":
                    donor_seq = reverse_complement(
                        _training_window(seq, first - (DONOR_LENGTH - exon_bases), DONOR_LENGTH)
                    ).upper()
                if kind == "acc":
                    acceptor_seq = reverse_complement(
                        _training_window(seq, first - exon_bases, ACCEPTOR_LENGTH)
                    ).upper()
                elif kind == "pair":
                    acceptor_seq = reverse_complement(
                        _training_window(seq, second - exon_bases, ACCEPTOR_LENGTH)
                    ).upper()
        else:
            start = int(fields[1])
            end = int(fields[2])
            if strand == "+":
                donor_seq = _training_window(seq, start - exon_bases, DONOR_LENGTH).upper()
                acceptor_seq = _training_window(
                    seq, end - (ACCEPTOR_LENGTH - exon_bases), ACCEPTOR_LENGTH
                ).upper()
            else:
                donor_seq = reverse_complement(
                    _training_window(seq, end - (DONOR_LENGTH - exon_bases), DONOR_LENGTH)
                ).upper()
                acceptor_seq = reverse_complement(
                    _training_window(seq, start - exon_bases, ACCEPTOR_LENGTH)
                ).upper()
        if donor_seq and "N" not in donor_seq and (not site_format or kind == "don"):
            _add_donor_observation(matrices, donor_seq)
            donor_weight += 1
        if acceptor_seq and "N" not in acceptor_seq and (not site_format or kind == "acc"):
            _add_acceptor_observation(matrices, acceptor_seq)
            acceptor_weight += 1
    return _hmm_lines(matrices, donor_weight, acceptor_weight)

def compute_junction_scores_bed_main(argv: list[str] | None = None, stdin: TextIO | None = None, stdout: TextIO | None = None) -> None:
    args = sys.argv[1:] if argv is None else argv
    if len(args) not in {1, 2}:
        raise SystemExit("Usage: compute_junction_scores_bed.py GENOME_FASTA [EXON_BASES] < BED")
    input_handle = sys.stdin if stdin is None else stdin
    output_handle = sys.stdout if stdout is None else stdout
    with Path(args[0]).open(encoding="utf-8") as genome_handle:
        exon_bases = int(args[1]) if len(args) == 2 else 3
        for line in compute_junction_score_bed_lines(genome_handle, input_handle, exon_bases):
            output_handle.write(line)


# --- compute_junction_counts ---

def _cigar_parts(cigar: str) -> list[str]:
    return [part for part in re.split(r"(\D)", cigar) if part != ""]

def compute_junction_count_lines(genome_lines: Iterable[str], sam_lines: Iterable[str]) -> list[str]:
    genome = load_genome(genome_lines)
    junctions: dict[str, int] = {}
    junction_ori: dict[str, str] = {}
    for raw_line in sam_lines:
        line = raw_line.rstrip("\n")
        fields = line.split("\t", 6)
        if len(fields) < 6 or "N" not in fields[5]:
            continue
        parts = _cigar_parts(fields[5])
        offset = int(fields[3])
        orientation = "."
        match = re.search(r"XS:A:(\S)", line)
        if match:
            orientation = match.group(1)
        for index in range(0, len(parts) - 1, 2):
            length = int(parts[index])
            op = parts[index + 1]
            if op in {"M", "X", "D", "="}:
                offset += length
            elif op == "N":
                key = f"{fields[2]}\t{offset}\t{offset + length}"
                junctions[key] = junctions.get(key, 0) + 1
                junction_ori[key] = junction_ori.get(key, "") + orientation
                offset += length
    output: list[str] = []
    counter = 0
    for key, count in junctions.items():
        chrom, start_text, end_text = key.split("\t")
        start = int(start_text) - 1
        end = int(end_text) - 1
        orif = 0
        orir = 0
        seq = genome.get(chrom, "")
        if seq[start : start + 1].upper() == "C":
            orir += 1
        elif seq[start : start + 1].upper() == "G":
            orif += 1
        if seq[end - 1 : end].upper() == "C":
            orir += 1
        elif seq[end - 1 : end].upper() == "G":
            orif += 1
        direction = "." if orif == orir else ("+" if orif > orir else "-")
        output.append(
            f"{chrom}\t{start}\t{end}\tJUNC{counter}\t{count}\t{direction}\t"
            f"{seq[start:start + 2]} {seq[end - 2:end]} {junction_ori.get(key, '')}\n"
        )
        counter += 1
    return output

def compute_junction_counts_main(argv: list[str] | None = None, stdin: TextIO | None = None, stdout: TextIO | None = None) -> None:
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 1:
        raise SystemExit("Usage: compute_junction_counts.py GENOME_FASTA < SAM")
    input_handle = sys.stdin if stdin is None else stdin
    output_handle = sys.stdout if stdout is None else stdout
    with Path(args[0]).open(encoding="utf-8") as genome_handle:
        for line in compute_junction_count_lines(genome_handle, input_handle):
            output_handle.write(line)


# --- compute_junction_scores ---
def _feature_bounds(line: str) -> tuple[int, int]:
    fields = line.split("\t")
    return int(fields[3]), int(fields[4])

def _ordered_features(lines: list[str]) -> list[str]:
    return sorted(lines, key=lambda line: (*_feature_bounds(line), line))

def _cds_start_stop(exons: list[str], cds_lines: list[str]) -> tuple[int, int]:
    if not exons:
        return -1, -1

    first_exon_start, first_exon_end = _feature_bounds(exons[0])
    last_exon_start, last_exon_end = _feature_bounds(exons[-1])
    cds_start = -1
    cds_stop = -1
    for cds_line in cds_lines:
        fields = cds_line.split("\t")
        start = int(fields[3])
        end = int(fields[4])
        if fields[6] == "+":
            if end == first_exon_end and end - start >= 6 and start - first_exon_start >= 9:
                cds_start = start
            if start == last_exon_start:
                cds_stop = end
        else:
            if end == first_exon_end:
                cds_stop = start
            if start == last_exon_start and end - start >= 6 and last_exon_end - end >= 9:
                cds_start = end
    return cds_start, cds_stop

def _load_transcripts_gff_cds(lines: Iterable[str]) -> tuple[dict[str, str], dict[str, list[str]], dict[str, int], dict[str, int]]:
    transcript: dict[str, str] = {}
    transcript_gff: dict[str, list[str]] = {}
    transcript_cds_start: dict[str, int] = {}
    transcript_cds_stop: dict[str, int] = {}
    gene_id = ""
    exons: dict[str, list[str]] = {}
    cds_lines: dict[str, list[str]] = {}

    for raw_line in lines:
        line = raw_line.rstrip("\n")
        fields = line.split("\t")
        if len(fields) < 9:
            continue
        attributes = parse_attributes(fields[8])
        if fields[2] in {"transcript", "mRNA"}:
            gene_id = attributes.get("ID", "")
            transcript[gene_id] = line
        elif fields[2] == "exon" or fields[2].upper() == "CDS":
            records = exons if fields[2] == "exon" else cds_lines
            for parent in attributes.get("Parent", gene_id).split(","):
                if parent.strip():
                    records.setdefault(parent.strip(), []).append(line)
    for tid in transcript:
        transcript_gff[tid] = _ordered_features(exons.get(tid, []))
        transcript_cds_start[tid], transcript_cds_stop[tid] = _cds_start_stop(
            transcript_gff[tid], cds_lines.get(tid, []),
        )
    return transcript, transcript_gff, transcript_cds_start, transcript_cds_stop

def compute_junction_score_lines(
    genome_lines: Iterable[str],
    gff_lines: Iterable[str],
    stderr: TextIO | None = None,
) -> list[str]:
    genome = load_genome(genome_lines)
    transcript, transcript_gff, transcript_cds_start, _transcript_cds_stop = _load_transcripts_gff_cds(gff_lines)
    matrices = _empty_matrices()
    weight = 1
    start_weight = 1
    for transcript_id, exons in transcript_gff.items():
        for index in range(1, len(exons)):
            fields = exons[index].split("\t")
            if fields[0] not in genome:
                raise RuntimeError(f"Genome sequence {fields[0]} needed for transcript {transcript_id} not found!")
            prev_fields = exons[index - 1].split("\t")
            seq = genome[fields[0]]
            if fields[6] == "+":
                donor_seq = _training_window(seq, int(prev_fields[4]) - 3, DONOR_LENGTH).upper()
                acceptor_seq = _training_window(
                    seq, int(fields[3]) - (ACCEPTOR_LENGTH - 2), ACCEPTOR_LENGTH
                ).upper()
            else:
                donor_seq = _training_window(seq, int(fields[3]) - (DONOR_LENGTH - 2), DONOR_LENGTH).upper()
                acceptor_seq = _training_window(seq, int(prev_fields[4]) - 3, ACCEPTOR_LENGTH).upper()
                donor_seq = reverse_complement(donor_seq)
                acceptor_seq = reverse_complement(acceptor_seq)
            if not donor_seq or not acceptor_seq or "N" in donor_seq or "N" in acceptor_seq:
                continue
            if stderr is not None:
                stderr.write(f"DEBUG donor {donor_seq} acceptor {acceptor_seq} {fields[6]}\n")
            _add_donor_observation(matrices, donor_seq)
            _add_acceptor_observation(matrices, acceptor_seq)
            weight += 1
        if transcript_cds_start.get(transcript_id, -1) > -1:
            fields = transcript[transcript_id].split("\t")
            seq = genome[fields[0]]
            if fields[6] == "+":
                start_seq = seq[transcript_cds_start[transcript_id] - 10 : transcript_cds_start[transcript_id] - 10 + 15].upper()
            else:
                start_seq = seq[transcript_cds_start[transcript_id] - 6 : transcript_cds_start[transcript_id] - 6 + 15].upper()
                start_seq = reverse_complement(start_seq)
            start_pwm: list[list[float]] = matrices["start_pwm"]  # type: ignore[assignment]
            for index in range(15):
                code = CODE.get(start_seq[index])
                if code is not None:
                    start_pwm[index][code] += 1
            start_weight += 1
    return _hmm_lines(matrices, weight, start_weight)

def compute_junction_scores_main(argv: list[str] | None = None, stdin: TextIO | None = None, stdout: TextIO | None = None) -> None:
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 1:
        raise SystemExit("Usage: compute_junction_scores.py GENOME_FASTA < GFF")
    input_handle = sys.stdin if stdin is None else stdin
    output_handle = sys.stdout if stdout is None else stdout
    with Path(args[0]).open(encoding="utf-8") as genome_handle:
        for line in compute_junction_score_lines(genome_handle, input_handle, sys.stderr):
            output_handle.write(line)


# --- filter_junctions ---


def filter_junction_lines(genome_lines: Iterable[str], sam_lines: Iterable[str]) -> list[str]:
    genome = load_genome(genome_lines)
    lines = list(sam_lines)
    junctions: dict[str, int] = {}
    junction_ori: dict[str, str] = {}
    junction_line: dict[str, str] = {}
    for line_no, raw_line in enumerate(lines, start=1):
        line = raw_line.rstrip("\n")
        if not re.match(r"^(@|#)", line):
            fields = line.split("\t", 6)
            if len(fields) >= 6 and "N" in fields[5]:
                parts = _cigar_parts(fields[5])
                offset = int(fields[3])
                orientation = "."
                match = re.search(r"XS:A:(\S)", line)
                if match:
                    orientation = match.group(1)
                for index in range(0, len(parts) - 1, 2):
                    length = int(parts[index])
                    op = parts[index + 1]
                    if op in {"M", "X", "D", "="}:
                        offset += length
                    elif op == "N":
                        key = f"{fields[2]}\t{offset}\t{offset + length}"
                        junctions[key] = junctions.get(key, 0) + 1
                        junction_ori[key] = orientation
                        junction_line[key] = junction_line.get(key, "") + f"{line_no} "
                        offset += length
    bad_lines: set[int] = set()
    for key, count in junctions.items():
        chrom, start_text, end_text = key.split("\t")
        start = int(start_text) - 1
        end = int(end_text) - 1
        seq = genome.get(chrom, "")
        if not (seq[start + 1 : start + 2].upper() == "T" or seq[end - 2 : end - 1].upper() == "A"):
            continue
        orif = 0
        orir = 0
        if seq[start : start + 1].upper() == "C":
            orir += 1
        elif seq[start : start + 1].upper() == "G":
            orif += 1
        if seq[end - 1 : end].upper() == "C":
            orir += 1
        elif seq[end - 1 : end].upper() == "G":
            orif += 1
        if orif == orir:
            continue
        direction = "+" if orif > orir else "-"
        if direction != junction_ori.get(key, ".") and count < 5 and junction_ori.get(key, ".") != ".":
            for bad_line in junction_line.get(key, "").split():
                bad_lines.add(int(bad_line))
    output: list[str] = []
    for line_no, raw_line in enumerate(lines, start=1):
        if re.match(r"^(@|#)", raw_line):
            output.append(raw_line)
        else:
            if line_no not in bad_lines:
                output.append(raw_line)
    return output

def _samtools_view_lines(path: str) -> list[str]:
    completed = subprocess.run(["samtools", "view", "-h", path], text=True, check=True, capture_output=True)
    return completed.stdout.splitlines(True)

def filter_junctions_main(argv: list[str] | None = None, stdout: TextIO | None = None) -> None:
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 2:
        raise SystemExit("Usage: filter_junctions.py GENOME_FASTA BAM_OR_SAM")
    output_handle = sys.stdout if stdout is None else stdout
    with Path(args[0]).open(encoding="utf-8") as genome_handle:
        for line in filter_junction_lines(genome_handle, _samtools_view_lines(args[1])):
            output_handle.write(line)


# --- fix_splice_junctions ---
def _load_junctions(lines: Iterable[str]) -> dict[str, set[int]]:
    junctions: dict[str, set[int]] = {}
    for raw_line in lines:
        fields = raw_line.rstrip("\n").split()
        if len(fields) == 5 and fields[0].startswith(">"):
            splice_junctions: set[int] = set()
            exons = fields[-1].split(",")
            for exon in exons[1:]:
                start = exon.split("-", 1)[0]
                splice_junctions.add(int(start))
            junctions[fields[0][1:]] = splice_junctions
    return junctions


def _split_cigar(cigar: str) -> list[str]:
    parts = re.split(r"(\D)", cigar)
    if parts and parts[-1] == "":
        parts.pop()
    return parts


def _part_int(parts: list[str], index: int) -> int:
    try:
        return int(parts[index])
    except (IndexError, ValueError):
        return 0


def _fix_forward_cigar(parts: list[str], allowed_junctions: set[int]) -> list[str]:
    offset = 1
    for index in range(0, max(len(parts) - 1, 0)):
        op = parts[index + 1]
        if op in {"M", "X", "D", "="}:
            offset += _part_int(parts, index)
        elif op == "N":
            if offset not in allowed_junctions:
                parts[index + 1] = "D"
            offset += _part_int(parts, index)
    return parts


def _fix_reverse_cigar(parts: list[str], allowed_junctions: set[int]) -> list[str]:
    offset = 1
    for index in range(len(parts) - 2, 0, -1):
        op = parts[index + 1]
        if op in {"M", "S", "I"}:
            offset += _part_int(parts, index)
        elif op == "N" and offset not in allowed_junctions:
            parts[index + 1] = "D"
    return parts


def fix_splice_junction_lines(transcript_lines: Iterable[str], sam_lines: Iterable[str]) -> list[str]:
    junctions = _load_junctions(transcript_lines)
    output: list[str] = []

    for raw_line in sam_lines:
        if raw_line.startswith("@"):
            output.append(raw_line)
            continue

        line = raw_line.rstrip("\n")
        fields = line.split("\t")
        read_id = fields[0] if fields else ""
        if read_id not in junctions or len(fields) <= 5:
            output.append(line + "\n")
            continue

        cigar_parts = _split_cigar(fields[5])
        if (int(fields[1]) & 0x10) == 0:
            cigar_parts = _fix_forward_cigar(cigar_parts, junctions[read_id])
        else:
            cigar_parts = _fix_reverse_cigar(cigar_parts, junctions[read_id])
        fields[5] = "".join(cigar_parts)
        output.append("\t".join(fields) + "\n")

    return output


def fix_splice_junctions_main(argv: list[str] | None = None, stdin: TextIO | None = None, stdout: TextIO | None = None) -> None:
    args = sys.argv[1:] if argv is None else list(argv)
    if len(args) != 1:
        raise SystemExit("Usage: fix_splice_junctions.py TRANSCRIPT_FILE < SAM")

    input_handle = sys.stdin if stdin is None else stdin
    output_handle = sys.stdout if stdout is None else stdout
    with Path(args[0]).open(encoding="utf-8") as transcript_handle:
        for line in fix_splice_junction_lines(transcript_handle, input_handle):
            output_handle.write(line)



# --- get_splice_sites ---

def get_splice_site_lines(transcript_lines: Iterable[str], genome_lines: Iterable[str]) -> list[str]:
    transcript_gff = load_transcripts_gff(transcript_lines)
    output = ["DEBUG Loading genome sequence\n"]
    genome = load_genome(genome_lines)
    for transcript_id, exons in transcript_gff.items():
        for index in range(1, len(exons)):
            fields = exons[index].split("\t")
            prev_fields = exons[index - 1].split("\t")
            if fields[0] not in genome:
                raise RuntimeError(f"Genome sequence {fields[0]} needed for transcript {transcript_id} not found!")
            genome_seq = genome[fields[0]]
            if fields[6] == "+":
                donor_seq = genome_seq[int(prev_fields[4]) : int(prev_fields[4]) + 2].upper()
                acceptor_seq = genome_seq[int(fields[3]) - 3 : int(fields[3]) - 1].upper()
                donor_type = "CANONICAL" if donor_seq == "GT" else "NONCANONICAL"
                acceptor_type = "CANONICAL" if acceptor_seq == "AG" else "NONCANONICAL"
                if "N" in donor_seq or "N" in acceptor_seq:
                    continue
                output.append(f"DONOR {fields[0]} {prev_fields[4]} {prev_fields[6]} {donor_seq} {donor_type}\n")
                output.append(f"ACCEPTOR {fields[0]} {fields[3]} {fields[6]} {acceptor_seq} {acceptor_type}\n")
            else:
                donor_seq = genome_seq[int(fields[3]) - 3 : int(fields[3]) - 1].upper()
                acceptor_seq = genome_seq[int(prev_fields[4]) : int(prev_fields[4]) + 2].upper()
                donor_seq = reverse_complement(donor_seq)
                acceptor_seq = reverse_complement(acceptor_seq)
                donor_type = "CANONICAL" if donor_seq == "GT" else "NONCANONICAL"
                acceptor_type = "CANONICAL" if acceptor_seq == "AG" else "NONCANONICAL"
                if "N" in donor_seq or "N" in acceptor_seq:
                    continue
                output.append(f"ACCEPTOR {fields[0]} {prev_fields[4]} {prev_fields[6]} {acceptor_seq} {acceptor_type}\n")
                output.append(f"DONOR {fields[0]} {fields[3]} {fields[6]} {donor_seq} {donor_type}\n")
    return output

def get_splice_sites_main(argv: list[str] | None = None, stdout: TextIO | None = None) -> None:
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 2:
        raise SystemExit("Usage: get_splice_sites.py TRANSCRIPTS_GFF GENOME_FASTA")
    output_handle = sys.stdout if stdout is None else stdout
    with Path(args[0]).open(encoding="utf-8") as transcript_handle, Path(args[1]).open(encoding="utf-8") as genome_handle:
        for line in get_splice_site_lines(transcript_handle, genome_handle):
            output_handle.write(line)


if __name__ == "__main__":
    raise SystemExit(
        "Use python -m oriongeno.evidence_tools.cli COMMAND; "
        "junction_tools groups multiple commands."
    )
