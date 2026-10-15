"""UTR extraction, transcript reassignment, and HMM-based transcript scoring."""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from typing import Iterable, TextIO

from .config import EVIDENCE_DEFAULTS
from .fasta_io import load_genome, load_transcripts_gff
from .sequence_utils import compat_substr, reverse_complement

# --- extract_utr_transcripts ---
EVIDENCE_TRANSCRIPT_RE = re.compile(r"EvidenceTranscriptID=(\S+);StartCodon=")


def _ensure_field_count(fields: list[str], count: int) -> None:
    if len(fields) < count:
        fields.extend([""] * (count - len(fields)))


def extract_utr_lines(lines: Iterable[str], min_exons: int = 0) -> list[str]:
    output: list[str] = []
    transcript_id = ""
    transcript_line = ""
    beg5_utr: dict[str, str] = {}
    beg3_utr: dict[str, str] = {}
    end5_utr: dict[str, str] = {}
    end3_utr: dict[str, str] = {}
    three_utr: list[str] = []
    five_utr: list[str] = []

    def flush_previous() -> None:
        transcript_fields = transcript_line.split("\t")
        _ensure_field_count(transcript_fields, 8)
        if len(five_utr) > min_exons:
            transcript_fields[3] = beg5_utr.get(transcript_id, "")
            transcript_fields[4] = end5_utr.get(transcript_id, "0")
            output.append("\t".join(transcript_fields[:8]) + f"\tID={transcript_id}.5p\n")
            output.append("\n".join(five_utr) + "\n")
        if len(three_utr) > min_exons:
            transcript_fields[3] = beg3_utr.get(transcript_id, "")
            transcript_fields[4] = end3_utr.get(transcript_id, "0")
            output.append("\t".join(transcript_fields[:8]) + f"\tID={transcript_id}.3p\n")
            output.append("\n".join(three_utr) + "\n")

    for raw_line in lines:
        line = raw_line.rstrip("\n")
        fields = line.split("\t")
        if len(fields) < 3:
            continue

        if fields[2] == "mRNA":
            flush_previous()
            three_utr = []
            five_utr = []
            match = EVIDENCE_TRANSCRIPT_RE.search(fields[8]) if len(fields) > 8 else None
            if match:
                transcript_id = match.group(1)
            transcript_line = line
            end5_utr[transcript_id] = "0"
            end3_utr[transcript_id] = "0"
        elif fields[2] == "five_prime_UTR":
            _ensure_field_count(fields, 9)
            fields[2] = "exon"
            fields[8] = f"Parent={transcript_id}.5p"
            five_utr.append("\t".join(fields))
            if transcript_id not in beg5_utr:
                beg5_utr[transcript_id] = fields[3]
            if int(end5_utr.get(transcript_id, "0")) < int(fields[4]):
                end5_utr[transcript_id] = fields[4]
        elif fields[2] == "three_prime_UTR":
            _ensure_field_count(fields, 9)
            fields[2] = "exon"
            fields[8] = f"Parent={transcript_id}.3p"
            three_utr.append("\t".join(fields))
            if transcript_id not in beg3_utr:
                beg3_utr[transcript_id] = fields[3]
            if int(end3_utr.get(transcript_id, "0")) < int(fields[4]):
                end3_utr[transcript_id] = fields[4]

    return output


def extract_utr_transcripts_main(
    argv: list[str] | None = None, stdin: TextIO | None = None, stdout: TextIO | None = None
) -> None:
    args = sys.argv[1:] if argv is None else list(argv)
    min_exons = int(args[0]) if args and int(args[0]) > 0 else 0
    input_handle = sys.stdin if stdin is None else stdin
    output_handle = sys.stdout if stdout is None else stdout
    for line in extract_utr_lines(input_handle, min_exons):
        output_handle.write(line)


# --- reassign_transcripts ---
def _load_loci(
    lines: Iterable[str],
) -> tuple[dict[str, str], dict[str, int], dict[str, int], dict[str, int]]:
    reassign_locus: dict[str, str] = {}
    locus_beg: dict[str, int] = {}
    locus_end: dict[str, int] = {}
    locus_count: dict[str, int] = {}
    for raw_line in lines:
        line = raw_line.rstrip("\n")
        if not line:
            continue
        parts = line.split()
        if len(parts) < 2:
            continue
        locus, transcripts = parts[0], parts[1]
        for transcript in transcripts.split(","):
            reassign_locus[transcript] = locus
            locus_beg[locus] = 200000000000
            locus_end[locus] = -1
            locus_count[locus] = 1
    return reassign_locus, locus_beg, locus_end, locus_count


def reassign_transcript_lines(loci_lines: Iterable[str], gff_lines: Iterable[str]) -> list[str]:
    reassign_locus, locus_beg, locus_end, locus_count = _load_loci(loci_lines)
    locus: dict[str, str] = {}
    locus_chr: dict[str, str] = {}
    locus_ori: dict[str, str] = {}
    locus_src: dict[str, str] = {}
    current_transcript = ""
    current_locus = ""
    output_prefix: list[str] = []
    for raw_line in gff_lines:
        fields = raw_line.split("\t")
        if raw_line.startswith("#") or (len(fields) > 8 and "_lncRNA" in fields[8]):
            output_prefix.append(raw_line)
            continue
        if len(fields) < 9:
            continue
        if fields[2] == "mRNA":
            match = re.search(r"^ID=(\S+);EvidenceProteinID", fields[8])
            if not match:
                continue
            current_transcript = match.group(1)
            current_locus = current_transcript
            if current_transcript in reassign_locus:
                attrs = fields[8].split(";")
                current_locus = reassign_locus[current_transcript]
                attrs.insert(1, f"Parent={current_locus}")
                if len(attrs) >= 2:
                    attrs[-2] = f"geneID={current_locus}"
                current_transcript = f"{current_locus}-mRNA-{locus_count[current_locus]}"
                attrs[0] = f"ID={current_transcript}"
                fields[8] = ";".join(attrs)
                locus_count[current_locus] += 1
            locus[current_locus] = locus.get(current_locus, "") + "\t".join(fields)
            start = int(fields[3])
            end = int(fields[4])
            if locus_beg.get(current_locus, 200000000000) > start:
                locus_beg[current_locus] = start
            if locus_end.get(current_locus, -1) < end:
                locus_end[current_locus] = end
            locus_chr.setdefault(current_locus, fields[0])
            locus_ori.setdefault(current_locus, fields[6])
            locus_src.setdefault(current_locus, fields[1])
        elif fields[2] == "gene":
            continue
        else:
            fields[8] = f"Parent={current_transcript}\n"
            locus[current_locus] = locus.get(current_locus, "") + "\t".join(fields)
    output = list(output_prefix)
    for locus_id in locus:
        output.append(
            f"{locus_chr[locus_id]}\t{locus_src[locus_id]}\tgene\t{locus_beg[locus_id]}\t{locus_end[locus_id]}"
            f"\t.\t{locus_ori[locus_id]}\t.\tID={locus_id};geneID={locus_id};gene_biotype=protein_coding\n"
            f"{locus[locus_id]}"
        )
    return output


def reassign_transcripts_main(
    argv: list[str] | None = None, stdin: TextIO | None = None, stdout: TextIO | None = None
) -> None:
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 1:
        raise SystemExit("Usage: reassign_transcripts.py LOCI_FILE < GFF")
    input_handle = sys.stdin if stdin is None else stdin
    output_handle = sys.stdout if stdout is None else stdout
    with Path(args[0]).open(encoding="utf-8") as loci_handle:
        for line in reassign_transcript_lines(loci_handle, input_handle):
            output_handle.write(line)


# --- score_transcripts_with_hmms ---

BASES = ("A", "C", "G", "T")
CODE = {base: index for index, base in enumerate(BASES)}
CODE2 = {a + b: index for index, (a, b) in enumerate((a, b) for a in BASES for b in BASES)}
CODE3 = {
    a + b + c: index
    for index, (a, b, c) in enumerate((a, b, c) for a in BASES for b in BASES for c in BASES)
}


def _as_number_text(value: float) -> str:
    return f"{value:.15g}"


def _read_matrix(
    iterator: Iterable[str],
    width: int,
    terminator: str,
) -> list[list[float]]:
    matrix: list[list[float]] = []
    for raw_line in iterator:
        if terminator in raw_line:
            break
        values = raw_line.strip().split()
        row: list[float] = []
        for index in range(width):
            row.append(float(values[index]) if index < len(values) else 0.0)
        matrix.append(row)
    return matrix


def _read_signal_scores(iterator: Iterable[str]) -> dict[str, float]:
    scores: dict[str, float] = {}
    for raw_line in iterator:
        line = raw_line.rstrip("\n")
        parts = line.split()
        if line == "NNNNNN":
            break
        if len(parts) >= 2:
            scores[parts[0]] = float(parts[1])
    return scores


def _load_hmms(lines: Iterable[str]) -> dict[str, object]:
    iterator = iter(lines)
    first_line = next(iterator, "")
    hmms: dict[str, object] = {
        "donor0": [],
        "donor1": [],
        "donor2": [],
        "acceptor0": [],
        "acceptor1": [],
        "acceptor2": [],
        "sdonor": {},
        "sacceptor": {},
    }
    if not first_line.startswith("zoeHMM"):
        return hmms

    for raw_line in iterator:
        line = raw_line.rstrip("\n")
        if line.startswith("Donor 0HMM"):
            hmms["donor0"] = _read_matrix(iterator, 4, "NN TRM")
        elif line.startswith("Donor 1HMM"):
            hmms["donor1"] = _read_matrix(iterator, 16, "NN TRM")
        elif line.startswith("Donor 2HMM"):
            hmms["donor2"] = _read_matrix(iterator, 64, "NN TRM")
        elif line.startswith("Acceptor 0HMM"):
            hmms["acceptor0"] = _read_matrix(iterator, 4, "NN TRM")
        elif line.startswith("Acceptor 1HMM"):
            hmms["acceptor1"] = _read_matrix(iterator, 16, "NN TRM")
        elif line.startswith("Acceptor 2HMM"):
            hmms["acceptor2"] = _read_matrix(iterator, 64, "NN TRM")
        elif line.startswith("Start"):
            _read_matrix(iterator, 4, "NNN TRM")
        elif line.startswith("SDonor"):
            hmms["sdonor"] = _read_signal_scores(iterator)
        elif line.startswith("SAcceptor"):
            hmms["sacceptor"] = _read_signal_scores(iterator)
    return hmms


def _load_reliable_junctions(lines: Iterable[str] | None) -> dict[str, float]:
    reliable: dict[str, float] = {}
    if lines is None:
        return reliable
    for raw_line in lines:
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) < 6:
            continue
        try:
            incremented_end = str(int(fields[2]) + 1)
            count = float(fields[4])
        except ValueError:
            continue
        key = f"{fields[0]} {fields[1]} {incremented_end} {fields[5]}"
        reliable[key] = reliable.get(key, 0.0) + count
    return reliable


def _matrix_value(matrix: list[list[float]], row_index: int, column_index: int) -> float:
    if row_index >= len(matrix):
        return 0.0
    row = matrix[row_index]
    if column_index >= len(row):
        return 0.0
    return row[column_index]


def _score_order0(seq: str, matrix: list[list[float]], length: int) -> float:
    score = 0.0
    for index in range(length):
        code = CODE.get(compat_substr(seq, index, 1))
        if code is not None:
            score += _matrix_value(matrix, index, code)
    return score


def _score_order1(
    seq: str, matrix0: list[list[float]], matrix1: list[list[float]], length: int
) -> float:
    score = 0.0
    for index in range(length - 1):
        code = CODE2.get(compat_substr(seq, index, 2))
        if code is not None:
            score += _matrix_value(matrix1, index, code)
    first_code = CODE.get(compat_substr(seq, 0, 1))
    if first_code is not None:
        score += _matrix_value(matrix0, 0, first_code)
    return score


def _score_order2(
    seq: str,
    matrix0: list[list[float]],
    matrix1: list[list[float]],
    matrix2: list[list[float]],
    length: int,
) -> float:
    score = 0.0
    for index in range(length - 2):
        code = CODE3.get(compat_substr(seq, index, 3))
        if code is not None:
            score += _matrix_value(matrix2, index, code)
    first_pair_code = CODE2.get(compat_substr(seq, 0, 2))
    if first_pair_code is not None:
        score += _matrix_value(matrix1, 0, first_pair_code)
    return score


def _score_transcripts(
    transcript_gff: dict[str, list[str]],
    genome: dict[str, str],
    hmms: dict[str, object] | None,
    reliable: dict[str, float],
    *,
    negative_hmms: dict[str, object] | None = None,
    exon_bases: int = 3,
) -> dict[str, dict[str, float]]:
    scores = {
        gene_id: {
            "junction0": 10000.0,
            "junction1": 10000.0,
            "junction2": 10000.0,
            "donor2": 10000.0,
            "acceptor2": 10000.0,
            "fix": 10000.0,
        }
        for gene_id in transcript_gff
    }
    donor0 = hmms["donor0"] if hmms is not None else []
    donor1 = hmms["donor1"] if hmms is not None else []
    donor2 = hmms["donor2"] if hmms is not None else []
    acceptor0 = hmms["acceptor0"] if hmms is not None else []
    acceptor1 = hmms["acceptor1"] if hmms is not None else []
    acceptor2 = hmms["acceptor2"] if hmms is not None else []
    sdonor = hmms["sdonor"] if hmms is not None else {}
    sacceptor = hmms["sacceptor"] if hmms is not None else {}
    donor_length = len(donor0)
    acceptor_length = len(acceptor0)
    negative_donor0 = negative_hmms["donor0"] if negative_hmms is not None else []
    negative_donor1 = negative_hmms["donor1"] if negative_hmms is not None else []
    negative_donor2 = negative_hmms["donor2"] if negative_hmms is not None else []
    negative_acceptor0 = negative_hmms["acceptor0"] if negative_hmms is not None else []
    negative_acceptor1 = negative_hmms["acceptor1"] if negative_hmms is not None else []
    negative_acceptor2 = negative_hmms["acceptor2"] if negative_hmms is not None else []

    for gene_id, exons in transcript_gff.items():
        for index in range(1, len(exons)):
            fields = exons[index].split("\t")
            if fields[0] not in genome:
                raise RuntimeError(
                    f"Genome sequence {fields[0]} needed for transcript {gene_id} not found!"
                )
            # No splice score can be computed without PWM matrices.
            if hmms is None:
                continue

            prev_fields = exons[index - 1].split("\t")

            if hmms is not None:
                seq = genome[fields[0]]
                if fields[6] == "+":
                    donor_seq = compat_substr(
                        seq, int(prev_fields[4]) - exon_bases, donor_length
                    ).upper()
                    acceptor_seq = compat_substr(
                        seq,
                        int(fields[3]) - (acceptor_length - (exon_bases - 1)),
                        acceptor_length,
                    ).upper()
                else:
                    donor_seq = reverse_complement(
                        compat_substr(
                            seq,
                            int(fields[3]) - (donor_length - (exon_bases - 1)),
                            donor_length,
                        )
                    ).upper()
                    acceptor_seq = reverse_complement(
                        compat_substr(seq, int(prev_fields[4]) - exon_bases, acceptor_length)
                    ).upper()

                rel_key = f"{prev_fields[0]} {prev_fields[4]} {fields[3]} {fields[6]}"
                rel = 2.0 if reliable.get(rel_key, 0.0) >= 2 else 0.0

                donor_score = _score_order0(donor_seq, donor0, donor_length)
                acceptor_score = _score_order0(acceptor_seq, acceptor0, acceptor_length)
                donor_hmm_score = _score_order1(donor_seq, donor0, donor1, donor_length)
                acceptor_hmm_score = _score_order1(
                    acceptor_seq, acceptor0, acceptor1, acceptor_length
                )
                donor_hmm2_score = _score_order2(donor_seq, donor0, donor1, donor2, donor_length)
                acceptor_hmm2_score = _score_order2(
                    acceptor_seq, acceptor0, acceptor1, acceptor2, acceptor_length
                )

                if negative_hmms is None:
                    junction0_score = donor_score + acceptor_score - 4 + rel
                    junction1_score = (donor_hmm_score + acceptor_hmm_score) * 0.45 - 4 + rel
                    junction2_score = (donor_hmm2_score + acceptor_hmm2_score) * 0.32 - 4 + rel
                else:
                    negative_donor_score = _score_order0(donor_seq, negative_donor0, donor_length)
                    negative_acceptor_score = _score_order0(
                        acceptor_seq, negative_acceptor0, acceptor_length
                    )
                    negative_donor_hmm_score = _score_order1(
                        donor_seq, negative_donor0, negative_donor1, donor_length
                    )
                    negative_acceptor_hmm_score = _score_order1(
                        acceptor_seq,
                        negative_acceptor0,
                        negative_acceptor1,
                        acceptor_length,
                    )
                    negative_donor_hmm2_score = _score_order2(
                        donor_seq,
                        negative_donor0,
                        negative_donor1,
                        negative_donor2,
                        donor_length,
                    )
                    negative_acceptor_hmm2_score = _score_order2(
                        acceptor_seq,
                        negative_acceptor0,
                        negative_acceptor1,
                        negative_acceptor2,
                        acceptor_length,
                    )
                    junction0_score = (
                        donor_score
                        - negative_donor_score
                        + acceptor_score
                        - negative_acceptor_score
                        + 2.3
                    )
                    junction1_score = (
                        donor_hmm_score
                        - negative_donor_hmm_score
                        + acceptor_hmm_score
                        - negative_acceptor_hmm_score
                    ) * 0.45 + 2.3
                    junction2_score = (
                        donor_hmm2_score
                        - negative_donor_hmm2_score
                        + acceptor_hmm2_score
                        - negative_acceptor_hmm2_score
                    ) * 0.32 + 2.3
                fix_donor_key = compat_substr(donor_seq, 2, 7)
                fix_acceptor_key = compat_substr(acceptor_seq, acceptor_length - 9, 7)
                fix_donor_score = sdonor.get(fix_donor_key, -10000.0)
                fix_acceptor_score = sacceptor.get(fix_acceptor_key, -10000.0)
                fix_score = fix_donor_score + fix_acceptor_score
            gene_scores = scores[gene_id]
            if gene_scores["junction0"] > junction0_score:
                gene_scores["junction0"] = junction0_score
            if gene_scores["junction1"] > junction1_score:
                gene_scores["junction1"] = junction1_score
            if gene_scores["junction2"] > junction2_score:
                gene_scores["junction2"] = junction2_score
            if gene_scores["donor2"] > donor_hmm2_score:
                gene_scores["donor2"] = donor_hmm2_score
            if gene_scores["acceptor2"] > acceptor_hmm2_score:
                gene_scores["acceptor2"] = acceptor_hmm2_score
            if gene_scores["fix"] > fix_score:
                gene_scores["fix"] = fix_score

    return scores


def score_transcript_lines(
    transcript_lines: Iterable[str],
    genome_lines: Iterable[str],
    hmm_lines: Iterable[str] | None = None,
    reliable_lines: Iterable[str] | None = None,
    *,
    negative_hmm_lines: Iterable[str] | None = None,
    exon_bases: int = 3,
) -> list[str]:
    _transcript, transcript_gff = load_transcripts_gff(transcript_lines, return_headers=True)
    output = ["DEBUG Loading genome sequence\n"]
    genome = load_genome(genome_lines)
    hmms = None
    reliable: dict[str, float] = {}
    if hmm_lines is not None:
        output.append("DEBUG Loading SNAP HMMs\n")
        hmms = _load_hmms(hmm_lines)
        reliable = _load_reliable_junctions(reliable_lines)
    negative_hmms = _load_hmms(negative_hmm_lines) if negative_hmm_lines is not None else None
    if negative_hmms is not None:
        output.append("DEBUG Loading NEG HMMs\n")

    scores = _score_transcripts(
        transcript_gff,
        genome,
        hmms,
        reliable,
        negative_hmms=negative_hmms,
        exon_bases=exon_bases,
    )
    for gene_id in transcript_gff:
        gene_scores = scores[gene_id]
        output.append(
            " ".join(
                [
                    gene_id,
                    _as_number_text(gene_scores["fix"]),
                    _as_number_text(gene_scores["junction0"]),
                    _as_number_text(gene_scores["junction1"]),
                    _as_number_text(gene_scores["junction2"]),
                    _as_number_text(gene_scores["donor2"]),
                    _as_number_text(gene_scores["acceptor2"]),
                ]
            )
            + "\n"
        )
    return output


def score_transcripts_with_hmms_main(
    argv: list[str] | None = None, stdout: TextIO | None = None
) -> None:
    args = sys.argv[1:] if argv is None else list(argv)
    parser = argparse.ArgumentParser(
        prog="score-transcripts-with-hmms",
        description="Score transcript splice junctions with a PWM/HMM.",
    )
    parser.add_argument("transcripts")
    parser.add_argument("genome")
    parser.add_argument("hmm", nargs="?", default=None)
    parser.add_argument("reliable", nargs="?", default=None)
    parser.add_argument(
        "--negative-hmm",
        default=None,
        help="Negative splice-site HMM trained from low-support unassembled junctions.",
    )
    parser.add_argument("--exon-bases", type=int, default=EVIDENCE_DEFAULTS["splice_exon_bases"])
    parsed = parser.parse_args(args)
    if parsed.exon_bases < 1:
        parser.error("--exon-bases must be >= 1")
    if parsed.hmm is None:
        parser.error("PWM scoring requires the HMM positional argument")

    output_handle = sys.stdout if stdout is None else stdout
    hmm_handle: TextIO | None = None
    reliable_handle: TextIO | None = None
    negative_hmm_handle: TextIO | None = None
    try:
        # Read only independently trained PWM inputs.
        if parsed.hmm is not None:
            hmm_handle = Path(parsed.hmm).open(encoding="utf-8")
        if parsed.reliable is not None:
            reliable_handle = Path(parsed.reliable).open(encoding="utf-8")
        if parsed.negative_hmm is not None:
            negative_hmm_handle = Path(parsed.negative_hmm).open(encoding="utf-8")
        with (
            Path(parsed.transcripts).open(encoding="utf-8") as transcript_handle,
            Path(parsed.genome).open(encoding="utf-8") as genome_handle,
        ):
            for line in score_transcript_lines(
                transcript_handle,
                genome_handle,
                hmm_handle,
                reliable_handle,
                negative_hmm_lines=negative_hmm_handle,
                exon_bases=parsed.exon_bases,
            ):
                output_handle.write(line)
    finally:
        if hmm_handle is not None:
            hmm_handle.close()
        if reliable_handle is not None:
            reliable_handle.close()
        if negative_hmm_handle is not None:
            negative_hmm_handle.close()


if __name__ == "__main__":
    raise SystemExit(
        "Use python -m oriongeno.evidence_tools.cli COMMAND; "
        "transcript_tools groups multiple commands."
    )
