"""Coding support operations for protein evidence."""

from __future__ import annotations

import math

from ..cds_core import (
    assemble_transcript_sequence,
    cds_length,
    transcript_offset_for_genomic_position,
)
from ..codon_utils import valid_start
from ..sequence_utils import compat_substr, reverse_complement
from .constants import (
    CODE,
)
from .models import (
    CombineState,
)
from .records import (
    format_number,
)


def build_transcript_sequences(state: CombineState) -> None:
    for transcript_id, exons in state.transcript_gff.items():
        last_fields: list[str] = []
        for index, exon in enumerate(exons):
            fields = exon.split("\t")
            last_fields = fields
            if fields[0] not in state.genome_seqs:
                raise RuntimeError(
                    f"Genome sequence {fields[0]} needed for transcript {transcript_id} not found!"
                )
            genome_seq = state.genome_seqs[fields[0]]
            if index == 0:
                ext = ""
                if int(fields[3]) >= state.ext_length + 1:
                    ext = compat_substr(
                        genome_seq, int(fields[3]) - state.ext_length - 1, state.ext_length
                    )
                if fields[6] == "+":
                    state.transcript_seqs_5pext[transcript_id] = ext
                else:
                    state.transcript_seqs_3pext[transcript_id] = ext
            if index == len(exons) - 1:
                ext = ""
                if int(fields[4]) < len(genome_seq) - state.ext_length:
                    ext = compat_substr(genome_seq, int(fields[4]), state.ext_length)
                if fields[6] == "+":
                    state.transcript_seqs_3pext[transcript_id] = ext
                else:
                    state.transcript_seqs_5pext[transcript_id] = ext
        state.transcript_seqs_5pext_actual[transcript_id] = ""
        state.transcript_seqs_3pext_actual[transcript_id] = ""
        state.transcript_seqs[transcript_id] = assemble_transcript_sequence(
            exons, state.genome_seqs, transcript_id
        )
        if last_fields and last_fields[6] == "-":
            state.transcript_seqs_5pext[transcript_id] = reverse_complement(
                state.transcript_seqs_5pext.get(transcript_id, "")
            )
            state.transcript_seqs_3pext[transcript_id] = reverse_complement(
                state.transcript_seqs_3pext.get(transcript_id, "")
            )


def protein_cds_length(state: CombineState, protein_id: str) -> int:
    return cds_length(state.protein_cds[protein_id])


def compute_cds_start_on_transcript(state: CombineState, transcript_id: str, forward: bool) -> int:
    position = (
        state.transcript_cds_start[transcript_id]
        if forward
        else state.transcript_cds_end[transcript_id]
    )
    return transcript_offset_for_genomic_position(
        state.transcript_gff[transcript_id], position, forward
    )


def score_start(seq: str, state: CombineState) -> float:
    if len(seq) > 12:
        seq = seq[:12]
    elif len(seq) < 12:
        seq = "N" * (12 - len(seq)) + seq
    score = 0.0
    for index in range(12):
        code = CODE.get(seq[index])
        if code is not None and code < len(state.start_pwm[index]):
            score += state.start_pwm[index][code]
    return score


def build_start_pwm(state: CombineState) -> None:
    nstarts = 0
    state.start_pwm = [[0.0] * 5 for _ in range(12)]
    for transcript_id in state.transcript_cds:
        if state.transcript_class.get(transcript_id) == "NA":
            continue
        transcript_fields = state.transcript[transcript_id].split("\t")
        state.gcode = 1 if transcript_fields[0] in state.mito_contigs else 0
        forward = state.transcript_ori.get(transcript_id) == "+"
        state.stdout.append(
            f"DEBUG computing CDS start position on the transcript for {transcript_id}\n"
        )
        cds_start_on_transcript = compute_cds_start_on_transcript(state, transcript_id, forward)
        transcript_seq = state.transcript_seqs.get(transcript_id, "")
        start_codon = compat_substr(transcript_seq, cds_start_on_transcript, 3)
        start_seq = compat_substr(transcript_seq, cds_start_on_transcript - 6, 12)
        state.stdout.append(
            f"DEBUG Transcript {transcript_id} CDS start {cds_start_on_transcript} "
            f"start codon {start_codon} sequence {start_seq}\n"
        )
        if not (
            valid_start(start_codon)
            and cds_start_on_transcript >= 6
            and cds_start_on_transcript < len(transcript_seq) - 6
        ):
            continue
        for index in range(12):
            code = CODE.get(compat_substr(start_seq, index, 1))
            if code is not None:
                state.start_pwm[index][code] += 1.0
        nstarts += 1
    state.stdout.append("DEBUG Start PWM\n")
    for index in range(12):
        row_values: list[str] = []
        for code in range(4):
            if nstarts:
                state.start_pwm[index][code] = math.log(
                    state.start_pwm[index][code] / nstarts * 4 + 1e-10
                )
            else:
                state.start_pwm[index][code] = math.log(1e-10)
            row_values.append(format_number(state.start_pwm[index][code]))
        state.stdout.append(" ".join(row_values) + " \n")
