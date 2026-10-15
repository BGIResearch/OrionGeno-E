"""Coding operations for protein evidence."""

from __future__ import annotations

from ..cds_core import first_in_frame_stop, transcript_cds_bounds
from ..codon_utils import valid_start, valid_stop
from ..sequence_utils import compat_substr
from .coding_support import (
    compute_cds_start_on_transcript,
    protein_cds_length,
    score_start,
)
from .constants import (
    CODE,
    LENGTH_FRACTION,
)
from .models import (
    CombineState,
)
from .records import (
    format_number,
)


def _fix_in_frame_stops_keep_frame(
    cds_start_on_transcript: int,
    cds_end_on_transcript: int,
    transcript_seq: str,
    state: CombineState,
) -> tuple[int, int]:
    state.stdout.append(
        f"DEBUG checking for in frame stop starting {cds_start_on_transcript} {cds_end_on_transcript}\n"
    )
    in_frame_stop = first_in_frame_stop(
        transcript_seq, cds_start_on_transcript, cds_end_on_transcript, state.gcode
    )
    # A stop at sequence offset zero leaves room to recover a downstream start.
    if in_frame_stop not in (None, 0):
        state.stdout.append(f"DEBUG found in-frame stop at {in_frame_stop} not switching frame\n")
        cds_end_on_transcript = in_frame_stop + 3
    else:
        state.stdout.append("DEBUG no in frame stop\n")
    return cds_start_on_transcript, cds_end_on_transcript


def _fix_start_stop_codon(
    cds_start_on_transcript: int,
    cds_end_on_transcript: int,
    transcript_seq: str,
    state: CombineState,
) -> tuple[int, int]:
    first_codon = compat_substr(transcript_seq, cds_start_on_transcript, 3)
    last_codon = compat_substr(transcript_seq, cds_end_on_transcript - 3, 3)
    state.stdout.append(
        "DEBUG fixing start and stop starting at "
        f"{cds_start_on_transcript} {cds_end_on_transcript} {first_codon} {last_codon}\n"
    )
    if valid_start(first_codon) and valid_stop(last_codon, state.gcode):
        start_seq = compat_substr("NNNNNN" + transcript_seq, cds_start_on_transcript, 12)
        initial_score = score_start(start_seq, state)
        state.stdout.append(
            f"DEBUG both codons are OK start_seq {start_seq} score {format_number(initial_score)}\n"
        )
        found_upstream = -1
        for index in range(cds_start_on_transcript - 3, -1, -3):
            if valid_stop(compat_substr(transcript_seq, index, 3), state.gcode):
                break
            if valid_start(compat_substr(transcript_seq, index, 3)):
                found_upstream = index
        if found_upstream > -1:
            start_seq = compat_substr("NNNNNN" + transcript_seq, found_upstream, 12)
            new_score = score_start(start_seq, state)
            state.stdout.append(
                "DEBUG found new start codon upstream at "
                f"{found_upstream} from {cds_start_on_transcript} start_seq {start_seq} "
                f"new score {format_number(new_score)}\n"
            )
            cds_start_on_transcript = found_upstream
        return cds_start_on_transcript, cds_end_on_transcript
    if valid_start(first_codon):
        start_seq = compat_substr("NNNNNN" + transcript_seq, cds_start_on_transcript, 12)
        initial_score = score_start(start_seq, state)
        state.stdout.append("DEBUG stop broken\n")
        found_stop = -1
        for index in range(cds_start_on_transcript + 3, len(transcript_seq) - 3 + 1, 3):
            codon = compat_substr(transcript_seq, index, 3)
            if valid_stop(codon, state.gcode):
                state.stdout.append(f"DEBUG found stop codon downstream at {index}, {codon}\n")
                cds_end_on_transcript = index + 3
                found_stop = index
                break
        if found_stop == -1:
            state.stdout.append("DEBUG failed to find new stop codon\n")
        start_seq = compat_substr("NNNNNN" + transcript_seq, cds_start_on_transcript, 12)
        initial_score = score_start(start_seq, state)
        state.stdout.append(f"DEBUG start_seq {start_seq} score {format_number(initial_score)}\n")
        found_upstream = -1
        for index in range(cds_start_on_transcript - 3, -1, -3):
            if valid_stop(compat_substr(transcript_seq, index, 3), state.gcode):
                break
            if valid_start(compat_substr(transcript_seq, index, 3)):
                found_upstream = index
        if found_upstream > -1:
            start_seq = compat_substr("NNNNNN" + transcript_seq, found_upstream, 12)
            new_score = score_start(start_seq, state)
            state.stdout.append(
                "DEBUG found new start codon upstream at "
                f"{found_upstream} from {cds_start_on_transcript} start_seq {start_seq} "
                f"new score {format_number(new_score)}\n"
            )
            cds_start_on_transcript = found_upstream
    elif valid_stop(last_codon, state.gcode):
        state.stdout.append("DEBUG start broken\n")
        found_upstream = -1
        score = -10000.0
        for index in range(cds_end_on_transcript - 6, -1, -3):
            if valid_stop(compat_substr(transcript_seq, index, 3), state.gcode):
                break
            if valid_start(compat_substr(transcript_seq, index, 3)):
                found_upstream = index
        if found_upstream > -1:
            start_seq = compat_substr("NNNNNN" + transcript_seq, found_upstream, 12)
            score = score_start(start_seq, state)
            cds_start_on_transcript = found_upstream
            state.stdout.append(
                f"DEBUG found start codon upstream at {cds_start_on_transcript} "
                f"start_seq {start_seq} new score {format_number(score)}\n"
            )
    else:
        state.stdout.append("DEBUG both start and stop broken\n")
        found_upstream = -1
        for index in range(cds_start_on_transcript, -1, -3):
            if valid_stop(compat_substr(transcript_seq, index, 3), state.gcode):
                break
            if valid_start(compat_substr(transcript_seq, index, 3)):
                found_upstream = index
        if found_upstream > -1:
            cds_start_on_transcript = found_upstream
            start_seq = compat_substr("NNNNNN" + transcript_seq, found_upstream, 12)
            score = score_start(start_seq, state)
            state.stdout.append(
                f"DEBUG found start codon upstream at {cds_start_on_transcript} "
                f"start_seq {start_seq} new score {format_number(score)}\n"
            )
        else:
            state.stdout.append("DEBUG failed to find start codon, looking downstream\n")
            found_downstream = -1
            for index in range(cds_start_on_transcript + 3, cds_end_on_transcript - 3, 3):
                if valid_stop(compat_substr(transcript_seq, index, 3), state.gcode):
                    break
                if valid_start(compat_substr(transcript_seq, index, 3)):
                    found_downstream = index
                    break
            if found_downstream > -1:
                start_seq = compat_substr("NNNNNN" + transcript_seq, found_downstream, 12)
                score = score_start(start_seq, state)
                state.stdout.append(
                    f"DEBUG found start codon downstream at {found_downstream} {start_seq} "
                    f"new score {format_number(score)}\n"
                )
                cds_start_on_transcript = found_downstream
            else:
                state.stdout.append("DEBUG failed to find start codon\n")
        found_stop = -1
        for index in range(cds_start_on_transcript + 3, len(transcript_seq) - 3 + 1, 3):
            codon = compat_substr(transcript_seq, index, 3)
            if valid_stop(codon, state.gcode):
                state.stdout.append(f"DEBUG found new stop codon downstream at {index}, {codon}\n")
                cds_end_on_transcript = index + 3
                found_stop = index
                break
        if found_stop == -1:
            state.stdout.append("DEBUG failed to find new stop codon\n")
    return cds_start_on_transcript, cds_end_on_transcript


def _fix_start_stop_codon_ext(
    cds_start_on_transcript: int,
    cds_end_on_transcript: int,
    transcript_seq: str,
    transcript_5pext: str,
    transcript_3pext: str,
    state: CombineState,
) -> tuple[int, int, str, str]:
    found_acceptor = 0
    found_donor = 0
    ext_length = len(transcript_5pext)
    first_codon = compat_substr(transcript_seq, cds_start_on_transcript, 3)
    last_codon = compat_substr(transcript_seq, cds_end_on_transcript - 3, 3)
    state.stdout.append(
        f"DEBUG extending start and stop starting at {cds_start_on_transcript} "
        f"{cds_end_on_transcript} {first_codon} {last_codon}\n"
    )
    state.stdout.append(f"DEBUG {transcript_5pext} {transcript_seq} {transcript_3pext}\n")
    cds_start_ext, cds_end_ext = _fix_start_stop_codon(
        cds_start_on_transcript + ext_length,
        cds_end_on_transcript + ext_length,
        transcript_5pext + transcript_seq + transcript_3pext,
        state,
    )
    state.stdout.append(f"DEBUG {cds_start_ext} {cds_end_ext} {ext_length}\n")
    if valid_start(first_codon):
        transcript_5pext = ""
        state.stdout.append(f"DEBUG no 5p extension needed {cds_start_ext}\n")
    elif cds_start_ext > ext_length - 1:
        transcript_5pext = ""
        cds_start_on_transcript = cds_start_ext - ext_length
        state.stdout.append(f"DEBUG no 5p extension {cds_start_ext}\n")
    else:
        transcript_5pext = compat_substr(transcript_5pext, cds_start_ext)
        state.stdout.append(f"DEBUG checking 5p extension {transcript_5pext}\n")
        if state.pwms_defined:
            for index in range(3, max(3, len(transcript_5pext) - 2)):
                if compat_substr(transcript_5pext, index, 2).upper() == "AG":
                    index5 = index
                    ext_seq = (transcript_5pext + transcript_seq).upper()
                    start_index = index5 - state.acceptor_length + 5
                    if start_index < 0:
                        start_index = 0
                    score_length = (
                        state.acceptor_length
                        if index5 - state.acceptor_length + 5 >= 0
                        else index5 + 5
                    )
                    score_seq = compat_substr(ext_seq, start_index, score_length)
                    if len(score_seq) < state.acceptor_length:
                        score_seq = "N" * (state.acceptor_length - len(score_seq)) + score_seq
                    state.stdout.append(
                        f"DEBUG found acceptor at {index} in {transcript_5pext}, scoring {score_seq}\n"
                    )
                    ext_score = 0.0
                    for pos in range(state.acceptor_length):
                        base = compat_substr(score_seq, pos, 1)
                        code = CODE.get(base)
                        value = (
                            state.acceptor_freq[pos][code]
                            if code is not None and pos < len(state.acceptor_freq)
                            else 0.0
                        )
                        if code is not None:
                            ext_score += value
                        state.stdout.append(f"DEBUG  {base} {format_number(value)}\n")
                    state.stdout.append(
                        f"DEBUG {index5} {score_seq} {format_number(ext_score)} {start_index}\n"
                    )
                    if ext_score > 4:
                        found_acceptor = 1
                        break
        if found_acceptor == 0:
            cds_start_on_transcript = 0
            state.stdout.append(
                f"DEBUG extend 5p {cds_start_ext} {transcript_5pext} {len(transcript_5pext)}\n"
            )
        else:
            state.stdout.append(
                f"DEBUG reject 5p {cds_start_ext} {transcript_5pext} {len(transcript_5pext)}\n"
            )
            transcript_5pext = ""
    if valid_stop(last_codon, state.gcode):
        state.stdout.append(f"DEBUG no 3p extension needed {cds_end_ext}\n")
        transcript_3pext = ""
        cds_end_on_transcript += len(transcript_5pext)
    elif cds_end_ext < ext_length + len(transcript_seq):
        transcript_3pext = ""
        state.stdout.append(f"DEBUG no 3p extension {cds_end_ext}\n")
        cds_end_on_transcript = cds_end_ext - ext_length + len(transcript_5pext)
    else:
        transcript_3pext_save = transcript_3pext
        transcript_3pext = compat_substr(
            transcript_3pext, 0, cds_end_ext - len(transcript_seq) - ext_length
        )
        state.stdout.append(f"DEBUG checking 3p extension {transcript_3pext}\n")
        if state.pwms_defined:
            ext_seq = (transcript_seq + transcript_3pext_save).upper()
            for index in range(0, max(0, len(transcript_3pext) - 3)):
                if compat_substr(transcript_3pext, index, 2).upper() == "GT":
                    index3 = index
                    score_seq = compat_substr(
                        ext_seq,
                        len(transcript_seq) + index3 - 3,
                        state.donor_length if state.donor_length < len(ext_seq) else len(ext_seq),
                    )
                    if len(score_seq) < state.donor_length:
                        score_seq += "N" * (state.donor_length - len(score_seq))
                    state.stdout.append(
                        f"DEBUG found donor at {index} in {transcript_3pext}, scoring {score_seq}\n"
                    )
                    ext_score = 0.0
                    for pos in range(state.donor_length):
                        base = compat_substr(score_seq, pos, 1)
                        code = CODE.get(base)
                        value = (
                            state.donor_freq[pos][code]
                            if code is not None and pos < len(state.donor_freq)
                            else 0.0
                        )
                        if code is not None:
                            ext_score += value
                        state.stdout.append(f"DEBUG {base} {format_number(value)}\n")
                    state.stdout.append(f"DEBUG {index3} {score_seq} {format_number(ext_score)}\n")
                    if ext_score > 3:
                        found_donor = 1
                        break
        if found_donor == 0:
            cds_end_on_transcript = cds_end_ext - ext_length + len(transcript_5pext)
            state.stdout.append(
                f"DEBUG extend 3p {cds_end_ext} {transcript_3pext} {transcript_3pext_save} "
                f"{len(transcript_3pext)}\n"
            )
        else:
            state.stdout.append(
                f"DEBUG reject 3p {cds_end_ext} {transcript_3pext} {transcript_3pext_save} "
                f"{len(transcript_3pext)}\n"
            )
            transcript_3pext = ""
            cds_end_on_transcript += len(transcript_5pext)
    return cds_start_on_transcript, cds_end_on_transcript, transcript_5pext, transcript_3pext


def _translate_cds_to_genome(
    state: CombineState,
    transcript_id: str,
    cds_start_on_transcript: int,
    cds_end_on_transcript: int,
    forward: bool,
) -> None:
    start, end = transcript_cds_bounds(
        state.transcript_gff[transcript_id],
        cds_start_on_transcript,
        cds_end_on_transcript,
        forward,
    )
    state.transcript_cds_start[transcript_id] = start
    state.transcript_cds_end[transcript_id] = end


def _update_transcript_for_extension(state: CombineState, transcript_id: str) -> None:
    if not (
        len(state.transcript_seqs_5pext_actual.get(transcript_id, "")) > 0
        or len(state.transcript_seqs_3pext_actual.get(transcript_id, "")) > 0
    ):
        return
    state.transcript_seqs[transcript_id] = (
        state.transcript_seqs_5pext_actual[transcript_id]
        + state.transcript_seqs[transcript_id]
        + state.transcript_seqs_3pext_actual[transcript_id]
    )
    fields = state.transcript_gff[transcript_id][0].split("\t")
    orientation = fields[6]
    if orientation == "+":
        if len(state.transcript_seqs_5pext_actual[transcript_id]) > 0:
            fields = state.transcript_gff[transcript_id][0].split("\t")
            fields[3] = str(int(fields[3]) - len(state.transcript_seqs_5pext_actual[transcript_id]))
            state.transcript_gff[transcript_id][0] = "\t".join(fields)
        if len(state.transcript_seqs_3pext_actual[transcript_id]) > 0:
            fields = state.transcript_gff[transcript_id][-1].split("\t")
            fields[4] = str(int(fields[4]) + len(state.transcript_seqs_3pext_actual[transcript_id]))
            state.transcript_gff[transcript_id][-1] = "\t".join(fields)
    else:
        if len(state.transcript_seqs_3pext_actual[transcript_id]) > 0:
            fields = state.transcript_gff[transcript_id][0].split("\t")
            fields[3] = str(int(fields[3]) - len(state.transcript_seqs_3pext_actual[transcript_id]))
            state.transcript_gff[transcript_id][0] = "\t".join(fields)
        if len(state.transcript_seqs_5pext_actual[transcript_id]) > 0:
            fields = state.transcript_gff[transcript_id][-1].split("\t")
            fields[4] = str(int(fields[4]) + len(state.transcript_seqs_5pext_actual[transcript_id]))
            state.transcript_gff[transcript_id][-1] = "\t".join(fields)


def process_coding_transcripts(state: CombineState) -> None:
    for transcript_id in state.transcript_cds:
        if state.transcript_class.get(transcript_id) == "NA":
            continue
        transcript_fields = state.transcript[transcript_id].split("\t")
        tstart = int(transcript_fields[3])
        protein_id = state.transcript_cds[transcript_id]
        original_name = state.original_transcript_name.get(transcript_id, "")
        state.gcode = 1 if transcript_fields[0] in state.mito_contigs else 0
        state.stdout.append(
            f"\nDEBUG protein {protein_id} transcript {transcript_id} {original_name} "
            f"length {len(state.transcript_seqs.get(transcript_id, ''))}\n"
        )
        state.stdout.append(
            f"DEBUG examining protein {protein_id} {state.protein_start[protein_id]} {state.protein_end[protein_id]}\n"
        )
        forward = state.transcript_ori.get(transcript_id) == "+"
        if forward:
            state.stdout.append("DEBUG computing CDS start and stop position on the transcript\n")
        cds_start_on_transcript = compute_cds_start_on_transcript(state, transcript_id, forward)
        cds_length = protein_cds_length(state, protein_id)
        cds_end_on_transcript = cds_start_on_transcript + cds_length
        td_start = state.transcript_cds_start_on_transcript.get(transcript_id, "")
        td_stop = state.transcript_cds_stop_on_transcript.get(transcript_id, "")
        transcript_seq = state.transcript_seqs[transcript_id]
        state.stdout.append(
            f"DEBUG start_cds {cds_start_on_transcript} end_cds {cds_end_on_transcript} "
            f"from transdecoder {td_start} {td_stop} transcript length {len(transcript_seq)}\n"
        )
        if (
            transcript_id in state.transcript_cds_start_on_transcript
            and transcript_id in state.transcript_cds_stop_on_transcript
        ):
            cds_start_on_transcript = state.transcript_cds_start_on_transcript[transcript_id]
            cds_end_on_transcript = state.transcript_cds_stop_on_transcript[transcript_id]
            cds_length = cds_end_on_transcript - cds_start_on_transcript
        # Boundary clipping must not lower the minimum acceptable coding length.
        cds_length_original = cds_length
        if (cds_start_on_transcript < 0 or cds_start_on_transcript > len(transcript_seq)) and (
            cds_end_on_transcript < 0 or cds_end_on_transcript > len(transcript_seq)
        ):
            state.transcript_class[transcript_id] = "NA"
            continue
        if cds_start_on_transcript < 0 or cds_start_on_transcript > len(transcript_seq):
            cds_start_on_transcript = cds_end_on_transcript % 3
            cds_length = cds_end_on_transcript - cds_start_on_transcript
            state.transcript_cds_modified[transcript_id] = 1
        elif cds_end_on_transcript < 0 or cds_end_on_transcript > len(transcript_seq):
            cds_end_on_transcript = (
                len(transcript_seq) - (len(transcript_seq) - cds_start_on_transcript) % 3
            )
            cds_length = cds_end_on_transcript - cds_start_on_transcript
            state.transcript_cds_modified[transcript_id] = 1
        state.stdout.append(
            f"DEBUG start_cds {cds_start_on_transcript} end_cds {cds_end_on_transcript} "
            f"transcript length {len(transcript_seq)}\n"
        )
        if transcript_id.endswith("_EXTERNAL") or original_name.endswith("_EXTERNAL"):
            state.transcript_cds_start_codon[transcript_id] = compat_substr(
                transcript_seq, cds_start_on_transcript, 3
            )
            state.transcript_cds_end_codon[transcript_id] = compat_substr(
                transcript_seq, cds_end_on_transcript - 3, 3
            )
            continue
        if cds_length % 3 > 0:
            state.stdout.append(
                f"DEBUG CDS length {cds_length} not divisible by 3, possible frameshift, adjusting "
            )
            state.transcript_cds_modified[transcript_id] = 1
            if (
                valid_start(compat_substr(transcript_seq, cds_start_on_transcript, 3))
                and cds_start_on_transcript >= 0
            ):
                state.stdout.append("end\n")
                cds_length -= cds_length % 3
            elif valid_stop(
                compat_substr(transcript_seq, cds_start_on_transcript + cds_length - 3, 3),
                state.gcode,
            ) and cds_start_on_transcript + cds_length < len(transcript_seq):
                cds_start_on_transcript += cds_length % 3
                cds_length -= cds_length % 3
                state.stdout.append("beginning\n")
            else:
                state.transcript_class[transcript_id] = "NA"
                continue
        cds_end_on_transcript = cds_start_on_transcript + cds_length
        cds_start_original = cds_start_on_transcript
        cds_end_original = cds_end_on_transcript
        first_codon = compat_substr(transcript_seq, cds_start_on_transcript, 3)
        last_codon = compat_substr(transcript_seq, cds_end_on_transcript - 3, 3)
        state.stdout.append(
            f"DEBUG {first_codon} {last_codon} start_cds {cds_start_on_transcript} "
            f"end_cds {cds_end_on_transcript} protein {protein_id} transcript {transcript_id} "
            f"cds_length {cds_length} transcript length {len(transcript_seq)} tstart {tstart} "
            f"pstart {state.transcript_cds_start[transcript_id]} pend {state.transcript_cds_end[transcript_id]} "
            f"tori {state.transcript_ori.get(transcript_id, '')}\n"
        )
        cds_start_on_transcript, cds_end_on_transcript = _fix_in_frame_stops_keep_frame(
            cds_start_original, cds_end_original, transcript_seq, state
        )
        cds_start_fix, cds_end_fix = _fix_start_stop_codon(
            cds_start_on_transcript, cds_end_on_transcript, transcript_seq, state
        )
        first_codon = compat_substr(transcript_seq, cds_start_fix, 3)
        last_codon = compat_substr(transcript_seq, cds_end_fix - 3, 3)
        state.stdout.append(f"DEBUG fix codons {first_codon} {last_codon}\n")
        if (
            len(state.transcript_seqs_5pext.get(transcript_id, "")) == state.ext_length
            and len(state.transcript_seqs_3pext.get(transcript_id, "")) == state.ext_length
            and (
                cds_end_fix - cds_start_fix < cds_length_original * LENGTH_FRACTION
                or not valid_start(first_codon)
                or not valid_stop(last_codon, state.gcode)
            )
        ):
            state.stdout.append("DEBUG attempting extension\n")
            (
                cds_start_on_transcript,
                cds_end_on_transcript,
                state.transcript_seqs_5pext_actual[transcript_id],
                state.transcript_seqs_3pext_actual[transcript_id],
            ) = _fix_start_stop_codon_ext(
                cds_start_on_transcript,
                cds_end_on_transcript,
                transcript_seq,
                state.transcript_seqs_5pext.get(transcript_id, ""),
                state.transcript_seqs_3pext.get(transcript_id, ""),
                state,
            )
        else:
            state.stdout.append("DEBUG no need to extend\n")
            cds_start_on_transcript = cds_start_fix
            cds_end_on_transcript = cds_end_fix
            state.transcript_seqs_5pext_actual[transcript_id] = ""
            state.transcript_seqs_3pext_actual[transcript_id] = ""
        _update_transcript_for_extension(state, transcript_id)
        transcript_seq = state.transcript_seqs[transcript_id]
        if cds_end_on_transcript - cds_start_on_transcript < cds_length_original * LENGTH_FRACTION:
            state.stdout.append(
                f"DEBUG too short can't fix {first_codon} {last_codon} start_cds {cds_start_on_transcript} "
                f"end_cds {cds_end_on_transcript} {cds_length}\n"
            )
            state.transcript_class[transcript_id] = "NA"
            continue
        _translate_cds_to_genome(
            state, transcript_id, cds_start_on_transcript, cds_end_on_transcript, forward
        )
        first_codon = compat_substr(transcript_seq, cds_start_on_transcript, 3)
        last_codon = compat_substr(transcript_seq, cds_end_on_transcript - 3, 3)
        cds_length = cds_end_on_transcript - cds_start_on_transcript
        if valid_start(first_codon):
            state.transcript_cds_start_codon[transcript_id] = first_codon
        if valid_stop(last_codon, state.gcode):
            state.transcript_cds_end_codon[transcript_id] = last_codon
        original_start, original_end = state.transcript_original_bounds.get(
            transcript_id, (int(transcript_fields[3]), int(transcript_fields[4]))
        )
        if (
            original_start > state.transcript_cds_end[transcript_id]
            or original_end < state.transcript_cds_start[transcript_id]
        ):
            state.transcript_class[transcript_id] = "NA"
        if state.output_partial:
            if (
                state.transcript_cds_start_codon[transcript_id] == "MISSING"
                and state.transcript_cds_end_codon[transcript_id] == "MISSING"
            ):
                state.transcript_class[transcript_id] = "NA"
        else:
            if (
                state.transcript_cds_start_codon[transcript_id] == "MISSING"
                or state.transcript_cds_end_codon[transcript_id] == "MISSING"
            ):
                state.transcript_class[transcript_id] = "NA"
        if (
            not any(code in state.transcript_class[transcript_id] for code in ("j", "=", "k"))
            and state.transcript_cds_modified.get(transcript_id, 0)
            and cds_length < LENGTH_FRACTION * len(transcript_seq)
        ):
            state.transcript_class[transcript_id] = "NA"
        state.stdout.append(
            f"DEBUG {first_codon} {last_codon} start_cds {cds_start_on_transcript} "
            f"end_cds {cds_end_on_transcript} protein {protein_id} transcript {transcript_id} "
            f"cds_length {cds_length} transcript length {len(transcript_seq)} tstart {tstart} "
            f"pstart {state.transcript_cds_start[transcript_id]} pend {state.transcript_cds_end[transcript_id]} "
            f"tori {state.transcript_ori.get(transcript_id, '')} class {state.transcript_class[transcript_id]}\n"
        )
