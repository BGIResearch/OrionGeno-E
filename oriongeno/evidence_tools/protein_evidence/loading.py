"""Loading operations for protein evidence."""

from __future__ import annotations

from collections.abc import Iterable

from ...annotation_io import parse_attributes
from ..cds_core import finalize_annotated_transcript, load_protein_cds
from .models import (
    CombineState,
)
from .records import (
    append_key_string,
)


def load_protein_cds_into_state(lines: Iterable[str], state: CombineState) -> None:
    index = load_protein_cds(lines)
    state.protein.update(index.records)
    state.protein_cds.update(index.cds_lines)
    state.protein_start.update(index.starts)
    state.protein_end.update(index.ends)


def load_loci(lines: Iterable[str] | None, state: CombineState) -> None:
    if lines is None:
        return
    for raw_line in lines:
        line = raw_line.rstrip("\n")
        if not line:
            continue
        parts = line.split()
        if len(parts) < 2:
            continue
        locus, transcripts = parts[0], parts[1]
        for transcript in transcripts.split(","):
            if transcript:
                state.reassign_locus[transcript] = locus


def load_names(lines: Iterable[str] | None, state: CombineState) -> None:
    if lines is None:
        return
    for raw_line in lines:
        line = raw_line.rstrip("\n")
        if not line:
            continue
        parts = line.split()
        if len(parts) >= 2:
            state.original_transcript_name[parts[0]] = parts[1]


def _finalize_annotated_transcript(
    state: CombineState,
    transcript_id: str,
    exons: list[str],
    transcript_ori: str,
    final_record: bool,
) -> None:
    finalize_annotated_transcript(
        transcript_id,
        exons,
        transcript=state.transcript,
        transcript_u=state.transcript_u,
        transcript_cds=state.transcript_cds,
        protein_cds=state.protein_cds,
        protein_starts=state.protein_start,
        protein_ends=state.protein_end,
        transcript_gff=state.transcript_gff,
        transcript_gff_u=state.transcript_gff_u,
        transcript_orientations=state.transcript_ori,
        orientation=transcript_ori,
        output=state.stdout,
        final_record=final_record,
        keep_unclassified=lambda _is_final, values: bool(values),
        updated_message=lambda current_id: (
            f"DEBUG updated transcript {state.transcript[current_id]} "
            f"{state.transcript_class.get(current_id, '')} "
            f"{state.transcript_cds.get(current_id, '')}\n"
        ),
    )


def load_annotated(lines: Iterable[str], state: CombineState) -> None:
    exons: list[str] = []
    transcript_id = ""
    transcript_ori = ""
    for raw_line in lines:
        line = raw_line.rstrip("\n")
        fields = line.split("\t")
        if len(fields) < 9:
            continue
        attributes = parse_attributes(fields[8])
        if fields[2] == "transcript":
            _finalize_annotated_transcript(
                state, transcript_id, exons, transcript_ori, final_record=False
            )
            exons = []
            transcript_id = attributes.get("ID", "")
            tstart = int(fields[3])
            tend = int(fields[4])
            transcript_ori = fields[6]
            class_code = attributes.get("class_code", "")[:1]
            prot_id = attributes.get("cmp_ref", "")
            container = attributes.get("contained_in", "")
            loc_id = attributes.get("xloc", attributes.get("geneID", ""))
            if fields[1] == "EvidenceP" and transcript_id.endswith("_EXTERNAL"):
                prot_id = transcript_id
            if transcript_id in state.reassign_locus:
                loc_id = state.reassign_locus[transcript_id]
            state.stdout.append(
                f"DEBUG loaded transcript {transcript_id} protein {prot_id} class {class_code} locus {loc_id}\n"
            )
            if any(code in class_code for code in "iyuox"):
                state.transcript_u[transcript_id] = line
                append_key_string(state.transcripts_only_loci, loc_id, transcript_id)
            elif (
                prot_id.endswith("_EXTERNAL") and any(code in class_code for code in "k=")
            ) or not prot_id.endswith("_EXTERNAL"):
                state.transcript[transcript_id] = line
                state.transcript_original_bounds[transcript_id] = (tstart, tend)
                if prot_id not in state.protein:
                    raise RuntimeError(
                        f"Protein {prot_id} is not defined for protein coding transcript {transcript_id}"
                    )
                state.transcript_cds[transcript_id] = prot_id
                state.transcript_source[transcript_id] = fields[1]
                state.transcript_contained[transcript_id] = 1 if "contained_in=" in fields[8] else 0
                state.transcript_cds_start[transcript_id] = state.protein_start[prot_id]
                state.transcript_cds_start_codon[transcript_id] = "MISSING"
                state.transcript_cds_end[transcript_id] = state.protein_end[prot_id]
                state.transcript_cds_end_codon[transcript_id] = "MISSING"
                state.transcript_class[transcript_id] = class_code
                append_key_string(state.transcripts_cds_loci, loc_id, transcript_id)
                state.transcript_cds_modified[transcript_id] = 0
                state.stdout.append(
                    f"DEBUG transcript {transcript_id} start {tstart} end {tend} "
                    f"CDS start {state.protein_start[prot_id]} end {state.protein_end[prot_id]}\n"
                )
                original_name = state.original_transcript_name.get(transcript_id, "")
                discard_contained = (
                    state.transcript_contained[transcript_id]
                    and not (
                        transcript_id.endswith("_EXTERNAL") or original_name.endswith("_EXTERNAL")
                    )
                    and not (fields[1] == "EvidenceP" and container.startswith(("MSTRG", "STRG")))
                    and state.discard_contains
                )
                if discard_contained:
                    state.stdout.append(
                        f"DEBUG ignoring contained transcript {fields[8]} contained in {container}\n"
                    )
                    state.transcript_class[transcript_id] = "NA"
        elif fields[2] == "exon":
            if transcript_id in state.transcript or transcript_id in state.transcript_u:
                exons.append(line)
    _finalize_annotated_transcript(state, transcript_id, exons, transcript_ori, final_record=True)


def load_genome_into_state(lines: Iterable[str], state: CombineState) -> None:
    from ..fasta_io import load_genome

    state.genome_seqs.update(load_genome(lines))


def load_protein_functions(lines: Iterable[str] | None, state: CombineState) -> None:
    if lines is None:
        return
    for raw_line in lines:
        line = raw_line.rstrip("\n")
        if not line.startswith(">"):
            continue
        parts = line[1:].split()
        if len(parts) > 1:
            note = (
                "_".join(parts[1:])
                .replace(";", "_")
                .replace("=", "_")
                .replace("%", "_")
                .replace("&", "_")
            )
            state.protein_func[parts[0]] = note


def load_transdecoder(lines: Iterable[str] | None, state: CombineState) -> None:
    state.stdout.append("DEBUG Loading CDS start/stop coordinates from OrionGeno ORF predictor\n")
    if lines is None:
        return
    for raw_line in lines:
        line = raw_line.rstrip("\n")
        if not line:
            continue
        parts = line.split()
        if len(parts) < 3:
            continue
        gene_id, cds_start, cds_stop = parts[0], int(parts[1]), int(parts[2])
        state.transcript_cds_start_on_transcript[gene_id] = cds_start
        state.transcript_cds_stop_on_transcript[gene_id] = cds_stop
        state.transcript_cds_modified[gene_id] = 1


def _read_pwm_matrix(iterator: Iterable[str], terminator: str) -> list[list[float]]:
    matrix: list[list[float]] = []
    for raw_line in iterator:
        if terminator in raw_line:
            break
        values = raw_line.strip().split()
        if not values:
            continue
        row = [float(values[index]) if index < len(values) else 0.0 for index in range(4)]
        row.append(0.0)
        matrix.append(row)
    return matrix


def load_pwms(lines: Iterable[str] | None, state: CombineState) -> None:
    if lines is None:
        state.ext_length = 0
        state.pwms_defined = False
        return
    state.pwms_defined = True
    state.stdout.append("DEBUG Loading PWMs\n")
    iterator = iter(lines)
    first_line = next(iterator, "")
    if not first_line.startswith("zoeHMM"):
        return
    for raw_line in iterator:
        line = raw_line.rstrip("\n")
        if line.startswith("Donor 0HMM"):
            state.donor_freq = _read_pwm_matrix(iterator, "NN TRM")
            state.donor_length = len(state.donor_freq)
        elif line.startswith("Acceptor 0HMM"):
            state.acceptor_freq = _read_pwm_matrix(iterator, "NN TRM")
            state.acceptor_length = len(state.acceptor_freq)
        elif line.startswith("Start"):
            _read_pwm_matrix(iterator, "NNN TRM")


def load_mito(lines: Iterable[str] | None, state: CombineState) -> None:
    if lines is None:
        return
    for raw_line in lines:
        line = raw_line.rstrip("\n")
        if line:
            state.mito_contigs.add(line)
