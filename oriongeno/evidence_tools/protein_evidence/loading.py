"""Loading operations for protein evidence."""

from __future__ import annotations

import re
from collections.abc import Iterable

from ...annotation_io import parse_attributes
from ..cds_core import finalize_annotated_transcript, load_protein_cds
from ..gff_annotation_tools import iter_raw_protein_alignment_quality
from .domain_evidence import verify_domain_protein_sequence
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


def _catalog_target_matches(protein_id: str, record: str, target: str, seqid: str) -> bool:
    attributes = parse_attributes(record.split("\t")[8])
    explicit = attributes.get("Target", "").split()
    if explicit:
        return explicit[0] == target
    if attributes.get("protein_id"):
        return attributes["protein_id"] == target
    if protein_id == target:
        return True
    prefix = f"{target}:{seqid.replace(';', '_')}:"
    return protein_id.startswith(prefix) and re.fullmatch(r"\d+(?:\.5)?", protein_id[len(prefix):]) is not None


def load_raw_protein_alignment_quality(
    lines: Iterable[str], state: CombineState, *, source: str = "<memory>"
) -> None:
    catalog = {}
    for protein_id, cds_lines in state.protein_cds.items():
        record = state.protein.get(protein_id, "").split("\t")
        if len(record) < 9:
            continue
        cds_fields = [line.split("\t") for line in cds_lines]
        if not cds_fields or any(len(fields) < 9 or fields[0] != record[0] or fields[6] != record[6] for fields in cds_fields):
            continue
        chain = tuple(sorted((int(fields[3]), int(fields[4])) for fields in cds_fields))
        catalog.setdefault((record[0], record[6], chain), []).append(protein_id)
    matched = 0
    for raw in iter_raw_protein_alignment_quality(lines, source=source):
        candidates = catalog.get((raw.seqid, raw.strand, raw.cds_coords), ())
        for protein_id in candidates:
            if not _catalog_target_matches(protein_id, state.protein[protein_id], raw.target, raw.seqid):
                continue
            metadata = dict(raw.metadata)
            metadata.update({
                "match_status": "exact_target_seqid_strand_cds_chain",
                "target": raw.target, "seqid": raw.seqid, "strand": raw.strand,
                "cds_coords": raw.cds_coords, "raw_cds_phases": raw.cds_phases,
                "catalog_cds_phases": tuple(fields[7] for fields in sorted((line.split("\t") for line in state.protein_cds[protein_id]), key=lambda fields: (int(fields[3]), int(fields[4])))),
            })
            provenance = {key: metadata[key] for key in ("source", "raw_line", "raw_alignment_id", "raw_target")}
            previous = state.protein_alignment_quality.get(protein_id)
            if previous is not None:
                metadata["provenance"] = list(previous.get("provenance", [])) + [provenance]
                metric_keys = ("conservative_identity", "query_coverage", "frameshifts", "stops")
                detail_conflict = any(
                    (previous.get("paf") or {}).get(key) != (metadata.get("paf") or {}).get(key)
                    for key in ("cg", "cs")
                )
                if any(previous.get(key) != metadata[key] for key in metric_keys) or detail_conflict or previous.get("match_status") == "conflicting_raw_quality":
                    metadata["raw_quality_alternatives"] = list(previous.get("raw_quality_alternatives", [{key: previous.get(key) for key in metric_keys}])) + [{key: metadata[key] for key in metric_keys}]
                    for key in metric_keys:
                        known = [value for value in (previous.get(key), metadata[key]) if value is not None]
                        metadata[key] = max(known) if key in ("frameshifts", "stops") and known else None
                    metadata["quality_status"] = "defective" if any(metadata[key] is not None and metadata[key] > 0 for key in ("frameshifts", "stops")) else "unknown"
                    metadata["eligibility"] = "ineligible" if metadata["quality_status"] == "defective" else "unknown"
                    metadata["match_status"] = "conflicting_raw_quality"
                    metadata["fail_reasons"] = ["conflicting_raw_quality"]
                    metadata["missing_fields"] = [key for key in metric_keys if metadata[key] is None]
                    metadata["global_quality_status"] = "unknown"
                    metadata["defect_status"] = (
                        "defective" if any(metadata[key] is not None and metadata[key] > 0 for key in ("frameshifts", "stops"))
                        else "clear" if all(metadata[key] == 0 for key in ("frameshifts", "stops"))
                        else "unknown"
                    )
            else:
                metadata["provenance"] = [provenance]
                matched += 1
            state.protein_alignment_quality[protein_id] = metadata
            state.protein_alignment_layers.pop(protein_id, None)
    state.stdout.append(f"DEBUG raw protein alignment quality source={source} matched_catalog_models={matched}\n")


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
    if (
        transcript_id in state.transcript
        and state.transcript_source.get(transcript_id) == "StringTie"
        and state.transcript_class.get(transcript_id) != "NA"
        and exons
    ):
        original_name = state.original_transcript_name.get(transcript_id, "")
        if not any(
            identifier.endswith("_EXTERNAL")
            for identifier in (transcript_id, original_name)
        ):
            record = state.transcript[transcript_id]
            attributes = parse_attributes(record.split("\t")[8])
            locus = state.reassign_locus.get(
                transcript_id, attributes.get("xloc", attributes.get("geneID", ""))
            )
            state.coding_rna_originals[transcript_id] = (record, list(exons), locus)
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
    target = ""
    sequence = []
    for raw_line in lines:
        line = raw_line.rstrip("\n")
        if not line.startswith(">"):
            if target in state.protein_domain_evidence:
                sequence.append(line.strip())
            continue
        if target in state.protein_domain_evidence:
            verify_domain_protein_sequence(state, target, "".join(sequence))
        parts = line[1:].split()
        target = parts[0] if parts else ""
        sequence = []
        if len(parts) > 1:
            note = (
                "_".join(parts[1:])
                .replace(";", "_")
                .replace("=", "_")
                .replace("%", "_")
                .replace("&", "_")
            )
            state.protein_func[parts[0]] = note
    if target in state.protein_domain_evidence:
        verify_domain_protein_sequence(state, target, "".join(sequence))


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
