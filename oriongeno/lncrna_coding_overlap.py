"""Separate local coding overlap from RNA-linked, frame-consistent conflicts."""

from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import defaultdict
from dataclasses import dataclass
import math

from .annotation_io import parse_attributes
from .evidence_tools.protein_evidence.candidate_retry import protein_quality
from .evidence_tools.sequence_utils import reverse_complement


@dataclass(frozen=True)
class CodingOverlapEvidence:
    same_exon_nt: int = 0
    antisense_exon_nt: int = 0
    same_cds_nt: int = 0
    same_utr_only_nt: int = 0
    blocking_reasons: tuple[str, ...] = ()
    warnings: tuple[str, ...] = ()
    partners: tuple[dict[str, object], ...] = ()


def _merged(intervals):
    result = []
    for start, end in sorted(set(intervals)):
        if result and start <= result[-1][1] + 1:
            result[-1] = (result[-1][0], max(end, result[-1][1]))
        else:
            result.append((start, end))
    return tuple(result)


def _overlap(exons, intervals):
    total = 0
    for start, end in exons:
        left = max(0, bisect_right(intervals, (start, math.inf)) - 1)
        right = bisect_right(intervals, (end, math.inf))
        total += sum(
            max(0, min(end, other_end) - max(start, other_start) + 1)
            for other_start, other_end in intervals[left:right]
        )
    return total


def _intervals(lines):
    return tuple(sorted(
        (int(fields[3]), int(fields[4]))
        for line in lines if len(fields := line.split("\t")) == 9
    ))


def _compatible(first, second):
    if not first or not second:
        return False
    junctions = {(left[1], right[0]) for left, right in zip(first, first[1:])}
    return all(
        any(start <= left <= right <= end for start, end in first)
        for left, right in second
    ) and all((left[1], right[0]) in junctions for left, right in zip(second, second[1:]))


def _related_cds(first, second):
    if not first or len(first) != len(second):
        return False
    return all(max(start, left) <= min(end, right) for (start, end), (left, right) in zip(first, second)) and all(
        left[1] == other_left[1] and right[0] == other_right[0]
        for left, right, other_left, other_right in zip(first, first[1:], second, second[1:])
    )


def _sequence(genome, intervals, strand):
    if not intervals or not all(1 <= start <= end <= len(genome) for start, end in intervals):
        return ""
    sequence = "".join(genome[start - 1:end] for start, end in intervals).upper()
    return reverse_complement(sequence) if strand == "-" else sequence


def _complete_orf(sequence):
    return bool(
        len(sequence) >= 6 and len(sequence) % 3 == 0 and not set(sequence) - set("ACGT")
        and sequence.startswith("ATG") and sequence[-3:] in {"TAA", "TAG", "TGA"}
        and all(sequence[offset:offset + 3] not in {"TAA", "TAG", "TGA"}
                for offset in range(0, len(sequence) - 3, 3))
    )


def _phase_compatible(cds, phases, strand):
    length = 0
    for interval in sorted(cds, reverse=strand == "-"):
        phase = phases.get(interval, ".")
        if phase != "." and phase != str((-length) % 3):
            return False
        length += interval[1] - interval[0] + 1
    return True


def _projection(rna_exons, cds, strand):
    rna_segments = []
    offset = 0
    for start, end in sorted(rna_exons, reverse=strand == "-"):
        rna_segments.append((start, end, offset))
        offset += end - start + 1
    projected = []
    cds_offset = 0
    for start, end in sorted(cds, reverse=strand == "-"):
        for left, right, rna_offset in rna_segments:
            begin, finish = max(start, left), min(end, right)
            if begin > finish:
                continue
            if strand == "-":
                coding_begin, rna_begin = cds_offset + end - finish, rna_offset + right - finish
            else:
                coding_begin, rna_begin = cds_offset + begin - start, rna_offset + begin - left
            length = finish - begin + 1
            projected.append((coding_begin, coding_begin + length, rna_begin, rna_begin + length))
        cds_offset += end - start + 1
    projected.sort()
    contiguous = bool(projected) and all(
        first[1] == second[0] and first[3] == second[2]
        for first, second in zip(projected, projected[1:])
    )
    return projected, contiguous


def _quality(metadata):
    metadata = metadata or {}
    quality = dict(metadata)
    values = {}
    for key in ("conservative_identity", "query_coverage", "frameshifts", "stops"):
        try:
            value = float(metadata[key])
            values[key] = value if math.isfinite(value) and value >= 0 else None
        except (KeyError, TypeError, ValueError):
            values[key] = None
    quality.update(values)
    status = str(metadata.get("quality_status", "unknown"))
    if any(values[key] is not None and values[key] > 0 for key in ("frameshifts", "stops")):
        status = "defective"
    elif any(value is None for value in values.values()):
        status = "unknown"
    elif values["conservative_identity"] > 1 or values["query_coverage"] > 1:
        status = "unknown"
    elif values["conservative_identity"] < 0.8 or values["query_coverage"] < 0.8:
        status = "weak"
    elif status not in {"strong", "weak", "defective", "unknown"}:
        status = "unknown"
    quality["quality_status"] = status
    return quality


class CodingOverlapIndex:
    """Index successful coding models without transferring their labels to neighbors."""

    def __init__(self, state, coding_blocks):
        self.state = state
        self.members = defaultdict(list)
        self.starts = {}
        self.maximum_ends = {}
        self.exon_union = {}
        self.cds_union = {}
        self.proteins = defaultdict(list)
        self.source_proteins = defaultdict(set)
        self.sequence_cache = {}
        self.support_cache = {}
        for protein_id, record in state.protein.items():
            fields = record.split("\t")
            if len(fields) == 9:
                self.proteins[(fields[0], fields[6], protein_id.split(":")[0])].append(protein_id)
        for transcript_id, protein_id in state.transcript_cds.items():
            source = state.original_transcript_name.get(transcript_id, transcript_id)
            self.source_proteins[source].add(protein_id)
        models = {}
        children = defaultdict(list)
        all_exons = defaultdict(list)
        all_cds = defaultdict(list)
        for block in coding_blocks:
            for line in block.splitlines():
                fields = line.split("\t")
                if len(fields) != 9:
                    continue
                attributes = parse_attributes(fields[8])
                if fields[2] in {"mRNA", "transcript"}:
                    identifier = attributes.get("ID", "")
                    if identifier:
                        models[identifier] = {
                            "id": identifier, "seqid": fields[0], "strand": fields[6],
                            "attributes": attributes, "start": int(fields[3]), "end": int(fields[4]),
                        }
                elif fields[2] in {"exon", "CDS"}:
                    group = (fields[0], fields[6])
                    interval = (int(fields[3]), int(fields[4]))
                    all_exons[group].append(interval)
                    if fields[2] == "CDS":
                        all_cds[group].append(interval)
                    for parent in attributes.get("Parent", "").split(","):
                        children[parent].append(fields)
        for identifier, model in models.items():
            features = children[identifier]
            cds = tuple(sorted(set((int(fields[3]), int(fields[4])) for fields in features if fields[2] == "CDS")))
            model["cds"] = cds
            model["exons"] = _merged(
                [(int(fields[3]), int(fields[4])) for fields in features if fields[2] == "exon"] + list(cds)
            )
            model["phases"] = {(int(fields[3]), int(fields[4])): fields[7] for fields in features if fields[2] == "CDS"}
            if model["exons"]:
                model["start"], model["end"] = model["exons"][0][0], model["exons"][-1][1]
                self.members[(model["seqid"], model["strand"])].append(model)
        for group, members in self.members.items():
            members.sort(key=lambda model: (model["start"], model["id"]))
            self.starts[group] = [model["start"] for model in members]
            maximum = 0
            ends = []
            for model in members:
                maximum = max(maximum, model["end"])
                ends.append(maximum)
            self.maximum_ends[group] = ends
        self.exon_union = {group: _merged(intervals) for group, intervals in all_exons.items()}
        self.cds_union = {group: _merged(intervals) for group, intervals in all_cds.items()}

    def _protein_support(self, model):
        if model["id"] in self.support_cache:
            return self.support_cache[model["id"]]
        attributes = model["attributes"]
        accession = attributes.get("EvidenceProteinID", "").split(":")[0]
        source = attributes.get("EvidenceTranscriptID", "")
        if not accession or accession.startswith(("XLOC_", "RLOC_", "MSTRG", "STRG")):
            return "", _quality({})
        group = (model["seqid"], model["strand"], accession)
        selected = self.source_proteins.get(source, set())
        candidates = []
        for protein_id in self.proteins.get(group, []):
            raw_cds = _intervals(self.state.protein_cds.get(protein_id, []))
            if (protein_id in selected and _related_cds(raw_cds, model["cds"])) or raw_cds == model["cds"]:
                candidates.append(protein_id)
        qualities = getattr(self.state, "protein_alignment_quality", {})
        ranked = sorted(
            ((protein_id, _quality({
                **(qualities.get(protein_id) or {}),
                **protein_quality(self.state.protein[protein_id], qualities.get(protein_id)),
            })) for protein_id in candidates),
            key=lambda pair: ({"strong": 0, "defective": 1, "unknown": 2, "weak": 3}[pair[1]["quality_status"]], pair[0]),
        )
        support = ranked[0] if ranked else ("", _quality({}))
        self.support_cache[model["id"]] = support
        return support

    def _partner(self, model, exons, sequence):
        cds = model["cds"]
        strand = model["strand"]
        attributes = model["attributes"]
        protein_id, quality = self._protein_support(model)
        if model["id"] not in self.sequence_cache:
            self.sequence_cache[model["id"]] = _sequence(self.state.genome_seqs.get(model["seqid"], ""), cds, strand)
        coding_sequence = self.sequence_cache[model["id"]]
        frame_valid = _phase_compatible(cds, model["phases"], strand) and _complete_orf(coding_sequence)
        valid_rna = len(sequence) == sum(end - start + 1 for start, end in exons) and not set(sequence) - set("ACGT")
        projection, contiguous = _projection(exons, cds, strand)
        full = bool(
            valid_rna and frame_valid and _compatible(exons, cds) and contiguous and projection
            and sequence[projection[0][2]:projection[-1][3]] == coding_sequence
        )
        partial_nt = 0
        if valid_rna and projection and frame_valid and contiguous and projection[0][0] == 0:
            begin, finish = projection[0][2], projection[-1][3]
            covered = projection[-1][1]
            tail = sequence[begin:finish]
            if (
                3 <= covered < len(coding_sequence) and finish == len(sequence)
                and tail == coding_sequence[:covered] and tail.startswith("ATG")
                and not set(tail) - set("ACGT")
                and all(tail[offset:offset + 3] not in {"TAA", "TAG", "TGA"}
                        for offset in range(0, len(tail) - 2, 3))
            ):
                partial_nt = covered
        external = bool(protein_id) and quality["quality_status"] == "strong"
        rna_linked = attributes.get("Evidence") == "complete"
        conflict = "full" if full and external else "partial" if partial_nt and external and rna_linked else ""
        exon_overlap = _overlap(exons, model["exons"])
        cds_overlap = _overlap(exons, _merged(cds))
        return {
            "coding_model_id": model["id"], "coding_source_id": attributes.get("EvidenceTranscriptID", ""),
            "protein_id": attributes.get("EvidenceProteinID", "").split(":")[0],
            "alignment_model_id": protein_id, "evidence_type": attributes.get("Evidence", ""),
            "exon_overlap_nt": exon_overlap, "CDS_overlap_nt": cds_overlap,
            "UTR_only_overlap_nt": exon_overlap - cds_overlap,
            "CDS_nt": sum(end - start + 1 for start, end in cds),
            "CDS_coordinates": [list(interval) for interval in cds], "quality": quality,
            "RNA_linked": rna_linked, "CDS_frame_valid": frame_valid,
            "full_CDS_compatible": full, "partial_prefix_nt": partial_nt,
            "partial_prefix_complete_aa": partial_nt // 3, "conflict_kind": conflict,
        }

    def inspect(self, seqid, strand, exons, sequence):
        exons = _merged(exons)
        sequence = sequence.upper()
        group = (seqid, strand)
        opposite = (seqid, "+" if strand == "-" else "-")
        same_exon = _overlap(exons, self.exon_union.get(group, ()))
        antisense = _overlap(exons, self.exon_union.get(opposite, ())) if strand in {"+", "-"} else 0
        same_cds = _overlap(exons, self.cds_union.get(group, ()))
        if not exons or group not in self.members or not same_exon:
            warnings = (
                ("same_strand_local_CDS_overlap",) if same_cds
                else ("same_strand_coding_UTR_only_overlap",) if same_exon else ()
            )
            return CodingOverlapEvidence(same_exon, antisense, same_cds, same_exon - same_cds, warnings=warnings)
        left = bisect_left(self.maximum_ends[group], exons[0][0])
        right = bisect_right(self.starts[group], exons[-1][1])
        partners = tuple(
            self._partner(model, exons, sequence)
            for model in self.members[group][left:right] if _overlap(exons, model["exons"])
        )
        blockers = []
        warnings = []
        for partner in partners:
            kind = partner["conflict_kind"]
            if kind:
                blockers.append(f"same_strand_{kind}_CDS_coding_conflict")
            elif partner["CDS_overlap_nt"]:
                warnings.append("same_strand_local_CDS_overlap")
                if partner["protein_id"] and not partner["protein_id"].startswith(("XLOC_", "RLOC_", "MSTRG", "STRG")):
                    quality = partner["quality"]["quality_status"]
                    if quality != "strong":
                        warnings.append(f"coding_overlap_protein_quality_{quality}")
            else:
                warnings.append("same_strand_coding_UTR_only_overlap")
        if same_cds and not any(partner["CDS_overlap_nt"] for partner in partners):
            warnings.append("same_strand_local_CDS_overlap")
        elif same_exon and not partners:
            warnings.append("same_strand_coding_UTR_only_overlap")
        return CodingOverlapEvidence(
            same_exon, antisense, same_cds, same_exon - same_cds,
            tuple(dict.fromkeys(blockers)), tuple(dict.fromkeys(warnings)), partners,
        )
