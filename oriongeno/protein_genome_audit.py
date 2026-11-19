"""Audit miniprot CIGAR; coordinates are 1-based, orthology is not inferred.

Format reference: https://github.com/lh3/miniprot/blob/master/miniprot.1
"""
from __future__ import annotations

import csv
import json
import re
from collections import defaultdict

from .annotation_io import open_annotation_text
from .evidence_tools.sequence_utils import reverse_complement
from .lncrna_candidates import merged_intervals, overlap_bases

CIGAR = re.compile(r"(\d+)([MIDFGNUV])")
ALIGNMENT_COLUMNS = ("alignment_id", "protein_id", "seqid", "strand", "start", "end",
    "query_coverage", "identity", "alignment_score", "analysis_status", "sequence_quality",
    "strong_protein_support", "unique_among_reported_alignments", "defects", "genetic_code")
MODEL_COLUMNS = ("protein_alignment_ids", "protein_alignment_defects", "coding_retention_status",
    "coding_retention_reasons", "orthology_status", "alignment_search_scope")


def parse_paf(line, genome, genetic_code=1):
    from Bio.Data import CodonTable
    f = line.removeprefix("##PAF").lstrip("\t ").rstrip().split("\t")
    if len(f) < 12:
        raise ValueError("Protein PAF requires at least 12 columns")
    qlen, qs, qe = map(int, f[1:4])
    start, end = int(f[7]), int(f[8])
    if f[4] not in {"+", "-"} or not 0 <= qs < qe <= qlen or not 0 <= start < end <= int(f[6]):
        raise ValueError("Invalid PAF coordinates")
    tags = {k: v for k, _, v in (item.split(":", 2) for item in f[12:] if item.count(":") >= 2)}
    hit = dict(alignment_id=f"{f[0]}:{f[5]}:{start + 1}-{end}:{f[4]}", protein_id=f[0],
        seqid=f[5], strand=f[4], start=start + 1, end=end, query_coverage=(qe - qs) / qlen,
        identity=int(f[9]) / max(1, int(f[10])), alignment_score=int(tags.get("AS", 0)),
        analysis_status="complete", sequence_quality="unambiguous", defects=[], blocks=[],
        genetic_code=genetic_code)
    cigar = tags.get("cg", "")
    ops = CIGAR.findall(cigar)
    if not cigar or "".join(n + op for n, op in ops) != cigar or any(int(n) <= 0 for n, _ in ops):
        hit.update(analysis_status="missing_or_invalid_protein_CIGAR", sequence_quality="unavailable")
        return hit
    contig = genome.get(f[5], "")
    if len(contig) != int(f[6]) or end > len(contig):
        hit.update(analysis_status="genome_length_mismatch", sequence_quality="unavailable")
        return hit
    seq = contig[start:end].upper()
    if f[4] == "-":
        seq = reverse_complement(seq)
    stops = set(CodonTable.unambiguous_dna_by_id[genetic_code].stop_codons)

    def positions(offsets):
        return [start + i + 1 if f[4] == "+" else end - i for i in offsets]

    def event(kind, offsets, protein_position):
        hit["defects"].append(dict(kind=kind, genomic_positions=positions(offsets),
                                   protein_position=protein_position))

    def coding(offsets):
        bases = "".join(seq[i] for i in offsets)
        if set(bases) - set("ACGT"):
            hit["sequence_quality"] = "ambiguous_coding_sequence"
        hit["blocks"].extend((p, p) for p in positions(offsets))
        return bases

    nt, aa = 0, qs
    for n, op in ops:
        n = int(n)
        consumed = n * 3 if op in "MD" else (0 if op == "I" else n)
        if nt + consumed > len(seq) or (op in "UV" and n < 3):
            hit["analysis_status"] = "inconsistent_CIGAR_span"
            break
        if op in "MD":
            for j in range(n):
                offsets = list(range(nt + j * 3, nt + j * 3 + 3))
                if coding(offsets) in stops:
                    event("in_frame_stop", offsets, aa + j + 1 if op == "M" else aa + 1)
            if op == "M":
                aa += n
        elif op in "FG":
            offsets = list(range(nt, nt + n))
            coding(offsets)
            event("frameshift_" + op, offsets, aa + 1)
            if op == "G":
                aa += 1
        elif op == "I":
            aa += n
        elif op in "UV":
            left = 1 if op == "U" else 2
            offsets = list(range(nt, nt + left)) + list(range(nt + n - (3 - left), nt + n))
            if coding(offsets) in stops:
                event("in_frame_stop", offsets, aa + 1)
            aa += 1
        nt += consumed
    if nt != end - start or aa != qe:
        hit["analysis_status"] = "inconsistent_CIGAR_span"
    hit["blocks"] = merged_intervals(hit["blocks"])
    return hit


def load_alignments(path, genome, genetic_code=1, *, codes=None, excluded_contigs=()):
    codes = codes or {}
    hits = []
    with open_annotation_text(path) as handle:
        for line in handle:
            if line.startswith("##PAF") or (not line.startswith("#") and len(line.rstrip().split("\t")) >= 12):
                fields = line.removeprefix("##PAF").lstrip("\t ").split("\t", 6)
                seqid = fields[5] if len(fields) > 5 else ""
                if seqid not in excluded_contigs:
                    hits.append(parse_paf(line, genome, codes.get(seqid, genetic_code)))
    by_protein = defaultdict(list)
    for hit in hits:
        by_protein[hit["protein_id"]].append(hit)
    for hit in hits:
        competitors = [h for h in by_protein[hit["protein_id"]] if
            h["seqid"] != hit["seqid"] or h["strand"] != hit["strand"] or
            h["end"] < hit["start"] or h["start"] > hit["end"]]
        hit["unique_among_reported_alignments"] = not any(
            h["alignment_score"] >= .95 * hit["alignment_score"] for h in competitors)
        hit["strong_protein_support"] = (hit["query_coverage"] >= .9 and hit["identity"] >= .8
            and hit["alignment_score"] > 0
            and hit["analysis_status"] == "complete" and hit["sequence_quality"] == "unambiguous")
    return hits


def write_alignment_report(path, hits):
    with open(path, "w") as handle:
        writer = csv.DictWriter(handle, fieldnames=ALIGNMENT_COLUMNS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for hit in hits:
            writer.writerow(dict(hit, defects=json.dumps(hit["defects"], separators=(",", ":"))))


def model_support(segments, hits, genome, genetic_code=1):
    from .pseudogene_evidence import inspect_cds
    result = dict(zip(MODEL_COLUMNS, ("", "[]", "not_assessed", "no_matching_protein_alignment",
                                      "not_assessed", "emitted_miniprot_alignments")))
    if not segments:
        return result
    chrom, strand = segments[0][0], segments[0][6]
    cds = merged_intervals([(int(s[3]), int(s[4])) for s in segments])
    length = sum(b - a + 1 for a, b in cds)
    matched = [h for h in hits if h["seqid"] == chrom and h["strand"] == strand
               and overlap_bases(cds, h["blocks"]) / max(1, length) >= .9]
    result["protein_alignment_ids"] = ";".join(h["alignment_id"] for h in matched)
    defects = [dict(d, alignment_id=h["alignment_id"]) for h in matched for d in h["defects"]
               if any(a <= pos <= b for pos in d["genomic_positions"] for a, b in cds)]
    result["protein_alignment_defects"] = json.dumps(defects, separators=(",", ":"))
    strong = [h for h in matched if h["strong_protein_support"]
              and overlap_bases(cds, h["blocks"]) / max(1, sum(b - a + 1 for a, b in h["blocks"])) >= .9]
    credible_defects = [d for h in matched if h["analysis_status"] == "complete"
                       and h["sequence_quality"] == "unambiguous" for d in h["defects"]
                       if any(a <= pos <= b for pos in d["genomic_positions"] for a, b in cds)]
    intact = inspect_cds(segments, genome, genetic_code)[0] == "homology_without_detected_disabling_evidence"
    if intact:
        result.update(coding_retention_status="retain_coding", coding_retention_reasons="intact_CDS")
        if strong:
            result["coding_retention_reasons"] += ";strong_protein_alignment"
        if defects:
            result["coding_retention_reasons"] += ";alignment_model_conflict_requires_review"
    elif any(h["unique_among_reported_alignments"] for h in strong):
        result.update(coding_retention_status="coding_candidate_requires_review",
            coding_retention_reasons="strong_unique_reported_protein_alignment;CDS_defect;possible_model_or_assembly_error")
    elif credible_defects:
        result.update(coding_retention_status="pseudogene_candidate_requires_review",
            coding_retention_reasons="protein_genome_alignment_defect;no_intact_CDS_or_strong_unique_support")
    elif matched:
        result.update(coding_retention_status="unresolved", coding_retention_reasons="insufficient_coding_retention_evidence")
    return result
