"""Pseudogene operations for streams."""

from __future__ import annotations

import re
import csv
import json
from collections import OrderedDict
from typing import Iterable

from ...annotation_io import parse_attributes
from .records import (
    emit,
    line_fields,
    to_float,
    to_int,
)


def single_copy_transcript_id_lines(lines: Iterable[str]) -> list[str]:
    max_count: OrderedDict[str, int] = OrderedDict()
    transcripts: dict[str, list[str]] = {}
    for raw_line in lines:
        fields = raw_line.split()
        if len(fields) < 2:
            continue
        gene = fields[1].split("-", 1)[0]
        count = to_int(fields[0])
        if gene not in max_count:
            max_count[gene] = 0
            transcripts[gene] = []
        if max_count[gene] < count:
            max_count[gene] = count
        transcripts[gene].append(fields[1])
    output: list[str] = []
    for gene, count in max_count.items():
        if count == 1:
            output.extend(transcript + "\n" for transcript in transcripts[gene])
    return output


PSEUDOGENE_CANDIDATE_COLUMNS = (
    "candidate_gene_id",
    "candidate_transcript_id",
    "classification",
    "candidate_reason",
    "subject_gene_id",
    "subject_transcript_id",
    "query_length_aa",
    "alignment_length_aa",
    "percent_identity",
    "query_coverage",
    "bitscore",
)


PSEUDOGENE_CANDIDATE_REASON = "blastp_single_exon_vs_multi_exon_high_similarity"


def pseudogene_candidate_lines(blastp_lines: Iterable[str], *, min_identity: float = 95.0,
                              min_query_coverage: float = 0.95) -> list[str]:
    """Report one best qualifying BLASTP hit per candidate gene without changing GFF."""
    from ...pseudogene_config import resolve_pseudogene_config
    resolve_pseudogene_config(dict(min_identity=min_identity, min_query_coverage=min_query_coverage))
    best_by_gene: dict[str, tuple[tuple[float, float, float, str, str], list[str]]] = {}
    for raw_line in blastp_lines:
        fields = raw_line.split()
        if len(fields) < 6:
            continue
        query_transcript = fields[0]
        subject_transcript = fields[5]
        query_gene = fields[0].split("-", 1)[0]
        subject_gene = fields[5].split("-", 1)[0]
        query_length = to_float(fields[1])
        alignment_length = to_float(fields[2])
        percent_identity = to_float(fields[3])
        query_coverage = alignment_length / (query_length + 1.0)
        bitscore = to_float(fields[4])
        if percent_identity > min_identity and query_coverage > min_query_coverage and query_gene != subject_gene:
            sort_key = (
                bitscore,
                percent_identity,
                query_coverage,
                query_transcript,
                subject_transcript,
            )
            row = [
                query_gene,
                query_transcript,
                "pseudogene_candidate",
                PSEUDOGENE_CANDIDATE_REASON,
                subject_gene,
                subject_transcript,
                fields[1],
                fields[2],
                fields[3],
                f"{query_coverage:.6f}",
                fields[4],
            ]
            current = best_by_gene.get(query_gene)
            if current is None or sort_key > current[0]:
                best_by_gene[query_gene] = (sort_key, row)
    output = ["\t".join(PSEUDOGENE_CANDIDATE_COLUMNS) + "\n"]
    output.extend("\t".join(best_by_gene[gene][1]) + "\n" for gene in sorted(best_by_gene))
    return output


def pseudogene_label_decision(row: dict[str, str]) -> tuple[str, str]:
    """Require disabling evidence; intact or conflicting coding support wins."""
    status = row.get("evidence_status", "")
    retention = row.get("coding_retention_status", "")
    if retention == "retain_coding" or status == "homology_without_detected_disabling_evidence":
        return "retain_coding", "intact_CDS"
    if retention == "coding_candidate_requires_review":
        return "review", "conflicting_coding_support"
    if row.get("sequence_quality") != "unambiguous_reference_sequence":
        return "review", "unresolved_sequence_quality"
    if retention not in {"not_assessed", "unresolved", "pseudogene_candidate_requires_review"}:
        return "review", "unresolved_coding_retention_status"
    if status == "pseudogene_candidate_with_internal_stop":
        return "processed_pseudogene", "validated_internal_stop"
    if retention == "pseudogene_candidate_requires_review":
        try:
            defects = json.loads(row.get("protein_alignment_defects", "[]"))
        except (ValueError, TypeError):
            return "review", "invalid_alignment_defect_report"
        if isinstance(defects, list) and any(isinstance(d, dict) and
                d.get("kind") in {"in_frame_stop", "frameshift_F", "frameshift_G"} for d in defects):
            return "processed_pseudogene", "validated_protein_genome_alignment_defect"
    return "review", "no_sufficient_disabling_evidence"


def label_pseudogene_lines(
    blastp_lines: Iterable[str], gff_lines: Iterable[str], defect_lines: Iterable[str],
    *, min_identity: float = 95.0, min_query_coverage: float = 0.95,
) -> list[str]:
    """Label audited candidate transcripts, preserving intact sibling isoforms."""
    candidates = list(csv.DictReader(pseudogene_candidate_lines(blastp_lines,
        min_identity=min_identity, min_query_coverage=min_query_coverage), delimiter="\t"))
    reader = csv.DictReader(defect_lines, delimiter="\t")
    required = {"candidate_gene_id", "candidate_transcript_id", "evidence_status",
                "sequence_quality", "coding_retention_status", "protein_alignment_defects"}
    if not required.issubset(reader.fieldnames or []):
        raise ValueError("Pseudogene labeling requires a complete audited defects TSV")
    audited = {}
    for row in reader:
        key = (row["candidate_gene_id"], row["candidate_transcript_id"])
        if key in audited:
            raise ValueError(f"Duplicate pseudogene audit row for {key}")
        audited[key] = row
    approved = set()
    for candidate in candidates:
        key = (candidate["candidate_gene_id"], candidate["candidate_transcript_id"])
        if key not in audited:
            raise ValueError(f"Missing pseudogene audit row for {key}")
        if pseudogene_label_decision(audited[key])[0] == "processed_pseudogene":
            approved.add(key)
    lines = [line if line.endswith("\n") else line + "\n" for line in gff_lines]
    transcripts: set[str] = set()
    gene_transcripts: dict[str, set[str]] = {}
    for line in lines:
        fields = line_fields(line)
        if len(fields) != 9 or fields[2] not in {"mRNA", "transcript", "primary_transcript",
                                               "lnc_RNA", "ncRNA", "pseudogenic_transcript"}:
            continue
        attrs = parse_attributes(fields[8])
        tid = attrs.get("ID", "")
        for gene in attrs.get("Parent", "").split(","):
            gene_transcripts.setdefault(gene, set()).add(tid)
            if fields[2] in {"mRNA", "transcript"} and (gene, tid) in approved:
                transcripts.add(tid)
    genes = {gene for gene, tids in gene_transcripts.items() if tids and tids <= transcripts}
    output: list[str] = []
    for line in lines:
        fields = line_fields(line)
        if len(fields) != 9:
            output.append(line)
            continue
        attrs = parse_attributes(fields[8])
        if fields[2] == "CDS":
            parents = attrs.get("Parent", "").split(",")
            retained = [parent for parent in parents if parent not in transcripts]
            if not retained:
                continue
            if retained != parents:
                fields[8] = re.sub(
                    r"(^|;)Parent=[^;]*", r"\1Parent=" + ",".join(retained), fields[8]
                )
        elif (fields[2] == "gene" and attrs.get("ID") in genes) or (
            fields[2] in {"mRNA", "transcript"} and attrs.get("ID") in transcripts
        ):
            # A mixed locus keeps its gene-level coding biotype; only the
            # defective transcript and exclusively pseudogenic genes change.
            fields[8] = re.sub(r"(^|;)(?:gene_biotype|transcript_biotype|biotype|pseudo)=[^;]*", "", fields[8])
            key = "gene_biotype" if fields[2] == "gene" else "transcript_biotype"
            fields[8] = fields[8].rstrip(";") + f";{key}=processed_pseudogene;pseudo=true"
        output.append(emit(fields))
    return output
