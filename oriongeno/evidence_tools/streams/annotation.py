"""Annotation operations for streams."""

from __future__ import annotations

import re
from collections import OrderedDict
from typing import Iterable

from .records import (
    emit,
    line_fields,
    midpoint_text,
    to_float,
)


def ensure_gff_strand_lines(lines: Iterable[str]) -> list[str]:
    output: list[str] = []
    for raw_line in lines:
        fields = line_fields(raw_line)
        if not fields or fields[0].startswith("#") or len(fields) < 7:
            continue
        if fields[6] not in {"+", "-"}:
            fields[6] = "+"
        output.append(emit(fields))
    return output


def external_cds_parent_feature_lines(lines: Iterable[str]) -> list[str]:
    output: list[str] = []
    parent_id = ""
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9:
            continue
        fields[8] = fields[8].rstrip("\n")
        if fields[2] in {"mRNA", "transcript"}:
            first_attr = fields[8].split(";", 1)[0]
            parent_id = first_attr.split("=", 1)[1] if "=" in first_attr else first_attr
            parent_id = f"{parent_id}:{fields[0]}:{midpoint_text(fields[3], fields[4])}_EXTERNAL"
        elif fields[2].upper() == "CDS":
            cds_fields = list(fields)
            cds_fields[2] = cds_fields[2].upper()
            output.append(emit(cds_fields[:8] + [f"Parent={parent_id}"]))
            exon_fields = list(cds_fields)
            exon_fields[2] = "exon"
            output.append(emit(exon_fields[:8] + [f"Parent={parent_id}"]))
    return output


def external_transcripts_to_genes_lines(lines: Iterable[str]) -> list[str]:
    output: list[str] = []
    for raw_line in lines:
        fields = line_fields(raw_line)
        if not fields or fields[0].startswith("#") or len(fields) < 9:
            continue
        fields[8] = fields[8].rstrip("\n")
        if fields[2] == "transcript":
            fields[2] = "gene"
            fields[8] += f";gene{fields[8]};identity=100.00;similarity=100.00"
        output.append(emit(fields))
    return output


def k_gff_to_cds_gff_lines(lines: Iterable[str]) -> list[str]:
    records: OrderedDict[str, dict[str, object]] = OrderedDict()
    current_id = ""
    flag = False
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9:
            continue
        if fields[2] == "mRNA":
            match = re.search(
                r"EvidenceProteinID=(\S+);EvidenceTranscriptID=(\S+);StartCodon=", fields[8]
            )
            if not match:
                flag = False
                continue
            current_id = f"{match.group(2)}:{match.group(1)}"
            if current_id in records:
                flag = False
                continue
            fields[2] = "gene"
            fields[8] = f"ID={current_id}"
            records[current_id] = {"gene": fields, "exons": [], "cds": [], "beg": 0, "end": 0}
            flag = True
        elif fields[2] == "CDS" and flag and current_id in records:
            record = records[current_id]
            start = int(fields[3])
            stop = int(fields[4])
            if int(record["beg"]) == 0:
                record["beg"] = start
            if int(record["end"]) < stop:
                record["end"] = stop
            cds_fields = list(fields)
            cds_fields[8] = f"Parent={current_id}"
            record["cds"].append(cds_fields)
            exon_fields = list(cds_fields)
            exon_fields[2] = "exon"
            record["exons"].append(exon_fields)
    output: list[str] = []
    for record in records.values():
        gene = list(record["gene"])
        gene[3] = str(record["beg"])
        gene[4] = str(record["end"])
        output.append(emit(gene))
        output.extend(emit(fields) for fields in record["exons"])
        output.extend(emit(fields) for fields in record["cds"])
    return output


def k_std_locus_input_lines(lines: Iterable[str]) -> list[str]:
    records: OrderedDict[str, dict[str, object]] = OrderedDict()
    current_id = ""
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9:
            continue
        if fields[2] == "mRNA":
            match = re.search(r"^ID=(\S+);EvidenceProteinID", fields[8])
            if not match:
                current_id = ""
                continue
            current_id = match.group(1)
            fields[8] = f"ID={current_id}"
            records[current_id] = {"gene": fields, "beg": -1, "end": 0}
        elif fields[2] == "CDS" and current_id in records:
            record = records[current_id]
            start = int(fields[3])
            stop = int(fields[4])
            if int(record["beg"]) == -1 or start < int(record["beg"]):
                record["beg"] = start
            if int(record["end"]) < stop:
                record["end"] = stop
    output: list[str] = []
    for record in records.values():
        if int(record["beg"]) < 0:
            continue
        gene = list(record["gene"])
        # Group by the full coding span, trimming only its outer boundaries.
        offset = 8 if int(record["end"]) - int(record["beg"]) > 16 else 0
        gene[3] = str(int(record["beg"]) + offset)
        gene[4] = str(int(record["end"]) - offset)
        output.append(emit(gene))
    return output


def feature_type_lines(lines: Iterable[str], old: str, new: str) -> list[str]:
    output: list[str] = []
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 3:
            output.append(raw_line if raw_line.endswith("\n") else raw_line + "\n")
            continue
        if fields[2] == old:
            fields[2] = new
        output.append(emit(fields))
    return output


def gff3_gene_id_lines(lines: Iterable[str]) -> list[str]:
    """Return protein transcript IDs carrying adjacent ID/geneID attributes."""
    output: list[str] = []
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9:
            continue
        match = re.search(r"^ID=([^;\s]+);geneID=", fields[8])
        if match:
            output.append(f"{match.group(1)}\n")
    return output


def set_feature_source_lines(lines: Iterable[str], source: str) -> list[str]:
    """Set column two on valid GFF/GTF feature records."""
    output: list[str] = []
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) >= 9:
            fields[1] = source
            output.append(emit(fields))
    return output


def fixed_cds_from_bed_lines(lines: Iterable[str], blastp_lines: Iterable[str]) -> list[str]:
    keep = {raw_line.split("\t")[0] for raw_line in blastp_lines if raw_line.strip()}
    output: list[str] = []
    for raw_line in lines:
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) <= 8:
            continue
        match = re.search(r"ID=(\S+);GENE", fields[3])
        if match and match.group(1) in keep and "ORF_type:internal" not in fields[3]:
            output.append(f"{fields[0]} {fields[6]} {fields[7]}\n")
    return output


def names_from_gtf_lines(lines: Iterable[str]) -> list[str]:
    output: list[str] = []
    pattern = re.compile(r'transcript_id "(\S+)"; gene_id "(\S+)"; oId "(\S+)";')
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9 or fields[2] != "transcript":
            continue
        match = pattern.search(fields[8])
        if match:
            output.append(f"{match.group(1)} {match.group(3)}\n")
    return output


def trna_to_gff_lines(lines: Iterable[str]) -> list[str]:
    output: list[str] = []
    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9:
            continue
        if fields[2] == "tRNA" and to_float(fields[5]) >= 57.3:
            first_attr = fields[8].split(";", 1)[0]
            trna_id = first_attr[3:]
            gene_fields = list(fields)
            gene_fields[2] = "gene"
            output.append(emit(gene_fields))
            trna_fields = list(fields)
            trna_fields[8] = f"ID=tRNA-{trna_id};Parent={trna_id}"
            output.append(emit(trna_fields[:8] + [trna_fields[8]]))
            exon_fields = list(fields)
            exon_fields[2] = "exon"
            exon_fields[8] = f"ID=tRNA-exon-{trna_id};Parent=tRNA-{trna_id}"
            output.append(emit(exon_fields[:8] + [exon_fields[8]]))
    return output
