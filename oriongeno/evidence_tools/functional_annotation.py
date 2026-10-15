"""OrionGeno evidence helpers for functional annotation."""

from __future__ import annotations

import re
import sys
from typing import Iterable, Sequence


def _parse_uniprot_headers(lines: Iterable[str]) -> dict[str, dict[str, str]]:
    records: dict[str, dict[str, str]] = {}
    for raw_line in lines:
        if not raw_line.startswith(">"):
            continue
        line = raw_line.rstrip("\n")
        ident = desc = org = name = ""
        match = re.match(r">(\S+)\s+(.*?)\s+OS=(.*?)\s+OX=(.*?)\s+(GN=(.*?)\s+)?PE=", line)
        if match:
            ident, desc, org, name = match.group(1), match.group(2), match.group(3), match.group(6) or ""
        else:
            match = re.match(r">(\S+)\s+(.*?)\s+OS=(.*?)\s+(GN=(.*?)\s+)?PE=", line)
            if match:
                ident, desc, org, name = match.group(1), match.group(2), match.group(3), match.group(5) or ""
            else:
                match = re.match(r">(\S+)\s+(.*?)\s+n=\S+\s+Tax=(.*?)\s+(RepID=(.*?)\s+)?", line)
                if match:
                    ident, desc, org, name = (
                        match.group(1),
                        match.group(2),
                        match.group(3),
                        match.group(5) or "",
                    )
                else:
                    fields = line.split()
                    if not fields:
                        continue
                    ident = fields[0][1:]
                    name = ident
                    desc = " ".join(fields[1:])
                    org = ""
        note = ""
        if name or desc:
            note += "Similar to "
        if name:
            note += f"{name}: "
        if desc:
            note += f"{desc} "
        if org:
            note += f"({org})"
        func = ""
        if name:
            func += f"Similar to {name} "
        if "Similar to" in func:
            if desc:
                func += f"{desc} "
        elif desc:
            func += f"Similar to {desc} "
        if org:
            func += f"({org})"
        records[ident] = {
            "note": note,
            "name": name,
            "func": f'Name:"{func}"' if func else "",
        }
    return records


def _blast_ids(fields: list[str]) -> tuple[str, str] | None:
    if len(fields) < 2:
        return None
    if len(fields) == 12 and re.match(r"^\d+$", fields[3]):
        return fields[0], fields[1]
    return fields[0], fields[1]


def _parse_gff_gene_map(lines: Iterable[str]) -> dict[str, str]:
    gene_map: dict[str, str] = {}
    for raw_line in lines:
        line = raw_line.rstrip("\n")
        fields = line.split("\t")
        if line.lstrip().startswith("#") or len(fields) < 9 or fields[2] != "mRNA":
            continue
        ident = re.search(r"ID\s*=\s*(.*?);", fields[8])
        parent = re.search(r"Parent\s*=\s*(.*?);", fields[8])
        if ident and parent:
            gene_map[ident.group(1)] = parent.group(1)
    return gene_map


def _parse_gff_blast_notes(
    uniprot_lines: Iterable[str], blast_lines: Iterable[str], gene_map: dict[str, str]
) -> dict[str, dict[str, str]]:
    fasta = _parse_uniprot_headers(uniprot_lines)
    blast: dict[str, dict[str, str]] = {}
    seen: set[str] = set()
    for raw_line in blast_lines:
        ids = _blast_ids(raw_line.split())
        if ids is None:
            continue
        query_id, subject_id = ids
        if query_id not in seen:
            blast[query_id] = fasta.get(subject_id, {})
            seen.add(query_id)
        gene_id = gene_map.get(query_id)
        if gene_id and gene_id not in seen:
            blast[gene_id] = fasta.get(subject_id, {})
            seen.add(gene_id)
    return blast


def _parse_fasta_blast_funcs(uniprot_lines: Iterable[str], blast_lines: Iterable[str]) -> dict[str, str]:
    fasta = _parse_uniprot_headers(uniprot_lines)
    blast: dict[str, str] = {}
    seen: set[str] = set()
    for raw_line in blast_lines:
        ids = _blast_ids(raw_line.split())
        if ids is None:
            continue
        query_id, subject_id = ids
        if query_id in seen:
            continue
        seen.add(query_id)
        blast[query_id] = fasta.get(subject_id, {}).get("func", "")
    return blast


def annotate_gff_lines(
    uniprot_lines: Iterable[str], blast_lines: Iterable[str], gff_lines: Sequence[str]
) -> list[str]:
    gene_map = _parse_gff_gene_map(gff_lines)
    blast = _parse_gff_blast_notes(uniprot_lines, blast_lines, gene_map)
    output: list[str] = []
    for raw_line in gff_lines:
        line = raw_line.rstrip("\n")
        fields = line.split("\t")
        if line.lstrip().startswith("#") or len(fields) < 9 or fields[2] not in {"mRNA", "gene"}:
            output.append(line + "\n")
            continue
        ident_match = re.search(r"ID\s*=\s*(.*?);", fields[8])
        ident = ident_match.group(1) if ident_match else ""
        note = blast.get(ident, {}).get("note") or "function unknown"
        note = re.sub(r"[;=%&]", ".", note)
        line = line.rstrip(";") + f";Note={note};"
        output.append(line + "\n")
    return output


def annotate_fasta_lines(
    uniprot_lines: Iterable[str], blast_lines: Iterable[str], fasta_lines: Iterable[str]
) -> list[str]:
    blast = _parse_fasta_blast_funcs(uniprot_lines, blast_lines)
    output: list[str] = []
    for raw_line in fasta_lines:
        if not raw_line.startswith(">"):
            output.append(raw_line)
            continue
        fields = raw_line.split()
        ident = fields[0][1:] if fields else ""
        mol_type = fields[1] if len(fields) > 1 else ""
        attrbs = fields[2:] if len(fields) > 2 else []
        func = blast.get(ident) or 'Name:"function unknown"'
        header = f">{ident} {mol_type} "
        if func:
            header += f"{func} "
        if attrbs:
            header += " ".join(attrbs)
        output.append(header + "\n")
    return output


def _read(path: str) -> list[str]:
    with open(path, encoding="utf-8") as handle:
        return handle.readlines()


def gff_main(argv: list[str] | None = None) -> None:
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 3:
        raise SystemExit("Usage: functional-annotation-gff uniprot.fasta blast.out annotation.gff")
    uniprot, blast, gff = args
    for line in annotate_gff_lines(_read(uniprot), _read(blast), _read(gff)):
        sys.stdout.write(line)


def fasta_main(argv: list[str] | None = None) -> None:
    args = sys.argv[1:] if argv is None else argv
    if len(args) < 3:
        raise SystemExit("Usage: functional-annotation-fasta uniprot.fasta blast.out fasta ...")
    uniprot, blast, *fastas = args
    uniprot_lines = _read(uniprot)
    blast_lines = _read(blast)
    for fasta in fastas:
        for line in annotate_fasta_lines(uniprot_lines, blast_lines, _read(fasta)):
            sys.stdout.write(line)
