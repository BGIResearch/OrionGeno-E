"""Evaluation operations for streams."""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Iterable

from ...annotation_io import parse_attributes, split_attributes
from .records import (
    line_fields,
)


def cds_as_exon_lines(lines: Iterable[str]) -> Iterable[str]:
    for raw_line in lines:
        fields = raw_line.rstrip("\n").split("\t")
        if len(fields) < 3:
            yield raw_line if raw_line.endswith("\n") else raw_line + "\n"
            continue
        if fields[2] == "exon":
            continue
        if fields[2] == "CDS":
            fields[2] = "exon"
        yield "\t".join(fields) + "\n"


def _gff3_attributes(text: str) -> dict[str, str]:
    return {token.key: token.value for token in split_attributes(text) if token.separator == "="}


def _annotation_attributes(text: str) -> dict[str, str]:
    """Parse either GFF3 key=value or GTF key "value" attributes."""
    attributes = _gff3_attributes(text)
    for key, value in parse_attributes(text, keep="first").items():
        attributes.setdefault(key, value)
    return attributes


def _is_true_attribute(value: str) -> bool:
    return value.strip().lower() in {"1", "true", "yes"}


def _biotype_status(
    feature: str,
    attributes: dict[str, str],
    biotype_keys: tuple[str, ...],
) -> bool | None:
    """Return True for coding, False for explicit noncoding, or None if unknown."""
    lowered_feature = feature.lower()
    lowered_attributes = {key.lower(): value for key, value in attributes.items()}
    if "pseudogene" in lowered_feature or _is_true_attribute(lowered_attributes.get("pseudo", "")):
        return False
    if any(
        "pseudogene" in lowered_attributes.get(key, "").lower()
        for key in (
            "gene_biotype",
            "gene_type",
            "transcript_biotype",
            "transcript_type",
            "biotype",
        )
    ):
        return False
    if lowered_feature in {
        "lnc_rna",
        "ncrna",
        "mirna",
        "rrna",
        "snrna",
        "snorna",
        "trna",
        "pseudogenic_transcript",
    }:
        return False

    values = [
        lowered_attributes[key.lower()].strip().lower()
        for key in biotype_keys
        if lowered_attributes.get(key.lower(), "").strip()
    ]
    if any("pseudogene" in value for value in values):
        return False
    if values:
        return any(value == "mrna" or "protein_coding" in value for value in values)

    if lowered_feature == "mrna":
        return True
    return None


def protein_coding_transcript_id_lines(lines: Iterable[str]) -> Iterable[str]:
    """Select non-pseudogene transcript IDs with CDS, honoring biotype labels."""
    gene_features = {"gene", "pseudogene"}
    transcript_features = {
        "mrna",
        "transcript",
        "lnc_rna",
        "primary_transcript",
        "pseudogenic_transcript",
    }
    genes: dict[str, tuple[str, dict[str, str]]] = {}
    transcripts: dict[str, tuple[str, str, dict[str, str]]] = {}
    transcript_order: list[str] = []
    cds_transcripts: set[str] = set()

    def ensure_transcript(
        transcript_id: str,
        gene_id: str = "",
        feature: str = "transcript",
        attributes: dict[str, str] | None = None,
    ) -> None:
        if transcript_id not in transcripts:
            transcript_order.append(transcript_id)
            transcripts[transcript_id] = (
                gene_id,
                feature,
                {} if attributes is None else attributes,
            )
            return
        old_gene_id, old_feature, old_attributes = transcripts[transcript_id]
        transcripts[transcript_id] = (
            gene_id or old_gene_id,
            feature if feature != "transcript" or old_feature == "transcript" else old_feature,
            attributes if attributes is not None else old_attributes,
        )

    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9 or raw_line.startswith("#"):
            continue
        feature = fields[2]
        lowered_feature = feature.lower()
        attributes = _annotation_attributes(fields[8])
        if lowered_feature in gene_features:
            gene_id = (
                attributes.get("ID", "")
                or attributes.get("gene_id", "")
                or attributes.get("geneID", "")
            )
            if gene_id:
                genes[gene_id] = (feature, attributes)
        elif lowered_feature in transcript_features:
            transcript_id = attributes.get("ID", "") or attributes.get("transcript_id", "")
            if not transcript_id:
                continue
            gene_id = (
                attributes.get("Parent", "").split(",", 1)[0]
                or attributes.get("gene_id", "")
                or attributes.get("geneID", "")
            )
            ensure_transcript(transcript_id, gene_id, feature, attributes)
        elif lowered_feature == "cds":
            parent_text = attributes.get("Parent", "") or attributes.get("transcript_id", "")
            gene_id = attributes.get("gene_id", "") or attributes.get("geneID", "")
            for transcript_id in parent_text.split(","):
                transcript_id = transcript_id.strip()
                if not transcript_id:
                    continue
                ensure_transcript(transcript_id, gene_id)
                cds_transcripts.add(transcript_id)

    for transcript_id in transcript_order:
        if transcript_id not in cds_transcripts:
            continue
        gene_id, feature, attributes = transcripts[transcript_id]
        transcript_status = _biotype_status(
            feature,
            attributes,
            ("transcript_biotype", "transcript_type", "biotype"),
        )
        inherited_gene_status = _biotype_status(
            "gene",
            attributes,
            ("gene_biotype", "gene_type"),
        )

        gene_status = None
        if gene_id in genes:
            gene_feature, gene_attributes = genes[gene_id]
            gene_status = _biotype_status(
                gene_feature,
                gene_attributes,
                ("gene_biotype", "gene_type", "biotype"),
            )
        if transcript_status is False or inherited_gene_status is False or gene_status is False:
            continue
        yield transcript_id + "\n"


def _collect_cds_models(
    lines: Iterable[str],
) -> list[tuple[str, str, str | None]]:
    transcript_features = {"mRNA", "transcript", "lnc_RNA", "primary_transcript"}
    order: list[str] = []
    records: dict[str, dict[str, object]] = {}

    def ensure(transcript_id: str) -> dict[str, object]:
        if transcript_id not in records:
            records[transcript_id] = {
                "gene_id": "",
                "seqid": "",
                "strand": ".",
                "cds": [],
            }
            order.append(transcript_id)
        return records[transcript_id]

    for raw_line in lines:
        fields = line_fields(raw_line)
        if len(fields) < 9 or raw_line.startswith("#"):
            continue
        feature = fields[2]
        attributes = _gff3_attributes(fields[8])
        if feature in transcript_features:
            transcript_id = attributes.get("ID", "")
            if not transcript_id:
                continue
            record = ensure(transcript_id)
            record["seqid"] = fields[0]
            record["strand"] = fields[6]
            gene_id = (
                attributes.get("Parent", "").split(",", 1)[0]
                or attributes.get("geneID", "")
                or attributes.get("gene_id", "")
            )
            if gene_id:
                record["gene_id"] = gene_id
        elif feature == "CDS":
            for transcript_id in attributes.get("Parent", "").split(","):
                if not transcript_id:
                    continue
                record = ensure(transcript_id)
                if not record["seqid"]:
                    record["seqid"] = fields[0]
                    record["strand"] = fields[6]
                cds_blocks = record["cds"]
                assert isinstance(cds_blocks, list)
                cds_blocks.append((int(fields[3]), int(fields[4])))

    models: list[tuple[str, str, str | None]] = []
    for transcript_id in order:
        record = records[transcript_id]
        gene_id = str(record["gene_id"] or transcript_id)
        cds_blocks = record["cds"]
        assert isinstance(cds_blocks, list)
        signature = None
        if cds_blocks:
            coordinates = ",".join(f"{start}-{end}" for start, end in sorted(cds_blocks))
            signature = f"{record['seqid']}|{record['strand']}|{coordinates}"
        models.append((transcript_id, gene_id, signature))
    return models


def transcript_cds_group_lines(lines: Iterable[str]) -> Iterable[str]:
    """Group same-gene transcripts by exact CDS coordinates, ignoring UTRs."""
    for transcript_id, gene_id, signature in _collect_cds_models(lines):
        if signature is None:
            payload = f"{gene_id}\tnoncoding\t{transcript_id}"
            group_prefix = "noncoding"
            signature_text = "."
        else:
            payload = f"{gene_id}\t{signature}"
            group_prefix = "coding"
            signature_text = signature
        digest = hashlib.sha1(payload.encode("utf-8")).hexdigest()
        yield f"{group_prefix}:{digest}\t{transcript_id}\t{gene_id}\t{signature_text}\n"


def exact_cds_representative_id_lines(lines: Iterable[str]) -> Iterable[str]:
    """Return one transcript ID for each exact genomic CDS signature."""
    seen: set[str] = set()
    for transcript_id, _gene_id, signature in _collect_cds_models(lines):
        if signature is None or signature in seen:
            continue
        seen.add(signature)
        yield transcript_id + "\n"


def _read_transcript_groups(path: Path | None) -> tuple[dict[str, str], dict[str, set[str]]]:
    transcript_to_group: dict[str, str] = {}
    group_to_transcripts: dict[str, set[str]] = {}
    if path is None:
        return transcript_to_group, group_to_transcripts
    with path.open(encoding="utf-8") as handle:
        for raw_line in handle:
            fields = raw_line.split()
            if len(fields) < 2:
                continue
            group_id, transcript_id = fields[:2]
            transcript_to_group[transcript_id] = group_id
            group_to_transcripts.setdefault(group_id, set()).add(transcript_id)
    return transcript_to_group, group_to_transcripts


def matched_reference_lines(
    trmap_lines: Iterable[str],
    reference_table: Path,
    reference_groups: Path | None = None,
    query_groups: Path | None = None,
) -> Iterable[str]:
    reference_metadata: dict[str, tuple[str, str]] = {}
    with reference_table.open(encoding="utf-8") as handle:
        for raw_line in handle:
            fields = raw_line.split()
            if len(fields) >= 3:
                reference_metadata[fields[2]] = (fields[0], fields[1])

    reference_to_group, _ = _read_transcript_groups(reference_groups)
    query_to_group, _ = _read_transcript_groups(query_groups)
    current_query = ""
    seen: set[tuple[str, str, str, str]] = set()
    for raw_line in trmap_lines:
        fields = raw_line.split()
        if not fields:
            continue
        if fields[0].startswith(">"):
            current_query = fields[0][1:]
        elif len(fields) > 5 and current_query:
            reference_id = fields[5]
            metadata = reference_metadata.get(reference_id)
            if metadata is None:
                continue
            locus_id, gene_id = metadata
            reference_output_id = reference_to_group.get(reference_id, reference_id)
            query_output_id = query_to_group.get(current_query, current_query)
            match = (locus_id, gene_id, reference_output_id, query_output_id)
            if match not in seen:
                seen.add(match)
                yield " ".join(match) + "\n"


def matched_query_lines(
    matched_reference_lines_input: Iterable[str],
    query_table: Path,
    query_groups: Path | None = None,
) -> Iterable[str]:
    matched_query_ids = {
        fields[3]
        for raw_line in matched_reference_lines_input
        if len(fields := raw_line.split()) > 3
    }
    _, group_to_transcripts = _read_transcript_groups(query_groups)
    for matched_id in tuple(matched_query_ids):
        matched_query_ids.update(group_to_transcripts.get(matched_id, ()))
    with query_table.open(encoding="utf-8") as handle:
        for raw_line in handle:
            fields = raw_line.split()
            if len(fields) > 1 and fields[1] in matched_query_ids:
                yield raw_line if raw_line.endswith("\n") else raw_line + "\n"
