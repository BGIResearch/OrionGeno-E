"""Publish compact, RefSeq-style attributes with a lossless per-record audit table."""

import csv
import os
from pathlib import Path

from ..annotation_io import AttributeToken, format_gff3_attributes, split_attributes
from .annotation import open_text
from .constants import TRANSCRIPT_FEATURES


ATTRIBUTE_PROFILE = "refseq-style-v1"
TISSUE_ATTRIBUTES = {"tissue", "tissue_support"}
# RefSeq/INSDC biological qualifiers plus GFF3 relationships; no fabricated accessions.
BIOLOGICAL_ATTRIBUTES = set("""
ID Parent Name Alias Note Dbxref Ontology_term Target Gap Derives_from Is_circular
gene gene_synonym locus_tag old_locus_tag description product protein_id transcript_id
gene_biotype transcript_biotype gbkey pseudo pseudogene partial start_range end_range
exception transl_except transl_table codon_start ribosomal_slippage anticodon ncRNA_class
experiment inference function EC_number regulatory_class bound_moiety mobile_element_type
recombination_class rpt_family rpt_type rpt_unit_seq rpt_unit_range number part
provenance_id
""".split())
ATTRIBUTE_ORDER = {key: index for index, key in enumerate(
    ("ID", "Parent", "Dbxref", "Name", "Alias", "description", "gbkey", "gene",
     "gene_biotype", "transcript_biotype", "product", "transcript_id", "protein_id", "provenance_id")
)}
AUDIT_COLUMNS = ["record_index", "seqid", "source", "feature", "start", "end", "strand", "phase",
                 "feature_id", "parent", "provenance_id", "attributes"]


def compact_attributes(feature, attributes):
    tokens = split_attributes(attributes)
    lookup = {token.key: token for token in tokens if token.separator}
    # GTF inputs must remain connected after their redundant gene_id is externalized.
    aliases = (("ID", "transcript_id"), ("Parent", "gene_id")) if feature in TRANSCRIPT_FEATURES else (("Parent", "transcript_id"),)
    for target, source in aliases:
        if target not in lookup and source in lookup:
            original = lookup[source]
            token = AttributeToken(target, original.value, original.separator)
            tokens.append(token)
            lookup[target] = token
    if feature == "gene" and "Name" not in lookup and "ID" in lookup:
        original = lookup["ID"]
        tokens.append(AttributeToken("Name", original.value, original.separator))
    # Biosource qualifiers on region features are biological metadata, not merge diagnostics.
    # The merge writer already encodes each tissue name before joining the lists.
    tissue_keys = TISSUE_ATTRIBUTES if feature in TRANSCRIPT_FEATURES else ()
    retained = [token for token in tokens if token.separator and
                (feature == "region" or token.key in BIOLOGICAL_ATTRIBUTES or token.key in tissue_keys)]
    retained.sort(key=lambda token: ATTRIBUTE_ORDER.get(token.key, len(ATTRIBUTE_ORDER)))
    # Preserve GFF wire values: commas/ranges and Target/Gap spaces carry syntax.
    rendered = [f"{token.key}={token.value}" if token.separator == "=" or token.key in tissue_keys else
                format_gff3_attributes([(token.key, token.value)]) for token in retained]
    return ";".join(part for part in rendered if part != ".") or "."


def compact_annotation(path, attributes_path):
    """Rewrite only a staged GFF's attributes, archiving the complete previous column 9."""
    path = Path(path)
    temporary = path.with_name(path.name + (".compact.gz" if path.suffix == ".gz" else ".compact"))
    count = before = after = 0
    with open_text(path) as source, open_text(temporary, "wt") as destination, open(
        attributes_path, "w", encoding="utf-8", newline=""
    ) as audit:
        writer = csv.DictWriter(audit, fieldnames=AUDIT_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for line in source:
            if line.startswith("#") or not line.strip():
                destination.write(line)
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError("Merged annotation must contain nine-column GFF records.")
            count += 1
            original = fields[8]
            fields[8] = compact_attributes(fields[2], original)
            identifiers = {token.key: token.value for token in split_attributes(fields[8])}
            writer.writerow(dict(zip(AUDIT_COLUMNS, [
                count, fields[0], fields[1], fields[2], fields[3], fields[4], fields[6], fields[7],
                identifiers.get("ID", ""), identifiers.get("Parent", ""),
                identifiers.get("provenance_id", ""), original,
            ])))
            before += len(original.encode("utf-8"))
            after += len(fields[8].encode("utf-8"))
            destination.write("\t".join(fields) + "\n")
    os.replace(temporary, path)
    return {"profile": ATTRIBUTE_PROFILE, "records": count,
            "attribute_bytes_before": before, "attribute_bytes_after": after}
