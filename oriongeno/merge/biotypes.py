"""Resolve transcript and gene biotypes from annotation attributes."""

from __future__ import annotations

from ..annotation_io import attribute_values as _attribute_values
from .annotation import (
    first_attribute,
)
from .constants import (
    TRANSCRIPT_FEATURES,
)
from .models import (
    ClusterTranscript,
    TranscriptRef,
)


def _transcript_attribute_values(
    ref: TranscriptRef | ClusterTranscript,
) -> dict[str, list[str]]:
    values: dict[str, list[str]] = {}
    annotation = ref.source.annotation
    for record_index in sorted(ref.transcript.record_indices):
        record = annotation.records[record_index]
        if record.fields[2] not in TRANSCRIPT_FEATURES:
            continue
        for key, items in _attribute_values(record.fields[8]).items():
            values.setdefault(key, []).extend(items)
    for record_index in sorted(annotation.gene_records.get(ref.transcript.gene_id, set())):
        record = annotation.records[record_index]
        for key, items in _attribute_values(record.fields[8]).items():
            values.setdefault(key, []).extend(items)
    return values


def _transcript_feature_type(ref: TranscriptRef | ClusterTranscript) -> str:
    for record_index in sorted(ref.transcript.record_indices):
        feature = ref.source.annotation.records[record_index].fields[2]
        if feature in TRANSCRIPT_FEATURES:
            return feature
    return ""


FEATURE_BIOTYPES = {
    "lnc_RNA": "lncRNA",
    "ncRNA": "ncRNA",
    "miRNA": "miRNA",
    "rRNA": "rRNA",
    "snRNA": "snRNA",
    "snoRNA": "snoRNA",
    "tRNA": "tRNA",
}


BIOTYPE_ALIASES = {
    "lncrna": "lncRNA",
    "lnc_rna": "lncRNA",
    "long_noncoding_rna": "lncRNA",
    "ncrna": "ncRNA",
    "noncoding_rna": "ncRNA",
    "non_coding_rna": "ncRNA",
}


def explicit_annotation_class(
    ref: TranscriptRef | ClusterTranscript,
) -> str:
    attributes = _transcript_attribute_values(ref)
    biotypes = [
        value
        for key in ("gene_biotype", "transcript_biotype", "biotype")
        for value in attributes.get(key, [])
    ]
    lowered_biotypes = [value.lower() for value in biotypes]
    pseudo = first_attribute(attributes, "pseudo").lower() in {"1", "true", "yes"}
    feature = _transcript_feature_type(ref)
    if (
        pseudo
        or any("pseudogene" in value for value in lowered_biotypes)
        or feature == "pseudogenic_transcript"
    ):
        return "pseudogene"
    if feature in FEATURE_BIOTYPES:
        return "noncoding_rna"
    if any(
        ("rna" in value or value in {"mirna", "rrna", "snrna", "snorna", "trna"})
        and "protein_coding" not in value
        and value != "mrna"
        for value in lowered_biotypes
    ):
        return "noncoding_rna"
    return ""


def resolved_transcript_biotype(
    ref: TranscriptRef | ClusterTranscript,
) -> str:
    attributes = _transcript_attribute_values(ref)
    explicit_values = [
        value
        for key in ("gene_biotype", "transcript_biotype", "biotype")
        for value in attributes.get(key, [])
        if value
    ]
    annotation_class = explicit_annotation_class(ref)
    if annotation_class == "pseudogene":
        for value in explicit_values:
            if "pseudogene" in value.lower():
                return value
        return "pseudogene"
    if ref.transcript.cds_segments:
        return "protein_coding"
    if annotation_class == "noncoding_rna":
        feature_biotype = FEATURE_BIOTYPES.get(_transcript_feature_type(ref))
        if feature_biotype:
            return feature_biotype
        for value in explicit_values:
            lowered = value.lower()
            if lowered == "mrna" or "protein_coding" in lowered:
                continue
            return BIOTYPE_ALIASES.get(lowered, value)
        return "ncRNA"
    return "unclassified"


def cluster_gene_biotype(cluster_refs: list[ClusterTranscript]) -> str:
    biotypes = [resolved_transcript_biotype(ref) for ref in cluster_refs]
    unique_biotypes = set(biotypes)
    if len(unique_biotypes) == 1:
        return biotypes[0]
    if "protein_coding" in unique_biotypes:
        return "protein_coding"
    pseudogene_biotypes = [biotype for biotype in biotypes if "pseudogene" in biotype.lower()]
    if pseudogene_biotypes:
        return pseudogene_biotypes[0] if len(set(pseudogene_biotypes)) == 1 else "pseudogene"
    noncoding_biotypes = [biotype for biotype in biotypes if biotype != "unclassified"]
    if noncoding_biotypes:
        return noncoding_biotypes[0] if len(set(noncoding_biotypes)) == 1 else "ncRNA"
    return "unclassified"
