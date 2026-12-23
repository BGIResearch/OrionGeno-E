"""Write retained transcripts with consistent gene and source identifiers."""

from __future__ import annotations

from typing import TextIO

from ..annotation_io import AttributeToken, format_attributes as _format_attributes
from .annotation import (
    prefix_one_identifier,
    rewrite_attributes,
)
from .biotypes import (
    cluster_gene_biotype,
    resolved_transcript_biotype,
)
from .constants import (
    LOCUS_CLUSTER_CDS_TRIM_BP,
    MERGED_GENE_PREFIX,
    MERGED_SOURCE_LABEL,
    SOURCE_ATTRIBUTE_KEY,
    STALE_GENE_ATTRIBUTE_RENAMES,
    TRANSCRIPT_FEATURES,
)
from .loci import (
    cluster_transcript_refs,
    gene_record_count,
    kept_transcript_refs,
)
from .models import (
    AnnotationRecord,
    SourceAnnotation,
)
from .representatives import rna_signature
from .tissue_support import transcript_tissue_attributes


def _increment_feature_count(stats: dict[str, object], feature: str) -> None:
    stats["records"] = int(stats["records"]) + 1
    features = stats["features"]
    assert isinstance(features, dict)
    features[feature] = int(features.get(feature, 0)) + 1


def _source_stats_template(source: SourceAnnotation) -> dict[str, object]:
    return {
        "path": source.annotation.path,
        "label": source.label,
        "role": source.role,
        "order": source.order,
        "records": 0,
        "comments": source.annotation.comments,
        "features": {},
        "dropped_records": len(source.drop_indices),
        "omitted_gene_records": gene_record_count(source.annotation, source.drop_indices),
    }


def _contributing_sources(source: SourceAnnotation, overrides: dict[str, str]) -> set[str]:
    return {source.label, *overrides.values()}


def _write_rewritten_record(
    *,
    record: AnnotationRecord,
    source: SourceAnnotation,
    source_overrides: dict[str, str],
    output_handle: TextIO,
    stats: dict[str, object],
    merged_gene_id: str = "",
    extra_attributes: dict[str, str] | None = None,
) -> None:
    fields = list(record.fields)
    if source_overrides and fields[2] in TRANSCRIPT_FEATURES:
        fields[1] = ",".join(sorted(_contributing_sources(source, source_overrides)))
    else:
        fields[1] = source_overrides.get(fields[2], source.label)

    attribute_overrides: dict[str, str] = {}
    add_missing_attributes: set[str] = set()
    if merged_gene_id:
        attribute_overrides["gene_id"] = merged_gene_id
        if fields[2] in TRANSCRIPT_FEATURES:
            attribute_overrides["Parent"] = merged_gene_id
            add_missing_attributes.add("Parent")
    if fields[2] in TRANSCRIPT_FEATURES and extra_attributes:
        attribute_overrides.update(extra_attributes)
        add_missing_attributes.update(extra_attributes)

    fields[8] = rewrite_attributes(
        fields[8],
        id_prefix=source.id_prefix,
        source_label=fields[1],
        attribute_overrides=attribute_overrides,
        add_missing_attributes=add_missing_attributes,
        rename_attributes=STALE_GENE_ATTRIBUTE_RENAMES if merged_gene_id else None,
    )
    output_handle.write("\t".join(fields) + "\n")
    _increment_feature_count(stats, fields[2])


def _generated_gene_attributes(
    *,
    gene_id: str,
    gene_source: str,
    transcript_count: int,
    gene_biotype: str,
) -> str:
    tokens = [
        AttributeToken("ID", gene_id, "="),
        AttributeToken(SOURCE_ATTRIBUTE_KEY, gene_source, "="),
        AttributeToken("merged_sources", gene_source, "="),
        AttributeToken("transcript_count", str(transcript_count), "="),
        AttributeToken("gene_biotype", gene_biotype, "="),
    ]
    if "pseudogene" in gene_biotype.lower():
        tokens.append(AttributeToken("pseudo", "true", "="))
    return _format_attributes(tokens)


def write_clustered_annotation_records(
    *,
    sources: list[SourceAnnotation],
    output_handle: TextIO,
    provenance_by_transcript: dict[tuple[str, str], dict[str, str]] | None = None,
    source_overrides_by_transcript: dict[tuple[str, str], dict[str, str]] | None = None,
    tissue_support_path=None,
) -> tuple[list[dict[str, object]], dict[str, object]]:
    identifiers = {}
    for source in sources:
        for index, record in enumerate(source.annotation.records):
            if index in source.drop_indices or record.fields[2] == "gene":
                continue
            for original_id in (record.record_id, record.transcript_id):
                if not original_id:
                    continue
                identifier = prefix_one_identifier(original_id, source.id_prefix)
                origin = (source.key, original_id)
                if identifiers.setdefault(identifier, origin) != origin:
                    raise ValueError(f"Output identifier {identifier!r} collision; rename the conflicting input IDs.")
    refs = kept_transcript_refs(sources)
    tissue = transcript_tissue_attributes(tissue_support_path, refs) if tissue_support_path else {}
    clusters = cluster_transcript_refs(refs)
    provenance_by_transcript = provenance_by_transcript or {}
    source_overrides_by_transcript = source_overrides_by_transcript or {}
    stats_by_source = {source.key: _source_stats_template(source) for source in sources}
    written_indices: dict[str, set[int]] = {source.key: set() for source in sources}
    generated_stats: dict[str, object] = {
        "path": "generated",
        "label": MERGED_SOURCE_LABEL,
        "records": 0,
        "comments": 0,
        "features": {},
        "dropped_records": 0,
        "omitted_gene_records": 0,
    }

    for cluster_number, (cluster_span, cluster_refs) in enumerate(clusters, start=1):
        seq_name, strand, start, end = cluster_span
        gene_id = f"{MERGED_GENE_PREFIX}{cluster_number:06d}"
        source_labels = set()
        for ref in cluster_refs:
            key = (ref.source.key, ref.transcript.transcript_id)
            overrides = source_overrides_by_transcript.get(key, {})
            source_labels.update(_contributing_sources(ref.source, overrides))
        gene_source = ",".join(sorted(source_labels))
        gene_biotype = cluster_gene_biotype(cluster_refs)
        gene_fields = [
            seq_name,
            gene_source,
            "gene",
            str(start),
            str(end),
            ".",
            strand,
            ".",
            _generated_gene_attributes(
                gene_id=gene_id,
                gene_source=gene_source,
                transcript_count=len(cluster_refs),
                gene_biotype=gene_biotype,
            ),
        ]
        output_handle.write("\t".join(gene_fields) + "\n")
        _increment_feature_count(generated_stats, "gene")

        for ref in sorted(
            cluster_refs,
            key=lambda item: (
                item.span[2],
                item.span[3],
                item.source.key,
                item.transcript.transcript_id,
            ),
        ):
            stats = stats_by_source[ref.source.key]
            record_indices = sorted(ref.transcript.record_indices - ref.source.drop_indices)
            if ref.source.prediction is not None:
                record_indices.sort(key=lambda index: (
                    ref.source.annotation.records[index].fields[2] not in TRANSCRIPT_FEATURES, index
                ))
            key = (ref.source.key, ref.transcript.transcript_id)
            source_overrides = source_overrides_by_transcript.get(key, {})
            extra_attributes = dict(provenance_by_transcript.get(key, {}))
            if tissue:
                extra_attributes.update(tissue.get(rna_signature(ref.transcript), {}))
            transcript_biotype = resolved_transcript_biotype(ref)
            extra_attributes.update(gene_biotype=gene_biotype, transcript_biotype=transcript_biotype)
            if "pseudogene" in transcript_biotype.lower():
                extra_attributes["pseudo"] = "true"
            if not any(ref.source.annotation.records[index].fields[2] in TRANSCRIPT_FEATURES
                       for index in record_indices):
                # Exon/CDS-only GTFs need a parent feature when exported as GFF3.
                tid = ref.transcript.transcript_id
                seqid, strand, left, right = ref.span
                record = AnnotationRecord(
                    [seqid, ref.source.label, "mRNA" if ref.transcript.cds_segments else "transcript",
                     str(left), str(right), ".", strand, ".", f"ID={tid}"], 0,
                )
                _write_rewritten_record(
                    record=record, source=ref.source, output_handle=output_handle, stats=stats,
                    source_overrides=source_overrides,
                    merged_gene_id=gene_id, extra_attributes=extra_attributes,
                )
            for record_index in record_indices:
                record = ref.source.annotation.records[record_index]
                if record.fields[2] == "gene":
                    continue
                _write_rewritten_record(
                    record=record,
                    source=ref.source,
                    output_handle=output_handle,
                    stats=stats,
                    merged_gene_id=gene_id,
                    extra_attributes=extra_attributes,
                    source_overrides=source_overrides,
                )
                written_indices[ref.source.key].add(record_index)

    unclustered_records = 0
    for source in sources:
        stats = stats_by_source[source.key]
        for record_index, record in enumerate(source.annotation.records):
            if record_index in source.drop_indices or record_index in written_indices[source.key]:
                continue
            if record.fields[2] == "gene":
                continue
            key = (source.key, record.transcript_id)
            _write_rewritten_record(
                record=record,
                source=source,
                output_handle=output_handle,
                stats=stats,
                extra_attributes=provenance_by_transcript.get(key),
                source_overrides=source_overrides_by_transcript.get(key, {}),
            )
            unclustered_records += 1

    cluster_stats: dict[str, object] = {
        "cds_locus_clustering": True,
        "cds_trim_bp": LOCUS_CLUSTER_CDS_TRIM_BP,
        "transcripts_clustered": len(refs),
        "merged_gene_loci": len(clusters),
        "merged_label": MERGED_SOURCE_LABEL,
        "merged_gene_prefix": MERGED_GENE_PREFIX,
        "generated_gene_records": int(generated_stats["records"]),
        "original_gene_records_omitted": sum(
            int(stats["omitted_gene_records"]) for stats in stats_by_source.values()
        ),
        "unclustered_records": unclustered_records,
    }
    return [*stats_by_source.values(), generated_stats], cluster_stats
