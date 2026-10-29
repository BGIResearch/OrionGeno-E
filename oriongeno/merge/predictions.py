"""Source identity and reference-free query identities for optional full processing."""

from __future__ import annotations

import base64
import copy
from dataclasses import replace

from ..cds_conventions import merge_stop_codons_into_cds
from ..annotation_io import attribute_values
from .annotation import normalize_annotation_spec, parse_annotation_cli_spec, read_source_annotation, rewrite_attributes
from .constants import SOURCE_ROLE_UTR, TRANSCRIPT_FEATURES
from .models import AnnotationInputSpec, AnnotationRecord, TranscriptBundle, TranscriptRef
from .provenance import _sha256_file


def is_prediction_source(source):
    return source.key.endswith("oriongeno") if source.prediction is None else source.prediction


def coding_prediction(ref):
    if not is_prediction_source(ref.source):
        return False
    if ref.source.prediction is not None:
        from .biotypes import explicit_annotation_class

        return not explicit_annotation_class(ref)
    return True


def load_sources(oriongeno, evidence, trusted=(), candidates=(), utr=(), *, full=False):
    items = [
        AnnotationInputSpec(oriongeno, "OrionGeno", "trusted", "oriongeno", "OrionGeno"),
        AnnotationInputSpec(evidence, "Evidence", "candidate", "evidence", "EVIDENCE"),
        *trusted, *candidates, *utr,
    ]
    start, stop = 2 + len(trusted), 2 + len(trusted) + len(candidates)
    sources = []
    for index, item in enumerate(items):
        spec = normalize_annotation_spec(
            item, fallback_key=f"source_{index}", fallback_label=f"SOURCE{index}",
            fallback_prefix=f"SOURCE{index}", order=index,
        )
        if full and index:
            spec = replace(spec, id_prefix=f"S{index:03d}_{spec.id_prefix}")
        source = read_source_annotation(spec, order=index)
        if full:
            source.prediction = index == 0 or start <= index < stop
            _validate_and_expand(source)
        sources.append(source)
    if full:
        digests = {source.key: _sha256_file(source.annotation.path) for source in sources}
        prediction_files = {digests[source.key] for source in sources if source.prediction}
        for source in sources:
            digest = digests[source.key]
            source.vote_group = "predictions" if digest in prediction_files else digest
    return sources


def _validate_and_expand(source):
    """Expand shared GFF3 children without confusing IDs in different files."""
    annotation = source.annotation
    definitions = set()
    feature_types = {}
    identifiers = {record.record_id for record in annotation.records if record.record_id}
    for index, record in list(enumerate(annotation.records)):
        feature = record.fields[2]
        attrs = attribute_values(record.fields[8])
        if attrs.get("ID"):
            previous_type = feature_types.setdefault(record.record_id, feature)
            if previous_type != feature:
                raise ValueError(f"ID reused for different feature types in {source.label}: {record.record_id}")
        aliases = {}
        for original, alias in (("gene_type", "gene_biotype"), ("transcript_type", "transcript_biotype")):
            if attrs.get(original) and not attrs.get(alias):
                aliases[alias] = attrs[original][0]
        if feature in {"pseudogene", "ncRNA_gene"} and record.record_id:
            annotation.gene_records.setdefault(record.record_id, set()).add(index)
            if not attrs.get("gene_biotype"):
                aliases["gene_biotype"] = "pseudogene" if feature == "pseudogene" else "ncRNA"
        if aliases:
            record.fields[8] = rewrite_attributes(record.fields[8], id_prefix="", source_label=source.label,
                                                  attribute_overrides=aliases, add_missing_attributes=set(aliases))
        if feature in TRANSCRIPT_FEATURES:
            if record.transcript_id in definitions:
                raise ValueError(f"Conflicting transcript ID within {source.label}: {record.transcript_id}")
            definitions.add(record.transcript_id)
        if feature not in {"CDS", "exon", "stop_codon", "UTR", "five_prime_UTR", "three_prime_UTR"}:
            continue
        if len(record.parents) < 2:
            continue
        for parent_index, tid in enumerate(record.parents):
            child = copy.deepcopy(record)
            child.parents = (tid,)
            child.transcript_id = tid
            overrides = {"Parent": tid}
            if record.record_id:
                rid = f"{record.record_id}.parent{parent_index + 1}"
                while rid in identifiers:
                    rid += "_"
                identifiers.add(rid)
                child.record_id = overrides["ID"] = rid
            child.fields[8] = rewrite_attributes(child.fields[8], id_prefix="", source_label=source.label,
                                                 attribute_overrides=overrides)
            if parent_index == 0:
                annotation.records[index] = child
                continue
            child_index = len(annotation.records)
            annotation.records.append(child)
            model = annotation.transcripts.setdefault(tid, TranscriptBundle(tid))
            model.record_indices.add(child_index)
            segment = (record.fields[0], record.fields[6], int(record.fields[3]), int(record.fields[4]))
            if feature == "CDS":
                model.cds_segments.append(segment)
                model.cds_phase_segments.append((*segment, record.fields[7]))
            elif feature == "exon":
                model.exon_segments.append(segment)
            elif feature not in {"stop_codon"}:
                model.has_explicit_utr = True
    for model in annotation.transcripts.values():
        if len({segment[:2] for segment in model.cds_segments + model.exon_segments}) > 1:
            raise ValueError(f"Transcript ID spans different contigs/strands in {source.label}: {model.transcript_id}")
    _ensure_transcript_records(source)
    _normalize_stop_codons(source)


def _ensure_transcript_records(source):
    """Materialize GTF transcript containers and minimal declared exonic blocks."""
    annotation = source.annotation
    identifiers = {record.record_id for record in annotation.records if record.record_id}
    for model in annotation.transcripts.values():
        if not model.exon_segments and model.cds_segments:
            pieces = list(model.cds_segments)
            for index in model.record_indices:
                fields = annotation.records[index].fields
                if fields[2] in {"stop_codon", "UTR", "five_prime_UTR", "three_prime_UTR"}:
                    pieces.append((fields[0], fields[6], int(fields[3]), int(fields[4])))
            blocks = []
            for chrom, strand, start, end in sorted(set(pieces)):
                if blocks and blocks[-1][:2] == (chrom, strand) and start <= blocks[-1][3] + 1:
                    blocks[-1] = (chrom, strand, blocks[-1][2], max(end, blocks[-1][3]))
                else:
                    blocks.append((chrom, strand, start, end))
            model.exon_segments = blocks
            for number, (chrom, strand, start, end) in enumerate(blocks, 1):
                rid = f"{model.transcript_id}.declared_exon{number}"
                while rid in identifiers:
                    rid += "_"
                identifiers.add(rid)
                fields = [chrom, source.label, "exon", str(start), str(end), ".", strand, ".",
                          f"ID={rid};Parent={model.transcript_id}"]
                model.record_indices.add(len(annotation.records))
                annotation.records.append(AnnotationRecord(fields, len(annotation.records) + 1, rid,
                                                           (model.transcript_id,), model.gene_id, model.transcript_id))
        segments = model.exon_segments or model.cds_segments
        if not segments:
            continue
        has_transcript = any(annotation.records[index].fields[2] in TRANSCRIPT_FEATURES for index in model.record_indices)
        if model.transcript_span is None or not has_transcript:
            blocks = model.exon_segments + model.cds_segments
            model.transcript_span = (*segments[0][:2], min(s[2] for s in blocks), max(s[3] for s in blocks))
        if has_transcript:
            continue
        if model.transcript_id in identifiers:
            raise ValueError(f"Transcript ID conflicts with a child feature in {source.label}: {model.transcript_id}")
        attributes = f"ID={model.transcript_id}"
        if model.gene_id:
            attributes += f";Parent={model.gene_id}"
        for index in sorted(model.record_indices):
            attrs = attribute_values(annotation.records[index].fields[8])
            copied = {key: items[0] for key, items in attrs.items()
                      if key in {"gene_biotype", "transcript_biotype", "pseudo"} and items}
            if copied:
                attributes = rewrite_attributes(attributes, id_prefix="", source_label=source.label,
                                                attribute_overrides=copied, add_missing_attributes=set(copied))
                break
        chrom, strand, start, end = model.transcript_span
        feature = "mRNA" if model.cds_segments else "transcript"
        fields = [chrom, source.label, feature, str(start), str(end), ".", strand, ".", attributes]
        model.record_indices.add(len(annotation.records))
        annotation.records.append(AnnotationRecord(fields, len(annotation.records) + 1, model.transcript_id,
                                                   (model.gene_id,) if model.gene_id else (), model.gene_id, model.transcript_id))
        identifiers.add(model.transcript_id)


def _normalize_stop_codons(source):
    """Compare complete CDS consistently when GTF stores terminal stops separately."""
    from .biotypes import explicit_annotation_class
    from .coding import _recomputed_cds_phase_segments

    annotation = source.annotation
    identifiers = {record.record_id for record in annotation.records if record.record_id}
    for model in annotation.transcripts.values():
        if not model.cds_segments or explicit_annotation_class(TranscriptRef(source, model)):
            continue
        stops = [
            (record.fields[0], record.fields[6], int(record.fields[3]), int(record.fields[4]))
            for index in model.record_indices if (record := annotation.records[index]).fields[2] == "stop_codon"
        ]
        if not stops:
            continue
        segments = [(c, s, a, b) for c, s, a, b, _ in merge_stop_codons_into_cds(model.cds_phase_segments, stops)]
        ordered = list(reversed(segments)) if segments[0][1] == "+" else segments
        terminal = []
        for chrom, strand, start, end in ordered:
            positions = range(end, start - 1, -1) if strand == "+" else range(start, end + 1)
            for position in positions:
                terminal.append((chrom, strand, position))
                if len(terminal) == 3:
                    break
            if len(terminal) == 3:
                break
        if sum(end - start + 1 for _, _, start, end in stops) != 3 or {
            (chrom, strand, position) for chrom, strand, start, end in stops for position in range(start, end + 1)
        } != set(terminal):
            raise ValueError(f"stop_codon is not the terminal CDS triplet: {source.label}/{model.transcript_id}")
        if sorted(segments) == sorted(model.cds_segments):
            continue
        retired = {index for index in model.record_indices if annotation.records[index].fields[2] == "CDS"}
        source.drop_indices.update(retired)
        model.record_indices.difference_update(retired)
        model.cds_segments = segments
        model.cds_phase_segments = _recomputed_cds_phase_segments(segments)
        for number, (chrom, strand, start, end, phase) in enumerate(model.cds_phase_segments, 1):
            rid = f"{model.transcript_id}.normalized_cds{number}"
            while rid in identifiers:
                rid += "_"
            identifiers.add(rid)
            fields = [chrom, source.label, "CDS", str(start), str(end), ".", strand, phase,
                      f"ID={rid};Parent={model.transcript_id};cds_stop_normalized=true"]
            model.record_indices.add(len(annotation.records))
            annotation.records.append(AnnotationRecord(fields, len(annotation.records) + 1, rid,
                                                       (model.transcript_id,), model.gene_id, model.transcript_id))


def prediction_queries(sources):
    result = {}
    for source in sources:
        if not is_prediction_source(source):
            continue
        for tid, model in source.annotation.transcripts.items():
            if model.cds_segments:
                encoded = base64.urlsafe_b64encode(tid.encode("utf-8")).decode("ascii").rstrip("=")
                result[f"{source.key}__{encoded}"] = (source, model)
    return result


def configured_sources(config):
    values = {}
    for name, role in (("trusted_annotations", "trusted"), ("candidate_annotations", "candidate"), ("utr_annotations", "utr")):
        values[name] = [
            AnnotationInputSpec(item["path"], item.get("label", f"{role.upper()}{index}"), role)
            if isinstance(item, dict) else parse_annotation_cli_spec(item, role=role, index=index)
            for index, item in enumerate(config.get(name, []), 1)
        ]
    return load_sources(config["oriongeno"], config["evidence"], values["trusted_annotations"],
                        values["candidate_annotations"], values["utr_annotations"], full=True)


def query_registry(queries):
    return {query: {"source_key": source.key, "source_label": source.label, "transcript_id": model.transcript_id}
            for query, (source, model) in queries.items()}


def unique_specs(specs, *, exclude=()):
    seen, result = {_sha256_file(path) for path in exclude}, []
    for spec in specs:
        digest = _sha256_file(spec.path)
        if digest not in seen:
            seen.add(digest)
            result.append(spec)
    return result


def configure_evidence(index, sources, queries, qc):
    index.prediction_scope = True
    index.source_vote_groups = {source.key: source.vote_group for source in sources if source.role != SOURCE_ROLE_UTR}
    index.prediction_splice_qc = {
        (source.key, model.transcript_id): qc[query]
        for query, (source, model) in queries.items()
    }
