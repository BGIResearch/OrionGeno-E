"""Read annotation sources and maintain transcript-to-record membership."""

from __future__ import annotations

import gzip
import os
import re
from pathlib import Path
from typing import Iterable, TextIO

from ..annotation_io import (
    AttributeToken,
    attribute_values as _attribute_values,
    format_attributes as _format_attributes,
    split_attributes as _split_attributes,
)
from .constants import (
    ANNOTATION_INPUT_SUFFIXES,
    CDS_FEATURE,
    EXON_FEATURE,
    ID_ATTRIBUTE_KEYS,
    SOURCE_ATTRIBUTE_KEY,
    SOURCE_ROLE_CANDIDATE,
    SOURCE_ROLES,
    TRANSCRIPT_FEATURES,
    UTR_FEATURES,
)
from .models import (
    AnnotationInputSpec,
    AnnotationRecord,
    ParsedAnnotation,
    SourceAnnotation,
    TranscriptBundle,
)

SOURCE_TOKEN_RE = re.compile(r"[^A-Za-z0-9_.-]+")


def open_text(path: str | os.PathLike[str], mode: str = "rt") -> TextIO:
    path_text = os.fspath(path)
    if path_text.endswith(".gz"):
        return gzip.open(path_text, mode, encoding="utf-8")
    return open(path_text, mode, encoding="utf-8")


def _is_gff_output(path: str | os.PathLike[str]) -> bool:
    path_text = os.fspath(path).lower()
    if path_text.endswith(".gz"):
        path_text = path_text[:-3]
    return Path(path_text).suffix in {".gff", ".gff3"}


def _is_annotation_input(path: str | os.PathLike[str]) -> bool:
    path_text = os.fspath(path).lower()
    if path_text.endswith(".gz"):
        path_text = path_text[:-3]
    return Path(path_text).suffix in ANNOTATION_INPUT_SUFFIXES


def _attribute_style(tokens: Iterable[AttributeToken]) -> str:
    for token in tokens:
        if token.separator == "=":
            return "gff"
    return "gtf"


def prefix_one_identifier(identifier: str, prefix: str) -> str:
    identifier = identifier.strip()
    if not identifier or not prefix or identifier == ".":
        return identifier
    prefix_text = f"{prefix}_"
    if identifier.startswith(prefix_text):
        return identifier
    return f"{prefix_text}{identifier}"


def _prefix_identifier_value(value: str, prefix: str) -> str:
    if "," not in value:
        return prefix_one_identifier(value, prefix)
    return ",".join(prefix_one_identifier(part, prefix) for part in value.split(","))


def first_attribute(values: dict[str, list[str]], *keys: str) -> str:
    for key in keys:
        items = values.get(key) or []
        if items:
            return items[0]
    return ""


def _split_parent_values(parent_value: str) -> tuple[str, ...]:
    if not parent_value:
        return ()
    return tuple(part.strip() for part in parent_value.split(",") if part.strip())


def _record_identifiers(fields: list[str]) -> tuple[str, tuple[str, ...], str, str]:
    values = _attribute_values(fields[8])
    feature = fields[2]
    record_id = first_attribute(values, "ID")
    parents = _split_parent_values(first_attribute(values, "Parent"))
    gene_id = first_attribute(values, "gene_id")
    transcript_id = first_attribute(values, "transcript_id")

    if feature == "gene":
        gene_id = record_id or gene_id
        record_id = record_id or gene_id
    elif feature in TRANSCRIPT_FEATURES:
        transcript_id = record_id or transcript_id
        gene_id = gene_id or (parents[0] if parents else "")
        record_id = record_id or transcript_id
    else:
        transcript_id = transcript_id or (parents[0] if parents else "")

    return record_id, parents, gene_id, transcript_id


def _ensure_transcript(
    annotation: ParsedAnnotation,
    transcript_id: str,
    gene_id: str = "",
) -> TranscriptBundle:
    transcript = annotation.transcripts.get(transcript_id)
    if transcript is None:
        transcript = TranscriptBundle(transcript_id=transcript_id, gene_id=gene_id)
        annotation.transcripts[transcript_id] = transcript
    elif gene_id and not transcript.gene_id:
        transcript.gene_id = gene_id
    if gene_id:
        annotation.gene_transcripts.setdefault(gene_id, set()).add(transcript_id)
    return transcript


def _record_span(fields: list[str]) -> tuple[str, str, int, int]:
    return fields[0], fields[6], int(fields[3]), int(fields[4])


def _merge_transcript_span(
    transcript: TranscriptBundle,
    span: tuple[str, str, int, int],
) -> None:
    if transcript.transcript_span is None:
        transcript.transcript_span = span
        return
    seq_name, strand, start, end = transcript.transcript_span
    span_seq, span_strand, span_start, span_end = span
    if seq_name != span_seq or strand != span_strand:
        return
    transcript.transcript_span = (
        seq_name,
        strand,
        min(start, span_start),
        max(end, span_end),
    )


def read_annotation(path: str | os.PathLike[str]) -> ParsedAnnotation:
    parsed = ParsedAnnotation(path=os.fspath(path))
    with open_text(path, "rt") as input_handle:
        for line_number, raw_line in enumerate(input_handle, start=1):
            line = raw_line.rstrip("\n")
            if not line:
                continue
            if line.startswith("#"):
                parsed.comments += 1
                continue

            fields = line.split("\t")
            if len(fields) != 9:
                raise ValueError(f"{path}:{line_number} is not a 9-column GTF/GFF row.")
            record_id, parents, gene_id, transcript_id = _record_identifiers(fields)
            parsed.records.append(
                AnnotationRecord(
                    fields=fields,
                    line_number=line_number,
                    record_id=record_id,
                    parents=parents,
                    gene_id=gene_id,
                    transcript_id=transcript_id,
                )
            )

    for index, record in enumerate(parsed.records):
        feature = record.fields[2]
        if feature == "gene" and record.gene_id:
            parsed.gene_records.setdefault(record.gene_id, set()).add(index)
            continue

        if feature in TRANSCRIPT_FEATURES and record.transcript_id:
            transcript = _ensure_transcript(parsed, record.transcript_id, record.gene_id)
            transcript.record_indices.add(index)
            if record.gene_id:
                transcript.gene_id = record.gene_id
            _merge_transcript_span(transcript, _record_span(record.fields))
            continue

        if not record.transcript_id:
            continue
        transcript = _ensure_transcript(parsed, record.transcript_id, record.gene_id)
        transcript.record_indices.add(index)
        if feature == CDS_FEATURE:
            segment = (
                record.fields[0],
                record.fields[6],
                int(record.fields[3]),
                int(record.fields[4]),
            )
            transcript.cds_segments.append(segment)
            transcript.cds_phase_segments.append((*segment, record.fields[7]))
        elif feature in UTR_FEATURES:
            transcript.has_explicit_utr = True
            _merge_transcript_span(transcript, _record_span(record.fields))
        elif feature == EXON_FEATURE:
            transcript.exon_segments.append(
                (
                    record.fields[0],
                    record.fields[6],
                    int(record.fields[3]),
                    int(record.fields[4]),
                )
            )
            _merge_transcript_span(transcript, _record_span(record.fields))

    return parsed


def validate_annotation_reference(annotation: ParsedAnnotation, lengths: dict[str, int]) -> None:
    """Require annotation records to use the reference assembly coordinates."""
    for record in annotation.records:
        seqid, _, start, end = _record_span(record.fields)
        if seqid not in lengths:
            raise ValueError(
                f"{annotation.path}:{record.line_number}: "
                f"Sequence {seqid!r} is absent from the genome FASTA."
            )
        if not 1 <= start <= end <= lengths[seqid]:
            raise ValueError(
                f"{annotation.path}:{record.line_number}: "
                f"Coordinates {start}-{end} are outside {seqid!r} "
                f"(length {lengths[seqid]}) or reversed."
            )


def records_to_drop_for_replacements(
    annotation: ParsedAnnotation,
    replacements: dict[str, str],
) -> set[int]:
    drop_indices: set[int] = set()
    replaced_transcripts = set(replacements)
    for transcript_id in replaced_transcripts:
        transcript = annotation.transcripts.get(transcript_id)
        if transcript is not None:
            drop_indices.update(transcript.record_indices)

    for gene_id, gene_record_indices in annotation.gene_records.items():
        remaining_transcripts = [
            transcript_id
            for transcript_id in annotation.gene_transcripts.get(gene_id, set())
            if transcript_id not in replaced_transcripts
        ]
        if not remaining_transcripts:
            drop_indices.update(gene_record_indices)
    return drop_indices


def rewrite_attributes(
    attributes: str,
    *,
    id_prefix: str,
    source_label: str,
    attribute_overrides: dict[str, str] | None = None,
    add_missing_attributes: set[str] | None = None,
    rename_attributes: dict[str, str] | None = None,
) -> str:
    tokens = _split_attributes(attributes)
    style = _attribute_style(tokens)
    attribute_overrides = attribute_overrides or {}
    add_missing_attributes = add_missing_attributes or set()
    rename_attributes = rename_attributes or {}
    source_seen = False
    seen_keys: set[str] = set()
    existing_keys = {token.key for token in tokens if token.separator}

    for token in tokens:
        if token.key in rename_attributes and token.separator:
            renamed_key = rename_attributes[token.key]
            if renamed_key in existing_keys:
                suffix = 2
                candidate = f"{renamed_key}_{suffix}"
                while candidate in existing_keys:
                    suffix += 1
                    candidate = f"{renamed_key}_{suffix}"
                renamed_key = candidate
            token.key = renamed_key
            existing_keys.add(token.key)
        seen_keys.add(token.key)
        if token.key in attribute_overrides and token.separator:
            token.value = attribute_overrides[token.key]
        elif token.key in ID_ATTRIBUTE_KEYS and token.separator:
            token.value = _prefix_identifier_value(token.value, id_prefix)
        if token.key == SOURCE_ATTRIBUTE_KEY:
            token.value = source_label
            source_seen = True

    for key in sorted(add_missing_attributes):
        value = attribute_overrides.get(key, "")
        if not value or key in seen_keys:
            continue
        if style == "gff":
            tokens.append(AttributeToken(key, value, "="))
        else:
            tokens.append(AttributeToken(key, value, " ", True))

    if source_label and not source_seen:
        if style == "gff":
            tokens.append(AttributeToken(SOURCE_ATTRIBUTE_KEY, source_label, "="))
        else:
            tokens.append(AttributeToken(SOURCE_ATTRIBUTE_KEY, source_label, " ", True))

    return _format_attributes(tokens)


def validate_input_file(path: str | os.PathLike[str], label: str) -> None:
    if not path:
        raise ValueError(f"{label} path is required.")
    if not os.path.exists(path):
        raise FileNotFoundError(f"{label} annotation does not exist: {path}")
    if os.path.getsize(path) == 0:
        raise ValueError(f"{label} annotation is empty: {path}")


def validate_gff_path(path: str | os.PathLike[str], label: str) -> None:
    if not _is_gff_output(path):
        raise ValueError(f"{label} must be a .gff or .gff3 file: {path}")


def validate_annotation_input_path(path: str | os.PathLike[str], label: str) -> None:
    if not _is_annotation_input(path):
        raise ValueError(f"{label} must be a .gff, .gff3, or .gtf file: {path}")


def _sanitize_source_token(value: str, fallback: str) -> str:
    token = SOURCE_TOKEN_RE.sub("_", value.strip()).strip("_.-")
    return token or fallback


def normalize_annotation_spec(
    spec: AnnotationInputSpec,
    *,
    fallback_key: str,
    fallback_label: str,
    fallback_prefix: str,
    order: int,
) -> AnnotationInputSpec:
    role = (spec.role or SOURCE_ROLE_CANDIDATE).strip().lower()
    if role not in SOURCE_ROLES:
        raise ValueError(
            f"Unsupported annotation source role for {spec.label or spec.path}: {spec.role}"
        )
    label = spec.label or fallback_label
    prefix = spec.id_prefix or _sanitize_source_token(label, fallback_prefix)
    key = spec.key or _sanitize_source_token(label.lower(), fallback_key).lower()
    if not key:
        key = fallback_key
    return AnnotationInputSpec(
        path=spec.path,
        label=label,
        role=role,
        key=f"{order:03d}_{key}",
        id_prefix=prefix,
    )


def parse_annotation_cli_spec(
    value: str,
    *,
    role: str,
    index: int,
) -> AnnotationInputSpec:
    if "=" in value:
        label, path = value.split("=", 1)
        label = label.strip()
        path = path.strip()
    else:
        label = f"{role.upper()}{index}"
        path = value.strip()
    if not path:
        raise ValueError(f"Annotation spec is missing a path: {value}")
    return AnnotationInputSpec(path=path, label=label, role=role)


def read_source_annotation(
    spec: AnnotationInputSpec,
    *,
    order: int,
) -> SourceAnnotation:
    validate_input_file(spec.path, spec.label)
    validate_annotation_input_path(spec.path, spec.label)
    return SourceAnnotation(
        key=spec.key,
        label=spec.label,
        id_prefix=spec.id_prefix,
        annotation=read_annotation(spec.path),
        role=spec.role,
        order=order,
    )


def records_to_drop_for_unselected(
    annotation: ParsedAnnotation,
    selected_transcripts: set[str],
) -> set[int]:
    drop_indices: set[int] = set()
    for transcript_id, transcript in annotation.transcripts.items():
        if transcript_id not in selected_transcripts:
            drop_indices.update(transcript.record_indices)

    for gene_id, gene_record_indices in annotation.gene_records.items():
        remaining_transcripts = [
            transcript_id
            for transcript_id in annotation.gene_transcripts.get(gene_id, set())
            if transcript_id in selected_transcripts
        ]
        if not remaining_transcripts:
            drop_indices.update(gene_record_indices)
    return drop_indices
