"""Serialize decision records, provenance, and implementation fingerprints."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import subprocess
from pathlib import Path
from typing import Iterable

from .learned_schema import LEARNED_COLUMNS
from .. import __version__
from .annotation import (
    prefix_one_identifier,
)
from .constants import (
    CODING_SOURCE_FEATURES,
    EVIDENCE_SOURCE_LABEL,
    EXON_FEATURE,
    ORIONGENO_SOURCE_LABEL,
    UTR_FEATURES,
)
from .models import (
    EvidenceRecordRef,
    SourceAnnotation,
    TranscriptBundle,
)
from .transcripts import (
    phase_signature_text,
    signature_text,
    transcript_intron_signature,
    transcript_orf_signature,
    transcript_phase_signature,
)


def evidence_merge_implementation_sha256() -> str:
    """Fingerprint every module that now owns part of the merge implementation."""
    directory = Path(__file__).resolve().parent
    digest = hashlib.sha256()
    for path in sorted(directory.glob("*.py")):
        payload = path.read_bytes()
        digest.update(path.name.encode("utf-8") + b"\0")
        digest.update(str(len(payload)).encode("ascii") + b"\0")
        digest.update(payload)
    return digest.hexdigest()


def label_text(labels: Iterable[str]) -> str:
    return ",".join(sorted({label for label in labels if label}))


def _fraction_text(value: float | None) -> str:
    if value is None:
        return "NA"
    return f"{value:.3f}".rstrip("0").rstrip(".")


def stable_provenance_id(source_key: str, transcript: TranscriptBundle) -> str:
    payload = "\n".join(
        (
            source_key,
            transcript.transcript_id,
            signature_text(transcript_orf_signature(transcript)),
            phase_signature_text(transcript_phase_signature(transcript)),
            signature_text(transcript_intron_signature(transcript)),
            signature_text((transcript.transcript_span,) if transcript.transcript_span else None),
        )
    )
    return f"PRV_{hashlib.sha256(payload.encode('utf-8')).hexdigest()[:20]}"


def evidence_relationship(
    relationship_type: str,
    record: EvidenceRecordRef,
    *,
    match_fraction: float | None = None,
    score_counted: bool = False,
    note: str = "",
) -> dict[str, object]:
    return {
        "relationship_type": relationship_type,
        "evidence_source_key": record.source_key,
        "evidence_source_label": record.source_label,
        "evidence_source_path": record.source_path,
        "evidence_record_id": record.transcript_id,
        "evidence_gene_id": record.gene_id,
        "match_fraction": match_fraction,
        "score_counted": score_counted,
        "note": note,
    }


def record_support_fractions(
    introns: set[tuple[str, str, int, int]],
    record_mapping: dict[tuple[str, str, int, int], set[EvidenceRecordRef]],
) -> dict[EvidenceRecordRef, float]:
    if not introns:
        return {}
    counts: dict[EvidenceRecordRef, int] = {}
    for intron in introns:
        for record in record_mapping.get(intron, set()):
            counts[record] = counts.get(record, 0) + 1
    return {record: count / len(introns) for record, count in counts.items()}


def record_ids(records: Iterable[EvidenceRecordRef]) -> str:
    return "|".join(sorted({f"{record.source_label}:{record.transcript_id}" for record in records}))


def write_decision_summary(
    decision_summary_path: str | os.PathLike[str],
    rows: list[dict[str, object]],
) -> None:
    path = os.fspath(decision_summary_path)
    output_dir = os.path.dirname(os.path.abspath(path))
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)
    columns = [
        "source_key",
        "source_label",
        "source_role",
        "transcript_id",
        "gene_id",
        "provenance_id",
        "origin_source_path",
        "final_transcript_id",
        "decision_locus",
        "selected",
        "action",
        "reason",
        "replaced_by_provenance_id",
        "replaced_by_source_key",
        "replaced_by_transcript_id",
        "attribution_mode",
        "agreement_type",
        "contributing_sources",
        "cds_source",
        "utr_source",
        "oriongeno_transcript_id",
        "evidence_transcript_id",
        "hybrid_contribution_role",
        "coding_qc_status",
        "coding_qc_reasons",
        "coding_qc_cds_nt",
        "coding_qc_cds_aa",
        "coding_qc_start_codon",
        "coding_qc_stop_codon",
        "coding_qc_internal_stop_count",
        "coding_qc_repair_applied",
        "coding_qc_original_status",
        "coding_qc_original_reasons",
        "coding_qc_repair_source_key",
        "coding_qc_repair_source_label",
        "coding_qc_repair_transcript_id",
        "coding_qc_repair_compatibility",
        "coding_qc_repair_overlap_fraction",
        "coding_qc_replacement_class",
        "coding_qc_replacement_for",
        "annotation_class",
        "confidence_tier",
        "decision_score",
        *LEARNED_COLUMNS,
        "source_prior_score_contribution",
        "rna_score_contribution",
        "protein_score_contribution",
        "cross_source_score_contribution",
        "utr_score_contribution",
        "splice_score_contribution",
        "model_score_contribution",
        "intron_support_fraction",
        "rna_splice_support_fraction",
        "rna_support_level",
        "protein_support_level",
        "protein_alignment_level",
        "protein_alignment_overlap_nt",
        "protein_alignment_query_cds_fraction",
        "protein_alignment_record_cds_fraction",
        "protein_alignment_best_evidence_id",
        "protein_alignment_evidence_ids",
        "cds_support_sources",
        "intron_support_sources",
        "rna_span_support_sources",
        "protein_support",
        "rna_support",
        "rna_splice_support",
        "rna_exact_chain_support",
        "rna_exact_chain_evidence_ids",
        "rna_contributing_evidence_ids",
        "protein_exact_cds_evidence_ids",
        "protein_contributing_evidence_ids",
        "rna_splice_low_rescue",
        "model_splice_high_rescue",
        "utr_support",
        "splice_qc_confidence",
        "splice_qc_score",
        "has_utr",
        "cds_signature",
        "cds_phase_signature",
        "intron_signature",
        "intron_count",
        "rna_junction_stats_intron_fraction",
        "rna_junction_alignment_count_min",
        "rna_junction_alignment_count_mean",
        "rna_junction_unique_alignment_count_min",
        "rna_junction_unique_alignment_count_mean",
        "rna_junction_high_mapq_fraction",
        "rna_junction_mean_mapq",
        "rna_junction_min_anchor_bp",
        "rna_junction_mean_anchor_bp",
        "rna_junction_sample_breadth_min",
        "rna_junction_sample_breadth_mean",
        "rna_junction_strand_consistency",
        "rna_short_junction_alignment_count_min",
        "rna_long_junction_alignment_count_min",
        "cds_support_source_count",
        "evidence_independent_source_count",
        "cross_source_cds_support",
        "cross_source_exact_cds_score_support",
        "protein_cds_support",
        "protein_intron_support_fraction",
        "rna_intron_support",
        "rna_span_support",
        "candidate_exact_cds_support",
        "candidate_required_independent_sources",
        "candidate_rna_structure_support",
        "candidate_strong_structure_support",
        "rna_utr_updated",
        "rna_utr_source",
        "rna_utr_transcript_id",
        "rna_utr_source_path",
        "rna_utr_compatible_count",
        "rna_utr_original_span",
        "rna_utr_final_span",
    ]
    with open(path, "w", encoding="utf-8") as output_handle:
        output_handle.write("\t".join(columns) + "\n")
        for row in rows:
            rendered: list[str] = []
            for column in columns:
                value = row.get(column, "")
                if column == "decision_score" and value != "":
                    value = f"{float(value):.3f}".rstrip("0").rstrip(".")
                elif column.endswith("_score_contribution") and value != "":
                    value = f"{float(value):.3f}".rstrip("0").rstrip(".")
                elif column in {
                    "intron_support_fraction",
                    "rna_splice_support_fraction",
                    "protein_intron_support_fraction",
                }:
                    value = _fraction_text(value if isinstance(value, float) else None)
                elif column.startswith(
                    ("rna_junction_", "rna_short_junction_", "rna_long_junction_")
                ):
                    if value is None or value == "":
                        value = ""
                    elif isinstance(value, float):
                        value = f"{value:.6f}".rstrip("0").rstrip(".")
                elif isinstance(value, bool):
                    value = str(value).lower()
                rendered.append(str(value))
            output_handle.write("\t".join(rendered) + "\n")


def decision_provenance_attributes(
    rows: list[dict[str, object]],
) -> dict[tuple[str, str], dict[str, str]]:
    provenance: dict[tuple[str, str], dict[str, str]] = {}
    for row in rows:
        if row.get("selected") != "true":
            continue
        source_key = str(row.get("source_key", ""))
        transcript_id = str(row.get("transcript_id", ""))
        if not source_key or not transcript_id:
            continue
        attributes = {
            "provenance_id": str(row.get("provenance_id", "")),
            "origin_source": str(row.get("source_label", "")),
            "origin_transcript_id": transcript_id,
            "selection_reason": str(row.get("reason", "")),
            "confidence_tier": str(row.get("confidence_tier", "")),
            "decision_score": _fraction_text(float(row.get("decision_score", 0.0))),
            "rna_support_level": str(row.get("rna_support_level", "none")),
            "protein_support_level": str(row.get("protein_support_level", "none")),
            "evidence_independent_source_count": str(
                row.get("evidence_independent_source_count", 0)
            ),
        }
        for name in (
            "protein_alignment_level",
            "protein_alignment_overlap_nt",
            "protein_alignment_query_cds_fraction",
            "protein_alignment_record_cds_fraction",
            "protein_alignment_best_evidence_id",
            "utr_source",
            "rna_utr_updated",
            "rna_utr_source",
            "rna_utr_transcript_id",
            "rna_utr_source_path",
            "rna_utr_compatible_count",
            "rna_utr_original_span",
            "rna_utr_final_span",
        ):
            if row.get(name) is not None:
                attributes[name] = str(row[name])
        attributes.update({column: str(row[column]) for column in LEARNED_COLUMNS if row.get(column, "") != ""})
        splice_confidence = str(row.get("splice_qc_confidence", ""))
        if splice_confidence:
            attributes["splice_qc_confidence"] = splice_confidence
        if row.get("rna_splice_low_rescue"):
            fraction = row.get("rna_splice_support_fraction")
            attributes.update(
                {
                    "rna_splice_low_rescue": "true",
                    "rna_splice_support": str(row.get("rna_splice_support", "")).lower(),
                    "rna_splice_support_fraction": _fraction_text(
                        fraction if isinstance(fraction, float) else None
                    ),
                }
            )
        coding_qc_status = str(row.get("coding_qc_status", ""))
        if coding_qc_status and coding_qc_status != "not_applicable":
            attributes["coding_qc_status"] = coding_qc_status
        replacement_class = str(row.get("coding_qc_replacement_class", ""))
        if replacement_class:
            attributes["coding_qc_replacement_class"] = replacement_class
        if row.get("coding_qc_repair_applied"):
            attributes["coding_qc_repair"] = "true"
            attributes["coding_qc_original_reasons"] = str(
                row.get("coding_qc_original_reasons", "")
            )
            attributes["coding_qc_repair_source"] = str(
                row.get("coding_qc_repair_source_label", "")
            )
            attributes["coding_qc_repair_transcript"] = str(
                row.get("coding_qc_repair_transcript_id", "")
            )
        if row.get("attribution_mode") == "oriongeno_cds_evidence_utr":
            for key in (
                "attribution_mode",
                "agreement_type",
                "contributing_sources",
                "cds_source",
                "oriongeno_transcript_id",
                "evidence_transcript_id",
            ):
                value = str(row.get(key, ""))
                if value:
                    attributes[key] = value
        provenance[(source_key, transcript_id)] = attributes
    return provenance


def decision_source_overrides(
    rows: list[dict[str, object]],
) -> dict[tuple[str, str], dict[str, str]]:
    overrides: dict[tuple[str, str], dict[str, str]] = {}
    for row in rows:
        if row.get("selected") != "true":
            continue
        source_key = str(row.get("source_key", ""))
        transcript_id = str(row.get("transcript_id", ""))
        if not source_key or not transcript_id:
            continue
        if row.get("attribution_mode") != "oriongeno_cds_evidence_utr":
            if row.get("utr_source") == EVIDENCE_SOURCE_LABEL:
                overrides[(source_key, transcript_id)] = dict.fromkeys(
                    UTR_FEATURES, EVIDENCE_SOURCE_LABEL
                )
            continue
        # The retained Evidence record supplies the transcript span, attributes,
        # exon chain, and UTR geometry.  Only the strictly matching coding
        # features are attributed to OrionGeno.
        feature_overrides = {feature: ORIONGENO_SOURCE_LABEL for feature in CODING_SOURCE_FEATURES}
        feature_overrides.update(
            {
                feature: EVIDENCE_SOURCE_LABEL
                for feature in UTR_FEATURES | {EXON_FEATURE}
            }
        )
        overrides[(source_key, transcript_id)] = feature_overrides
    return overrides


def original_provenance_rows(
    sources: list[SourceAnnotation],
    replacements: dict[str, str],
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    replacement_origins: dict[str, list[str]] = {}
    for original_id, replacement_id in replacements.items():
        replacement_origins.setdefault(replacement_id, []).append(original_id)

    source_by_key = {source.key: source for source in sources}
    for source in sources:
        for transcript in source.annotation.transcripts.values():
            if not (transcript.record_indices - source.drop_indices):
                continue
            relationships: list[dict[str, object]] = []
            reason = "original_source_retained"
            if source.key == "evidence" and transcript.transcript_id in replacement_origins:
                reason = "original_same_cds_utr_replacement"
                original_source = source_by_key.get("oriongeno")
                if original_source is not None:
                    for original_id in sorted(replacement_origins[transcript.transcript_id]):
                        original = original_source.annotation.transcripts.get(original_id)
                        relationships.append(
                            evidence_relationship(
                                "replaces_same_cds_utr",
                                EvidenceRecordRef(
                                    source_key=original_source.key,
                                    source_label=original_source.label,
                                    source_path=original_source.annotation.path,
                                    transcript_id=original_id,
                                    gene_id=original.gene_id if original else "",
                                ),
                                match_fraction=1.0,
                                score_counted=True,
                            )
                        )
            rows.append(
                {
                    "source_key": source.key,
                    "source_label": source.label,
                    "source_role": source.role,
                    "transcript_id": transcript.transcript_id,
                    "gene_id": transcript.gene_id,
                    "provenance_id": stable_provenance_id(source.key, transcript),
                    "origin_source_path": source.annotation.path,
                    "final_transcript_id": prefix_one_identifier(
                        transcript.transcript_id,
                        source.id_prefix,
                    ),
                    "selected": "true",
                    "reason": reason,
                    "confidence_tier": "not_scored",
                    "decision_score": 0.0,
                    "rna_support_level": "not_scored",
                    "protein_support_level": "not_scored",
                    "evidence_independent_source_count": 0,
                    "_evidence_relationships": relationships,
                }
            )
    return rows


def write_provenance_tsv(
    path: str | os.PathLike[str],
    rows: list[dict[str, object]],
) -> None:
    path_text = os.fspath(path)
    output_dir = os.path.dirname(os.path.abspath(path_text))
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)
    columns = [
        "provenance_id",
        "final_transcript_id",
        "origin_source_key",
        "origin_source_label",
        "origin_source_path",
        "origin_transcript_id",
        "selection_reason",
        "confidence_tier",
        "decision_score",
        *LEARNED_COLUMNS,
        "relationship_type",
        "evidence_source_key",
        "evidence_source_label",
        "evidence_source_path",
        "evidence_record_id",
        "evidence_gene_id",
        "match_fraction",
        "score_counted",
        "note",
    ]
    with open(path_text, "w", encoding="utf-8", newline="") as output_handle:
        writer = csv.DictWriter(output_handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        for row in rows:
            if row.get("selected") != "true":
                continue
            common = {
                "provenance_id": row.get("provenance_id", ""),
                "final_transcript_id": row.get("final_transcript_id", ""),
                "origin_source_key": row.get("source_key", ""),
                "origin_source_label": row.get("source_label", ""),
                "origin_source_path": row.get("origin_source_path", ""),
                "origin_transcript_id": row.get("transcript_id", ""),
                "selection_reason": row.get("reason", ""),
                "confidence_tier": row.get("confidence_tier", ""),
                "decision_score": _fraction_text(float(row.get("decision_score", 0.0))),
            }
            common.update({column: row.get(column, "") for column in LEARNED_COLUMNS})
            writer.writerow({**common, "relationship_type": "origin", "score_counted": "false"})
            relationships = row.get("_evidence_relationships", [])
            if not isinstance(relationships, list):
                continue
            for relationship in relationships:
                if not isinstance(relationship, dict):
                    continue
                rendered = {**common, **relationship}
                fraction = relationship.get("match_fraction")
                rendered["match_fraction"] = _fraction_text(
                    fraction if isinstance(fraction, float) else None
                )
                counted = relationship.get("score_counted", False)
                rendered["score_counted"] = str(bool(counted)).lower()
                writer.writerow(rendered)


def _sha256_file(path: str | os.PathLike[str]) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as input_handle:
        for chunk in iter(lambda: input_handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _file_fingerprint(
    path: str | os.PathLike[str],
    *,
    label: str,
    kind: str,
) -> dict[str, object]:
    path_text = os.fspath(path)
    return {
        "kind": kind,
        "label": label,
        "path": os.path.abspath(path_text),
        "size_bytes": os.path.getsize(path_text),
        "sha256": _sha256_file(path_text),
    }


def _git_commit() -> str:
    try:
        result = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=Path(__file__).resolve().parent,
            check=True,
            capture_output=True,
            text=True,
            timeout=10,
        )
    except (OSError, subprocess.SubprocessError):
        return ""
    return result.stdout.strip()


def write_run_manifest(
    path: str | os.PathLike[str],
    *,
    mode: str,
    input_entries: list[tuple[str, str, str | os.PathLike[str]]],
    artifact_entries: list[tuple[str, str | os.PathLike[str] | None]],
    parameters: dict[str, object],
    artifact_paths: dict[str, str] | None = None,
) -> None:
    seen_inputs: set[tuple[str, str]] = set()
    inputs: list[dict[str, object]] = []
    for kind, label, input_path in input_entries:
        path_text = os.fspath(input_path)
        key = (kind, os.path.abspath(path_text))
        if key in seen_inputs:
            continue
        seen_inputs.add(key)
        inputs.append(_file_fingerprint(path_text, label=label, kind=kind))

    artifacts = []
    artifact_paths = artifact_paths or {}
    for label, artifact_path in artifact_entries:
        if not artifact_path:
            continue
        source = artifact_paths.get(os.fspath(artifact_path), artifact_path)
        if os.path.exists(source):
            fingerprint = _file_fingerprint(source, label=label, kind="artifact")
            fingerprint["path"] = os.path.abspath(artifact_path)
            artifacts.append(fingerprint)
    manifest = {
        "operation": "evidence_guided_locus_merge",
        "merge_mode": mode,
        "code": {
            "oriongeno_version": __version__,
            "git_commit": _git_commit(),
            "evidence_merge_implementation_sha256": evidence_merge_implementation_sha256(),
        },
        "parameters": parameters,
        "inputs": inputs,
        "artifacts": artifacts,
    }
    path_text = os.fspath(path)
    output_dir = os.path.dirname(os.path.abspath(path_text))
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)
    with open(path_text, "w", encoding="utf-8") as output_handle:
        json.dump(manifest, output_handle, indent=2, sort_keys=True)
        output_handle.write("\n")
