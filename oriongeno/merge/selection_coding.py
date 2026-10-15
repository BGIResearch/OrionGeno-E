"""Prepare coding repairs and attach coding evidence to decision rows."""

from __future__ import annotations

from dataclasses import dataclass

from .biotypes import (
    explicit_annotation_class,
)
from .coding import (
    find_coding_replacements,
    repair_coding_models,
)
from .config import OrionGenoCodingQc
from .evidence import (
    collect_transcript_refs,
)
from .models import (
    CodingQcRepair,
    EvidenceRecordRef,
    SourceAnnotation,
    TranscriptCodingQc,
    TranscriptRef,
)
from .provenance import (
    evidence_relationship,
)
from .transcripts import (
    transcript_ref_key,
)


@dataclass
class CodingDecisions:
    repairs: dict[tuple[str, str], CodingQcRepair]
    results: dict[tuple[str, str], TranscriptCodingQc]
    replacements: dict[tuple[str, str], tuple[tuple[str, str], str]]
    origins: dict[tuple[str, str], list[tuple[str, str]]]


def prepare_coding_decisions(
    sources: list[SourceAnnotation],
    coding_qc_genome: dict[str, str] | None,
    coding_qc: OrionGenoCodingQc,
) -> tuple[list[TranscriptRef], CodingDecisions]:
    coding_qc_repairs: dict[tuple[str, str], CodingQcRepair] = {}
    if coding_qc.enabled and coding_qc.repair_with_evidence:
        if coding_qc_genome is None:
            raise ValueError("OrionGeno coding QC requires a loaded genome sequence.")
        coding_qc_repairs = repair_coding_models(
            collect_transcript_refs(sources),
            genome=coding_qc_genome,
            config=coding_qc,
        )
    refs = collect_transcript_refs(sources)

    coding_qc_by_key: dict[tuple[str, str], TranscriptCodingQc] = {}
    coding_qc_replacements: dict[tuple[str, str], tuple[tuple[str, str], str]] = {}
    coding_qc_replacement_origins: dict[tuple[str, str], list[tuple[str, str]]] = {}
    if coding_qc.enabled:
        if coding_qc_genome is None:
            raise ValueError("OrionGeno coding QC requires a loaded genome sequence.")
        (
            coding_qc_by_key,
            coding_qc_replacements,
            coding_qc_replacement_origins,
        ) = find_coding_replacements(
            refs,
            genome=coding_qc_genome,
            config=coding_qc,
        )

    return refs, CodingDecisions(
        coding_qc_repairs, coding_qc_by_key, coding_qc_replacements, coding_qc_replacement_origins
    )


def attach_coding_metrics(ref, metrics, coding):
    key = transcript_ref_key(ref)
    coding_qc_repairs = coding.repairs
    coding_qc_by_key = coding.results
    coding_qc_replacements = coding.replacements
    coding_qc_replacement_origins = coding.origins
    annotation_class = explicit_annotation_class(ref)
    metrics["annotation_class"] = annotation_class
    coding_result = coding_qc_by_key.get(key)
    replacement = coding_qc_replacements.get(key)
    replacement_origins = coding_qc_replacement_origins.get(key, [])
    metrics["coding_qc_status"] = (
        coding_result.status if coding_result is not None else "not_applicable"
    )
    metrics["coding_qc_reasons"] = (
        ",".join(coding_result.reasons) if coding_result is not None else ""
    )
    metrics["coding_qc_cds_nt"] = coding_result.cds_nt if coding_result is not None else ""
    metrics["coding_qc_cds_aa"] = coding_result.cds_aa if coding_result is not None else ""
    metrics["coding_qc_start_codon"] = (
        coding_result.start_codon if coding_result is not None else ""
    )
    metrics["coding_qc_stop_codon"] = coding_result.stop_codon if coding_result is not None else ""
    metrics["coding_qc_internal_stop_count"] = (
        coding_result.internal_stop_count if coding_result is not None else ""
    )
    repair = coding_qc_repairs.get(key)
    metrics["coding_qc_repair_applied"] = repair is not None
    metrics["coding_qc_repair_source_key"] = repair.donor_source_key if repair is not None else ""
    metrics["coding_qc_repair_source_label"] = (
        repair.donor_source_label if repair is not None else ""
    )
    metrics["coding_qc_repair_transcript_id"] = (
        repair.donor_transcript_id if repair is not None else ""
    )
    metrics["coding_qc_repair_compatibility"] = repair.compatibility if repair is not None else ""
    metrics["coding_qc_repair_overlap_fraction"] = (
        repair.overlap_fraction if repair is not None else ""
    )
    metrics["coding_qc_original_status"] = repair.original_qc.status if repair is not None else ""
    metrics["coding_qc_original_reasons"] = (
        ",".join(repair.original_qc.reasons) if repair is not None else ""
    )
    if repair is not None:
        relationships = metrics.get("_evidence_relationships")
        if isinstance(relationships, list):
            relationships.append(
                evidence_relationship(
                    "repairs_cds",
                    EvidenceRecordRef(
                        source_key=repair.donor_source_key,
                        source_label=repair.donor_source_label,
                        source_path=repair.donor_source_path,
                        transcript_id=repair.donor_transcript_id,
                        gene_id=repair.donor_gene_id,
                    ),
                    match_fraction=repair.overlap_fraction,
                    score_counted=True,
                    note=f"compatibility={repair.compatibility}",
                )
            )
    metrics["coding_qc_replacement_for"] = ",".join(
        f"{source_key}:{transcript_id}" for source_key, transcript_id in replacement_origins
    )
    if replacement is not None:
        replacement_key, replacement_class = replacement
        metrics["replaced_by_source_key"] = replacement_key[0]
        metrics["replaced_by_transcript_id"] = replacement_key[1]
        metrics["coding_qc_replacement_class"] = replacement_class
    else:
        metrics["coding_qc_replacement_class"] = ""
    return annotation_class, coding_result, replacement, replacement_origins, repair
