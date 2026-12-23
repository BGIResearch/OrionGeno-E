"""Annotation and evidence records shared by merge components."""

from __future__ import annotations

import os
from dataclasses import dataclass, field

from ..evidence_tools.junction_read_stats import JunctionReadObservation
from .constants import (
    SOURCE_ROLE_CANDIDATE,
    SOURCE_ROLE_TRUSTED,
)


@dataclass(frozen=True)
class TranscriptCodingQc:
    status: str
    reasons: tuple[str, ...]
    cds_nt: int
    cds_aa: int
    start_codon: str = ""
    stop_codon: str = ""
    internal_stop_count: int = 0


@dataclass(frozen=True)
class CodingQcRepair:
    """A CDS transplant that repaired one prediction transcript in place."""

    original_qc: TranscriptCodingQc
    repaired_qc: TranscriptCodingQc
    donor_source_key: str
    donor_source_label: str
    donor_source_path: str
    donor_transcript_id: str
    donor_gene_id: str
    compatibility: str
    overlap_fraction: float


@dataclass
class AnnotationRecord:
    fields: list[str]
    line_number: int
    record_id: str = ""
    parents: tuple[str, ...] = ()
    gene_id: str = ""
    transcript_id: str = ""


@dataclass
class TranscriptBundle:
    transcript_id: str
    gene_id: str = ""
    record_indices: set[int] = field(default_factory=set)
    exon_segments: list[tuple[str, str, int, int]] = field(default_factory=list)
    cds_segments: list[tuple[str, str, int, int]] = field(default_factory=list)
    cds_phase_segments: list[tuple[str, str, int, int, str]] = field(default_factory=list)
    transcript_span: tuple[str, str, int, int] | None = None
    has_explicit_utr: bool = False


@dataclass
class ParsedAnnotation:
    path: str
    records: list[AnnotationRecord] = field(default_factory=list)
    comments: int = 0
    transcripts: dict[str, TranscriptBundle] = field(default_factory=dict)
    gene_records: dict[str, set[int]] = field(default_factory=dict)
    gene_transcripts: dict[str, set[str]] = field(default_factory=dict)


@dataclass
class SourceAnnotation:
    key: str
    label: str
    id_prefix: str
    annotation: ParsedAnnotation
    role: str = SOURCE_ROLE_TRUSTED
    order: int = 0
    drop_indices: set[int] = field(default_factory=set)
    prediction: bool | None = None
    vote_group: str = ""


@dataclass
class ClusterTranscript:
    source: SourceAnnotation
    transcript: TranscriptBundle
    span: tuple[str, str, int, int]


@dataclass(frozen=True)
class AnnotationInputSpec:
    path: str | os.PathLike[str]
    label: str
    role: str = SOURCE_ROLE_CANDIDATE
    key: str = ""
    id_prefix: str = ""


@dataclass
class TranscriptRef:
    source: SourceAnnotation
    transcript: TranscriptBundle


@dataclass(frozen=True)
class EvidenceRecordRef:
    """Concrete transcript record behind an RNA/protein support relationship."""

    source_key: str
    source_label: str
    source_path: str
    transcript_id: str
    gene_id: str = ""


@dataclass
class DecisionEvidenceIndex:
    rna_introns: dict[tuple[str, str, int, int], set[str]] = field(default_factory=dict)
    rna_spans: list[tuple[str, str, int, int, str]] = field(default_factory=list)
    rna_span_index: dict[tuple[str, str], list[tuple[int, int, str]]] = field(default_factory=dict)
    rna_intron_records: dict[tuple[str, str, int, int], set[EvidenceRecordRef]] = field(
        default_factory=dict
    )
    rna_intron_chains: dict[tuple[tuple[str, str, int, int], ...], set[EvidenceRecordRef]] = field(
        default_factory=dict
    )
    rna_span_record_index: dict[tuple[str, str], list[tuple[int, int, EvidenceRecordRef]]] = field(
        default_factory=dict
    )
    protein_cds: dict[tuple[tuple[str, str, int, int], ...], set[str]] = field(default_factory=dict)
    protein_introns: dict[tuple[str, str, int, int], set[str]] = field(default_factory=dict)
    protein_cds_records: dict[tuple[tuple[str, str, int, int], ...], set[EvidenceRecordRef]] = (
        field(default_factory=dict)
    )
    protein_intron_records: dict[tuple[str, str, int, int], set[EvidenceRecordRef]] = field(
        default_factory=dict
    )
    splice_qc: dict[str, dict[str, str]] = field(default_factory=dict)
    splice_qc_path: str = ""
    rna_junction_stats: dict[tuple[str, int, int], list[JunctionReadObservation]] = field(
        default_factory=dict
    )
    rna_junction_stats_available: bool = False
    protein_alignment_bins: dict[tuple[str, str, int], set[EvidenceRecordRef]] = field(
        default_factory=dict
    )
    protein_alignment_segments: dict[EvidenceRecordRef, tuple[tuple[int, int], ...]] = field(
        default_factory=dict
    )
    prediction_scope: bool = False
    source_vote_groups: dict[str, str] = field(default_factory=dict)
    prediction_splice_qc: dict[tuple[str, str], dict[str, str]] = field(default_factory=dict)
    rna_chain_support: dict[tuple, tuple[int, float]] = field(default_factory=dict)
    long_chain_reads: dict[tuple, int] = field(default_factory=dict)
