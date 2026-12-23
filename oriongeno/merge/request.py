"""Typed input, output, and policy boundaries for annotation integration."""

from __future__ import annotations

import os
from dataclasses import dataclass, field

from .config import DEFAULT_ORIONGENO_CODING_QC, MergePolicy
from .models import AnnotationInputSpec

AnnotationPath = str | os.PathLike[str]


@dataclass(frozen=True)
class MergeInputs:
    """Annotation sources and supporting evidence used by an integration run."""

    oriongeno_path: AnnotationPath
    evidence_path: AnnotationPath
    trusted_annotations: list[AnnotationInputSpec] = field(default_factory=list)
    candidate_annotations: list[AnnotationInputSpec] = field(default_factory=list)
    utr_annotations: list[AnnotationInputSpec] = field(default_factory=list)
    rna_transcripts: list[AnnotationInputSpec] = field(default_factory=list)
    rna_junction_stats: list[AnnotationInputSpec] = field(default_factory=list)
    protein_alignments: list[AnnotationInputSpec] = field(default_factory=list)
    manifest_inputs: list[AnnotationInputSpec] = field(default_factory=list)
    splice_qc_scores_path: AnnotationPath | None = None
    coding_qc_genome_path: AnnotationPath | None = None
    merge_model_path: AnnotationPath | None = None
    merge_features_path: AnnotationPath | None = None
    merge_features_manifest_path: AnnotationPath | None = None
    reference_genome_path: AnnotationPath | None = None
    tissue_support_path: AnnotationPath | None = None


@dataclass(frozen=True)
class MergeOutputs:
    """Destination paths; omitted audit paths are derived from the GFF path."""

    output_path: AnnotationPath
    summary_path: AnnotationPath | None = None
    decision_summary_path: AnnotationPath | None = None
    provenance_tsv_path: AnnotationPath | None = None
    run_manifest_path: AnnotationPath | None = None
    attributes_tsv_path: AnnotationPath | None = None


@dataclass(frozen=True)
class MergeRequest:
    """Public request for Original, Linear, or Nonlinear integration."""

    inputs: MergeInputs
    outputs: MergeOutputs
    policy: MergePolicy = MergePolicy()


@dataclass(frozen=True)
class StructureRuleRequest:
    """Structure-rule integration with one RNA source and one protein source.

    This entrypoint uses the two annotations, genome, RNA and protein inputs,
    and derives its audit destinations from ``outputs.output_path``.
    """

    inputs: MergeInputs
    outputs: MergeOutputs
    min_cds_nt: int = DEFAULT_ORIONGENO_CODING_QC.min_cds_nt
