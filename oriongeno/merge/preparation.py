"""Validate integration inputs, normalize destinations, and load coding references."""

from __future__ import annotations

import os
from pathlib import Path

from ..evidence_tools.fasta_io import load_genome
from ..merge_modes import (
    LEARNED_MERGE_MODES,
    MERGE_MODE_ORIGINAL,
    normalize_merge_mode,
)
from ..pseudogene_discovery import project_pseudogene_labels
from .annotation import (
    open_text,
    validate_annotation_input_path,
    validate_gff_path,
    validate_input_file,
)
from .config import (
    MergePolicy,
)
from .request import MergeInputs, MergeOutputs, MergeRequest
from .learned import feature_manifest_path, read_feature_manifest


def prepare_request(request: MergeRequest) -> tuple[MergeRequest, dict[str, str] | None]:
    """Validate and normalize paths and policy before reading annotations."""
    oriongeno_path = request.inputs.oriongeno_path
    evidence_path = request.inputs.evidence_path
    trusted_annotations = request.inputs.trusted_annotations
    candidate_annotations = request.inputs.candidate_annotations
    utr_annotations = request.inputs.utr_annotations
    rna_transcripts = request.inputs.rna_transcripts
    rna_junction_stats = request.inputs.rna_junction_stats
    protein_alignments = request.inputs.protein_alignments
    splice_qc_scores_path = request.inputs.splice_qc_scores_path
    manifest_inputs = request.inputs.manifest_inputs
    coding_qc_genome_path = request.inputs.coding_qc_genome_path
    reference_genome_path = request.inputs.reference_genome_path
    output_path = request.outputs.output_path
    decision_summary_path = request.outputs.decision_summary_path
    provenance_tsv_path = request.outputs.provenance_tsv_path
    run_manifest_path = request.outputs.run_manifest_path
    summary_path = request.outputs.summary_path
    mode = request.policy.mode
    candidate_min_support_sources = request.policy.candidate_min_support_sources
    decision_min_score = request.policy.decision_min_score
    decision_gating = request.policy.decision_gating
    oriongeno_coding_qc = request.policy.oriongeno_coding_qc
    mode = normalize_merge_mode(mode)
    if request.policy.candidate_processing not in {"rules", "full"}:
        raise ValueError("candidate_processing must be rules or full.")
    if request.policy.candidate_processing == "full" and mode == MERGE_MODE_ORIGINAL:
        raise ValueError("Full candidate processing requires Linear or Nonlinear.")
    if candidate_min_support_sources < 1:
        raise ValueError("candidate_min_support_sources must be >= 1.")
    if decision_gating.candidate_rna_min_introns < 1:
        raise ValueError("candidate_rna_min_introns must be >= 1.")
    if oriongeno_coding_qc.min_cds_nt < 1:
        raise ValueError("OrionGeno coding QC min_cds_nt must be >= 1.")
    if not 0 < oriongeno_coding_qc.replacement_min_overlap <= 1:
        raise ValueError("OrionGeno coding QC replacement_min_overlap must be in (0, 1].")
    trusted_annotations = trusted_annotations or []
    candidate_annotations = candidate_annotations or []
    utr_annotations = utr_annotations or []
    rna_transcripts = rna_transcripts or []
    rna_junction_stats = rna_junction_stats or []
    protein_alignments = protein_alignments or []
    manifest_inputs = manifest_inputs or []
    if mode == MERGE_MODE_ORIGINAL and (
        trusted_annotations
        or candidate_annotations
        or utr_annotations
        or rna_transcripts
        or rna_junction_stats
        or protein_alignments
        or splice_qc_scores_path
        or decision_summary_path
    ):
        raise ValueError("Additional annotation/decision evidence inputs require --mode Linear or Nonlinear.")
    if oriongeno_coding_qc.enabled and mode == MERGE_MODE_ORIGINAL:
        raise ValueError("OrionGeno coding QC requires --mode Linear or Nonlinear.")
    learned_inputs = (request.inputs.merge_model_path, request.inputs.merge_features_path,
                      request.inputs.merge_features_manifest_path)
    if mode == MERGE_MODE_ORIGINAL and any(learned_inputs):
        raise ValueError("Learned model/feature inputs require --mode Linear or Nonlinear.")
    if mode in LEARNED_MERGE_MODES:
        if not all(learned_inputs[:2]):
            raise ValueError(f"{mode} requires --merge-model and --merge-features; no rule-based fallback is available.")
        if not oriongeno_coding_qc.enabled:
            raise ValueError(f"{mode} requires --oriongeno-coding-qc and --coding-qc-genome.")
    if decision_min_score < 0:
        raise ValueError("decision_min_score must be >= 0.")

    validate_input_file(oriongeno_path, "OrionGeno")
    validate_input_file(evidence_path, "external evidence")
    validate_annotation_input_path(oriongeno_path, "OrionGeno annotation")
    validate_annotation_input_path(evidence_path, "External evidence annotation")
    if any(project_pseudogene_labels(evidence_path, stale_only=True)):
        raise ValueError(
            "External evidence contains obsolete OrionGeno pseudogene labels. "
            "Rebuild it from pre-label models with oriongeno.pseudogene_discovery before merging."
        )
    feature_inputs = {}
    if mode in LEARNED_MERGE_MODES:
        validate_input_file(request.inputs.merge_model_path, "Learned merge model")
        validate_input_file(request.inputs.merge_features_path, "Learned merge features")
        validate_input_file(feature_manifest_path(request.inputs), "Merge features manifest")
        feature_inputs = read_feature_manifest(request.inputs)["inputs"]
        decision_summary_path = decision_summary_path or f"{os.fspath(output_path)}.decision.tsv"
    for spec in rna_junction_stats:
        validate_input_file(spec.path, f"RNA junction stats {spec.label}")
    for spec in manifest_inputs:
        validate_input_file(spec.path, f"Manifest input {spec.label}")
    if request.inputs.tissue_support_path:
        validate_input_file(request.inputs.tissue_support_path, "Transcript tissue support")
    coding_qc_genome: dict[str, str] | None = None
    if oriongeno_coding_qc.enabled:
        validate_input_file(coding_qc_genome_path or "", "Coding-QC genome")
        with open_text(coding_qc_genome_path or "", "rt") as genome_handle:
            coding_qc_genome = load_genome(genome_handle)
        if not coding_qc_genome:
            raise ValueError("Coding-QC genome contains no FASTA records.")
    if reference_genome_path:
        if mode != MERGE_MODE_ORIGINAL:
            raise ValueError("--genome is for Original. Use --coding-qc-genome for Linear or Nonlinear.")
        validate_input_file(reference_genome_path, "Genome FASTA")
    validate_gff_path(output_path, "Merged output")

    output_path = os.fspath(output_path)
    provenance_tsv_path = os.fspath(provenance_tsv_path or f"{output_path}.provenance.tsv")
    run_manifest_path = os.fspath(run_manifest_path or f"{output_path}.run_manifest.json")
    attributes_tsv_path = os.fspath(request.outputs.attributes_tsv_path or f"{output_path}.attributes.tsv")
    input_paths = [
        oriongeno_path, evidence_path, reference_genome_path, coding_qc_genome_path, splice_qc_scores_path,
        request.inputs.tissue_support_path, *learned_inputs, *feature_inputs,
        feature_manifest_path(request.inputs) if mode in LEARNED_MERGE_MODES else None,
        *(spec.path for spec in [*trusted_annotations, *candidate_annotations, *utr_annotations,
                                *rna_transcripts, *rna_junction_stats, *protein_alignments,
                                *manifest_inputs]),
    ]
    output_paths = [output_path, summary_path, decision_summary_path,
                    provenance_tsv_path, run_manifest_path, attributes_tsv_path]
    seen_paths = {}
    for is_output, paths in ((False, input_paths), (True, output_paths)):
        for path in paths:
            if not path:
                continue
            resolved = Path(path).resolve()
            if resolved.exists():
                stat = resolved.stat()
                identity = (stat.st_dev, stat.st_ino)
            else:
                identity = resolved
            if is_output and identity in seen_paths:
                raise ValueError(f"Merge output path {path} conflicts with {seen_paths[identity]}.")
            seen_paths[identity] = path
    output_dir = os.path.dirname(os.path.abspath(output_path))
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)

    request = MergeRequest(
        MergeInputs(
            oriongeno_path=oriongeno_path,
            evidence_path=evidence_path,
            trusted_annotations=trusted_annotations,
            candidate_annotations=candidate_annotations,
            utr_annotations=utr_annotations,
            rna_transcripts=rna_transcripts,
            rna_junction_stats=rna_junction_stats,
            protein_alignments=protein_alignments,
            splice_qc_scores_path=splice_qc_scores_path,
            manifest_inputs=manifest_inputs,
            coding_qc_genome_path=coding_qc_genome_path,
            reference_genome_path=reference_genome_path,
            tissue_support_path=request.inputs.tissue_support_path,
            merge_model_path=request.inputs.merge_model_path,
            merge_features_path=request.inputs.merge_features_path,
            merge_features_manifest_path=(
                feature_manifest_path(request.inputs) if mode in LEARNED_MERGE_MODES else None
            ),
        ),
        MergeOutputs(
            output_path=output_path,
            summary_path=summary_path,
            decision_summary_path=decision_summary_path,
            provenance_tsv_path=provenance_tsv_path,
            run_manifest_path=run_manifest_path,
            attributes_tsv_path=attributes_tsv_path,
        ),
        MergePolicy(
            mode=mode,
            candidate_min_support_sources=candidate_min_support_sources,
            decision_min_score=decision_min_score,
            decision_gating=decision_gating,
            oriongeno_coding_qc=oriongeno_coding_qc,
            candidate_processing=request.policy.candidate_processing,
        ),
    )
    return request, coding_qc_genome
