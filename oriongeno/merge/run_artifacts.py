"""Write merge headers, summaries, provenance, and run manifests."""

from __future__ import annotations

import json
import os
from dataclasses import asdict

from .. import __version__
from .constants import (
    MERGED_GENE_PREFIX,
    MERGED_SOURCE_LABEL,
)
from .provenance import (
    evidence_merge_implementation_sha256,
    write_provenance_tsv,
    write_run_manifest,
)
from .request import MergeRequest
from .gff_attributes import ATTRIBUTE_PROFILE


def initialize_summary(request: MergeRequest) -> dict[str, object]:
    output_path = request.outputs.output_path
    provenance_tsv_path = request.outputs.provenance_tsv_path
    run_manifest_path = request.outputs.run_manifest_path
    mode = request.policy.mode
    summary: dict[str, object] = {
        "operation": "evidence_guided_locus_merge",
        "oriongeno_version": __version__,
        "evidence_merge_implementation_sha256": evidence_merge_implementation_sha256(),
        "notes": (
            "Evidence transcripts with the same CDS chain and UTR replace matching "
            "OrionGeno transcripts. Gene loci are rebuilt by clustering transcripts "
            "whose internally trimmed CDS blocks overlap, matching the external-evidence "
            "locus stage."
        ),
        "output": output_path,
        "prefix_ids": True,
        "set_source_column": True,
        "merged_label": MERGED_SOURCE_LABEL,
        "merged_gene_prefix": MERGED_GENE_PREFIX,
        "merge_mode": mode,
        "prefer_evidence_utr_same_orf": True,
        "rebuild_gene_loci": True,
        "sources": [],
        "provenance_tsv": provenance_tsv_path,
        "run_manifest": run_manifest_path,
        "attributes_tsv": os.fspath(request.outputs.attributes_tsv_path),
    }

    return summary


def write_header(output_handle):
    output_handle.write("##gff-version 3\n")
    output_handle.write(f"##oriongeno-version {__version__}\n")
    output_handle.write(
        "##oriongeno-evidence-merge-implementation-sha256 "
        f"{evidence_merge_implementation_sha256()}\n"
    )
    output_handle.write(f"#!oriongeno-attribute-profile {ATTRIBUTE_PROFILE}\n")


def finalize_artifacts(request: MergeRequest, summary, source_stats, provenance_rows, *, artifact_paths=None):
    artifact_paths = artifact_paths or {}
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
    output_path = request.outputs.output_path
    summary_path = request.outputs.summary_path
    decision_summary_path = request.outputs.decision_summary_path
    provenance_tsv_path = request.outputs.provenance_tsv_path
    run_manifest_path = request.outputs.run_manifest_path
    mode = request.policy.mode
    candidate_min_support_sources = request.policy.candidate_min_support_sources
    decision_min_score = request.policy.decision_min_score
    decision_gating = request.policy.decision_gating
    oriongeno_coding_qc = request.policy.oriongeno_coding_qc
    summary["sources"] = source_stats
    summary["records"] = sum(int(item["records"]) for item in source_stats)
    write_provenance_tsv(artifact_paths.get(os.fspath(provenance_tsv_path), provenance_tsv_path), provenance_rows)

    if summary_path:
        summary_path = os.fspath(summary_path)
        summary_dir = os.path.dirname(os.path.abspath(summary_path))
        if summary_dir:
            os.makedirs(summary_dir, exist_ok=True)
        with open(artifact_paths.get(summary_path, summary_path), "w", encoding="utf-8") as summary_handle:
            json.dump(summary, summary_handle, indent=2, sort_keys=True)
            summary_handle.write("\n")
        summary["summary"] = summary_path

    input_entries: list[tuple[str, str, str | os.PathLike[str]]] = [
        ("annotation", "OrionGeno", oriongeno_path),
        ("annotation", "Evidence", evidence_path),
    ]
    for spec in [*trusted_annotations, *candidate_annotations, *utr_annotations]:
        input_entries.append(("annotation", spec.label, spec.path))
    for spec in rna_transcripts:
        input_entries.append(("rna_transcript", spec.label, spec.path))
    if request.inputs.tissue_support_path:
        input_entries.append(("tissue_support", "RNA", request.inputs.tissue_support_path))
    for spec in rna_junction_stats:
        input_entries.append(("rna_junction_stats", spec.label, spec.path))
    for spec in protein_alignments:
        input_entries.append(("protein_alignment", spec.label, spec.path))
    if splice_qc_scores_path:
        input_entries.append(("splice_qc", "OrionGeno_splice_QC", splice_qc_scores_path))
    if oriongeno_coding_qc.enabled and coding_qc_genome_path:
        input_entries.append(("genome", "coding_QC_genome", coding_qc_genome_path))
    if request.inputs.reference_genome_path:
        input_entries.append(("run_context", "genome", request.inputs.reference_genome_path))
    for spec in manifest_inputs:
        input_entries.append(("run_context", spec.label, spec.path))
    for label, path in (
        ("merge_model", request.inputs.merge_model_path),
        ("merge_features", request.inputs.merge_features_path),
        ("merge_features_manifest", request.inputs.merge_features_manifest_path),
    ):
        if path:
            input_entries.append(("learned_selector", label, path))

    write_run_manifest(
        artifact_paths.get(os.fspath(run_manifest_path), run_manifest_path),
        mode=mode,
        input_entries=input_entries,
        artifact_entries=[
            ("merged_gff", output_path),
            ("provenance_tsv", provenance_tsv_path),
            ("attributes_tsv", request.outputs.attributes_tsv_path),
            ("decision_summary", decision_summary_path),
            ("merge_summary", summary_path),
        ],
        artifact_paths=artifact_paths,
        parameters={
            "gff_attributes": summary["gff_attributes"],
            **({"candidate_processing": "full"} if request.policy.candidate_processing == "full" else {}),
            "candidate_min_support_sources": candidate_min_support_sources,
            "decision_min_score": decision_min_score,
            "decision_gating": asdict(decision_gating),
            "oriongeno_coding_qc": asdict(oriongeno_coding_qc),
            "learned_selector": summary.get("learned_selector"),
        },
    )

    return summary
