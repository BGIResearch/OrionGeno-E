"""Apply Original and learned integration stages."""

from __future__ import annotations

import os
from dataclasses import asdict

from ..merge_modes import (
    MERGE_MODE_ORIGINAL,
)
from .annotation import (
    normalize_annotation_spec,
    read_annotation,
    read_source_annotation,
    records_to_drop_for_replacements,
    records_to_drop_for_unselected,
)
from .constants import (
    EVIDENCE_ID_PREFIX,
    EVIDENCE_SOURCE_LABEL,
    ORIONGENO_ID_PREFIX,
    ORIONGENO_SOURCE_LABEL,
    SOURCE_ROLE_CANDIDATE,
    SOURCE_ROLE_TRUSTED,
)
from .evidence import (
    build_decision_evidence_index,
)
from .models import (
    AnnotationInputSpec,
    SourceAnnotation,
)
from .provenance import (
    decision_provenance_attributes,
    decision_source_overrides,
    original_provenance_rows,
    write_decision_summary,
)
from .request import MergeRequest
from .learned import LearnedSelector
from .selection import (
    select_decision_transcripts,
)
from .utr import (
    decorate_selected_oriongeno_utrs,
    evidence_utr_replacements,
)
from .writer import (
    write_clustered_annotation_records,
)


def integrate_structures(request: MergeRequest, output_handle, summary, coding_qc_genome=None):
    oriongeno_path = request.inputs.oriongeno_path
    evidence_path = request.inputs.evidence_path
    output_handle.write(
        "# OrionGeno evidence merge: evidence UTRs can replace matching ORFs; "
        "gene loci are rebuilt from trimmed CDS-overlap clusters.\n"
    )
    oriongeno_annotation = read_annotation(oriongeno_path)
    evidence_annotation = read_annotation(evidence_path)
    replacements, replacement_stats = evidence_utr_replacements(
        oriongeno_annotation,
        evidence_annotation,
    )
    drop_indices = records_to_drop_for_replacements(
        oriongeno_annotation,
        replacements,
    )
    replacement_stats["oriongeno_records_dropped"] = len(drop_indices)
    sources = [
        SourceAnnotation(
            key="oriongeno",
            label=ORIONGENO_SOURCE_LABEL,
            id_prefix=ORIONGENO_ID_PREFIX,
            annotation=oriongeno_annotation,
            role=SOURCE_ROLE_TRUSTED,
            order=0,
            drop_indices=drop_indices,
        ),
        SourceAnnotation(
            key="evidence",
            label=EVIDENCE_SOURCE_LABEL,
            id_prefix=EVIDENCE_ID_PREFIX,
            annotation=evidence_annotation,
            role=SOURCE_ROLE_TRUSTED,
            order=1,
        ),
    ]
    provenance_rows = original_provenance_rows(sources, replacements)
    source_stats, clustering_stats = write_clustered_annotation_records(
        output_handle=output_handle,
        sources=sources,
        provenance_by_transcript=decision_provenance_attributes(provenance_rows),
    )
    summary["integration"] = {
        "merge_mode": MERGE_MODE_ORIGINAL,
        **replacement_stats,
        **clustering_stats,
    }
    return source_stats, provenance_rows


def integrate_learned(request: MergeRequest, output_handle, summary, coding_qc_genome=None):
    oriongeno_path = request.inputs.oriongeno_path
    evidence_path = request.inputs.evidence_path
    trusted_annotations = request.inputs.trusted_annotations
    candidate_annotations = request.inputs.candidate_annotations
    utr_annotations = request.inputs.utr_annotations
    rna_transcripts = request.inputs.rna_transcripts
    rna_junction_stats = request.inputs.rna_junction_stats
    protein_alignments = request.inputs.protein_alignments
    splice_qc_scores_path = request.inputs.splice_qc_scores_path
    coding_qc_genome_path = request.inputs.coding_qc_genome_path
    decision_summary_path = request.outputs.decision_summary_path
    oriongeno_coding_qc = request.policy.oriongeno_coding_qc
    output_handle.write(
        f"# OrionGeno evidence merge: {request.policy.mode} using RNA/protein/splice "
        "support followed by trimmed-CDS locus reconstruction.\n"
    )
    specs = [
        AnnotationInputSpec(
            path=oriongeno_path,
            label=ORIONGENO_SOURCE_LABEL,
            role=SOURCE_ROLE_TRUSTED,
            key="oriongeno",
            id_prefix=ORIONGENO_ID_PREFIX,
        ),
        AnnotationInputSpec(
            path=evidence_path,
            label=EVIDENCE_SOURCE_LABEL,
            role=SOURCE_ROLE_CANDIDATE,
            key="evidence",
            id_prefix=EVIDENCE_ID_PREFIX,
        ),
        *trusted_annotations,
        *candidate_annotations,
        *utr_annotations,
    ]
    normalized_specs = [
        normalize_annotation_spec(
            spec,
            fallback_key=f"source_{index}",
            fallback_label=f"SOURCE{index}",
            fallback_prefix=f"SOURCE{index}",
            order=index,
        )
        for index, spec in enumerate(specs)
    ]
    sources = [
        read_source_annotation(spec, order=index) for index, spec in enumerate(normalized_specs)
    ]
    learned = LearnedSelector(request.inputs, request.policy.mode, sources)
    decision_evidence = build_decision_evidence_index(
        rna_transcripts=rna_transcripts,
        rna_junction_stats=rna_junction_stats,
        protein_alignments=protein_alignments,
        splice_qc_scores=splice_qc_scores_path,
    )
    (
        selected_by_source,
        decision_stats,
        decision_rows,
    ) = select_decision_transcripts(
        sources,
        evidence=decision_evidence,
        coding_qc_genome=coding_qc_genome,
        policy=request.policy,
        learned=learned,
    )
    decision_stats.update(
        decorate_selected_oriongeno_utrs(
            sources, selected_by_source, rna_transcripts, decision_rows
        )
    )
    for source in sources:
        source.drop_indices |= records_to_drop_for_unselected(
            source.annotation,
            selected_by_source[source.key],
        )
    source_stats, clustering_stats = write_clustered_annotation_records(
        output_handle=output_handle,
        sources=sources,
        provenance_by_transcript=decision_provenance_attributes(decision_rows),
        source_overrides_by_transcript=decision_source_overrides(decision_rows),
    )
    provenance_rows = decision_rows
    summary["integration"] = {
        **decision_stats,
        **clustering_stats,
    }
    summary["learned_selector"] = learned.metadata
    summary["decision_evidence"] = {
        "rna_transcripts": [
            {"label": spec.label, "path": os.fspath(spec.path)} for spec in rna_transcripts
        ],
        "rna_junction_stats": [
            {"label": spec.label, "path": os.fspath(spec.path)} for spec in rna_junction_stats
        ],
        "rna_junction_stats_coordinates": len(decision_evidence.rna_junction_stats),
        "protein_alignments": [
            {"label": spec.label, "path": os.fspath(spec.path)} for spec in protein_alignments
        ],
        "splice_qc_scores": os.fspath(splice_qc_scores_path) if splice_qc_scores_path else "",
        "oriongeno_coding_qc": asdict(oriongeno_coding_qc),
        "coding_qc_genome": os.fspath(coding_qc_genome_path) if coding_qc_genome_path else "",
    }
    if decision_summary_path:
        write_decision_summary(decision_summary_path, decision_rows)
        summary["decision_summary"] = os.fspath(decision_summary_path)
    return source_stats, provenance_rows
