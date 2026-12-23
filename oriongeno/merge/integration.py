"""Apply Original and learned integration stages."""

from __future__ import annotations

import os
from dataclasses import asdict

from ..evidence_tools.bam_preflight import read_fasta_dictionary
from ..merge_modes import (
    MERGE_MODE_ORIGINAL,
)
from .annotation import (
    read_annotation,
    records_to_drop_for_replacements,
    records_to_drop_for_unselected,
    validate_annotation_reference,
)
from .constants import (
    EVIDENCE_ID_PREFIX,
    EVIDENCE_SOURCE_LABEL,
    ORIONGENO_ID_PREFIX,
    ORIONGENO_SOURCE_LABEL,
    PSEUDOGENE_CDS_CONFLICT,
    SOURCE_ROLE_TRUSTED,
)
from .evidence import (
    build_decision_evidence_index,
)
from .loci import kept_transcript_refs, pseudogene_cds_conflicts
from .models import (
    DecisionEvidenceIndex,
    SourceAnnotation,
)
from .provenance import (
    decision_provenance_attributes,
    decision_source_overrides,
    original_provenance_rows,
    write_decision_summary,
)
from .request import MergeRequest
from .representatives import cds_chain_replacements
from .learned import LearnedSelector
from .predictions import configure_evidence, load_sources, prediction_queries, unique_specs
from .selection import (
    select_decision_transcripts,
)
from .utr import evidence_utr_replacements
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
    if request.inputs.reference_genome_path:
        lengths = read_fasta_dictionary(request.inputs.reference_genome_path)
        validate_annotation_reference(oriongeno_annotation, lengths)
        validate_annotation_reference(evidence_annotation, lengths)
    else:
        predicted_names = {record.fields[0] for record in oriongeno_annotation.records}
        evidence_names = {record.fields[0] for record in evidence_annotation.records}
        if predicted_names and evidence_names and predicted_names.isdisjoint(evidence_names):
            raise ValueError(
                "The annotations have no shared sequence names "
                f"(OrionGeno: {min(predicted_names)!r}, evidence: {min(evidence_names)!r}). "
                "Check the assembly and sequence names. Provide --genome if both "
                "annotations cover different contigs of the same assembly."
            )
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
    kept = kept_transcript_refs(sources)
    conflict_keys = pseudogene_cds_conflicts(kept)
    # Original has structural inputs only. Break ties by spliced length and ID.
    duplicates = cds_chain_replacements(
        (ref for ref in kept if (ref.source.key, ref.transcript.transcript_id) not in conflict_keys),
        {}, DecisionEvidenceIndex(),
    )
    if duplicates:
        for tid, old in replacements.items():
            if ("evidence", old) in duplicates:
                replacements[tid] = duplicates["evidence", old][1]
        for example in replacement_stats["replacement_examples"]:
            example["evidence_transcript"] = replacements[example["oriongeno_transcript"]]
        for source in sources:
            retained = {
                tid for tid, t in source.annotation.transcripts.items()
                if (source.key, tid) not in duplicates and t.record_indices - source.drop_indices
            }
            source.drop_indices.update(records_to_drop_for_unselected(source.annotation, retained))
    provenance_rows = original_provenance_rows(sources, replacements)
    for row in provenance_rows:
        if (row["source_key"], row["transcript_id"]) in conflict_keys:
            row.update(selected="false", reason=PSEUDOGENE_CDS_CONFLICT, confidence_tier="deferred")
    if conflict_keys:
        for source in sources:
            for transcript in source.annotation.transcripts.values():
                if (source.key, transcript.transcript_id) in conflict_keys:
                    source.drop_indices.update(transcript.record_indices)
    source_stats, clustering_stats = write_clustered_annotation_records(
        output_handle=output_handle,
        sources=sources,
        provenance_by_transcript=decision_provenance_attributes(provenance_rows),
        tissue_support_path=request.inputs.tissue_support_path,
    )
    summary["integration"] = {
        "merge_mode": MERGE_MODE_ORIGINAL,
        **replacement_stats,
        **clustering_stats,
        "cds_chain_duplicates_dropped": len(duplicates),
        "pseudogene_final_cds_conflicts": len(conflict_keys),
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
    full = request.policy.candidate_processing == "full"
    sources = load_sources(oriongeno_path, evidence_path, trusted_annotations,
                           candidate_annotations, utr_annotations, full=full)
    if coding_qc_genome is not None:
        lengths = {name: len(sequence) for name, sequence in coding_qc_genome.items()}
        for source in sources:
            validate_annotation_reference(source.annotation, lengths)
    learned = LearnedSelector(request.inputs, request.policy.mode, sources, full=full)
    if full:
        prediction_paths = [source.annotation.path for source in sources if source.prediction]
        rna_transcripts = unique_specs(rna_transcripts, exclude=prediction_paths)
        protein_alignments = unique_specs(protein_alignments, exclude=prediction_paths)
    decision_evidence = build_decision_evidence_index(
        rna_transcripts=rna_transcripts,
        rna_junction_stats=rna_junction_stats,
        protein_alignments=protein_alignments,
        splice_qc_scores=splice_qc_scores_path,
    )
    if full:
        configure_evidence(decision_evidence, sources, prediction_queries(sources), learned.splice_qc)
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
        rna_specs=rna_transcripts,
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
        tissue_support_path=request.inputs.tissue_support_path,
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
