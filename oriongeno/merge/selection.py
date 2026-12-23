"""Select transcripts using coding gates and locus-level arbitration."""

from __future__ import annotations

from .admission import admit_transcript
from .arbitration import resolve_locus_duplicates
from .config import (
    MergePolicy,
)
from .constants import PSEUDOGENE_CDS_CONFLICT
from .evidence import (
    source_records_by_signature,
    source_support_by_signature,
)
from .loci import pseudogene_cds_conflicts
from .models import (
    DecisionEvidenceIndex,
    SourceAnnotation,
)
from .representatives import cds_chain_replacements
from .scoring import decision_metrics_for_ref
from .selection_coding import prepare_coding_decisions
from .selection_report import finalize_decision_rows, summarize_selection
from .transcripts import (
    transcript_intron_signature,
    transcript_orf_signature,
    transcript_ref_key,
)
from .utr import decorate_selected_oriongeno_utrs


def select_decision_transcripts(
    sources: list[SourceAnnotation],
    *,
    evidence: DecisionEvidenceIndex,
    policy: MergePolicy,
    coding_qc_genome: dict[str, str] | None = None,
    learned=None,
    rna_specs=(),
) -> tuple[dict[str, set[str]], dict[str, object], list[dict[str, object]]]:
    """Run coding preparation, admission, locus arbitration, and reporting in order."""
    refs, coding = prepare_coding_decisions(sources, coding_qc_genome, policy.oriongeno_coding_qc)
    source_labels = {source.key: source.label for source in sources}
    source_cds_support = source_support_by_signature(refs, transcript_orf_signature)
    source_cds_records = source_records_by_signature(refs, transcript_orf_signature)
    source_intron_support = source_support_by_signature(refs, transcript_intron_signature)
    metrics_by_key = {}
    selected = set()
    for ref in refs:
        metrics = decision_metrics_for_ref(
            ref,
            source_cds_support=source_cds_support,
            source_cds_records=source_cds_records,
            source_intron_support=source_intron_support,
            source_labels=source_labels,
            evidence=evidence,
            gating=policy.decision_gating,
        )
        metrics_by_key[transcript_ref_key(ref)] = metrics
        if learned is not None:
            metrics.update(merge_method=policy.mode, learned_eligible=False)
        admit_transcript(ref, metrics, selected, coding, policy, learned=learned)
    arbitration = resolve_locus_duplicates(refs, metrics_by_key, selected)
    conflicts = pseudogene_cds_conflicts([ref for ref in refs if transcript_ref_key(ref) in selected])
    selected -= conflicts
    for key in conflicts:
        metrics_by_key[key].update(action="drop", reason=PSEUDOGENE_CDS_CONFLICT)
    if rna_specs:
        admitted = {source.key: set() for source in sources}
        for source_key, tid in selected:
            admitted[source_key].add(tid)
        decorate_selected_oriongeno_utrs(sources, admitted, rna_specs, metrics_by_key.values())
    replacements = cds_chain_replacements(
        (ref for ref in refs if transcript_ref_key(ref) in selected), metrics_by_key, evidence
    )
    selected.difference_update(replacements)
    for key in replacements:
        metrics_by_key[key].update(action="drop_same_cds_duplicate", reason="lower_same_cds_chain_rank")
    # Earlier arbitration may have named an intermediate winner.
    for key, row in metrics_by_key.items():
        previous = (row.get("replaced_by_source_key"), row.get("replaced_by_transcript_id"))
        winner = replacements.get(key) or replacements.get(previous)
        if winner:
            row.update(replaced_by_source_key=winner[0], replaced_by_transcript_id=winner[1],
                       replaced_by_provenance_id=metrics_by_key[winner]["provenance_id"])
    selected_by_source, rows = finalize_decision_rows(sources, refs, metrics_by_key, selected)
    stats = summarize_selection(refs, selected, rows, coding, arbitration, evidence, policy)
    stats["cds_chain_duplicates_dropped"] = len(replacements)
    stats["same_cds_duplicates_dropped"] += len(replacements)
    stats["rna_utr_updated_transcripts"] = sum(
        metrics_by_key[key].get("rna_utr_updated") == "true" for key in selected
    )
    stats["pseudogene_final_cds_conflicts"] = len(conflicts)
    return selected_by_source, stats, rows
