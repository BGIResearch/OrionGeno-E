"""Explain protein homology review without asserting coding origin or recoding."""

from __future__ import annotations

from .evidence_tools.protein_evidence.alignment_layers import (
    alignment_evidence_layers, project_alignment_events,
)
from .evidence_tools.protein_evidence.candidate_retry import external_support_details, protein_quality
from .evidence_tools.protein_evidence.domain_evidence import bound_protein_domains


def _global_quality(quality):
    identity, coverage = quality.get("conservative_identity"), quality.get("query_coverage")
    if any(value is not None and value < 0.8 for value in (identity, coverage)):
        return "weak"
    if all(value is not None and 0.8 <= value <= 1 for value in (identity, coverage)):
        return "strong"
    return "unknown"


def candidate_protein_layers(state, identifiers, exons, strand, sequence, *, review_required=False):
    evidence = []
    locations = set()
    warnings = []
    reviews = []
    for identifier in sorted(identifiers):
        if identifier not in state.protein:
            continue
        metadata = state.protein_alignment_quality.get(identifier) or {}
        quality = protein_quality(state.protein[identifier], metadata or None)
        domains, binding = bound_protein_domains(state, metadata)
        if identifier not in state.protein_alignment_layers:
            layers = alignment_evidence_layers(metadata, domains=domains)
            layers["global_quality_status"] = _global_quality(quality)
            layers["domain_binding"] = binding
            layers["raw_alignment_provenance"] = {
                key: metadata.get(key) for key in (
                    "source", "raw_line", "raw_alignment_id", "raw_target", "match_status",
                    "cds_coords", "raw_cds_phases", "catalog_cds_phases", "provenance",
                )
            }
            layers["raw_paf"] = metadata.get("paf")
            state.protein_alignment_layers[identifier] = layers
        layers = state.protein_alignment_layers[identifier]
        projection = project_alignment_events(layers, exons, strand, sequence)
        cds_coordinates = metadata.get("cds_coords") or tuple(
            (int(fields[3]), int(fields[4]))
            for line in state.protein_cds.get(identifier, [])
            if len(fields := line.split("\t")) >= 9
        )
        compatibility = external_support_details(tuple(exons), tuple(sorted(cds_coordinates)))
        projection["catalog_CDS_compatibility"] = compatibility
        evidence.append({"protein_id": identifier, "alignment": layers, "RNA_projection": projection})
        for event in projection.get("events", []):
            for start, end in event.get("genomic_intervals", []):
                locations.add(f"{event.get('cg_op', event.get('type', 'event'))}:{metadata.get('seqid', '')}:{start}-{end}")
        if layers.get("parse_status") != "valid" and review_required:
            reviews.append("alignment_defect_location_unavailable")
        if review_required:
            strong_domains = [domain for domain in layers.get("domains", []) if domain.get("quality_status") == "strong"]
            if any(domain.get("event_indices") for domain in strong_domains):
                reviews.append("domain_supported_disruption_coding_origin_unresolved")
            elif layers.get("global_quality_status") == "strong":
                reviews.append("high_homology_disruption_coding_origin_unresolved")
            else:
                reviews.append("alignment_disruption_context_unresolved")
            if layers.get("global_quality_status") == "weak":
                warnings.append("weak_global_protein_alignment")
            if binding["status"] != "actual_input_sequence_verified":
                warnings.append("protein_domain_evidence_unavailable")
            elif not domains:
                warnings.append("no_annotated_domain_is_not_negative_evidence")
            if compatibility and not compatibility["retry_compatible"]:
                warnings.append("protein_CDS_boundary_not_retry_compatible")
            if projection.get("summary", {}).get("events_sequence_mismatch"):
                reviews.append("alignment_event_sequence_mismatch")
            for event in projection.get("events", []):
                if event.get("type") == "internal_stop" and event.get("same_frame_atg_orfs", {}).get("count") == 0:
                    warnings.append("aligned_stop_not_in_ATG_started_RNA_ORF")
    globals_present = [item["alignment"]["global_quality_status"] for item in evidence]
    domain_statuses = [
        domain.get("quality_status", "unknown")
        for item in evidence for domain in item["alignment"].get("domains", [])
    ]
    defect_statuses = [item["alignment"].get("defect_status", "unknown") for item in evidence]
    return {
        "global_quality_status": "strong" if "strong" in globals_present else "weak" if globals_present and set(globals_present) == {"weak"} else "unknown",
        "domain_support": "strong_annotated_region" if "strong" in domain_statuses else "weak_annotated_region" if domain_statuses and set(domain_statuses) == {"weak"} else "unavailable",
        "defect_status": "defective" if "defective" in defect_statuses else "clear" if defect_statuses and set(defect_statuses) == {"clear"} else "unknown",
        "review_reasons": tuple(dict.fromkeys(reviews)),
        "warnings": tuple(dict.fromkeys(warnings)),
        "defect_locations": "|".join(sorted(locations)), "evidence": evidence,
        "coding_origin": "not_assessed", "automatic_pseudogene_call": False,
    }
