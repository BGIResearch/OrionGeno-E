"""Offline, sequence-bound protein region annotations for evidence auditing."""

from __future__ import annotations

import hashlib
import json
import re


def load_protein_domain_evidence(payload, state, *, source="<memory>"):
    if not isinstance(payload, dict) or payload.get("schema_version") != 1:
        raise ValueError("Protein domain evidence requires schema_version=1")
    records = payload.get("proteins")
    if not isinstance(records, list):
        raise ValueError("Protein domain evidence requires a proteins list")
    state.protein_alignment_layers.clear()
    for record in records:
        if not isinstance(record, dict):
            raise ValueError("Protein domain entries must be objects")
        target = record.get("target")
        sequence = record.get("sequence")
        length = record.get("query_length")
        expected = record.get("sequence_sha256")
        if not isinstance(target, str) or not target or any(character.isspace() for character in target):
            raise ValueError("Protein domain entries require an exact target identifier")
        if not isinstance(sequence, str) or not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWYBXZJUO]+", sequence):
            raise ValueError(f"Invalid protein domain sequence: {target}")
        if type(length) is not int or length != len(sequence):
            raise ValueError(f"Protein domain query length mismatch: {target}")
        digest = hashlib.sha256(sequence.encode()).hexdigest()
        if expected != digest:
            raise ValueError(f"Protein domain sequence SHA-256 mismatch: {target}")
        domains = record.get("domains")
        if not isinstance(domains, list):
            raise ValueError(f"Protein domain annotations must be a list: {target}")
        for domain in domains:
            if not isinstance(domain, dict):
                raise ValueError(f"Invalid protein domain annotation: {target}")
            start, end = domain.get("start1"), domain.get("end1")
            if type(start) is not int or type(end) is not int or not 1 <= start <= end <= length:
                raise ValueError(f"Protein domain coordinates out of range: {target}")
            if not domain.get("name") or not (domain.get("source") or record.get("source")):
                raise ValueError(f"Protein domain annotation requires name and source: {target}")
        canonical = json.loads(json.dumps(record))
        previous = state.protein_domain_evidence.get(target)
        if previous is not None and previous["record"] != canonical:
            raise ValueError(f"Conflicting protein domain evidence: {target}")
        if previous is None:
            state.protein_domain_evidence[target] = {
                "record": canonical, "sources": [source],
                "binding_status": "actual_input_sequence_unavailable",
                "observed_sequence_sha256": [],
            }
        elif source not in previous["sources"]:
            previous["sources"].append(source)


def verify_domain_protein_sequence(state, target, sequence):
    annotation = state.protein_domain_evidence.get(target)
    if annotation is None:
        return
    state.protein_alignment_layers.clear()
    digest = hashlib.sha256(sequence.upper().rstrip("*").encode()).hexdigest()
    observed = annotation["observed_sequence_sha256"]
    if digest not in observed:
        observed.append(digest)
    annotation["binding_status"] = (
        "actual_input_sequence_verified"
        if observed == [annotation["record"]["sequence_sha256"]]
        else "actual_input_sequence_conflict"
    )


def bound_protein_domains(state, metadata):
    target = metadata.get("target", "")
    annotation = state.protein_domain_evidence.get(target)
    if annotation is None:
        return (), {"status": "not_provided", "target": target}
    record = annotation["record"]
    binding = {
        "status": annotation["binding_status"], "target": target,
        "sequence_sha256": record["sequence_sha256"],
        "observed_sequence_sha256": annotation["observed_sequence_sha256"],
        "source": record.get("source", ""), "input_sources": annotation["sources"],
        "annotation_count": len(record["domains"]),
        "absence_interpretation": "no_annotated_regions_is_not_evidence_of_no_domains",
    }
    if (metadata.get("paf") or {}).get("query_length") != record["query_length"]:
        binding["status"] = "raw_query_length_mismatch"
    if binding["status"] != "actual_input_sequence_verified":
        return (), binding
    domains = tuple({"source": record.get("source", ""), **domain} for domain in record["domains"])
    return domains, binding
