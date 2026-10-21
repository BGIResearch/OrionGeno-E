import hashlib
import io

import pytest

from oriongeno.evidence_tools.protein_evidence.domain_evidence import (
    bound_protein_domains, load_protein_domain_evidence,
)
from oriongeno.evidence_tools.protein_evidence.loading import load_protein_functions
from oriongeno.evidence_tools.protein_evidence.models import CombineState


def payload(sequence="MAAAA", target="XP_1.2"):
    return {"schema_version": 1, "proteins": [{
        "target": target, "query_length": len(sequence), "sequence": sequence,
        "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
        "source": "offline cached accession-version", "domains": [{
            "name": "region", "start1": 2, "end1": len(sequence),
            "partial_end": True, "raw_location": "2..>5",
        }],
    }]}


def test_domain_binding_requires_actual_input_version_length_and_sequence():
    state = CombineState()
    load_protein_domain_evidence(payload(), state, source="regions.json")
    metadata = {"target": "XP_1.2", "paf": {"query_length": 5}}
    assert bound_protein_domains(state, metadata)[1]["status"] == "actual_input_sequence_unavailable"
    load_protein_functions(io.StringIO(">XP_1.1 old_version\nMAAAA\n"), state)
    assert bound_protein_domains(state, metadata)[0] == ()
    load_protein_functions(io.StringIO(">XP_1.2 description\nMA\nAAA\n"), state)
    domains, binding = bound_protein_domains(state, metadata)
    assert binding["status"] == "actual_input_sequence_verified"
    assert domains[0]["partial_end"] is True
    assert domains[0]["raw_location"] == "2..>5"
    assert state.protein_func["XP_1.2"] == "description"
    assert bound_protein_domains(state, {"target": "XP_1.2", "paf": {"query_length": 6}})[1]["status"] == "raw_query_length_mismatch"


def test_conflicting_actual_sequences_never_keep_previous_verified_binding():
    state = CombineState()
    load_protein_domain_evidence(payload(), state)
    load_protein_functions(io.StringIO(">XP_1.2\nMAAAA\n>XP_1.2\nMCCCC\n"), state)
    domains, binding = bound_protein_domains(state, {"target": "XP_1.2", "paf": {"query_length": 5}})
    assert domains == ()
    assert binding["status"] == "actual_input_sequence_conflict"


@pytest.mark.parametrize("change", [
    {"sequence_sha256": "bad"}, {"query_length": 8},
    {"domains": [{"name": "bad", "start1": 1, "end1": 6}]},
    {"target": "not an exact identifier"},
])
def test_corrupt_domain_payload_is_rejected(change):
    data = payload()
    data["proteins"][0].update(change)
    with pytest.raises(ValueError):
        load_protein_domain_evidence(data, CombineState())


def test_missing_and_empty_domain_annotation_are_not_negative_domain_evidence():
    state = CombineState()
    assert bound_protein_domains(state, {"target": "XP_unknown"})[1]["status"] == "not_provided"
    data = payload()
    data["proteins"][0]["domains"] = []
    load_protein_domain_evidence(data, state)
    load_protein_functions(io.StringIO(">XP_1.2\nMAAAA\n"), state)
    domains, binding = bound_protein_domains(state, {"target": "XP_1.2", "paf": {"query_length": 5}})
    assert domains == ()
    assert binding["absence_interpretation"] == "no_annotated_regions_is_not_evidence_of_no_domains"


def test_loading_domain_annotations_invalidates_prior_unavailable_cache():
    state = CombineState()
    state.protein_alignment_layers["XP_1.2"] = {"domain_support": "unavailable"}
    load_protein_domain_evidence(payload(), state)
    assert state.protein_alignment_layers == {}
