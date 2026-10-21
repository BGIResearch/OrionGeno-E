import copy
import json

import pytest

from oriongeno.evidence_tools.protein_evidence.candidate_retry import (
    ProteinIntervalIndex, compatible_cds, external_support_details, protein_quality,
    retry_failed_coding_transcripts,
)
from oriongeno.evidence_tools.protein_evidence.coding import (
    override_skip_reason, process_coding_transcripts, record_coding_failure,
)
from oriongeno.evidence_tools.protein_evidence.coding_support import (
    build_start_pwm, build_transcript_sequences,
)
from oriongeno.evidence_tools.protein_evidence.loading import (
    load_annotated, load_protein_cds_into_state, load_transdecoder,
)
from oriongeno.evidence_tools.protein_evidence.models import CombineState
from oriongeno.evidence_tools.sequence_utils import reverse_complement


def make_state(*, strand="+", primary="XP_primary", alternative=True, extension=True, override=True):
    rna_exons = [(101, 185), (301, 455), (601, 760), (901, 4623)]
    canonical_cds = [(307, 455), (601, 760), (901, 1032)]
    primary_cds = [(41 if extension else 101, 185), (301, 455), (601, 760), (901, 1032)]
    canonical = "ATG" + "CAA" * 145 + "TAG"
    transcript = "C" * 91 + canonical + "C" * 3591
    genome = list("C" * 5000)
    covered = 0
    for start, end in rna_exons:
        length = end - start + 1
        genome[start - 1:end] = transcript[covered:covered + length]
        covered += length
    genome = "".join(genome)
    if strand == "-":
        genome = reverse_complement(genome)
        rna_exons = sorted((5001 - end, 5001 - start) for start, end in rna_exons)
        canonical_cds = sorted((5001 - end, 5001 - start) for start, end in canonical_cds)
        primary_cds = sorted((5001 - end, 5001 - start) for start, end in primary_cds)
    proteins = []
    selected_cds = canonical_cds if primary == "NP_alternative" else primary_cds
    for protein_id, cds in [(primary, selected_cds)] + (
        [("NP_alternative", canonical_cds)] if alternative and primary != "NP_alternative" else []
    ):
        proteins.append(f"chr\tminiprot\tgene\t{cds[0][0]}\t{cds[-1][1]}\t.\t{strand}\t.\tID={protein_id};identity=100;similarity=100\n")
        proteins.extend(f"chr\tminiprot\tCDS\t{start}\t{end}\t.\t{strand}\t0\tParent={protein_id}\n" for start, end in cds)
    annotation = [f"chr\tStringTie\ttranscript\t{rna_exons[0][0]}\t{rna_exons[-1][1]}\t.\t{strand}\t.\tID=rna;cmp_ref={primary};class_code==;xloc=L\n"]
    annotation.extend(f"chr\tStringTie\texon\t{start}\t{end}\t.\t{strand}\t.\tParent=rna\n" for start, end in rna_exons)
    state = CombineState(final_pass=True)
    load_protein_cds_into_state(proteins, state)
    load_annotated(annotation, state)
    state.genome_seqs["chr"] = genome
    load_transdecoder(["rna\t1\t592\n"] if override else [], state)
    build_transcript_sequences(state)
    build_start_pwm(state)
    return state, rna_exons, canonical_cds


@pytest.mark.parametrize("strand", ["+", "-"])
def test_retry_restores_raw_rna_and_rescues_complete_alternative(strand):
    state, rna_exons, canonical = make_state(strand=strand)
    snapshot = copy.deepcopy(state.coding_rna_originals["rna"])
    process_coding_transcripts(state)
    assert state.transcript_class["rna"] == "NA"
    assert state.coding_failures["rna"]["override_skip_reason"] == "structure_changed"
    retry_failed_coding_transcripts(state)
    assert state.transcript_class["rna"] == "k"
    assert state.transcript_cds["rna"] == "NP_alternative"
    assert state.coding_rna_originals["rna"] == snapshot
    assert [(int(fields[3]), int(fields[4])) for line in state.transcript_gff["rna"] if (fields := line.split("\t"))] == rna_exons
    failure = state.coding_failures["rna"]
    assert failure["resolved"] is True
    assert failure["winner_protein_id"] == "NP_alternative"
    assert failure["attempts"][-1]["CDS_nt"] == 441
    assert failure["attempts"][-1]["CDS_coordinates"] == [list(interval) for interval in canonical]
    assert failure["attempts"][-1]["override_applied"] is False
    assert "rna" not in state.transcript_cds_start_on_transcript
    json.dumps(failure)


def test_all_complete_projections_precede_any_candidate_repair():
    state, _, _ = make_state(extension=False)
    process_coding_transcripts(state)
    assert state.transcript_class["rna"] == "NA"
    retry_failed_coding_transcripts(state)
    failure = state.coding_failures["rna"]
    assert failure["winner_protein_id"] == "NP_alternative"
    assert [attempt["protein_id"] for attempt in failure["attempts"]] == ["XP_primary", "NP_alternative"]
    assert all(attempt["phase"] == "original_projection" for attempt in failure["attempts"])


def test_same_candidate_can_recover_without_legacy_override_after_projection_phase():
    state, _, _ = make_state(extension=False, alternative=False)
    process_coding_transcripts(state)
    retry_failed_coding_transcripts(state)
    failure = state.coding_failures["rna"]
    assert failure["winner_protein_id"] == "XP_primary"
    assert [attempt["phase"] for attempt in failure["attempts"]] == ["original_projection", "candidate_repair"]
    assert failure["attempts"][-1]["CDS_nt"] == 441


def test_failed_primary_with_complete_projection_recovers_only_after_legacy_validation_fails():
    state, _, _ = make_state(primary="NP_alternative")
    process_coding_transcripts(state)
    assert state.transcript_class["rna"] == "NA"
    assert state.coding_failures["rna"]["override_skip_reason"] == "complete_projection"
    assert state.coding_failures["rna"]["override_skip_scope"] == "failed_retry_only"
    retry_failed_coding_transcripts(state)
    assert state.transcript_class["rna"] == "k"
    assert state.coding_failures["rna"]["resolved"] is True
    assert state.coding_failures["rna"]["attempts"][0]["CDS_nt"] == 441


def test_successful_legacy_primary_keeps_its_cds_even_when_complete_projection_differs():
    state, _, _ = make_state(primary="NP_alternative", override=False)
    genome = state.genome_seqs["chr"]
    state.genome_seqs["chr"] = genome[:131] + "ATG" + genome[134:]
    load_transdecoder(["rna\t31\t532\n"], state)
    build_transcript_sequences(state)
    process_coding_transcripts(state)
    assert state.transcript_class["rna"] == "="
    assert state.transcript_cds_start["rna"] == 132
    assert state.transcript_cds_end["rna"] == 1032
    before = copy.deepcopy(state.transcript_gff)
    before_bounds = (state.transcript_cds_start["rna"], state.transcript_cds_end["rna"])
    retry_failed_coding_transcripts(state)
    assert state.transcript_gff == before
    assert (state.transcript_cds_start["rna"], state.transcript_cds_end["rna"]) == before_bounds
    assert state.coding_failures["rna"]["resolved"] is True
    assert state.coding_failures["rna"]["attempts"] == []
    assert state.coding_failures["rna"]["legacy_override_applicability"] == "complete_projection"
    assert "override_skip_reason" not in state.coding_failures["rna"]


def test_successful_primary_without_override_is_not_retried():
    state, _, _ = make_state(primary="NP_alternative", override=False)
    process_coding_transcripts(state)
    before = copy.deepcopy(state.transcript)
    retry_failed_coding_transcripts(state)
    assert state.transcript == before
    assert state.coding_failures == {}


def test_equal_length_exon_coordinate_change_invalidates_override():
    state, _, _ = make_state(primary="NP_alternative")
    fields = state.transcript_gff["rna"][0].split("\t")
    fields[3], fields[4] = str(int(fields[3]) + 1), str(int(fields[4]) + 1)
    state.transcript_gff["rna"][0] = "\t".join(fields)
    assert override_skip_reason(state, "rna", 91, 532, state.transcript_seqs["rna"]) == "structure_changed"


def test_changing_candidate_invalidates_legacy_binding():
    state, _, _ = make_state()
    state.transcript_cds["rna"] = "NP_alternative"
    assert override_skip_reason(state, "rna", 91, 532, state.transcript_seqs["rna"]) == "unbound_candidate"


def test_failure_audit_preserves_first_gate_and_all_reasons():
    state = CombineState()
    state.coding_failures["rna"] = {"reason": "override_not_applied", "resolved": True}
    record_coding_failure(state, "rna", "protein", "CDS_outside_original_RNA")
    record_coding_failure(state, "rna", "protein", "short_modified_CDS_in_weak_match")
    failure = state.coding_failures["rna"]
    assert failure["reason"] == failure["first_failure_reason"] == "CDS_outside_original_RNA"
    assert failure["failure_reasons"] == ["CDS_outside_original_RNA", "short_modified_CDS_in_weak_match"]


@pytest.mark.parametrize("attributes, expected", [
    ("identity=1;similarity=1", "weak"),
    ("identity=95;similarity=90", "unknown"),
    ("Identity=1;Positive=1", "unknown"),
    ("identity=95;similarity=90;query_coverage=1;fs=0;st=0", "strong"),
    ("Identity=1;Positive=1;query_coverage=1;Frameshift=0;StopCodon=0", "strong"),
    ("identity=NaN", "unknown"),
    ("identity=inf", "unknown"),
    ("identity=-1", "unknown"),
    ("identity=101", "unknown"),
    ("Identity=2", "unknown"),
    ("identity=99;Frameshift=1", "defective"),
    ("identity=99;StopCodon=1", "defective"),
])
def test_quality_units_finite_values_and_disabling_evidence(attributes, expected):
    record = f"chr\tminiprot\tgene\t1\t300\t.\t+\t.\tID=protein;{attributes}"
    assert protein_quality(record)["quality_status"] == expected


def test_cds_compatibility_rejects_partial_or_internal_junction_mismatch():
    rna = ((10, 100), (200, 300), (400, 500))
    assert compatible_cds(rna, ((220, 300), (400, 450)))
    assert not compatible_cds(rna, ((1, 100), (200, 300)))
    assert not compatible_cds(rna, ((50, 100), (400, 450)))


@pytest.mark.parametrize("cds, supported, retry_compatible", [
    (((7, 100), (200, 300)), True, False),
    (((10, 100), (200, 303)), True, False),
    (((10, 100), (200, 300)), True, True),
    (((1, 100), (200, 300)), True, False),
    (((1, 100), (200, 400)), False, False),
    (((10, 99), (200, 300)), False, False),
    (((10, 100), (400, 450)), False, False),
    (((101, 199),), False, False),
    (((50, 250),), False, False),
])
def test_external_support_allows_terminal_overhang_not_incompatible_splices(cds, supported, retry_compatible):
    rna = ((10, 100), (200, 300), (400, 500))
    support = external_support_details(rna, cds)
    assert bool(support) is supported
    assert compatible_cds(rna, cds) is retry_compatible
    if supported:
        assert support["retry_compatible"] is retry_compatible
        assert support["CDS_coverage"] >= 0.8


def test_external_support_eighty_percent_inclusive_boundary():
    assert external_support_details(((21, 100),), ((1, 100),))["CDS_coverage"] == 0.8
    assert not external_support_details(((22, 100),), ((1, 100),))


@pytest.mark.parametrize("quality, status, strong", [
    (";identity=100;similarity=100;query_coverage=1;fs=0;st=0", "strong", True),
    ("", "unknown", False),
])
def test_support_only_external_boundary_candidate_is_audited_not_retried(quality, status, strong):
    state, _, _ = make_state(alternative=False)
    state.protein["XP_primary"] = state.protein["XP_primary"].split(";identity=")[0] + quality + "\n"
    state.genome_seqs["chr"] = "C" * 5000
    build_transcript_sequences(state)
    process_coding_transcripts(state)
    retry_failed_coding_transcripts(state)
    failure = state.coding_failures["rna"]
    assert failure["structural_support"] is True
    assert failure["strong_support"] is strong
    assert failure["quality_status"] == status
    assert failure["supporting_protein_ids"] == ["XP_primary"]
    assert failure["attempts"] == []
    assert failure["boundary_overlap"][0]["terminal_overhang_nt"] == 60
    assert failure["boundary_overlap"][0]["retry_compatible"] is False


def test_interval_index_excludes_other_strands_neighbors_and_rna_orfs():
    state = CombineState()
    for protein_id, start, end, strand in (("wide", 1, 1000, "+"), ("nearby", 10, 20, "+"), ("opposite", 500, 600, "-"), ("XLOC_orf", 500, 600, "+")):
        state.protein[protein_id] = f"chr\tProtein\tgene\t{start}\t{end}\t.\t{strand}\t.\tID={protein_id}"
        state.protein_start[protein_id] = start
        state.protein_end[protein_id] = end
    assert ProteinIntervalIndex(state).overlapping("chr", "+", 500, 600) == ["wide"]


def test_retry_deduplication_preserves_distinct_cds_phases():
    state, _, _ = make_state()
    state.genome_seqs["chr"] = "C" * 5000
    state.protein["NP_phase"] = state.protein["NP_alternative"].replace("NP_alternative", "NP_phase")
    state.protein_start["NP_phase"] = state.protein_start["NP_alternative"]
    state.protein_end["NP_phase"] = state.protein_end["NP_alternative"]
    state.protein_cds["NP_phase"] = [line.replace("NP_alternative", "NP_phase").replace("\t0\t", "\t1\t") for line in state.protein_cds["NP_alternative"]]
    build_transcript_sequences(state)
    process_coding_transcripts(state)
    retry_failed_coding_transcripts(state)
    attempts = state.coding_failures["rna"]["attempts"]
    assert {attempt["protein_id"] for attempt in attempts} == {"NP_alternative", "NP_phase"}
    assert len(attempts) == 4
