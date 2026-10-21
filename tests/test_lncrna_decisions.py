import csv
import io
import json

import pytest

from oriongeno.annotation_io import parse_attributes
from oriongeno.evidence_tools.protein_evidence.models import CombineResult, CombineState
from oriongeno.evidence_tools.protein_evidence.output import output_lnc_loci
from oriongeno import lncrna_candidates


def add_rna(state, transcript_id, *, strand="+", exons=((1, 120), (181, 300)),
            source_id=None, extra_attributes=""):
    state.transcript_u[transcript_id] = (
        f"chr\tStringTie\ttranscript\t{exons[0][0]}\t{exons[-1][1]}\t.\t{strand}\t.\t"
        f"ID={transcript_id}{extra_attributes}"
    )
    state.transcript_gff_u[transcript_id] = [
        f"chr\tStringTie\texon\t{start}\t{end}\t.\t{strand}\t.\tParent={transcript_id}"
        for start, end in exons
    ]
    state.original_transcript_name[transcript_id] = source_id or f"MSTRG.{transcript_id}:2:2"
    state.transcripts_only_loci[transcript_id] = transcript_id


def report_rows(result):
    return {
        row["transcript_id"]: row
        for row in csv.DictReader(io.StringIO(result.lncrna_report), delimiter="\t")
    }


def final_source_ids(result):
    return {
        parse_attributes(line.split("\t")[8])["EvidenceTranscriptID"]
        for block in result.u_gff
        for line in block.splitlines()
        if "\tlnc_RNA\t" in line
    }


@pytest.mark.parametrize("emitter", [output_lnc_loci, lncrna_candidates.output_final_candidates])
def test_one_decision_controls_formal_output_and_audit(monkeypatch, emitter):
    state = CombineState(final_pass=True, lncRNA_TPM=0.5)
    state.genome_seqs = {"chr": "C" * 1000}
    add_rna(state, "pass")
    add_rna(state, "one_sample", source_id="MSTRG.one_sample:1:2")
    add_rna(state, "single_exon", exons=((1, 240),))
    add_rna(state, "low_expression", source_id="MSTRG.low_expression:2:0.49")
    add_rna(state, "unknown_expression", source_id="MSTRG.unknown_expression")
    calls = []
    original_decision = lncrna_candidates.decide_candidate

    def record_decision(*arguments, **keywords):
        calls.append(arguments[1])
        return original_decision(*arguments, **keywords)

    monkeypatch.setattr(lncrna_candidates, "decide_candidate", record_decision)
    result = CombineResult()
    emitter(state, result)
    audit = report_rows(result)
    admitted = {row["source_id"] for row in audit.values() if row["in_final_annotation"] == "1"}
    assert final_source_ids(result) == admitted == {"MSTRG.pass:2:2"}
    assert sorted(calls) == sorted(state.transcript_u)
    assert all(
        (row["classification"] == "provisional_lncRNA") == (row["in_final_annotation"] == "1")
        for row in audit.values()
    )
    assert "insufficient_sample_support" in audit["one_sample"]["reasons"]
    assert "single_exon_requires_support_review" in audit["single_exon"]["reasons"]
    assert "low_expression" in audit["low_expression"]["reasons"]
    assert "expression_unavailable" in audit["unknown_expression"]["reasons"]


def test_strong_failed_protein_is_a_conflict_not_no_evidence_or_lncRNA():
    state = CombineState(final_pass=True)
    state.genome_seqs = {"chr": "C" * 1000}
    add_rna(state, "conflict")
    state.coding_failures["conflict"] = {
        "protein_id": "NP_supported",
        "origin": "external_protein_alignment",
        "reason": "CDS_length_gate",
        "strong_support": True,
        "attempts": [{"protein_id": "NP_supported", "reason": "CDS_length_gate"}],
    }
    result = CombineResult()
    output_lnc_loci(state, result)
    audit = report_rows(result)["conflict"]
    assert audit["classification"] == "coding_conflict_unresolved"
    assert audit["in_final_annotation"] == "0"
    assert audit["protein_evidence"] == "aligned_protein_support_CDS_unresolved"
    assert audit["assigned_protein_id"] == "NP_supported"
    assert audit["CDS_failure_reason"] == "CDS_length_gate"
    assert audit["strong_protein_support"] == "1"
    assert result.u_gff == []
    candidates = "".join(result.lncrna_candidates_gff)
    assert "candidate_status=coding_conflict_unresolved" in candidates
    assert "EvidenceProteinID=NP_supported" in candidates
    assert "\ttranscript\t" in candidates
    assert "\tlnc_RNA\t" not in candidates


@pytest.mark.parametrize("origin", ["rna_orf", "external_protein_alignment"])
def test_failed_non_strong_evidence_is_not_upgraded_to_protein_conflict(origin):
    state = CombineState(final_pass=True)
    state.genome_seqs = {"chr": "C" * 1000}
    add_rna(state, "rna")
    state.coding_failures["rna"] = {
        "protein_id": "XLOC_orf" if origin == "rna_orf" else "weak_homolog",
        "origin": origin,
        "reason": "CDS_validation_failed",
        "strong_support": False,
    }
    result = CombineResult()
    output_lnc_loci(state, result)
    audit = report_rows(result)["rna"]
    assert audit["classification"] == "provisional_lncRNA"
    assert audit["in_final_annotation"] == "1"
    assert audit["protein_evidence"] != "no_assigned_CDS_after_evidence_integration"
    assert audit["protein_evidence_origin"] == origin


@pytest.mark.parametrize(
    "origin,primary_protein",
    [("external_protein_alignment", "aligned_reference"), ("rna_orf", "XLOC_orf")],
)
def test_compatible_alignment_with_missing_quality_is_not_silently_rna_only(
    origin, primary_protein,
):
    state = CombineState(final_pass=True)
    state.genome_seqs = {"chr": "C" * 1000}
    add_rna(state, "rna")
    state.coding_failures["rna"] = {
        "protein_id": primary_protein,
        "origin": origin,
        "reason": "CDS_validation_failed",
        "strong_support": False,
        "structural_support": True,
        "quality_status": "unknown",
        "supporting_protein_ids": ["aligned_reference"],
    }
    result = CombineResult()
    output_lnc_loci(state, result)
    audit = report_rows(result)["rna"]
    assert audit["classification"] == "unresolved"
    assert "aligned_protein_quality_unavailable" in audit["reasons"]
    assert audit["strong_protein_support"] == "0"
    assert audit["structural_protein_support"] == "1"
    assert audit["protein_quality_status"] == "unknown"
    assert audit["protein_evidence_origin"] == origin
    assert audit["protein_evidence"] == "aligned_protein_support_quality_unavailable_CDS_unresolved"
    assert audit["supporting_protein_ids"] == "aligned_reference"
    assert audit["in_final_annotation"] == "0"
    assert result.u_gff == []


def test_antisense_and_UTR_only_overlap_are_admitted_with_separate_audit():
    state = CombineState(final_pass=True)
    state.genome_seqs = {"chr": "C" * 1000}
    add_rna(state, "same", strand="+")
    add_rna(state, "antisense", strand="-")
    state.output_loc_chr = ["chr"]
    state.output_loc_beg = [1]
    state.output_loc_end = [300]
    state.output_loc_dir = ["+"]
    result = CombineResult(k_gff=["chr\tEvidence\texon\t1\t300\t.\t+\t.\tParent=coding\n"])
    output_lnc_loci(state, result)
    audit = report_rows(result)
    assert audit["same"]["classification"] == "provisional_lncRNA"
    assert audit["same"]["blocking_reasons"] == ""
    assert "same_strand_coding_exon_overlap" in audit["same"]["warnings"]
    assert audit["same"]["same_strand_coding_CDS_overlap_nt"] == "0"
    assert audit["same"]["same_strand_coding_UTR_only_overlap_nt"] == "240"
    assert audit["antisense"]["classification"] == "provisional_lncRNA"
    assert audit["antisense"]["antisense_coding_exon_overlap_nt"] == "240"
    assert final_source_ids(result) == {"MSTRG.antisense:2:2", "MSTRG.same:2:2"}


@pytest.mark.parametrize("quality_status", ["defective", "unknown"])
@pytest.mark.parametrize("frameshifts,stops", [(1, 0), (0, 1)])
def test_disabling_alignment_evidence_is_not_absent_homology_or_automatic_pseudogene(
    quality_status, frameshifts, stops,
):
    state = CombineState(final_pass=True)
    state.genome_seqs = {"chr": "C" * 1000}
    add_rna(state, "rna")
    evidence = [{"protein_id": "aligned_reference", "frameshifts": frameshifts, "stops": stops}]
    state.coding_failures["rna"] = {
        "protein_id": "aligned_reference",
        "origin": "external_protein_alignment",
        "reason": "CDS_validation_failed",
        "strong_support": False,
        "structural_support": True,
        "quality_status": quality_status,
        "supporting_protein_ids": ["aligned_reference"],
        "alignment_disabling_evidence": evidence,
    }
    result = CombineResult()
    output_lnc_loci(state, result)
    audit = report_rows(result)["rna"]
    assert audit["classification"] == "unresolved"
    assert "aligned_protein_disabling_evidence_review" in audit["reasons"]
    assert audit["protein_evidence"] == "aligned_protein_support_with_disabling_evidence_CDS_unresolved"
    assert json.loads(audit["protein_alignment_disabling_evidence"]) == evidence
    assert audit["in_final_annotation"] == "0"
    assert result.u_gff == []
    assert "pseudo=true" not in "".join(result.lncrna_candidates_gff)


def test_long_orf_is_a_warning_shared_by_formal_output_and_candidates():
    state = CombineState(final_pass=True)
    sequence = "ATG" + "CAA" * 99 + "TAA"
    state.genome_seqs = {"chr": sequence[:150] + "C" * 30 + sequence[150:]}
    add_rna(state, "long_orf", exons=((1, 150), (181, 333)))
    result = CombineResult()
    output_lnc_loci(state, result)
    audit = report_rows(result)["long_orf"]
    assert audit["classification"] == "provisional_lncRNA"
    assert audit["longest_atg_orf_nt"] == "303"
    assert "long_orf_requires_coding_review" in audit["warnings"]
    assert "long_orf_requires_coding_review" not in audit["blocking_reasons"]
    assert audit["longest_complete_atg_orf_nt"] == "303"
    assert audit["longest_atg_orf_type"] == "complete"
    assert audit["coding_potential"] == "not_assessed"
    assert final_source_ids(result) == {"MSTRG.long_orf:2:2"}
    assert "classification_warning=long_orf_requires_coding_review" in "".join(result.u_gff)
    assert "classification_warning=long_orf_requires_coding_review" in "".join(result.lncrna_candidates_gff)


def test_partial_coding_conflict_is_not_admitted_by_long_ORF_relaxation():
    state = CombineState(final_pass=True)
    coding_sequence = "ATG" + "CAA" * 99 + "TAA"
    state.genome_seqs = {"chr": "C" * 500 + coding_sequence + "C" * 100}
    add_rna(state, "partial", exons=((1, 120), (501, 650)))
    protein_id = "NP_reference:chr:652"
    state.protein[protein_id] = (
        "chr\tminiprot\tgene\t501\t803\t.\t+\t.\t"
        f"ID={protein_id};Identity=1;query_coverage=1;fs=0;st=0"
    )
    state.protein_cds[protein_id] = [
        f"chr\tminiprot\tCDS\t501\t803\t.\t+\t0\tParent={protein_id}"
    ]
    result = CombineResult(k_gff=[
        "chr\tEvidence\tmRNA\t501\t803\t.\t+\t.\t"
        "ID=coding;Evidence=complete;EvidenceProteinID=NP_reference;EvidenceTranscriptID=supported_RNA\n"
        "chr\tEvidence\texon\t501\t803\t.\t+\t.\tParent=coding\n"
        "chr\tEvidence\tCDS\t501\t803\t.\t+\t0\tParent=coding\n"
    ])
    output_lnc_loci(state, result)
    audit = report_rows(result)["partial"]
    assert audit["classification"] == "partial_coding_conflict_unresolved"
    assert audit["in_final_annotation"] == "0"
    assert audit["partial_coding_support"] == "1"
    assert audit["strong_protein_support"] == "1"
    assert audit["classification_evidence_origin"] == "coding_overlap"
    assert audit["supporting_protein_ids"] == protein_id
    assert json.loads(audit["coding_overlap_evidence"])[0]["partial_prefix_nt"] == 150
    assert json.loads(audit["protein_quality_details"])[0]["quality_status"] == "strong"
    assert final_source_ids(result) == set()
    assert "candidate_status=partial_coding_conflict_unresolved" in "".join(result.lncrna_candidates_gff)


@pytest.mark.parametrize("sequence,complete,partial,codon_length,kind", [
    ("C" * 400, 0, 0, 0, "none"),
    ("ATG" + "CAA" * 99 + "TAA", 303, 0, 0, "complete"),
    ("ATG" + "CAA" * 99 + "CC", 0, 302, 300, "3prime_partial"),
    ("ATGATGCAATAA", 12, 0, 0, "complete"),
])
def test_ORF_warning_metrics_keep_partial_tail_separate(sequence, complete, partial, codon_length, kind):
    metrics = lncrna_candidates.orf_metrics(sequence)
    assert metrics.complete_nt == complete
    assert metrics.partial_nt == partial
    assert metrics.partial_codon_nt == codon_length
    assert metrics.longest_type == kind
    assert metrics.longest_nt == lncrna_candidates.longest_orf(sequence)


def test_nonfinal_rna_pool_remains_available_for_orf_recovery():
    state = CombineState(final_pass=False)
    state.genome_seqs = {"chr": "C" * 1000}
    add_rna(state, "rna")
    state.coding_failures["rna"] = {"strong_support": True, "protein_id": "supported"}
    result = CombineResult()
    output_lnc_loci(state, result)
    assert "\tmRNA\t" in "".join(result.u_gff)
    assert result.lncrna_report == ""
