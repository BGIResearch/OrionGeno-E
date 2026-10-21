import csv
import hashlib
import io
import json

from oriongeno.annotation_io import parse_attributes
from oriongeno.evidence_tools.protein_evidence.domain_evidence import load_protein_domain_evidence
from oriongeno.evidence_tools.protein_evidence.loading import load_protein_functions
from oriongeno.evidence_tools.protein_evidence.models import CombineResult, CombineState
from oriongeno.lncrna_candidates import output_final_candidates


def example(with_domain=True, cigar="10M"):
    state = CombineState(final_pass=True)
    target = "XP_example.2"
    peptide = "MAAAAQAAAA"
    coding_dna = "ATG" + "GCT" * 4 + "TAA" + "GCT" * 4
    state.genome_seqs["chr"] = coding_dna + "C" * 370
    state.transcript_u["rna"] = "chr\tStringTie\ttranscript\t1\t300\t.\t+\t.\tID=rna"
    state.transcript_gff_u["rna"] = [
        "chr\tStringTie\texon\t1\t120\t.\t+\t.\tParent=rna",
        "chr\tStringTie\texon\t181\t300\t.\t+\t.\tParent=rna",
    ]
    state.original_transcript_name["rna"] = "MSTRG.example:2:2"
    state.transcripts_only_loci["locus"] = "rna"
    state.protein[target] = f"chr\tminiprot\tgene\t1\t30\t.\t+\t.\tID={target}"
    state.protein_cds[target] = [f"chr\tminiprot\tCDS\t1\t30\t.\t+\t0\tParent={target}"]
    state.protein_alignment_quality[target] = {
        "target": target, "seqid": "chr", "strand": "+", "quality_status": "defective",
        "conservative_identity": 0.6, "query_coverage": 1.0, "frameshifts": 0, "stops": 1,
        "match_status": "exact_target_seqid_strand_cds_chain", "paf_matched": True,
        "paf": {"target": target, "query_length": 10, "query_start": 0, "query_end": 10,
                "strand": "+", "seqid": "chr", "genome_start": 1, "genome_end": 30,
                "frameshifts": 0, "stops": 1, "cg": cigar, "cs": ":5*taaQ:4"},
    }
    state.coding_failures["rna"] = {
        "protein_id": target, "origin": "external_protein_alignment", "reason": "CDS_validation_failed",
        "structural_support": True, "quality_status": "defective", "strong_support": False,
        "supporting_protein_ids": [target],
        "alignment_disabling_evidence": [{"protein_id": target, "frameshifts": 0, "stops": 1}],
    }
    if with_domain:
        load_protein_domain_evidence({"schema_version": 1, "proteins": [{
            "target": target, "query_length": 10, "sequence": peptide,
            "sequence_sha256": hashlib.sha256(peptide.encode()).hexdigest(), "source": "offline test",
            "domains": [{"name": "annotated_region", "start1": 4, "end1": 10, "partial_end": True}],
        }]}, state)
        load_protein_functions(io.StringIO(f">{target}\n{peptide}\n"), state)
    result = CombineResult()
    output_final_candidates(state, result)
    row = next(csv.DictReader(io.StringIO(result.lncrna_report), delimiter="\t"))
    return state, result, row


def test_weak_global_but_strong_disrupted_region_stays_candidate_without_pseudo_call():
    _, result, row = example()
    assert row["protein_global_quality_status"] == "weak"
    assert row["protein_domain_support"] == "strong_annotated_region"
    assert row["protein_defect_status"] == "defective"
    assert "domain_supported_disruption_coding_origin_unresolved" in row["protein_review_reasons"]
    assert row["classification"] == "unresolved"
    assert row["in_final_annotation"] == "0"
    assert result.u_gff == []
    assert "pseudo=true" not in "".join(result.lncrna_candidates_gff)
    evidence = json.loads(row["protein_layered_evidence"])
    assert evidence["coding_origin"] == "not_assessed"
    assert evidence["evidence"][0]["alignment"]["domains"][0]["partial_end"] is True
    assert hashlib.sha256(row["protein_layered_evidence"].encode()).hexdigest() == row["protein_layered_evidence_sha256"]
    attributes = [parse_attributes(line.split("\t")[8]) for block in result.lncrna_candidates_gff
                  for line in block.splitlines() if "\ttranscript\t" in line][0]
    for column in ("protein_global_quality_status", "protein_domain_support", "protein_defect_status", "protein_layered_evidence_sha256"):
        assert attributes[column] == row[column]


def test_missing_regions_never_release_a_disabling_candidate():
    _, result, row = example(with_domain=False)
    assert row["protein_domain_support"] == "unavailable"
    assert row["classification"] == "unresolved"
    assert "protein_domain_evidence_unavailable" in row["warnings"]
    assert result.u_gff == []


def test_broken_cigar_is_unknown_not_clear_or_automatic_lncRNA():
    _, result, row = example(cigar="9M")
    assert row["protein_defect_status"] == "unknown"
    assert "alignment_defect_location_unavailable" in row["protein_review_reasons"]
    assert row["classification"] == "unresolved"
    assert result.u_gff == []


def test_admitted_formal_and_candidate_models_share_all_layered_fields():
    state, _, _ = example()
    state.coding_failures.clear()
    result = CombineResult()
    output_final_candidates(state, result)
    row = next(csv.DictReader(io.StringIO(result.lncrna_report), delimiter="\t"))
    assert row["in_final_annotation"] == "1"
    columns = ("candidate_status", "classification_reason", "protein_global_quality_status",
               "protein_domain_support", "protein_defect_status", "protein_layered_evidence_sha256")
    observed = []
    for blocks in (result.u_gff, result.lncrna_candidates_gff):
        transcript = next(line for block in blocks for line in block.splitlines() if "\tlnc_RNA\t" in line)
        attributes = parse_attributes(transcript.split("\t")[8])
        observed.append({column: attributes[column] for column in columns})
    assert observed[0] == observed[1]
    assert observed[0]["protein_layered_evidence_sha256"] == row["protein_layered_evidence_sha256"]


def test_incremental_fasta_conflict_invalidates_strong_region_cache():
    state, _, initial = example()
    assert initial["protein_domain_support"] == "strong_annotated_region"
    load_protein_functions(io.StringIO(">XP_example.2\nMCCCCCCCCC\n"), state)
    result = CombineResult()
    output_final_candidates(state, result)
    row = next(csv.DictReader(io.StringIO(result.lncrna_report), delimiter="\t"))
    assert row["protein_domain_support"] == "unavailable"
    assert row["classification"] == "unresolved"
    evidence = json.loads(row["protein_layered_evidence"])
    assert evidence["evidence"][0]["alignment"]["domain_binding"]["status"] == "actual_input_sequence_conflict"
