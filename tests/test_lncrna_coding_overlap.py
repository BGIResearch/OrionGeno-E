import json
from types import SimpleNamespace

import pytest

from oriongeno.evidence_tools.sequence_utils import reverse_complement
from oriongeno.lncrna_coding_overlap import CodingOverlapIndex


def make_index(*, strand="+", evidence="complete", quality="strong", cds=None, phase=None):
    cds = cds or [(101, 115), (201, 215)]
    genome = list("C" * 500)
    coding = "ATG" + "CAA" * 8 + "TAA"
    offset = 0
    for start, end in cds:
        length = end - start + 1
        genome[start - 1:end] = coding[offset:offset + length]
        offset += length
    genome = "".join(genome)
    if strand == "-":
        genome = reverse_complement(genome)
        cds = sorted((501 - end, 501 - start) for start, end in cds)
    protein = "XLOC_template" if evidence == "transcript_only" else "XP_supported:chr:model"
    accession = protein.split(":")[0]
    source = "rna_support" if evidence != "protein_only" else protein
    model_exons = [(cds[0][0] - 20, cds[0][1]), (cds[1][0], cds[1][1] + 20)]
    record = f"chr\tminiprot\tgene\t{cds[0][0]}\t{cds[-1][1]}\t.\t{strand}\t.\tID={protein};identity=100"
    protein_cds = [f"chr\tminiprot\tCDS\t{start}\t{end}\t.\t{strand}\t0\tParent={protein}" for start, end in cds]
    metadata = {"quality_status": quality, "conservative_identity": 0.99, "query_coverage": 1.0,
                "frameshifts": 0, "stops": 0, "source": "cached.raw.gff"}
    state = SimpleNamespace(
        protein={protein: record}, protein_cds={protein: protein_cds},
        transcript_cds={"internal": protein}, original_transcript_name={"internal": source},
        protein_alignment_quality={protein: metadata}, genome_seqs={"chr": genome},
    )
    blocks = [f"chr\tEvidence\tmRNA\t1\t500\t.\t{strand}\t.\tID=coding;EvidenceProteinID={accession};EvidenceTranscriptID={source};Evidence={evidence}"]
    blocks.extend(f"chr\tEvidence\texon\t{start}\t{end}\t.\t{strand}\t.\tParent=coding" for start, end in model_exons)
    ordered = sorted(cds, reverse=strand == "-")
    phases = {interval: str((-sum(end - start + 1 for start, end in ordered[:index])) % 3) for index, interval in enumerate(ordered)}
    blocks.extend(f"chr\tEvidence\tCDS\t{start}\t{end}\t.\t{strand}\t{phase if phase is not None else phases[(start, end)]}\tParent=coding" for start, end in cds)
    return CodingOverlapIndex(state, ["\n".join(blocks)]), state, cds


def mature(state, exons, strand="+"):
    genome = state.genome_seqs["chr"]
    sequence = "".join(genome[start - 1:end] for start, end in sorted(exons))
    return reverse_complement(sequence) if strand == "-" else sequence


@pytest.mark.parametrize("strand", ["+", "-"])
def test_full_cds_conflict_projects_on_both_strands(strand):
    index, state, cds = make_index(strand=strand)
    result = index.inspect("chr", strand, cds, mature(state, cds, strand))
    assert result.blocking_reasons == ("same_strand_full_CDS_coding_conflict",)
    assert result.same_cds_nt == 30
    assert result.partners[0]["full_CDS_compatible"]
    assert result.partners[0]["quality"]["source"] == "cached.raw.gff"
    json.dumps(result.partners)


@pytest.mark.parametrize("strand", ["+", "-"])
def test_rna_linked_start_prefix_truncated_at_mature_three_prime_end_is_protected(strand):
    index, state, cds = make_index(strand=strand)
    if strand == "+":
        exons = [cds[0], (cds[1][0], cds[1][0] + 8)]
    else:
        exons = [(cds[0][1] - 8, cds[0][1]), cds[1]]
    result = index.inspect("chr", strand, exons, mature(state, exons, strand))
    assert result.blocking_reasons == ("same_strand_partial_CDS_coding_conflict",)
    assert result.partners[0]["partial_prefix_nt"] > 3
    assert not result.partners[0]["full_CDS_compatible"]


def test_partial_prefix_without_stop_requires_review_without_full_cds():
    index, state, _ = make_index()
    protein = next(iter(state.protein))
    sequence = "ATG" + "CAA" * 380 + "TGA"
    state.genome_seqs["chr"] = "C" * 100 + sequence + "C" * 200
    state.protein[protein] = f"chr\tminiprot\tgene\t101\t1246\t.\t+\t.\tID={protein}"
    state.protein_cds[protein] = [f"chr\tminiprot\tCDS\t101\t1246\t.\t+\t0\tParent={protein}"]
    block = "\n".join([
        "chr\tEvidence\tmRNA\t1\t1300\t.\t+\t.\tID=coding;EvidenceProteinID=XP_supported;EvidenceTranscriptID=rna_support;Evidence=complete",
        "chr\tEvidence\texon\t1\t1300\t.\t+\t.\tParent=coding",
        "chr\tEvidence\tCDS\t101\t1246\t.\t+\t.\tParent=coding",
    ])
    result = CodingOverlapIndex(state, [block]).inspect("chr", "+", [(1, 695)], state.genome_seqs["chr"][:695])
    assert result.blocking_reasons == ("same_strand_partial_CDS_coding_conflict",)
    assert result.partners[0]["partial_prefix_nt"] == 595
    assert result.partners[0]["partial_prefix_complete_aa"] == 198


@pytest.mark.parametrize("evidence", ["protein_only", "transcript_only"])
def test_partial_protein_only_or_rna_orf_neighbor_is_not_hard_evidence(evidence):
    index, state, cds = make_index(evidence=evidence)
    exons = [cds[0], (cds[1][0], cds[1][0] + 8)]
    result = index.inspect("chr", "+", exons, mature(state, exons))
    assert not result.blocking_reasons
    assert "same_strand_local_CDS_overlap" in result.warnings


def test_protein_only_full_cds_can_supply_strict_complete_projection_conflict():
    index, state, cds = make_index(evidence="protein_only")
    result = index.inspect("chr", "+", cds, mature(state, cds))
    assert result.blocking_reasons == ("same_strand_full_CDS_coding_conflict",)


@pytest.mark.parametrize("quality", ["weak", "unknown", "defective"])
def test_quality_is_required_even_with_full_cds(quality):
    index, state, cds = make_index(quality=quality)
    result = index.inspect("chr", "+", cds, mature(state, cds))
    assert not result.blocking_reasons
    assert f"coding_overlap_protein_quality_{quality}" in result.warnings


@pytest.mark.parametrize("missing", ["conservative_identity", "query_coverage", "frameshifts", "stops"])
def test_missing_raw_metric_is_not_inferred_from_gene_identity_or_zero(missing):
    index, state, cds = make_index()
    del next(iter(state.protein_alignment_quality.values()))[missing]
    result = index.inspect("chr", "+", cds, mature(state, cds))
    assert not result.blocking_reasons
    assert result.partners[0]["quality"]["quality_status"] == "unknown"


def test_spliced_out_start_and_rna_orf_model_are_warning_only():
    index, state, _ = make_index(evidence="transcript_only")
    exons = [(75, 95), (110, 115), (201, 236)]
    result = index.inspect("chr", "+", exons, mature(state, exons))
    assert result.same_cds_nt > 0
    assert not result.partners[0]["full_CDS_compatible"]
    assert not result.partners[0]["partial_prefix_nt"]
    assert not result.blocking_reasons


def test_local_cds_cross_with_start_in_intron_does_not_block():
    index, state, cds = make_index(evidence="protein_only")
    exons = [(80, 95), (110, 115), (201, 208)]
    result = index.inspect("chr", "+", exons, mature(state, exons))
    assert result.same_cds_nt > 0 and not result.blocking_reasons


def test_utr_only_and_antisense_overlap_are_separate_nonblocking_evidence():
    index, state, _ = make_index()
    exons = [(81, 100)]
    result = index.inspect("chr", "+", exons, mature(state, exons))
    assert result.same_exon_nt == result.same_utr_only_nt == 20
    assert result.same_cds_nt == 0
    assert result.warnings == ("same_strand_coding_UTR_only_overlap",)
    opposite = index.inspect("chr", "-", exons, mature(state, exons, "-"))
    assert opposite.antisense_exon_nt == 20 and opposite.same_exon_nt == 0
    assert not opposite.blocking_reasons


@pytest.mark.parametrize("change", ["rna_sequence", "junction", "extension", "phase"])
def test_partial_requires_exact_frame_consistent_prefix_to_rna_end(change):
    index, state, cds = make_index(phase="1" if change == "phase" else None)
    exons = [cds[0], (cds[1][0], cds[1][0] + 8)]
    if change == "junction":
        exons = [(cds[0][0], cds[0][1] - 1), exons[1]]
    if change == "extension":
        exons.append((301, 310))
    sequence = mature(state, exons)
    if change == "rna_sequence":
        sequence = sequence[:3] + "TAA" + sequence[6:]
    result = index.inspect("chr", "+", exons, sequence)
    assert not result.blocking_reasons


def test_no_raw_catalog_does_not_promote_formatted_identity_to_strong():
    index, state, cds = make_index()
    state.protein_alignment_quality = {}
    result = index.inspect("chr", "+", cds, mature(state, cds))
    assert not result.blocking_reasons
    assert result.partners[0]["quality"]["quality_status"] == "unknown"


def test_native_catalog_with_all_four_explicit_metrics_can_supply_strong_quality():
    index, state, cds = make_index()
    protein = next(iter(state.protein))
    state.protein_alignment_quality = {}
    state.protein[protein] += ";query_coverage=1;Frameshift=0;StopCodon=0"
    result = index.inspect("chr", "+", cds, mature(state, cds))
    assert result.blocking_reasons == ("same_strand_full_CDS_coding_conflict",)


def test_orphan_features_preserve_old_overlap_counts_without_inventing_partner_evidence():
    _, state, _ = make_index()
    features = [
        "chr\tEvidence\texon\t1\t100\t.\t+\t.\tParent=missing",
        "chr\tEvidence\tCDS\t20\t40\t.\t+\t.\tParent=missing",
        "chr\tEvidence\texon\t1\t100\t.\t-\t.\tParent=missing_other",
    ]
    result = CodingOverlapIndex(state, features).inspect("chr", "+", [(1, 100)], "C" * 100)
    assert result.same_exon_nt == result.antisense_exon_nt == 100
    assert result.same_cds_nt == 21 and result.same_utr_only_nt == 79
    assert result.warnings == ("same_strand_local_CDS_overlap",)
    assert not result.blocking_reasons and not result.partners


def test_missing_genome_preserves_structural_lengths_but_cannot_claim_frame_support():
    index, state, cds = make_index()
    state.genome_seqs = {}
    result = index.inspect("chr", "+", cds, "C" * 30)
    assert result.partners[0]["CDS_nt"] == 30
    assert not result.partners[0]["CDS_frame_valid"]
    assert not result.blocking_reasons


def test_same_accession_different_locus_cannot_lend_its_raw_quality():
    index, state, cds = make_index()
    protein = next(iter(state.protein))
    state.protein_cds[protein] = [f"chr\tminiprot\tCDS\t401\t431\t.\t+\t0\tParent={protein}"]
    result = index.inspect("chr", "+", cds, mature(state, cds))
    assert not result.blocking_reasons
    assert result.partners[0]["alignment_model_id"] == ""


def test_union_counts_are_not_multiplied_by_duplicate_coding_models():
    index, state, cds = make_index()
    model = index.members[("chr", "+")][0]
    block = "\n".join([
        "chr\tEvidence\tmRNA\t1\t500\t.\t+\t.\tID=other;EvidenceProteinID=XP_supported;EvidenceTranscriptID=rna_support;Evidence=complete",
        *(f"chr\tEvidence\texon\t{start}\t{end}\t.\t+\t.\tParent=other" for start, end in model["exons"]),
        *(f"chr\tEvidence\tCDS\t{start}\t{end}\t.\t+\t.\tParent=other" for start, end in cds),
    ])
    duplicate = CodingOverlapIndex(state, [block, block.replace("other", "second")])
    result = duplicate.inspect("chr", "+", cds, mature(state, cds))
    assert result.same_cds_nt == 30
    assert len(result.partners) == 2
