import csv
import io

import pytest

from oriongeno.evidence_tools.protein_evidence import combine
from oriongeno.evidence_tools.sequence_utils import reverse_complement


def run_coding_model(
    sequence,
    *,
    strand="+",
    source="StringTie",
    transcript_id="rna",
    protein_id="protein",
    original_name="MSTRG.rna:2:2",
    contained=False,
    final_pass=True,
    exon_start=1,
    exon_end=300,
    output_partial=0,
):
    genomic = sequence if strand == "+" else reverse_complement(sequence)
    genome = genomic[:120] + "C" * 60 + genomic[120:] + "C" * 100
    annotation = [
        f"chr\t{source}\ttranscript\t{exon_start}\t{exon_end}\t.\t{strand}\t.\t"
        f"ID={transcript_id};class_code==;cmp_ref={protein_id};xloc=L"
        + (";contained_in=container" if contained else "")
        + "\n",
        f"chr\t{source}\texon\t{exon_start}\t120\t.\t{strand}\t.\tParent={transcript_id}\n",
        f"chr\t{source}\texon\t181\t{exon_end}\t.\t{strand}\t.\tParent={transcript_id}\n",
    ]
    proteins = [
        f"chr\tProtein\tgene\t1\t300\t.\t{strand}\t.\tID={protein_id};identity=100;similarity=100;query_coverage=1;fs=0;st=0\n",
        f"chr\tProtein\tCDS\t1\t120\t.\t{strand}\t0\tParent={protein_id}\n",
        f"chr\tProtein\tCDS\t181\t300\t.\t{strand}\t0\tParent={protein_id}\n",
    ]
    return combine.combine_gene_protein_gff_lines(
        proteins,
        annotation,
        [">chr\n", genome + "\n"],
        names_lines=[f"{transcript_id} {original_name}\n"],
        final_pass=final_pass,
        output_partial=output_partial,
        lncRNA_TPM=0.5,
    )


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize(
    "sequence",
    ["C" * 240, "CAA" * 79 + "TAA", "ATG" + "CAA" * 79, "ATG" + "CAA" * 9 + "TAA" + "CAA" * 69],
    ids=["no_start_or_stop", "missing_start", "missing_stop", "short_repaired_cds"],
)
def test_failed_supported_coding_rna_is_preserved_as_conflict_candidate(sequence, strand):
    result = run_coding_model(sequence, strand=strand)
    assert "\tmRNA\t" not in "".join(result.k_gff)
    assert result.u_gff == []
    assert "\tCDS\t" not in "".join(result.lncrna_candidates_gff)
    assert "EvidenceTranscriptID=MSTRG.rna:2:2" in "".join(result.lncrna_candidates_gff)
    assert "DEBUG coding RNA fallback transcript rna locus L" in "".join(result.stdout)
    audit = list(csv.DictReader(io.StringIO(result.lncrna_report), delimiter="\t"))
    assert audit[0]["in_final_annotation"] == "0"
    assert audit[0]["classification"] == "coding_conflict_unresolved"
    assert audit[0]["protein_evidence"] == "aligned_protein_support_CDS_unresolved"


@pytest.mark.parametrize("strand", ["+", "-"])
def test_fallback_restores_rna_before_protein_extension(strand):
    result = run_coding_model("C" * 240, strand=strand, exon_start=10, exon_end=291)
    exons = [
        line.split("\t")
        for block in result.lncrna_candidates_gff
        for line in block.splitlines()
        if "\texon\t" in line
    ]
    assert [(fields[3], fields[4], fields[6]) for fields in exons] == [
        ("10", "120", strand),
        ("181", "291", strand),
    ]
    transcript = next(
        line.split("\t")
        for block in result.lncrna_candidates_gff
        for line in block.splitlines()
        if "\ttranscript\t" in line or "\tlnc_RNA\t" in line
    )
    assert transcript[3:5] == ["10", "291"]


def test_fallback_restores_topology_before_loader_adds_protein_exons():
    result = combine.combine_gene_protein_gff_lines(
        [
            "chr\tProtein\tgene\t101\t550\t.\t+\t.\tID=protein\n",
            "chr\tProtein\tCDS\t101\t150\t.\t+\t0\tParent=protein\n",
            "chr\tProtein\tCDS\t201\t300\t.\t+\t0\tParent=protein\n",
            "chr\tProtein\tCDS\t401\t550\t.\t+\t0\tParent=protein\n",
            "chr\tProtein\tgene\t560\t600\t.\t+\t.\tID=dummy_protein\n",
            "chr\tProtein\tCDS\t560\t600\t.\t+\t0\tParent=dummy_protein\n",
        ],
        [
            "chr\tStringTie\ttranscript\t201\t500\t.\t+\t.\t"
            "ID=rna;class_code==;cmp_ref=protein;xloc=L\n",
            "chr\tStringTie\texon\t201\t300\t.\t+\t.\tParent=rna\n",
            "chr\tStringTie\texon\t401\t500\t.\t+\t.\tParent=rna\n",
            "chr\tEvidenceP\ttranscript\t560\t600\t.\t+\t.\t"
            "ID=dummy;class_code==;cmp_ref=dummy_protein;xloc=D\n",
            "chr\tEvidenceP\texon\t560\t600\t.\t+\t.\tParent=dummy\n",
        ],
        [">chr\n", "C" * 700 + "\n"],
        names_lines=["rna MSTRG.rna:2:2\n"],
        final_pass=True,
        lncRNA_TPM=0.5,
    )
    assert "DEBUG extra exons 5' for rna" in "".join(result.stdout)
    exons = [
        line.split("\t")
        for block in result.lncrna_candidates_gff
        for line in block.splitlines()
        if "\texon\t" in line
    ]
    assert [(fields[3], fields[4]) for fields in exons] == [
        ("201", "300"),
        ("401", "500"),
    ]
    transcript = next(
        line.split("\t")
        for block in result.lncrna_candidates_gff
        for line in block.splitlines()
        if "\ttranscript\t" in line or "\tlnc_RNA\t" in line
    )
    assert transcript[3:5] == ["201", "500"]


@pytest.mark.parametrize("strand", ["+", "-"])
def test_intact_coding_rna_is_unchanged(strand):
    result = run_coding_model("ATG" + "CAA" * 78 + "TAA", strand=strand)
    assert "\tmRNA\t" in "".join(result.k_gff)
    assert "\tCDS\t" in "".join(result.k_gff)
    assert result.u_gff == []
    assert "coding RNA fallback" not in "".join(result.stdout)


def test_fallback_still_uses_final_expression_filter():
    result = run_coding_model("C" * 240, original_name="MSTRG.rna:1:2")
    assert result.u_gff == []
    assert "coding RNA fallback" in "".join(result.stdout)
    audit = list(csv.DictReader(io.StringIO(result.lncrna_report), delimiter="\t"))
    assert audit[0]["in_final_annotation"] == "0"


def test_fallback_preserves_nonfinal_rna_for_orf_recovery():
    result = run_coding_model("C" * 240, final_pass=False)
    assert "\tmRNA\t" in "".join(result.u_gff)
    assert "\tCDS\t" not in "".join(result.u_gff)
    assert result.lncrna_report == ""


@pytest.mark.parametrize(
    "settings",
    [
        {"source": "EvidenceP"},
        {"original_name": "trusted_EXTERNAL"},
        {"contained": True},
    ],
    ids=["protein_only", "external_source_name", "suppressed_contained"],
)
def test_non_rna_or_suppressed_inputs_do_not_return_to_rna_pool(settings):
    result = run_coding_model("C" * 240, **settings)
    assert result.u_gff == []
    assert "coding RNA fallback" not in "".join(result.stdout)


def test_ordinary_rna_matching_external_protein_can_return_to_rna_pool():
    result = run_coding_model("C" * 240, protein_id="protein_EXTERNAL")
    assert "EvidenceTranscriptID=MSTRG.rna:2:2" in "".join(result.lncrna_candidates_gff)
    assert result.u_gff == []
    assert "coding RNA fallback" in "".join(result.stdout)


def test_external_transcript_keeps_trusted_input_behavior():
    result = run_coding_model("C" * 240, transcript_id="rna_EXTERNAL")
    assert "\tmRNA\t" in "".join(result.k_gff)
    assert result.u_gff == []
    assert "coding RNA fallback" not in "".join(result.stdout)


def test_partial_coding_is_not_routed_back_when_partial_output_enabled():
    result = run_coding_model("ATG" + "CAA" * 79, output_partial=1)
    assert "\tmRNA\t" in "".join(result.k_gff)
    assert result.u_gff == []
    assert "coding RNA fallback" not in "".join(result.stdout)
