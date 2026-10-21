import csv
import io

import pytest

from oriongeno.evidence_tools.protein_evidence import combine
from oriongeno.evidence_tools.sequence_utils import reverse_complement
from oriongeno.evidence_tools.streams.readthrough import k_gff_readthrough_input_lines


def run_mixed_locus(strand, *, final_pass=False):
    coding_sequence = "ATG" + "CAA" * 78 + "TAA"
    genomic_sequence = (
        coding_sequence if strand == "+" else reverse_complement(coding_sequence)
    )
    genome = "C" * 400 + genomic_sequence[:120] + "C" * 60 + genomic_sequence[120:]
    proteins = []
    annotation = []
    for transcript_id, protein_id, start, first_end, second_start, end in (
        ("failed", "failed_protein", 1, 120, 181, 300),
        ("valid", "valid_protein", 401, 520, 581, 700),
    ):
        proteins.extend(
            [
                f"chr\tProtein\tgene\t{start}\t{end}\t.\t{strand}\t.\tID={protein_id};identity=100;similarity=100;query_coverage=1;fs=0;st=0\n",
                f"chr\tProtein\tCDS\t{start}\t{first_end}\t.\t{strand}\t0\tParent={protein_id}\n",
                f"chr\tProtein\tCDS\t{second_start}\t{end}\t.\t{strand}\t0\tParent={protein_id}\n",
            ]
        )
        annotation.extend(
            [
                f"chr\tStringTie\ttranscript\t{start}\t{end}\t.\t{strand}\t.\t"
                f"ID={transcript_id};class_code==;cmp_ref={protein_id};xloc=L\n",
                f"chr\tStringTie\texon\t{start}\t{first_end}\t.\t{strand}\t.\tParent={transcript_id}\n",
                f"chr\tStringTie\texon\t{second_start}\t{end}\t.\t{strand}\t.\tParent={transcript_id}\n",
            ]
        )
    return combine.combine_gene_protein_gff_lines(
        proteins,
        annotation,
        [">chr\n", genome + "\n"],
        names_lines=["failed MSTRG.failed:2:2\n", "valid MSTRG.valid:2:2\n"],
        final_pass=final_pass,
    )


def child_records(blocks):
    return [
        line
        for block in blocks
        for line in block.splitlines()
        if len(line.split("\t")) == 9 and line.split("\t")[2] != "gene"
    ]


@pytest.mark.parametrize("strand", ["+", "-"])
def test_failed_first_locus_member_preserves_coding_sibling_and_readthrough_input(
    monkeypatch, strand
):
    with monkeypatch.context() as context:
        context.setattr(combine, "restore_failed_coding_rna", lambda state: None)
        before = run_mixed_locus(strand)
    after = run_mixed_locus(strand)

    assert child_records(after.k_gff) == child_records(before.k_gff)
    assert any("\tCDS\t" in line for line in child_records(after.k_gff))
    assert "EvidenceTranscriptID=MSTRG.valid:2:2" in "".join(after.k_gff)
    assert "EvidenceTranscriptID=MSTRG.failed:2:2" not in "".join(after.k_gff)
    assert "DEBUG working on locus L with transcripts valid " in "".join(after.stdout)
    assert k_gff_readthrough_input_lines("".join(after.k_gff).splitlines(True)) == (
        k_gff_readthrough_input_lines("".join(before.k_gff).splitlines(True))
    )

    before_gene = next(
        line.split("\t")
        for block in before.k_gff
        for line in block.splitlines()
        if "\tgene\t" in line
    )
    after_gene = next(
        line.split("\t")
        for block in after.k_gff
        for line in block.splitlines()
        if "\tgene\t" in line
    )
    assert before_gene[3:5] == ["1", "700"]
    assert after_gene[3:5] == ["401", "700"]
    assert before.u_gff == []
    assert "EvidenceTranscriptID=MSTRG.failed:2:2" in "".join(after.u_gff)
    assert "EvidenceTranscriptID=MSTRG.valid:2:2" not in "".join(after.u_gff)
    assert "\tCDS\t" not in "".join(after.u_gff)
    restored_exons = [
        line.split("\t")
        for block in after.u_gff
        for line in block.splitlines()
        if "\texon\t" in line
    ]
    assert [(fields[3], fields[4], fields[6]) for fields in restored_exons] == [
        ("1", "120", strand),
        ("181", "300", strand),
    ]


@pytest.mark.parametrize("strand", ["+", "-"])
def test_final_mixed_locus_keeps_failed_support_as_candidate_not_lncRNA(strand):
    result = run_mixed_locus(strand, final_pass=True)
    assert "EvidenceTranscriptID=MSTRG.valid:2:2" in "".join(result.k_gff)
    assert result.u_gff == []
    audit = list(csv.DictReader(io.StringIO(result.lncrna_report), delimiter="\t"))
    assert len(audit) == 1
    assert audit[0]["transcript_id"] == "failed"
    assert audit[0]["classification"] == "coding_conflict_unresolved"
    assert audit[0]["in_final_annotation"] == "0"
    assert "EvidenceTranscriptID=MSTRG.failed:2:2" in "".join(result.lncrna_candidates_gff)
