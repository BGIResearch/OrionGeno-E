import csv
import io

from oriongeno.evidence_tools.protein_evidence.models import CombineResult, CombineState
from oriongeno.evidence_tools.sequence_utils import reverse_complement
from oriongeno.lncrna_candidates import classify, longest_orf, output_final_candidates
from oriongeno.pseudogene_evidence import inspect_cds, main


def cds(seq, strand="+", phase="0"):
    return ["chr", "test", "CDS", "1", str(len(seq)), ".", strand, phase, "Parent=t"]


def test_lnc_length_and_orf_review():
    assert classify("C" * 199, [(1, 199)], "+", 1, 0.5, 0)[0] == "not_lncRNA_length"
    assert classify("C" * 200, [(1, 100), (201, 300)], "+", 1, 0.5, 0)[0] == "provisional_lncRNA"
    assert classify("ATG" + "CAA" * 99, [(1, 300)], "+", 1, 0.5, 0)[0] == "unresolved"
    assert longest_orf("CATGCAATAA") == 9


def test_lnc_missing_expression_and_ambiguity():
    assert "expression_unavailable" in classify("C" * 200, [(1, 200)], "+", None, 0.5, 0)[1]
    assert "ambiguous_or_missing_sequence" in classify("N" * 200, [(1, 200)], "+", 2, 0.5, 0)[1]


def test_all_candidates_reported_strand_aware_and_sample_support_required():
    state = CombineState(final_pass=True, lncRNA_TPM=0.5)
    state.genome_seqs = {"chr": "C" * 600}
    for tid, strand, end, samples in [("a", "+", 200, 2), ("b", "-", 200, 2), ("c", "+", 100, 2), ("d", "-", 200, 1)]:
        state.transcript_u[tid] = f"chr\tRNA\ttranscript\t1\t{300 + end // 2}\t.\t{strand}\t.\tID={tid}"
        state.transcript_gff_u[tid] = [
            f"chr\tRNA\texon\t1\t{end // 2}\t.\t{strand}\t.\tParent={tid}",
            f"chr\tRNA\texon\t301\t{300 + end // 2}\t.\t{strand}\t.\tParent={tid}",
        ]
        state.original_transcript_name[tid] = f"MSTRG.{tid}:{samples}:2"
        state.transcripts_only_loci[tid] = tid
    result = CombineResult(k_gff=["chr\tX\texon\t1\t400\t.\t+\t.\tParent=coding\n"])
    output_final_candidates(state, result)
    rows = {
        r["transcript_id"]: r
        for r in csv.DictReader(io.StringIO(result.lncrna_report), delimiter="\t")
    }
    assert rows["a"]["classification"] == "provisional_lncRNA"
    assert "same_strand_coding_exon_overlap" in rows["a"]["warnings"]
    assert rows["b"]["classification"] == "provisional_lncRNA"
    assert rows["b"]["antisense_coding_exon_overlap_nt"] == "200"
    assert rows["c"]["classification"] == "not_lncRNA_length"
    assert rows["d"]["classification"] == "unresolved"
    assert "insufficient_sample_support" in rows["d"]["reasons"]
    assert len(result.lncrna_candidates_gff) == 4
    assert len(result.u_gff) == 2
    assert "coding_potential" in result.lncrna_report


def test_pseudo_intact_copy_not_pseudogene():
    seq = "ATGCAATAA"
    assert (
        inspect_cds([cds(seq)], {"chr": seq})[0] == "homology_without_detected_disabling_evidence"
    )


def test_pseudo_stop_coordinates_both_strands():
    seq = "ATGTAACAATAA"
    result = inspect_cds([cds(seq)], {"chr": seq})
    assert result[0] == "pseudogene_candidate_with_internal_stop"
    assert result[3] == "chr:4,5,6"
    result = inspect_cds([cds(seq, "-")], {"chr": reverse_complement(seq)})
    assert result[3] == "chr:9,8,7"


def test_pseudo_ambiguous_and_phase_not_genomic_frameshift():
    seq = "ATGTAANNNTAA"
    assert inspect_cds([cds(seq)], {"chr": seq})[0] == "unresolved_model_or_sequence_defect"
    seq = "AATGCAATAA"
    assert (
        inspect_cds([cds(seq, phase="1")], {"chr": seq})[0] == "unresolved_model_or_sequence_defect"
    )
    assert inspect_cds([], {})[0] == "unresolved"


def test_nonstandard_genetic_code():
    seq = "ATGTGACAATAA"
    assert inspect_cds([cds(seq)], {"chr": seq}, 1)[0] == "pseudogene_candidate_with_internal_stop"
    assert (
        inspect_cds([cds(seq)], {"chr": seq}, 4)[0]
        == "homology_without_detected_disabling_evidence"
    )


def test_pseudo_cli_preserves_candidates_and_coordinates(tmp_path):
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr\nATGTAACAATAA\n")
    gff = tmp_path / "model.gff"
    gff.write_text("\t".join(cds("ATGTAACAATAA")) + "\n")
    candidates = tmp_path / "candidates.tsv"
    candidates.write_text("candidate_transcript_id\n" + "t\nmissing\n")
    report = tmp_path / "report.tsv"
    main(
        [
            "--genome",
            str(genome),
            "--gff",
            str(gff),
            "--candidates",
            str(candidates),
            "--output",
            str(report),
        ]
    )
    rows = list(csv.DictReader(io.StringIO(report.read_text()), delimiter="\t"))
    assert len(rows) == 2
    assert rows[0]["internal_stop_genomic_positions"] == "chr:4,5,6"
    assert rows[1]["defect_reasons"] == "missing_CDS"


def test_single_exon_rna_reaches_candidate_stage():
    from oriongeno.evidence_tools.protein_evidence.loading import load_annotated

    state = CombineState(final_pass=True)
    load_annotated(
        [
            "chr\tRNA\ttranscript\t1\t200\t.\t+\t.\tID=a;class_code=u;xloc=L\n",
            "chr\tRNA\texon\t1\t200\t.\t+\t.\tParent=a\n",
        ],
        state,
    )
    assert len(state.transcript_gff_u["a"]) == 1


def test_stop_spanning_exons_and_inconsistent_phase():
    seq = "ATGT" + "CCC" + "AACAATAA"
    a = ["chr", "X", "CDS", "1", "4", ".", "+", "0", "Parent=t"]
    b = ["chr", "X", "CDS", "8", "15", ".", "+", "2", "Parent=t"]
    assert inspect_cds([b, a], {"chr": seq})[3] == "chr:4,8,9"
    b[7] = "0"
    assert inspect_cds([a, b], {"chr": seq})[0] == "unresolved_model_or_sequence_defect"


def test_isoforms_keep_shared_locus_gene():
    from oriongeno.lncrna_candidates import group_locus_blocks

    blocks = [
        f"chr\tX\tgene\t{a}\t{b}\t.\t+\t.\tID=g{i};candidate_status=provisional_lncRNA\n"
        f"chr\tX\tlnc_RNA\t{a}\t{b}\t.\t+\t.\tID=t{i};Parent=g{i};candidate_status=provisional_lncRNA\n"
        for i, (a, b) in enumerate([(1, 200), (10, 250)])
    ]
    result = group_locus_blocks(blocks, "L")
    assert len(result) == 1
    assert result[0].count("Parent=LU_lncRNA_+") == 2
    assert "gene\t1\t250" in result[0]
