from io import StringIO

import pytest
from oriongeno.evidence_tools.evidence_inline import main as evidence_inline_main

from oriongeno import __version__
from oriongeno.evidence_tools.junction_tools import (
    compute_junction_score_bed_lines,
    compute_junction_score_lines,
)
from oriongeno.evidence_tools.orf_predictor import VERSION as ORF_PREDICTOR_VERSION
from oriongeno.evidence_tools.rnaseq_manifest import build_manifest
from oriongeno.evidence_tools.snap_tools import (
    evidence_transcript_id_lines,
    filter_snap_models_by_span_lines,
    gff3_to_zff_lines,
    snap_filtered_gff_lines,
    snap_training_gff_lines,
    snapref_matched_id_lines,
    snapref_supported_annotation_lines,
    validate_unique_snap_gene_ids_lines,
)
from oriongeno.evidence_tools.splice_training import (
    aggregate_junction_lines,
    negative_wam_site_lines,
    positive_wam_site_lines,
)
from oriongeno.evidence_tools.streams.annotation import gff3_gene_id_lines, set_feature_source_lines
from oriongeno.evidence_tools.streams.pseudogene import (
    label_pseudogene_lines,
    pseudogene_candidate_lines,
)
from oriongeno.evidence_tools.streams.splice import filter_tlf_by_dynamic_splice_score_lines
from oriongeno.evidence_tools.streams.transcripts import junction_protein_id_lines
from oriongeno.evidence_tools.transcript_tools import _score_order2


def test_orf_predictor_version_follows_package_version() -> None:
    assert ORF_PREDICTOR_VERSION == f"OrionGeno ORF predictor {__version__}"


def test_rnaseq_manifest_has_no_untracked_schema_version() -> None:
    manifest = build_manifest(None, None)
    assert "schema_version" not in manifest


def test_processed_copy_label_and_candidate_report() -> None:
    blastp = [
        "LOC_000001-mRNA-1 100 97 96.0 200 LOC_000002-mRNA-1\n",
        "LOC_000001-mRNA-1 100 98 97.0 250 LOC_000003-mRNA-2\n",
        "LOC_000004-mRNA-1 100 98 95.0 300 LOC_000005-mRNA-1\n",
        "LOC_000006-mRNA-1 100 98 99.0 300 LOC_000006-mRNA-2\n",
    ]
    gff = [
        "##gff-version 3\n",
        "chr1\tEvidence\tgene\t1\t300\t.\t+\t.\tID=LOC_000001;gene_biotype=protein_coding\n",
        "chr1\tEvidence\tmRNA\t1\t300\t.\t+\t.\tID=LOC_000001-mRNA-1;Parent=LOC_000001\n",
        "chr1\tEvidence\tCDS\t1\t300\t.\t+\t0\tParent=LOC_000001-mRNA-1\n",
    ]

    defects = [
        "candidate_gene_id\tcandidate_transcript_id\tevidence_status\tsequence_quality\tcoding_retention_status\tprotein_alignment_defects\n",
        "LOC_000001\tLOC_000001-mRNA-1\tpseudogene_candidate_with_internal_stop\tunambiguous_reference_sequence\tnot_assessed\t[]\n",
    ]
    labeled = label_pseudogene_lines(blastp, gff, defects)
    assert len(labeled) == 3
    assert "gene_biotype=processed_pseudogene;pseudo=true" in labeled[1]
    assert "pseudo=true" in labeled[2]
    assert not any("\tCDS\t" in line for line in labeled)
    candidate_rows = pseudogene_candidate_lines(blastp)
    assert candidate_rows[0].startswith(
        "candidate_gene_id\tcandidate_transcript_id\tclassification\t"
    )
    assert candidate_rows[1].rstrip("\n").split("\t") == [
        "LOC_000001",
        "LOC_000001-mRNA-1",
        "pseudogene_candidate",
        "blastp_single_exon_vs_multi_exon_high_similarity",
        "LOC_000003",
        "LOC_000003-mRNA-2",
        "100",
        "98",
        "97.0",
        "0.970297",
        "250",
    ]
    assert len(candidate_rows) == 2


def test_junction_aggregation_and_negative_wam_sites() -> None:
    junctions = [
        "chr1\t200\t299\tJUNC\t1\t+\n",
        "chr1\t200\t299\tJUNC\t1\t+\n",
        "chr1\t500\t599\tJUNC\t3\t+\n",
    ]
    aggregated = aggregate_junction_lines(junctions)
    assert aggregated == [
        "chr1\t200\t299\tJUNC\t2\t+\n",
        "chr1\t500\t599\tJUNC\t3\t+\n",
    ]
    transcript = (
        "chr1\tStringTie\ttranscript\t100\t400\t.\t+\t.\t"
        "ID=t1;exonCount=2;exons=100-200,300-400;geneID=g1\n"
    )
    assert negative_wam_site_lines([transcript], aggregated) == []


def test_positive_wam_uses_complete_exact_protein_models() -> None:
    complete = (
        "chr1\tOrionGeno\ttranscript\t100\t400\t.\t+\t.\t"
        "ID=t1;exonCount=2;exons=100-200,300-400;geneID=g1;"
        "Class==;Evidence=complete;\n"
    )
    partial = complete.replace("Class==;Evidence=complete;", "Class=k;Evidence=complete;")
    assert positive_wam_site_lines([complete, partial]) == [
        "acc\tchr1\t299\t+\t49.5\n",
        "don\tchr1\t200\t+\t49.5\n",
    ]


def test_negative_pair_rows_do_not_duplicate_wam_observations() -> None:
    genome = [">chr1\n", "ACGT" * 100 + "\n"]
    sites = [
        "don\tchr1\t100\t+\t49.5\n",
        "acc\tchr1\t199\t+\t49.5\n",
    ]
    pair = "pair\tchr1\t100\t199\t+\t49.5\n"
    assert compute_junction_score_bed_lines(genome, sites) == (
        compute_junction_score_bed_lines(genome, [*sites, pair])
    )


@pytest.mark.parametrize("kind,strand", [(kind, strand) for kind in ("don", "acc")
                                      for strand in ("+", "-")])
@pytest.mark.parametrize("position", [-50, 1, 99, 150])
@pytest.mark.parametrize("exon_bases", [3, 5])
def test_wam_training_ignores_incomplete_windows_without_changing_weights(
    kind, strand, position, exon_bases,
) -> None:
    genome = [">chr1\n", "ACGT" * 25 + "\n"]
    sites = [f"{site}\tchr1\t50\t{orientation}\t10\n"
             for site in ("don", "acc") for orientation in ("+", "-")]
    boundary = f"{kind}\tchr1\t{position}\t{strand}\t10\n"
    assert compute_junction_score_bed_lines(genome, [*sites, boundary], exon_bases) == (
        compute_junction_score_bed_lines(genome, sites, exon_bases)
    )


@pytest.mark.parametrize("kind,strand", [(kind, strand) for kind in ("don", "acc")
                                      for strand in ("+", "-")])
def test_wam_training_skips_contigs_shorter_than_a_window(kind, strand) -> None:
    genome = [">short\n", "ACGTACGT\n"]
    assert compute_junction_score_bed_lines(genome, [f"{kind}\tshort\t4\t{strand}\t1\n"]) == (
        compute_junction_score_bed_lines(genome, [])
    )


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("exons", [[(1, 2), (23, 25)], [(76, 78), (99, 100)]])
def test_gff_splice_training_skips_incomplete_boundary_pairs(strand, exons) -> None:
    genome = [">chr1\n", "ACGT" * 25 + "\n"]
    gff = [f"chr1\tEvidence\tmRNA\t1\t100\t.\t{strand}\t.\tID=edge\n"]
    gff.extend(f"chr1\tEvidence\texon\t{start}\t{end}\t.\t{strand}\t.\tParent=edge\n"
               for start, end in exons)
    assert compute_junction_score_lines(genome, gff) == compute_junction_score_lines(genome, [])


def test_junction_score_builder_records_donor_and_acceptor_observations() -> None:
    genome = [">chr1\n", "ACGT" * 200 + "\n"]
    gff = [
        "chr1\tEvidence\tmRNA\t20\t140\t.\t+\t.\tID=tx1;\n",
        "chr1\tEvidence\texon\t20\t60\t.\t+\t.\tParent=tx1;\n",
        "chr1\tEvidence\texon\t100\t140\t.\t+\t.\tParent=tx1;\n",
    ]

    output = compute_junction_score_lines(genome, gff)

    assert output[0] == "zoeHMM\n"
    assert any(line.startswith("Donor ") for line in output)
    assert any(line.startswith("Acceptor ") for line in output)


def test_second_order_wam_does_not_double_count_order_zero_initial_base() -> None:
    matrix0 = [[100.0, 100.0, 100.0, 100.0]]
    matrix1 = [[0.0] * 16]
    matrix1[0][0] = 7.0
    matrix2 = [[0.0] * 64 for _ in range(2)]
    assert _score_order2("AAAA", matrix0, matrix1, matrix2, 4) == 7.0


def test_dynamic_threshold_uses_999th_percentile_and_exact_match_bonus() -> None:
    score_lines = [
        "exact 0 10 0 0 0 0\n",
        "weak 0 -3 0 0 0 0\n",
        "strong 0 11 0 0 0 0\n",
    ]
    reliable = ["exact proteinA =\n"]
    transcripts = [
        "chr1\tStringTie\ttranscript\t1\t20\t.\t+\t.\tID=exact;exonCount=1;exons=1-20;geneID=g1\n",
        "chr1\tStringTie\ttranscript\t30\t50\t.\t+\t.\tID=weak;exonCount=1;exons=30-50;geneID=g2\n",
        "chr1\tStringTie\ttranscript\t60\t80\t.\t+\t.\t"
        "ID=strong;exonCount=1;exons=60-80;geneID=g3\n",
    ]
    output, threshold = filter_tlf_by_dynamic_splice_score_lines(
        transcripts, score_lines, reliable, num_introns=1
    )
    assert threshold == 10.0
    assert any("ID=exact;" in line for line in output)
    assert any("ID=strong;" in line for line in output)
    assert not any("ID=weak;" in line for line in output)


def test_dynamic_threshold_cli_writes_threshold_file(tmp_path) -> None:
    introns = tmp_path / "num_introns.txt"
    scores = tmp_path / "scores.tsv"
    reliable = tmp_path / "reliable.tsv"
    threshold = tmp_path / "threshold.txt"
    introns.write_text("1\n", encoding="utf-8")
    scores.write_text("exact 0 10 0 0 0 0\n", encoding="utf-8")
    reliable.write_text("exact proteinA =\n", encoding="utf-8")
    transcript = (
        "chr1\tStringTie\ttranscript\t1\t20\t.\t+\t.\tID=exact;exonCount=1;exons=1-20;geneID=g1\n"
    )
    output = StringIO()

    evidence_inline_main(
        [
            "filter-tlf-by-dynamic-splice-scores",
            str(introns),
            str(scores),
            str(reliable),
            str(threshold),
        ],
        stdin=StringIO(transcript),
        stdout=output,
    )

    assert threshold.read_text(encoding="utf-8") == "10\n"
    assert output.getvalue() == transcript


def test_junction_protein_reintegration_adapters() -> None:
    annotated = [
        "chr1\tgffcompare\ttranscript\t10\t90\t.\t+\t.\t"
        'transcript_id "T1"; cmp_ref "P1"; class_code "j";\n',
        "chr1\tgffcompare\ttranscript\t100\t190\t.\t+\t.\t"
        'transcript_id "T2"; cmp_ref "P2"; class_code "=";\n',
    ]
    genes = [
        "chr1\tOrionGeno\ttranscript\t10\t90\t.\t+\t.\tID=P1;geneID=P1\n",
        "chr1\tOrionGeno\tgene\t10\t90\t.\t+\t.\tID=G1\n",
        "chr1\tOrionGeno\texon\t10\t90\t.\t+\t.\tParent=P1\n",
    ]
    assert junction_protein_id_lines(annotated) == ["P1\n"]
    assert gff3_gene_id_lines(genes) == ["P1\n"]
    assert set_feature_source_lines(genes, "OrionGenoP")[0].split("\t")[1] == "OrionGenoP"


def test_snap_adapters_cover_training_and_reintegration() -> None:
    kept = [
        "chr1\tOrionGeno\tmRNA\t10\t90\t.\t+\t.\t"
        "ID=G1-mRNA-1;Parent=G1;EvidenceProteinID=P1;"
        "EvidenceTranscriptID=T1;StartCodon=ATG;StopCodon=TAA;Class==;\n",
        "chr1\tOrionGeno\tCDS\t10\t90\t.\t+\t0\tParent=G1-mRNA-1\n",
    ]
    training = snap_training_gff_lines(kept)
    assert "\tgene\t" in training[0]
    assert evidence_transcript_id_lines(kept) == ["T1\n"]
    zff = gff3_to_zff_lines([">chr1\n", "A" * 100 + "\n"], training)
    assert zff == [">chr1\n", "Exon 10 90 G1-mRNA-1\n"]

    selected = [
        'chr1\tSNAP\ttranscript\t10\t90\t.\t+\t.\ttranscript_id "snap1"\n',
        'chr1\tSNAP\texon\t10\t90\t.\t+\t.\ttranscript_id "snap1"\n',
    ]
    converted = snap_filtered_gff_lines(selected)
    assert [line.split("\t")[2] for line in converted] == ["gene", "CDS", "exon"]

    annotated = [
        "chr1\tgffcompare\ttranscript\t10\t90\t.\t+\t.\t"
        "ID=T2;geneID=XLOC_1;xloc=XLOC_1;class_code==;\n",
        "chr1\tgffcompare\texon\t10\t90\t.\t+\t.\tParent=T2;\n",
    ]
    raw_annotated = [
        'chr1\tgffcompare\ttranscript\t10\t90\t.\t+\t.\ttranscript_id "T2"; class_code "=";\n',
    ]
    assert snapref_matched_id_lines(raw_annotated) == ["T2\n"]
    supported = snapref_supported_annotation_lines(annotated)
    assert len(supported) == 2
    assert "ID=T2" in supported[0]
    assert "AXLOC_1" in supported[0]


def test_snap_span_qc_drops_an_oversized_model_as_a_unit() -> None:
    records = [
        'chr1\tSNAP\ttranscript\t1\t7000000\t.\t+\t.\ttranscript_id "keep"\n',
        'chr1\tSNAP\texon\t1\t100\t.\t+\t.\ttranscript_id "keep"\n',
        'chr1\tSNAP\ttranscript\t1\t7000001\t.\t+\t.\ttranscript_id "drop"\n',
        'chr1\tSNAP\texon\t1\t100\t.\t+\t.\ttranscript_id "drop"\n',
    ]

    filtered, dropped = filter_snap_models_by_span_lines(records)

    assert filtered == records[:2]
    assert dropped == [("drop", 7_000_001)]


def test_snap_gene_id_validation_rejects_duplicates() -> None:
    records = [
        "chr1\tSNAP\tgene\t1\t100\t.\t+\t.\tID=snap1\n",
        "chr1\tSNAP\tgene\t200\t300\t.\t+\t.\tID=snap1\n",
    ]

    with pytest.raises(RuntimeError, match="duplicate SNAP gene ID snap1"):
        validate_unique_snap_gene_ids_lines(records)


def test_snap_gene_id_validation_passes_unique_records_through() -> None:
    records = [
        "chr1\tSNAP\tgene\t1\t100\t.\t+\t.\tID=snap1\n",
        "chr1\tSNAP\tCDS\t1\t100\t.\t+\t0\tParent=snap1\n",
        "chr1\tSNAP\tgene\t200\t300\t.\t+\t.\tID=snap2\n",
    ]

    assert validate_unique_snap_gene_ids_lines(records) == records
