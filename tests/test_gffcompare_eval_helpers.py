from io import StringIO

from oriongeno.evidence_tools.streams.evaluation import (
    cds_as_exon_lines,
    exact_cds_representative_id_lines,
    matched_query_lines,
    matched_reference_lines,
    protein_coding_transcript_id_lines,
    transcript_cds_group_lines,
)


def test_cds_as_exon_lines_removes_existing_exons() -> None:
    lines = [
        "# annotation\n",
        "chr1\tRef\ttranscript\t1\t9\t.\t+\t.\tID=t1\n",
        "chr1\tRef\tCDS\t1\t9\t.\t+\t0\tParent=t1\n",
        "chr1\tRef\texon\t1\t9\t.\t+\t.\tParent=t1\n",
    ]

    output = list(cds_as_exon_lines(lines))

    assert output[0] == lines[0]
    assert output[1] == lines[1]
    assert output[2].split("\t")[2] == "exon"
    assert len(output) == 3


def test_match_helpers_join_reference_and_query_tables(tmp_path) -> None:
    reference_table = tmp_path / "reference.tsv"
    query_table = tmp_path / "query.tsv"
    reference_table.write_text("locus1 gene1 ref1\n", encoding="utf-8")
    query_table.write_text("query_gene query1\nother_gene query2\n", encoding="utf-8")
    trmap = StringIO(">query1\nrow a b c d ref1\n")

    matched_reference = list(matched_reference_lines(trmap, reference_table))
    matched_query = list(matched_query_lines(matched_reference, query_table))

    assert matched_reference == ["locus1 gene1 ref1 query1\n"]
    assert matched_query == ["query_gene query1\n"]


def test_transcript_cds_groups_ignore_utr_within_gene() -> None:
    lines = [
        "chr1\tRef\tmRNA\t1\t300\t.\t+\t.\tID=t1;Parent=g1\n",
        "chr1\tRef\tCDS\t101\t150\t.\t+\t0\tParent=t1\n",
        "chr1\tRef\tCDS\t201\t250\t.\t+\t1\tParent=t1\n",
        "chr1\tRef\tmRNA\t50\t280\t.\t+\t.\tID=t2;Parent=g1\n",
        "chr1\tRef\tCDS\t101\t150\t.\t+\t0\tParent=t2\n",
        "chr1\tRef\tCDS\t201\t250\t.\t+\t1\tParent=t2\n",
        "chr1\tRef\tmRNA\t50\t280\t.\t+\t.\tID=t3;Parent=g1\n",
        "chr1\tRef\tCDS\t110\t150\t.\t+\t0\tParent=t3\n",
        "chr1\tRef\tCDS\t201\t250\t.\t+\t1\tParent=t3\n",
        "chr1\tRef\tmRNA\t1\t300\t.\t+\t.\tID=t4;Parent=g2\n",
        "chr1\tRef\tCDS\t101\t150\t.\t+\t0\tParent=t4\n",
        "chr1\tRef\tCDS\t201\t250\t.\t+\t1\tParent=t4\n",
        "chr1\tRef\tlnc_RNA\t1\t50\t.\t+\t.\tID=nc1;Parent=g1\n",
    ]

    groups = [line.rstrip().split("\t") for line in transcript_cds_group_lines(lines)]
    group_by_transcript = {fields[1]: fields[0] for fields in groups}

    assert group_by_transcript["t1"] == group_by_transcript["t2"]
    assert group_by_transcript["t1"] != group_by_transcript["t3"]
    assert group_by_transcript["t1"] != group_by_transcript["t4"]
    assert group_by_transcript["nc1"].startswith("noncoding:")
    assert len(set(group_by_transcript.values())) == 4


def test_exact_cds_representatives_do_not_merge_contained_terminal_cds() -> None:
    lines = [
        "chr1\tRef\tmRNA\t1\t300\t.\t+\t.\tID=t1;Parent=g1\n",
        "chr1\tRef\tCDS\t101\t150\t.\t+\t0\tParent=t1\n",
        "chr1\tRef\tCDS\t201\t250\t.\t+\t1\tParent=t1\n",
        "chr1\tRef\tmRNA\t1\t300\t.\t+\t.\tID=t2;Parent=g1\n",
        "chr1\tRef\tCDS\t101\t150\t.\t+\t0\tParent=t2\n",
        "chr1\tRef\tCDS\t201\t250\t.\t+\t1\tParent=t2\n",
        "chr1\tRef\tmRNA\t1\t300\t.\t+\t.\tID=t3;Parent=g1\n",
        "chr1\tRef\tCDS\t110\t150\t.\t+\t0\tParent=t3\n",
        "chr1\tRef\tCDS\t201\t250\t.\t+\t1\tParent=t3\n",
    ]

    representatives = list(exact_cds_representative_id_lines(lines))

    assert representatives == ["t1\n", "t3\n"]


def test_match_helpers_count_one_match_per_cds_group(tmp_path) -> None:
    reference_table = tmp_path / "reference.tsv"
    query_table = tmp_path / "query.tsv"
    reference_groups = tmp_path / "reference.groups.tsv"
    query_groups = tmp_path / "query.groups.tsv"
    reference_table.write_text("locus1 gene1 ref1\n", encoding="utf-8")
    query_table.write_text("query_gene query1\nquery_gene query2\n", encoding="utf-8")
    reference_groups.write_text("ref_group ref1 gene1 chr1|+|1-9\n", encoding="utf-8")
    query_groups.write_text(
        "query_group query1 query_gene chr1|+|1-9\nquery_group query2 query_gene chr1|+|1-9\n",
        encoding="utf-8",
    )
    trmap = StringIO(">query1\nrow a b c d ref1\n>query2\nrow a b c d ref1\n")

    matched_reference = list(
        matched_reference_lines(
            trmap,
            reference_table,
            reference_groups,
            query_groups,
        )
    )
    matched_query = list(matched_query_lines(matched_reference, query_table, query_groups))

    assert matched_reference == ["locus1 gene1 ref_group query_group\n"]
    assert matched_query == ["query_gene query1\n", "query_gene query2\n"]


def test_match_helpers_preserve_multiple_ungrouped_queries(tmp_path) -> None:
    reference_table = tmp_path / "reference.tsv"
    reference_table.write_text("locus1 gene1 ref1\n", encoding="utf-8")
    trmap = StringIO(">query1\nrow a b c d ref1\n>query2\nrow a b c d ref1\n")

    matched_reference = list(matched_reference_lines(trmap, reference_table))

    assert matched_reference == [
        "locus1 gene1 ref1 query1\n",
        "locus1 gene1 ref1 query2\n",
    ]


def test_protein_coding_ids_use_cds_and_explicit_biotypes() -> None:
    lines = [
        "chr1\tRef\tgene\t1\t100\t.\t+\t.\tID=g1;gene_biotype=protein_coding\n",
        "chr1\tRef\tmRNA\t1\t100\t.\t+\t.\tID=coding;Parent=g1;transcript_biotype=protein_coding\n",
        "chr1\tRef\tCDS\t1\t90\t.\t+\t0\tParent=coding\n",
        "chr1\tRef\tgene\t101\t200\t.\t+\t.\tID=g2;gene_biotype=lncRNA\n",
        "chr1\tRef\tmRNA\t101\t200\t.\t+\t.\tID=mislabelled_lnc;Parent=g2\n",
        "chr1\tRef\tCDS\t110\t190\t.\t+\t0\tParent=mislabelled_lnc\n",
        "chr1\tRef\tgene\t201\t300\t.\t+\t.\tID=g3;gene_biotype=processed_pseudogene;pseudo=true\n",
        "chr1\tRef\tmRNA\t201\t300\t.\t+\t.\tID=pseudo;Parent=g3\n",
        "chr1\tRef\tCDS\t210\t290\t.\t+\t0\tParent=pseudo\n",
        "chr1\tRef\ttranscript\t301\t400\t.\t+\t.\tID=fallback;Parent=g4\n",
        "chr1\tRef\tCDS\t310\t390\t.\t+\t0\tParent=fallback\n",
        "chr1\tRef\tmRNA\t401\t500\t.\t+\t.\tID=no_cds;Parent=g5;transcript_biotype=protein_coding\n",
        "chr1\tRef\tlnc_RNA\t501\t600\t.\t+\t.\tID=conflicting_lnc;Parent=g6;transcript_biotype=protein_coding\n",
        "chr1\tRef\tCDS\t510\t590\t.\t+\t0\tParent=conflicting_lnc\n",
        "chr1\tRef\tmRNA\t601\t700\t.\t+\t.\tID=conflicting_pseudo;Parent=g7;gene_biotype=processed_pseudogene;transcript_biotype=protein_coding\n",
        "chr1\tRef\tCDS\t610\t690\t.\t+\t0\tParent=conflicting_pseudo\n",
    ]

    assert list(protein_coding_transcript_id_lines(lines)) == [
        "coding\n",
        "fallback\n",
    ]


def test_protein_coding_ids_parse_gtf_and_inherit_gene_pseudogene() -> None:
    lines = [
        'chr1\tRef\tgene\t1\t100\t.\t+\t.\tgene_id "g1"; gene_biotype "protein_coding";\n',
        'chr1\tRef\ttranscript\t1\t100\t.\t+\t.\tgene_id "g1"; transcript_id "t1"; transcript_biotype "mRNA";\n',
        'chr1\tRef\tCDS\t1\t90\t.\t+\t0\tgene_id "g1"; transcript_id "t1";\n',
        'chr1\tRef\tgene\t101\t200\t.\t+\t.\tgene_id "g2"; gene_biotype "processed_pseudogene";\n',
        'chr1\tRef\ttranscript\t101\t200\t.\t+\t.\tgene_id "g2"; transcript_id "t2"; transcript_biotype "mRNA";\n',
        'chr1\tRef\tCDS\t110\t190\t.\t+\t0\tgene_id "g2"; transcript_id "t2";\n',
    ]

    assert list(protein_coding_transcript_id_lines(lines)) == ["t1\n"]
