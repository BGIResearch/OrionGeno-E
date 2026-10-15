from oriongeno.evidence_tools.junction_read_stats import (
    collect_junction_stats,
    load_junction_read_stats,
    transcript_junction_metrics,
    write_junction_stats,
)


def _sam_row(name, flag, pos, mapq, cigar, *tags):
    fields = [
        name,
        str(flag),
        "chr1",
        str(pos),
        str(mapq),
        cigar,
        "*",
        "0",
        "0",
        "A" * 30,
        "I" * 30,
        *tags,
    ]
    return "\t".join(fields) + "\n"


def test_collects_coordinates_mapq_anchor_strand_and_filters_flags():
    lines = [
        "@SQ\tSN:chr1\tLN:1000\n",
        _sam_row("unique", 0, 100, 60, "10M90N20M", "NH:i:1", "XS:A:+"),
        _sam_row("multi", 0, 100, 10, "10M90N5M", "NH:i:2", "XS:A:-"),
        _sam_row("duplicate", 0x400, 100, 60, "10M90N20M", "NH:i:1"),
        _sam_row("secondary", 0x100, 100, 60, "10M90N20M", "NH:i:1"),
        _sam_row("unspliced", 0, 100, 60, "30M", "NH:i:1"),
    ]

    junctions, counters = collect_junction_stats(lines)

    assert set(junctions) == {("chr1", 110, 199)}
    stats = junctions[("chr1", 110, 199)]
    assert stats.alignment_count == 2
    assert stats.unique_mapping_alignment_count == 1
    assert stats.high_mapq_alignment_count == 1
    assert stats.mapq_sum == 70
    assert stats.min_anchor_bp == 5
    assert stats.max_anchor_bp == 10
    assert stats.anchor_sum_bp == 15
    assert stats.plus_strand_alignment_count == 1
    assert stats.minus_strand_alignment_count == 1
    assert counters["filtered_duplicate"] == 1
    assert counters["filtered_secondary"] == 1
    assert counters["unspliced_alignments"] == 1


def test_stats_round_trip_and_cds_intron_aggregation(tmp_path):
    junctions, _ = collect_junction_stats(
        [
            _sam_row("j1", 0, 100, 40, "10M90N20M", "NH:i:1", "XS:A:+"),
            _sam_row("j2", 0, 180, 35, "20M50N10M", "NH:i:1", "XS:A:+"),
        ]
    )
    path = tmp_path / "junctions.tsv"
    write_junction_stats(path, junctions, sample_label="tissue1", library_type="short")
    header = path.read_text(encoding="utf-8").splitlines()[0].split("\t")
    assert header[0] == "sample_label"
    assert "junction_stats_schema_version" not in header
    index = load_junction_read_stats([("RNA1", path)])

    metrics = transcript_junction_metrics(
        [
            ("chr1", "+", 110, 199),
            ("chr1", "+", 200, 249),
        ],
        index,
    )

    assert metrics["rna_junction_stats_intron_fraction"] == 1.0
    assert metrics["rna_junction_alignment_count_min"] == 1
    assert metrics["rna_junction_unique_alignment_count_min"] == 1
    assert metrics["rna_junction_high_mapq_fraction"] == 1.0
    assert metrics["rna_junction_mean_mapq"] == 37.5
    assert metrics["rna_junction_min_anchor_bp"] == 10
    assert metrics["rna_junction_sample_breadth_min"] == 1
    assert metrics["rna_junction_strand_consistency"] == 1.0
    assert metrics["rna_short_junction_alignment_count_min"] == 1
    assert metrics["rna_long_junction_alignment_count_min"] == 0


def test_missing_read_stats_distinguishes_single_exon_from_unsupported_introns():
    assert transcript_junction_metrics([], {})["rna_junction_alignment_count_min"] is None
    metrics = transcript_junction_metrics([("chr1", "+", 10, 20)], {})
    assert metrics["rna_junction_stats_intron_fraction"] == 0.0
    assert metrics["rna_junction_alignment_count_min"] == 0
    assert metrics["rna_junction_mean_mapq"] is None
