import copy

import pytest

from oriongeno.evidence_tools.gff_annotation_tools import (
    iter_raw_protein_alignment_quality,
)
from oriongeno.evidence_tools.protein_evidence.alignment_layers import (
    alignment_evidence_layers,
    project_alignment_events,
)


def metadata(cg="3M", cs=":3", *, query_length=3, query_start=0, query_end=3,
             start=101, end=109, strand="+", frameshifts=0, stops=0, identity=1.0):
    return {
        "target": "target", "seqid": "chr", "strand": strand,
        "conservative_identity": identity, "query_coverage": (query_end - query_start) / query_length,
        "frameshifts": frameshifts, "stops": stops,
        "paf": {"target": "target", "seqid": "chr", "strand": strand,
                "query_length": query_length, "query_start": query_start, "query_end": query_end,
                "genome_start": start, "genome_end": end, "cg": cg, "cs": cs,
                "frameshifts": frameshifts, "stops": stops},
    }


def test_raw_parser_keeps_cg_cs_and_independent_axes_without_changing_old_status():
    raw = [
        "##PAF\ttarget\t3\t0\t3\t+\tchr\t1000\t100\t109\t9\t9\t0\tfs:i:0\tst:i:0\tcg:Z:3M\tcs:Z::3\n",
        "chr\tminiprot\tmRNA\t101\t112\t.\t+\t.\tID=MP1;Identity=1;Positive=1;Target=target 1 3\n",
        "chr\tminiprot\tCDS\t101\t112\t.\t+\t0\tParent=MP1\n",
        "chr\tminiprot\tstop_codon\t110\t112\t.\t+\t0\tParent=MP1\n",
    ]
    record = next(iter_raw_protein_alignment_quality(raw))
    assert record.metadata["paf"]["cg"] == "3M"
    assert record.metadata["paf"]["cs"] == ":3"
    assert record.metadata["quality_status"] == "strong"
    assert record.metadata["global_quality_status"] == "strong"
    assert record.metadata["defect_status"] == "clear"
    layers = alignment_evidence_layers(record.metadata)
    assert layers["defect_status"] == "clear"
    assert layers["events"] == []
    assert layers["terminal_stops"][0]["adjacent_to_alignment"]
    projected = project_alignment_events(layers, [(101, 112)], "+", "ATGAAACCCTAA")
    assert projected["terminal_stops"][0]["bases"] == "TAA"
    assert projected["terminal_stops"][0]["normal_terminal_stop_triplet"]
    assert projected["summary"]["events_in_RNA"] == 0


def test_weak_global_and_verified_defect_axes_are_independent():
    original = metadata("1M1F1M1G1M", ":1-g:1*gR:1", query_length=4, query_end=4,
                        end=111, frameshifts=2, identity=0.75)
    snapshot = copy.deepcopy(original)
    layers = alignment_evidence_layers(original)
    assert layers["parse_status"] == "valid"
    assert layers["global_quality_status"] == "weak"
    assert layers["defect_status"] == "defective"
    assert [(event["cg_op"], event["genomic_intervals"], event["frame_delta_nt"]) for event in layers["events"]] == [
        ("1F", [[104, 104]], 1), ("1G", [[108, 108]], -2),
    ]
    assert layers["events"][0]["query_start0"] == layers["events"][0]["query_end0"] == 1
    assert original == snapshot


def test_synthetic_negative_strand_frameshift_and_partial_RNA_boundary():
    original = metadata(
        "2M2G1I3M", ":2*ggG+S:3",
        query_length=8, query_start=1, query_end=8,
        end=117, strand="-", frameshifts=1, identity=0.9,
    )
    layers = alignment_evidence_layers(original)
    assert layers["parse_status"] == "valid"
    event = layers["events"][0]
    assert event["genomic_intervals"] == [[110, 111]]
    assert (event["query_start0"], event["query_end0"], event["target_aa"]) == (3, 4, "G")
    sequence = "C" * 9 + "GG" + "C" * 6
    projected = project_alignment_events(layers, [(104, 120)], "-", sequence)
    assert projected["events"][0]["rna_intervals"] == [[9, 11]]
    assert projected["events"][0]["sequence_match"] is True
    assert projected["events"][0]["same_frame_atg_orfs"]["count"] == 0
    assert projected["summary"]["boundary_compatible"] is False


def test_synthetic_domain_uses_compact_exact_cs_segments_and_preserves_fuzzy_end():
    original = metadata(
        "2M1F2M1G1M1I5M1D4M",
        ":1*attM-g:2*gR*aaaR+N:2*tagQ:2-tgg:4",
        query_length=16, query_end=16, end=147,
        frameshifts=2, stops=1, identity=0.7,
    )
    domain = {"name": "region", "start1": 8, "end1": 16, "source": "synthetic_annotation",
              "dbxref": "TEST:001", "partial_end": True, "raw_location": "8..>16"}
    layers = alignment_evidence_layers(original, domains=[domain])
    assert layers["parse_status"] == "valid"
    assert [event["genomic_intervals"] for event in layers["events"]] == [
        [[107, 107]], [[114, 114]], [[124, 126]],
    ]
    region = layers["domains"][0]
    assert region["exact_query_aa"] == 8
    assert region["aligned_query_aa"] == 9
    assert region["identity"] == pytest.approx(8 / 9)
    assert region["query_coverage"] == 1
    assert region["quality_status"] == "strong"
    assert region["event_indices"] == [2]
    assert region["genomic_only_gap_nt"] == 3
    assert region["partial_end"] is True
    assert region["raw_location"] == "8..>16"
    assert region["coverage_scope"] == "annotated_locatable_region"
    assert layers["global_quality_status"] == "weak"
    assert layers["defect_status"] == "defective"
    assert layers["exact_query_segments"] == [[0, 1], [2, 4], [7, 9], [10, 16]]


@pytest.mark.parametrize("operation,cs,exons,expected", [
    ("U", ":1*tG~gt4ag-ga:1", [(101, 104), (109, 113)], [[104, 104], [109, 110]]),
    ("V", ":1*tgG~gt4ag-a:1", [(101, 105), (110, 113)], [[104, 105], [110, 110]]),
])
@pytest.mark.parametrize("strand", ["+", "-"])
def test_split_codon_intron_is_not_frameshift_and_stop_projects_across_junction(operation, cs, exons, expected, strand):
    original = metadata(f"1M7{operation}1M", cs, end=113, stops=1, strand=strand)
    if strand == "-":
        exons = sorted((214 - right, 214 - left) for left, right in exons)
        expected = [[214 - right, 214 - left] for left, right in expected]
    layers = alignment_evidence_layers(original, domains=[{"name": "region", "start1": 1, "end1": 3}])
    assert layers["parse_status"] == "valid"
    assert len(layers["events"]) == 1
    assert layers["events"][0]["type"] == "internal_stop"
    assert layers["events"][0]["genomic_intervals"] == expected
    assert layers["domains"][0]["unknown_exact_query_aa"] == 1
    assert layers["domains"][0]["quality_status"] == "unknown"
    projected = project_alignment_events(layers, exons, strand, "ATGTGACCC")
    assert projected["summary"]["boundary_compatible"]
    assert projected["events"][0]["rna_intervals"] == [[3, 6]]
    assert projected["events"][0]["sequence_match"]
    assert projected["events"][0]["same_frame_atg_orfs"] == {"count": 1, "longest_nt": 6, "first_start0": 0}


def test_phase_zero_intron_keeps_exact_segments_without_false_defect():
    layers = alignment_evidence_layers(metadata("1M4N2M", ":1~gt4ag:2", end=113))
    assert layers["parse_status"] == "valid"
    assert layers["exact_query_segments"] == [[0, 3]]
    assert layers["coding_intervals"] == [[101, 103], [108, 113]]
    assert layers["defect_status"] == "clear"


def test_internal_stop_is_not_normal_terminal_stop_and_U_is_not_silently_rewritten():
    original = metadata(cs=":1*tgaU:1", stops=1)
    original["terminal_stop_intervals"] = [(110, 112)]
    layers = alignment_evidence_layers(original)
    assert layers["events"][0]["target_aa"] == "U"
    assert layers["defect_status"] == "defective"
    projected = project_alignment_events(layers, [(101, 112)], "+", "ATGTGACCCTAA")
    assert projected["events"][0]["rna_intervals"] == [[3, 6]]
    assert projected["events"][0]["same_frame_atg_orfs"]["count"] == 1
    assert projected["terminal_stops"][0]["bases"] == "TAA"
    assert len(projected["events"]) == 1


@pytest.mark.parametrize("cg,cs", [
    (None, ":3"), ("3M", None), ("3M", ":2"), ("3M", ":0:3"),
    ("3Mgarbage", ":3"), ("3M", ":3garbage"), ("3M", "*acQ:2"),
    ("1F2M", ":2-a"), ("1M4N2M", ":1~gt5ag:2"),
])
def test_invalid_or_incomplete_CG_CS_is_unknown_never_clear(cg, cs):
    layers = alignment_evidence_layers(metadata(cg, cs), domains=[{"name": "region", "start1": 1, "end1": 3}])
    assert layers["parse_status"] == "unknown"
    assert layers["defect_status"] == "unknown"
    assert layers["events"] == []
    assert layers["domains"][0]["quality_status"] == "unknown"
    assert layers["domains"][0]["identity"] is None


@pytest.mark.parametrize("key", ["frameshifts", "stops"])
def test_reported_counter_mismatch_prevents_false_clear(key):
    original = metadata()
    original[key] = original["paf"][key] = 1
    layers = alignment_evidence_layers(original)
    assert layers["parse_status"] == "unknown"
    assert layers["defect_status"] == "unknown"


def test_duplicate_conflicting_raw_model_is_unknown_even_with_valid_last_CG_CS():
    original = metadata()
    original["match_status"] = "conflicting_raw_quality"
    assert alignment_evidence_layers(original)["parse_status"] == "unknown"


def test_missing_reported_counts_cannot_become_clear_zero():
    original = metadata()
    original["frameshifts"] = original["paf"]["frameshifts"] = None
    layers = alignment_evidence_layers(original)
    assert layers["parse_status"] == "valid"
    assert layers["defect_status"] == "unknown"


def test_missing_domain_is_unavailable_not_negative_and_invalid_domain_stays_unknown():
    assert alignment_evidence_layers(metadata())["domain_status"] == "unavailable"
    layers = alignment_evidence_layers(metadata(), domains=[{"name": "bad", "start1": 0, "end1": 3}])
    assert layers["parse_status"] == "valid"
    assert layers["domains"][0]["quality_status"] == "unknown"


def test_uncovered_domain_cannot_be_claimed_weak_or_strong():
    original = metadata("3M", ":3", query_length=8, query_start=3, query_end=6)
    domain = alignment_evidence_layers(original, domains=[{"name": "outside", "start1": 1, "end1": 2}])["domains"][0]
    assert domain["query_coverage"] == 0
    assert domain["identity"] is None
    assert domain["quality_status"] == "unknown"


def test_event_mismatch_and_outside_RNA_are_not_erased():
    layers = alignment_evidence_layers(metadata(cs=":1*tgaG:1", stops=1))
    mismatch = project_alignment_events(layers, [(101, 109)], "+", "ATGAAACCC")
    assert mismatch["events"][0]["sequence_match"] is False
    assert mismatch["summary"]["events_sequence_mismatch"] == 1
    outside = project_alignment_events(layers, [(101, 103), (107, 109)], "+", "ATGCCC")
    assert outside["events"][0]["projection_status"] == "outside"
    assert outside["summary"]["events_outside_RNA"] == 1
    assert outside["summary"]["boundary_compatible"] is False


@pytest.mark.parametrize("strand,sequence", [("-", "ATGAAACCC"), ("+", "ATG")])
def test_invalid_RNA_projection_is_explicitly_unknown(strand, sequence):
    projected = project_alignment_events(alignment_evidence_layers(metadata()), [(101, 109)], strand, sequence)
    assert projected["projection_status"] == "unknown"
    assert projected["summary"]["boundary_compatible"] is None


def test_synthetic_mixed_operations_and_adjacent_tokens_close_all_four_frameshifts():
    original = metadata(
        "1M2G1M2G1M1I1M2F2D1M7U1M2G1M",
        ":1*gtV:1*agS:1+V*tggV-gc-cgcggg:1*gG~gt4ag-ga:1*acT:1",
        query_length=12, query_end=12, end=142,
        frameshifts=4, identity=0.75,
    )
    original["terminal_stop_intervals"] = [(143, 145)]
    layers = alignment_evidence_layers(original)
    assert layers["parse_status"] == "valid"
    assert layers["parse_issues"] == []
    assert layers["defect_status"] == "defective"
    assert len(layers["events"]) == 4
    assert all(event["type"] == "frameshift" for event in layers["events"])
    assert [event["genomic_intervals"] for event in layers["events"]] == [
        [[104, 105]], [[109, 110]], [[117, 118]], [[138, 139]],
    ]
    assert [event["cg_op"] for event in layers["events"]] == ["2G", "2G", "2F", "2G"]
    assert [(event["query_start0"], event["query_end0"]) for event in layers["events"]] == [
        (1, 2), (3, 4), (7, 7), (10, 11),
    ]
    assert layers["aligned_query_aa"] == 12
    assert layers["ambiguous_exact_query_segments"] == [[8, 9]]
    assert [(gap["cg_op"], gap["nt"]) for gap in layers["genomic_only_gaps"]] == [("2F", 2), ("2D", 6)]
    assert layers["terminal_stops"][0]["adjacent_to_alignment"]


@pytest.mark.parametrize("cg,cs,query_length", [
    ("1I1M", "+V*tggV", 2),
    ("2I1M", "+V**tggV", 3),
    ("1I1I1M", "+V+G:1", 3),
    ("2M", "*attM*tggV", 2),
    ("1M1M", ":1:1", 2),
])
def test_adjacent_legal_cs_tokens_preserve_boundaries_and_literal_inserted_stop(cg, cs, query_length):
    nucleotide_length = 6 if cg in ("2M", "1M1M") else 3
    layers = alignment_evidence_layers(metadata(
        cg, cs, query_length=query_length, query_end=query_length,
        end=100 + nucleotide_length,
    ))
    assert layers["parse_status"] == "valid"
    assert layers["defect_status"] == "clear"


def test_adjacent_frameshift_and_inframe_deletions_remain_distinct_events():
    layers = alignment_evidence_layers(metadata(
        "1M2F2D1M", ":1-gc-cgcggg:1", query_length=2, query_end=2,
        end=114, frameshifts=1,
    ))
    assert layers["parse_status"] == "valid"
    assert len(layers["events"]) == 1
    assert layers["events"][0]["cg_op"] == "2F"
    assert layers["events"][0]["genomic_intervals"] == [[104, 105]]
    assert [(gap["cg_op"], gap["nt"]) for gap in layers["genomic_only_gaps"]] == [("2F", 2), ("2D", 6)]


@pytest.mark.parametrize("cs", ["+V*tgg", "+V*tggV?", "+V*tggV-g"])
def test_adjacent_token_fix_does_not_accept_damaged_or_nonclosing_cs(cs):
    layers = alignment_evidence_layers(metadata(
        "1I1M", cs, query_length=2, query_end=2, end=103,
    ))
    assert layers["parse_status"] == "unknown"
    assert layers["defect_status"] == "unknown"
