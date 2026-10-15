from __future__ import annotations

from oriongeno.evidence_tools.cds_core import (
    assemble_transcript_sequence,
    first_in_frame_stop,
    load_protein_cds,
    transcript_cds_bounds,
    transcript_offset_for_genomic_position,
)


def test_protein_cds_index_is_shared_by_cds_commands() -> None:
    index = load_protein_cds(
        [
            "chr1\tprotein\tgene\t10\t30\t.\t+\t.\tID=p1\n",
            "chr1\tprotein\tCDS\t10\t18\t.\t+\t0\tParent=p1\n",
            "chr1\tprotein\tCDS\t22\t30\t.\t+\t0\tParent=p1\n",
        ]
    )

    assert index.records["p1"].startswith("chr1\tprotein\tgene")
    assert index.starts == {"p1": 10}
    assert index.ends == {"p1": 30}
    assert len(index.cds_lines["p1"]) == 2


def test_cds_coordinate_mapping_round_trips_on_both_strands() -> None:
    exons = [
        "chr1\t.\texon\t100\t109\t.\t+\t.\tParent=t1",
        "chr1\t.\texon\t200\t209\t.\t+\t.\tParent=t1",
    ]

    assert transcript_offset_for_genomic_position(exons, 105, True) == 5
    assert transcript_cds_bounds(exons, 5, 15, True) == (105, 204)
    assert transcript_offset_for_genomic_position(exons, 204, False) == 5
    assert transcript_cds_bounds(exons, 5, 15, False) == (105, 204)


def test_cds_sequence_and_internal_stop_are_centralized() -> None:
    exons = ["chr1\t.\texon\t1\t12\t.\t-\t.\tParent=t1"]
    assert assemble_transcript_sequence(exons, {"chr1": "ATGTAAATGTAA"}, "t1") == "TTACATTTACAT"
    assert first_in_frame_stop("ATGTAAATGTAA", 0, 12, 0) == 3
