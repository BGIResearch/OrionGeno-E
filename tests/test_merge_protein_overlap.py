"""Protein alignment evidence must not disappear at nonidentical CDS boundaries."""
import csv

import pytest

from oriongeno.merge.evidence import build_decision_evidence_index, find_protein_cds_overlap_records
from oriongeno.merge.models import (
    AnnotationInputSpec, ParsedAnnotation, SourceAnnotation, TranscriptBundle, TranscriptRef,
)
from oriongeno.merge.provenance import decision_provenance_attributes, write_decision_summary
from oriongeno.merge.scoring import decision_metrics_for_ref


def index_for(tmp_path, models):
    path = tmp_path / "protein.gff"
    lines = ["##gff-version 3"]
    for tid, strand, blocks in models:
        lines.append(f"chr1\tminiprot\tmRNA\t{blocks[0][0]}\t{blocks[-1][1]}\t.\t{strand}\t.\tID={tid}")
        for start, end in blocks:
            lines.append(f"chr1\tminiprot\tCDS\t{start}\t{end}\t.\t{strand}\t0\tParent={tid}")
    path.write_text("\n".join(lines) + "\n")
    return build_decision_evidence_index(
        rna_transcripts=[], rna_junction_stats=[],
        protein_alignments=[AnnotationInputSpec(path, "PROTEIN")], splice_qc_scores=None,
    )


def tx(blocks, strand="+"):
    segments = [("chr1", strand, a, b) for a, b in blocks]
    return TranscriptBundle("query", cds_segments=segments, exon_segments=segments)


def test_boundary_mismatch_is_reported_without_changing_score(tmp_path):
    evidence = index_for(tmp_path, [("p", "+", [(103, 399)])])
    source = SourceAnnotation("og", "OrionGeno", "", ParsedAnnotation("query.gff"))
    metrics = decision_metrics_for_ref(
        TranscriptRef(source, tx([(100, 399)])), evidence=evidence,
        source_cds_support={}, source_cds_records={}, source_intron_support={}, source_labels={},
    )
    assert metrics["protein_support_level"] == "none"  # legacy structural meaning
    assert metrics["protein_alignment_level"] == "cds_overlap"
    assert metrics["protein_alignment_query_cds_fraction"] == pytest.approx(.99)
    assert metrics["protein_alignment_record_cds_fraction"] == 1
    assert metrics["protein_score_contribution"] == 0
    assert metrics["decision_score"] == .5
    out = tmp_path / "decision.tsv"
    write_decision_summary(out, [metrics])
    row = next(csv.DictReader(out.open(), delimiter="\t"))
    assert row["protein_alignment_level"] == "cds_overlap"
    assert row["protein_alignment_best_evidence_id"]
    metrics["selected"] = "true"
    attrs = decision_provenance_attributes([metrics])[("og", "query")]
    assert attrs["protein_alignment_level"] == "cds_overlap"


def test_no_intron_span_or_opposite_strand_support(tmp_path):
    evidence = index_for(tmp_path, [("p", "+", [(1, 99), (301, 399)])])
    assert not find_protein_cds_overlap_records(tx([(100, 300)]), evidence)
    assert not find_protein_cds_overlap_records(tx([(1, 99)], "-"), evidence)
    values = list(find_protein_cds_overlap_records(tx([(1, 99)]), evidence).values())
    assert values == [(99, 1, .5)]  # fragment, not full alignment coverage


def test_different_proteins_not_pooled_and_bucket_boundaries(tmp_path):
    evidence = index_for(tmp_path, [
        ("p1", "+", [(16380, 16389)]), ("p2", "+", [(16390, 16399)]),
    ])
    matches = find_protein_cds_overlap_records(tx([(16380, 16399)]), evidence)
    assert len(matches) == 2
    assert set(matches.values()) == {(10, .5, 1)}


def test_duplicate_blocks_do_not_inflate_overlap(tmp_path):
    evidence = index_for(tmp_path, [("p", "+", [(1, 99)])])
    matches = find_protein_cds_overlap_records(tx([(1, 99), (1, 99)]), evidence)
    assert list(matches.values()) == [(99, 1, 1)]


def test_exact_protein_score_unchanged(tmp_path):
    evidence = index_for(tmp_path, [("p", "-", [(100, 399)])])
    source = SourceAnnotation("og", "OrionGeno", "", ParsedAnnotation("query.gff"))
    metrics = decision_metrics_for_ref(
        TranscriptRef(source, tx([(100, 399)], "-")), evidence=evidence,
        source_cds_support={}, source_cds_records={}, source_intron_support={}, source_labels={},
    )
    assert metrics["protein_alignment_level"] == metrics["protein_support_level"] == "exact_cds"
    assert metrics["protein_score_contribution"] == 2
    assert metrics["decision_score"] == 2.5
