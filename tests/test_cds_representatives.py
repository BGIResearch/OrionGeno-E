"""Regression tests for final coding representatives and their supporting evidence."""

import csv
from dataclasses import replace

from oriongeno.evidence_tools.junction_read_stats import (
    collect_junction_stats,
    write_junction_stats,
)
from oriongeno.merge import AnnotationInputSpec, merge_annotation_files
from oriongeno.merge.annotation import read_annotation
from oriongeno.merge.config import MergePolicy, OrionGenoCodingQc
from oriongeno.merge.evidence import build_decision_evidence_index
from oriongeno.merge.models import SourceAnnotation, TranscriptBundle
from oriongeno.merge.representatives import (
    index_library_support,
    representative_rank,
    weakest_junction,
)
from oriongeno.merge.request import MergeInputs, MergeOutputs, MergeRequest
from oriongeno.merge.selection import select_decision_transcripts


def model(tid, start, end, *, cds=True):
    rows = [f"chr1\tE\tmRNA\t{start}\t300\t.\t+\t.\tID={tid};Parent=g"]
    for a, b in [(start, end), (201, 300)]:
        rows.append(f"chr1\tE\texon\t{a}\t{b}\t.\t+\t.\tParent={tid}")
    if cds:
        rows.append(f"chr1\tE\tCDS\t211\t270\t.\t+\t0\tParent={tid}")
    return "\n".join(rows) + "\n"


def test_ranking_uses_first_difference():
    for i in range(7):
        first = [0] * i + [1] + [0] * (6 - i)
        second = [0] * i + [0] + [10] * (6 - i)
        assert representative_rank(*first, "z") < representative_rank(*second, "a")
    assert representative_rank(*([0] * 7), "a") < representative_rank(*([0] * 7), "z")


def test_single_exon_uses_both_ends_and_repeated_evidence_is_not_summed():
    support = {}
    for tid in ("M1:3:1.5", "M2:2:90", "M3:3:2", "no_count", "invalid:4:nan"):
        index_library_support(support, TranscriptBundle(tid, exon_segments=[("chr1", "-", 25, 50)]))
    assert support == {("chr1", "-", 25, 50): (3, 2.0)}


def test_complete_long_reads_and_weakest_junction(tmp_path):
    def sam(flag, cigar, tag="ts:A:+", mapq=60):
        return f"r\t{flag}\tchr1\t101\t{mapq}\t{cigar}\t*\t0\t0\t*\t*\t{tag}\n"

    cigar = "10M90N10M40N10M"
    lines = [
        sam(0, cigar),
        sam(16, cigar, "ts:A:-"),
        sam(0, "10M90N20M"),
        sam(0, "5S" + cigar),
        sam(0, cigar, mapq=19),
        sam(0, cigar, "ts:A:+\tSA:Z:x"),
        sam(0, "3M1I7M90N10M40N5M"),
        sam(0, cigar, "ts:A:-"),
    ]
    path = tmp_path / "long.tsv"
    counts, _ = collect_junction_stats(lines, long_read=True)
    write_junction_stats(path, counts, sample_label="s", library_type="long")
    spec = AnnotationInputSpec(path, "s.long")
    ev = build_decision_evidence_index(
        rna_transcripts=[],
        rna_junction_stats=[spec],
        protein_alignments=[],
        splice_qc_scores=None,
    )
    chain = (("chr1", "+", 111, 200), ("chr1", "+", 211, 250))
    assert ev.long_chain_reads[chain] == 2
    assert ev.long_chain_reads[chain[:1]] == 1
    assert weakest_junction(chain, ev.rna_junction_stats) == 2
    for observations in ev.rna_junction_stats.values():
        observations.append(
            replace(observations[0], sample_label="s.short:s", library_type="short")
        )
    assert weakest_junction(chain, ev.rna_junction_stats) == 2
    for observations in ev.rna_junction_stats.values():
        observations[-1] = replace(observations[-1], sample_label="other.short:other")
    assert weakest_junction(chain, ev.rna_junction_stats) == 3
    for observations in ev.rna_junction_stats.values():
        observations.pop()
    minus = tuple((c, "-", a, b) for c, _, a, b in chain)
    assert weakest_junction(minus, ev.rna_junction_stats) == 1
    assert weakest_junction(chain + (("chr1", "+", 261, 280),), ev.rna_junction_stats) == 0
    # An earlier junction table has no read paths. Junctions alone cannot prove a chain.
    legacy = tmp_path / "old.tsv"
    legacy.write_text(
        "".join("\t".join(line.split("\t")[:-3]) + "\n" for line in path.read_text().splitlines())
    )
    old = build_decision_evidence_index(
        rna_transcripts=[],
        rna_junction_stats=[AnnotationInputSpec(legacy, "s.long")],
        protein_alignments=[],
        splice_qc_scores=None,
    )
    assert old.long_chain_reads == {}
    assert weakest_junction(minus, old.rna_junction_stats) == 0


def test_full_rna_chain_beats_longer_utr_and_redirects_earlier_duplicate(tmp_path):
    models = tmp_path / "models.gff"
    models.write_text(model("a", 1, 100) + model("b", 1, 100) + model("c", 100, 125))
    rna = tmp_path / "rna.gff"
    rna.write_text(model("rna1:2:100", 11, 100, cds=False) + model("rna2:3:1", 99, 125, cds=False))
    ev = build_decision_evidence_index(
        rna_transcripts=[AnnotationInputSpec(rna, "RNA")],
        rna_junction_stats=[],
        protein_alignments=[],
        splice_qc_scores=None,
    )
    ev.long_chain_reads[(("chr1", "+", 101, 200),)] = 8
    source = SourceAnnotation("trusted", "Trusted", "T", read_annotation(models))
    selected, stats, rows = select_decision_transcripts(
        [source], evidence=ev, policy=MergePolicy(mode="Nonlinear", decision_min_score=0)
    )
    assert selected == {"trusted": {"c"}}
    assert stats["selected_transcripts"] == 1
    assert stats["same_cds_duplicates_dropped"] == 2
    assert stats["cds_chain_duplicates_dropped"] == 1
    winner = next(row for row in rows if row["selected"] == "true")
    assert all(
        r["replaced_by_provenance_id"] == winner["provenance_id"] for r in rows if r != winner
    )


def test_original_publishes_one_structure_and_consistent_provenance(tmp_path):
    base = tmp_path / "prediction.gff"
    base.write_text(model("old", 40, 100))
    evidence = tmp_path / "evidence.gff"
    evidence.write_text(
        model("short", 1, 10)
        + model("long", 70, 140)
        + model("different", 70, 140).replace("211\t270", "211\t267")
        + model("lnc", 1, 10, cds=False).replace("mRNA", "lnc_RNA")
    )
    output = tmp_path / "merged.gff"
    summary = merge_annotation_files(
        MergeRequest(MergeInputs(base, evidence), MergeOutputs(output))
    )
    annotation = read_annotation(output)
    assert set(annotation.transcripts) == {"EVIDENCE_long", "EVIDENCE_different", "EVIDENCE_lnc"}
    assert annotation.transcripts["EVIDENCE_long"].cds_phase_segments == [
        ("chr1", "+", 211, 270, "0")
    ]
    assert summary["integration"]["cds_chain_duplicates_dropped"] == 1
    assert "EVIDENCE_short" not in output.read_text()
    with (tmp_path / "merged.gff.provenance.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert {row["final_transcript_id"] for row in rows} == set(annotation.transcripts)
    assert any(
        row["final_transcript_id"] == "EVIDENCE_long" and row["evidence_record_id"] == "old"
        for row in rows
    )


def test_final_learned_output_uses_library_winner_for_gene_and_audit(tmp_path, learned_merge):
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr1\n" + "A" * 210 + "ATG" + "AAA" * 18 + "TAA" + "A" * 30 + "\n")
    base = tmp_path / "prediction.gff"
    base.write_text(model("base", 1, 100))
    evidence = tmp_path / "evidence.gff"
    evidence.write_text(model("wide", 1, 100) + model("narrow", 100, 125))
    rna = tmp_path / "panel.gtf"
    rna.write_text(
        'chr1\tRNA\texon\t101\t125\t.\t+\t.\ttranscript_id "MSTRG_1:4:2";\n'
        'chr1\tRNA\texon\t201\t290\t.\t+\t.\ttranscript_id "MSTRG_1:4:2";\n'
    )
    output = tmp_path / "out.gff"
    decision = tmp_path / "decisions.tsv"
    summary = learned_merge(
        MergeRequest(
            MergeInputs(
                base,
                evidence,
                rna_transcripts=[AnnotationInputSpec(rna, "RNA")],
                coding_qc_genome_path=genome,
            ),
            MergeOutputs(output, decision_summary_path=decision),
            MergePolicy(
                decision_min_score=0,
                oriongeno_coding_qc=OrionGenoCodingQc(
                    enabled=True, min_cds_nt=60, repair_with_evidence=False
                ),
            ),
        ),
        mode="Nonlinear",
    )
    merged = read_annotation(output)
    assert set(merged.transcripts) == {"EVIDENCE_narrow"}
    (gene,) = [r.fields for r in merged.records if r.fields[2] == "gene"]
    assert gene[3:5] == ["100", "300"]
    assert summary["integration"]["selected_transcripts"] == 1
    with decision.open() as handle:
        rows = {r["transcript_id"]: r for r in csv.DictReader(handle, delimiter="\t")}
    assert rows["narrow"]["selected"] == "true"
    assert rows["wide"]["reason"] == "lower_same_cds_chain_rank"
    assert rows["wide"]["replaced_by_transcript_id"] == "narrow"
    assert "EVIDENCE_wide" not in (tmp_path / "out.gff.attributes.tsv").read_text()
