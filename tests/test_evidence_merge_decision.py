"""Tests for evidence-merge decision gating."""

import csv
import hashlib
import json
from io import StringIO

import pytest

from oriongeno import __version__
from oriongeno.evidence_tools.junction_read_stats import JunctionReadObservation
from oriongeno.merge import (
    AnnotationInputSpec,
    DecisionGating,
    OrionGenoCodingQc,
    merge_annotation_files,
)
from oriongeno.merge.annotation import read_annotation
from oriongeno.merge.cli import build_evidence_merge_parser
from oriongeno.merge.config import MergePolicy
from oriongeno.merge.constants import (
    PSEUDOGENE_CDS_CONFLICT,
    SOURCE_ROLE_CANDIDATE,
    SOURCE_ROLE_TRUSTED,
)
from oriongeno.merge.evidence import build_decision_evidence_index
from oriongeno.merge.models import (
    AnnotationRecord,
    DecisionEvidenceIndex,
    ParsedAnnotation,
    SourceAnnotation,
    TranscriptBundle,
)
from oriongeno.merge.provenance import (
    decision_provenance_attributes,
    evidence_merge_implementation_sha256,
    write_decision_summary,
)
from oriongeno.merge.request import MergeInputs, MergeOutputs, MergeRequest
from oriongeno.merge.selection import select_decision_transcripts
from oriongeno.merge.transcripts import phase_signature_text, transcript_phase_signature
from oriongeno.merge.writer import write_clustered_annotation_records


def archived_attributes(output_path, feature_id):
    with open(f"{output_path}.attributes.tsv", encoding="utf-8", newline="") as handle:
        return next(row["attributes"] for row in csv.DictReader(handle, delimiter="\t")
                    if row["feature_id"] == feature_id)


def test_pseudogene_review_uses_retained_cds_blocks_and_strand(tmp_path):
    prediction = tmp_path / "prediction.gff"
    prediction.write_text(
        "chr1\tO\tmRNA\t10\t90\t.\t+\t.\tID=coding\n"
        "chr1\tO\tCDS\t10\t30\t.\t+\t0\tParent=coding\n"
        "chr1\tO\tCDS\t60\t90\t.\t+\t0\tParent=coding\n",
        encoding="utf-8",
    )
    evidence = tmp_path / "evidence.gff"
    models = ((20, 30, "+", "collision"), (31, 59, "+", "intronic"), (20, 30, "-", "antisense"))
    evidence.write_text(
        "".join(
            f"chr1\tE\tpseudogenic_transcript\t{start}\t{end}\t.\t{strand}\t.\t"
            f"ID={tid};candidate_status=supported_pseudogene;pseudo=true\n"
            f"chr1\tE\texon\t{start}\t{end}\t.\t{strand}\t.\tParent={tid}\n"
            for start, end, strand, tid in models
        ),
        encoding="utf-8",
    )
    sources = [
        SourceAnnotation("prediction", "O", "", read_annotation(prediction)),
        SourceAnnotation("evidence", "E", "", read_annotation(evidence)),
    ]
    selection, stats, rows = select_decision_transcripts(
        sources, evidence=DecisionEvidenceIndex(), policy=MergePolicy(mode="Nonlinear", decision_min_score=0),
    )
    assert selection == {"prediction": {"coding"}, "evidence": {"intronic", "antisense"}}
    assert stats["pseudogene_final_cds_conflicts"] == 1
    row = next(row for row in rows if row["transcript_id"] == "collision")
    assert (row["selected"], row["reason"], row["confidence_tier"]) == (
        "false", PSEUDOGENE_CDS_CONFLICT, "deferred"
    )

    merged = tmp_path / "merged.gff"
    output = merge_annotation_files(MergeRequest(
        MergeInputs(oriongeno_path=prediction, evidence_path=evidence),
        MergeOutputs(output_path=merged),
        MergePolicy(mode="Original"),
    ))
    assert output["integration"]["pseudogene_final_cds_conflicts"] == 1
    gff = merged.read_text(encoding="utf-8")
    assert "collision" not in gff and all(tid in gff for tid in ("coding", "intronic", "antisense"))


def _genome_with_internal_stop_and_downstream_orf() -> dict[str, str]:
    disrupted_prefix = "ATG" + "AAA" * 8 + "TAA"
    repaired_cds = "ATG" + "AAA" * 55 + "TAA"
    chromosome = list("N" * 300)
    chromosome[0:100] = disrupted_prefix + repaired_cds[:70]
    chromosome[199:300] = repaired_cds[70:]
    return {"chr1": "".join(chromosome)}


def _repaired_two_exon_transcript(transcript_id: str = "tx_repaired") -> TranscriptBundle:
    return TranscriptBundle(
        transcript_id=transcript_id,
        gene_id="gene_repaired",
        record_indices={1, 2, 3},
        exon_segments=[
            ("chr1", "+", 1, 100),
            ("chr1", "+", 200, 300),
        ],
        cds_segments=[
            ("chr1", "+", 31, 100),
            ("chr1", "+", 200, 300),
        ],
        transcript_span=("chr1", "+", 1, 300),
    )


def _two_exon_transcript(transcript_id: str = "tx1") -> TranscriptBundle:
    return TranscriptBundle(
        transcript_id=transcript_id,
        gene_id="gene1",
        record_indices={1, 2, 3},
        exon_segments=[
            ("chr1", "+", 1, 100),
            ("chr1", "+", 200, 300),
        ],
        cds_segments=[
            ("chr1", "+", 1, 100),
            ("chr1", "+", 200, 300),
        ],
        transcript_span=("chr1", "+", 1, 300),
    )


def _three_exon_transcript(transcript_id: str = "tx1") -> TranscriptBundle:
    return TranscriptBundle(
        transcript_id=transcript_id,
        gene_id="gene1",
        record_indices={1, 2, 3},
        exon_segments=[
            ("chr1", "+", 1, 100),
            ("chr1", "+", 200, 300),
            ("chr1", "+", 400, 500),
        ],
        cds_segments=[
            ("chr1", "+", 1, 100),
            ("chr1", "+", 200, 300),
            ("chr1", "+", 400, 500),
        ],
        transcript_span=("chr1", "+", 1, 500),
    )


def _source_for(
    transcript: TranscriptBundle,
    *,
    key: str = "oriongeno",
    label: str = "OrionGeno",
    role: str = SOURCE_ROLE_TRUSTED,
) -> SourceAnnotation:
    annotation = ParsedAnnotation(path="oriongeno.gff")
    annotation.records = [
        AnnotationRecord(
            fields=[
                "chr1",
                label,
                "gene",
                "1",
                "300",
                ".",
                "+",
                ".",
                "ID=gene1",
            ],
            line_number=1,
            record_id="gene1",
            gene_id="gene1",
        ),
        AnnotationRecord(
            fields=[
                "chr1",
                label,
                "mRNA",
                "1",
                "300",
                ".",
                "+",
                ".",
                "ID=tx1;Parent=gene1",
            ],
            line_number=2,
            record_id="tx1",
            parents=("gene1",),
            gene_id="gene1",
            transcript_id=transcript.transcript_id,
        ),
        AnnotationRecord(
            fields=[
                "chr1",
                label,
                "exon",
                "1",
                "100",
                ".",
                "+",
                ".",
                "ID=tx1.exon1;Parent=tx1",
            ],
            line_number=3,
            parents=("tx1",),
            gene_id="gene1",
            transcript_id=transcript.transcript_id,
        ),
        AnnotationRecord(
            fields=[
                "chr1",
                label,
                "CDS",
                "1",
                "100",
                ".",
                "+",
                "0",
                "ID=tx1.cds1;Parent=tx1",
            ],
            line_number=4,
            parents=("tx1",),
            gene_id="gene1",
            transcript_id=transcript.transcript_id,
        ),
        AnnotationRecord(
            fields=[
                "chr1",
                label,
                "exon",
                "200",
                "300",
                ".",
                "+",
                ".",
                "ID=tx1.exon2;Parent=tx1",
            ],
            line_number=5,
            parents=("tx1",),
            gene_id="gene1",
            transcript_id=transcript.transcript_id,
        ),
        AnnotationRecord(
            fields=[
                "chr1",
                label,
                "CDS",
                "200",
                "300",
                ".",
                "+",
                "0",
                "ID=tx1.cds2;Parent=tx1",
            ],
            line_number=6,
            parents=("tx1",),
            gene_id="gene1",
            transcript_id=transcript.transcript_id,
        ),
    ]
    annotation.transcripts[transcript.transcript_id] = transcript
    annotation.gene_records["gene1"] = {0}
    annotation.gene_transcripts.setdefault(transcript.gene_id, set()).add(transcript.transcript_id)
    return SourceAnnotation(
        key=key,
        label=label,
        id_prefix="OG",
        annotation=annotation,
        role=role,
    )


def _select_one(
    evidence: DecisionEvidenceIndex,
    gating: DecisionGating = DecisionGating(),
) -> tuple[dict[str, set[str]], list[dict[str, object]]]:
    source = _source_for(_two_exon_transcript())
    selected_by_source, _stats, rows = select_decision_transcripts(
        [source],
        evidence=evidence,
        policy=MergePolicy(decision_min_score=2.0, decision_gating=gating),
    )
    return selected_by_source, rows


def _select_candidate(
    transcript: TranscriptBundle,
    evidence: DecisionEvidenceIndex,
    gating: DecisionGating = DecisionGating(),
) -> tuple[dict[str, set[str]], list[dict[str, object]]]:
    source = _source_for(
        transcript,
        key="evidence",
        label="Evidence",
        role=SOURCE_ROLE_CANDIDATE,
    )
    selected_by_source, _stats, rows = select_decision_transcripts(
        [source],
        evidence=evidence,
        policy=MergePolicy(decision_min_score=2.0, decision_gating=gating),
    )
    return selected_by_source, rows


def test_coding_qc_repairs_internal_stop_model_with_compatible_coding_model():
    raw_source = _source_for(_two_exon_transcript())
    replacement_source = _source_for(
        _repaired_two_exon_transcript(),
        key="evidence",
        label="Evidence",
        role=SOURCE_ROLE_CANDIDATE,
    )
    replacement_source.order = 1

    selected, stats, rows = select_decision_transcripts(
        [raw_source, replacement_source],
        evidence=DecisionEvidenceIndex(),
        coding_qc_genome=_genome_with_internal_stop_and_downstream_orf(),
        policy=MergePolicy(
            decision_min_score=2.0, oriongeno_coding_qc=OrionGenoCodingQc(enabled=True)
        ),
    )

    raw_row = next(row for row in rows if row["source_key"] == "oriongeno")
    replacement_row = next(row for row in rows if row["source_key"] == "evidence")
    assert selected["oriongeno"] == {"tx1"}
    assert selected["evidence"] == set()
    assert raw_row["coding_qc_status"] == "pass"
    assert raw_row["coding_qc_repair_applied"] is True
    assert "internal_stop" in raw_row["coding_qc_original_reasons"]
    assert raw_row["reason"] == "oriongeno_coding_qc_repaired"
    assert raw_row["coding_qc_repair_transcript_id"] == "tx_repaired"
    assert raw_row["coding_qc_repair_compatibility"] == "same_intron_chain"
    assert replacement_row["reason"] == "decision_score_below_threshold"
    assert raw_source.annotation.transcripts["tx1"].cds_segments == [
        ("chr1", "+", 31, 100),
        ("chr1", "+", 200, 300),
    ]
    assert stats["oriongeno_coding_qc_repaired"] == 1
    assert stats["oriongeno_coding_qc_replaced"] == 0


def test_coding_qc_repair_is_written_in_place_with_provenance(tmp_path, learned_merge):
    genome = _genome_with_internal_stop_and_downstream_orf()["chr1"]
    genome_path = tmp_path / "genome.fa"
    oriongeno_path = tmp_path / "oriongeno.gff"
    evidence_path = tmp_path / "evidence.gff"
    output_path = tmp_path / "merged.gff"
    decision_path = tmp_path / "decision.tsv"
    genome_path.write_text(f">chr1\n{genome}\n", encoding="utf-8")
    oriongeno_path.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\tOrionGeno\tgene\t1\t300\t.\t+\t.\tID=gene1",
                "chr1\tOrionGeno\tmRNA\t1\t300\t.\t+\t.\tID=tx1;Parent=gene1",
                "chr1\tOrionGeno\texon\t1\t100\t.\t+\t.\tID=tx1.exon1;Parent=tx1",
                "chr1\tOrionGeno\tCDS\t1\t100\t.\t+\t0\tID=tx1.cds1;Parent=tx1",
                "chr1\tOrionGeno\texon\t200\t300\t.\t+\t.\tID=tx1.exon2;Parent=tx1",
                "chr1\tOrionGeno\tCDS\t200\t300\t.\t+\t2\tID=tx1.cds2;Parent=tx1",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    evidence_path.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\tEvidence\tgene\t1\t300\t.\t+\t.\tID=gene_repaired",
                ("chr1\tEvidence\tmRNA\t1\t300\t.\t+\t.\tID=tx_repaired;Parent=gene_repaired"),
                ("chr1\tEvidence\texon\t1\t100\t.\t+\t.\tID=tx_repaired.exon1;Parent=tx_repaired"),
                ("chr1\tEvidence\tCDS\t31\t100\t.\t+\t0\tID=tx_repaired.cds1;Parent=tx_repaired"),
                (
                    "chr1\tEvidence\texon\t200\t300\t.\t+\t.\t"
                    "ID=tx_repaired.exon2;Parent=tx_repaired"
                ),
                ("chr1\tEvidence\tCDS\t200\t300\t.\t+\t2\tID=tx_repaired.cds2;Parent=tx_repaired"),
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    summary = learned_merge(
        MergeRequest(
            MergeInputs(
                oriongeno_path=oriongeno_path,
                evidence_path=evidence_path,
                coding_qc_genome_path=genome_path,
            ),
            MergeOutputs(output_path=output_path, decision_summary_path=decision_path),
            MergePolicy(mode="Linear", oriongeno_coding_qc=OrionGenoCodingQc(enabled=True)),
        )
    )

    output = output_path.read_text(encoding="utf-8")
    assert output.splitlines()[:3] == [
        "##gff-version 3",
        f"##oriongeno-version {__version__}",
        (
            "##oriongeno-evidence-merge-implementation-sha256 "
            f"{evidence_merge_implementation_sha256()}"
        ),
    ]
    transcript_line = next(line for line in output.splitlines() if "\tmRNA\t" in line)
    assert "ID=OrionGeno_tx1" in transcript_line
    assert "coding_qc_repair" not in transcript_line
    transcript_line = archived_attributes(output_path, "OrionGeno_tx1")
    assert "coding_qc_repair=true" in transcript_line
    assert "coding_qc_original_reasons=internal_stop" in transcript_line
    assert "coding_qc_repair_source=Evidence" in transcript_line
    assert "coding_qc_repair_transcript=tx_repaired" in transcript_line
    assert "\tCDS\t31\t100\t" in output
    assert "\tCDS\t200\t300\t" in output
    assert "\tCDS\t1\t100\t" not in output
    assert summary["integration"]["oriongeno_coding_qc_repaired"] == 1
    assert summary["integration"]["oriongeno_coding_qc_replaced"] == 0

    with open(f"{output_path}.provenance.tsv", encoding="utf-8", newline="") as handle:
        provenance = list(csv.DictReader(handle, delimiter="\t"))
    repair_row = next(row for row in provenance if row["relationship_type"] == "repairs_cds")
    assert repair_row["origin_transcript_id"] == "tx1"
    assert repair_row["evidence_record_id"] == "tx_repaired"
    assert repair_row["note"] == "compatibility=same_intron_chain"


def test_coding_qc_repairs_compatible_single_exon_model(tmp_path, learned_merge):
    disrupted_prefix = "ATG" + "AAA" * 8 + "TAA"
    repaired_cds = "ATG" + "AAA" * 55 + "TAA"
    chromosome = disrupted_prefix + repaired_cds + "N" * 49
    genome_path = tmp_path / "genome.fa"
    oriongeno_path = tmp_path / "oriongeno.gff"
    evidence_path = tmp_path / "evidence.gff"
    output_path = tmp_path / "merged.gff"
    decision_path = tmp_path / "decision.tsv"
    genome_path.write_text(f">chr1\n{chromosome}\n", encoding="utf-8")
    oriongeno_path.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\tOrionGeno\tgene\t1\t250\t.\t+\t.\tID=gene1",
                "chr1\tOrionGeno\tmRNA\t1\t250\t.\t+\t.\tID=tx1;Parent=gene1",
                "chr1\tOrionGeno\texon\t1\t250\t.\t+\t.\tID=tx1.exon1;Parent=tx1",
                "chr1\tOrionGeno\tCDS\t1\t201\t.\t+\t0\tID=tx1.cds1;Parent=tx1",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    evidence_path.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\tEVIDENCE\tgene\t1\t250\t.\t+\t.\tID=gene_repaired",
                ("chr1\tEVIDENCE\tmRNA\t1\t250\t.\t+\t.\tID=tx_repaired;Parent=gene_repaired"),
                ("chr1\tEVIDENCE\texon\t1\t250\t.\t+\t.\tID=tx_repaired.exon1;Parent=tx_repaired"),
                ("chr1\tEVIDENCE\tCDS\t31\t201\t.\t+\t0\tID=tx_repaired.cds1;Parent=tx_repaired"),
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    summary = learned_merge(
        MergeRequest(
            MergeInputs(
                oriongeno_path=oriongeno_path,
                evidence_path=evidence_path,
                coding_qc_genome_path=genome_path,
            ),
            MergeOutputs(output_path=output_path, decision_summary_path=decision_path),
            MergePolicy(mode="Linear", oriongeno_coding_qc=OrionGenoCodingQc(enabled=True)),
        )
    )

    output = output_path.read_text(encoding="utf-8")
    transcript_line = next(line for line in output.splitlines() if "\tmRNA\t" in line)
    assert "ID=OrionGeno_tx1" in transcript_line
    assert "coding_qc_repair" not in transcript_line
    transcript_line = archived_attributes(output_path, "OrionGeno_tx1")
    assert "coding_qc_repair=true" in transcript_line
    assert "\tCDS\t31\t201\t" in output
    assert "\tCDS\t1\t201\t" not in output
    assert summary["integration"]["oriongeno_coding_qc_repaired"] == 1

    with open(decision_path, encoding="utf-8", newline="") as handle:
        decisions = list(
            csv.DictReader(
                (line for line in handle if not line.startswith("#")),
                delimiter="\t",
            )
        )
    raw_row = next(row for row in decisions if row["source_label"] == "OrionGeno")
    assert raw_row["coding_qc_repair_compatibility"] == "single_exon_overlap"
    assert float(raw_row["coding_qc_repair_overlap_fraction"]) == 1.0


def test_coding_qc_can_disable_in_place_repair_and_use_legacy_replacement():
    raw_source = _source_for(_two_exon_transcript())
    replacement_source = _source_for(
        _repaired_two_exon_transcript(),
        key="evidence",
        label="Evidence",
        role=SOURCE_ROLE_CANDIDATE,
    )
    replacement_source.order = 1

    selected, stats, rows = select_decision_transcripts(
        [raw_source, replacement_source],
        evidence=DecisionEvidenceIndex(),
        coding_qc_genome=_genome_with_internal_stop_and_downstream_orf(),
        policy=MergePolicy(
            decision_min_score=2.0,
            oriongeno_coding_qc=OrionGenoCodingQc(enabled=True, repair_with_evidence=False),
        ),
    )

    raw_row = next(row for row in rows if row["source_key"] == "oriongeno")
    assert selected["oriongeno"] == set()
    assert selected["evidence"] == {"tx_repaired"}
    assert raw_row["reason"] == "oriongeno_coding_qc_replaced"
    assert stats["oriongeno_coding_qc_repaired"] == 0
    assert stats["oriongeno_coding_qc_replaced"] == 1


def test_coding_qc_uses_compatible_pseudogene_classification():
    raw_source = _source_for(_two_exon_transcript())
    pseudogene = _two_exon_transcript("tx_pseudo")
    pseudogene.cds_segments = []
    replacement_source = _source_for(
        pseudogene,
        key="evidence",
        label="Evidence",
        role=SOURCE_ROLE_CANDIDATE,
    )
    replacement_source.order = 1
    replacement_source.annotation.records[1].fields[8] += (
        ";gene_biotype=processed_pseudogene;pseudo=true"
    )

    selected, _stats, rows = select_decision_transcripts(
        [raw_source, replacement_source],
        evidence=DecisionEvidenceIndex(),
        coding_qc_genome=_genome_with_internal_stop_and_downstream_orf(),
        policy=MergePolicy(
            decision_min_score=2.0, oriongeno_coding_qc=OrionGenoCodingQc(enabled=True)
        ),
    )

    raw_row = next(row for row in rows if row["source_key"] == "oriongeno")
    replacement_row = next(row for row in rows if row["source_key"] == "evidence")
    assert selected["oriongeno"] == set()
    assert selected["evidence"] == {"tx_pseudo"}
    assert raw_row["coding_qc_replacement_class"] == "pseudogene"
    assert replacement_row["reason"] == "oriongeno_coding_qc_pseudogene_replacement"


def test_coding_qc_uses_compatible_noncoding_rna_classification():
    raw_source = _source_for(_two_exon_transcript())
    noncoding = _two_exon_transcript("tx_lnc")
    noncoding.cds_segments = []
    replacement_source = _source_for(
        noncoding,
        key="evidence",
        label="Evidence",
        role=SOURCE_ROLE_CANDIDATE,
    )
    replacement_source.order = 1
    replacement_source.annotation.records[1].fields[2] = "lnc_RNA"
    replacement_source.annotation.records[1].fields[8] += ";gene_biotype=lncRNA"

    selected, _stats, rows = select_decision_transcripts(
        [raw_source, replacement_source],
        evidence=DecisionEvidenceIndex(),
        coding_qc_genome=_genome_with_internal_stop_and_downstream_orf(),
        policy=MergePolicy(
            decision_min_score=2.0, oriongeno_coding_qc=OrionGenoCodingQc(enabled=True)
        ),
    )

    raw_row = next(row for row in rows if row["source_key"] == "oriongeno")
    replacement_row = next(row for row in rows if row["source_key"] == "evidence")
    assert selected["oriongeno"] == set()
    assert selected["evidence"] == {"tx_lnc"}
    assert raw_row["coding_qc_replacement_class"] == "noncoding_rna"
    assert replacement_row["reason"] == "oriongeno_coding_qc_noncoding_rna_replacement"


@pytest.mark.parametrize(
    ("feature", "attributes", "annotation_class"),
    [
        ("mRNA", ";gene_biotype=processed_pseudogene;pseudo=true", "pseudogene"),
        ("lnc_RNA", ";gene_biotype=lncRNA", "noncoding_rna"),
    ],
)
def test_declared_non_coding_annotations_are_selected_without_coding_support(
    feature,
    attributes,
    annotation_class,
):
    transcript = _two_exon_transcript("tx_classified")
    transcript.cds_segments = []
    source = _source_for(
        transcript,
        key="evidence",
        label="Evidence",
        role=SOURCE_ROLE_CANDIDATE,
    )
    source.annotation.records[1].fields[2] = feature
    source.annotation.records[1].fields[8] += attributes

    selected, stats, rows = select_decision_transcripts(
        [source], evidence=DecisionEvidenceIndex(), policy=MergePolicy(decision_min_score=2.0)
    )

    assert selected["evidence"] == {"tx_classified"}
    assert rows[0]["annotation_class"] == annotation_class
    assert rows[0]["reason"] == f"declared_{annotation_class}"
    assert stats["declared_annotation_transcripts_selected"] == 1


def test_coding_qc_filters_short_unrepaired_oriongeno_model():
    transcript = _two_exon_transcript()
    transcript.cds_segments = [("chr1", "+", 1, 30)]
    transcript.cds_phase_segments = [("chr1", "+", 1, 30, "0")]
    raw_source = _source_for(transcript)
    chromosome = "ATG" + "AAA" * 8 + "TAA" + "N" * 270

    selected, stats, rows = select_decision_transcripts(
        [raw_source],
        evidence=DecisionEvidenceIndex(),
        coding_qc_genome={"chr1": chromosome},
        policy=MergePolicy(
            decision_min_score=2.0, oriongeno_coding_qc=OrionGenoCodingQc(enabled=True)
        ),
    )

    assert selected["oriongeno"] == set()
    assert rows[0]["reason"] == "oriongeno_coding_qc_unrepaired"
    assert "cds_too_short" in rows[0]["coding_qc_reasons"]
    assert stats["oriongeno_coding_qc_unrepaired"] == 1


def test_low_splice_qc_is_rescued_by_complete_rna_splice_support():
    evidence = DecisionEvidenceIndex(
        rna_introns={("chr1", "+", 101, 199): {"RNA"}},
        splice_qc={"tx1": {"confidence": "low", "selected_score": "2.0"}},
    )

    selected_by_source, rows = _select_one(evidence)

    assert selected_by_source["oriongeno"] == {"tx1"}
    assert rows[0]["rna_splice_support"] is True
    assert rows[0]["rna_splice_support_fraction"] == 1.0
    assert rows[0]["rna_splice_low_rescue"] is True


def test_low_splice_qc_with_only_rna_span_support_is_still_hard_dropped():
    evidence = DecisionEvidenceIndex(
        rna_spans=[("chr1", "+", 1, 300, "RNA")],
        rna_span_index={("chr1", "+"): [(1, 300, "RNA")]},
        splice_qc={"tx1": {"confidence": "low", "selected_score": "2.0"}},
    )

    selected_by_source, rows = _select_one(evidence)

    assert selected_by_source["oriongeno"] == set()
    assert rows[0]["rna_support"] is True
    assert rows[0]["rna_splice_support"] is False
    assert rows[0]["rna_splice_low_rescue"] is False
    assert rows[0]["reason"] == "splice_low_hard_drop"


@pytest.mark.parametrize("confidence", ["training_insufficient", "training_unknown"])
def test_unreliable_pwm_does_not_penalize_or_veto_supported_model(confidence):
    transcript = _two_exon_transcript()
    evidence = DecisionEvidenceIndex(
        protein_cds={tuple(transcript.cds_segments): {"PROTEIN"}},
        splice_qc={"tx1": {"confidence": confidence, "selected_score": "-235.2"}},
    )
    selected, rows = _select_one(evidence)
    assert selected["oriongeno"] == {"tx1"}
    assert rows[0]["splice_score_contribution"] == 0.0
    assert rows[0]["reason"] != "splice_low_hard_drop"


def test_rna_splice_rescue_can_be_disabled():
    evidence = DecisionEvidenceIndex(
        rna_introns={("chr1", "+", 101, 199): {"RNA"}},
        splice_qc={"tx1": {"confidence": "low", "selected_score": "2.0"}},
    )

    selected_by_source, rows = _select_one(
        evidence,
        gating=DecisionGating(rna_splice_rescues_low=False),
    )

    assert selected_by_source["oriongeno"] == set()
    assert rows[0]["rna_splice_support"] is True
    assert rows[0]["rna_splice_low_rescue"] is False
    assert rows[0]["reason"] == "splice_low_hard_drop"


def test_cli_can_disable_rna_splice_rescue():
    parser = build_evidence_merge_parser()

    args = parser.parse_args(
        [
            "--oriongeno",
            "oriongeno.gff",
            "--evidence",
            "evidence.gff",
            "--output",
            "merged.gff",
            "--no-rna-splice-rescues-low",
        ]
    )

    assert args.rna_splice_rescues_low is False


def test_candidate_with_one_fully_supported_intron_is_rejected():
    evidence = DecisionEvidenceIndex(
        rna_introns={("chr1", "+", 101, 199): {"RNA"}},
    )

    selected_by_source, rows = _select_candidate(_two_exon_transcript(), evidence)

    assert selected_by_source["evidence"] == set()
    assert rows[0]["rna_splice_support"] is True
    assert rows[0]["intron_count"] == 1
    assert rows[0]["candidate_strong_structure_support"] is False
    assert rows[0]["reason"] == "candidate_structure_support_below_minimum"


def test_candidate_with_two_fully_supported_introns_is_selected():
    evidence = DecisionEvidenceIndex(
        rna_introns={
            ("chr1", "+", 101, 199): {"RNA"},
            ("chr1", "+", 301, 399): {"RNA"},
        },
    )

    selected_by_source, rows = _select_candidate(_three_exon_transcript(), evidence)

    assert selected_by_source["evidence"] == {"tx1"}
    assert rows[0]["rna_splice_support_fraction"] == 1.0
    assert rows[0]["candidate_rna_structure_support"] is True
    assert rows[0]["candidate_strong_structure_support"] is True


def test_candidate_with_exact_protein_cds_is_selected():
    cds_signature = (
        ("chr1", "+", 1, 100),
        ("chr1", "+", 200, 300),
    )
    evidence = DecisionEvidenceIndex(
        protein_cds={cds_signature: {"PROTEIN"}},
    )

    selected_by_source, rows = _select_candidate(_two_exon_transcript(), evidence)

    assert selected_by_source["evidence"] == {"tx1"}
    assert rows[0]["protein_cds_support"] is True
    assert rows[0]["protein_support"] is True
    assert rows[0]["cds_support_source_count"] == 2
    assert rows[0]["candidate_exact_cds_support"] is True


def test_rna_span_scores_less_than_complete_splice_without_double_counting():
    span_evidence = DecisionEvidenceIndex(
        rna_spans=[("chr1", "+", 1, 300, "RNA")],
        rna_span_index={("chr1", "+"): [(1, 300, "RNA")]},
    )
    complete_splice_evidence = DecisionEvidenceIndex(
        rna_introns={("chr1", "+", 101, 199): {"RNA"}},
    )

    _span_selected, span_rows = _select_one(span_evidence)
    _splice_selected, splice_rows = _select_one(complete_splice_evidence)

    assert span_rows[0]["rna_support_level"] == "span"
    assert span_rows[0]["rna_score_contribution"] == 0.5
    assert splice_rows[0]["rna_support_level"] == "complete_splice"
    assert splice_rows[0]["rna_score_contribution"] == 2.0
    assert splice_rows[0]["intron_support_fraction"] == 1.0
    assert splice_rows[0]["decision_score"] == 2.5


def test_protein_intron_support_scores_less_than_exact_cds_support():
    intron_evidence = DecisionEvidenceIndex(
        protein_introns={("chr1", "+", 101, 199): {"PROTEIN"}},
    )
    cds_signature = (
        ("chr1", "+", 1, 100),
        ("chr1", "+", 200, 300),
    )
    exact_evidence = DecisionEvidenceIndex(
        protein_cds={cds_signature: {"PROTEIN"}},
    )

    _intron_selected, intron_rows = _select_one(intron_evidence)
    _exact_selected, exact_rows = _select_one(exact_evidence)

    assert intron_rows[0]["protein_support_level"] == "partial_intron"
    assert intron_rows[0]["protein_score_contribution"] == 1.0
    assert exact_rows[0]["protein_support_level"] == "exact_cds"
    assert exact_rows[0]["protein_score_contribution"] == 2.0


def test_model_only_high_splice_is_selected_as_medium_confidence():
    evidence = DecisionEvidenceIndex(
        splice_qc={"tx1": {"confidence": "high", "selected_score": "9.0"}},
    )

    selected_by_source, rows = _select_one(evidence)

    assert selected_by_source["oriongeno"] == {"tx1"}
    assert rows[0]["decision_score"] == 2.0
    assert rows[0]["confidence_tier"] == "medium"
    assert rows[0]["rna_support_level"] == "none"
    assert rows[0]["protein_support_level"] == "none"


def test_model_only_medium_splice_is_deferred_but_not_selected():
    evidence = DecisionEvidenceIndex(
        splice_qc={"tx1": {"confidence": "medium", "selected_score": "5.0"}},
    )

    selected_by_source, rows = _select_one(evidence)

    assert selected_by_source["oriongeno"] == set()
    assert rows[0]["selected"] == "false"
    assert rows[0]["action"] == "drop"
    assert rows[0]["reason"] == "model_only_deferred"
    assert rows[0]["confidence_tier"] == "deferred"


def test_candidate_itself_is_not_counted_as_independent_cds_evidence():
    selected_by_source, rows = _select_candidate(
        _two_exon_transcript(),
        DecisionEvidenceIndex(),
    )

    assert selected_by_source["evidence"] == set()
    assert rows[0]["cds_support_source_count"] == 1
    assert rows[0]["evidence_independent_source_count"] == 0
    assert rows[0]["candidate_required_independent_sources"] == 1
    assert rows[0]["candidate_exact_cds_support"] is False
    assert rows[0]["confidence_tier"] == "rejected"


def test_primary_evidence_model_does_not_duplicate_exact_raw_protein_vote():
    transcript = _two_exon_transcript()
    model_source = _source_for(transcript)
    evidence_source = _source_for(
        transcript,
        key="evidence",
        label="Evidence",
        role=SOURCE_ROLE_CANDIDATE,
    )
    cds_signature = (
        ("chr1", "+", 1, 100),
        ("chr1", "+", 200, 300),
    )

    _selected_by_source, _stats, rows = select_decision_transcripts(
        [model_source, evidence_source],
        evidence=DecisionEvidenceIndex(
            protein_cds={cds_signature: {"PROTEIN"}},
        ),
        policy=MergePolicy(decision_min_score=2.0),
    )
    model_row = next(row for row in rows if row["source_key"] == "oriongeno")

    assert model_row["cross_source_cds_support"] is True
    assert model_row["cross_source_exact_cds_score_support"] is False
    assert model_row["evidence_independent_source_count"] == 1
    assert model_row["protein_score_contribution"] == 2.0
    assert model_row["cross_source_score_contribution"] == 0.0


def test_candidate_gate_distinguishes_span_and_intron_support():
    evidence = DecisionEvidenceIndex(
        rna_spans=[("chr1", "+", 1, 300, "RNA")],
        rna_span_index={("chr1", "+"): [(1, 300, "RNA")]},
        protein_introns={("chr1", "+", 101, 199): {"PROTEIN"}},
    )

    selected_by_source, rows = _select_candidate(_two_exon_transcript(), evidence)

    assert selected_by_source["evidence"] == set()
    assert rows[0]["rna_span_support"] is True
    assert rows[0]["rna_intron_support"] is False
    assert rows[0]["protein_support"] is True
    assert rows[0]["protein_cds_support"] is False
    assert rows[0]["protein_intron_support_fraction"] == 1.0


def test_rna_span_is_not_reported_as_intron_support():
    evidence = DecisionEvidenceIndex(
        rna_spans=[("chr1", "+", 1, 300, "RNA")],
        rna_span_index={("chr1", "+"): [(1, 300, "RNA")]},
    )

    _selected_by_source, rows = _select_one(evidence)

    assert rows[0]["rna_span_support"] is True
    assert rows[0]["rna_span_support_sources"] == "RNA"
    assert rows[0]["intron_support_sources"] == ""


def test_candidate_strong_structure_gate_is_always_enforced():
    evidence = DecisionEvidenceIndex(
        rna_introns={("chr1", "+", 101, 199): {"RNA"}},
    )

    selected_by_source, rows = _select_candidate(
        _two_exon_transcript(),
        evidence,
    )

    assert selected_by_source["evidence"] == set()
    assert rows[0]["candidate_strong_structure_support"] is False


def test_cli_rejects_removed_candidate_strong_structure_gate_option():
    parser = build_evidence_merge_parser()

    with pytest.raises(SystemExit):
        parser.parse_args(
            [
                "--oriongeno",
                "oriongeno.gff",
                "--evidence",
                "evidence.gff",
                "--output",
                "merged.gff",
                "--no-candidate-strong-structure-gate",
            ]
        )


def test_rescued_transcript_gets_lightweight_gff_provenance():
    evidence = DecisionEvidenceIndex(
        rna_introns={("chr1", "+", 101, 199): {"RNA"}},
        splice_qc={"tx1": {"confidence": "low", "selected_score": "2.0"}},
    )
    source = _source_for(_two_exon_transcript())
    selected_by_source, _stats, rows = select_decision_transcripts(
        [source], evidence=evidence, policy=MergePolicy(decision_min_score=2.0)
    )
    source.drop_indices = set()

    output = StringIO()
    write_clustered_annotation_records(
        sources=[source],
        output_handle=output,
        provenance_by_transcript=decision_provenance_attributes(rows),
    )

    lines = output.getvalue().splitlines()
    gene_line = next(line for line in lines if "\tgene\t" in line)
    transcript_line = next(line for line in lines if "\tmRNA\t" in line)
    exon_line = next(line for line in lines if "\texon\t" in line)
    assert gene_line.split("\t")[1] == "OrionGeno"
    assert all(line.split("\t")[1] == "OrionGeno" for line in lines if "\tgene\t" not in line)
    assert "gene_biotype=protein_coding" in lines[0]
    assert "gene_biotype=protein_coding" in transcript_line
    assert "transcript_biotype=protein_coding" in transcript_line
    assert selected_by_source["oriongeno"] == {"tx1"}
    assert "rna_splice_low_rescue=true" in transcript_line
    assert "rna_splice_support=true" in transcript_line
    assert "rna_splice_support_fraction=1" in transcript_line
    assert "splice_qc_confidence=low" in transcript_line
    assert "confidence_tier=medium" in transcript_line
    assert "rna_support_level=complete_splice" in transcript_line
    assert "rna_splice_low_rescue" not in exon_line


def test_pseudogene_biotype_is_propagated_to_rebuilt_gene_and_transcript():
    transcript = _two_exon_transcript("tx_pseudo")
    transcript.cds_segments = []
    transcript.record_indices = {1, 2}
    source = _source_for(
        transcript,
        key="evidence",
        label="Evidence",
        role=SOURCE_ROLE_CANDIDATE,
    )
    source.annotation.records[0].fields[8] += ";gene_biotype=processed_pseudogene;pseudo=true"
    source.annotation.records[1].fields[8] += ";gene_biotype=processed_pseudogene;pseudo=true"

    output = StringIO()
    write_clustered_annotation_records(sources=[source], output_handle=output)

    lines = output.getvalue().splitlines()
    gene_line = next(line for line in lines if "\tgene\t" in line)
    transcript_line = next(line for line in lines if "\tmRNA\t" in line)
    assert gene_line.split("\t")[1] == "OrionGeno"
    assert all(line.split("\t")[1] == "Evidence" for line in lines if "\tgene\t" not in line)
    assert "gene_biotype=processed_pseudogene" in gene_line
    assert "pseudo=true" in gene_line
    assert "gene_biotype=processed_pseudogene" in transcript_line
    assert "transcript_biotype=processed_pseudogene" in transcript_line
    assert "pseudo=true" in transcript_line
    assert "evidence_source=Evidence" in transcript_line


def test_decision_summary_exposes_confidence_and_score_components(tmp_path):
    evidence = DecisionEvidenceIndex(
        splice_qc={"tx1": {"confidence": "high", "selected_score": "9.0"}},
    )
    _selected_by_source, rows = _select_one(evidence)
    output = tmp_path / "decision.tsv"

    write_decision_summary(output, rows)

    header = output.read_text(encoding="utf-8").splitlines()[0].split("\t")
    assert header[0] == "source_key"
    assert "oriongeno_version" not in header
    assert "evidence_merge_implementation_sha256" not in header
    assert "confidence_tier" in header
    assert "rna_support_level" in header
    assert "protein_support_level" in header
    assert "evidence_independent_source_count" in header
    assert "model_score_contribution" in header
    assert "cds_phase_signature" in header
    assert "provenance_id" in header
    assert "replaced_by_provenance_id" in header
    assert "rna_exact_chain_evidence_ids" in header


def test_concrete_rna_and_miniprot_records_are_preserved_in_provenance(tmp_path):
    rna_path = tmp_path / "stringtie.gtf"
    rna_path.write_text(
        "\n".join(
            [
                'chr1\tStringTie\texon\t1\t100\t.\t+\t.\tgene_id "rg1"; transcript_id "rna_tx1";',
                'chr1\tStringTie\texon\t200\t300\t.\t+\t.\tgene_id "rg1"; transcript_id "rna_tx1";',
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    protein_path = tmp_path / "miniprot.gff"
    protein_path.write_text(
        "\n".join(
            [
                "chr1\tminiprot\tmRNA\t1\t300\t.\t+\t.\tID=mp_tx1;Parent=mp_gene1",
                "chr1\tminiprot\tCDS\t1\t100\t.\t+\t0\tID=mp_tx1.cds1;Parent=mp_tx1",
                "chr1\tminiprot\tCDS\t200\t300\t.\t+\t0\tID=mp_tx1.cds2;Parent=mp_tx1",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    evidence = build_decision_evidence_index(
        rna_transcripts=[AnnotationInputSpec(path=rna_path, label="RNA")],
        rna_junction_stats=[],
        protein_alignments=[AnnotationInputSpec(path=protein_path, label="MINIPROT")],
        splice_qc_scores=None,
    )
    _selected_by_source, rows = _select_one(evidence)
    row = rows[0]
    relationships = row["_evidence_relationships"]

    assert row["rna_exact_chain_support"] is True
    assert row["rna_exact_chain_evidence_ids"] == "RNA:rna_tx1"
    assert row["protein_exact_cds_evidence_ids"] == "MINIPROT:mp_tx1"
    assert any(
        item["relationship_type"] == "rna_exact_intron_chain"
        and item["evidence_record_id"] == "rna_tx1"
        for item in relationships
    )
    assert any(
        item["relationship_type"] == "protein_exact_cds" and item["evidence_record_id"] == "mp_tx1"
        for item in relationships
    )


def test_same_structure_duplicate_points_to_selected_replacement():
    first = _source_for(_two_exon_transcript("tx1"), key="first", label="FIRST")
    second = _source_for(_two_exon_transcript("tx2"), key="second", label="SECOND")
    first.order = 0
    second.order = 1
    cds_signature = (("chr1", "+", 1, 100), ("chr1", "+", 200, 300))

    _selected, _stats, rows = select_decision_transcripts(
        [first, second],
        evidence=DecisionEvidenceIndex(protein_cds={cds_signature: {"PROTEIN"}}),
        policy=MergePolicy(decision_min_score=2.0),
    )
    selected_row = next(row for row in rows if row["selected"] == "true")
    dropped_row = next(row for row in rows if row["selected"] == "false")

    assert dropped_row["reason"] == "lower_same_cds_same_exon_intron_score"
    assert dropped_row["replaced_by_provenance_id"] == selected_row["provenance_id"]
    assert dropped_row["replaced_by_transcript_id"] == selected_row["transcript_id"]


def test_exact_cds_hybrid_uses_oriongeno_for_coding_and_evidence_for_structure(
    tmp_path, learned_merge,
):
    oriongeno_path = tmp_path / "oriongeno.gff"
    evidence_path = tmp_path / "evidence.gff"
    genome_path = tmp_path / "genome.fa"
    output_path = tmp_path / "merged.gff"
    decision_path = tmp_path / "decision.tsv"
    coding_sequence = "ATG" + "AAA" * 19 + "TAA"
    genome_path.write_text(
        f">chr1\n{'N' * 9}{coding_sequence}{'N' * 18}\n",
        encoding="utf-8",
    )
    oriongeno_path.write_text(
        "\n".join(
            [
                "chr1\tOrionGeno\tgene\t10\t72\t.\t+\t.\tID=og1",
                "chr1\tOrionGeno\tmRNA\t10\t72\t.\t+\t.\tID=ot1;Parent=og1",
                "chr1\tOrionGeno\texon\t10\t72\t.\t+\t.\tID=ot1.exon1;Parent=ot1",
                "chr1\tOrionGeno\tstart_codon\t10\t12\t.\t+\t0\tParent=ot1",
                "chr1\tOrionGeno\tCDS\t10\t72\t.\t+\t0\tID=ot1.cds1;Parent=ot1",
                "chr1\tOrionGeno\tstop_codon\t70\t72\t.\t+\t0\tParent=ot1",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    evidence_path.write_text(
        "\n".join(
            [
                "chr1\tEvidence\tgene\t1\t90\t.\t+\t.\tID=eg1",
                "chr1\tEvidence\tmRNA\t1\t90\t.\t+\t.\tID=et1;Parent=eg1",
                "chr1\tEvidence\texon\t1\t90\t.\t+\t.\tID=et1.exon1;Parent=et1",
                "chr1\tEvidence\tfive_prime_UTR\t1\t9\t.\t+\t.\tParent=et1",
                "chr1\tEvidence\tstart_codon\t10\t12\t.\t+\t0\tParent=et1",
                "chr1\tEvidence\tCDS\t10\t72\t.\t+\t0\tID=et1.cds1;Parent=et1",
                "chr1\tEvidence\tstop_codon\t70\t72\t.\t+\t0\tParent=et1",
                "chr1\tEvidence\tthree_prime_UTR\t73\t90\t.\t+\t.\tParent=et1",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    summary = learned_merge(
        MergeRequest(
            MergeInputs(
                oriongeno_path=oriongeno_path,
                evidence_path=evidence_path,
                coding_qc_genome_path=genome_path,
            ),
            MergeOutputs(output_path=output_path, decision_summary_path=decision_path),
            MergePolicy(
                decision_min_score=0.0,
                oriongeno_coding_qc=OrionGenoCodingQc(
                    enabled=True,
                    repair_with_evidence=False,
                ),
            ),
        )
    )

    feature_lines = [
        line.split("\t")
        for line in output_path.read_text(encoding="utf-8").splitlines()
        if line and not line.startswith("#")
    ]
    gene = next(fields for fields in feature_lines if fields[2] == "gene")
    transcript = next(fields for fields in feature_lines if fields[2] == "mRNA")
    assert gene[1] == "OrionGeno"
    assert transcript[1] == "Evidence"
    assert "ID=EVIDENCE_et1" in transcript[8]
    assert "origin_source" not in transcript[8]
    transcript[8] = archived_attributes(output_path, "EVIDENCE_et1")
    assert "origin_source=Evidence" in transcript[8]
    assert "evidence_source=Evidence" in transcript[8]
    assert "agreement_type=exact_cds" in transcript[8]
    assert "contributing_sources=OrionGeno,Evidence" in transcript[8]
    assert "cds_source=OrionGeno" in transcript[8]
    assert "utr_source=Evidence" in transcript[8]
    assert "oriongeno_transcript_id=ot1" in transcript[8]
    assert "evidence_transcript_id=et1" in transcript[8]
    assert {
        fields[1] for fields in feature_lines if fields[2] in {"CDS", "start_codon", "stop_codon"}
    } == {"OrionGeno"}
    assert {
        fields[1]
        for fields in feature_lines
        if fields[2] in {"exon", "five_prime_UTR", "three_prime_UTR"}
    } == {"Evidence"}
    assert summary["integration"]["exact_cds_hybrid_attributions"] == 1

    with decision_path.open(encoding="utf-8", newline="") as handle:
        decision_rows = list(csv.DictReader(handle, delimiter="\t"))
    selected = next(row for row in decision_rows if row["selected"] == "true")
    assert selected["source_label"] == "Evidence"
    assert selected["reason"] == "exact_cds_oriongeno_cds_evidence_utr_hybrid"
    assert selected["attribution_mode"] == "oriongeno_cds_evidence_utr"


def test_exact_cds_hybrid_requires_matching_cds_phase():
    oriongeno_transcript = _two_exon_transcript("ot1")
    oriongeno_transcript.cds_phase_segments = [
        ("chr1", "+", 1, 100, "0"),
        ("chr1", "+", 200, 300, "2"),
    ]
    evidence_transcript = _two_exon_transcript("et1")
    evidence_transcript.cds_phase_segments = [
        ("chr1", "+", 1, 100, "0"),
        ("chr1", "+", 200, 300, "1"),
    ]
    evidence_transcript.transcript_span = ("chr1", "+", 1, 320)
    evidence_transcript.has_explicit_utr = True
    oriongeno = _source_for(oriongeno_transcript)
    evidence = _source_for(
        evidence_transcript,
        key="evidence",
        label="Evidence",
        role=SOURCE_ROLE_CANDIDATE,
    )
    evidence.order = 1

    _selected, stats, rows = select_decision_transcripts(
        [oriongeno, evidence],
        evidence=DecisionEvidenceIndex(),
        coding_qc_genome={"chr1": "N" * 500},
        policy=MergePolicy(
            decision_min_score=0.0,
            candidate_min_support_sources=1,
            oriongeno_coding_qc=OrionGenoCodingQc(
                enabled=True,
                require_start_codon=False,
                require_stop_codon=False,
                repair_with_evidence=False,
            ),
        ),
    )

    assert stats["exact_cds_hybrid_attributions"] == 0
    assert all(not row.get("attribution_mode") for row in rows)


def test_merge_emits_traceable_gff_provenance_and_hashed_manifest(tmp_path):
    oriongeno_path = tmp_path / "oriongeno.gff"
    evidence_path = tmp_path / "evidence.gff"
    oriongeno_path.write_text(
        "\n".join(
            [
                "chr1\tOrionGeno\tmRNA\t1\t300\t.\t+\t.\tID=tx1;Parent=g1",
                "chr1\tOrionGeno\tCDS\t1\t100\t.\t+\t0\tID=tx1.cds1;Parent=tx1",
                "chr1\tOrionGeno\tCDS\t200\t300\t.\t+\t0\tID=tx1.cds2;Parent=tx1",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    evidence_path.write_text(
        "chr1\tEvidence\tmRNA\t500\t600\t.\t+\t.\tID=ev1;Parent=eg1\n"
        "chr1\tEvidence\tCDS\t500\t600\t.\t+\t0\tID=ev1.cds1;Parent=ev1\n",
        encoding="utf-8",
    )
    output_path = tmp_path / "merged.gff"
    summary_path = tmp_path / "summary.json"

    summary = merge_annotation_files(
        MergeRequest(
            MergeInputs(oriongeno_path=oriongeno_path, evidence_path=evidence_path),
            MergeOutputs(output_path=output_path, summary_path=summary_path),
            MergePolicy(decision_min_score=0.0),
        )
    )

    transcript_line = next(
        line for line in output_path.read_text(encoding="utf-8").splitlines() if "\tmRNA\t" in line
    )
    assert "provenance_id=PRV_" in transcript_line
    assert "selection_reason" not in transcript_line
    transcript_line = archived_attributes(output_path, "OrionGeno_tx1")
    assert "origin_source=OrionGeno" in transcript_line
    assert "origin_transcript_id=tx1" in transcript_line
    assert "selection_reason=original_source_retained" in transcript_line

    provenance_path = tmp_path / "merged.gff.provenance.tsv"
    with provenance_path.open(encoding="utf-8", newline="") as handle:
        provenance_rows = list(csv.DictReader(handle, delimiter="\t"))
    assert "provenance_schema_version" not in provenance_rows[0]
    origin = next(row for row in provenance_rows if row["relationship_type"] == "origin")
    assert origin["provenance_id"] in transcript_line
    assert origin["final_transcript_id"] == "OrionGeno_tx1"

    manifest_path = tmp_path / "merged.gff.run_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert "run_manifest_schema_version" not in manifest
    assert "artifact_schema_versions" not in summary
    expected_sha = hashlib.sha256(oriongeno_path.read_bytes()).hexdigest()
    manifest_oriongeno = next(item for item in manifest["inputs"] if item["label"] == "OrionGeno")
    assert manifest_oriongeno["sha256"] == expected_sha
    assert summary["provenance_tsv"] == str(provenance_path)
    assert summary["run_manifest"] == str(manifest_path)


def test_Original_replacement_is_traceable(tmp_path):
    oriongeno_path = tmp_path / "oriongeno.gff"
    evidence_path = tmp_path / "evidence.gff"
    oriongeno_path.write_text(
        "chr1\tOrionGeno\tmRNA\t10\t100\t.\t+\t.\tID=tx1;Parent=g1\n"
        "chr1\tOrionGeno\tCDS\t20\t90\t.\t+\t0\tID=tx1.cds1;Parent=tx1\n",
        encoding="utf-8",
    )
    evidence_path.write_text(
        "chr1\tEvidence\tmRNA\t1\t110\t.\t+\t.\tID=ev1;Parent=eg1\n"
        "chr1\tEvidence\tCDS\t20\t90\t.\t+\t0\tID=ev1.cds1;Parent=ev1\n",
        encoding="utf-8",
    )
    output_path = tmp_path / "merged.gff"

    summary = merge_annotation_files(
        MergeRequest(
            MergeInputs(oriongeno_path=oriongeno_path, evidence_path=evidence_path),
            MergeOutputs(output_path=output_path),
            MergePolicy(mode="Original"),
        )
    )

    output_text = output_path.read_text(encoding="utf-8")
    assert "ID=OrionGeno_tx1" not in output_text
    assert "ID=EVIDENCE_ev1" in output_text
    assert "selection_reason" not in output_text
    assert "selection_reason=original_same_cds_utr_replacement" in archived_attributes(output_path, "EVIDENCE_ev1")
    assert summary["merge_mode"] == "Original"
    provenance_text = (tmp_path / "merged.gff.provenance.tsv").read_text(encoding="utf-8")
    assert "replaces_same_cds_utr" in provenance_text
    assert "\ttx1\t" in provenance_text


def test_annotation_reader_preserves_cds_phase_signature(tmp_path):
    annotation_path = tmp_path / "phase.gtf"
    annotation_path.write_text(
        "\n".join(
            [
                'chr1\ttest\tCDS\t10\t60\t.\t+\t0\tgene_id "g1"; transcript_id "tx1";',
                'chr1\ttest\tCDS\t101\t151\t.\t+\t2\tgene_id "g1"; transcript_id "tx1";',
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    transcript = read_annotation(annotation_path).transcripts["tx1"]
    signature = transcript_phase_signature(transcript)

    assert phase_signature_text(signature) == "chr1:+:10-60:0|chr1:+:101-151:2"


def test_read_level_junction_stats_are_audit_features_not_rule_votes():
    observation = JunctionReadObservation(
        sample_label="RNA:tissue1",
        library_type="short",
        alignment_count=10,
        unique_mapping_alignment_count=8,
        high_mapq_alignment_count=7,
        mapq_sum=500,
        min_anchor_bp=8,
        max_anchor_bp=20,
        anchor_sum_bp=120,
        plus_strand_alignment_count=9,
        minus_strand_alignment_count=1,
        unknown_strand_alignment_count=0,
    )
    evidence = DecisionEvidenceIndex(
        rna_junction_stats={
            ("chr1", 101, 199): [observation],
        },
        rna_junction_stats_available=True,
    )

    selected_by_source, rows = _select_one(evidence)
    row = rows[0]

    assert selected_by_source["oriongeno"] == set()
    assert row["rna_splice_support"] is False
    assert row["rna_junction_alignment_count_min"] == 10
    assert row["rna_junction_unique_alignment_count_min"] == 8
    assert row["rna_junction_high_mapq_fraction"] == 0.7
    assert row["rna_junction_mean_mapq"] == 50.0
    assert row["rna_junction_min_anchor_bp"] == 8
    assert row["rna_junction_sample_breadth_min"] == 1
    assert row["rna_junction_strand_consistency"] == 0.9


@pytest.mark.parametrize("sequence,retained", [("ATGAAAAAATAA", True), ("ATGTAACCCTAA", False)])
def test_learned_single_exon_selection_still_requires_coding_integrity(tmp_path, learned_merge, sequence, retained):
    raw = tmp_path / "raw.gff"
    raw.write_text(
        "c\tOrionGeno\tmRNA\t1\t12\t.\t+\t.\tID=t;Parent=g\n"
        "c\tOrionGeno\texon\t1\t12\t.\t+\t.\tParent=t\n"
        "c\tOrionGeno\tCDS\t1\t12\t.\t+\t0\tParent=t\n"
    )
    empty = tmp_path / "empty.gff"
    empty.write_text("##gff-version 3\n")
    genome = tmp_path / "genome.fa"
    genome.write_text(">c\n" + sequence + "\n")
    output = tmp_path / "merged.gff"
    decisions = tmp_path / "decisions.tsv"
    learned_merge(
        MergeRequest(
            MergeInputs(oriongeno_path=raw, evidence_path=empty, coding_qc_genome_path=genome),
            MergeOutputs(output_path=output, decision_summary_path=decisions),
            MergePolicy(
                decision_min_score=100,
                oriongeno_coding_qc=OrionGenoCodingQc(
                    enabled=True, min_cds_nt=3, repair_with_evidence=False
                ),
            ),
        )
    )
    row = next(csv.DictReader(decisions.open(), delimiter="\t"))
    assert (row["selected"] == "true") is retained
    if retained:
        assert float(row["decision_score"]) < 100
        assert row["coding_qc_status"] == "pass"
