import csv

import pytest

from oriongeno.evidence_tools.sequence_utils import reverse_complement
from oriongeno.merge import AnnotationInputSpec, OrionGenoCodingQc
from oriongeno.merge.annotation import read_annotation
from oriongeno.merge.config import MergePolicy
from oriongeno.merge.request import MergeInputs, MergeOutputs, MergeRequest


def model(tid, exons, cds=(), strand="+", tpm=1):
    lines = [
        f"c\tRNA\tmRNA\t{min(a for a, b in exons)}\t{max(b for a, b in exons)}\t.\t{strand}\t.\tID={tid};TPM={tpm}"
    ]
    lines += [f"c\tRNA\texon\t{a}\t{b}\t.\t{strand}\t.\tParent={tid}" for a, b in exons]
    lines += [f"c\tRNA\tCDS\t{a}\t{b}\t.\t{strand}\t{phase}\tParent={tid}" for a, b, phase in cds]
    return "\n".join(lines) + "\n"


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize(
    "exons,changed",
    [
        ([(1, 5), (8, 15), (25, 35), (40, 45)], True),
        ([(11, 15), (25, 35)], False),
        ([(8, 15), (25, 29)], False),
        ([(8, 12), (14, 15), (25, 35)], False),
        ([(8, 35)], False),
    ],
)
def test_rna_utr_changes_only_compatible_selected_models(
    tmp_path, learned_merge, strand, exons, changed
):
    raw = tmp_path / "raw.gff"
    raw.write_text(model("t", [(10, 15), (25, 30)], [(10, 15, "0"), (25, 30, "0")], strand))
    genome = tmp_path / "genome.fa"
    coding = "ATGAAAAAATAA"
    if strand == "-":
        coding = reverse_complement(coding)
    genome.write_text(">c\n" + "N" * 9 + coding[:6] + "N" * 9 + coding[6:] + "N" * 15 + "\n")
    rna = tmp_path / "rna.gff"
    rna.write_text(model("r", exons, strand=strand))
    empty = tmp_path / "empty.gff"
    empty.write_text("##gff-version 3\n")
    out = tmp_path / "out.gff"
    decisions = tmp_path / "decision.tsv"
    summary = learned_merge(
        MergeRequest(
            MergeInputs(
                oriongeno_path=raw,
                evidence_path=empty,
                coding_qc_genome_path=genome,
                rna_transcripts=[AnnotationInputSpec(str(rna), "RNA")],
            ),
            MergeOutputs(output_path=out, decision_summary_path=decisions),
            MergePolicy(decision_min_score=0, oriongeno_coding_qc=OrionGenoCodingQc(
                enabled=True, min_cds_nt=3, repair_with_evidence=False)),
        )
    )
    result = list(read_annotation(out).transcripts.values())[0]
    original = list(read_annotation(raw).transcripts.values())[0]
    assert result.cds_phase_segments == original.cds_phase_segments
    assert sorted((a, b) for _, _, a, b in result.exon_segments) == (
        exons if changed else [(10, 15), (25, 30)]
    )
    assert summary["integration"]["rna_utr_updated_transcripts"] == int(changed)
    with decisions.open() as handle:
        row = next(csv.DictReader(handle, delimiter="\t"))
    assert row["learned_eligible"] == "true"
    if changed:
        assert row["rna_utr_transcript_id"] == "r"
        parsed = read_annotation(out)
        utr = [
            r.fields for r in parsed.records if r.fields[2] in {"five_prime_UTR", "three_prime_UTR"}
        ]
        assert {f[1] for f in utr} == {"Evidence"}
        assert row["utr_source"] == "Evidence"
        assert row["rna_utr_source"] == "RNA"
        assert {r.fields[1] for r in parsed.records if r.fields[2] == "gene"} == {"Evidence,OrionGeno"}
        assert {r.fields[1] for r in parsed.records if r.fields[2] == "mRNA"} == {"Evidence,OrionGeno"}
        assert {r.fields[1] for r in parsed.records if r.fields[2] in {"exon", "CDS"}} == {"OrionGeno"}
        left = [f for f in utr if int(f[4]) < 10]
        assert all(f[2] == ("five_prime_UTR" if strand == "+" else "three_prime_UTR") for f in left)
        assert result.transcript_span[2:] == (1, 45)


@pytest.mark.parametrize("donor,expected", [
    (None, "OrionGeno"),
    ((10, 21), "OrionGeno"),
    ((1, 30), "Evidence"),
])
def test_existing_utrs_prefer_matching_rna_and_survive_cds_only_donors(
    tmp_path, learned_merge, donor, expected,
):
    raw = tmp_path / "raw.gff"
    raw.write_text(
        model("t", [(1, 30)], [(10, 21, "0")])
        + "c\tO\tfive_prime_UTR\t1\t9\t.\t+\t.\tParent=t\n"
        + "c\tO\tthree_prime_UTR\t22\t30\t.\t+\t.\tParent=t\n"
    )
    genome = tmp_path / "genome.fa"
    genome.write_text(">c\n" + "N" * 9 + "ATGAAAAAATAA" + "N" * 9 + "\n")
    empty = tmp_path / "empty.gff"
    empty.write_text("##gff-version 3\n")
    rna = tmp_path / "rna.gff"
    rna.write_text(model("r", [donor]) if donor else "##gff-version 3\n")
    out = tmp_path / "out.gff"
    learned_merge(MergeRequest(
        MergeInputs(raw, empty, coding_qc_genome_path=genome,
                    rna_transcripts=[AnnotationInputSpec(rna, "RNA")]),
        MergeOutputs(out),
        MergePolicy(decision_min_score=0, oriongeno_coding_qc=OrionGenoCodingQc(
            enabled=True, min_cds_nt=3, repair_with_evidence=False)),
    ))
    fields = [record.fields for record in read_annotation(out).records]
    assert [(f[1], f[3], f[4]) for f in fields if f[2].endswith("UTR")] == [
        (expected, "1", "9"), (expected, "22", "30"),
    ]
    label = "Evidence,OrionGeno" if expected == "Evidence" else "OrionGeno"
    assert [f[1] for f in fields if f[2] in {"gene", "mRNA"}] == [label, label]
    with open(f"{out}.decision.tsv", encoding="utf-8", newline="") as handle:
        decision = next(csv.DictReader(handle, delimiter="\t"))
    assert decision["rna_utr_transcript_id"] == ("r" if expected == "Evidence" else "")
    assert decision["rna_utr_updated"] != "true"


def test_single_exon_uses_one_abundant_rna_and_does_not_promote_rejected(tmp_path, learned_merge):
    raw = tmp_path / "raw.gff"
    raw.write_text(model("t", [(10, 21)], [(10, 21, "0")]))
    genome = tmp_path / "genome.fa"
    genome.write_text(">c\n" + "N" * 9 + "ATGAAAAAATAA" + "N" * 19 + "\n")
    rna = tmp_path / "rna.gff"
    rna.write_text(
        model("low", [(1, 25)], tpm=1)
        + model("high", [(5, 30)], tpm=10)
        + model("antisense", [(1, 40)], strand="-", tpm=100)
    )
    empty = tmp_path / "empty.gff"
    empty.write_text("##gff-version 3\n")
    for probability in [0.8, 0.2]:
        out = tmp_path / f"out{probability}.gff"
        summary = learned_merge(
            MergeRequest(
                MergeInputs(
                    oriongeno_path=raw,
                    evidence_path=empty,
                    coding_qc_genome_path=genome,
                    rna_transcripts=[AnnotationInputSpec(str(rna), "RNA")],
                ),
                MergeOutputs(output_path=out),
                MergePolicy(decision_min_score=0, oriongeno_coding_qc=OrionGenoCodingQc(
                    enabled=True, min_cds_nt=3, repair_with_evidence=False)),
            ),
            probability=probability,
        )
        ts = list(read_annotation(out).transcripts.values())
        with open(str(out) + ".decision.tsv") as handle:
            row = next(csv.DictReader(handle, delimiter="\t"))
        assert row["learned_eligible"] == "true"
        if probability >= 0.5:
            assert ts[0].exon_segments == [("c", "+", 5, 30)]
            assert "rna_utr_transcript_id" not in out.read_text()
            assert row["rna_utr_transcript_id"] == "high"
        else:
            assert not ts
            assert summary["integration"]["rna_utr_updated_transcripts"] == 0
