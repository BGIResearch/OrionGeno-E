import csv
from pathlib import Path

import pytest

from oriongeno.merge import AnnotationInputSpec, MergeInputs, MergeOutputs, StructureRuleRequest
from oriongeno.structure_rule_merge import merge, raw_admission


def admit(**overrides):
    args = dict(
        coding_ok=True,
        exact_cds=False,
        rna_chain=False,
    )
    args.update(overrides)
    return raw_admission(**args)


def test_coding_valid_model_is_not_retained_without_external_support():
    assert admit() == (False, "candidate_without_strong_support")
    assert admit(coding_ok=False) == (False, "coding_qc_failed")


def test_independent_structure_requires_coding_integrity():
    assert admit(exact_cds=True)[0]
    assert admit(rna_chain=True)[0]
    assert admit(exact_cds=True, coding_ok=False) == (False, "coding_qc_failed")


@pytest.mark.parametrize("rna_present", [False, True])
def test_end_to_end_candidate_preserved_or_admitted_without_arbitration(tmp_path, rna_present):
    raw = tmp_path / "raw.gff"
    raw.write_text(
        "c\tOrionGeno\tmRNA\t1\t12\t.\t+\t.\tID=t\n"
        + "c\tOrionGeno\texon\t1\t12\t.\t+\t.\tParent=t\n"
        + "c\tOrionGeno\tCDS\t1\t12\t.\t+\t0\tParent=t\n"
    )
    genome = tmp_path / "g.fa"
    genome.write_text(">c\nATGAAAAAATAA\n")
    empty = tmp_path / "empty.gff"
    empty.write_text("##gff-version 3\n")
    rna = tmp_path / "rna.gff"
    rna.write_text(raw.read_text() if rna_present else "##gff-version 3\n")
    out = tmp_path / "out.gff"
    args = StructureRuleRequest(
        MergeInputs(
            oriongeno_path=str(raw),
            evidence_path=str(empty),
            coding_qc_genome_path=str(genome),
            rna_transcripts=[AnnotationInputSpec(str(rna), "RNA")],
            protein_alignments=[AnnotationInputSpec(str(empty), "PROTEIN")],
        ),
        MergeOutputs(str(out)),
        min_cds_nt=3,
    )
    merge(args)
    row = next(csv.DictReader(open(str(out) + ".decision.tsv"), delimiter="\t"))
    assert row["selected"] == "False"
    assert row["candidate"] == "True"
    assert "\tmRNA\t" not in out.read_text()
    assert "\tmRNA\t" in Path(str(out) + ".candidates.gff3").read_text()
    assert Path(str(out) + ".manifest.json").exists()
    import json

    manifest = json.loads(Path(str(out) + ".manifest.json").read_text())
    assert "neural_splice" not in manifest["parameters"]
    assert len(manifest["inputs"]) == 5
    with pytest.raises(FileExistsError):
        merge(args)


@pytest.mark.parametrize("extra_utr", [False, True])
def test_coding_chain_support_is_separate_from_utr_chain(tmp_path, extra_utr):
    raw = tmp_path / "raw.gff"
    raw.write_text(
        "c\tOG\tmRNA\t1\t30\t.\t+\t.\tID=t\n"
        "c\tOG\texon\t1\t6\t.\t+\t.\tParent=t\n"
        "c\tOG\texon\t10\t21\t.\t+\t.\tParent=t\n"
        "c\tOG\texon\t25\t30\t.\t+\t.\tParent=t\n"
        "c\tOG\tCDS\t10\t21\t.\t+\t0\tParent=t\n"
        "c\tOG\tCDS\t25\t30\t.\t+\t0\tParent=t\n"
    )
    rna = tmp_path / "rna.gff"
    rna.write_text(
        "c\tRNA\tmRNA\t10\t30\t.\t+\t.\tID=r\n"
        "c\tRNA\texon\t10\t21\t.\t+\t.\tParent=r\n"
        "c\tRNA\texon\t25\t30\t.\t+\t.\tParent=r\n"
    )
    if extra_utr:
        with rna.open("a") as handle:
            handle.write("c\tRNA\texon\t1\t6\t.\t+\t.\tParent=r\n")
    genome = tmp_path / "g.fa"
    genome.write_text(">c\n" + "C" * 9 + "ATG" + "AAA" * 3 + "CCC" + "AAATAA" + "\n")
    empty = tmp_path / "empty.gff"
    empty.write_text("##gff-version 3\n")
    out = tmp_path / "out.gff"
    args = StructureRuleRequest(
        MergeInputs(
            oriongeno_path=str(raw),
            evidence_path=str(empty),
            coding_qc_genome_path=str(genome),
            rna_transcripts=[AnnotationInputSpec(str(rna), "RNA")],
            protein_alignments=[AnnotationInputSpec(str(empty), "PROTEIN")],
        ),
        MergeOutputs(str(out)),
        min_cds_nt=3,
    )
    merge(args)
    row = next(csv.DictReader(open(str(out) + ".decision.tsv"), delimiter="\t"))
    assert row["selected"] == "True"
    assert row["reason"] == "rna_cds_compatible_chain"


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize(
    "exons,expected",
    [
        ([(1, 5), (8, 15), (25, 35), (40, 45)], True),
        ([(10, 15), (25, 30)], True),
        ([(11, 15), (25, 30)], False),
        ([(10, 15), (25, 29)], False),
        ([(10, 12), (14, 15), (25, 30)], False),
        ([(10, 30)], False),
        ([(10, 15), (24, 30)], False),
    ],
)
def test_rna_cds_coverage_and_utr_introns(tmp_path, strand, exons, expected):
    from oriongeno.merge.annotation import read_annotation
    from oriongeno.structure_rule_merge import _rna_cds_index, _rna_cds_witnesses

    path = tmp_path / "rna.gff"
    path.write_text(
        f"c\tRNA\tmRNA\t1\t45\t.\t{strand}\t.\tID=r\n"
        + "".join(f"c\tRNA\texon\t{a}\t{b}\t.\t{strand}\t.\tParent=r\n" for a, b in exons)
    )
    index = _rna_cds_index(read_annotation(path))
    cds = [("c", strand, 10, 15), ("c", strand, 25, 30)]
    assert bool(_rna_cds_witnesses(cds, index)) is expected
    assert not _rna_cds_witnesses(
        [("c", "-" if strand == "+" else "+", a, b) for _, _, a, b in cds], index
    )


def test_junctions_from_different_rnas_do_not_form_one_witness():
    from oriongeno.structure_rule_merge import _rna_cds_witnesses

    cds = [("c", "+", 10, 15), ("c", "+", 25, 30), ("c", "+", 40, 45)]
    index = ({}, {("c", "+", 16, 24): {"r1"}, ("c", "+", 31, 39): {"r2"}})
    assert _rna_cds_witnesses(cds, index) == []
