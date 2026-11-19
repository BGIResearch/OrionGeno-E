"""Contracts shared by programmatic, command-line, and workflow merge callers."""

from dataclasses import asdict

import pytest

from oriongeno.merge import DecisionGating, OrionGenoCodingQc, merge_annotation_files, provenance
from oriongeno.merge.cli import build_evidence_merge_parser, run_evidence_merge
from oriongeno.merge.config import (
    CODING_QC_DEFAULTS,
    DECISION_OPTION_NAMES,
    MERGE_DEFAULTS,
    MergePolicy,
    coding_qc_from_namespace,
    decision_gating_from_namespace,
    resolve_coding_qc_config,
    resolve_merge_config,
)
from oriongeno.merge.request import MergeInputs, MergeOutputs, MergeRequest
from workflow.lib.workflow_config import build_config_report


def parse_policy(*options):
    return build_evidence_merge_parser().parse_args(
        [
            "--oriongeno",
            "prediction.gff",
            "--evidence",
            "evidence.gff",
            "--output",
            "merged.gff",
            *options,
        ]
    )


def test_policy_defaults_agree_between_cli_workflow_and_python():
    args = parse_policy()
    workflow = resolve_merge_config({})
    report = build_config_report({})
    assert decision_gating_from_namespace(args) == DecisionGating()
    assert coding_qc_from_namespace(args) == OrionGenoCodingQc()
    for field, value in asdict(DecisionGating()).items():
        option = DECISION_OPTION_NAMES[field]
        assert getattr(args, option) == workflow[option] == value
        if option in report["evidence_merge"]:
            assert report["evidence_merge"][option] == value
    assert args.decision_min_score == workflow["decision_min_score"]
    assert args.candidate_min_support_sources == workflow["candidate_min_support_sources"]
    assert resolve_coding_qc_config({}) == asdict(OrionGenoCodingQc())
    assert report["oriongeno_model_qc"] == asdict(OrionGenoCodingQc())


def test_false_zero_and_custom_policy_overrides_reach_the_merge_engine():
    args = parse_policy(
        "--trusted-prior",
        "0",
        "--rna-full-splice-bonus",
        "3.25",
        "--no-splice-hard-drop-low",
        "--no-rna-splice-rescues-low",
        "--candidate-rna-min-introns",
        "4",
        "--oriongeno-coding-qc",
        "--coding-qc-min-cds-nt",
        "9",
        "--no-coding-qc-require-start-codon",
        "--no-coding-qc-repair-with-evidence",
        "--coding-qc-replacement-min-overlap",
        "0.6",
    )
    assert decision_gating_from_namespace(args) == DecisionGating(
        trusted_prior=0,
        rna_full_splice_bonus=3.25,
        hard_drop_low=False,
        rna_splice_rescues_low=False,
        candidate_rna_min_introns=4,
    )
    assert coding_qc_from_namespace(args) == OrionGenoCodingQc(
        enabled=True,
        min_cds_nt=9,
        require_start_codon=False,
        repair_with_evidence=False,
        replacement_min_overlap=0.6,
    )


def test_workflow_resolution_preserves_explicit_empty_values_and_does_not_mutate_input():
    configured = {
        "decision_min_score": "",
        "trusted_prior": 0,
        "splice_hard_drop_low": False,
        "rna_transcripts": ["RNA=relative path/rna.gtf"],
    }
    resolved = resolve_merge_config(configured)
    assert resolved["decision_min_score"] == ""
    assert resolved["trusted_prior"] == 0
    assert resolved["splice_hard_drop_low"] is False
    assert resolved["rna_transcripts"] == ["RNA=relative path/rna.gtf"]
    assert "rna_span_bonus" not in configured
    assert MERGE_DEFAULTS["trusted_prior"] == 0.5
    assert resolve_coding_qc_config({"enabled": False, "min_cds_nt": 3})["min_cds_nt"] == 3
    assert CODING_QC_DEFAULTS["min_cds_nt"] == 61


def test_public_merge_entrypoint_preserves_evidence_utr_and_cds_coordinates(tmp_path):
    prediction = tmp_path / "prediction.gff"
    evidence = tmp_path / "evidence.gff"
    for path, prefix, start, end in [(prediction, "p", 10, 150), (evidence, "e", 1, 180)]:
        path.write_text(
            "##gff-version 3\n"
            f"chr1\tTest\tgene\t{start}\t{end}\t.\t+\t.\tID={prefix}g\n"
            f"chr1\tTest\tmRNA\t{start}\t{end}\t.\t+\t.\tID={prefix}t;Parent={prefix}g\n"
            f"chr1\tTest\texon\t{start}\t{end}\t.\t+\t.\tParent={prefix}t\n"
            f"chr1\tTest\tCDS\t10\t150\t.\t+\t0\tParent={prefix}t\n"
        )
    output = tmp_path / "merged.gff"
    result = merge_annotation_files(
        MergeRequest(
            MergeInputs(oriongeno_path=prediction, evidence_path=evidence),
            MergeOutputs(output_path=output),
            MergePolicy(mode="Original"),
        )
    )
    assert isinstance(result, dict)
    rows = [
        line.split("\t") for line in output.read_text().splitlines() if not line.startswith("#")
    ]
    transcripts = [row for row in rows if row[2] == "mRNA"]
    assert len(transcripts) == 1
    assert transcripts[0][3:5] == ["1", "180"]
    assert [row[3:5] for row in rows if row[2] == "CDS"] == [["10", "150"]]
    assert output.with_name("merged.gff.provenance.tsv").exists()
    assert output.with_name("merged.gff.run_manifest.json").exists()


@pytest.mark.parametrize(("with_genome", "seqid", "end", "error"), [
    (False, "Chr1", 12, "no shared sequence names"),
    (True, "Chr1", 12, "absent from the genome FASTA"),
    (True, "chr1", 13, "Coordinates 1-13 are outside"),
    (True, "chr2", 12, None),
])
def test_original_merge_checks_reference_coordinates(tmp_path, with_genome, seqid, end, error):
    genome = tmp_path / "assembly.fa"
    genome.write_text(f">chr1\n{'A' * 12}\n>chr2\n{'A' * 12}\n")
    prediction = tmp_path / "prediction.gff"
    prediction.write_text("chr1\tTest\tmRNA\t1\t12\t.\t+\t.\tID=p1\n")
    evidence = tmp_path / "evidence.gff"
    evidence.write_text(f"{seqid}\tTest\tmRNA\t1\t{end}\t.\t+\t.\tID=e1\n")
    output = tmp_path / "merged.gff"
    args = build_evidence_merge_parser().parse_args([
        "--oriongeno", str(prediction), "--evidence", str(evidence), "--output", str(output),
        *(["--genome", str(genome)] if with_genome else []),
    ])
    if error:
        with pytest.raises(ValueError, match=error):
            run_evidence_merge(args)
        assert not output.exists()
    else:
        run_evidence_merge(args)
        assert {row.split("\t")[0] for row in output.read_text().splitlines()
                if not row.startswith("#")} == {"chr1", "chr2"}


@pytest.mark.parametrize("component", ["coding.py", "scoring.py", "selection.py", "config.py"])
def test_implementation_fingerprint_detects_changes_in_each_component(
    tmp_path, monkeypatch, component
):
    for name in ["provenance.py", "coding.py", "scoring.py", "selection.py", "config.py"]:
        (tmp_path / name).write_text("value = 1\n")
    monkeypatch.setattr(provenance, "__file__", str(tmp_path / "provenance.py"))
    before = provenance.evidence_merge_implementation_sha256()
    (tmp_path / component).write_text("value = 2\n")
    assert provenance.evidence_merge_implementation_sha256() != before
    (tmp_path / component).write_text("value = 1\n")
    assert provenance.evidence_merge_implementation_sha256() == before
