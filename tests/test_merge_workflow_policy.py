"""The workflow must deliver the same policy as direct command-line callers."""

import shlex

import pytest

from oriongeno.merge import DecisionGating, OrionGenoCodingQc
from oriongeno.merge.cli import build_evidence_merge_parser
from oriongeno.merge.config import coding_qc_from_namespace, decision_gating_from_namespace
from oriongeno.merge.options import workflow_policy_arguments


def workflow_args(merge, coding, genome="reference with spaces.fa"):
    rendered = workflow_policy_arguments(merge, coding, genome)
    args = build_evidence_merge_parser().parse_args(
        [
            "--oriongeno",
            "prediction.gff",
            "--evidence",
            "evidence.gff",
            "--output",
            "merged.gff",
            *shlex.split(rendered),
        ]
    )
    return rendered, args


@pytest.mark.parametrize("enabled", [True, False, "true", "false"])
def test_workflow_coding_policy_respects_enabled_gate_and_quotes_genome(enabled):
    rendered, args = workflow_args(
        {}, {"enabled": enabled, "min_cds_nt": 9, "require_start_codon": False}
    )
    is_enabled = enabled in (True, "true")
    expected = (
        OrionGenoCodingQc(enabled=True, min_cds_nt=9, require_start_codon=False)
        if is_enabled
        else OrionGenoCodingQc()
    )
    assert coding_qc_from_namespace(args) == expected
    assert args.coding_qc_genome == ("reference with spaces.fa" if is_enabled else "")
    assert ("--coding-qc-min-cds-nt" in rendered) is is_enabled
    assert decision_gating_from_namespace(args) == DecisionGating()


def test_workflow_empty_numeric_values_use_cli_defaults_but_zero_and_false_survive():
    values = {
        "decision_min_score": "",
        "trusted_prior": 0,
        "rna_full_splice_bonus": " 3.25 ",
        "splice_hard_drop_low": False,
        "rna_splice_rescues_low": "false",
        "candidate_rna_min_introns": 4,
    }
    rendered, args = workflow_args(values, {})
    assert "--decision-min-score" not in rendered
    assert args.decision_min_score == 2.0
    assert decision_gating_from_namespace(args) == DecisionGating(
        trusted_prior=0,
        rna_full_splice_bonus=3.25,
        hard_drop_low=False,
        rna_splice_rescues_low=False,
        candidate_rna_min_introns=4,
    )
    assert values["decision_min_score"] == ""


def test_workflow_weight_overrides_and_optional_coding_controls_reach_parser():
    _, args = workflow_args(
        {
            "decision_min_score": 5,
            "rna_span_bonus": 0.1,
            "rna_partial_splice_max_bonus": 0.2,
            "protein_exact_cds_bonus": 0.3,
            "protein_partial_intron_max_bonus": 0.4,
            "cross_source_exact_cds_bonus": 0.6,
            "utr_bonus": 0.7,
            "splice_high_bonus": 0.8,
            "splice_medium_bonus": 0.9,
            "splice_low_penalty": -3,
            "splice_unscored_penalty": -4,
            "model_splice_rescues_low": True,
        },
        {
            "enabled": True,
            "require_stop_codon": False,
            "repair_with_evidence": False,
            "drop_unrepaired": False,
            "replacement_min_overlap": 0.6,
        },
    )
    assert args.decision_min_score == 5
    assert decision_gating_from_namespace(args) == DecisionGating(
        rna_span_bonus=0.1,
        rna_partial_splice_max_bonus=0.2,
        protein_exact_cds_bonus=0.3,
        protein_partial_intron_max_bonus=0.4,
        cross_source_exact_cds_bonus=0.6,
        utr_bonus=0.7,
        splice_high_bonus=0.8,
        splice_medium_bonus=0.9,
        splice_low_penalty=-3,
        splice_unscored_penalty=-4,
        model_splice_rescues_low=True,
    )
    assert coding_qc_from_namespace(args) == OrionGenoCodingQc(
        enabled=True,
        require_stop_codon=False,
        repair_with_evidence=False,
        drop_unrepaired=False,
        replacement_min_overlap=0.6,
    )
