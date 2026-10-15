"""Sparse training must not be mistaken for evidence of a bad junction."""
import pytest

from oriongeno.evidence_tools.prediction_splice_qc import _confidence
from oriongeno.evidence_tools.splice_training import training_site_count


@pytest.mark.parametrize("score", [-235.2, 20.0, None])
@pytest.mark.parametrize("count", [0, 4, 99])
def test_sparse_training_is_diagnostic_only(score, count):
    assert _confidence(score, 1, 2, 4, 4, count)[0] == "training_insufficient"


def test_missing_training_count_is_not_negative_evidence():
    assert _confidence(-235, 1, 2, 4, 4, None)[0] == "training_unknown"


@pytest.mark.parametrize("count", [100, 18886, 64954])
def test_adequate_training_keeps_existing_thresholds(count):
    assert _confidence(-235, 1, 2, 4, 4, count)[0] == "low"
    assert _confidence(6, 1, 2, 4, 4, count)[0] == "medium"
    assert _confidence(9, 1, 2, 4, 4, count)[0] == "high"


def test_single_exon_does_not_need_pwm_training():
    assert _confidence(None, 0, 1, 4, 4, 0)[0] == "single_exon_no_splice_score"


def test_training_count_uses_distinct_boundaries_and_weaker_side():
    lines = ["don chr1 10 + 5", "don chr1 10 + 5", "don chr1 30 + 5",
             "acc chr1 20 + 5"]
    assert training_site_count(lines) == 1
    assert training_site_count([]) == 0
