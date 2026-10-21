from pathlib import Path

import pytest

from oriongeno.evidence_tools import orf_predictor


INSUFFICIENT_FEATURE_COUNTS = [
    (0, 0),
    (0, 1),
    (0, 2),
    (1, 0),
    (1, 1),
    (1, 2),
    (2, 0),
    (2, 1),
]
PLUS_FEATURE = "A" * 20 + "ATG" + "A" * 10
MINUS_FEATURE = "C" * 20 + "ATG" + "C" * 10


def _selected_orf() -> tuple[orf_predictor.OrfCandidate, orf_predictor.BlastHit, str]:
    sequence = "CCC" * 8 + "ATG" + "GCC" * 8 + "TAA"
    candidate = orf_predictor.OrfCandidate(
        transcript_id="selected",
        query_id="selected.p1",
        sequence_length=len(sequence),
        start=0,
        end=len(sequence),
        orf_type="5prime_partial",
        aa_length=17,
        rank=1,
        record_order=0,
    )
    hit = orf_predictor.BlastHit(
        query_id=candidate.query_id,
        subject_id="synthetic_match",
        identity="90.0",
        evalue="1e-6",
        bitscore=40.0,
        order=0,
    )
    return candidate, hit, sequence


@pytest.mark.parametrize("plus_count,minus_count", INSUFFICIENT_FEATURE_COUNTS)
def test_start_feature_scoring_skips_insufficient_samples(plus_count, minus_count):
    rows = orf_predictor._score_start_features(
        [PLUS_FEATURE] * plus_count,
        [MINUS_FEATURE] * minus_count,
    )

    assert rows == []


@pytest.mark.parametrize("fraction_train", [0.0, 0.25, 1.0])
def test_start_feature_scoring_skips_empty_training_or_validation(fraction_train):
    rows = orf_predictor._score_start_features(
        [PLUS_FEATURE] * 2,
        [MINUS_FEATURE] * 2,
        fraction_train=fraction_train,
    )

    assert rows == []


@pytest.mark.parametrize("plus_count,minus_count", [(2, 2), (2, 4), (4, 2), (4, 4)])
@pytest.mark.parametrize("fraction_train", [0.5, 0.75])
def test_start_feature_scoring_retains_both_classes_with_adequate_samples(
    plus_count, minus_count, fraction_train
):
    rows = orf_predictor._score_start_features(
        [PLUS_FEATURE] * plus_count,
        [MINUS_FEATURE] * minus_count,
        fraction_train=fraction_train,
    )

    assert {label for _category, label, _score in rows} == {"pos", "neg"}
    assert all(score > 0 if label == "pos" else score < 0 for _category, label, score in rows)


@pytest.mark.parametrize("plus_count,minus_count", INSUFFICIENT_FEATURE_COUNTS)
def test_start_refinement_preserves_selected_orf_and_hit_with_insufficient_samples(
    monkeypatch, tmp_path: Path, plus_count, minus_count
):
    candidate, hit, sequence = _selected_orf()
    selected = [(candidate, hit)]
    monkeypatch.setattr(
        orf_predictor,
        "_top_training_candidates",
        lambda candidates, sequences: [candidate],
    )
    monkeypatch.setattr(
        orf_predictor,
        "_build_start_features",
        lambda candidates, sequences: (
            [PLUS_FEATURE] * plus_count,
            [MINUS_FEATURE] * minus_count,
        ),
    )

    refined = orf_predictor.refine_start_codons(
        iter(selected), [candidate], {candidate.transcript_id: sequence}, tmp_path
    )

    assert refined == selected
    assert refined[0][0] is candidate
    assert refined[0][1] is hit
    assert list(tmp_path.iterdir()) == []


def test_start_refinement_preserves_selected_orf_after_real_noise_depletion(tmp_path: Path):
    candidate, hit, sequence = _selected_orf()
    selected = [(candidate, hit)]
    sequences = {candidate.transcript_id: sequence}
    candidates = []
    coding_blocks = [
        ("GCTGACGAACCTGGTACCCAGTTCG", "GATCAGGTTACCTTCGGTGCCAAA"),
        ("TTCACGAAGGTCCAGGCTAACGAC", "CCTGTGAACGGTGACCTTCAGGCT"),
    ]
    for index, (left_block, right_block) in enumerate(coding_blocks, start=1):
        transcript_id = f"training{index}"
        training_sequence = (
            "C" * 21 + "ATG" + left_block + "ATG" + right_block + "TAA" + "C" * 10
        )
        sequences[transcript_id] = training_sequence
        candidates.append(
            orf_predictor.OrfCandidate(
                transcript_id=transcript_id,
                query_id=f"{transcript_id}.p1",
                sequence_length=len(training_sequence),
                start=21,
                end=len(training_sequence) - 10,
                orf_type="complete",
                aa_length=18,
                rank=1,
                record_order=index,
            )
        )
    training = orf_predictor._top_training_candidates(candidates, sequences)
    plus_features, minus_features = orf_predictor._build_start_features(training, sequences)
    _enhanced_pwm, enhanced_features = orf_predictor._deplete_feature_noise(
        plus_features, orf_predictor._build_pwm(minus_features)
    )

    assert len(plus_features) == len(minus_features) == 2
    assert len(enhanced_features) == 1
    refined = orf_predictor.refine_start_codons(selected, candidates, sequences, tmp_path)

    assert refined == selected
    assert refined[0][0] is candidate
    assert refined[0][1] is hit
    assert list(tmp_path.iterdir()) == []
