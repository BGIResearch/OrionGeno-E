"""Regression contracts for three genuinely distinct public merge methods."""

import csv
import json
from dataclasses import replace

import pytest

from merge_fixtures import make_learned_request
from oriongeno.merge import MergeInputs, MergeOutputs, MergePolicy, MergeRequest, OrionGenoCodingQc, merge_annotation_files
from oriongeno.merge.provenance import _sha256_file


def request_at(tmp_path):
    raw, evidence, genome = (tmp_path / name for name in ("raw.gff", "evidence.gff", "genome.fa"))
    raw.write_text("##gff-version 3\n"
                   "c\tOrionGeno\tmRNA\t1\t12\t.\t+\t.\tID=t;Parent=g\n"
                   "c\tOrionGeno\texon\t1\t12\t.\t+\t.\tParent=t\n"
                   "c\tOrionGeno\tCDS\t1\t12\t.\t+\t0\tParent=t\n")
    evidence.write_text("##gff-version 3\n")
    genome.write_text(">c\nATGAAAAAATAA\n")
    return MergeRequest(
        MergeInputs(raw, evidence, coding_qc_genome_path=genome),
        MergeOutputs(tmp_path / "merged.gff"),
        MergePolicy(decision_min_score=100, oriongeno_coding_qc=OrionGenoCodingQc(
            enabled=True, min_cds_nt=3, repair_with_evidence=False)),
    )


@pytest.mark.parametrize("mode", ["Linear", "Nonlinear"])
@pytest.mark.parametrize("probability,keep", [(0.2, False), (0.6, True), (0.9, True)])
def test_model_probability_controls_single_exon_admission_and_audit(tmp_path, mode, probability, keep):
    request = make_learned_request(request_at(tmp_path), mode=mode, probability=probability, threshold=0.6)
    summary = merge_annotation_files(request)
    with open(str(request.outputs.output_path) + ".decision.tsv") as handle:
        row = next(csv.DictReader(handle, delimiter="\t"))
    assert (row["selected"] == "true") is keep
    assert row["learned_eligible"] == "true"
    assert row["learned_admission"] == ("select" if keep else "drop")
    assert float(row["learned_cds_probability"]) == pytest.approx(probability)
    if not keep:
        assert row["reason"] == mode.lower() + "_cds_rejected"
    # Final locus attribution may replace the selection reason; the separate
    # learned_admission field preserves the model's decision through this stage.
    assert summary["merge_mode"] == summary["integration"]["merge_mode"] == mode
    manifest = json.loads((tmp_path / "merged.gff.run_manifest.json").read_text())
    assert {"merge_model", "merge_features", "merge_features_manifest"} <= {r["label"] for r in manifest["inputs"]}
    assert manifest["parameters"]["learned_selector"]["threshold"] == 0.6


def test_original_keeps_model_without_any_learned_inputs(tmp_path):
    request = request_at(tmp_path)
    request = replace(request, policy=MergePolicy())
    summary = merge_annotation_files(request)
    assert summary["merge_mode"] == "Original"
    assert "\tmRNA\t" in request.outputs.output_path.read_text()
    assert not (tmp_path / "merged.gff.decision.tsv").exists()


def test_shared_single_exon_has_no_special_retention_branch(tmp_path):
    request = request_at(tmp_path)
    request.inputs.evidence_path.write_text(request.inputs.oriongeno_path.read_text())
    request = make_learned_request(request, probability=1.0)
    merge_annotation_files(request)
    with open(str(request.outputs.output_path) + ".decision.tsv") as handle:
        row = next(r for r in csv.DictReader(handle, delimiter="\t") if r["source_label"] == "OrionGeno")
    assert row["coding_qc_status"] == "pass"
    assert row["learned_eligible"] == "false"
    assert row["selected"] == "false"
    assert row["reason"] != "single_exon_coding_valid_retained"


@pytest.mark.parametrize("mode", ["Linear", "Nonlinear"])
def test_learned_modes_never_fall_back_without_a_model(tmp_path, mode):
    request = request_at(tmp_path)
    with pytest.raises(ValueError, match="requires --merge-model and --merge-features"):
        merge_annotation_files(replace(request, policy=replace(request.policy, mode=mode)))


def test_wrong_estimator_is_rejected_without_overwriting_output(tmp_path):
    request = make_learned_request(request_at(tmp_path), mode="Linear")
    request.outputs.output_path.write_text("previous result\n")
    with pytest.raises(ValueError, match="Nonlinear requires a HistGradientBoostingClassifier"):
        merge_annotation_files(replace(request, policy=replace(request.policy, mode="Nonlinear")))
    assert request.outputs.output_path.read_text() == "previous result\n"


@pytest.mark.parametrize("what", ["annotation", "features", "score"])
def test_stale_feature_input_is_rejected(tmp_path, what):
    request = make_learned_request(request_at(tmp_path))
    if what == "annotation":
        with open(request.inputs.evidence_path, "a") as handle:
            handle.write("# changed annotation\n")
        message = "current raw Evidence"
    elif what == "features":
        with open(request.inputs.merge_features_path, "a") as handle:
            handle.write("corrupt\n")
        message = "SHA-256"
    else:
        request = replace(request, policy=replace(request.policy, decision_gating=replace(
            request.policy.decision_gating, trusted_prior=1000)))
        message = "disagrees with current evidence/policy"
    with pytest.raises(ValueError, match=message):
        merge_annotation_files(request)


def test_missing_transcript_row_is_not_imputed_as_missing_evidence(tmp_path):
    request = make_learned_request(request_at(tmp_path))
    features = request.inputs.merge_features_path
    features.write_text(features.read_text().splitlines()[0] + "\n")
    manifest_path = features.parent / "completion.json"
    manifest = json.loads(manifest_path.read_text())
    manifest.update(rows=0, features_sha256=_sha256_file(features))
    manifest_path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="every raw OrionGeno CDS transcript"):
        merge_annotation_files(request)
