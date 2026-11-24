"""Regression contracts for three genuinely distinct public merge methods."""

import csv
import json
import os
from dataclasses import replace

import pytest

from merge_fixtures import make_learned_request
from oriongeno.merge import MergeInputs, MergeOutputs, MergePolicy, MergeRequest, OrionGenoCodingQc, merge_annotation_files
from oriongeno.merge.provenance import _sha256_file
from oriongeno.merge.models import AnnotationInputSpec
from oriongeno.merge.learned import feature_manifest_path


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


@pytest.mark.parametrize("mode,output_name", [
    (mode, name)
    for mode in ("Original", "Linear", "Nonlinear")
    for name in ("output_path", "summary_path", "provenance_tsv_path", "run_manifest_path", "attributes_tsv_path",
                 *(() if mode == "Original" else ("decision_summary_path",)))
])
def test_merge_outputs_cannot_overwrite_annotation_inputs(tmp_path, mode, output_name):
    request = request_at(tmp_path)
    request = (replace(request, policy=MergePolicy()) if mode == "Original" else
               make_learned_request(request, mode=mode))
    request.outputs.output_path.write_text("previous result\n")
    before = {path: path.read_bytes() for path in tmp_path.iterdir()}
    request = replace(request, outputs=replace(
        request.outputs, **{output_name: request.inputs.oriongeno_path},
    ))
    with pytest.raises(ValueError, match="Merge output .* conflicts"):
        merge_annotation_files(request)
    assert {path: path.read_bytes() for path in tmp_path.iterdir()} == before


@pytest.mark.parametrize("other_output", ["output_path", "provenance_tsv_path",
                                        "run_manifest_path", "decision_summary_path", "attributes_tsv_path"])
def test_merge_outputs_cannot_collide_with_default_audit_paths(tmp_path, other_output):
    request = make_learned_request(request_at(tmp_path))
    suffixes = {"provenance_tsv_path": ".provenance.tsv",
                "run_manifest_path": ".run_manifest.json", "decision_summary_path": ".decision.tsv",
                "attributes_tsv_path": ".attributes.tsv"}
    path = (request.outputs.output_path if other_output == "output_path" else
            str(request.outputs.output_path) + suffixes[other_output])
    request = replace(request, outputs=replace(request.outputs, summary_path=path))
    before = {path: path.read_bytes() for path in tmp_path.iterdir()}
    with pytest.raises(ValueError, match="Merge output .* conflicts"):
        merge_annotation_files(request)
    assert {path: path.read_bytes() for path in tmp_path.iterdir()} == before


@pytest.mark.parametrize("input_name", [
    "evidence_path", "coding_qc_genome_path", "merge_model_path", "merge_features_path",
    "merge_features_manifest_path", "trusted_annotations", "candidate_annotations",
    "utr_annotations", "rna_transcripts", "rna_junction_stats", "protein_alignments",
    "splice_qc_scores_path", "manifest_inputs", "recorded_feature_dependency",
])
def test_merge_outputs_protect_supporting_and_recorded_inputs(tmp_path, input_name):
    request = make_learned_request(request_at(tmp_path))
    manifest_path = feature_manifest_path(request.inputs)
    if input_name == "merge_features_manifest_path":
        path = manifest_path
    elif input_name.endswith("_path"):
        path = getattr(request.inputs, input_name)
    else:
        path = None
    if path is None:
        path = tmp_path / "support.gff"
        path.write_text(request.inputs.oriongeno_path.read_text())
        if input_name == "splice_qc_scores_path":
            path.write_text("transcript_id\tconfidence\tintron_count\n")
            value = path
        elif input_name == "rna_junction_stats":
            from oriongeno.evidence_tools.junction_read_stats import JUNCTION_STATS_COLUMNS
            path.write_text("\t".join(JUNCTION_STATS_COLUMNS) + "\n")
            value = [AnnotationInputSpec(path, "RNA")]
        else:
            value = [AnnotationInputSpec(path, "SUPPORT")]
        if input_name != "recorded_feature_dependency":
            request = replace(request, inputs=replace(request.inputs, **{input_name: value}))
        manifest = json.loads(manifest_path.read_text())
        manifest["inputs"][str(path)] = _sha256_file(path)
        manifest_path.write_text(json.dumps(manifest))
    request = replace(request, outputs=replace(request.outputs, summary_path=path))
    before = {path: path.read_bytes() for path in tmp_path.iterdir()}
    with pytest.raises(ValueError, match="Merge output .* conflicts"):
        merge_annotation_files(request)
    assert {path: path.read_bytes() for path in tmp_path.iterdir()} == before


@pytest.mark.parametrize("alias_kind", ["symlink", "hardlink"])
@pytest.mark.parametrize("target", ["input", "output"])
def test_merge_rejects_file_aliases_without_changing_existing_files(tmp_path, alias_kind, target):
    request = replace(request_at(tmp_path), policy=MergePolicy())
    request.outputs.output_path.write_text("previous result\n")
    original = request.inputs.oriongeno_path if target == "input" else request.outputs.output_path
    alias = tmp_path / "alias.gff"
    try:
        if alias_kind == "symlink":
            alias.symlink_to(original)
        else:
            os.link(original, alias)
    except OSError as error:
        pytest.skip(f"Filesystem cannot create {alias_kind}: {error}")
    request = replace(request, outputs=replace(request.outputs, summary_path=alias))
    before = {path: path.read_bytes() for path in tmp_path.iterdir()}
    with pytest.raises(ValueError, match="Merge output .* conflicts"):
        merge_annotation_files(request)
    assert {path: path.read_bytes() for path in tmp_path.iterdir()} == before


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


@pytest.mark.parametrize("dependency", ["genome", "rna", "protein", "splice"])
def test_changed_evidence_is_rejected_before_overwriting_output(tmp_path, dependency):
    request = request_at(tmp_path)
    if dependency == "genome":
        path = request.inputs.coding_qc_genome_path
        changed = ">c\nATGGGGGGGTAA\n"
    elif dependency == "splice":
        path = tmp_path / "splice.tsv"
        path.write_text("transcript_id\tconfidence\tselected_score\nt\thigh\t8\n")
        changed = path.read_text().replace("\t8\n", "\t9\n")
        request = replace(request, inputs=replace(request.inputs, splice_qc_scores_path=path))
    else:
        path = tmp_path / f"{dependency}.gff"
        path.write_text(
            'c\tX\tmRNA\t1\t12\t.\t+\t.\tID=r;TPM=1;Identity=0.8\n'
            'c\tX\texon\t1\t12\t.\t+\t.\tParent=r\n'
            + ('c\tX\tCDS\t1\t12\t.\t+\t0\tParent=r\n' if dependency == "protein" else "")
        )
        changed = path.read_text().replace("TPM=1", "TPM=100").replace("Identity=0.8", "Identity=0.9")
        key = "rna_transcripts" if dependency == "rna" else "protein_alignments"
        request = replace(request, inputs=replace(
            request.inputs, **{key: [AnnotationInputSpec(path, dependency.upper())]}
        ))
    request = make_learned_request(request)
    request.outputs.output_path.write_text("previous result\n")
    path.write_text(changed)
    with pytest.raises(ValueError, match="Merge features do not match"):
        merge_annotation_files(request)
    assert request.outputs.output_path.read_text() == "previous result\n"


@pytest.mark.parametrize("removed", [False, True])
def test_recorded_sample_dependencies_must_remain_current(tmp_path, removed):
    request = make_learned_request(request_at(tmp_path))
    sample = tmp_path / "sample.gtf"
    sample.write_text('c\tRNA\ttranscript\t1\t12\t.\t+\t.\ttranscript_id "r"; TPM "1";\n')
    manifest_path = tmp_path / "completion.json"
    manifest = json.loads(manifest_path.read_text())
    manifest["inputs"][str(sample)] = _sha256_file(sample)
    manifest_path.write_text(json.dumps(manifest))
    if removed:
        sample.unlink()
    else:
        sample.write_text(sample.read_text().replace('TPM "1"', 'TPM "100"'))
    with pytest.raises(ValueError, match="recorded input"):
        merge_annotation_files(request)


@pytest.mark.parametrize("dependency", ["oriongeno_path", "coding_qc_genome_path"])
def test_unchanged_declared_inputs_can_be_relocated(tmp_path, dependency):
    request = make_learned_request(request_at(tmp_path))
    original = getattr(request.inputs, dependency)
    relocated = original.with_name("relocated_" + original.name)
    original.rename(relocated)
    request = replace(request, inputs=replace(request.inputs, **{dependency: relocated}))
    merge_annotation_files(request)
    assert "\tmRNA\t" in request.outputs.output_path.read_text()


def test_annotation_only_manifest_cannot_validate_the_current_genome(tmp_path):
    request = make_learned_request(request_at(tmp_path))
    manifest_path = tmp_path / "completion.json"
    manifest = json.loads(manifest_path.read_text())
    del manifest["inputs"][str(request.inputs.coding_qc_genome_path)]
    manifest_path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="Coding-QC genome"):
        merge_annotation_files(request)
