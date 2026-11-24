"""Optional full prediction processing across sources and supervised projects."""

import csv
import json
import os
import pickle
import shutil
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import pytest
import numpy as np
from sklearn.impute import SimpleImputer
from sklearn.pipeline import Pipeline

from merge_fixtures import make_learned_request
from test_merge_feature_preparation import fixture_inputs
from test_project_training import annotated_assembly, project_args, mock_preparation
from oriongeno.merge import MergeInputs, MergeOutputs, MergePolicy, MergeRequest, OrionGenoCodingQc, merge_annotation_files
from oriongeno.merge.annotation import read_annotation, rewrite_attributes
from oriongeno.merge.cli import build_evidence_merge_parser
from oriongeno.merge.learned_schema import FEATURE_COLUMNS, PROTEIN_COLUMNS
from oriongeno.merge.models import AnnotationInputSpec
from oriongeno.merge.predictions import load_sources, prediction_queries
from oriongeno.merge.provenance import _sha256_file
from oriongeno.merge_features import prepare as preparation
from oriongeno.merge_features import predictions as full_features
from oriongeno.project_training.labels import build_labels
from oriongeno.project_training.manifest import load_manifest
from oriongeno.project_training.runner import run_project, workflow_config
from oriongeno.project_training.training import assign_splits, fit_models
from workflow.lib.workflow_config import validate_config


def protein_stub(query, *args, **kwargs):
    return {tid: {"protein_search_status": "not_provided", **dict.fromkeys(PROTEIN_COLUMNS[1:], "")}
            for tid, model in read_annotation(query).transcripts.items() if model.cds_segments}


@pytest.fixture
def stub_protein_tools(monkeypatch):
    monkeypatch.setattr(full_features, "extract_protein", protein_stub)
    monkeypatch.setattr(preparation, "extract_protein", protein_stub)


def candidate_file(directory, name, chrom="chr1", start=1, end=306, tid="t", extra=""):
    path = directory / name
    path.write_text(
        f"{chrom}\ttool\tmRNA\t1\t{end}\t.\t+\t.\tID={tid};Parent=g;{extra}\n"
        f"{chrom}\ttool\texon\t1\t{end}\t.\t+\t.\tParent={tid}\n"
        f"{chrom}\ttool\tCDS\t{start}\t{end}\t.\t+\t0\tParent={tid}\n"
    )
    return path


def full_request(tmp_path, config, candidates, *, mode="Linear", probability=0.9):
    specs = [AnnotationInputSpec(path, label) for label, path in candidates]
    request = make_learned_request(MergeRequest(
        MergeInputs(config["oriongeno"], config["evidence"], candidate_annotations=specs,
                    coding_qc_genome_path=config["genome"], splice_qc_scores_path=config["splice_qc_scores"],
                    rna_transcripts=[AnnotationInputSpec(config["samples"][0]["gtf"], "RNA")]),
        MergeOutputs(tmp_path / "merged.gff"),
        MergePolicy(oriongeno_coding_qc=OrionGenoCodingQc(enabled=True)),
    ), mode=mode, probability=probability)
    if mode == "Linear":
        with Path(request.inputs.merge_model_path).open("rb") as stream:
            bundle = pickle.load(stream)
        imputer = SimpleImputer(strategy="constant", fill_value=0, keep_empty_features=True).fit(np.zeros((20, len(FEATURE_COLUMNS))))
        bundle["model"] = Pipeline([("impute", imputer), ("classifier", bundle["model"])])
        with Path(request.inputs.merge_model_path).open("wb") as stream:
            pickle.dump(bundle, stream)
    config.update(candidate_annotations=[f"{label}={path}" for label, path in candidates],
                  policy={"candidate_processing": "full"})
    preparation.prepare_features(config, request.inputs.merge_features_path, tmp_path / "completion.json")
    return replace(request, policy=replace(request.policy, candidate_processing="full"))


def decision_rows(request):
    with Path(str(request.outputs.output_path) + ".decision.tsv").open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


@pytest.mark.parametrize("mode", ["Linear", "Nonlinear"])
@pytest.mark.parametrize("probability,admission", [(0.9, "select"), (0.1, "drop")])
def test_full_candidates_use_model_and_keep_source_with_colliding_ids(tmp_path, stub_protein_tools, mode, probability, admission):
    config = fixture_inputs(tmp_path)
    with Path(config["genome"]).open("a") as stream:
        stream.write(">other\n" + "ATG" + "GCT" * 100 + "TAA\n")
    candidate = candidate_file(tmp_path, "candidate.gff", "other")
    request = full_request(tmp_path, config, [("OtherTool", candidate)], mode=mode, probability=probability)
    result = merge_annotation_files(request)
    rows = [row for row in decision_rows(request) if row["source_label"] in {"OrionGeno", "OtherTool"}]
    assert len(rows) == 2
    assert {row["transcript_id"] for row in rows} == {"t"}
    assert len({row["source_key"] for row in rows}) == 2
    assert all(row["learned_eligible"] == "true" and row["learned_admission"] == admission for row in rows)
    assert all(int(row["evidence_independent_source_count"]) == 0 for row in rows)
    if admission == "select":
        output = request.outputs.output_path.read_text()
        assert "other\tOtherTool\tgene\t" in output
        assert "\tOtherTool\tCDS\t" in output
        identifiers = [record.record_id for record in read_annotation(request.outputs.output_path).records if record.record_id]
        assert len(identifiers) == len(set(identifiers))
    assert result["integration"]["candidate_processing"] == "full"


def test_duplicate_predictions_share_probability_without_independent_votes(tmp_path, stub_protein_tools):
    config = fixture_inputs(tmp_path)
    first = candidate_file(tmp_path, "a.gff")
    second = tmp_path / "b.gff"
    second.write_bytes(first.read_bytes())
    request = full_request(tmp_path, config, [("tool/a", first), ("tool a", second)])
    merge_annotation_files(request)
    rows = [row for row in decision_rows(request) if row["source_label"] != "Evidence"]
    assert len(rows) == 3
    assert len({row["learned_representative_id"] for row in rows}) == 1
    assert {int(row["evidence_independent_source_count"]) for row in rows} == {0}
    assert {float(row["cross_source_score_contribution"]) for row in rows} == {0.0}
    assert sum(row["selected"] == "true" for row in rows) == 1


def test_candidate_qc_does_not_reuse_primary_scores_with_same_id(tmp_path, stub_protein_tools):
    config = fixture_inputs(tmp_path)
    Path(config["splice_qc_scores"]).write_text("transcript_id\tconfidence\tintron_count\nt\tlow\t0\n")
    request = full_request(tmp_path, config, [("Tool", candidate_file(tmp_path, "candidate.gff"))])
    merge_annotation_files(request)
    rows = {row["source_label"]: row for row in decision_rows(request)}
    assert rows["OrionGeno"]["splice_qc_confidence"] == "low"
    assert rows["Tool"]["splice_qc_confidence"] == "single_exon_no_splice_score"


def test_full_candidate_failed_cds_cannot_repair_itself_from_predictions(tmp_path, stub_protein_tools):
    config = fixture_inputs(tmp_path)
    request = full_request(tmp_path, config, [("Tool", candidate_file(tmp_path, "candidate.gff", start=4))])
    merge_annotation_files(request)
    row = next(row for row in decision_rows(request) if row["source_label"] == "Tool")
    assert row["coding_qc_status"] == "fail"
    assert row["selected"] == "false"
    assert row["reason"] == "prediction_coding_qc_unrepaired"


def test_candidate_repairs_from_evidence_and_preserves_its_identity(tmp_path, stub_protein_tools):
    config = fixture_inputs(tmp_path)
    donor = candidate_file(tmp_path, "donor.gff", tid="donor")
    Path(config["evidence"]).write_bytes(donor.read_bytes())
    request = full_request(tmp_path, config, [("Tool", candidate_file(tmp_path, "candidate.gff", start=4))])
    result = merge_annotation_files(request)
    row = next(row for row in decision_rows(request) if row["source_label"] == "Tool")
    assert row["coding_qc_repair_applied"] == "true"
    assert row["coding_qc_status"] == "pass"
    assert row["learned_eligible"] == "false"
    assert row["selected"] == "true"
    assert "\tTool\tCDS\t1\t306\t" in request.outputs.output_path.read_text()
    assert result["integration"]["prediction_coding_qc_by_source"][row["source_key"]]["repaired"] == 1


@pytest.mark.parametrize("biotype", ["lncRNA", "processed_pseudogene"])
@pytest.mark.parametrize("attribute", ["gene_biotype", "gene_type"])
def test_declared_noncoding_and_pseudogene_candidates_keep_dedicated_admission(tmp_path, stub_protein_tools, biotype, attribute):
    config = fixture_inputs(tmp_path)
    path = tmp_path / "candidate.gff"
    path.write_text(f"chr1\tT\ttranscript\t1\t306\t.\t+\t.\tID=nc;Parent=n;{attribute}={biotype}\n"
                    "chr1\tT\texon\t1\t306\t.\t+\t.\tParent=nc\n")
    request = full_request(tmp_path, config, [("Tool", path)], probability=0.1)
    merge_annotation_files(request)
    row = next(row for row in decision_rows(request) if row["source_label"] == "Tool")
    assert row["selected"] == "true"
    assert row["learned_eligible"] == "false"
    assert row["coding_qc_status"] == "not_applicable"


def test_prediction_file_reused_as_protein_evidence_cannot_vote_for_itself(tmp_path, stub_protein_tools):
    config = fixture_inputs(tmp_path)
    path = candidate_file(tmp_path, "candidate.gff")
    request = full_request(tmp_path, config, [("Tool", path)])
    config["protein_alignments"] = [f"SELF={path}", f"COPY={path}"]
    request = replace(request, inputs=replace(request.inputs, protein_alignments=[AnnotationInputSpec(path, "SELF"), AnnotationInputSpec(path, "COPY")]))
    preparation.prepare_features(config, request.inputs.merge_features_path, tmp_path / "completion.json")
    merge_annotation_files(request)
    rows = [row for row in decision_rows(request) if row["source_label"] != "Evidence"]
    assert all(row["protein_support_level"] == "none" for row in rows)
    assert all(int(row["evidence_independent_source_count"]) == 0 for row in rows)


def test_gtf_candidate_with_separate_terminal_stop_uses_complete_cds(tmp_path, stub_protein_tools):
    config = fixture_inputs(tmp_path)
    path = tmp_path / "candidate.gtf"
    path.write_text('chr1\tT\ttranscript\t1\t306\t.\t+\t.\tgene_id "g"; transcript_id "t";\n'
                    'chr1\tT\texon\t1\t306\t.\t+\t.\tgene_id "g"; transcript_id "t";\n'
                    'chr1\tT\tCDS\t1\t303\t.\t+\t0\tgene_id "g"; transcript_id "t";\n'
                    'chr1\tT\tstop_codon\t304\t306\t.\t+\t0\tgene_id "g"; transcript_id "t";\n')
    request = full_request(tmp_path, config, [("GTF_Tool", path)])
    merge_annotation_files(request)
    row = next(row for row in decision_rows(request) if row["source_label"] == "GTF_Tool")
    assert row["coding_qc_status"] == "pass"
    assert row["coding_qc_repair_applied"] == "false"
    assert row["learned_eligible"] == "true"


def test_default_feature_table_is_unchanged_when_rules_is_explicit(tmp_path, stub_protein_tools):
    config = fixture_inputs(tmp_path)
    features, manifest = tmp_path / "features.tsv", tmp_path / "completion.json"
    preparation.prepare_features(config, features, manifest)
    original = features.read_bytes()
    config["policy"]["candidate_processing"] = "rules"
    result = preparation.prepare_features(config, features, manifest)
    assert features.read_bytes() == original
    assert "prediction_queries" not in result


def test_full_feature_scope_and_identity_mismatches_are_rejected(tmp_path, stub_protein_tools):
    config = fixture_inputs(tmp_path)
    request = full_request(tmp_path, config, [("Tool", candidate_file(tmp_path, "candidate.gff"))])
    with pytest.raises(ValueError, match="candidate_processing differs"):
        merge_annotation_files(replace(request, policy=replace(request.policy, candidate_processing="rules")))
    changed = replace(request.inputs.candidate_annotations[0], label="Changed")
    with pytest.raises(ValueError, match="identities differ"):
        merge_annotation_files(replace(request, inputs=replace(request.inputs, candidate_annotations=[changed])))


def test_defaults_and_full_mode_validation(tmp_path):
    parser = build_evidence_merge_parser()
    args = parser.parse_args(["--oriongeno", "raw.gff", "--evidence", "evidence.gff", "--output", "out.gff"])
    assert args.candidate_processing == "rules"
    assert MergePolicy().candidate_processing == "rules"
    with pytest.raises(SystemExit):
        parser.parse_args(["--oriongeno", "raw.gff", "--evidence", "evidence.gff", "--output", "out.gff", "--candidate-processing", "unknown"])
    errors = validate_config({"evidence_merge": {"mode": "Original", "candidate_processing": "full"}})
    assert any("Full candidate processing requires" in error for error in errors)


def test_conflicting_id_inside_one_file_is_rejected_and_shared_children_are_split(tmp_path):
    config = fixture_inputs(tmp_path)
    candidate = candidate_file(tmp_path, "candidate.gff")
    with candidate.open("a") as stream:
        stream.write("chr1\tT\tmRNA\t2\t306\t.\t+\t.\tID=t;Parent=g\n")
    with pytest.raises(ValueError, match="Conflicting transcript ID"):
        load_sources(config["oriongeno"], config["evidence"], candidates=[AnnotationInputSpec(candidate, "Tool")], full=True)
    candidate.write_text("chr1\tT\tmRNA\t1\t306\t.\t+\t.\tID=a;Parent=g\n"
                         "chr1\tT\tmRNA\t1\t306\t.\t+\t.\tID=b;Parent=g\n"
                         "chr1\tT\texon\t1\t306\t.\t+\t.\tParent=a,b\n"
                         "chr1\tT\tCDS\t1\t306\t.\t+\t0\tID=shared;Parent=a,b\n")
    sources = load_sources(config["oriongeno"], config["evidence"], candidates=[AnnotationInputSpec(candidate, "Tool")], full=True)
    annotation = sources[-1].annotation
    left, right = annotation.transcripts["a"], annotation.transcripts["b"]
    assert left.cds_segments == right.cds_segments
    assert not left.record_indices & right.record_indices
    assert len(prediction_queries(sources)) == 3


def test_dropping_shared_child_sibling_preserves_retained_cds(tmp_path, stub_protein_tools):
    config = fixture_inputs(tmp_path)
    path = tmp_path / "shared.gff"
    path.write_text("chr1\tT\tmRNA\t1\t306\t.\t+\t.\tID=a;Parent=g\n"
                    "chr1\tT\tmRNA\t1\t306\t.\t+\t.\tID=b;Parent=g\n"
                    "chr1\tT\texon\t1\t306\t.\t+\t.\tParent=a,b\n"
                    "chr1\tT\tCDS\t1\t306\t.\t+\t0\tID=shared;Parent=a,b\n")
    request = full_request(tmp_path, config, [("Tool", path)])
    merge_annotation_files(request)
    output = read_annotation(request.outputs.output_path)
    coding = [model for model in output.transcripts.values() if model.cds_segments]
    assert len(coding) == 1
    assert len(coding[0].cds_segments) == 1
    assert "\tTool\tCDS\t1\t306\t" in request.outputs.output_path.read_text()


@pytest.mark.parametrize("with_exon", [False, True])
def test_gtf_without_transcript_container_has_valid_output_parents(tmp_path, stub_protein_tools, with_exon):
    config = fixture_inputs(tmp_path)
    path = tmp_path / "minimal.gtf"
    path.write_text('chr1\tT\tCDS\t1\t306\t.\t+\t0\tgene_id "g"; transcript_id "external";\n' + (
        'chr1\tT\texon\t1\t306\t.\t+\t.\tgene_id "g"; transcript_id "external";\n' if with_exon else ""
    ))
    request = full_request(tmp_path, config, [("Tool", path)])
    merge_annotation_files(request)
    output = read_annotation(request.outputs.output_path)
    coding = [model for model in output.transcripts.values() if model.cds_segments]
    assert len(coding) == 1
    assert coding[0].transcript_id.endswith("external")
    assert coding[0].exon_segments == [("chr1", "+", 1, 306)]
    records = [output.records[index] for index in sorted(coding[0].record_indices)]
    assert records[0].fields[2] == "mRNA"
    assert any(record.fields[2] == "CDS" for record in records)


def test_full_project_labels_cover_candidate_sources_and_deduplicate_cds(tmp_path, stub_protein_tools, monkeypatch):
    fixture = annotated_assembly(tmp_path)
    primary = Path(fixture["spec"]["oriongeno"])
    original = primary.read_text()
    # Keep correct predictions in primary, incorrect ones in the external tool.
    primary.write_text("\n".join(line for line in original.splitlines() if "Parent=n" not in line and "ID=n" not in line) + "\n")
    candidate = tmp_path / "candidate.gff"
    candidate.write_text("\n".join(line for line in original.splitlines() if "Parent=n" in line or "ID=n" in line) + "\n")
    value = json.loads(fixture["document"].read_text())
    value["candidate_processing"] = "full"
    value["assemblies"][0]["candidate_annotations"] = [{"label": "OtherTool", "path": candidate.name}]
    fixture["document"].write_text(json.dumps(value))
    assembly = load_manifest(fixture["document"])[0]
    assert assembly["fingerprints"][str(candidate)] == _sha256_file(candidate)
    config = workflow_config(assembly, tmp_path / "run", 1, "auto", None)
    assert config["evidence_merge"]["candidate_processing"] == "full"
    pwm, qc, rna = tmp_path / "pwm", tmp_path / "qc.tsv", tmp_path / "rna.gtf"
    pwm.write_text("zoeHMM\n")
    qc.write_text("transcript_id\tconfidence\tintron_count\n" + "".join(f"p{i}\tunscored\t0\n" for i in range(36)))
    rna.write_text("")
    spec = dict(fixture["spec"], candidate_annotations=[f"OtherTool={candidate}"], policy={"candidate_processing": "full"},
                pwm=str(pwm), splice_qc_scores=str(qc), samples=[{"gtf": str(rna), "junctions": []}])
    manifest = preparation.prepare_features(spec, fixture["features"], fixture["completion"])
    assert manifest["reference_labels_read"] is False
    assert assembly["reference"] not in manifest["inputs"]
    rows = build_labels("donor", assembly["reference"], spec, fixture["features"])
    assert {row["label"] for row in rows if row["source_label"] == "OrionGeno"} == {1}
    assert {row["label"] for row in rows if row["source_label"] == "OtherTool"} == {0}
    assign_splits(rows, 17)
    reports = fit_models(rows, ["Linear", "Nonlinear"], tmp_path, 17)
    assert "validation_by_source" in reports["Linear"]
    with (tmp_path / "linear.pkl").open("rb") as stream:
        assert pickle.load(stream)["training_prediction_scope"] == "all_predictions"
    fixture.update(spec=spec, assembly=assembly)
    # Existing project orchestration must retain and publish the extra sources.
    mock_preparation(monkeypatch, {"donor": fixture})
    version = run_project(project_args(tmp_path / "project", fixture["document"]), [assembly])
    exported = list(csv.DictReader((version / "labels_features.tsv").open(), delimiter="\t"))
    assert {row["source_label"] for row in exported} == {"OrionGeno", "OtherTool"}
    assert json.loads((version / "annotation.linear.json").read_text())["evidence_merge"]["candidate_processing"] == "full"


@pytest.mark.skipif(
    os.name == "nt" or not all(shutil.which(name) for name in (
        "snakemake", "diamond", "gffread", "gffcompare", "trmap", "miniprot", "samtools", "stringtie", "blastp", "makeblastdb",
    )), reason="requires Linux evidence-workflow tools",
)
def test_full_candidate_project_train_update_and_annotation_with_real_tools(tmp_path):
    fixture = annotated_assembly(tmp_path / "inputs", "donor_a")
    assembly = fixture["assembly"]
    demo = Path(__file__).resolve().parents[1] / "examples/bam_protein/inputs"
    raw = Path(assembly["oriongeno_gff"])
    text = raw.read_text()
    candidate = raw.parent / "other.gff"
    candidate_lines, primary_lines = [], []
    for line in text.splitlines():
        number = int(line.split("\t", 1)[0][1:])
        if number % 2:
            candidate_lines.append(line.replace(f"ID=p{number};", f"ID=p{number-1};")
                                   .replace(f"ID=n{number};", f"ID=n{number-1};")
                                   .replace(f"Parent=p{number}", f"Parent=p{number-1}")
                                   .replace(f"Parent=n{number}", f"Parent=n{number-1}"))
        else:
            primary_lines.append(line)
    candidate_lines.extend(line.replace("ID=p0;", "ID=copy_p0;").replace("Parent=p0", "Parent=copy_p0")
                           for line in primary_lines if "ID=p0;" in line or "Parent=p0" in line)
    demo_annotation = read_annotation(demo / "oriongeno.gff3")
    spliced = next(model for model in demo_annotation.transcripts.values() if len(model.cds_segments) > 1)
    for index in sorted(spliced.record_indices):
        fields = list(demo_annotation.records[index].fields)
        fields[8] = rewrite_attributes(fields[8], id_prefix="copy_demo", source_label="OtherTool")
        candidate_lines.append("\t".join(fields))
    candidate.write_text("\n".join(candidate_lines) + "\n")
    raw.write_bytes((demo / "oriongeno.gff3").read_bytes() + b"\n" + (
        "\n".join(primary_lines) + "\n"
    ).encode())
    genome = Path(assembly["genome"])
    genome.write_bytes((demo / "genome.fna").read_bytes() + b"\n" + genome.read_bytes())
    Path(assembly["proteins"]).write_bytes((demo / "proteins.faa").read_bytes())
    Path(assembly["rnaseq_list"]).write_text(f"{demo / 'rnaseq.bam'} bam\n")
    value = json.loads(fixture["document"].read_text())
    value["candidate_processing"] = "full"
    value["assemblies"][0]["candidate_annotations"] = [{"label": "OtherTool", "path": candidate.name}]
    fixture["document"].write_text(json.dumps(value))
    project = tmp_path / "project"
    def execute(command):
        result = subprocess.run(command, text=True, capture_output=True)
        assert result.returncode == 0, result.stdout[-14000:] + result.stderr[-14000:]
    execute([sys.executable, "-B", "-m", "oriongeno", "project-train", "--manifest", str(fixture["document"]), "--project", str(project), "--cores", "2"])
    first = project / "versions/v0001"
    preserved = {path.name: _sha256_file(path) for path in first.iterdir()}
    value["assemblies"][0]["id"] = "donor_b"
    additional = candidate.parent / "additional.json"
    additional.write_text(json.dumps(value))
    execute([sys.executable, "-B", "-m", "oriongeno", "project-update", "--manifest", str(additional), "--project", str(project), "--cores", "2"])
    registry = json.loads((project / "project.json").read_text())
    assert registry["current_version"] == "v0002"
    assert len(registry["assemblies"]) == 2
    assert preserved == {path.name: _sha256_file(path) for path in first.iterdir()}
    old = json.loads((first / "split_links.json").read_text())
    current = project / "versions/v0002"
    new = json.loads((current / "split_links.json").read_text())
    assert all(new[key] == split for key, split in old.items())
    with (current / "labels_features.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert sum(row["label"] == "1" for row in rows) == 72
    assert sum(row["label"] == "0" for row in rows) == 72
    assert sum(row["reason"] == "duplicate_raw_cds" and row["transcript_id"] == "copy_p0" for row in rows) == 2
    assert {row["source_label"] for row in rows} == {"OrionGeno", "OtherTool"}
    metadata = json.loads((current / "training_manifest.json").read_text())
    assert all(item["reference_labels_read_by_features"] is False for item in metadata["feature_products"])
    for mode in ("linear", "nonlinear"):
        assert (current / f"{mode}.pkl").is_file()
    completion = json.loads((project / "runs/donor_a/merge_features/completion.json").read_text())
    copied = [query for query, info in completion["prediction_queries"].items()
              if info["source_label"] == "OtherTool" and info["transcript_id"].startswith("copy_demo_")]
    assert len(copied) == 1
    assert int(completion["prediction_splice_qc"][copied[0]]["intron_count"]) > 0
    config = json.loads((project / "runs/donor_a/config.json").read_text())
    config["evidence_merge"].update(mode="Linear", merge_model=str(current / "linear.pkl"))
    assert assembly["reference"] not in json.dumps(config)
    target = tmp_path / "annotation.json"
    target.write_text(json.dumps(config))
    execute([sys.executable, "-B", "-m", "snakemake", "--snakefile", "workflow/Snakefile", "--configfile", str(target), "--cores", "2"])
    run_manifest = json.loads((project / "runs/donor_a/results/oriongeno_evidence.merged.gff.run_manifest.json").read_text())
    assert run_manifest["parameters"]["learned_selector"]["model_training_scope"] == "all_predictions"
    assert run_manifest["parameters"]["learned_selector"]["reference_labels_read"] is False
