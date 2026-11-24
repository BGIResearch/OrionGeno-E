"""Supervised project training, leakage boundaries, update safety and model reuse."""

import csv
import json
import os
import pickle
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from merge_fixtures import make_learned_request
from oriongeno import cli
from oriongeno.merge import MergeInputs, MergeOutputs, MergePolicy, MergeRequest, OrionGenoCodingQc, merge_annotation_files
from oriongeno.merge.learned_schema import FEATURE_COLUMNS
from oriongeno.merge.provenance import _sha256_file
from oriongeno.project_training import runner
from oriongeno.project_training.cli import build_parser
from oriongeno.project_training.labels import build_labels
from oriongeno.project_training.manifest import load_manifest
from oriongeno.project_training.training import assign_splits, fit_models


def annotated_assembly(directory, identifier="donor", count=36):
    directory.mkdir(parents=True, exist_ok=True)
    genome, raw, reference = [], [], []
    codons = ["GCT", "GAT", "TGT", "TTT"]
    for number in range(count):
        variable = "".join(codons[(number // (4 ** i)) % 4] for i in range(4))
        sequence = "ATG" + "GCT" * 4 + "ATG" + variable + "GAA" * 30 + "TAA"
        chrom = f"c{number}"
        genome.append(f">{chrom}\n{sequence}\n")
        for tid, start, output in ((f"p{number}", 1, raw), (f"n{number}", 16, raw), (f"r{number}", 1, reference)):
            output.extend([
                f"{chrom}\tfixture\tmRNA\t{start}\t{len(sequence)}\t.\t+\t.\tID={tid};Parent=g{number}\n",
                f"{chrom}\tfixture\texon\t{start}\t{len(sequence)}\t.\t+\t.\tParent={tid}\n",
                f"{chrom}\tfixture\tCDS\t{start}\t{len(sequence)}\t.\t+\t0\tParent={tid}\n",
            ])
    paths = {name: directory / filename for name, filename in (
        ("genome", "genome.fa"), ("reference", "reference.gff"), ("oriongeno_gff", "raw.gff"),
        ("proteins", "proteins.fa"), ("rnaseq_list", "rna.list"),
    )}
    paths["genome"].write_text("".join(genome))
    paths["reference"].write_text("".join(reference))
    paths["oriongeno_gff"].write_text("".join(raw))
    paths["proteins"].write_text(">homolog\nMAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n")
    (directory / "reads.fq").write_text("@r\nATGGCT\n+\nIIIIII\n")
    paths["rnaseq_list"].write_text("reads.fq fastq\n")
    document = directory / "manifest.json"
    document.write_text(json.dumps({"assemblies": [{"id": identifier, **{k: p.name for k, p in paths.items()}}]}))
    evidence = directory / "evidence.gff"
    evidence.write_text("##gff-version 3\n")
    request = make_learned_request(MergeRequest(
        MergeInputs(paths["oriongeno_gff"], evidence, coding_qc_genome_path=paths["genome"]),
        MergeOutputs(directory / "merged.gff"),
        MergePolicy(oriongeno_coding_qc=OrionGenoCodingQc(enabled=True)),
    ))
    spec = {"genome": str(paths["genome"]), "oriongeno": str(paths["oriongeno_gff"]),
            "evidence": str(evidence), "coding_qc": {"enabled": True}}
    return {"document": document, "assembly": load_manifest(document)[0], "spec": spec,
            "features": request.inputs.merge_features_path, "completion": directory / "completion.json",
            "request": request}


def labels(fixture):
    return build_labels(fixture["assembly"]["id"], fixture["assembly"]["reference"], fixture["spec"], fixture["features"])


def test_manifest_resolves_each_rna_file_and_fingerprints_sources(tmp_path):
    fixture = annotated_assembly(tmp_path)
    item = fixture["assembly"]
    reads = str(tmp_path / "reads.fq")
    assert item["rna_samples"] == [{"tag": "fastq", "files": [reads]}]
    assert item["fingerprints"][reads] == _sha256_file(reads)
    assert item["fingerprints"][item["reference"]] == _sha256_file(item["reference"])
    config = runner.workflow_config(item, tmp_path / "project", 2, "auto", None)
    assert "reference" not in json.dumps(config)
    assert config["enable_oriongeno_prediction"] is False
    assert config["oriongeno_gff"] == item["oriongeno_gff"]


def test_project_preparation_preserves_inline_tissue_metadata(tmp_path, monkeypatch):
    from types import SimpleNamespace

    fixture = annotated_assembly(tmp_path)
    (tmp_path / "rna.list").write_text("reads.fq fastq brain\n")
    assembly = load_manifest(fixture["document"])[0]
    assert assembly["rna_samples"][0]["tissue"] == "brain"
    args = SimpleNamespace(cores=2, devices="auto", env_prefix=None, dry_run=True,
                           snakefile=Path(__file__).resolve().parents[1] / "workflow/Snakefile")
    monkeypatch.setattr(runner.subprocess, "run", lambda *a, **kw: None)
    directory = tmp_path / "prepared"
    assert runner.prepare_assembly(assembly, directory, args) is None
    assert (directory / "rnaseq.list").read_text().endswith("reads.fq fastq brain\n")


@pytest.mark.parametrize("change,message", [
    ({"id": "../escape"}, "Assembly id"),
    ({"reference": "missing.gff"}, "Missing file"),
    ({"checkpoint": "."}, "choose checkpoint or oriongeno_gff"),
    ({"unknown": 1}, "Invalid assembly fields"),
    ({"proteins": None}, "nonempty strings"),
])
def test_manifest_rejects_invalid_assemblies(tmp_path, change, message):
    fixture = annotated_assembly(tmp_path)
    value = json.loads(fixture["document"].read_text())
    value["assemblies"][0].update(change)
    fixture["document"].write_text(json.dumps(value))
    with pytest.raises(ValueError, match=message):
        load_manifest(fixture["document"])


def test_shared_checkpoint_and_mixed_existing_predictions(tmp_path):
    fixture = annotated_assembly(tmp_path)
    checkpoint = tmp_path / "weights"
    checkpoint.mkdir()
    (checkpoint / "config.json").write_text("{}")
    (checkpoint / "model.safetensors.index.json").write_text(json.dumps({"weight_map": {"a": "shard.safetensors"}}))
    (checkpoint / "shard.safetensors").write_text("weights")
    value = json.loads(fixture["document"].read_text())
    value["checkpoint"] = "weights"
    second = dict(value["assemblies"][0], id="new")
    second.pop("oriongeno_gff")
    value["assemblies"].append(second)
    fixture["document"].write_text(json.dumps(value))
    first, second = load_manifest(fixture["document"])
    assert "checkpoint" not in first
    assert second["checkpoint"] == str(checkpoint)
    assert str(checkpoint / "shard.safetensors") in second["fingerprints"]
    config = runner.workflow_config(second, tmp_path / "project", 2, "0", None)
    assert config["enable_oriongeno_prediction"]
    assert config["prediction"]["devices"] == "0"


def test_labels_are_strict_cds_matches_and_locus_mismatches(tmp_path):
    rows = labels(annotated_assembly(tmp_path))
    assert len(rows) == 72
    assert {row["label"] for row in rows if row["transcript_id"].startswith("p")} == {1}
    assert {row["label"] for row in rows if row["transcript_id"].startswith("n")} == {0}
    assert rows[0]["links"][:-1] != rows[2]["links"][:-1]


def test_partial_unannotated_and_evidence_shared_are_excluded(tmp_path):
    fixture = annotated_assembly(tmp_path)
    path = Path(fixture["assembly"]["reference"])
    text = path.read_text().replace("ID=r0;", "ID=r0;partial=true;")
    path.write_text("\n".join(line for line in text.splitlines() if not line.startswith("c1\t")) + "\n")
    evidence = Path(fixture["spec"]["evidence"])
    evidence.write_text("\n".join(line for line in Path(fixture["spec"]["oriongeno"]).read_text().splitlines()
                                  if "Parent=p2" in line) + "\n")
    rows = {row["transcript_id"]: row for row in labels(fixture)}
    assert rows["p0"]["reason"] == "ambiguous_or_incomplete_reference_locus"
    assert rows["p1"]["reason"] == "outside_reference_coding_locus"
    assert rows["p2"]["reason"] == "shared_with_raw_evidence"
    assert all(rows[tid]["label"] is None for tid in ("p0", "n0", "p1", "n1", "p2"))


@pytest.mark.parametrize("attribute", ["partial=true", "gene_biotype=pseudogene", "gene_type=processed_pseudogene", "tag=cds_start_NF"])
def test_uncertain_reference_isoforms_block_the_entire_gene(tmp_path, attribute):
    fixture = annotated_assembly(tmp_path)
    path = Path(fixture["assembly"]["reference"])
    text = path.read_text()
    extra = "\n".join(line.replace("ID=r0;", f"ID=bad;{attribute};").replace("Parent=r0", "Parent=bad")
                       for line in text.splitlines() if line.startswith("c0\t"))
    path.write_text(text + extra + "\n")
    rows = {row["transcript_id"]: row for row in labels(fixture)}
    assert rows["p0"]["label"] is None
    assert rows["n0"]["label"] is None


def test_reference_contig_mismatch_and_feature_schema_fail_early(tmp_path):
    fixture = annotated_assembly(tmp_path)
    path = Path(fixture["assembly"]["reference"])
    text = path.read_text()
    path.write_text(text.replace("c0\t", "wrong_contig\t"))
    with pytest.raises(ValueError, match="Reference contig not found"):
        labels(fixture)
    path.write_text(text)
    features = Path(fixture["features"])
    features.write_text(features.read_text().replace("protein_has_hit", "unexpected_column"))
    with pytest.raises(ValueError, match="complete merge feature schema"):
        labels(fixture)


def test_bad_reference_phase_and_ambiguous_overlapping_genes_are_excluded(tmp_path):
    fixture = annotated_assembly(tmp_path)
    path = Path(fixture["assembly"]["reference"])
    text = path.read_text()
    text = text.replace("+\t0\tParent=r0", "+\t1\tParent=r0")
    extra = "\n".join(line.replace("r1", "other").replace("g1", "other_gene")
                       for line in text.splitlines() if line.startswith("c1\t"))
    path.write_text(text + extra + "\n")
    rows = {row["transcript_id"]: row for row in labels(fixture)}
    assert rows["p0"]["label"] is None
    assert rows["p1"]["label"] is None


@pytest.mark.parametrize("strand", ["+", "-"])
def test_gtf_separate_stop_codon_matches_stop_inclusive_prediction(tmp_path, strand):
    from Bio.Seq import Seq

    fixture = annotated_assembly(tmp_path, count=1)
    sequence = "ATG" + "GCT" * 30 + "TAA"
    if strand == "-":
        sequence = str(Seq(sequence).reverse_complement())
    Path(fixture["spec"]["genome"]).write_text(f">c0\n{sequence}\n")
    end = len(sequence)
    raw = f"c0\tO\tCDS\t1\t{end}\t.\t{strand}\t0\tParent=p0\n"
    Path(fixture["spec"]["oriongeno"]).write_text(raw)
    start, finish = (1, end - 3) if strand == "+" else (4, end)
    stop_a, stop_b = (end - 2, end) if strand == "+" else (1, 3)
    Path(fixture["assembly"]["reference"]).write_text(
        f'c0\tR\tCDS\t{start}\t{finish}\t.\t{strand}\t0\tgene_id "g"; transcript_id "r";\n'
        f'c0\tR\tstop_codon\t{stop_a}\t{stop_b}\t.\t{strand}\t0\tgene_id "g"; transcript_id "r";\n'
    )
    with Path(fixture["features"]).open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        row = next(reader)
    with Path(fixture["features"]).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["transcript_id", *FEATURE_COLUMNS], delimiter="\t")
        writer.writeheader()
        writer.writerow(row)
    assert labels(fixture)[0]["label"] == 1


@pytest.mark.parametrize("strand", ["+", "-"])
def test_split_terminal_stop_across_exons_and_shared_reference_children(tmp_path, strand):
    from Bio.Seq import Seq

    fixture = annotated_assembly(tmp_path, count=1)
    coding = "ATG" + "GCT" * 30 + "TAA"
    genome = coding[:94] + "GT" + "C" * 96 + "AG" + coding[94:]
    length = len(genome)
    if strand == "-":
        genome = str(Seq(genome).reverse_complement())
    Path(fixture["spec"]["genome"]).write_text(f">c0\n{genome}\n")
    def row(feature, start, end, attributes):
        if strand == "-":
            start, end = length - end + 1, length - start + 1
        return f"c0\tfixture\t{feature}\t{start}\t{end}\t.\t{strand}\t0\t{attributes}\n"
    Path(fixture["spec"]["oriongeno"]).write_text(row("CDS", 1, 94, "Parent=p0") + row("CDS", 195, 196, "Parent=p0"))
    Path(fixture["assembly"]["reference"]).write_text(
        row("mRNA", 1, 196, "ID=r1;Parent=g") + row("mRNA", 1, 196, "ID=r2;Parent=g")
        + row("CDS", 1, 93, "Parent=r1,r2") + row("stop_codon", 94, 94, "Parent=r1,r2")
        + row("stop_codon", 195, 196, "Parent=r1,r2")
    )
    with Path(fixture["features"]).open(newline="") as stream:
        first = next(csv.DictReader(stream, delimiter="\t"))
    with Path(fixture["features"]).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["transcript_id", *FEATURE_COLUMNS], delimiter="\t")
        writer.writeheader()
        writer.writerow(first)
    assert labels(fixture)[0]["label"] == 1


def test_grouped_split_and_update_keep_genes_and_identical_assemblies_together(tmp_path):
    first = annotated_assembly(tmp_path / "a", "a")
    second = annotated_assembly(tmp_path / "b", "b")
    rows = labels(first)
    links = assign_splits(rows, 17)
    old = {row["transcript_id"]: row["split"] for row in rows}
    combined = rows + labels(second)
    updated = assign_splits(combined, 17, links)
    assert all(updated[key] == value for key, value in links.items())
    assert all(row["split"] == old[row["transcript_id"]] for row in combined)
    for number in range(36):
        assert old[f"p{number}"] == old[f"n{number}"]


def test_split_rejects_insufficient_independent_data_and_new_cross_split_links(tmp_path):
    rows = labels(annotated_assembly(tmp_path))
    with pytest.raises(ValueError, match="Insufficient independent"):
        assign_splits(rows[:2], 17)
    links = assign_splits(rows, 17)
    pair = next((left, right) for left in rows for right in rows if left["split"] != right["split"])
    extra = dict(pair[0], links=pair[0]["links"] + pair[1]["links"])
    with pytest.raises(ValueError, match="connect previous"):
        assign_splits(rows + [extra], 17, links)


@pytest.mark.parametrize("mode", ["Linear", "Nonlinear"])
def test_exported_models_load_in_existing_merge_without_reference(tmp_path, mode):
    fixture = annotated_assembly(tmp_path)
    rows = labels(fixture)
    assign_splits(rows, 17)
    report = fit_models(rows, [mode], tmp_path, 17)[mode]
    assert report["partitions"]["validation"]["f1"] > 0.9
    model_path = tmp_path / f"{mode.lower()}.pkl"
    from dataclasses import replace

    request = replace(fixture["request"], inputs=replace(fixture["request"].inputs, merge_model_path=model_path),
                      policy=replace(fixture["request"].policy, mode=mode))
    Path(fixture["assembly"]["reference"]).unlink()
    summary = merge_annotation_files(request)
    assert summary["merge_mode"] == mode
    decisions = list(csv.DictReader(Path(str(request.outputs.output_path) + ".decision.tsv").open(), delimiter="\t"))
    learned = [row for row in decisions if row["learned_eligible"] == "true"]
    assert len(learned) == 72
    assert all(row["learned_admission"] == ("select" if row["transcript_id"].startswith("p") else "drop")
               for row in learned)
    with model_path.open("rb") as stream:
        bundle = pickle.load(stream)
    assert bundle["feature_columns"] == list(FEATURE_COLUMNS)
    assert np.isfinite(bundle["calibrator"].predict([0, 0.5, 1])).all()


def project_args(project, document, command="project-train", *extra):
    return build_parser().parse_args([command, "--manifest", str(document), "--project", str(project), *extra])


def mock_preparation(monkeypatch, fixtures):
    def prepare(assembly, directory, args):
        fixture = fixtures[assembly["id"]]
        return {"spec": fixture["spec"], "features": fixture["features"], "completion": fixture["completion"]}
    monkeypatch.setattr(runner, "prepare_assembly", prepare)


def test_project_train_update_publish_immutable_versions_and_cumulative_data(tmp_path, monkeypatch):
    first = annotated_assembly(tmp_path / "a", "a")
    second = annotated_assembly(tmp_path / "b", "b")
    project = tmp_path / "project"
    mock_preparation(monkeypatch, {"a": first, "b": second})
    v1 = runner.run_project(project_args(project, first["document"]), [first["assembly"]])
    before = {path.name: path.read_bytes() for path in v1.iterdir()}
    v2 = runner.run_project(project_args(project, second["document"], "project-update"), [second["assembly"]])
    state = json.loads((project / "project.json").read_text())
    assert state["versions"] == ["v0001", "v0002"]
    assert state["current_version"] == "v0002"
    assert [assembly["id"] for assembly in state["assemblies"]] == ["a", "b"]
    assert before == {path.name: path.read_bytes() for path in v1.iterdir()}
    rows = list(csv.DictReader((v2 / "labels_features.tsv").open(), delimiter="\t"))
    assert len(rows) == 144
    for mode in ("linear", "nonlinear"):
        overlay = json.loads((v2 / f"annotation.{mode}.json").read_text())
        assert Path(overlay["evidence_merge"]["merge_model"]).is_file()
    assert not (project / ".training.lock").exists()


def test_failed_update_preserves_active_models_and_registry(tmp_path, monkeypatch):
    first = annotated_assembly(tmp_path / "a", "a")
    second = annotated_assembly(tmp_path / "b", "b")
    project = tmp_path / "project"
    mock_preparation(monkeypatch, {"a": first, "b": second})
    runner.run_project(project_args(project, first["document"]), [first["assembly"]])
    before = (project / "project.json").read_bytes()
    def fail(*args):
        raise ValueError("fitting failed")
    monkeypatch.setattr(runner, "fit_models", fail)
    with pytest.raises(ValueError, match="fitting failed"):
        runner.run_project(project_args(project, second["document"], "project-update"), [second["assembly"]])
    assert (project / "project.json").read_bytes() == before
    assert not (project / "versions" / "v0002").exists()
    assert not (project / ".training.lock").exists()


def test_updates_reject_source_changes_duplicate_ids_and_concurrent_writers(tmp_path, monkeypatch):
    fixture = annotated_assembly(tmp_path / "a", "a")
    project = tmp_path / "project"
    mock_preparation(monkeypatch, {"a": fixture})
    runner.run_project(project_args(project, fixture["document"]), [fixture["assembly"]])
    args = project_args(project, fixture["document"], "project-update")
    with pytest.raises(ValueError, match="No new assemblies"):
        runner.run_project(args, [fixture["assembly"]])
    changed = dict(fixture["assembly"], proteins="different.fa")
    with pytest.raises(ValueError, match="already exists with different"):
        runner.run_project(args, [changed])
    (project / ".training.lock").write_text("running")
    with pytest.raises(ValueError, match="locked"):
        runner.run_project(args, [fixture["assembly"]])
    (project / ".training.lock").unlink()
    (tmp_path / "a" / "reads.fq").write_text("changed reads\n")
    new = dict(fixture["assembly"], id="b")
    with pytest.raises(ValueError, match="Source inputs changed"):
        runner.run_project(args, [new])


def test_update_detects_modified_split_manifest(tmp_path, monkeypatch):
    fixture = annotated_assembly(tmp_path / "a", "a")
    project = tmp_path / "project"
    mock_preparation(monkeypatch, {"a": fixture})
    version = runner.run_project(project_args(project, fixture["document"]), [fixture["assembly"]])
    (version / "split_links.json").write_text("{}")
    with pytest.raises(ValueError, match="artifact changed"):
        runner.run_project(project_args(project, fixture["document"], "project-update"), [fixture["assembly"]])


def test_prepare_validates_completed_feature_fingerprints_and_reference_separation(tmp_path, monkeypatch):
    fixture = annotated_assembly(tmp_path / "a", "a")
    directory = tmp_path / "project" / "runs" / "a"
    feature_directory = directory / "merge_features"
    feature_directory.mkdir(parents=True)
    spec = dict(fixture["spec"], splice_qc_scores=str(tmp_path / "qc.tsv"),
                pwm=str(tmp_path / "pwm"), samples=[])
    Path(spec["splice_qc_scores"]).write_text("transcript_id\tconfidence\n")
    Path(spec["pwm"]).write_text("zoeHMM\n")
    features = feature_directory / "features.tsv"
    features.write_bytes(Path(fixture["features"]).read_bytes())
    (feature_directory / "preparation.json").write_text(json.dumps(spec))
    completion = feature_directory / "completion.json"
    def save_completion():
        completion.write_text(json.dumps({"rows": 72, "reference_labels_read": False,
            "features_sha256": _sha256_file(features),
            "inputs": {path: _sha256_file(path) for path in runner.input_paths(spec)}}))
    save_completion()
    monkeypatch.setattr(runner.subprocess, "run", lambda *a, **kw: None)
    args = project_args(tmp_path / "project", fixture["document"])
    assert runner.prepare_assembly(fixture["assembly"], directory, args)["features"] == features
    Path(spec["pwm"]).write_text("changed\n")
    with pytest.raises(ValueError, match="recorded input has changed"):
        runner.prepare_assembly(fixture["assembly"], directory, args)
    # An annotation presented as both prediction and reference must not train.
    spec["oriongeno"] = fixture["assembly"]["reference"]
    (feature_directory / "preparation.json").write_text(json.dumps(spec))
    save_completion()
    with pytest.raises(ValueError, match="also supplied as prediction/evidence"):
        runner.prepare_assembly(fixture["assembly"], directory, args)


def test_project_cli_dispatch_and_help_are_lazy(monkeypatch, capsys):
    import oriongeno.project_training.cli as project_cli

    calls = []
    monkeypatch.setattr(project_cli, "main", lambda args: calls.append(args))
    cli.main(["project-train", "--help"])
    cli.main(["project-update", "--help"])
    assert calls == [["project-train", "--help"], ["project-update", "--help"]]
    with pytest.raises(SystemExit) as error:
        project_cli.build_parser().parse_args(["project-train", "--help"])
    assert error.value.code == 0
    assert "--manifest" in capsys.readouterr().out


@pytest.mark.skipif(not shutil.which("snakemake"), reason="requires Snakemake")
def test_project_real_workflow_dry_run_does_not_publish_models(tmp_path):
    fixture = annotated_assembly(tmp_path / "a", "a")
    project = tmp_path / "project"
    result = subprocess.run([
        sys.executable, "-m", "oriongeno.project_training.cli", "project-train",
        "--manifest", str(fixture["document"]), "--project", str(project), "--cores", "1", "--dry-run",
    ], text=True, capture_output=True)
    assert result.returncode == 0, result.stdout + result.stderr
    config = json.loads((project / "runs" / "a" / "config.json").read_text())
    assert "reference" not in json.dumps(config)
    assert "oriongeno_merge_features" in result.stdout
    assert not (project / "project.json").exists()
    assert not (project / "versions").exists()


@pytest.mark.skipif(os.name == "nt" or not shutil.which("diamond") or not shutil.which("gffread"),
                    reason="requires Linux DIAMOND and gffread")
def test_real_feature_preparation_training_and_merge(tmp_path):
    from dataclasses import replace

    from oriongeno.merge.models import AnnotationInputSpec
    from oriongeno.merge_features.prepare import prepare_features

    fixture = annotated_assembly(tmp_path)
    rna = tmp_path / "rna.gtf"
    rna.write_text("".join(
        f'c{i}\tRNA\ttranscript\t1\t123\t.\t+\t.\tgene_id "rna{i}"; transcript_id "rna{i}"; TPM "8";\n'
        f'c{i}\tRNA\texon\t1\t123\t.\t+\t.\tgene_id "rna{i}"; transcript_id "rna{i}";\n'
        for i in range(36)
    ))
    pwm, qc = tmp_path / "pwm", tmp_path / "qc.tsv"
    pwm.write_text("zoeHMM\n")
    qc.write_text("transcript_id\tconfidence\tintron_count\n" + "".join(
        f"{prefix}{i}\tunscored\t0\n" for i in range(36) for prefix in ("p", "n")
    ))
    spec = dict(fixture["spec"], proteins=fixture["assembly"]["proteins"], pwm=str(pwm),
                splice_qc_scores=str(qc), samples=[{"gtf": str(rna), "junctions": []}],
                rna_transcripts=[f"RNA={rna}"], protein_alignments=[], policy={})
    completion = prepare_features(spec, fixture["features"], fixture["completion"])
    assert completion["reference_labels_read"] is False
    assert fixture["assembly"]["reference"] not in completion["inputs"]
    fixture["spec"] = spec
    rows = labels(fixture)
    assign_splits(rows, 17)
    fit_models(rows, ["Linear", "Nonlinear"], tmp_path, 17)
    for mode in ("Linear", "Nonlinear"):
        request = fixture["request"]
        request = replace(request, inputs=replace(
            request.inputs, merge_model_path=tmp_path / f"{mode.lower()}.pkl",
            rna_transcripts=[AnnotationInputSpec(str(rna), "RNA")], splice_qc_scores_path=qc,
        ), policy=replace(request.policy, mode=mode), outputs=MergeOutputs(tmp_path / f"{mode}.gff"))
        summary = merge_annotation_files(request)
        assert summary["merge_mode"] == mode


@pytest.mark.skipif(
    os.name == "nt" or not all(shutil.which(name) for name in (
        "snakemake", "diamond", "gffread", "gffcompare", "trmap", "miniprot",
        "samtools", "stringtie", "blastp", "makeblastdb",
    )), reason="requires Linux evidence-workflow tools",
)
def test_project_cli_trains_default_candidate_mode_with_real_tools(tmp_path):
    """Real BAM/protein processing plus controlled labeled loci; no mocked jobs."""
    fixture = annotated_assembly(tmp_path / "inputs", "donor_a")
    demo = Path(__file__).resolve().parents[1] / "examples" / "bam_protein" / "inputs"
    assembly = fixture["assembly"]
    for key, filename in (("genome", "genome.fna"), ("oriongeno_gff", "oriongeno.gff3")):
        target = Path(assembly[key])
        target.write_bytes((demo / filename).read_bytes() + b"\n" + target.read_bytes())
    Path(assembly["proteins"]).write_bytes((demo / "proteins.faa").read_bytes())
    Path(assembly["rnaseq_list"]).write_text(f"{demo / 'rnaseq.bam'} bam\n")
    project = tmp_path / "project"
    result = subprocess.run([
        sys.executable, "-B", "-m", "oriongeno", "project-train", "--manifest", str(fixture["document"]),
        "--project", str(project), "--cores", "2",
    ], text=True, capture_output=True)
    assert result.returncode == 0, result.stdout[-12000:] + result.stderr[-12000:]
    registry = json.loads((project / "project.json").read_text())
    assert registry["current_version"] == "v0001"
    assert len(registry["assemblies"]) == 1
    current = project / "versions" / "v0001"
    audit = list(csv.DictReader((current / "labels_features.tsv").open(), delimiter="\t"))
    assert sum(row["label"] == "1" for row in audit) == 36
    assert sum(row["label"] == "0" for row in audit) == 36
    assert any(row["reason"] == "outside_reference_coding_locus" for row in audit)
    metadata = json.loads((current / "training_manifest.json").read_text())
    assert metadata.get("candidate_processing", "rules") == "rules"
    assert all(item["reference_labels_read_by_features"] is False for item in metadata["feature_products"])
    for mode in ("linear", "nonlinear"):
        assert (current / f"{mode}.pkl").is_file()
