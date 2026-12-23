"""Automatic feature preparation uses current inputs and real tool interfaces."""

import csv
import json
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from oriongeno import model_packages
from oriongeno.merge import (
    MergeInputs,
    MergeOutputs,
    MergePolicy,
    MergeRequest,
    OrionGenoCodingQc,
    merge_annotation_files,
)
from oriongeno.merge.models import AnnotationInputSpec
from oriongeno.merge_features.prepare import prepare_features
from oriongeno.merge_features.rna import extract_rna
from workflow.lib.learned_inputs import configure_learned_inputs


def fixture_inputs(tmp_path):
    codons = "GCTTGTGATGAATTTGGTCATATTAAACTTATGAATCCTCAACGTTCTACTGTTTGGTAT"
    cds = "ATG" + codons * 5 + "TAA"
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr1\n" + cds + "\n")
    raw = tmp_path / "raw.gff"
    raw.write_text(
        "##gff-version 3\n"
        + f"chr1\tOrionGeno\tmRNA\t1\t{len(cds)}\t.\t+\t.\tID=t;Parent=g\n"
        + f"chr1\tOrionGeno\texon\t1\t{len(cds)}\t.\t+\t.\tParent=t\n"
        + f"chr1\tOrionGeno\tCDS\t1\t{len(cds)}\t.\t+\t0\tParent=t\n"
    )
    evidence = tmp_path / "evidence.gff"
    evidence.write_text("##gff-version 3\n")
    gtf = tmp_path / "rna.gtf"
    gtf.write_text(
        f'chr1\tRNA\ttranscript\t1\t{len(cds)}\t.\t+\t.\tgene_id "r"; transcript_id "r"; TPM "8";\n'
        + f'chr1\tRNA\texon\t1\t{len(cds)}\t.\t+\t.\tgene_id "r"; transcript_id "r";\n'
    )
    bed = tmp_path / "junctions.bed"
    bed.write_text("")
    pwm = tmp_path / "splice.pwm"
    pwm.write_text("zoeHMM\n")
    qc = tmp_path / "qc.tsv"
    qc.write_text("transcript_id\tconfidence\tintron_count\n" + "t\tunscored\t0\n")
    proteins = tmp_path / "proteins.fa"
    proteins.write_text(">homolog\nM" + "ACDEFGHIKLMNPQRSTVWY" * 5 + "\n")
    return {
        "oriongeno": str(raw),
        "evidence": str(evidence),
        "genome": str(genome),
        "proteins": str(proteins),
        "pwm": str(pwm),
        "splice_qc_scores": str(qc),
        "samples": [{"gtf": str(gtf), "junctions": [str(bed)]}],
        "rna_transcripts": [f"RNA={gtf}"],
        "protein_alignments": [],
        "coding_qc": {"enabled": True},
        "policy": {},
    }


def test_workflow_resolves_assets_and_enables_qc_without_mutating_input(tmp_path):
    config = {"merged_output": str(tmp_path / "merged.gff"), "evidence_merge": {"mode": "linear"}}
    resolved = configure_learned_inputs(config)
    assert config["evidence_merge"] == {"mode": "linear"}
    assert resolved["oriongeno_model_qc"]["enabled"]
    assert Path(resolved["evidence_merge"]["merge_model"]).is_file()
    assert resolved["evidence_merge"]["_auto_merge_features"]
    custom = {
        "evidence_merge": {
            "mode": "Nonlinear",
            "merge_features": "custom.tsv",
            "merge_model": "custom.pkl",
        }
    }
    assert configure_learned_inputs(custom)["evidence_merge"] == custom["evidence_merge"]


@pytest.mark.skipif(
    not shutil.which("diamond") or not shutil.which("gffread"),
    reason="requires DIAMOND and gffread",
)
@pytest.mark.parametrize("mode", ["Linear", "Nonlinear"])
def test_prepare_and_merge_with_packaged_classifier(tmp_path, mode):
    config = fixture_inputs(tmp_path)
    features, manifest = tmp_path / "features.tsv", tmp_path / "completion.json"
    result = prepare_features(config, features, manifest)
    assert result["reference_labels_read"] is False
    assert result["rows"] == 1
    assert result["protein_search_status"]["t"] == "searched_hit"
    with features.open() as stream:
        row = next(csv.DictReader(stream, delimiter="\t"))
    assert len(row) == 54
    assert float(row["rna_stranded_cds_coverage_max"]) == 1
    assert float(row["rna_stranded_weighted_log_tpm_max"]) == pytest.approx(math.log1p(8))
    assert row["junction_seen_fraction"] == ""
    assert row["pwm_minimum"] == ""
    model = Path(model_packages.__file__).parent / f"merge_{mode.lower()}.pkl"
    request = MergeRequest(
        MergeInputs(
            config["oriongeno"],
            config["evidence"],
            coding_qc_genome_path=config["genome"],
            merge_model_path=model,
            merge_features_path=features,
            rna_transcripts=[AnnotationInputSpec(config["samples"][0]["gtf"], "RNA")],
            splice_qc_scores_path=config["splice_qc_scores"],
        ),
        MergeOutputs(tmp_path / "merged.gff"),
        MergePolicy(mode=mode, oriongeno_coding_qc=OrionGenoCodingQc(enabled=True)),
    )
    summary = merge_annotation_files(request)
    assert summary["merge_mode"] == mode
    assert (
        json.loads((tmp_path / "merged.gff.run_manifest.json").read_text())["parameters"][
            "learned_selector"
        ]["reference_labels_read"]
        is False
    )


def test_rna_junction_coordinates_and_mixed_libraries(tmp_path):
    raw = tmp_path / "raw.gff"
    raw.write_text(
        "chr1\tO\texon\t1\t9\t.\t-\t.\tParent=t\n"
        "chr1\tO\texon\t20\t28\t.\t-\t.\tParent=t\n"
        "chr1\tO\tCDS\t1\t9\t.\t-\t0\tParent=t\n"
        "chr1\tO\tCDS\t20\t28\t.\t-\t0\tParent=t\n"
    )
    gtf = tmp_path / "sample.gtf"
    gtf.write_text(
        'chr1\tR\ttranscript\t1\t28\t.\t-\t.\ttranscript_id "r"; TPM "4";\n'
        'chr1\tR\texon\t1\t9\t.\t-\t.\ttranscript_id "r";\n'
        'chr1\tR\texon\t20\t28\t.\t-\t.\ttranscript_id "r";\n'
    )
    short, long = tmp_path / "short.bed", tmp_path / "long.bed"
    short.write_text("chr1\t9\t19\tj\t2\t-\nchr1\t9\t19\tj\t50\t+\n")
    long.write_text("chr1\t9\t19\tj\t3\t-\n")
    row = extract_rna(raw, [{"gtf": str(gtf), "junctions": [str(short), str(long)]}])["t"]
    assert row["junction_total_reads_min"] == 5
    assert row["junction_sample_breadth_min"] == 1
    assert row["rna_sample_count"] == 1
    assert row["rna_stranded_full_chain_log_tpm_max"] == pytest.approx(math.log1p(4))
    missing = extract_rna(raw, [{"gtf": str(gtf), "junctions": []}])["t"]
    assert missing["junction_total_reads_min"] == ""
    assert missing["rna_stranded_cds_coverage_max"] == 1


def test_feature_outputs_cannot_overwrite_input(tmp_path):
    config = fixture_inputs(tmp_path)
    before = Path(config["oriongeno"]).read_bytes()
    with pytest.raises(ValueError, match="overwrite inputs"):
        prepare_features(config, config["oriongeno"], tmp_path / "completion.json")
    assert Path(config["oriongeno"]).read_bytes() == before


@pytest.mark.skipif(not shutil.which("snakemake"), reason="requires Snakemake")
@pytest.mark.parametrize("mode,label", [(None, ""), ("Linear", " brain"), ("Nonlinear", " brain")])
def test_snakemake_builds_learned_dag_from_raw_inputs(tmp_path, mode, label):
    inputs = fixture_inputs(tmp_path)
    reads = tmp_path / "reads.fq"
    reads.write_text("@r\nATGGCC\n+\nIIIIII\n")
    rna_list = tmp_path / "rna.list"
    rna_list.write_text(f"{reads} fastq{label}\n")
    checkpoint = tmp_path / "checkpoint"
    checkpoint.mkdir()
    (checkpoint / "config.json").write_text("{}")
    (checkpoint / "pytorch_model.bin").write_bytes(b"dry-run weights")
    config = {
        "base_dir": str(tmp_path / "run"),
        "validate_input_files": True,
        "genome": inputs["genome"],
        "checkpoint": str(checkpoint),
        "merged_output": "results/example.gff3",
        "external_evidence": {"rnaseq_list": str(rna_list), "proteins": inputs["proteins"]},
    }
    if mode is not None:
        config["evidence_merge"] = {"mode": mode}
    path = tmp_path / "config.json"
    path.write_text(json.dumps(config))
    result = subprocess.run(
        ["snakemake", "-s", "workflow/Snakefile", "--configfile", str(path), "--cores", "1", "-n", "-p"],
        cwd=Path(__file__).resolve().parents[1],
        text=True,
        capture_output=True,
        timeout=90,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    plan = result.stdout + result.stderr
    assert "oriongeno_merge_features" in plan
    assert ("example.global.gff3" in plan) == bool(label)
    assert ("global_merge_oriongeno_evidence" in plan) == bool(label)
    support_args = [line.split("--tissue-support ", 1)[1].split()[0]
                    for line in plan.splitlines() if "--tissue-support " in line]
    assert len(support_args) == (2 if label else 0)
    if label:
        assert sum("/global/" in path for path in support_args) == 1
    assert ("merge_features/global/features.tsv" in plan) == bool(label)
    assert "global_oriongeno_predict" not in plan.split()
    assert "global_oriongeno_evidence_protein_alignment" not in plan
    assert "global_oriongeno_evidence_transcript_merge" not in plan
    if mode is None:
        assert "merge_nonlinear.pkl" in plan


@pytest.mark.skipif(sys.platform == "win32", reason="Snakemake shell requires bash")
@pytest.mark.parametrize("source", ["proteins", "swissprot", "downloaded"])
def test_workflow_passes_the_resolved_protein_source_to_features(tmp_path, source):
    pytest.importorskip("snakemake")
    inputs = fixture_inputs(tmp_path)
    reads = tmp_path / "reads.fq"
    reads.write_text("@r\nATGGCC\n+\nIIIIII\n")
    rna_list = tmp_path / "rna.list"
    rna_list.write_text(f"{reads} fastq\n")
    output = tmp_path / "run"
    evidence = {"rnaseq_list": str(rna_list), "proteins": "", "swissprot": ""}
    if source != "downloaded":
        evidence[source] = inputs["proteins"]
    if source == "proteins":
        # Explicit homologous proteins retain priority over SwissProt.
        swissprot = tmp_path / "swissprot.fa"
        swissprot.write_text(Path(inputs["proteins"]).read_text())
        evidence["swissprot"] = str(swissprot)
    config = {
        "base_dir": str(output),
        "validate_input_files": True,
        "genome": inputs["genome"],
        "enable_oriongeno_prediction": False,
        "oriongeno_gff": inputs["oriongeno"],
        "external_evidence": evidence,
    }
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps(config))
    target = output / "work/merge_features/preparation.json"
    root = Path(__file__).resolve().parents[1]
    result = subprocess.run(
        [sys.executable, "-m", "snakemake", "-s", str(root / "workflow/Snakefile"),
         "--configfile", str(config_path), "--cores", "1", str(target)],
        cwd=tmp_path, text=True, capture_output=True, timeout=90,
        env=dict(os.environ, PYTHONPATH=os.pathsep.join(filter(None, (
            str(root), os.environ.get("PYTHONPATH"),
        )))),
    )
    assert result.returncode == 0, result.stdout + result.stderr
    spec = json.loads(target.read_text())
    expected = (output / "work/evidence/uniprot_sprot.fasta"
                if source == "downloaded" else Path(inputs["proteins"]))
    assert Path(spec["proteins"]) == expected
    from oriongeno.merge_features.prepare import input_paths

    assert str(expected) in input_paths(spec)


@pytest.mark.skipif(not shutil.which("diamond") or not shutil.which("gffread"),
                    reason="requires DIAMOND and gffread")
@pytest.mark.parametrize("full", [False, True])
def test_rna_and_policy_changes_reuse_protein_features(tmp_path, monkeypatch, full):
    from oriongeno.merge_features import protein

    config = fixture_inputs(tmp_path)
    if full:
        config["policy"]["candidate_processing"] = "full"
    features, manifest = tmp_path / "features.tsv", tmp_path / "completion.json"
    prepare_features(config, features, manifest)
    original = features.read_bytes()
    cached = tmp_path / "protein/protein_features.json"
    stamp = cached.stat().st_mtime_ns

    def unexpected(*args):
        pytest.fail("Unchanged protein inputs must not rerun translation or DIAMOND")
    monkeypatch.setattr(protein, "execute", unexpected)
    rna = Path(config["samples"][0]["gtf"])
    rna.write_text(rna.read_text().replace('TPM "8"', 'TPM "16"'))
    config["policy"]["decision_min_score"] = 3
    prepare_features(config, features, manifest)
    assert features.read_bytes() != original
    assert cached.stat().st_mtime_ns == stamp
    with features.open() as stream:
        row = next(csv.DictReader(stream, delimiter="\t"))
    assert float(row["rna_stranded_weighted_log_tpm_max"]) == pytest.approx(math.log1p(16))
