from __future__ import annotations

import os
from pathlib import Path

from workflow.lib.workflow_config import (
    build_config_report,
    resolve_config_paths,
    validate_config,
)


def test_pwm_scoring_does_not_expose_a_selector() -> None:
    report = build_config_report({})
    assert "splice_scorer" not in report["external_evidence"]
    assert "splice_scorer" not in report["oriongeno_splice_qc"]
    template = Path(__file__).resolve().parents[1] / "workflow/config/evidence_merge.yaml"
    assert "splice_scorer:" not in template.read_text()


def test_resolve_config_paths_uses_base_dir_and_preserves_absolute_paths(tmp_path):
    base_dir = tmp_path / "run"
    absolute_checkpoint = tmp_path / "models" / "checkpoint"
    config = {
        "base_dir": os.fspath(base_dir),
        "workflow_report": "logs/workflow.json",
        "benchmark_scan_dirs": ["logs/evidence", "s3://bucket/benchmarks"],
        "diagnostic_log_dirs": ["logs", os.fspath(tmp_path / "shared-logs")],
        "genome": "inputs/genome.fna",
        "checkpoint": os.fspath(absolute_checkpoint),
        "prediction": {"work_dir": "work/oriongeno"},
        "external_evidence": {
            "work_dir": "work/evidence",
            "rnaseq_list": "inputs/rnaseq.list",
            "proteins": "inputs/proteins.faa",
            "output_gff": "results/evidence.gff",
        },
        "oriongeno_splice_qc": {
            "scores": "logs/splice.tsv",
            "hmm": "models/splice.pwm",
        },
        "evidence_merge": {
            "decision_summary": "results/decision.tsv",
            "provenance_tsv": "results/provenance.tsv",
            "run_manifest": "results/run-manifest.json",
            "splice_qc_scores": "logs/splice.tsv",
        },
        "merged_output": "results/merged.gff",
    }

    assert resolve_config_paths(config) == []

    resolved_base = os.path.abspath(base_dir)
    assert config["base_dir"] == resolved_base
    assert config["genome"] == os.path.join(resolved_base, "inputs", "genome.fna")
    assert config["checkpoint"] == os.fspath(absolute_checkpoint)
    assert config["workflow_report"] == os.path.join(resolved_base, "logs", "workflow.json")
    assert config["benchmark_scan_dirs"] == [
        os.path.join(resolved_base, "logs", "evidence"),
        "s3://bucket/benchmarks",
    ]
    assert config["diagnostic_log_dirs"][1] == os.fspath(tmp_path / "shared-logs")
    assert config["prediction"]["work_dir"] == os.path.join(resolved_base, "work", "oriongeno")
    assert config["external_evidence"]["output_gff"] == os.path.join(
        resolved_base, "results", "evidence.gff"
    )
    assert config["oriongeno_splice_qc"]["hmm"] == os.path.join(
        resolved_base, "models", "splice.pwm"
    )
    assert config["evidence_merge"]["decision_summary"] == os.path.join(
        resolved_base, "results", "decision.tsv"
    )
    assert config["evidence_merge"]["provenance_tsv"] == os.path.join(
        resolved_base, "results", "provenance.tsv"
    )
    assert config["evidence_merge"]["run_manifest"] == os.path.join(
        resolved_base, "results", "run-manifest.json"
    )


def test_resolve_config_paths_handles_annotation_source_forms(tmp_path):
    base_dir = os.path.abspath(tmp_path / "run")
    absolute_annotation = os.fspath(tmp_path / "absolute.gtf")
    config = {
        "base_dir": base_dir,
        "evidence_merge": {
            "trusted_annotations": [
                "ANNOTATION_A=annotations/annotation_a.gtf",
                absolute_annotation,
                "REMOTE=s3://bucket/annotation.gtf",
                {"label": "ANNOTATION_B", "path": "annotations/annotation_b.gtf"},
            ],
            "rna_junction_stats": ["RNA1=stats/tissue1.junctions.tsv"],
        },
    }

    assert resolve_config_paths(config) == []

    sources = config["evidence_merge"]["trusted_annotations"]
    assert sources[0] == (
        f"ANNOTATION_A={os.path.join(base_dir, 'annotations', 'annotation_a.gtf')}"
    )
    assert sources[1] == absolute_annotation
    assert sources[2] == "REMOTE=s3://bucket/annotation.gtf"
    assert sources[3] == {
        "label": "ANNOTATION_B",
        "path": os.path.join(base_dir, "annotations", "annotation_b.gtf"),
    }
    assert config["evidence_merge"]["rna_junction_stats"] == [
        f"RNA1={os.path.join(base_dir, 'stats', 'tissue1.junctions.tsv')}"
    ]


def test_resolve_config_paths_is_optional_idempotent_and_reported(tmp_path):
    legacy_config = {"genome": "data/genome.fna"}
    assert resolve_config_paths(legacy_config) == []
    assert legacy_config["genome"] == "data/genome.fna"

    config = {
        "base_dir": os.fspath(tmp_path),
        "genome": "data/genome.fna",
    }
    assert resolve_config_paths(config) == []
    first_resolution = config["genome"]
    assert resolve_config_paths(config) == []
    assert config["genome"] == first_resolution

    report = build_config_report(config)
    assert "schema_version" not in report
    assert report["base_dir"] == os.path.abspath(tmp_path)
    assert report["evidence_merge"]["mode"] == "Original"


def test_validate_config_rejects_removed_merge_mode_names():
    for mode in ("decision", "conservative"):
        errors = validate_config(
            {
                "oriongeno_gff": "oriongeno.gff",
                "merged_output": "merged.gff",
                "evidence_merge": {"mode": mode},
            }
        )
        assert ("evidence_merge.mode must be one of: Linear, Nonlinear, Original.") in errors


def test_resolve_config_paths_rejects_invalid_base_dir():
    assert resolve_config_paths({"base_dir": 123}) == ["base_dir must be a filesystem path string."]
    assert resolve_config_paths({"base_dir": "s3://bucket/run"}) == [
        "base_dir must be a local filesystem path, not a remote URI."
    ]


def test_native_evidence_parameters_are_validated(tmp_path):
    config = {
        "base_dir": str(tmp_path),
        "threads": 4,
        "diagnostic_tail_lines": 20,
        "enable_oriongeno_prediction": False,
        "enable_external_evidence_run": True,
        "validate_input_files": False,
        "genome": "genome.fa",
        "oriongeno_gff": "unused.gff",
        "merged_output": "final.gff",
        "oriongeno_splice_qc": {"enabled": False},
        "external_evidence": {
            "rnaseq_list": "reads.list",
            "lncrna_min_tpm": 0.5,
            "min_protein_length": 75,
            "splice_exon_bases": 3,
        },
        "evidence_merge": {},
    }

    assert resolve_config_paths(config) == []
    assert validate_config(config) == []


def test_native_evidence_rejects_invalid_biological_parameters():
    errors = validate_config(
        {
            "threads": 4,
            "diagnostic_tail_lines": 20,
            "enable_oriongeno_prediction": False,
            "enable_external_evidence_run": True,
            "genome": "genome.fa",
            "oriongeno_gff": "unused.gff",
            "merged_output": "final.gff",
            "oriongeno_splice_qc": {"enabled": False},
            "external_evidence": {
                "rnaseq_list": "reads.list",
                "lncrna_min_tpm": "invalid",
                "min_protein_length": 0,
                "splice_exon_bases": 0,
            },
            "evidence_merge": {},
        }
    )
    joined = "\n".join(errors)
    assert "external_evidence.lncrna_min_tpm must be a non-negative number" in joined
    assert "external_evidence.min_protein_length must be a positive integer" in joined
    assert "external_evidence.splice_exon_bases must be a positive integer" in joined


def test_oriongeno_model_qc_parameters_are_validated_and_reported():
    config = {
        "threads": 4,
        "diagnostic_tail_lines": 20,
        "enable_oriongeno_prediction": False,
        "enable_external_evidence_run": False,
        "genome": "genome.fa",
        "oriongeno_gff": "oriongeno.gff",
        "evidence_gff": "evidence.gff",
        "merged_output": "final.gff",
        "oriongeno_splice_qc": {"enabled": False},
        "oriongeno_model_qc": {
            "enabled": True,
            "min_cds_nt": 61,
            "require_start_codon": True,
            "require_stop_codon": True,
            "repair_with_evidence": True,
            "drop_unrepaired": True,
            "replacement_min_overlap": 0.8,
        },
        "evidence_merge": {"mode": "Linear", "merge_model": "model.pkl", "merge_features": "features.tsv"},
    }

    assert validate_config(config) == []
    report = build_config_report(config)
    assert report["enabled_stages"]["oriongeno_model_qc"] is True
    assert report["oriongeno_model_qc"]["min_cds_nt"] == 61
    assert report["oriongeno_model_qc"]["repair_with_evidence"] is True

    config["oriongeno_model_qc"]["min_cds_nt"] = 0
    config["oriongeno_model_qc"]["replacement_min_overlap"] = 1.5
    joined = "\n".join(validate_config(config))
    assert "oriongeno_model_qc.min_cds_nt must be a positive integer" in joined
    assert "oriongeno_model_qc.replacement_min_overlap must be a number between 0 and 1" in joined
