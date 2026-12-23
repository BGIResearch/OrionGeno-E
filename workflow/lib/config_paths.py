"""Resolve configured paths and annotation-source paths against the run directory."""

from __future__ import annotations

import os
from collections.abc import Mapping, MutableMapping
from copy import deepcopy
from pathlib import Path
from typing import Any

from workflow.lib.config_values import _is_empty, _is_remote_path

TOP_LEVEL_PATH_KEYS = (
    "env_prefix",
    "workflow_report",
    "environment_report",
    "benchmark_summary",
    "failure_diagnostics",
    "genome",
    "checkpoint",
    "oriongeno_gff",
    "oriongeno_log",
    "evidence_gff",
    "merged_output",
    "merge_summary",
    "merge_log",
    "dropped_transcripts_gff",
    "dropped_transcripts_log",
    "gold_reference_gtf",
)


TOP_LEVEL_PATH_LIST_KEYS = ("benchmark_scan_dirs", "diagnostic_log_dirs")


SECTION_PATH_KEYS = {
    "prediction": ("work_dir", "benchmark"),
    "external_evidence": (
        "work_dir",
        "log",
        "stage_log_dir",
        "rnaseq_list",
        "est",
        "proteins",
        "protein_domain_evidence",
        "cds",
        "swissprot",
        "mito_contigs",
        "extra_gff",
        "output_gff",
        "output_proteins",
        "output_transcripts",
        "pseudogene_candidates",
        "pseudogene_catalog_prefix",
        "pseudogene_dna_bam",
        "pseudogene_coding_gff",
        "summary",
    ),
    "oriongeno_splice_qc": (
        "scores",
        "summary",
        "annotated_gff",
        "log",
        "hmm",
        "training_introns",
    ),
    "evidence_merge": (
        "feature_work_dir",
        "merge_model",
        "merge_features",
        "merge_features_manifest",
        "decision_summary",
        "provenance_tsv",
        "run_manifest",
        "splice_qc_scores",
    ),
}


ANNOTATION_SOURCE_KEYS = (
    "trusted_annotations",
    "candidate_annotations",
    "utr_annotations",
    "rna_transcripts",
    "rna_junction_stats",
    "protein_alignments",
)


def global_annotation_config(config):
    """Isolate the global-only annotation while keeping the original alignment inputs."""
    branch = deepcopy(config)
    evidence = branch["external_evidence"]
    branch["_shared_evidence_dir"] = evidence["work_dir"]
    for key in ("work_dir", "stage_log_dir"):
        evidence[key] = str(Path(evidence[key]) / "global")

    for section, keys in (
        (branch, ("workflow_report", "merge_log", "merge_summary")),
        (evidence, ("output_gff", "output_proteins", "output_transcripts", "summary", "log",
                    "pseudogene_candidates", "pseudogene_catalog_prefix")),
        (branch["oriongeno_splice_qc"], ("scores", "summary", "annotated_gff", "log")),
    ):
        for key in keys:
            path = Path(section[key])
            section[key] = str(path.parent / "global" / path.name)

    output = Path(branch["merged_output"])
    branch["merged_output"] = str(output.with_suffix(".global" + (output.suffix or ".gff")))
    merge = branch["evidence_merge"]
    for key in ("decision_summary", "run_manifest", "provenance_tsv"):
        merge[key] = ""
    if merge.get("merge_features"):
        # Feature fingerprints bind each table to one annotation and its splice scores.
        feature_dir = merge.get("feature_work_dir") or Path(merge["merge_features"]).parent
        merge["feature_work_dir"] = str(Path(feature_dir) / "global")
        merge["merge_features"] = merge["merge_features_manifest"] = ""
        branch["oriongeno_splice_qc"]["enabled"] = True
    return branch


def resolve_config_paths(config: MutableMapping[str, Any]) -> list[str]:
    """Resolve configured relative paths against the optional ``base_dir``.

    Absolute filesystem paths and remote URIs are preserved. An empty or
    missing ``base_dir`` keeps the legacy Snakemake working-directory behavior.
    The mapping is updated in place so every rule consumes the same resolved
    paths, and a list is returned for parse-time configuration errors.
    """
    base_dir = config.get("base_dir")
    if _is_empty(base_dir):
        return []
    if not isinstance(base_dir, (str, os.PathLike)):
        return ["base_dir must be a filesystem path string."]

    base_dir_text = os.path.expanduser(os.fspath(base_dir))
    if _is_remote_path(base_dir_text):
        return ["base_dir must be a local filesystem path, not a remote URI."]
    resolved_base_dir = os.path.abspath(base_dir_text)
    config["base_dir"] = resolved_base_dir

    for key in TOP_LEVEL_PATH_KEYS:
        if key in config:
            config[key] = _resolve_path(config.get(key), resolved_base_dir)

    for key in TOP_LEVEL_PATH_LIST_KEYS:
        value = config.get(key)
        if isinstance(value, list):
            config[key] = [_resolve_path(item, resolved_base_dir) for item in value]

    for section_name, path_keys in SECTION_PATH_KEYS.items():
        section = config.get(section_name)
        if not isinstance(section, Mapping):
            continue
        if not isinstance(section, MutableMapping):
            section = dict(section)
            config[section_name] = section
        for key in path_keys:
            if key in section:
                section[key] = _resolve_path(section.get(key), resolved_base_dir)

    merge_config = config.get("evidence_merge")
    if isinstance(merge_config, Mapping):
        if not isinstance(merge_config, MutableMapping):
            merge_config = dict(merge_config)
            config["evidence_merge"] = merge_config
        for key in ANNOTATION_SOURCE_KEYS:
            value = merge_config.get(key)
            if isinstance(value, list):
                merge_config[key] = [
                    _resolve_annotation_source(item, resolved_base_dir) for item in value
                ]
    return []


def _resolve_path(value: Any, base_dir: str) -> Any:
    if _is_empty(value) or not isinstance(value, (str, os.PathLike)):
        return value
    path = os.path.expanduser(os.fspath(value))
    if _is_remote_path(path) or os.path.isabs(path):
        return path
    return os.path.abspath(os.path.join(base_dir, path))


def _resolve_annotation_source(value: Any, base_dir: str) -> Any:
    if isinstance(value, str):
        if "=" not in value:
            return _resolve_path(value, base_dir)
        label, path = value.split("=", 1)
        return f"{label}={_resolve_path(path, base_dir)}"
    if isinstance(value, Mapping) and "path" in value:
        resolved = dict(value)
        resolved["path"] = _resolve_path(value.get("path"), base_dir)
        return resolved
    return value
