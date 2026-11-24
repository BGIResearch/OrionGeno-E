"""Run the existing evidence workflow, then publish immutable project models."""

from __future__ import annotations

import os
import re
import subprocess
import sys
import tempfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

from .. import __version__
from ..merge.learned import validate_feature_manifest
from ..merge.provenance import _sha256_file
from ..merge.request import MergeInputs
from ..merge_features.prepare import input_paths, specs
from .labels import build_labels
from .manifest import read_document, source_fingerprints
from .training import assign_splits, fit_models, save_json, write_training_table


def workflow_config(assembly, directory, cores, devices, env_prefix):
    """Reference paths/labels must never enter the evidence configuration."""
    config = {
        "base_dir": str(directory), "validate_input_files": True,
        "runner": sys.executable, "threads": cores, "genome": assembly["genome"],
        "enable_oriongeno_prediction": bool(assembly.get("checkpoint")),
        "enable_external_evidence_run": True,
        "external_evidence": {
            "rnaseq_list": str(directory / "rnaseq.list"), "proteins": assembly["proteins"],
            "threads": cores,
            "tool_threads": {name: cores for name in (
                "hisat2_build", "hisat2", "minimap2", "samtools_sort", "stringtie",
                "gffcompare", "miniprot", "diamond", "export",
            )},
        },
        "evidence_merge": {"mode": "Nonlinear", "feature_work_dir": str(directory / "merge_features")},
    }
    if assembly.get("checkpoint"):
        config["checkpoint"] = assembly["checkpoint"]
        config["prediction"] = {"devices": devices, "threads": cores}
    else:
        config["oriongeno_gff"] = assembly["oriongeno_gff"]
    if env_prefix:
        config["env_prefix"] = env_prefix
    if assembly.get("candidate_processing") == "full":
        config["evidence_merge"].update(candidate_processing="full", candidate_annotations=assembly.get("candidate_annotations", []))
    return config


def prepare_assembly(assembly, directory, args):
    config = workflow_config(assembly, directory, args.cores, args.devices, args.env_prefix)
    directory.mkdir(parents=True, exist_ok=True)
    config_path = directory / "config.json"
    if config_path.exists():
        previous = read_document(config_path)
        # Resource/runtime changes do not alter the biological inputs or output layout.
        for key in ("genome", "checkpoint", "oriongeno_gff", "enable_oriongeno_prediction"):
            if previous.get(key) != config.get(key):
                raise ValueError(f"Existing feature run has different {key}: {directory}")
        if previous["external_evidence"]["proteins"] != assembly["proteins"]:
            raise ValueError(f"Existing feature run has different proteins: {directory}")
        for key in ("candidate_processing", "candidate_annotations"):
            default = "rules" if key == "candidate_processing" else []
            if previous.get("evidence_merge", {}).get(key, default) != config["evidence_merge"].get(key, default):
                raise ValueError(f"Existing feature run has different {key}: {directory}")
    save_json(config_path, config)
    rna_text = "".join(" ".join([*sample["files"], sample["tag"],
                                *([sample["tissue"]] if sample.get("tissue") else [])]) + "\n"
                       for sample in assembly["rna_samples"])
    rna_path = directory / "rnaseq.list"
    if rna_path.exists() and rna_path.read_text(encoding="utf-8") != rna_text:
        raise ValueError(f"Existing feature run has different RNA: {directory}")
    if not rna_path.exists():
        rna_path.write_text(rna_text, encoding="utf-8")
    features = directory / "merge_features" / "features.tsv"
    completion = features.parent / "completion.json"
    command = [sys.executable, "-m", "snakemake", "--snakefile", str(args.snakefile),
               "--configfile", str(config_path), "--cores", str(args.cores), "--rerun-incomplete"]
    if args.dry_run:
        command.append("--dry-run")
    command.extend([str(features), str(completion)])
    environment = os.environ.copy()
    repo = str(Path(args.snakefile).parent.parent)
    environment["PYTHONPATH"] = os.pathsep.join(filter(None, (repo, environment.get("PYTHONPATH"))))
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        environment[name] = "1"
    print(f"Preparing project assembly {assembly['id']}: {directory}", flush=True)
    subprocess.run(command, check=True, cwd=repo, env=environment)
    if args.dry_run:
        return None
    spec = read_document(features.parent / "preparation.json")
    inputs = MergeInputs(
        spec["oriongeno"], spec["evidence"], coding_qc_genome_path=spec["genome"],
        splice_qc_scores_path=spec["splice_qc_scores"], merge_features_path=features,
        merge_features_manifest_path=completion,
        **{key: specs(spec.get(key, []), role=role) for key, role in (
            ("rna_transcripts", "candidate"), ("protein_alignments", "candidate"),
            ("trusted_annotations", "trusted"), ("candidate_annotations", "candidate"),
            ("utr_annotations", "utr"),
        )},
    )
    manifest = validate_feature_manifest(inputs)
    if manifest.get("candidate_processing", "rules") != assembly.get("candidate_processing", "rules"):
        raise ValueError("Project feature candidate_processing does not match the assembly manifest.")
    reference_hash = assembly["fingerprints"][assembly["reference"]]
    if reference_hash in manifest["inputs"].values() or any(
        Path(path).resolve() == Path(assembly["reference"]).resolve() for path in input_paths(spec)
    ):
        raise ValueError("Reference annotation was also supplied as prediction/evidence; "
                         "generate independent predictions and reference-free features.")
    return {"spec": spec, "features": features, "completion": completion}


def _read_state(project):
    state = read_document(project / "project.json")
    if (state.get("format_version") != 1 or not isinstance(state.get("current_version"), str)
            or not re.fullmatch(r"v[0-9]{4,}", state["current_version"])
            or not isinstance(state.get("models"), list) or not state["models"]
            or any(mode not in {"Linear", "Nonlinear"} for mode in state["models"])
            or not isinstance(state.get("seed"), int) or not 0 <= state["seed"] <= 2**32 - 1
            or not isinstance(state.get("assemblies"), list) or not state["assemblies"]
            or not isinstance(state.get("versions"), list) or state["current_version"] not in state["versions"]):
        raise ValueError("Unsupported or invalid project registry.")
    directory = project / "versions" / state["current_version"]
    artifacts = read_document(directory / "artifacts.json")
    if not {"split_links.json", "training_manifest.json", "metrics.json"} <= artifacts.keys():
        raise ValueError("Current project version has an incomplete artifact manifest.")
    for name, expected in artifacts.items():
        if Path(name).name != name or _sha256_file(directory / name) != expected:
            raise ValueError(f"Current project artifact changed: {name}; restore it before updating.")
    return state


def run_project(args, incoming):
    project = Path(args.project).expanduser().resolve()
    if any(char.isspace() for char in str(project)):
        raise ValueError("Use a project output path without whitespace.")
    args.snakefile = Path(args.snakefile).expanduser().resolve()
    if not args.snakefile.is_file():
        raise ValueError("Project feature generation needs the repository workflow/Snakefile; "
                         "use a source checkout or supply --snakefile.")
    if args.env_prefix:
        args.env_prefix = str(Path(args.env_prefix).expanduser().resolve())
        if not Path(args.env_prefix).is_dir() or any(c.isspace() for c in args.env_prefix):
            raise ValueError("--env-prefix must be an existing directory without whitespace.")
    project.mkdir(parents=True, exist_ok=True)
    lock = project / ".training.lock"
    try:
        descriptor = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
    except FileExistsError as exc:
        raise ValueError(f"Project training is locked: {lock}. If a previous process crashed, "
                         "confirm it has stopped before removing that lock.") from exc
    os.close(descriptor)
    try:
        state = _read_state(project) if args.command == "project-update" else None
        if state is None and (project / "project.json").exists():
            raise ValueError("Project already exists; use project-update or a new --project directory.")
        if state is None and any(path.name not in {"runs", "versions", ".training.lock"} for path in project.iterdir()):
            raise ValueError("Choose a separate project output directory.")
        modes = state["models"] if state else args.models
        seed = state["seed"] if state else args.seed
        assemblies = list(state["assemblies"]) if state else []
        existing = {item["id"]: item for item in assemblies}
        new = []
        for assembly in incoming:
            if assembly["id"] in existing:
                if assembly != existing[assembly["id"]]:
                    raise ValueError(f"Assembly id {assembly['id']} already exists with different inputs. "
                                     "Use a new id for an additional assembly, or a new project for corrected inputs.")
            else:
                new.append(assembly)
        if not new:
            raise ValueError("No new assemblies to train; the supplied data are already in this project.")
        assemblies.extend(new)
        before_cache = {}
        for assembly in assemblies:
            if source_fingerprints(assembly, before_cache) != assembly["fingerprints"]:
                raise ValueError(f"Source inputs changed for assembly {assembly['id']}; "
                                 "restore them or start a separate project.")
        rows, prepared = [], []
        for assembly in assemblies:
            product = prepare_assembly(assembly, project / "runs" / assembly["id"], args)
            if product is not None:
                rows.extend(build_labels(assembly["id"], assembly["reference"], product["spec"], product["features"]))
                prepared.append({"assembly": assembly["id"],
                                 "features_sha256": _sha256_file(product["features"]),
                                 "completion_sha256": _sha256_file(product["completion"]),
                                 "reference_labels_read_by_features": False})
        if args.dry_run:
            print("Dry run completed; no model or project registry was published.")
            return None
        previous_links = None
        if state:
            previous_links = read_document(project / "versions" / state["current_version"] / "split_links.json")
        links = assign_splits(rows, seed, previous_links)
        versions = project / "versions"
        versions.mkdir(exist_ok=True)
        number = max([int(path.name[1:]) for path in versions.iterdir()
                      if re.fullmatch(r"v[0-9]{4,}", path.name)] or [0]) + 1
        version = f"v{number:04d}"
        destination = versions / version
        with tempfile.TemporaryDirectory(prefix=".training-", dir=project) as temporary:
            staged = Path(temporary) / version
            staged.mkdir()
            reports = fit_models(rows, modes, staged, seed)
            write_training_table(rows, staged / "labels_features.tsv")
            save_json(staged / "split_links.json", links)
            save_json(staged / "metrics.json", {
                "models": reports,
                "label_counts": dict(Counter(row["reason"] for row in rows)),
                "group_counts": {name: len({row["group"] for row in rows if row["split"] == name})
                                 for name in ("train", "calibration", "validation")},
                "interpretation": "Held-out strict reference CDS agreement in the learned-admission scope; "
                                  "not whole-annotation accuracy or a guarantee of improvement.",
            })
            created = datetime.now(timezone.utc).isoformat()
            metadata = {"format_version": 1, "oriongeno_version": __version__, "sklearn_version": "1.7.2",
                        "created_at": created, "version": version, "models": modes, "seed": seed,
                        "assemblies": assemblies, "feature_products": prepared,
                        "previous_version": state["current_version"] if state else None,
                        "training": "Cumulative supervised refit; model on train, isotonic calibration and "
                                    "maximum-F1 threshold on calibration, final metrics on validation.",
                        "grouping": "Reference genes, identical reference proteins and identical candidate CDS; "
                                    "previous split assignments are frozen on update."}
            full_predictions = any(assembly.get("candidate_processing") == "full" for assembly in assemblies)
            if full_predictions:
                metadata["candidate_processing"] = "full"
            save_json(staged / "training_manifest.json", metadata)
            for mode in modes:
                overlay = {"mode": mode, "merge_model": str(destination / f"{mode.lower()}.pkl")}
                if full_predictions:
                    overlay["candidate_processing"] = "full"
                save_json(staged / f"annotation.{mode.lower()}.json", {"evidence_merge": overlay})
            artifacts = {path.name: _sha256_file(path) for path in staged.iterdir() if path.is_file()}
            save_json(staged / "artifacts.json", artifacts)
            # Detect changes throughout evidence generation, labeling and fitting.
            after_cache = {}
            for assembly in assemblies:
                if source_fingerprints(assembly, after_cache) != assembly["fingerprints"]:
                    raise ValueError(f"Inputs changed during training: {assembly['id']}; no model was published.")
            registry = {"format_version": 1, "current_version": version, "models": modes, "seed": seed,
                        "assemblies": assemblies,
                        "versions": [*(state["versions"] if state else []), version]}
            staged_registry = Path(temporary) / "project.json"
            save_json(staged_registry, registry)
            staged.rename(destination)
            os.replace(staged_registry, project / "project.json")
        print(f"Project models published: {destination}", flush=True)
        for mode, report in reports.items():
            metric = report["partitions"]["validation"]
            print(f"{mode}: validation precision={metric['precision']:.4f}, recall={metric['recall']:.4f}, "
                  f"F1={metric['f1']:.4f}; {destination / (mode.lower() + '.pkl')}")
        return destination
    finally:
        lock.unlink()
