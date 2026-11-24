"""Validated, relocatable project input manifests and source fingerprints."""

from __future__ import annotations

import json
import re
from pathlib import Path

from ..evidence_tools.rnaseq_manifest import parse_rnaseq_records
from ..merge.provenance import _sha256_file


def read_document(path):
    path = Path(path)
    text = path.read_text(encoding="utf-8")
    if path.suffix.lower() in {".yaml", ".yml"}:
        try:
            import yaml
        except ImportError as exc:
            raise ValueError("YAML manifests need PyYAML; use JSON or install PyYAML.") from exc
        try:
            value = yaml.safe_load(text)
        except yaml.YAMLError as exc:
            raise ValueError(f"Invalid YAML manifest: {path}: {exc}") from exc
    else:
        value = json.loads(text)
    if not isinstance(value, dict):
        raise ValueError(f"Expected an object in {path}.")
    return value


def checked_path(value, base, *, directory=False):
    if not isinstance(value, str) or not value.strip():
        raise ValueError("Input paths must be nonempty strings.")
    path = Path(value).expanduser()
    path = (base / path).resolve() if not path.is_absolute() else path.resolve()
    if any(char.isspace() for char in str(path)):
        raise ValueError(f"The evidence workflow requires paths without whitespace: {path}")
    if not (path.is_dir() if directory else path.is_file()):
        raise ValueError(f"Missing {'directory' if directory else 'file'}: {path}")
    return str(path)


def source_fingerprints(assembly, cache=None):
    """Include the actual reads/alignments and checkpoint shards, not just lists."""
    cache = {} if cache is None else cache
    paths = [assembly[key] for key in ("genome", "reference", "proteins", "rnaseq_list")]
    paths.extend(path for sample in assembly["rna_samples"] for path in sample["files"])
    paths.extend(item["path"] for item in assembly.get("candidate_annotations", []))
    if assembly.get("oriongeno_gff"):
        paths.append(assembly["oriongeno_gff"])
    else:
        root = Path(assembly["checkpoint"])
        paths.append(str(root / "config.json"))
        for name in ("model.safetensors", "model.safetensors.index.json",
                     "pytorch_model.bin", "pytorch_model.bin.index.json"):
            asset = root / name
            if asset.is_file():
                paths.append(str(asset))
                if name.endswith(".index.json"):
                    index = read_document(asset)
                    shards = index.get("weight_map", {})
                    if not isinstance(shards, dict) or not shards or any(
                        not isinstance(shard, str) or not shard for shard in shards.values()
                    ):
                        raise ValueError(f"Invalid checkpoint shard index: {asset}")
                    for shard in set(shards.values()):
                        resolved = (root / shard).resolve()
                        if not resolved.is_relative_to(root):
                            raise ValueError(f"Checkpoint shard escapes its directory: {shard}")
                        paths.append(str(resolved))
                break
        else:
            raise ValueError(f"No model weights found in {root}.")
    result = {}
    for path in sorted(set(paths)):
        if path not in cache:
            cache[path] = _sha256_file(path)
        result[path] = cache[path]
    return result


def load_manifest(path):
    path = Path(path).expanduser().resolve()
    value = read_document(path)
    unknown = set(value) - {"assemblies", "checkpoint", "candidate_processing"}
    if unknown:
        raise ValueError(f"Unknown project manifest fields: {sorted(unknown)}")
    items = value.get("assemblies")
    if not isinstance(items, list) or not items:
        raise ValueError("A project manifest requires a nonempty assemblies list.")
    result, seen, cache = [], set(), {}
    allowed = {"id", "genome", "reference", "rnaseq_list", "proteins", "checkpoint", "oriongeno_gff", "candidate_annotations", "candidate_processing"}
    for item in items:
        if not isinstance(item, dict) or set(item) - allowed:
            raise ValueError(f"Invalid assembly fields; allowed: {sorted(allowed)}")
        identifier = item.get("id", "")
        if not isinstance(identifier, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,63}", identifier):
            raise ValueError("Assembly id must contain 1–64 letters, numbers, underscores or hyphens.")
        if identifier in seen:
            raise ValueError(f"Duplicate assembly id: {identifier}")
        seen.add(identifier)
        assembly = {"id": identifier}
        processing = item.get("candidate_processing", value.get("candidate_processing", "rules"))
        if processing not in ("rules", "full"):
            raise ValueError("candidate_processing must be rules or full.")
        candidates = item.get("candidate_annotations", [])
        if not isinstance(candidates, list):
            raise ValueError(f"Assembly {identifier}: candidate_annotations must be a list.")
        if candidates and processing != "full":
            raise ValueError("Project candidate training requires candidate_processing: full.")
        if processing == "full":
            assembly["candidate_processing"] = "full"
            assembly["candidate_annotations"] = []
            for index, candidate in enumerate(candidates, 1):
                if (not isinstance(candidate, dict) or set(candidate) - {"path", "label"}
                        or not isinstance(candidate.get("label"), str) or not candidate["label"].strip()):
                    raise ValueError("Each project candidate annotation requires label and path.")
                assembly["candidate_annotations"].append({
                    "label": candidate["label"], "path": checked_path(candidate.get("path"), path.parent),
                })
        for key in ("genome", "reference", "rnaseq_list", "proteins"):
            if key not in item:
                raise ValueError(f"Assembly {identifier} requires {key}.")
            assembly[key] = checked_path(item[key], path.parent)
        checkpoint = item.get("checkpoint", value.get("checkpoint"))
        prediction = item.get("oriongeno_gff")
        # A shared checkpoint is a fallback; an existing per-assembly prediction wins.
        if item.get("checkpoint") and prediction:
            raise ValueError(f"Assembly {identifier}: choose checkpoint or oriongeno_gff.")
        if prediction:
            assembly["oriongeno_gff"] = checked_path(prediction, path.parent)
        elif checkpoint:
            assembly["checkpoint"] = checked_path(checkpoint, path.parent, directory=True)
        else:
            raise ValueError(f"Assembly {identifier} requires checkpoint or oriongeno_gff.")
        with open(assembly["rnaseq_list"], encoding="utf-8") as stream:
            samples = parse_rnaseq_records(stream)
        if not samples:
            raise ValueError(f"Assembly {identifier} has an empty RNA list.")
        assembly["rna_samples"] = [
            {"tag": sample.tag, "files": [
                checked_path(filename, Path(assembly["rnaseq_list"]).parent)
                for filename in sample.files
            ], **({"tissue": sample.tissue} if sample.tissue else {})} for sample in samples
        ]
        assembly["fingerprints"] = source_fingerprints(assembly, cache)
        result.append(assembly)
    return result
