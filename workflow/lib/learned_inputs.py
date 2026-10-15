"""Resolve automatic learned-merge assets without inspecting target labels."""

from copy import deepcopy
from pathlib import Path

from oriongeno import model_packages
from oriongeno.merge_modes import LEARNED_MERGE_MODES, normalize_merge_mode


def configure_learned_inputs(config):
    result = deepcopy(config)
    merge = result.setdefault("evidence_merge", {})
    if not isinstance(merge, dict):
        return result
    try:
        mode = normalize_merge_mode(merge.get("mode", "Original"))
    except (TypeError, ValueError):
        return result
    if mode not in LEARNED_MERGE_MODES:
        return result
    if not merge.get("merge_model"):
        merge["merge_model"] = str(
            Path(model_packages.__file__).parent / f"merge_{mode.lower()}.pkl"
        )
    if not merge.get("merge_features"):
        directory = Path(
            merge.get("feature_work_dir")
            or Path(result.get("merged_output", "results/merged.gff")).parent / "merge_features"
        )
        merge["merge_features"] = str(directory / "features.tsv")
        merge["merge_features_manifest"] = str(directory / "completion.json")
        merge["_auto_merge_features"] = True
    qc = result.setdefault("oriongeno_model_qc", {})
    if isinstance(qc, dict):
        qc["enabled"] = True
    return result
