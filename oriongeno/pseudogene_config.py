"""Validated candidate thresholds shared by CLI and Snakemake."""

from __future__ import annotations

from dataclasses import asdict, dataclass
import math
from collections.abc import Mapping


@dataclass(frozen=True)
class PseudogeneOptions:
    min_identity: float = 80.0
    min_query_coverage: float = 0.8
    raw_enabled: bool = True
    search_enabled: bool = True
    alignment_min_identity: float = 0.8
    alignment_min_query_coverage: float = 0.9
    minimum_aligned_aa: int = 75
    minimum_protein_support: int = 2
    minimum_consensus: float = 0.8
    cluster_overlap: float = 0.8
    event_cluster_overlap: float = 0.5
    fragment_join_gap: int = 1000
    search_secondary_ratio: float = 0.5
    search_output_ratio: float = 0.5
    search_max_secondary: int = 100
    search_max_intron: int = 300000
    excluded_contigs: tuple[str, ...] = ()


def resolve_pseudogene_config(value=None):
    if value is None:
        value = {}
    if not isinstance(value, Mapping):
        raise ValueError("external_evidence.pseudogene must be a mapping")
    result = asdict(PseudogeneOptions())
    unknown = set(value) - set(result)
    if unknown:
        raise ValueError("Unknown pseudogene options: " + ", ".join(sorted(unknown)))
    result.update(value)
    if not isinstance(result["excluded_contigs"], (list, tuple)) or any(
        not isinstance(name, str) or not name.strip() for name in result["excluded_contigs"]
    ):
        raise ValueError("pseudogene.excluded_contigs must be a list of nonempty sequence IDs")
    for key in ("raw_enabled", "search_enabled"):
        if not isinstance(result[key], bool):
            raise ValueError(f"pseudogene.{key} must be true or false")
    for key in (
        "minimum_aligned_aa",
        "minimum_protein_support",
        "fragment_join_gap",
        "search_max_secondary",
        "search_max_intron",
    ):
        if isinstance(result[key], bool) or not isinstance(result[key], int) or result[key] < 1:
            raise ValueError(f"pseudogene.{key} must be a positive integer")
    for key, maximum in [
        ("min_identity", 100),
        ("min_query_coverage", 1),
        ("alignment_min_identity", 1),
        ("alignment_min_query_coverage", 1),
        ("minimum_consensus", 1),
        ("cluster_overlap", 1),
        ("event_cluster_overlap", 1),
        ("search_secondary_ratio", 1),
        ("search_output_ratio", 1),
    ]:
        number = result[key]
        if (
            isinstance(number, bool)
            or not isinstance(number, (int, float))
            or not math.isfinite(number)
            or not 0 < number <= maximum
        ):
            raise ValueError(f"pseudogene.{key} must be finite and in (0, {maximum}]")
    return result
