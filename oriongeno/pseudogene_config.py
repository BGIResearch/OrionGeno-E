"""Validated candidate thresholds shared by CLI and Snakemake."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
import math
import re
from collections.abc import Mapping

from .annotation_io import open_annotation_text
from .fasta_io import iter_fasta_entries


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
    genetic_codes: dict[str, int] = field(default_factory=dict)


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
    codes = result["genetic_codes"]
    if not isinstance(codes, Mapping) or any(
        not isinstance(name, str) or not name.strip() for name in codes
    ):
        raise ValueError("pseudogene.genetic_codes must map sequence IDs to NCBI translation tables")
    for code in codes.values():
        validate_genetic_code(code)
    result["genetic_codes"] = dict(codes)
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


def validate_genetic_code(code):
    from Bio.Data import CodonTable

    if type(code) is not int or code not in CodonTable.unambiguous_dna_by_id:
        raise ValueError(f"Unknown NCBI translation table: {code!r}")


def load_pseudogene_genome(path, codes, genetic_code, excluded_contigs, mito_contigs=None):
    """Load FASTA and exclude identified mitochondria unless explicitly configured."""
    if genetic_code is not None:
        validate_genetic_code(genetic_code)
    mitochondria = set()
    if mito_contigs:
        with open_annotation_text(mito_contigs) as handle:
            mitochondria.update(name for line in handle if (name := line.strip()) and not name.startswith("#"))
    genome = {}
    with open_annotation_text(path) as handle:
        for entry in iter_fasta_entries(handle):
            seqid = entry.identifier
            if not seqid:
                continue
            if seqid in genome:
                raise ValueError(f"Duplicate FASTA sequence name: {seqid}")
            genome[seqid] = entry.sequence
            if seqid.lower() in {"chrm", "chrmt", "mt", "mitochondrion", "mitochondria", "nc_012920.1"} or re.search(
                r"\bmitochondri(?:on|al)\b", entry.description, re.IGNORECASE
            ):
                mitochondria.add(seqid)
    unknown = codes.keys() - genome.keys()
    if unknown:
        raise ValueError("pseudogene.genetic_codes contains unknown sequence IDs: " + ", ".join(sorted(unknown)))
    excluded = set(excluded_contigs)
    if genetic_code is None:
        excluded.update((mitochondria & genome.keys()) - codes.keys())
    return genome, sorted(excluded)
