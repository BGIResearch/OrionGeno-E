"""Summarize Snakemake benchmark TSV files after workflow runs."""

from __future__ import annotations

import csv
from collections.abc import Iterable
from pathlib import Path
from typing import Any


SUMMARY_COLUMNS = [
    "benchmark",
    "stage",
    "seconds",
    "max_rss_mb",
    "max_vms_mb",
    "max_uss_mb",
    "max_pss_mb",
    "io_in_mb",
    "io_out_mb",
    "mean_load",
    "cpu_time_s",
]


def collect_benchmark_rows(scan_dirs: str | Iterable[str]) -> list[dict[str, str]]:
    """Collect the last row from each Snakemake benchmark TSV."""
    rows: list[dict[str, str]] = []
    seen: set[Path] = set()
    for scan_dir in _scan_dirs(scan_dirs):
        root = Path(scan_dir)
        if not root.exists():
            continue
        for benchmark in sorted(root.rglob("*.benchmark.tsv")):
            resolved = benchmark.resolve()
            if resolved in seen:
                continue
            seen.add(resolved)
            row = _read_last_benchmark_row(benchmark)
            if row is None:
                continue
            rows.append(_summary_row(benchmark, row))
    return rows


def write_benchmark_summary(scan_dirs: str | Iterable[str], output_path: str) -> None:
    """Write a single TSV report for all discovered benchmark files."""
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=SUMMARY_COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(collect_benchmark_rows(scan_dirs))


def _scan_dirs(value: str | Iterable[str]) -> list[str]:
    if isinstance(value, str):
        return [value]
    return [str(item) for item in value]


def _read_last_benchmark_row(path: Path) -> dict[str, str] | None:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
    if not rows:
        return None
    return rows[-1]


def _summary_row(path: Path, benchmark_row: dict[str, Any]) -> dict[str, str]:
    return {
        "benchmark": path.as_posix(),
        "stage": path.name.removesuffix(".benchmark.tsv"),
        "seconds": _number(benchmark_row.get("s")),
        "max_rss_mb": _number(benchmark_row.get("max_rss")),
        "max_vms_mb": _number(benchmark_row.get("max_vms")),
        "max_uss_mb": _number(benchmark_row.get("max_uss")),
        "max_pss_mb": _number(benchmark_row.get("max_pss")),
        "io_in_mb": _number(benchmark_row.get("io_in")),
        "io_out_mb": _number(benchmark_row.get("io_out")),
        "mean_load": _number(benchmark_row.get("mean_load")),
        "cpu_time_s": _number(benchmark_row.get("cpu_time")),
    }


def _number(value: Any) -> str:
    if value in (None, ""):
        return ""
    try:
        return f"{float(value):.6g}"
    except (TypeError, ValueError):
        return str(value)
