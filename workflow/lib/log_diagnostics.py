"""Write compact diagnostics from workflow log files."""

from __future__ import annotations

from collections.abc import Iterable
from datetime import datetime, timezone
from pathlib import Path
import re
from typing import Any


ERROR_PATTERNS = (
    ("traceback", re.compile(r"\btraceback\b", re.IGNORECASE)),
    ("exception", re.compile(r"\b(exception|moduleNotFoundError|importError)\b", re.IGNORECASE)),
    ("snakemake_error", re.compile(r"\b(error in rule|failed job|exiting because a job execution failed)\b", re.IGNORECASE)),
    ("command_failed", re.compile(r"\b(command not found|exited with non-zero exit code|failed to|failed with)\b", re.IGNORECASE)),
    ("missing_file", re.compile(r"\b(no such file|no such file or directory)\b", re.IGNORECASE)),
    ("permission_denied", re.compile(r"\bpermission denied\b", re.IGNORECASE)),
    ("segfault", re.compile(r"\b(segmentation fault|segfault)\b", re.IGNORECASE)),
    ("resource_killed", re.compile(r"\b(out of memory|oom-kill|killed process)\b", re.IGNORECASE)),
)


def safe_write_failure_diagnostics(
    scan_dirs: str | Iterable[str],
    output_path: str,
    *,
    tail_lines: int = 80,
    max_logs: int = 40,
) -> None:
    """Best-effort failure diagnostics writer for Snakemake onerror hooks."""
    try:
        write_failure_diagnostics(
            scan_dirs,
            output_path,
            tail_lines=tail_lines,
            max_logs=max_logs,
        )
    except Exception as exc:  # pragma: no cover - defensive hook guard.
        print(f"Could not write failure diagnostics to {output_path}: {exc}")


def write_failure_diagnostics(
    scan_dirs: str | Iterable[str],
    output_path: str,
    *,
    tail_lines: int = 80,
    max_logs: int = 40,
) -> None:
    """Scan workflow logs and write a Markdown report with relevant tails."""
    output = Path(output_path)
    output.parent.mkdir(parents=True, exist_ok=True)
    log_paths = _discover_logs(scan_dirs)
    matches = [_log_diagnostic(path, tail_lines) for path in log_paths]
    matches = [item for item in matches if item["patterns"]]
    matches.sort(key=lambda item: item["mtime"], reverse=True)
    matches = matches[:max_logs]

    with output.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("# OrionGeno Failure Diagnostics\n\n")
        handle.write(f"Generated: {datetime.now(timezone.utc).isoformat()}\n\n")
        handle.write("Scan directories:\n")
        for directory in _scan_dirs(scan_dirs):
            handle.write(f"- `{directory}`\n")
        handle.write(f"\nLog files scanned: {len(log_paths)}\n\n")
        if not matches:
            handle.write("No matching error patterns were found in scanned logs.\n")
            return
        handle.write(f"Matched logs shown: {len(matches)}\n\n")
        for item in matches:
            handle.write(f"## `{item['path']}`\n\n")
            handle.write("Patterns: " + ", ".join(f"`{pattern}`" for pattern in item["patterns"]) + "\n\n")
            handle.write("```text\n")
            handle.write(item["tail"])
            if item["tail"] and not item["tail"].endswith("\n"):
                handle.write("\n")
            handle.write("```\n\n")


def _scan_dirs(value: str | Iterable[str]) -> list[str]:
    if isinstance(value, str):
        return [value]
    return [str(item) for item in value]


def _discover_logs(scan_dirs: str | Iterable[str]) -> list[Path]:
    paths: set[Path] = set()
    for directory in _scan_dirs(scan_dirs):
        root = Path(directory)
        if not root.exists():
            continue
        for pattern in ("*.log", "*.err"):
            paths.update(path for path in root.rglob(pattern) if path.is_file())
    return sorted(paths)


def _log_diagnostic(path: Path, tail_lines: int) -> dict[str, Any]:
    text = path.read_text(encoding="utf-8", errors="replace")
    patterns = [label for label, pattern in ERROR_PATTERNS if pattern.search(text)]
    return {
        "path": path.as_posix(),
        "patterns": patterns,
        "tail": _tail(text, tail_lines),
        "mtime": path.stat().st_mtime,
    }


def _tail(text: str, line_count: int) -> str:
    lines = text.splitlines()
    if line_count < 1:
        line_count = 1
    return "\n".join(lines[-line_count:])
