"""Write a compact environment/tool-version report for workflow provenance."""

from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path
import os
import shutil
import subprocess


VERSION_ARGS = {
    "python": ("--version",),
    "snakemake": ("--version",),
    "diamond": ("--version",),
    "hisat2": ("--version",),
    "hisat2-build": ("--version",),
    "samtools": ("--version",),
    "minimap2": ("--version",),
    "miniprot": ("--version",),
    "stringtie": ("--version",),
    "gffcompare": ("--version",),
    "gffread": ("--version",),
}


def write_environment_report(
    output_path: str,
    tools: Iterable[str],
    *,
    env_prefix: str = "",
    timeout_seconds: int = 10,
) -> None:
    """Write a TSV with command paths and version probes.

    Missing tools are recorded as rows instead of failing the workflow. This
    keeps the report useful for dry-runs and partial reporting targets.
    """
    output = Path(output_path)
    output.parent.mkdir(parents=True, exist_ok=True)
    env = _tool_env(env_prefix)

    with output.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("tool\tstatus\tpath\tversion\tcommand\terror\n")
        for tool in tools:
            row = _tool_row(tool, env=env, timeout_seconds=timeout_seconds)
            handle.write("\t".join(_clean_tsv(row[column]) for column in (
                "tool",
                "status",
                "path",
                "version",
                "command",
                "error",
            )))
            handle.write("\n")


def _tool_env(env_prefix: str) -> dict[str, str]:
    env = os.environ.copy()
    if env_prefix:
        env["PATH"] = os.path.join(env_prefix, "bin") + os.pathsep + env.get("PATH", "")
    return env


def _tool_row(tool: str, *, env: dict[str, str], timeout_seconds: int) -> dict[str, str]:
    command_path = shutil.which(tool, path=env.get("PATH"))
    if command_path is None:
        return {
            "tool": tool,
            "status": "missing",
            "path": "",
            "version": "",
            "command": "",
            "error": "not found on PATH",
        }

    args = VERSION_ARGS.get(tool, ("--version",))
    command = [command_path, *args]
    try:
        completed = subprocess.run(
            command,
            check=False,
            capture_output=True,
            env=env,
            text=True,
            timeout=timeout_seconds,
        )
    except Exception as exc:  # pragma: no cover - defensive reporting path.
        return {
            "tool": tool,
            "status": "probe_error",
            "path": command_path,
            "version": "",
            "command": " ".join(command),
            "error": str(exc),
        }

    output = (completed.stdout or completed.stderr or "").strip()
    first_line = output.splitlines()[0] if output else ""
    return {
        "tool": tool,
        "status": "ok" if completed.returncode == 0 else f"exit_{completed.returncode}",
        "path": command_path,
        "version": first_line,
        "command": " ".join(command),
        "error": "" if completed.returncode == 0 else _tail(output),
    }


def _tail(text: str, max_chars: int = 240) -> str:
    if len(text) <= max_chars:
        return text
    return text[-max_chars:]


def _clean_tsv(value: str) -> str:
    return str(value).replace("\t", " ").replace("\r", " ").replace("\n", " ")
