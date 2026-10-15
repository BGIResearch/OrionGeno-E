"""Export staged OrionGeno external-evidence products."""

from __future__ import annotations

import argparse
import json
import os
import shutil
from pathlib import Path


def _abs_path(path: str | os.PathLike[str]) -> str:
    return os.path.abspath(os.fspath(path))


def _require_nonempty_file(path: str, label: str) -> None:
    if not os.path.exists(path):
        raise FileNotFoundError(f"{label} does not exist: {path}")
    if os.path.getsize(path) == 0:
        raise ValueError(f"{label} is empty: {path}")


def _copy_required(src: str, dest: str, label: str) -> dict[str, object]:
    src = _abs_path(src)
    dest = _abs_path(dest)
    _require_nonempty_file(src, label)

    dest_dir = os.path.dirname(dest)
    if dest_dir:
        os.makedirs(dest_dir, exist_ok=True)
    if src != dest:
        shutil.copyfile(src, dest)
    _require_nonempty_file(dest, label)

    return {
        "source": src,
        "destination": dest,
        "bytes": os.path.getsize(dest),
    }


def _write_summary(path: str, summary: dict[str, object]) -> None:
    if not path:
        return
    path = _abs_path(path)
    summary_dir = os.path.dirname(path)
    if summary_dir:
        os.makedirs(summary_dir, exist_ok=True)
    with open(path, "w", encoding="utf-8") as summary_handle:
        json.dump(summary, summary_handle, indent=2, sort_keys=True)
        summary_handle.write("\n")


def run_evidence_export(args: argparse.Namespace) -> dict[str, object]:
    gff = _abs_path(args.gff)
    proteins = _abs_path(args.proteins)
    transcripts = _abs_path(args.transcripts)
    output_gff = _abs_path(args.output_gff)
    output_proteins = _abs_path(args.output_proteins)
    output_transcripts = _abs_path(args.output_transcripts)
    summary_path = _abs_path(args.summary) if args.summary else ""

    copies = {
        "gff": _copy_required(gff, output_gff, "Evidence GFF"),
        "proteins": _copy_required(proteins, output_proteins, "Evidence protein FASTA"),
        "transcripts": _copy_required(
            transcripts,
            output_transcripts,
            "Evidence transcript FASTA",
        ),
    }

    summary: dict[str, object] = {
        "operation": "oriongeno_external_evidence_export",
        "inputs": {
            "gff": gff,
            "proteins": proteins,
            "transcripts": transcripts,
        },
        "outputs": {
            "gff": output_gff,
            "proteins": output_proteins,
            "transcripts": output_transcripts,
        },
        "copies": copies,
    }
    if summary_path:
        summary["summary"] = summary_path
        _write_summary(summary_path, summary)
    if not args.quiet:
        print(
            "Exported OrionGeno evidence products: "
            f"{Path(output_gff).name}, {Path(output_proteins).name}, "
            f"{Path(output_transcripts).name}"
        )
    return summary


def build_evidence_export_parser(
    prog: str = "oriongeno evidence-export",
) -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog=prog,
        description="Export staged OrionGeno external-evidence products.",
    )
    parser.add_argument("--gff", required=True, help="Staged evidence GFF.")
    parser.add_argument("--proteins", required=True, help="Staged evidence protein FASTA.")
    parser.add_argument("--transcripts", required=True, help="Staged evidence transcript FASTA.")
    parser.add_argument("--output-gff", required=True, help="Project-level evidence GFF output.")
    parser.add_argument(
        "--output-proteins",
        required=True,
        help="Project-level evidence protein FASTA output.",
    )
    parser.add_argument(
        "--output-transcripts",
        required=True,
        help="Project-level evidence transcript FASTA output.",
    )
    parser.add_argument("--summary", default="", help="Optional evidence export summary JSON.")
    parser.add_argument("--quiet", action="store_true", help="Suppress export summary logging.")
    return parser


if __name__ == "__main__":
    run_evidence_export(build_evidence_export_parser().parse_args())
