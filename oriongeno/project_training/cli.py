"""Explicit project training/update entry points, separate from annotation."""

from __future__ import annotations

import argparse
import subprocess
from pathlib import Path


def positive_int(value):
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError("must be at least 1")
    return number


def build_parser():
    parser = argparse.ArgumentParser(prog="oriongeno", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("project-train", "project-update"):
        command = commands.add_parser(name, help=(
            "Train project-specific merge models from annotated assemblies." if name == "project-train"
            else "Add annotated assemblies and refit cumulative project models."
        ))
        command.add_argument("--manifest", required=True, help="JSON/YAML assembly manifest.")
        command.add_argument("--project", required=True, help="Project output directory.")
        command.add_argument("--cores", type=positive_int, default=4)
        command.add_argument("--devices", default="auto", help="Prediction GPU IDs; unused with existing GFFs.")
        command.add_argument("--env-prefix", help="Environment containing evidence tools in bin/.")
        command.add_argument("--snakefile", default=str(Path(__file__).resolve().parents[2] / "workflow" / "Snakefile"))
        command.add_argument("--dry-run", action="store_true", help="Validate sources and feature DAGs without fitting or publishing.")
        if name == "project-train":
            command.add_argument("--models", nargs="+", choices=("Linear", "Nonlinear"), default=["Linear", "Nonlinear"])
            command.add_argument("--seed", type=int, default=17)
    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    if hasattr(args, "models"):
        args.models = list(dict.fromkeys(args.models))
        if not 0 <= args.seed <= 2**32 - 1:
            parser.error("--seed must be between 0 and 4294967295.")
    # Help stays usable without sklearn, bioinformatics tools or a GPU runtime.
    from .manifest import load_manifest
    from .runner import run_project

    try:
        run_project(args, load_manifest(args.manifest))
    except (ValueError, OSError, ImportError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"Project training failed: {error}\n")


if __name__ == "__main__":
    main()
