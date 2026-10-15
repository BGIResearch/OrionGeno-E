#!/usr/bin/env python3
"""Run the bundled BAM/protein example, or the same workflow on user inputs."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys


HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]


def positive_int(value: str) -> int:
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError("must be at least 1")
    return number


def checked_path(value: str | Path, *, directory: bool = False) -> Path:
    path = Path(value).expanduser().resolve()
    if not (path.is_dir() if directory else path.is_file()):
        raise ValueError(f"Missing {'directory' if directory else 'file'}: {path}")
    # The RNA manifest and several workflow tools use whitespace-delimited paths.
    if any(char.isspace() for char in str(path)):
        raise ValueError(f"Use paths without whitespace: {path}")
    return path


def prepare(args: argparse.Namespace) -> tuple[Path, dict]:
    custom = any((args.genome, args.bam, args.proteins))
    if custom and not all((args.genome, args.bam, args.proteins)):
        raise ValueError("Supply --genome, --bam and --proteins together.")
    if custom and not (args.checkpoint or args.oriongeno_gff):
        raise ValueError("Custom inputs also need --checkpoint or --oriongeno-gff.")

    if not custom:
        manifest = json.loads((HERE / "inputs" / "manifest.json").read_text())
        for name, metadata in manifest["files"].items():
            path = HERE / "inputs" / name
            if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != metadata["sha256"]:
                raise ValueError(f"Bundled input is missing or changed: {path}")

    genome = checked_path(args.genome or HERE / "inputs" / "genome.fna")
    bam = checked_path(args.bam or HERE / "inputs" / "rnaseq.bam")
    proteins = checked_path(args.proteins or HERE / "inputs" / "proteins.faa")
    checkpoint = checked_path(args.checkpoint, directory=True) if args.checkpoint else None
    prediction = None if checkpoint else checked_path(
        args.oriongeno_gff or HERE / "inputs" / "oriongeno.gff3"
    )
    output = Path(args.output).expanduser().resolve()
    if any(char.isspace() for char in str(output)):
        raise ValueError(f"Use an output path without whitespace: {output}")
    # Protect input files even when a caller mistakenly chooses their directory.
    if output == HERE or output == HERE / "inputs":
        raise ValueError("Choose a separate output directory.")
    env_prefix = checked_path(args.env_prefix, directory=True) if args.env_prefix else None
    config = {
        "base_dir": str(output),
        "validate_input_files": True,
        "runner": sys.executable,
        "threads": args.cores,
        "genome": str(genome),
        "enable_oriongeno_prediction": bool(checkpoint),
        "enable_external_evidence_run": True,
        "external_evidence": {
            "rnaseq_list": str(output / "rnaseq.list"),
            "proteins": str(proteins),
            "threads": args.cores,
            "tool_threads": {
                "hisat2_build": args.cores,
                "hisat2": max(1, args.cores - 1),
                "minimap2": max(1, args.cores - 1),
                "samtools_sort": 1,
                "stringtie": 1,
                "gffcompare": 1,
                "miniprot": args.cores,
                "diamond": args.cores,
                "export": 1,
            },
        },
        "evidence_merge": {"mode": args.merge_mode},
    }
    if checkpoint:
        config["checkpoint"] = str(checkpoint)
        config["prediction"] = {"devices": args.devices, "threads": args.cores}
    else:
        config["oriongeno_gff"] = str(prediction)
    if env_prefix:
        config["env_prefix"] = str(env_prefix)

    # A stable config permits resume; a different run must use a new directory.
    config_path = output / "config.json"
    if config_path.exists() and json.loads(config_path.read_text()) != config:
        raise ValueError(f"Configuration differs from {config_path}; choose a new --output.")
    output.mkdir(parents=True, exist_ok=True)
    config_text = json.dumps(config, indent=2) + "\n"
    manifest_text = f"{bam} bam\n"
    for path, text in ((config_path, config_text), (output / "rnaseq.list", manifest_text)):
        if not path.exists() or path.read_text() != text:
            path.write_text(text, encoding="utf-8")
    return config_path, config


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default=str(REPO / "outputs" / "bam_protein_demo"))
    parser.add_argument("--cores", type=positive_int, default=4)
    parser.add_argument("--merge-mode", choices=("Original", "Linear", "Nonlinear"), default="Nonlinear")
    parser.add_argument("--dry-run", action="store_true", help="Validate inputs and print the job graph.")
    parser.add_argument("--prepare-only", action="store_true", help="Write configuration without running tools.")
    parser.add_argument("--env-prefix", help="Optional environment containing bioinformatics tools in bin/.")
    parser.add_argument("--genome", help="Custom genome FASTA (requires --bam and --proteins).")
    parser.add_argument("--bam", help="Custom short-read RNA-seq BAM aligned to --genome.")
    parser.add_argument("--proteins", help="Custom homologous protein FASTA.")
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--checkpoint", help="Run neural prediction with this checkpoint; requires a GPU.")
    source.add_argument("--oriongeno-gff", help="Reuse predictions for the supplied genome.")
    parser.add_argument("--devices", default="0", help="GPU IDs used with --checkpoint (default: 0).")
    args = parser.parse_args(argv)
    try:
        config_path, config = prepare(args)
    except (ValueError, OSError) as error:
        parser.error(str(error))
    print(f"Configuration: {config_path}", flush=True)
    if args.prepare_only:
        return 0
    command = [
        sys.executable, "-m", "snakemake", "--snakefile", str(REPO / "workflow" / "Snakefile"),
        "--configfile", str(config_path), "--cores", str(args.cores), "--rerun-incomplete",
    ]
    if args.dry_run:
        command.append("--dry-run")
    env = os.environ.copy()
    env["PYTHONPATH"] = os.pathsep.join(filter(None, (str(REPO), env.get("PYTHONPATH"))))
    for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        env[variable] = "1"
    print(shlex.join(command), flush=True)
    result = subprocess.run(command, cwd=REPO, env=env)
    if result.returncode:
        print(f"Inspect {config['base_dir']}/logs/failure_diagnostics.md", file=sys.stderr)
        return result.returncode
    if not args.dry_run:
        merged = Path(config["base_dir"]) / "results" / "oriongeno_evidence.merged.gff"
        if not merged.is_file() or not any(
            len(line.split("\t")) == 9 and line.split("\t")[2] == "CDS"
            for line in merged.read_text().splitlines() if not line.startswith("#")
        ):
            print(f"Expected a nonempty CDS annotation: {merged}", file=sys.stderr)
            return 1
        print(f"Demo completed: {merged}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
