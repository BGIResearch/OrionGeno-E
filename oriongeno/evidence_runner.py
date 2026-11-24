"""Project runner for the OrionGeno external-evidence workflow."""

from __future__ import annotations

import argparse
import json
import logging
import os
import subprocess
import sys
from pathlib import Path

from . import __version__
from .evidence_tools.config import EVIDENCE_DEFAULTS
from .evidence_tools.rnaseq_manifest import build_manifest
from .merge_modes import MERGE_MODE_ORIGINAL

DEFAULT_ENV_PREFIX = ""


def _optional_abs(path: str | None) -> str:
    if not path:
        return ""
    return os.path.abspath(os.fspath(path))


def _require_file(path: str, label: str) -> None:
    if not path:
        return
    if not os.path.exists(path):
        raise FileNotFoundError(f"{label} does not exist: {path}")
    if os.path.getsize(path) == 0:
        raise ValueError(f"{label} is empty: {path}")


def _project_root() -> Path:
    return Path(__file__).resolve().parents[1]


def _workflow_snakefile() -> str:
    return str(_project_root() / "workflow" / "Snakefile")


def _snakemake_summary_path(args: argparse.Namespace) -> str:
    return args.summary or os.path.join(args.work_dir, "oriongeno_evidence.summary.json")


def build_snakemake_config(args: argparse.Namespace) -> dict[str, object]:
    """Build the single-source configuration used by the canonical workflow."""
    return {
        "base_dir": args.work_dir,
        "runner": sys.executable,
        "env_prefix": args.env_prefix,
        "threads": args.threads,
        "validate_input_files": False,
        "enable_oriongeno_prediction": False,
        "enable_external_evidence_run": True,
        "genome": args.genome,
        "checkpoint": "",
        "oriongeno_gff": os.path.join(args.work_dir, "unused.oriongeno.gff"),
        "evidence_gff": args.output_gff,
        "merged_output": os.path.join(args.work_dir, "unused.merged.gff"),
        "prediction": {},
        "oriongeno_splice_qc": {"enabled": False},
        "evidence_merge": {"mode": MERGE_MODE_ORIGINAL},
        "external_evidence": {
            "work_dir": args.work_dir,
            "stage_log_dir": os.path.join(args.work_dir, "logs"),
            "threads": args.threads,
            "rnaseq_list": args.rnaseq_list,
            "est": args.est,
            "proteins": args.proteins,
            "cds": args.cds,
            "swissprot": args.swissprot,
            "mito_contigs": args.mito_contigs,
            "extra_gff": args.extra_gff,
            "output_gff": args.output_gff,
            "output_proteins": args.output_proteins,
            "output_transcripts": args.output_transcripts,
            "summary": _snakemake_summary_path(args),
            "max_intron": args.max_intron,
            "ploidy": args.ploidy,
            "lncrna_min_tpm": args.lncrna_min_tpm,
            "min_protein_length": args.min_protein_length,
            "functional": args.functional,
            "partial": args.partial,
        },
    }


def build_evidence_command(args: argparse.Namespace) -> list[str]:
    command = [
        args.snakemake,
        "--snakefile",
        _workflow_snakefile(),
        "--configfile",
        args.execution_config,
        "--cores",
        str(args.threads),
        "--directory",
        args.work_dir,
        args.output_gff,
        args.output_proteins,
        args.output_transcripts,
        _snakemake_summary_path(args),
    ]
    if args.rnaseq_list and any(sample.get("tissue") for sample in build_manifest(args.rnaseq_list, None)["samples"]):
        command.append(args.output_gff + ".tissue/tissue_annotation.manifest.json")
    if args.verbose:
        command.append("--printshellcmds")
    if args.debug:
        command.append("--keep-incomplete")
    return command


def _prepare_args(args: argparse.Namespace) -> argparse.Namespace:
    args.genome = _optional_abs(args.genome)
    args.rnaseq_list = _optional_abs(args.rnaseq_list)
    args.est = _optional_abs(args.est)
    args.proteins = _optional_abs(args.proteins)
    args.cds = _optional_abs(args.cds)
    args.swissprot = _optional_abs(args.swissprot)
    args.mito_contigs = _optional_abs(args.mito_contigs)
    args.extra_gff = _optional_abs(args.extra_gff)
    args.work_dir = _optional_abs(args.work_dir)
    args.output_gff = _optional_abs(args.output_gff)
    args.output_proteins = _optional_abs(args.output_proteins)
    args.output_transcripts = _optional_abs(args.output_transcripts)
    args.summary = _optional_abs(args.summary)
    args.snakemake = getattr(args, "snakemake", "snakemake") or "snakemake"
    args.execution_config = os.path.join(
        args.work_dir,
        ".oriongeno.external-evidence.config.json",
    )
    args.env_prefix = _optional_abs(args.env_prefix)
    return args


def _validate_args(args: argparse.Namespace) -> None:
    if not args.rnaseq_list and not args.est:
        raise ValueError("OrionGeno evidence workflow requires --rnaseq-list or --est.")
    _require_file(args.genome, "Genome FASTA")
    _require_file(args.rnaseq_list, "RNA-seq list")
    _require_file(args.est, "EST/transcript evidence FASTA")
    _require_file(args.proteins, "Protein FASTA")
    _require_file(args.cds, "External CDS GFF")
    _require_file(args.swissprot, "SwissProt FASTA")
    _require_file(args.mito_contigs, "Mitochondrial contig list")
    _require_file(args.extra_gff, "Extra GFF")
    if args.threads < 1:
        raise ValueError("--threads must be a positive integer.")
    if not args.output_gff:
        raise ValueError("--output-gff is required.")
    if not args.output_proteins:
        raise ValueError("--output-proteins is required.")
    if not args.output_transcripts:
        raise ValueError("--output-transcripts is required.")


def _runner_environment(args: argparse.Namespace) -> dict[str, str]:
    env = os.environ.copy()
    path_parts: list[str] = []
    if args.env_prefix:
        path_parts.append(os.path.join(args.env_prefix, "bin"))
    path_parts.append(env.get("PATH", ""))
    env["PATH"] = os.pathsep.join(path_parts)
    env["ORIONGENO_RUNNER"] = sys.executable
    project_root = str(_project_root())
    existing_pythonpath = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = project_root if not existing_pythonpath else os.pathsep.join([project_root, existing_pythonpath])
    return env


def run_evidence(args: argparse.Namespace) -> dict[str, object]:
    args = _prepare_args(args)
    _validate_args(args)
    os.makedirs(args.work_dir, exist_ok=True)

    with open(args.execution_config, "w", encoding="utf-8") as config_handle:
        json.dump(build_snakemake_config(args), config_handle, indent=2, sort_keys=True)
        config_handle.write("\n")

    command = build_evidence_command(args)
    summary: dict[str, object] = {
        "oriongeno_version": __version__,
        "operation": "oriongeno_external_evidence",
        "backend": "snakemake",
        "work_dir": args.work_dir,
        "command": command,
        "execution_config": args.execution_config,
        "outputs": {
            "gff": args.output_gff,
            "proteins": args.output_proteins,
            "transcripts": args.output_transcripts,
            "summary": _snakemake_summary_path(args),
        },
    }
    tissue_manifest = args.output_gff + ".tissue/tissue_annotation.manifest.json"
    if tissue_manifest in command:
        summary["outputs"]["tissue_manifest"] = tissue_manifest
    if args.dry_run:
        if args.summary:
            summary_dir = os.path.dirname(args.summary)
            if summary_dir:
                os.makedirs(summary_dir, exist_ok=True)
            with open(args.summary, "w", encoding="utf-8") as summary_handle:
                json.dump(summary, summary_handle, indent=2, sort_keys=True)
                summary_handle.write("\n")
        print(" ".join(command))
        return summary

    logging.info("Running OrionGeno evidence workflow in %s", args.work_dir)
    logging.info("OrionGeno evidence command: %s", " ".join(command))
    subprocess.run(
        command,
        cwd=args.work_dir,
        env=_runner_environment(args),
        check=True,
    )

    return summary


def build_evidence_parser(prog: str = "oriongeno external-evidence") -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog=prog,
        description="Run the full OrionGeno external-evidence workflow.",
    )
    parser.add_argument(
        "--snakemake",
        default="snakemake",
        help="Snakemake executable used by the external-evidence workflow.",
    )
    parser.add_argument("--genome", required=True, help="Input genome FASTA.")
    parser.add_argument("--rnaseq-list", default="", help="RNA-seq input list.")
    parser.add_argument("--est", default="", help="Related-species transcript FASTA.")
    parser.add_argument("--proteins", default="", help="Related-species protein FASTA.")
    parser.add_argument("--cds", default="", help="External CDS GFF for this genome.")
    parser.add_argument("--swissprot", default="", help="SwissProt FASTA fallback.")
    parser.add_argument("--mito-contigs", default="", help="Mitochondrial contig list.")
    parser.add_argument("--extra-gff", default="", help="Extra feature GFF.")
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
    parser.add_argument("--summary", default="", help="Optional evidence run summary JSON.")
    parser.add_argument(
        "--work-dir",
        required=True,
        help="Evidence working directory. Intermediate files are kept here.",
    )
    parser.add_argument(
        "--env-prefix",
        default=DEFAULT_ENV_PREFIX,
        help="Conda prefix whose bin directory is added after the OrionGeno evidence bin.",
    )
    parser.add_argument("--threads", type=int, default=EVIDENCE_DEFAULTS["threads"])
    parser.add_argument("--max-intron", default="", help="Override evidence max intron size.")
    parser.add_argument("--ploidy", default="", help="Genome ploidy for evidence workflow.")
    parser.add_argument("--lncrna-min-tpm", default=EVIDENCE_DEFAULTS["lncrna_min_tpm"], type=float, help="Minimum lncRNA TPM.")
    parser.add_argument(
        "--min-protein-length",
        default=EVIDENCE_DEFAULTS["min_protein_length"],
        type=int,
        help="Minimum ORF length in amino acids.",
    )
    parser.add_argument("--functional", action="store_true", help="Run functional annotation.")
    parser.add_argument("--partial", action="store_true", help="Keep partial CDS transcripts.")
    parser.add_argument("--debug", action="store_true", help="Keep incomplete outputs after a failed evidence job.")
    parser.add_argument("--verbose", action="store_true", help="Print the evidence workflow's shell commands.")
    parser.add_argument("--dry-run", action="store_true", help="Validate and print the evidence command.")
    return parser


if __name__ == "__main__":
    run_evidence(build_evidence_parser().parse_args())
