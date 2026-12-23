"""Smoke tests for evidence_tools CLI commands.

These tests ensure all CLI commands can be invoked without crashing.
They don't verify correctness, just that the basic infrastructure works.
"""

import importlib
import subprocess
import sys
from pathlib import Path

import pytest

from oriongeno import __version__

# Get the project root
PROJECT_ROOT = Path(__file__).parent.parent


class TestCLIBasics:
    """Test basic CLI functionality."""

    def test_main_cli_version(self):
        """The public CLI exposes the installed package version."""
        result = subprocess.run(
            [sys.executable, "-m", "oriongeno", "--version"],
            cwd=PROJECT_ROOT,
            capture_output=True,
            text=True,
        )

        assert result.returncode == 0
        assert result.stdout.strip() == __version__
        assert result.stderr == ""

    def test_main_cli_help(self):
        """Test that main CLI --help works."""
        result = subprocess.run(
            [sys.executable, "-m", "oriongeno", "--help"],
            cwd=PROJECT_ROOT,
            capture_output=True,
            text=True,
        )
        # Help should return 0
        assert result.returncode == 0

    @pytest.mark.parametrize(
        "command",
        [
            "multi",
            "external-evidence",
            "evidence-export",
            "evidence-merge",
            "dropped-transcripts",
            "tissue-annotate",
            "rna-search",
            "rna-download",
            "protein-search",
            "protein-download",
        ],
    )
    def test_main_cli_subcommand_help(self, command):
        """Test that documented top-level CLI subcommands expose help."""
        result = subprocess.run(
            [sys.executable, "-m", "oriongeno", command, "--help"],
            cwd=PROJECT_ROOT,
            capture_output=True,
            text=True,
        )
        assert result.returncode == 0
        assert "usage:" in result.stdout

    @pytest.mark.parametrize("flag", ["-h", "--help"])
    def test_evidence_tools_cli_root_help(self, flag):
        """Test that the evidence-tools root help exits successfully."""
        result = subprocess.run(
            [sys.executable, "-m", "oriongeno.evidence_tools.cli", flag],
            cwd=PROJECT_ROOT,
            capture_output=True,
            text=True,
        )
        assert result.returncode == 0
        assert "Usage: oriongeno evidence-helper" in result.stdout
        assert "bam-preflight" in result.stdout
        assert result.stderr == ""


# Expected public routes are independent of the dispatcher's implementation.
# A missing registration, wrong entry point, or lost/reordered argument must fail.
HELPER_ROUTES = [
    ("add-cds-to-gff", "gff_annotation_tools", "add_cds_to_gff_main", "sysargv"),
    ("add-features", "gff_annotation_tools", "add_features_main", "argv"),
    ("assign-class-code", "gff_annotation_tools", "assign_class_code_main", "sysargv"),
    ("bam-preflight", "bam_preflight", "main", "argv"),
    ("check-cds", "check_cds", "main", "sysargv"),
    ("combine-gene-protein-gff", "protein_evidence.combine", "combine_gene_protein_gff_main", "sysargv"),
    ("compute-junction-counts", "junction_tools", "compute_junction_counts_main", "sysargv"),
    ("compute-junction-scores", "junction_tools", "compute_junction_scores_main", "sysargv"),
    ("compute-junction-scores-bed", "junction_tools", "compute_junction_scores_bed_main", "argv"),
    ("convert-miniprot-gff", "protein_evidence.miniprot", "convert_miniprot_gff_main", "sysargv"),
    ("deduplicate-proteins", "protein_evidence.deduplication", "deduplicate_proteins_main", "argv"),
    ("detect-readthrough-exons", "readthrough_tools", "detect_readthrough_exons_main", "argv"),
    ("detect-readthroughs", "readthrough_tools", "detect_readthroughs_main", "sysargv"),
    ("evidence-inline", "evidence_inline", "main", "argv"),
    ("splice-training", "splice_training", "main", "argv"),
    ("extract-utr-transcripts", "transcript_tools", "extract_utr_transcripts_main", "sysargv"),
    ("fasta-tool", "fasta_tool", "main", "argv"),
    ("filter-by-class-code", "gff_annotation_tools", "filter_by_class_code_main", "argv"),
    ("filter-by-local-abundance", "gff_annotation_tools", "filter_by_local_abundance_main", "sysargv"),
    ("filter-junctions", "junction_tools", "filter_junctions_main", "argv"),
    ("filter-unused-proteins", "protein_evidence.unused", "filter_unused_proteins_main", "sysargv"),
    ("fix-palign-splice-sites", "gff_annotation_tools", "fix_palign_splice_sites_main", "argv"),
    ("fix-splice-junctions", "junction_tools", "fix_splice_junctions_main", "sysargv"),
    ("fix-suspect-introns", "gff_annotation_tools", "fix_suspect_introns_main", "sysargv"),
    ("functional-annotation-fasta", "functional_annotation", "fasta_main", "argv"),
    ("functional-annotation-gff", "functional_annotation", "gff_main", "argv"),
    ("get-splice-sites", "junction_tools", "get_splice_sites_main", "argv"),
    ("junction-read-stats", "junction_read_stats", "main", "argv"),
    ("orf-long", "orf_predictor", "main", "long-orfs"),
    ("orf-predict", "orf_predictor", "main", "predict"),
    ("prediction-splice-qc", "prediction_splice_qc", "main", "argv"),
    ("reassign-transcripts", "transcript_tools", "reassign_transcripts_main", "argv"),
    ("remove-readthrough-exons", "readthrough_tools", "remove_readthrough_exons_main", "sysargv"),
    ("rnaseq-manifest", "rnaseq_manifest", "main", "argv"),
    ("score-transcripts-with-hmms", "transcript_tools", "score_transcripts_with_hmms_main", "sysargv"),
    ("snap-tools", "snap_tools", "main", "argv"),
    ("tbl-to-gff", "gff_annotation_tools", "tbl_to_gff_main", "argv"),
]


@pytest.mark.parametrize("command,module_name,entry,mode", HELPER_ROUTES,
                         ids=[route[0] for route in HELPER_ROUTES])
def test_helper_dispatch_preserves_target_and_arguments(monkeypatch, command, module_name, entry, mode):
    from oriongeno.evidence_tools.cli import main

    module = importlib.import_module(f"oriongeno.evidence_tools.{module_name}")
    arguments = ["input with spaces.gff", "--output", "result.gff"]
    calls = []
    monkeypatch.setattr(sys, "argv", ["original-cli"])

    def capture(*args):
        if mode == "sysargv":
            assert args == ()
            calls.append(sys.argv[1:])
        else:
            assert len(args) == 1
            calls.append(list(args[0]))

    monkeypatch.setattr(module, entry, capture)
    main([command, *arguments])
    expected = [mode, *arguments] if mode in {"long-orfs", "predict"} else arguments
    assert calls == [expected]


def test_helper_help_lists_supported_routes(capsys):
    from oriongeno.evidence_tools.cli import main

    main(["--help"])
    listed = {line.strip() for line in capsys.readouterr().out.splitlines() if line.startswith("  ")}
    assert listed == {route[0] for route in HELPER_ROUTES}
