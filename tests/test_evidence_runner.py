from __future__ import annotations

import json
from pathlib import Path

import pytest

from oriongeno.evidence_runner import build_evidence_parser, run_evidence


def _required_files(tmp_path: Path) -> tuple[Path, Path]:
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr1\nACGT\n", encoding="utf-8")
    rnaseq = tmp_path / "rnaseq.list"
    rnaseq.write_text("/data/reads.bam bam\n", encoding="utf-8")
    return genome, rnaseq


@pytest.mark.parametrize("flags", [[], ["--debug"], ["--verbose"], ["--debug", "--verbose"]])
def test_external_evidence_defaults_to_canonical_snakemake_backend(tmp_path: Path, flags) -> None:
    genome, rnaseq = _required_files(tmp_path)
    work_dir = tmp_path / "work"
    parser = build_evidence_parser()
    args = parser.parse_args(
        [
            "--genome",
            str(genome),
            "--rnaseq-list",
            str(rnaseq),
            "--output-gff",
            str(tmp_path / "evidence.gff"),
            "--output-proteins",
            str(tmp_path / "proteins.fa"),
            "--output-transcripts",
            str(tmp_path / "transcripts.fa"),
            "--work-dir",
            str(work_dir),
            "--dry-run",
        ] + flags
    )

    report = run_evidence(args)
    execution_config = json.loads(Path(report["execution_config"]).read_text(encoding="utf-8"))

    assert "schema_version" not in report
    assert "schema_version" not in execution_config
    assert report["backend"] == "snakemake"
    assert report["command"][0] == "snakemake"
    assert execution_config["enable_external_evidence_run"] is True
    assert execution_config["external_evidence"]["rnaseq_list"] == str(rnaseq.resolve())
    assert execution_config["external_evidence"]["output_gff"] == str(
        (tmp_path / "evidence.gff").resolve()
    )
    assert execution_config["oriongeno_splice_qc"]["enabled"] is False
    assert execution_config["evidence_merge"]["mode"] == "Original"
    assert "backend" not in execution_config["external_evidence"]
    assert execution_config["external_evidence"]["lncrna_min_tpm"] == 0.5
    assert execution_config["external_evidence"]["min_protein_length"] == 75
    assert "debug" not in execution_config["external_evidence"]
    assert "verbose" not in execution_config["external_evidence"]
    assert ("--keep-incomplete" in report["command"]) == ("--debug" in flags)
    assert ("--printshellcmds" in report["command"]) == ("--verbose" in flags)
