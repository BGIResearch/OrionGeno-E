"""Exercise the RNA-list tissue stage with real existing alignment rules."""

import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

from test_tissue_integration import fixture_inputs, read_table


ROOT = Path(__file__).resolve().parents[1]
TOOLS = ("hisat2", "hisat2-build", "samtools", "stringtie")


@pytest.mark.skipif(sys.platform == "win32" or any(shutil.which(t) is None for t in TOOLS),
                    reason="requires Linux workflow and RNA tools")
def test_inline_tissues_quantify_once_and_reuse_alignments_when_renamed(tmp_path):
    pytest.importorskip("snakemake")
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    genome, annotation, sheet, _transcripts = fixture_inputs(inputs)
    records = list(csv.DictReader(sheet.open(), delimiter="\t"))
    manifest = inputs / "rnaseq.list"
    libraries = [(inputs / records[i]["sample_path"], inputs / records[i + 1]["sample_path"], records[i]["tissue"])
                 for i in range(0, len(records), 2)]

    def write_manifest(brain="brain"):
        manifest.write_text("".join(f"{r1} {r2} fastq {brain if tissue == 'brain' else tissue}\n"
                                    for r1, r2, tissue in libraries))
    write_manifest()
    proteins = inputs / "proteins.fa"
    proteins.write_text(">protein\n" + "M" * 100 + "\n")
    run = tmp_path / "run"
    run.mkdir()
    config = dict(base_dir=str(run), genome=str(genome), enable_oriongeno_prediction=False,
                  oriongeno_gff=str(annotation), evidence_merge={"mode": "Original"},
                  oriongeno_splice_qc={"enabled": False},
                  external_evidence=dict(rnaseq_list=str(manifest), proteins=str(proteins),
                                         max_intron=1000, tool_threads={"stringtie": 1}))
    configfile = run / "config.json"
    configfile.write_text(json.dumps(config))
    target = str(annotation) + ".tissue/tissue_annotation.manifest.json"
    command = [sys.executable, "-m", "snakemake", "-s", str(ROOT / "workflow/Snakefile"),
               "--configfile", str(configfile), "--cores", "2"]

    def execute(*args):
        result = subprocess.run([*command, *args], cwd=run, capture_output=True, text=True, timeout=180)
        assert result.returncode == 0, result.stdout + result.stderr
        return result.stdout + result.stderr

    # The normal default target includes tissue outputs for the merged annotation.
    plan = execute("-n")
    assert "oriongeno_tissue_annotation" in plan
    assert "oriongeno_evidence.merged.gff.tissue/tissue_annotation.manifest.json" in plan
    execute(target)
    output = Path(str(annotation) + ".tissue")
    resolved = read_table(output / "samples.resolved.tsv")
    assert len(resolved) == 4
    assert {row["layout"] for row in resolved} == {"bam"}
    assert {row["tissue"] for row in resolved} == {"brain", "liver", "heart"}
    assert not list((output / "work").glob("*.sorted.bam"))
    assert not list((output / "work").glob("*.align.log"))
    summary = {row["gene_id"]: row for row in read_table(output / "gene_tissue_summary.tsv")}
    assert summary["G1"]["enriched_tissue"] == "brain"
    assert summary["G5"]["specificity_class"] == "not_evaluable"
    bams = [Path(row["paths"]) for row in resolved]
    cached = [*bams, *(output / "work").glob("*.genes.tsv")]
    stamps = {p: p.stat().st_mtime_ns for p in cached}
    assert "Nothing to be done" in execute(target)
    write_manifest("cortex")
    execute(target)
    assert all(p.stat().st_mtime_ns == stamp for p, stamp in stamps.items())
    assert {row["tissue"] for row in read_table(output / "samples.resolved.tsv")} == {"cortex", "liver", "heart"}
    summary = {row["gene_id"]: row for row in read_table(output / "gene_tissue_summary.tsv")}
    assert summary["G1"]["enriched_tissue"] == "cortex"
