"""Scheduling, dependency and shell failure regressions without PyTorch."""

import csv
import gzip
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from types import SimpleNamespace

import pytest

from workflow.lib.benchmark_summary import collect_benchmark_rows
from workflow.lib.runtime_resources import (
    alignment_threads,
    checkpoint_inputs,
    hisat2_index_components,
    hisat2_index_extension,
    validate_hisat2_index,
)
from workflow.lib.workflow_config import resolve_config_paths, validate_config


ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("allocated", [1, 2, 3, 8, 10, 64])
@pytest.mark.parametrize("align,sort", [(8, 2), (2, 8), (1, 1)])
def test_concurrent_tools_share_allocated_cpus(allocated, align, sort):
    a, s = alignment_threads(allocated, align, sort)
    assert 1 <= a <= align
    assert 1 <= s <= sort
    assert a + s <= max(2, allocated)
    assert a + s == min(max(2, allocated), align + sort)


@pytest.mark.parametrize("extension", ["ht2", "ht2l"])
def test_index_requires_eight_nonempty_components(tmp_path, extension):
    prefix = tmp_path / "genome"
    parts = [Path(f"{prefix}.{n}.{extension}") for n in range(1, 9)]
    for part in parts:
        part.write_bytes(b"index")
    assert validate_hisat2_index(prefix) == [str(p) for p in parts]
    parts[-1].write_bytes(b"")
    with pytest.raises(ValueError, match="all eight"):
        validate_hisat2_index(prefix)
    parts[-1].unlink()
    with pytest.raises(ValueError, match="all eight"):
        validate_hisat2_index(prefix)


def test_index_cannot_mix_small_and_large_components(tmp_path):
    for n in range(1, 9):
        (tmp_path / f"index.{n}.{'ht2' if n < 5 else 'ht2l'}").write_bytes(b"data")
    with pytest.raises(ValueError):
        validate_hisat2_index(tmp_path / "index")


@pytest.mark.parametrize("size,extension", [(121000000, "ht2"), (2**32 - 1, "ht2"), (2**32, "ht2l")])
def test_index_format_uses_decompressed_fasta_size(monkeypatch, size, extension):
    monkeypatch.setattr(Path, "stat", lambda self: SimpleNamespace(st_size=size))
    assert hisat2_index_extension("genome.fa") == extension
    assert len(hisat2_index_components("index", extension)) == 8


def test_index_components_reject_invalid_format():
    with pytest.raises(ValueError, match="Invalid HISAT2"):
        hisat2_index_components("index", "bad")


def test_checkpoint_tracks_selected_weights_and_shards(tmp_path):
    (tmp_path / "config.json").write_text("{}")
    (tmp_path / "optimizer.pt").write_bytes(b"training only")
    (tmp_path / "pytorch_model.bin").write_bytes(b"weights")
    assert set(checkpoint_inputs(tmp_path)) == {str(tmp_path / name) for name in
                                               ("config.json", "pytorch_model.bin")}
    index = tmp_path / "model.safetensors.index.json"
    index.write_text(json.dumps({"weight_map": {"a": "one.safetensors", "b": "two.safetensors"}}))
    assert set(checkpoint_inputs(tmp_path)) == {str(tmp_path / name) for name in
        ("config.json", "model.safetensors.index.json", "one.safetensors", "two.safetensors")}
    (tmp_path / "model.safetensors").write_bytes(b"preferred")
    assert checkpoint_inputs(tmp_path) == [str(tmp_path / "config.json"), str(tmp_path / "model.safetensors")]


def test_missing_checkpoint_has_concrete_input_dependencies(tmp_path):
    assert checkpoint_inputs(tmp_path) == [str(tmp_path / "config.json"), str(tmp_path / "model.safetensors")]


def test_overlapping_benchmark_scan_roots_are_deduplicated(tmp_path):
    logs = tmp_path / "logs"
    logs.mkdir()
    with (logs / "predict.benchmark.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerows([["s", "max_rss"], [1, 100], [2, 200]])
    rows = collect_benchmark_rows([str(tmp_path), str(logs)])
    assert len(rows) == 1
    assert rows[0]["seconds"] == "2"
    assert rows[0]["max_rss_mb"] == "200"


def test_prediction_resource_and_window_settings_validate(tmp_path):
    cfg = dict(threads=8, diagnostic_tail_lines=20, enable_oriongeno_prediction=True,
               enable_external_evidence_run=False, genome="genome.fa", checkpoint="model",
               oriongeno_gff="prediction.gff", evidence_gff="evidence.gff", merged_output="merged.gff",
               evidence_merge={"mode": "Original"}, oriongeno_model_qc={"enabled": False},
               prediction={"threads": 0, "mem_mb": -1, "window_task_size": 0, "window_sizing": "bad"})
    errors = "\n".join(validate_config(cfg))
    for key in ("threads", "mem_mb", "window_task_size", "window_sizing"):
        assert f"prediction.{key}" in errors
    cfg["prediction"] = dict(threads=4, mem_mb=16000, window_task_size=32, window_sizing="compact",
                             benchmark="logs/predict.benchmark.tsv")
    cfg["base_dir"] = str(tmp_path)
    assert resolve_config_paths(cfg) == []
    assert validate_config(cfg) == []
    assert cfg["prediction"]["benchmark"] == str(tmp_path / "logs/predict.benchmark.tsv")


def rule_shell(file, rule):
    source = (ROOT / "workflow" / file).read_text()
    block = source.split(f"rule {rule}:", 1)[1]
    return re.search(r'shell:\s+r"""(.*?)"""', block, re.S).group(1)


def executable(path, source):
    path.write_text(f"#!{sys.executable}\n" + source)
    path.chmod(0o755)


@pytest.mark.skipif(sys.platform == "win32", reason="Workflow shell requires bash")
@pytest.mark.parametrize("file,rule,aligner", [
    ("evidence_transcript_short_alignments.smk", "rnaseq_short_alignment", "hisat2"),
    ("evidence_transcript_short_alignments.smk", "rnaseq_single_short_alignment", "hisat2"),
    ("evidence_transcript_long_est_alignments.smk", "rnaseq_mix_short_alignment", "hisat2"),
    ("evidence_transcript_long_est_alignments.smk", "rnaseq_long_alignment", "minimap2"),
    ("evidence_transcript_long_est_alignments.smk", "rnaseq_mix_long_alignment", "minimap2"),
    ("evidence_transcript_long_est_alignments.smk", "est_alignment", "minimap2"),
])
def test_alignment_failure_is_not_hidden_by_successful_sort(tmp_path, file, rule, aligner):
    formatter = pytest.importorskip("snakemake.utils").format
    work = tmp_path / "with spaces"
    work.mkdir()
    (work / "bin").mkdir()
    executable(work / "bin" / aligner, "import sys\nprint('@SQ\\tSN:chr1\\tLN:20')\nsys.exit(3)\n")
    executable(work / "bin/samtools", "import sys\nsys.stdout.write(sys.stdin.read())\n")
    reads = work / "reads.fq"
    reads.write_text("@r\nACGT\n+\nIIII\n")
    intron = work / "intron.txt"
    intron.write_text("1000\n")
    prefix = work / "index"
    for n in range(1, 9):
        Path(f"{prefix}.{n}.ht2").write_bytes(b"data")
    params = SimpleNamespace(env_prefix=str(work), runner=sys.executable,
        validator=str(ROOT / "workflow/lib/runtime_resources.py"), index_prefix=str(prefix),
        hisat2_threads=1, samtools_sort_threads=0, minimap2_threads=1, minimap_preset="splice",
        format_flag="", expected_first_char="@", align_err=str(work / "align.err"),
        tmp_sorted=str(work / "temp.bam"), tmp_bam=str(work / "temp.bam"), sort_tmp=str(work / "sort"))
    output = work / "final.bam"
    command = formatter(rule_shell("rules/" + file, "oriongeno_evidence_" + rule),
        params=params, input=SimpleNamespace(genome=str(reads), reads=str(reads), read1=str(reads),
                                            read2=str(reads), est=str(reads), max_intron=str(intron)),
        output=SimpleNamespace(sorted_bam=str(output), bam=str(output)), log=str(work / "rule.log"),
        wildcards=SimpleNamespace(sample="sample"))
    result = subprocess.run(["bash", "-euo", "pipefail", "-c", command], capture_output=True, text=True)
    assert result.returncode == 3, result.stderr
    assert not output.exists()


@pytest.mark.skipif(sys.platform == "win32", reason="Workflow shell requires bash")
@pytest.mark.parametrize("extension", ["ht2", "ht2l"])
@pytest.mark.parametrize("exit_code,parts", [(0, 8), (7, 8), (0, 1)])
def test_index_rule_uses_threads_and_only_publishes_complete_build(tmp_path, exit_code, parts, extension):
    formatter = pytest.importorskip("snakemake.utils").format
    (tmp_path / "bin").mkdir()
    executable(tmp_path / "bin/hisat2-build", "import sys\nfrom pathlib import Path\n"
        "assert sys.argv[1:3] == ['-p', '3']\n"
        f"assert ('--large-index' in sys.argv) == {extension == 'ht2l'}\n"
        f"for n in range(1, {parts + 1}): Path(sys.argv[-1]+f'.{{n}}.{extension}').write_bytes(b'index')\n"
        f"sys.exit({exit_code})\n")
    format_file = tmp_path / "format.txt"
    format_file.write_text(extension + "\n")
    for n in range(1, 9):
        (tmp_path / f"index.{n}.{extension}").write_bytes(b"previous build")
    command = formatter(rule_shell("rules/evidence_transcript_manifest_index.smk", "oriongeno_evidence_hisat2_index"),
        params=SimpleNamespace(env_prefix=str(tmp_path), index_prefix=str(tmp_path / "index"),
                               runner=sys.executable, validator=str(ROOT / "workflow/lib/runtime_resources.py"),
                               format_flag="--large-index" if extension == "ht2l" else ""),
        input=SimpleNamespace(genome="genome.fa", format=str(format_file)),
        wildcards=SimpleNamespace(index_ext=extension), log=str(tmp_path / "rule.log"), threads=3)
    result = subprocess.run(["bash", "-euo", "pipefail", "-c", command], capture_output=True, text=True)
    assert (result.returncode == 0) == (exit_code == 0 and parts == 8)
    if result.returncode:
        assert (tmp_path / f"index.8.{extension}").read_bytes() == b"previous build"
    else:
        assert all(Path(p).read_bytes() == b"index" for p in hisat2_index_components(tmp_path / "index", extension))


@pytest.mark.skipif(sys.platform == "win32", reason="Workflow shell requires bash")
def test_prediction_only_gzip_cpu_budget_and_weight_replacement(tmp_path):
    pytest.importorskip("snakemake")
    genome = tmp_path / "genome.fa.gz"
    with gzip.open(genome, "wt") as handle:
        handle.write(">chr1\nACGT\n")
    model = tmp_path / "model"
    model.mkdir()
    (model / "config.json").write_text("{}")
    weights = model / "pytorch_model.bin"
    weights.write_bytes(b"first weights")
    runner = tmp_path / "predictor"
    executable(runner, "import sys,os,json\nfrom pathlib import Path\n"
        "Path(sys.argv[sys.argv.index('--output')+1]).write_text(json.dumps(dict(args=sys.argv, "
        "budget=os.environ['ORIONGENO_CPU_BUDGET'], omp=os.environ['OMP_NUM_THREADS'])))\n")
    output = tmp_path / "run/prediction.gff"
    cfg = dict(base_dir=str(tmp_path / "run"), runner=str(runner), genome=str(genome),
        checkpoint=str(model), oriongeno_gff=str(output), enable_oriongeno_prediction=True,
        enable_external_evidence_run=False, evidence_merge={"mode": "Original"},
        oriongeno_splice_qc={"enabled": False}, oriongeno_model_qc={"enabled": False},
        prediction=dict(devices="0", threads=6, window_sizing="compact-short", window_task_size=7))
    configfile = tmp_path / "config.json"
    configfile.write_text(json.dumps(cfg))
    env = dict(os.environ, PYTHONPATH=str(ROOT))
    command = [sys.executable, "-m", "snakemake", "-s", str(ROOT / "workflow/Snakefile"),
               "--configfile", str(configfile), "--cores", "2", str(output)]
    def invoke(extra=()):
        result = subprocess.run(command + list(extra), cwd=tmp_path, env=env, capture_output=True, text=True)
        assert result.returncode == 0, result.stdout + result.stderr
        return result.stdout + result.stderr
    invoke()
    capture = json.loads(output.read_text())
    assert capture["budget"] == "2"
    assert capture["omp"] == "1"
    assert capture["args"][capture["args"].index("--window-sizing") + 1] == "compact-short"
    assert capture["args"][capture["args"].index("--window-task-size") + 1] == "7"
    assert (tmp_path / "run/work/evidence/genome.fa").read_text() == ">chr1\nACGT\n"
    assert "Nothing to be done" in invoke(["-n"])
    weights.write_bytes(b"replacement weights with different content")
    os.utime(weights, (output.stat().st_mtime + 2, output.stat().st_mtime + 2))
    assert "oriongeno_predict" in invoke(["-n"])


def workflow_command(configfile, *targets):
    return [sys.executable, "-m", "snakemake", "-s", str(ROOT / "workflow/Snakefile"),
            "--configfile", str(configfile), "--cores", "2", "--rerun-incomplete", *map(str, targets)]


def invoke_workflow(command, cwd, *, success=True):
    result = subprocess.run(command, cwd=cwd, env=dict(os.environ, PYTHONPATH=str(ROOT)),
                            capture_output=True, text=True, timeout=90)
    text = result.stdout + result.stderr
    assert (result.returncode == 0) == success, text
    return text


@pytest.mark.skipif(sys.platform == "win32", reason="Workflow shell requires bash")
@pytest.mark.skipif(shutil.which("samtools") is None, reason="requires samtools")
def test_bam_preflight_target_checks_all_provided_bams_without_running_annotation(tmp_path):
    pytest.importorskip("snakemake")
    demo_inputs = ROOT / "examples/bam_protein/inputs"
    bam = demo_inputs / "rnaseq.bam"
    manifest = tmp_path / "rnaseq.list"
    manifest.write_text(f"{bam} bam\n{bam} bam_isoseq\n{bam} {bam} bam_mix\n")
    genome = tmp_path / "genome.fna.gz"
    sequence = (demo_inputs / "genome.fna").read_text()
    genome.write_bytes(gzip.compress(sequence.replace(">NC_003070.9", ">Chr3").encode()))
    config_path = tmp_path / "config.json"
    output = tmp_path / "run"
    config_path.write_text(json.dumps({
        "base_dir": str(output),
        "genome": str(genome),
        "external_evidence": {"rnaseq_list": str(manifest)},
    }))
    command = workflow_command(config_path, "bam_preflight", "--show-failed-logs")
    message = invoke_workflow(command, tmp_path, success=False)
    assert "BAM contains references absent from the genome: NC_003070.9" in message

    genome.write_bytes(gzip.compress(sequence.encode()))
    invoke_workflow(command, tmp_path)
    reports = sorted((output / "work/evidence").glob("*.preflight.json"))
    assert [report.name for report in reports] == [
        "tissue1.provided_primary_bam.preflight.json",
        "tissue2.provided_primary_bam.preflight.json",
        "tissue3.provided_long_bam.preflight.json",
        "tissue3.provided_primary_bam.preflight.json",
    ]
    assert all(json.loads(report.read_text())["status"] == "passed" for report in reports)
    assert not (output / "results").exists()


@pytest.mark.skipif(sys.platform == "win32", reason="Workflow shell requires bash")
def test_reuse_minimal_config_merges_without_a_genome(tmp_path):
    pytest.importorskip("snakemake")
    annotation = ROOT / "examples/bam_protein/inputs/oriongeno.gff3"
    template = (ROOT / "workflow/config/evidence_merge.reuse.minimal.yaml").read_text()
    config = tmp_path / "reuse.yaml"
    config.write_text(template.replace("/absolute/path/to/runs/my_assembly_merge", str(tmp_path))
                      .replace("/absolute/path/to/oriongeno.gff3", str(annotation))
                      .replace("/absolute/path/to/evidence.gff3", str(annotation)))
    invoke_workflow(workflow_command(config), tmp_path)
    assert (tmp_path / "results/oriongeno_evidence.merged.gff").is_file()


@pytest.mark.skipif(sys.platform == "win32", reason="Workflow shell requires bash")
def test_config_report_refreshes_for_values_but_not_json_order(tmp_path):
    pytest.importorskip("snakemake")
    config = dict(base_dir=str(tmp_path / "run"), threads=8,
                  enable_oriongeno_prediction=False, enable_external_evidence_run=False,
                  evidence_merge={"mode": "Original"}, oriongeno_model_qc={"enabled": False},
                  oriongeno_splice_qc={"enabled": False})
    path = tmp_path / "config.json"
    path.write_text(json.dumps(config))
    command = workflow_command(path, "workflow_config_report")
    invoke_workflow(command, tmp_path)
    report = tmp_path / "run/logs/workflow_config.json"
    initial_mtime = report.stat().st_mtime_ns
    assert json.loads(report.read_text())["runtime"]["threads"] == 8
    # Rewriting the file with the same resolved values must not invalidate it.
    path.write_text(json.dumps(dict(reversed(list(config.items()))), indent=2))
    assert "Nothing to be done" in invoke_workflow(command, tmp_path)
    assert report.stat().st_mtime_ns == initial_mtime
    config["threads"] = 5
    path.write_text(json.dumps(config))
    invoke_workflow(command, tmp_path)
    assert json.loads(report.read_text())["runtime"]["threads"] == 5
    # Command-line overrides must participate in the same dependency too.
    invoke_workflow(command + ["--config", "threads=3"], tmp_path)
    assert json.loads(report.read_text())["runtime"]["threads"] == 3
    assert "Nothing to be done" in invoke_workflow(command + ["--config", "threads=3"], tmp_path)


@pytest.mark.skipif(sys.platform == "win32", reason="Workflow shell requires bash")
def test_index_component_recovery_and_selective_resume(tmp_path):
    pytest.importorskip("snakemake")
    toolenv = tmp_path / "tools"
    (toolenv / "bin").mkdir(parents=True)
    calls = tmp_path / "calls.txt"
    fail = tmp_path / "fail-build"
    executable(toolenv / "bin/hisat2-build", "import sys\nfrom pathlib import Path\n"
        f"with Path({str(calls)!r}).open('a') as f: f.write('build\\n')\n"
        f"broken = Path({str(fail)!r}).exists()\n"
        "for n in range(1, 2 if broken else 9): Path(sys.argv[-1]+f'.{n}.ht2').write_bytes(b'index')\n"
        "sys.exit(23 if broken else 0)\n")
    executable(toolenv / "bin/hisat2", "import sys\nfrom pathlib import Path\n"
        "prefix=sys.argv[sys.argv.index('-x')+1]\n"
        "assert all(Path(prefix+f'.{n}.ht2').is_file() for n in range(1,9))\n"
        f"with Path({str(calls)!r}).open('a') as f: f.write('align\\n')\n"
        "print('@SQ\\tSN:chr1\\tLN:20')\n")
    executable(toolenv / "bin/samtools", "import sys\nsys.stdout.write(sys.stdin.read())\n")
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr1\nACGTACGTACGTACGTACGT\n")
    reads = tmp_path / "reads.fq"
    reads.write_text("@r\nACGT\n+\nIIII\n")
    manifest = tmp_path / "reads.list"
    manifest.write_text(f"{reads} fastq\n")
    config = dict(base_dir=str(tmp_path / "run"), runner=sys.executable, env_prefix=str(toolenv),
        genome=str(genome), enable_oriongeno_prediction=False, enable_external_evidence_run=True,
        evidence_merge={"mode": "Original"}, oriongeno_model_qc={"enabled": False},
        oriongeno_splice_qc={"enabled": False},
        external_evidence=dict(rnaseq_list=str(manifest), max_intron=1000))
    configpath = tmp_path / "config.json"
    configpath.write_text(json.dumps(config))
    work = tmp_path / "run/work/evidence"
    bam = work / "tissue1.bam.sorted.bam"
    command = workflow_command(configpath, bam)
    invoke_workflow(command, tmp_path)
    assert calls.read_text().splitlines() == ["build", "align"]
    assert "Nothing to be done" in invoke_workflow(command, tmp_path)
    # An old success marker cannot hide a missing component during resumed mapping.
    (work / "align-build.success").touch()
    (work / "genome.fa.hst.4.ht2").unlink()
    bam.unlink()
    invoke_workflow(command, tmp_path)
    assert calls.read_text().splitlines() == ["build", "align"] * 2
    assert "Nothing to be done" in invoke_workflow(command, tmp_path)
    # A changed alignment setting must reuse the intact index.
    config["external_evidence"]["max_intron"] = 2000
    configpath.write_text(json.dumps(config))
    invoke_workflow(command, tmp_path)
    assert calls.read_text().splitlines().count("build") == 2
    assert calls.read_text().splitlines().count("align") == 3
    # A changed reference must rebuild the format decision and the index.
    genome.write_text(">chr1\nACGTACGTACGTACGTACGTA\n")
    invoke_workflow(command, tmp_path)
    assert calls.read_text().splitlines().count("build") == 3
    assert calls.read_text().splitlines().count("align") == 4
    assert "Nothing to be done" in invoke_workflow(command, tmp_path)
    # A failed partial build cannot release the downstream alignment. Retry is automatic.
    (work / "genome.fa.hst.6.ht2").unlink()
    bam.unlink()
    fail.touch()
    invoke_workflow(command, tmp_path, success=False)
    assert calls.read_text().splitlines().count("align") == 4
    assert not bam.exists()
    fail.unlink()
    invoke_workflow(command, tmp_path)
    assert len(validate_hisat2_index(work / "genome.fa.hst")) == 8
    assert calls.read_text().splitlines().count("align") == 5
    assert "Nothing to be done" in invoke_workflow(command, tmp_path)
