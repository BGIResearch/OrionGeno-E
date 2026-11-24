"""Execute the default scheduler with tool doubles; no GPU is required in CI."""

import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

from workflow.lib.config_report import build_config_report
from workflow.lib.config_validation import validate_config


ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("key,option", [("debug", "--keep-incomplete"), ("verbose", "--printshellcmds")])
@pytest.mark.parametrize("value", [False, True])
def test_removed_yaml_flags_fail_with_actionable_message(key, option, value):
    config = dict(threads=8, oriongeno_gff="p.gff", evidence_gff="e.gff", merged_output="out.gff",
                  external_evidence={key: value}, evidence_merge={"mode": "Original"},
                  enable_external_evidence_run=False, oriongeno_model_qc={"enabled": False})
    assert any(f"external_evidence.{key} was removed" in message and option in message
               for message in validate_config(config))
    report = build_config_report(config)
    assert "debug" not in report["external_evidence"]
    assert "verbose" not in report["external_evidence"]


def executable(path, source):
    path.write_text(f"#!{sys.executable}\n" + source)
    path.chmod(0o755)


@pytest.mark.skipif(sys.platform == "win32", reason="Workflow launcher requires bash")
@pytest.mark.parametrize("config,extra,expected", [
    ({"threads": 8, "external_evidence": {"threads": 4}}, [], 8),
    ({"external_evidence": {"threads": 4}}, [], 8),
    ({"threads": 16, "external_evidence": {"threads": 4}}, [], 16),
    ({"threads": 8}, ["--cores", "12"], 12),
])
def test_launcher_total_cores_are_independent_of_evidence_budget(tmp_path, config, extra, expected):
    pytest.importorskip("yaml")
    stub = tmp_path / "snakemake"
    executable(stub, "import sys,json\n"
        "print('7.32.4' if '--version' in sys.argv else 'ARGS='+json.dumps(sys.argv[1:]))\n")
    configfile = tmp_path / "config.json"
    configfile.write_text(json.dumps(config))
    env = dict(os.environ, SNAKEMAKE_BIN=str(stub), CONFIGFILE=str(configfile),
               PATH=str(Path(sys.executable).parent) + os.pathsep + os.environ.get("PATH", ""))
    result = subprocess.run(["bash", str(ROOT / "workflow/run_workflow.sh"), "-n", *extra],
                            env=env, capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stdout + result.stderr
    args = json.loads(next(line[5:] for line in result.stdout.splitlines() if line.startswith("ARGS=")))
    assert args.count("--cores") == 1
    assert args[args.index("--cores") + 1] == str(expected)


@pytest.mark.skipif(sys.platform == "win32", reason="Workflow launcher requires bash")
@pytest.mark.parametrize("extra,expected", [
    ([], 4096), (["--resources", "gpu=1"], 4096),
    (["--resources", "mem_mb=2048", "gpu=1"], 2048),
    (["--resources=mem_mb=2048", "gpu=1"], 2048),
    (["--resources", "mem_mb=8192"], 4096),
])
def test_launcher_enforces_memory_without_losing_gpu_resources(tmp_path, extra, expected):
    pytest.importorskip("yaml")
    stub = tmp_path / "snakemake"
    executable(stub, "import sys,json\nprint('7.32.4' if '--version' in sys.argv "
                    "else 'ARGS='+json.dumps(sys.argv[1:]))\n")
    configfile = tmp_path / "config.json"
    configfile.write_text(json.dumps(dict(memory_mb=4096)))
    env = dict(os.environ, SNAKEMAKE_BIN=str(stub), CONFIGFILE=str(configfile),
               PATH=str(Path(sys.executable).parent) + os.pathsep + os.environ.get("PATH", ""))
    result = subprocess.run(["bash", str(ROOT / "workflow/run_workflow.sh"), "-n", *extra],
                            env=env, capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stdout + result.stderr
    args = json.loads(next(line[5:] for line in result.stdout.splitlines() if line.startswith("ARGS=")))
    resource_args = []
    for index, arg in enumerate(args):
        if arg == "--resources":
            for value in args[index + 1:]:
                if value.startswith("-"):
                    break
                resource_args.append(value)
        elif arg.startswith("--resources="):
            resource_args.append(arg[len("--resources="):])
    assert [value for value in resource_args if value.startswith("mem_mb=")] == [f"mem_mb={expected}"]
    if "gpu=1" in extra:
        assert "gpu=1" in args


@pytest.mark.skipif(sys.platform == "win32", reason="Workflow shell requires bash")
def test_default_eight_cores_schedule_prediction_and_index_together(tmp_path):
    pytest.importorskip("snakemake")
    toolenv = tmp_path / "tools"
    (toolenv / "bin").mkdir(parents=True)
    pred_start, pred_end = tmp_path / "prediction_start", tmp_path / "prediction_end"
    cpu_start = tmp_path / "index_start"
    capture = tmp_path / "budgets.json"
    runner = tmp_path / "runner"
    executable(runner, "import sys,os,time,json\nfrom pathlib import Path\n"
        "if sys.argv[1:4] != ['-m','oriongeno','multi']:\n"
        "    os.execv(sys.executable,[sys.executable,*sys.argv[1:]])\n"
        f"Path({str(pred_start)!r}).write_text(str(time.time_ns()))\n"
        f"Path({str(capture)!r}).write_text(json.dumps(dict(cpu=os.environ['ORIONGENO_CPU_BUDGET'])))\n"
        "deadline=time.monotonic()+20\n"
        f"while not Path({str(cpu_start)!r}).exists():\n"
        "    if time.monotonic()>deadline: raise RuntimeError('CPU evidence did not overlap prediction')\n"
        "    time.sleep(0.05)\n"
        "Path(sys.argv[sys.argv.index('--output')+1]).write_text('prediction')\n"
        f"Path({str(pred_end)!r}).write_text(str(time.time_ns()))\n")
    executable(toolenv / "bin/hisat2-build", "import sys,time\nfrom pathlib import Path\n"
        "assert sys.argv[1:3] == ['-p','4']\n"
        f"assert Path({str(pred_start)!r}).exists(), 'prediction must start first'\n"
        f"assert not Path({str(pred_end)!r}).exists()\n"
        f"Path({str(cpu_start)!r}).write_text(str(time.time_ns()))\n"
        "for n in range(1,9): Path(sys.argv[-1]+f'.{n}.ht2').write_bytes(b'index')\n")
    executable(toolenv / "bin/hisat2", "import sys\n"
        "assert sys.argv[sys.argv.index('-p')+1] == '3'\nprint('@SQ\\tSN:chr1\\tLN:20')\n")
    executable(toolenv / "bin/samtools", "import sys\n"
        "assert sys.argv[sys.argv.index('-@')+1] == '0'\nsys.stdout.write(sys.stdin.read())\n")
    genome, reads, manifest = (tmp_path / name for name in ("genome.fa", "reads.fq", "reads.list"))
    genome.write_text(">chr1\nACGTACGTACGTACGTACGT\n")
    reads.write_text("@r\nACGT\n+\nIIII\n")
    manifest.write_text(f"{reads} fastq\n")
    model = tmp_path / "model"
    model.mkdir()
    (model / "config.json").write_text("{}")
    (model / "pytorch_model.bin").write_bytes(b"scheduler test")
    # Keep every CPU/thread setting at the public default.
    config = dict(base_dir=str(tmp_path / "run"), runner=str(runner), env_prefix=str(toolenv),
                  genome=str(genome), checkpoint=str(model), prediction={"devices": "0"},
                  evidence_merge={"mode": "Original"}, oriongeno_splice_qc={"enabled": False},
                  oriongeno_model_qc={"enabled": False},
                  external_evidence={"rnaseq_list": str(manifest), "max_intron": 1000})
    configfile = tmp_path / "config.json"
    configfile.write_text(json.dumps(config))
    prediction = tmp_path / "run/results/oriongeno/oriongeno.gff"
    bam = tmp_path / "run/work/evidence/tissue1.bam.sorted.bam"
    command = [sys.executable, "-m", "snakemake", "-s", str(ROOT / "workflow/Snakefile"),
               "--configfile", str(configfile), "--cores", "8", "--resources", "mem_mb=64000", "gpu=1",
               "--", str(prediction), str(bam)]
    result = subprocess.run(command, cwd=tmp_path, env=dict(os.environ, PYTHONPATH=str(ROOT)),
                            capture_output=True, text=True, timeout=90)
    assert result.returncode == 0, result.stdout + result.stderr
    assert int(pred_start.read_text()) <= int(cpu_start.read_text()) <= int(pred_end.read_text())
    assert json.loads(capture.read_text())["cpu"] == "4"
    assert prediction.exists() and bam.exists()


def test_protein_alignment_dag_does_not_wait_for_rna_assembly(tmp_path):
    pytest.importorskip("snakemake")
    genome, proteins, reads, manifest, prediction = (
        tmp_path / name for name in ("genome.fa", "proteins.fa", "reads.fq", "reads.list", "prediction.gff")
    )
    genome.write_text(">chr1\nATGAAATAA\n")
    proteins.write_text(">p\nMK\n")
    reads.write_text("@r\nATGAAA\n+\nIIIIII\n")
    manifest.write_text(f"{reads} fastq\n")
    prediction.write_text("##gff-version 3\n")
    config = dict(base_dir=str(tmp_path / "run"), genome=str(genome),
                  enable_oriongeno_prediction=False, oriongeno_gff=str(prediction),
                  evidence_merge={"mode": "Original"}, oriongeno_splice_qc={"enabled": False},
                  external_evidence={"rnaseq_list": str(manifest), "proteins": str(proteins)})
    configfile = tmp_path / "config.json"
    configfile.write_text(json.dumps(config))
    result = subprocess.run(
        [sys.executable, "-m", "snakemake", "-s", str(ROOT / "workflow/Snakefile"),
         "--configfile", str(configfile), "--cores", "4", "-n", "oriongeno_evidence_protein_alignment"],
        cwd=tmp_path, env=dict(os.environ, PYTHONPATH=str(ROOT)),
        capture_output=True, text=True, timeout=60,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert "oriongeno_evidence_protein_alignment" in result.stdout
    assert "oriongeno_evidence_transcript_merge" not in result.stdout
    assert "oriongeno_evidence_rnaseq_short_alignment" not in result.stdout
