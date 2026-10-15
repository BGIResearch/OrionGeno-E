"""Keep the distributed demo complete and prevent accidental input mixing."""

import gzip
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import sys

import pytest


REPO = Path(__file__).resolve().parents[1]
DEMO = REPO / "examples" / "bam_protein"


def test_distributed_inputs_are_complete_and_fingerprinted():
    manifest = json.loads((DEMO / "inputs" / "manifest.json").read_text())
    for name, expected in manifest["files"].items():
        payload = (DEMO / "inputs" / name).read_bytes()
        assert len(payload) == expected["bytes"]
        assert hashlib.sha256(payload).hexdigest() == expected["sha256"]
    genome = (DEMO / "inputs" / "genome.fna").read_text().splitlines()
    assert genome[0] == ">NC_003070.9"
    assert len("".join(genome[1:])) == manifest["genome_bases"]
    proteins = (DEMO / "inputs" / "proteins.faa").read_text()
    assert sum(line.startswith(">") for line in proteins.splitlines()) == manifest["protein_records"]


def test_bam_dictionary_matches_the_small_genome():
    # BAM is BGZF-compressed; stdlib gzip reads concatenated blocks, so this
    # packaging regression does not add pysam to the unit-test dependencies.
    with gzip.open(DEMO / "inputs" / "rnaseq.bam", "rb") as handle:
        assert handle.read(4) == b"BAM\x01"
        text = handle.read(struct.unpack("<i", handle.read(4))[0])
        assert b"@PG" not in text
        assert struct.unpack("<i", handle.read(4))[0] == 1
        name = handle.read(struct.unpack("<i", handle.read(4))[0])
        length = struct.unpack("<i", handle.read(4))[0]
    assert name == b"NC_003070.9\x00"
    assert length == 200_000


def test_prediction_features_and_parents_stay_within_region():
    ids, parents, genes = set(), set(), 0
    for line in (DEMO / "inputs" / "oriongeno.gff3").read_text().splitlines():
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        assert len(fields) == 9 and fields[0] == "NC_003070.9"
        assert 1 <= int(fields[3]) <= int(fields[4]) <= 200_000
        attrs = dict(item.split("=", 1) for item in fields[8].split(";") if "=" in item)
        if "ID" in attrs:
            assert attrs["ID"] not in ids
            ids.add(attrs["ID"])
        if "Parent" in attrs:
            parents.update(attrs["Parent"].split(","))
        genes += fields[2] == "gene"
    assert parents <= ids
    assert genes == 59


def invoke(*args):
    return subprocess.run(
        [sys.executable, str(DEMO / "run_demo.py"), *map(str, args)],
        capture_output=True, text=True,
    )


def test_preparation_is_portable_and_repeatable(tmp_path):
    output = tmp_path / "run"
    result = invoke("--prepare-only", "--output", output)
    assert result.returncode == 0, result.stderr
    config_path = output / "config.json"
    config = json.loads(config_path.read_text())
    assert config["enable_oriongeno_prediction"] is False
    assert config["enable_external_evidence_run"] is True
    assert config["evidence_merge"]["mode"] == "Nonlinear"
    assert Path(config["genome"]).is_file()
    assert Path(config["oriongeno_gff"]).is_file()
    assert (output / "rnaseq.list").read_text() == f"{DEMO / 'inputs' / 'rnaseq.bam'} bam\n"
    before = config_path.stat().st_mtime_ns
    assert invoke("--prepare-only", "--output", output).returncode == 0
    assert config_path.stat().st_mtime_ns == before
    rejected = invoke("--prepare-only", "--output", output, "--merge-mode", "Original")
    assert rejected.returncode != 0 and "choose a new --output" in rejected.stderr
    assert json.loads(config_path.read_text()) == config


@pytest.mark.parametrize("arguments, message", [
    (["--genome", "custom.fna"], "Supply --genome, --bam and --proteins together"),
    (["--genome", "custom.fna", "--bam", "custom.bam", "--proteins", "custom.faa"],
     "Custom inputs also need --checkpoint or --oriongeno-gff"),
    (["--cores", "0"], "must be at least 1"),
])
def test_invalid_requests_do_not_create_run_files(tmp_path, arguments, message):
    output = tmp_path / "invalid"
    result = invoke("--prepare-only", "--output", output, *arguments)
    assert result.returncode != 0
    assert message in result.stderr
    assert not output.exists()


@pytest.mark.parametrize("predict", [False, True])
def test_custom_inputs_use_the_requested_prediction_source(tmp_path, predict):
    # Reuse real small inputs but explicitly request them as user data.
    output = tmp_path / "custom"
    arguments = [
        "--prepare-only", "--output", output,
        "--genome", DEMO / "inputs" / "genome.fna",
        "--bam", DEMO / "inputs" / "rnaseq.bam",
        "--proteins", DEMO / "inputs" / "proteins.faa",
    ]
    if predict:
        checkpoint = tmp_path / "checkpoint"
        checkpoint.mkdir()
        arguments += ["--checkpoint", checkpoint]
    else:
        arguments += ["--oriongeno-gff", DEMO / "inputs" / "oriongeno.gff3"]
    result = invoke(*arguments)
    assert result.returncode == 0, result.stderr
    config = json.loads((output / "config.json").read_text())
    assert config["enable_oriongeno_prediction"] is predict
    if predict:
        assert config["checkpoint"] == str(checkpoint)
        assert "oriongeno_gff" not in config
    else:
        assert "checkpoint" not in config
        assert config["oriongeno_gff"] == str(DEMO / "inputs" / "oriongeno.gff3")
