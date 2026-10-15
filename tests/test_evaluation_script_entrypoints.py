import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest


pytestmark = pytest.mark.skipif(
    sys.platform == "win32"
    or any(shutil.which(tool) is None for tool in ("bash", "gffread", "trmap")),
    reason="Evaluation integration requires bash, gffread, and trmap",
)

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ("evaluate_gffcompare.sh", "evaluate_gffcompare_protein_coding.sh")


@pytest.fixture
def evaluation_case(tmp_path):
    work = tmp_path / "caller with spaces"
    work.mkdir()
    coding = "ATG" + "CAA" * 58 + "TAA"
    genome = list("C" * 1000)
    genome[100:190] = coding[:90]
    genome[300:390] = coding[90:]
    (work / "genome.fa").write_text(">chr1\n" + "".join(genome) + "\n")
    for name, prefix in (("reference.gff3", "r"), ("query.gff3", "q")):
        rows = [
            "##gff-version 3",
            f"chr1\tTest\tgene\t81\t410\t.\t+\t.\tID={prefix}g",
            f"chr1\tTest\tmRNA\t81\t410\t.\t+\t.\tID={prefix}t;Parent={prefix}g",
        ]
        for start, end in ((81, 190), (301, 410)):
            rows.append(f"chr1\tTest\texon\t{start}\t{end}\t.\t+\t.\tParent={prefix}t")
        for start, end in ((101, 190), (301, 390)):
            rows.append(f"chr1\tTest\tCDS\t{start}\t{end}\t.\t+\t0\tParent={prefix}t")
        (work / name).write_text("\n".join(rows) + "\n")
    temporary = work / "temporary files"
    temporary.mkdir()
    extra_python_path = work / "extra modules"
    extra_python_path.mkdir()
    env = os.environ.copy()
    env["TMPDIR"] = str(temporary)
    env["PYTHONPATH"] = str(extra_python_path)
    return work, env


def run_evaluator(script, case):
    work, env = case
    return subprocess.run(
        ["bash", str(script), "-r", "reference.gff3", "-q", "query.gff3",
         "-g", "genome.fa", "-o", "evaluation output"],
        cwd=work, env=env, text=True, capture_output=True,
    )


@pytest.mark.parametrize("script_name", SCRIPTS)
@pytest.mark.parametrize("through_symlink", [False, True])
def test_evaluator_resolves_package_without_changing_caller_directory(
    evaluation_case, script_name, through_symlink
):
    work, _ = evaluation_case
    script = ROOT / "tools" / script_name
    if through_symlink:
        link = work / "evaluation command.sh"
        link.symlink_to(script)
        script = link
    result = run_evaluator(script, evaluation_case)
    assert result.returncode == 0, result.stderr
    assert "Correct transcripts: 1 Matched reference transcripts: 1" in result.stdout
    assert "Transcript Sensitivity: 100 Precision: 100 F1: 100" in result.stdout
    assert "CDS Sensitivity: 100 Precision: 100 F1: 100" in result.stdout
    assert list((work / "evaluation output").glob("*.matched_locus_gene_CDS"))


def test_protein_coding_evaluator_preserves_helper_failure(evaluation_case):
    work, env = evaluation_case
    executables = work / "fake executables"
    executables.mkdir()
    helper = executables / "python"
    helper.write_text("#!/usr/bin/env bash\necho 'simulated helper import failure' >&2\nexit 7\n")
    helper.chmod(0o755)
    env["PATH"] = str(executables) + os.pathsep + env["PATH"]
    result = run_evaluator(ROOT / "tools" / SCRIPTS[1], evaluation_case)
    assert result.returncode == 7
    assert "simulated helper import failure" in result.stderr
    assert "has no protein-coding transcripts" not in result.stderr
    assert "Transcript/CDS and gene evaluations" not in result.stdout


@pytest.mark.parametrize("script_name", SCRIPTS)
def test_transcript_matching_allows_terminal_exon_extension(evaluation_case, script_name):
    work, _ = evaluation_case
    query = work / "query.gff3"
    query.write_text(query.read_text().replace("\t410\t", "\t910\t"))
    result = run_evaluator(ROOT / "tools" / script_name, evaluation_case)
    assert result.returncode == 0, result.stderr
    assert "Transcript Sensitivity: 100 Precision: 100 F1: 100" in result.stdout
    assert "CDS Sensitivity: 100 Precision: 100 F1: 100" in result.stdout


@pytest.mark.parametrize("script_name", SCRIPTS)
def test_transcript_matching_does_not_relax_splice_coordinates(evaluation_case, script_name):
    work, _ = evaluation_case
    query = work / "query.gff3"
    query.write_text(query.read_text().replace("\texon\t81\t190\t", "\texon\t81\t191\t"))
    result = run_evaluator(ROOT / "tools" / script_name, evaluation_case)
    assert result.returncode == 0, result.stderr
    assert "Correct transcripts: 0 Matched reference transcripts: 0" in result.stdout
    assert "CDS Sensitivity: 100 Precision: 100 F1: 100" in result.stdout
