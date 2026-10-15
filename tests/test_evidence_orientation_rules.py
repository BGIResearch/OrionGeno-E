"""Execute the empty-candidate orientation branch through the shipped rules."""
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import textwrap

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.skipif(sys.platform == "win32" or not shutil.which("gffread"),
                    reason="Orientation integration requires bash and gffread")
def test_empty_reverse_orientation_candidate_set_is_supported(tmp_path):
    pytest.importorskip("snakemake")
    transcripts = tmp_path / "transcripts.gtf"
    transcripts.write_text(
        'chr1\tRNA\texon\t1\t9\t.\t+\t.\tgene_id "g"; transcript_id "t";\n'
        'chr1\tRNA\texon\t21\t29\t.\t+\t.\tgene_id "g"; transcript_id "t";\n'
    )
    alignment = tmp_path / "protein.gff"
    alignment.write_text("##gff-version 3\n")
    binary = tmp_path / "bin"
    binary.mkdir()
    (binary / "gffread").symlink_to(shutil.which("gffread"))
    calls = tmp_path / "compare_calls.txt"
    # The empty reverse branch must never invoke gffcompare. Only the final
    # comparison of the original, nonempty transcripts is allowed.
    compare = binary / "gffcompare"
    compare.write_text(
        f"#!{sys.executable}\nimport sys\nfrom pathlib import Path\n"
        f"assert Path(sys.argv[-1]) == Path({str(transcripts)!r})\n"
        "prefix = sys.argv[sys.argv.index('-o') + 1]\n"
        "Path(prefix + '.annotated.gtf').write_text(Path(sys.argv[-1]).read_text())\n"
        f"with open({str(calls)!r}, 'a') as output: output.write('compare\\n')\n"
    )
    compare.chmod(0o755)
    final_prefix = tmp_path / "final"
    values = dict(
        EVIDENCE_MERGED_TRANSCRIPTS_GTF=str(transcripts),
        EVIDENCE_FIXED_ALIGNMENT_GFF=str(alignment),
        EVIDENCE_REVERSED_TRANSCRIPTS_GTF=str(tmp_path / "reversed.gtf"),
        EVIDENCE_PROTREF_REVERSED_ANNOTATED_GTF=str(tmp_path / "reverse.annotated.gtf"),
        EVIDENCE_MISORIENTED_TRANSCRIPTS=str(tmp_path / "misoriented.txt"),
        EVIDENCE_ORIENTED_TRANSCRIPTS_GTF=str(transcripts),
        EVIDENCE_PROTREF_ANNOTATED_GTF=str(final_prefix) + ".annotated.gtf",
        EVIDENCE_GENOME_PREFIX="genome", EVIDENCE_LOG_DIR=str(tmp_path / "logs"),
        ENV_PREFIX=str(tmp_path), RUNNER=sys.executable,
    )
    source = (ROOT / "workflow/rules/evidence_model_orientation.smk").read_text()
    blocks = re.split(r"(?=^    rule )", source, flags=re.M)[1:]
    selected = {"oriongeno_evidence_reversed_single_exon_transcripts",
                "oriongeno_evidence_reversed_protref_compare",
                "oriongeno_evidence_misoriented_transcripts",
                "oriongeno_evidence_transcript_orientation"}
    rules = [textwrap.dedent(block) for block in blocks
             if block.split("rule ", 1)[1].split(":", 1)[0] in selected]
    assert len(rules) == len(selected)
    header = "import os\n" + "\n".join(f"{key}={value!r}" for key, value in values.items())
    header += f"\ndef _work_file(name): return {str(final_prefix)!r}\n"
    header += "rule all:\n    input: EVIDENCE_PROTREF_ANNOTATED_GTF\n"
    snakefile = tmp_path / "Snakefile"
    snakefile.write_text(header + "\n" + "\n".join(rules))
    command = [sys.executable, "-m", "snakemake", "-s", str(snakefile), "--cores", "1"]
    env = dict(os.environ, PYTHONPATH=str(ROOT))
    for attempt in range(2):
        result = subprocess.run(command, cwd=tmp_path, env=env, capture_output=True,
                                text=True, timeout=60)
        assert result.returncode == 0, result.stdout + result.stderr
        if attempt:
            assert "Nothing to be done" in result.stdout + result.stderr
    for key in ("EVIDENCE_REVERSED_TRANSCRIPTS_GTF", "EVIDENCE_PROTREF_REVERSED_ANNOTATED_GTF",
                "EVIDENCE_MISORIENTED_TRANSCRIPTS"):
        assert Path(values[key]).read_bytes() == b""
    assert Path(values["EVIDENCE_PROTREF_ANNOTATED_GTF"]).read_text() == transcripts.read_text()
    assert calls.read_text().splitlines() == ["compare"]
