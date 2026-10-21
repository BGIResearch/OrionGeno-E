import csv
import io
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from oriongeno.evidence_tools.protein_evidence import (
    coding,
    models,
    output as protein_output,
    unused,
)
from oriongeno.evidence_tools.readthrough_tools import detect_readthrough_lines
from oriongeno.evidence_tools.splice_training import training_site_count
from oriongeno.evidence_tools.streams.annotation import k_std_locus_input_lines
from oriongeno.evidence_tools.streams.pseudogene import label_pseudogene_lines
from oriongeno.evidence_tools.transcript_tools import score_transcript_lines


def test_total_training_sites_keeps_paired_guard_separate():
    sites = ["don chr 100 + 1", "acc chr 199 + 1", "acc chr 299 + 1", "don chr 100 + 2"]
    assert training_site_count(sites) == 1
    assert training_site_count(sites, all_sites=True) == 3


def test_readthrough_check_uses_all_remaining_isoforms():
    lines = []
    for i, (start, end) in enumerate([(1, 1000), (10, 50), (70, 100), (150, 200), (300, 350)]):
        lines.append(f"chr\tRNA\tmRNA\t{start}\t{end}\t.\t+\t.\tID=t{i};locus=L\n")
        for kind in ("exon", "CDS"):
            lines.append(f"chr\tRNA\t{kind}\t{start}\t{end}\t.\t+\t.\tParent=t{i}\n")
    assert detect_readthrough_lines(lines) == ["t0\n"]
    assert detect_readthrough_lines(lines[:12]) == []


def coding_span_fixture():
    lines = []
    for tid, intervals in [("a", [(100, 200), (1000, 1100)]), ("b", [(300, 316)])]:
        lines.append(f"chr\tRNA\tmRNA\t100\t1100\t.\t+\t.\tID={tid};EvidenceProteinID=p\n")
        for start, end in intervals:
            lines.append(f"chr\tRNA\tCDS\t{start}\t{end}\t.\t+\t0\tParent={tid}\n")
    return lines


def test_locus_input_uses_full_coding_span_and_preserves_short_spans():
    rows = [line.split("\t") for line in k_std_locus_input_lines(coding_span_fixture())]
    assert len(rows) == 2
    assert [(r[3], r[4]) for r in rows] == [("108", "1092"), ("300", "316")]
    assert all(r[2] == "mRNA" for r in rows)


@pytest.mark.skipif(shutil.which("gffread") is None, reason="gffread not installed")
def test_locus_clustering_connects_nested_coding_spans():
    result = subprocess.run(
        ["gffread", "--cluster-only"],
        input="".join(k_std_locus_input_lines(coding_span_fixture())),
        text=True,
        capture_output=True,
        check=True,
    )
    assert result.stdout.count("\tlocus\t") == 1
    assert result.stdout.count("\tmRNA\t") == 2


@pytest.mark.parametrize("start,expected_end", [(0, 15), (3, 6), (6, 15)])
def test_stop_at_sequence_origin_can_recover_downstream_start(start, expected_end):
    assert coding._fix_in_frame_stops_keep_frame(
        start, 15, "TAATAAATGCAATAA", models.CombineState()
    ) == (start, expected_end)


def test_clipping_does_not_relax_coding_length_fraction(monkeypatch):
    state = models.CombineState()
    state.transcript = {"t": "chr\tRNA\ttranscript\t1\t300\t.\t+\t.\tID=t"}
    state.transcript_cds = {"t": "p"}
    state.transcript_class = {"t": "="}
    state.protein_start = {"p": -299}
    state.protein_end = {"p": 300}
    state.transcript_ori = {"t": "+"}
    state.transcript_cds_start = {"t": -299}
    state.transcript_cds_end = {"t": 300}
    state.transcript_seqs = {"t": "ATG" + "CAA" * 98 + "TAA"}
    monkeypatch.setattr(coding, "compute_cds_start_on_transcript", lambda *args: -300)
    monkeypatch.setattr(coding, "protein_cds_length", lambda *args: 600)
    coding.process_coding_transcripts(state)
    assert state.transcript_class["t"] == "NA"
    assert "too short can't fix" in "".join(state.stdout)


def test_protein_selection_minimum_and_external_exemption():
    scores = [
        (99.0, "a", "p_EXTERNAL", 2),
        (90.0, "a", "p1", 2),
        (89.0, "a", "p2", 2),
        (4.0, "b", "p3", 2),
    ]
    assert unused._choose_scores(scores, 0.98, 5) == {"p1", "p2"}
    assert unused._choose_scores(scores, 0.9999, 5) == {"p1"}


def test_protein_filter_without_complete_or_scored_models():
    assert unused.filter_unused_protein_lines([">chr\n", "ATGCAATAA\n"], [], [], [], []) == []


@pytest.mark.parametrize("negative,expected", [(None, -4.0), ([], 2.3)])
def test_splice_score_bias_with_and_without_negative_model(negative, expected):
    transcripts = [
        "chr\tRNA\ttranscript\t10\t180\t.\t+\t.\tID=t\n",
        "chr\tRNA\texon\t10\t60\t.\t+\t.\tParent=t\n",
        "chr\tRNA\texon\t130\t180\t.\t+\t.\tParent=t\n",
    ]
    rows = score_transcript_lines(
        transcripts, [">chr\n", "ACGT" * 60], [], negative_hmm_lines=negative
    )
    fields = next(row.split() for row in rows if row.startswith("t "))
    assert [float(value) for value in fields[2:5]] == pytest.approx([expected] * 3)


@pytest.mark.parametrize("prefix", ["MSTRG", "STRG"])
def test_final_rna_filters_and_audit_membership(prefix):
    state = models.CombineState(final_pass=True, lncRNA_TPM=0.5)
    state.genome_seqs = {"chr": "C" * 3000}
    for i, (samples, tpm, exon_count) in enumerate(
        [(1, 2, 2), (2, 0.5, 2), (2, 0.49, 2), (2, 2, 1)]
    ):
        tid = f"t{i}"
        start = i * 500 + 1
        state.transcript_u[tid] = f"chr\tRNA\ttranscript\t{start}\t{start + 299}\t.\t+\t.\tID={tid}"
        state.transcript_gff_u[tid] = [
            f"chr\tRNA\texon\t{start + j * 150}\t{start + j * 150 + 119}\t.\t+\t.\tParent={tid}"
            for j in range(exon_count)
        ]
        state.original_transcript_name[tid] = f"{prefix}.{i}:{samples}:{tpm}"
        state.transcripts_only_loci[f"L{i}"] = tid
    result = models.CombineResult()
    protein_output.output_lnc_loci(state, result)
    output = "".join(result.u_gff)
    assert output.count("\tlnc_RNA\t") == 1
    assert f"{prefix}.1:2:0.5" in output
    audit = list(csv.DictReader(io.StringIO(result.lncrna_report), delimiter="\t"))
    assert len(audit) == 4
    assert [r["in_final_annotation"] for r in audit] == ["0", "1", "0", "0"]
    assert [r["classification"] for r in audit] == [
        "unresolved", "provisional_lncRNA", "unresolved", "not_lncRNA_length"
    ]
    assert "insufficient_sample_support" in audit[0]["reasons"]
    assert "single_exon_requires_support_review" in audit[3]["reasons"]
    assert all(
        (row["classification"] == "provisional_lncRNA") == (row["in_final_annotation"] == "1")
        for row in audit
    )


def test_processed_copy_removes_only_its_cds_independent_of_record_order():
    blast = ["copy-mRNA-1 100 98 99 200 parent-mRNA-1\n"]
    gff = [
        "chr\tX\tCDS\t1\t9\t.\t+\t0\tParent=copy-mRNA-1,good-mRNA-1\n",
        "chr\tX\tmRNA\t1\t9\t.\t+\t.\tParent=copy;ID=copy-mRNA-1\n",
        "chr\tX\tgene\t1\t9\t.\t+\t.\tID=copy;gene_biotype=protein_coding\n",
        "chr\tX\texon\t1\t9\t.\t+\t.\tParent=copy-mRNA-1\n",
    ]
    defects = [
        "candidate_gene_id\tcandidate_transcript_id\tevidence_status\tsequence_quality\tcoding_retention_status\tprotein_alignment_defects\n",
        "copy\tcopy-mRNA-1\tpseudogene_candidate_with_internal_stop\tunambiguous_reference_sequence\tnot_assessed\t[]\n",
    ]
    labeled = label_pseudogene_lines(blast, gff, defects)
    assert labeled[0].endswith("Parent=good-mRNA-1\n")
    assert "pseudo=true" in labeled[1]
    assert labeled[-1] == gff[-1]
    assert label_pseudogene_lines([], gff, defects[:1]) == gff


@pytest.mark.skipif(sys.platform == "win32", reason="Workflow shell requires bash")
@pytest.mark.parametrize("negative", [False, True])
def test_unused_protein_rule_forwards_pwm_and_exon_bases(tmp_path, negative):
    formatter = pytest.importorskip("snakemake.utils").format
    root = Path(__file__).resolve().parents[1]
    source = (root / "workflow/rules/evidence_model_post_splice_orfs.smk").read_text()
    rule = source.split("    rule oriongeno_evidence_unused_protein_splice_scores:", 1)[1].split(
        "    rule ", 1
    )[0]
    shell = re.search(r'shell:\s+r"""(.*?)"""', rule, re.S).group(1)
    work = tmp_path / "with spaces"
    work.mkdir()
    runner = work / "capture"
    runner.write_text(
        "#!" + sys.executable + "\nimport sys,json\n"
        "if 'score-transcripts-with-hmms' in sys.argv: print(json.dumps(sys.argv[4:]))\n"
        "else: print(sys.stdin.read())\n"
    )
    runner.chmod(0o755)
    inputs = SimpleNamespace(
        genome=str(work / "genome.fa"),
        pwm=str(work / "positive.pwm"),
        negative_pwm=str(work / "negative.pwm"),
        splice_combined_unused_proteins=str(work / "unused.gff"),
    )
    for value in vars(inputs).values():
        Path(value).write_text("data\n")
    if not negative:
        Path(inputs.negative_pwm).write_text("")
    output = SimpleNamespace(protein_splice_scores=str(work / "scores"))
    params = SimpleNamespace(
        runner=str(runner),
        env_prefix=sys.prefix,
        exon_bases=5,
        tmp_protein_splice_scores=str(work / "scores.tmp"),
    )
    script = formatter(
        shell, input=inputs, output=output, params=params, log=str(work / "score.log")
    )
    subprocess.run(["bash", "-e", "-c", script], check=True)
    args = json.loads(Path(output.protein_splice_scores).read_text())
    assert args[1:3] == [inputs.genome, inputs.pwm]
    assert args[3:5] == ["--exon-bases", "5"]
    assert args[5:] == (["--negative-hmm", inputs.negative_pwm] if negative else [])
