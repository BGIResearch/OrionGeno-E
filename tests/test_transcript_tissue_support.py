"""Transcript support in global and tissue-labelled RNA assemblies."""

import json
from io import StringIO
from pathlib import Path

import pytest

from oriongeno.evidence_tools.evidence_inline import main
from oriongeno.evidence_tools.streams.transcripts import multi_tissue_merge_gtf_lines
from oriongeno.merge.cli import build_evidence_merge_parser, run_evidence_merge


def gtf(tid):
    return [
        f'chr1\tRNA\t{kind}\t10\t99\t.\t+\t.\ttranscript_id "{tid}";\n'
        for kind in ("transcript", "exon")
    ]


def test_tissue_support_preserves_global_counts_and_tpm(tmp_path):
    labels = ["heart"] * 5 + ["liver"] * 10 + ["brain"] * 11 + ["lung"] * 6
    samples = tmp_path / "samples"
    samples.write_text(
        "A 1.50 1 q5\n"             # 1/5
        "B 2 1 q27\n"               # 1/6
        "C 3 2 q6 q15\n"            # 2/10
        "D 4 2 q16 q26\n"           # 2/11
        "E 100 1 q6\n"              # TPM alone
        "F 6 2 q6 q27\n"            # 1/10 and 1/6
        "G 7 4 q6 q16 q26 q27\n"    # global support alone
        "H 8 3 q16 q17 q26\n"       # 3/11
    )
    out = StringIO()
    main(
        ["multi-tissue-merge-gtf", str(samples), str(len(labels)), "--tissue-labels", json.dumps(labels)],
        stdin=StringIO("".join(line for tid in "ABCDEFGH" for line in gtf(tid))),
        stdout=out,
    )
    assert out.getvalue().splitlines(keepends=True) == (
        gtf("A:1:1.50") + gtf("C:2:3") + gtf("E:1:100") + gtf("G:4:7") + gtf("H:3:8")
    )


def test_unlabelled_and_single_tissue_keep_global_cutoff():
    lines = gtf("A") + gtf("B") + gtf("C")
    samples = ["A 99 1", "B 1 2", "C 100 1"]
    expected = gtf("B:2:1") + gtf("C:1:100")
    assert multi_tissue_merge_gtf_lines(lines, samples, 20) == expected
    queries = ["A 99 1 q1", "B 1 2 q1 q20", "C 100 1 q2"]
    for label in ("", "liver"):
        assert multi_tissue_merge_gtf_lines(lines, queries, 20, [label] * 20) == expected


def test_est_and_unlabelled_queries_only_contribute_to_global_support():
    labels = ["", "heart", ""] + ["liver"] * 18
    samples = ["A 2 1 q1", "B 2 1 q2", "C 2 1 q3", "D 2 2 q3 q4"]
    lines = gtf("A") + gtf("B") + gtf("C") + gtf("D")
    assert multi_tissue_merge_gtf_lines(lines, samples, 20, labels) == gtf("B:1:2") + gtf("D:2:2")


@pytest.mark.parametrize("record", ["A 1 1 q0", "A 1 2 q1 q1", "A 1 2 q1", "A 1 1 q3"])
def test_invalid_support_indices_fail(record):
    with pytest.raises(ValueError, match="query IDs"):
        multi_tissue_merge_gtf_lines(gtf("A"), [record], 2, ["brain", "liver"])


def merge(tmp_path, raw, support):
    prediction, evidence, output = (tmp_path / name for name in ("raw.gff", "empty.gff", "final.gff"))
    prediction.write_text(raw)
    evidence.write_text("##gff-version 3\n")
    args = ["--mode", "Original", "--oriongeno", str(prediction), "--evidence", str(evidence),
            "--output", str(output)]
    if support:
        args.extend(["--tissue-support", str(support)])
    summary = run_evidence_merge(build_evidence_merge_parser().parse_args(args))
    manifest = json.loads(Path(summary["run_manifest"]).read_text())
    assert any(entry["kind"] == "tissue_support" for entry in manifest["inputs"]) == bool(support)
    rows = [line.split("\t") for line in output.read_text().splitlines() if not line.startswith("#")]
    assert all("tissue=" not in row[8] for row in rows if row[2] in {"gene", "exon", "CDS"})
    return {row[8].split(";")[0]: row[8] for row in rows if row[2] in {"mRNA", "lnc_RNA"}}


@pytest.mark.parametrize("global_only", [False, True])
def test_gff_tissue_support_uses_each_filtered_panel(tmp_path, global_only):
    labels = ["brain", "left lung, A", "left lung, A"] + [""] * 18
    samples = tmp_path / "tracking"
    samples.write_text("A 1 1 q1\nB 1 3 q1 q2 q4\nC 100 1 q2\nD 100 1 q4\n")
    panel = "".join("".join(gtf(tid)).replace("\t10\t99\t", f"\t{i}\t{i+89}\t")
                    for i, tid in enumerate("ABCD", 1))
    support = tmp_path / "support.tsv"
    main(["multi-tissue-merge-gtf", str(samples), str(len(labels)), "--tissue-labels", json.dumps(labels),
          "--tissue-support-out", str(support), *(["--global-only"] if global_only else [])],
         stdin=StringIO(panel), stdout=StringIO())
    raw = "".join(f"chr1\tO\tlnc_RNA\t{i}\t{i+89}\t.\t+\t.\tID=t{i};Parent=g{i}\n"
                  f"chr1\tO\texon\t{i}\t{i+89}\t.\t+\t.\tParent=t{i}\n" for i in range(1, 6))
    rows = merge(tmp_path, raw, support)
    assert ("tissue=brain;tissue_support=1/1" in rows["ID=OrionGeno_t1"]) == (not global_only)
    assert "tissue=brain,left%20lung%2C%20A;tissue_support=1/1,1/2" in rows["ID=OrionGeno_t2"]
    assert "tissue=left%20lung%2C%20A;tissue_support=1/2" in rows["ID=OrionGeno_t3"]
    assert all("tissue=" not in rows[f"ID=OrionGeno_t{i}"] for i in (4, 5))


def test_single_library_matches_complete_chain_and_strand(tmp_path):
    support = tmp_path / "support.tsv"
    transcript, exon = gtf("a")
    panel = transcript + exon.replace("10\t99", "10\t25") + exon.replace("10\t99", "50\t99")
    main(["single-tissue-merge-gtf", "--tissue-labels", '["heart"]', "--tissue-support-out", str(support)],
         stdin=StringIO(panel + panel), stdout=StringIO())
    raw = ("chr1\tO\tmRNA\t1\t100\t.\t+\t.\tID=t;Parent=g\n"
           "chr1\tO\texon\t1\t25\t.\t+\t.\tParent=t\n"
           "chr1\tO\texon\t50\t100\t.\t+\t.\tParent=t\n")
    assert "tissue=heart;tissue_support=1/1" in merge(tmp_path, raw, support)["ID=OrionGeno_t"]
    for different in (raw.replace("\t+\t", "\t-\t"), raw.replace("\t25\t", "\t26\t")):
        assert "tissue=" not in merge(tmp_path, different, support)["ID=OrionGeno_t"]
    assert "tissue=" not in merge(tmp_path, raw, None)["ID=OrionGeno_t"]


def test_repeated_chain_counts_distinct_libraries_and_rejects_unknown_indices(tmp_path):
    support = tmp_path / "support.tsv"
    support.write_text('["heart", "heart", "heart"]\nchr1\t+\t10,99\t1\nchr1\t+\t10,99\t1,2\n')
    raw = ("chr1\tO\tmRNA\t10\t99\t.\t+\t.\tID=t;Parent=g;tissue=stale;tissue_support=1/1\n"
           "chr1\tO\texon\t10\t99\t.\t+\t.\tParent=t\n")
    attrs = merge(tmp_path, raw, support)["ID=OrionGeno_t"]
    assert "tissue=heart;tissue_support=2/3" in attrs and "stale" not in attrs
    support.write_text('["heart"]\nchr1\t+\t10,99\t2\n')
    with pytest.raises(ValueError, match="library indices"):
        merge(tmp_path, raw, support)
