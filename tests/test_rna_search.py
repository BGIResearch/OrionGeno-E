"""RNA discovery and download checks. Never contact ENA or read real FASTQs."""

import csv
import hashlib
import io
import json
import os
from http.client import IncompleteRead
from urllib.error import HTTPError
from urllib.parse import parse_qs, urlsplit

import pytest

from oriongeno.cli import main
from oriongeno.evidence_tools import ncbi_metadata, rna_plan, rna_search
from oriongeno.evidence_tools.rnaseq_manifest import build_manifest


def run(i, **changes):
    name = f"SRR{i:06d}"
    prefix = f"ftp.sra.ebi.ac.uk/vol1/fastq/{name[:6]}/{name}/{name}"
    row = dict.fromkeys(rna_search.FIELDS, "")
    row.update(
        run_accession=name,
        sample_accession=f"SAMN{i}",
        study_accession="PRJNA1",
        experiment_accession=f"SRX{i}",
        tax_id="8319",
        library_strategy="RNA-Seq",
        library_source="TRANSCRIPTOMIC",
        library_layout="PAIRED",
        tissue_type="Brain",
        instrument_platform="ILLUMINA",
        base_count="3000000000",
        read_count="10000000",
        fastq_ftp=f"{prefix}_2.fastq.gz;{prefix}_1.fastq.gz",
        fastq_bytes="2;1",
        fastq_md5=";".join(hashlib.md5(x).hexdigest() for x in (b"22", b"1")),
    )
    return dict(row, **changes)


@pytest.fixture(autouse=True)
def offline(monkeypatch, tmp_path):
    def unexpected(url, **kwargs):
        pytest.fail(f"Unexpected request: {url}")

    monkeypatch.setattr(rna_plan, "urlopen", unexpected)
    monkeypatch.setattr(rna_search, "urlopen", unexpected)
    monkeypatch.setattr(ncbi_metadata, "fetch", unexpected)
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path.with_name(tmp_path.name + "-cache")))


def ena_table(rows):
    data = io.StringIO()
    writer = csv.DictWriter(data, rna_search.FIELDS, delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)
    return data.getvalue().encode()


def table(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def preview(tmp_path, monkeypatch, rows):
    monkeypatch.setattr(rna_search, "ena_runs", lambda *_: iter(rows))
    main(["rna-search", "--taxid", "8319", "--out-dir", str(tmp_path)])
    return ["rna-download", "--plan", str(tmp_path / "libraries.tsv")]


def species(taxid, name="Pleurodeles waltl", rank="SPECIES"):
    return {"taxonomy": {"tax_id": taxid, "rank": rank, "current_scientific_name": {"name": name}}}


def test_name_lookup_cache_and_numeric_bypass(tmp_path, monkeypatch, capsys):
    queries = []

    def fetch(url):
        queries.append(url)
        return json.dumps({"reports": [species(8319)], "total_count": 1})

    def ena(taxid, runs, cache):
        assert taxid == 8319 and runs == ["SRR000001"]
        return [run(1)]

    monkeypatch.setattr(ncbi_metadata, "fetch", fetch)
    monkeypatch.setattr(rna_search, "ena_runs", ena)

    def plan(dest, *options):
        main(["rna-search", *options, "--runs", "SRR000001", "--out-dir", str(tmp_path / dest)])
        return (tmp_path / dest / "summary.json").read_bytes()

    baseline = plan("id", "--taxid", "8319")
    assert not queries
    assert plan("name", "--species", "  Pleurodeles   waltl ") == baseline
    assert "Pleurodeles waltl (TaxID 8319)" in capsys.readouterr().out
    assert "/taxonomy/taxon/Pleurodeles%20waltl/" in queries[0]
    assert plan("warm", "--species", "pleurodeles waltl") == baseline
    assert len(queries) == 1
    for option in ("--refresh-cache", "--no-cache"):
        assert plan(option, "--species", "Pleurodeles waltl", option) == baseline
    assert len(queries) == 3


@pytest.mark.parametrize("command", ["rna-search", "protein-search"])
def test_exactly_one_target_and_no_automatic_choice(tmp_path, monkeypatch, command, capsys):
    args = [command, "--out-dir", str(tmp_path)]
    for options in (
        [],
        ["--taxid", "8319", "--species", "Pleurodeles waltl"],
        ["--species", " "],
        ["--taxid", "0"],
    ):
        with pytest.raises(SystemExit):
            main(args + options)
    capsys.readouterr()
    # NCBI counts one query even if the same name belongs to two species.
    doc = {"total_count": 1, "reports": [species(7), species(8)]}
    monkeypatch.setattr(ncbi_metadata, "fetch", lambda url: json.dumps(doc))
    with pytest.raises(SystemExit):
        main(args + ["--species", "Pleurodeles waltl"])
    error = capsys.readouterr().err
    assert "--taxid 7" in error and "--taxid 8" in error
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize(
    "reports, reason",
    [
        ([], "No NCBI species"),
        ([{"errors": [{"reason": "unknown"}]}], "could not resolve"),
        ([species(7, rank="GENUS")], "No NCBI species"),
        ([species(7, "New name")], "--taxid 7  New name"),
        ([{"taxonomy": {}}], "Incomplete NCBI"),
        ([species(0)], "Invalid NCBI"),
    ],
)
def test_failed_lookup_does_not_start_or_cache_search(
    tmp_path, monkeypatch, capsys, reports, reason
):
    monkeypatch.setattr(ncbi_metadata, "fetch", lambda url: json.dumps({"reports": reports}))
    with pytest.raises(SystemExit):
        main(
            [
                "rna-search",
                "--species",
                "Old name",
                "--cache-dir",
                str(tmp_path / "cache"),
                "--out-dir",
                str(tmp_path / "out"),
            ]
        )
    assert reason in capsys.readouterr().err
    assert not list(tmp_path.iterdir())


def test_real_cli_queries_metadata_only(tmp_path, monkeypatch):
    requests = []

    def respond(url, **kwargs):
        parsed = urlsplit(url)
        assert parsed.netloc == "www.ebi.ac.uk"
        params = parse_qs(parsed.query)
        query = params["query"][0]
        assert "tax_eq(8319)" in query and 'library_layout="PAIRED"' in query
        assert "base_count>=2000000000" in query
        requests.append(parsed.path.split("/")[-1])
        if requests[-1] == "count":
            return io.BytesIO(b"count\n1\n")
        assert params["limit"] == ["0"]
        header = params["fields"][0].split(",")
        row = run(1, sample_title="=unsafe")
        tsv = "\t".join(header) + "\n" + "\t".join(row[k] for k in header) + "\n"
        return io.BytesIO(tsv.encode())

    monkeypatch.setattr(rna_search, "urlopen", respond)
    main(["rna-search", "--taxid", "8319", "--out-dir", str(tmp_path)])
    assert requests == ["count", "search"]
    assert {p.name for p in tmp_path.iterdir()} == {"libraries.tsv", "tissues.tsv", "summary.json"}
    assert table(tmp_path / "libraries.tsv")[0]["sample_title"] == "'=unsafe"
    assert table(tmp_path / "tissues.tsv")[0]["below_six"] == "1"
    assert json.loads((tmp_path / "summary.json").read_text())["download_bytes"] == 3


def test_manual_scope_and_incomplete_large_query_do_not_publish(tmp_path, monkeypatch):
    args = ["rna-search", "--taxid", "8319", "--out-dir", str(tmp_path)]

    def fetch(endpoint, query, **kw):
        if endpoint == "count":
            return b"1" if "run_accession" in query or "first_public" in query else b"50001"
        return ena_table([run(2)])

    monkeypatch.setattr(rna_search, "_fetch", fetch)
    with pytest.raises(SystemExit):
        main(args + ["--runs", "SRR000001"])
    with pytest.raises(SystemExit):
        main(args)
    assert not list(tmp_path.iterdir())


def test_cache_reuses_metadata_and_reapplies_tissue_target(tmp_path, monkeypatch):
    calls = []

    def fetch(endpoint, query, **kw):
        calls.append(endpoint)
        return b"2" if endpoint == "count" else ena_table([run(1), run(2)])

    monkeypatch.setattr(rna_search, "_fetch", fetch)
    cache = tmp_path / "cache"

    def plan(name, *options):
        dest = tmp_path / name
        calls.clear()
        main(
            [
                "rna-search",
                "--taxid",
                "8319",
                "--out-dir",
                str(dest),
                "--cache-dir",
                str(cache),
                *options,
            ]
        )
        return json.loads((dest / "summary.json").read_text())

    cold = plan("cold")
    assert calls == ["count", "search"] and cold["selected_libraries"] == 2
    assert plan("warm") == cold and not calls
    assert plan("lower", "--per-tissue", "1")["selected_libraries"] == 1 and not calls
    entry = next(cache.glob("*.gz"))
    entry.write_bytes(entry.read_bytes()[:-4])
    assert plan("repair") == cold and calls == ["search"]
    os.utime(entry, (1, 1))
    assert plan("expired") == cold and calls == ["search"]
    assert plan("refresh", "--refresh-cache") == cold and calls == ["count", "search"]
    entry.write_bytes(b"keep")
    assert plan("disabled", "--no-cache") == cold and calls == ["count", "search"]
    assert entry.read_bytes() == b"keep"


def test_failed_batch_resumes_only_from_complete_entries(tmp_path, monkeypatch):
    calls = []
    delays = []
    rows = [run(i) for i in range(1, 42)]

    class Interrupted(io.BytesIO):
        def read(self):
            raise IncompleteRead(b"partial")

    def respond(endpoint, query, **kw):
        last = "SRR000041" in query
        batch = rows[40:] if last else rows[:40]
        if endpoint == "count":
            return io.BytesIO(str(len(batch)).encode())
        calls.append(last)
        if last and len(calls) <= 4:
            return Interrupted()
        return io.BytesIO(ena_table(batch))

    monkeypatch.setattr(rna_search, "_request", respond)
    monkeypatch.setattr(rna_search.time, "sleep", delays.append)
    args = [
        "rna-search",
        "--taxid",
        "8319",
        "--out-dir",
        str(tmp_path),
        "--runs",
        *(r["run_accession"] for r in rows),
    ]
    with pytest.raises(SystemExit):
        main(args)
    assert not list(tmp_path.iterdir()) and delays == [1, 2]
    main(args)
    assert calls == [False, True, True, True, True]
    assert (tmp_path / "summary.json").exists()


@pytest.mark.parametrize("code, attempts", [(400, 1), (429, 3), (503, 3)])
def test_retry_transient_errors_only(monkeypatch, code, attempts):
    calls = []

    def fail(*args):
        calls.append(args)
        raise HTTPError("test", code, "failed", {}, None)

    monkeypatch.setattr(rna_search, "_request", fail)
    monkeypatch.setattr(rna_search.time, "sleep", lambda _: None)
    with pytest.raises(HTTPError):
        rna_search._count("test")
    assert len(calls) == attempts


@pytest.mark.parametrize(
    "count, data",
    [
        (b"error\n1", ena_table([run(1)])),
        (b"1", b"wrong_header\nbad\n"),
        (b"1", ena_table([run(1)])[:-120]),
        (b"2", ena_table([run(1)])),
        (b"2", ena_table([run(1), run(1)])),
    ],
)
def test_bad_ena_responses_never_publish_or_cache_rows(tmp_path, monkeypatch, count, data):
    cache = tmp_path / "cache"
    monkeypatch.setattr(
        rna_search, "_fetch", lambda endpoint, *a, **kw: count if endpoint == "count" else data
    )
    with pytest.raises(SystemExit):
        main(
            [
                "rna-search",
                "--taxid",
                "8319",
                "--out-dir",
                str(tmp_path / "out"),
                "--cache-dir",
                str(cache),
            ]
        )
    assert not (tmp_path / "out").exists() and not list(cache.glob("*.gz"))


def test_skipped_records_are_separate_from_normal_filters(tmp_path, monkeypatch):
    rows = [
        run(1),
        run(2, fastq_md5=""),
        run(3, read_count="NA"),
        run(4, sample_accession=""),
        run(5, cell_line="HeLa"),
    ]
    preview(tmp_path, monkeypatch, rows)
    assert [r["run_accession"] for r in table(tmp_path / "libraries.tsv")] == ["SRR000001"]
    skipped = table(tmp_path / "skipped.tsv")
    assert [r["run_accession"] for r in skipped] == ["SRR000002", "SRR000003", "SRR000004"]
    assert all(r["reason"] for r in skipped)


def test_previous_plan_not_replaced(tmp_path, monkeypatch):
    preview(tmp_path, monkeypatch, [run(1)])
    with pytest.raises(SystemExit):
        preview(tmp_path, monkeypatch, [run(2)])
    assert table(tmp_path / "libraries.tsv")[0]["run_accession"] == "SRR000001"


@pytest.mark.parametrize(
    "options",
    [
        {"tax_id": "9606"},
        {"base_count": "1999999999"},
        {"instrument_platform": "PACBIO_SMRT"},
        {"library_strategy": "miRNA-Seq"},
        {"library_source": "TRANSCRIPTOMIC SINGLE CELL"},
        {"library_layout": "SINGLE"},
        {"sample_title": "single-cell RNA-seq"},
        {"cell_type": "Nuclei"},
        {"cell_line": "HeLa"},
        {"study_title": "10x Chromium"},
        {"library_name": "technical_replicate_2"},
        {"fastq_bytes": "1"},
        {"fastq_md5": ""},
    ],
)
def test_ineligible(options):
    assert list(rna_search.shortlist([run(1, **options)], 8319)) == []


def test_panel_is_balanced_deterministic_and_deduplicated():
    rows = [run(i) for i in range(1, 26)]
    rows.extend(
        [
            run(26, study_accession="PRJNA2"),
            run(27, tissue_type="Spinal cord"),
            run(28, tissue_type="spinal_cord", sample_accession="SAMN27"),
            run(29, tissue_type="spinal cord", experiment_accession="SRX27"),
        ]
    )
    panel = list(rna_search.shortlist(rows, 8319))
    assert panel == list(rna_search.shortlist(reversed(rows), 8319))
    assert len(panel) == 21
    assert [r["study_accession"] for r in panel[:2]] == ["PRJNA1", "PRJNA2"]
    assert sum(r["selected"] for r in panel) == 11
    assert panel[-1]["tissue"] == "spinal_cord" and panel[-1]["selected"] == 1
    assert sum(r["selected"] for r in rna_search.shortlist(rows, 8319, 6)) == 7


def test_uncertain_and_unlabelled_are_not_selected(tmp_path, monkeypatch):
    cmd = preview(
        tmp_path,
        monkeypatch,
        [
            run(1, tissue_type="not provided"),
            run(2, disease="tumor"),
            run(3, sample_title="Abnormal_rep1"),
        ],
    )
    assert all(r["selected"] == "0" for r in table(tmp_path / "libraries.tsv"))
    with pytest.raises(SystemExit):
        main(cmd + ["--confirm"])
    assert not (tmp_path / "fastq").exists()


def test_confirmation_is_bound_to_preview_and_success_creates_manifest(tmp_path, monkeypatch):
    cmd = preview(tmp_path, monkeypatch, [run(1), run(2)])
    with pytest.raises(SystemExit):
        main(cmd + ["--conf"])
    plan = tmp_path / "libraries.tsv"
    rows = table(plan)
    rows[0]["selected"] = "0"
    rows[1]["tissue"] = "hind_limb"
    rna_plan.write_table(plan, rows[0].keys(), rows)
    with pytest.raises(SystemExit):
        main(cmd + ["--confirm"])
    main(cmd)
    summary = json.loads((tmp_path / "summary.json").read_text())
    assert summary["selected_libraries"] == 1 and summary["download_bytes"] == 3
    assert not (tmp_path / "fastq").exists()
    calls = []

    def read(url, **kwargs):
        assert url.startswith("https://ftp.sra.ebi.ac.uk/")
        calls.append(url.split("/")[-1])
        return io.BytesIO(b"1" if "_1.fastq" in url else b"22")

    monkeypatch.setattr(rna_plan, "urlopen", read)
    main(cmd + ["--confirm"])
    main(cmd + ["--confirm"])
    assert calls == ["SRR000002_1.fastq.gz", "SRR000002_2.fastq.gz"]
    data = build_manifest(str(tmp_path / "rnaseq.list"), None)
    assert data["rnaseq_sample_count"] == 1
    sample = data["samples"][0]
    assert sample["layout"] == "paired_short_reads" and sample["tissue"] == "hind_limb"
    assert sample["files"] == [str(tmp_path / "fastq" / name) for name in calls]


def test_bad_checksum_preserves_good_mate_and_no_list(tmp_path, monkeypatch):
    cmd = preview(tmp_path, monkeypatch, [run(1)])
    monkeypatch.setattr(
        rna_plan, "urlopen", lambda url, **kw: io.BytesIO(b"1" if "_1.fastq" in url else b"xx")
    )
    with pytest.raises(SystemExit):
        main(cmd + ["--confirm"])
    assert not (tmp_path / "rnaseq.list").exists()
    assert [p.name for p in (tmp_path / "fastq").iterdir()] == ["SRR000001_1.fastq.gz"]


@pytest.mark.parametrize(
    "field, bad",
    [
        ("fastq_ftp", "evil.com/a;evil.com/b"),
        ("tissue", "two words"),
        ("sample_accession", "SAMN1"),
        ("tax_id", "9606"),
        ("selected", "yes"),
    ],
)
def test_invalid_plans_fail_before_any_read(tmp_path, monkeypatch, field, bad):
    cmd = preview(tmp_path, monkeypatch, [run(1), run(2)])
    plan = tmp_path / "libraries.tsv"
    rows = table(plan)
    rows[1][field] = bad
    rna_plan.write_table(plan, rows[0].keys(), rows)
    with pytest.raises(SystemExit):
        main(cmd)
    assert not (tmp_path / "fastq").exists()
