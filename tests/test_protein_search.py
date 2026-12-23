"""Network-free checks of RefSeq discovery, review and explicitly confirmed downloads."""

import csv
import gzip
import hashlib
import io
import json
import os
from urllib.error import HTTPError
from urllib.parse import parse_qs, urlsplit

import pytest

from oriongeno.cli import main
from oriongeno.evidence_tools import ncbi_metadata
from oriongeno.evidence_tools import protein_plan as plan
from oriongeno.evidence_tools import protein_search as search

ROOTS = {"kingdom": 1, "phylum": 2, "class": 3, "order": 4, "family": 5, "genus": 6, "species": 7}


def taxonomy(tid):
    # 7 and 70 are the target species and strain. 80 is another strain of 8.
    species = {70: 7, 80: 8}.get(tid, tid)
    level = (
        min(6, tid - 1)
        if tid <= 7
        else {7: 6, 8: 6, 9: 5, 10: 4, 11: 3, 12: 2, 13: 1}.get(species, 6)
    )
    lineage = list(range(1, level + 1))
    if tid != species:
        lineage.append(species)
    cl = {k: {"id": i} for k, i in ROOTS.items() if i in lineage}
    cl["domain"] = {"id": 2759}
    if tid >= 7:
        cl["species"] = {"id": species, "name": f"Species {species}"}
    return dict(
        tax_id=tid,
        classification=cl,
        parents=lineage,
        current_scientific_name={"name": f"Node {tid}"},
    )


def assembly(tid):
    return dict(
        accession=f"GCF_{tid:09}.1",
        organism={"tax_id": tid},
        assembly_info=dict(
            assembly_status="current", assembly_level="Chromosome", assembly_name=f"a{tid}"
        ),
        annotation_info={"provider": "NCBI RefSeq", "busco": {"complete": 0.8 + tid / 1000}},
    )


def archive(tid):
    return gzip.compress(
        f">XP_{tid} example\nMASL\n>P_{tid}\nMAP{chr(65 + tid % 5)}\n".encode(), mtime=0
    )


@pytest.fixture
def ncbi(monkeypatch, tmp_path):
    calls = []
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path.with_name(tmp_path.name + "-cache")))

    def blocked(url, **kwargs):
        pytest.fail(f"Unexpected network request: {url}")

    monkeypatch.setattr(plan, "urlopen", blocked)
    monkeypatch.setattr(ncbi_metadata._opener, "open", blocked)

    def metadata(url, method="GET"):
        path = urlsplit(url).path
        calls.append((method, path))
        if "taxonomy/taxon/" in url:
            ids = path.split("/")[-2].split(",")
            return json.dumps({"reports": [{"taxonomy": taxonomy(int(t))} for t in ids]}).encode()
        if "genome/taxon/" in url:
            root = int(path.split("/")[-2])
            assert parse_qs(urlsplit(url).query)["filters.assembly_source"] == ["refseq"]
            ids = [13, 12, 11, 10, 9, 8, 80, 70, 7]
            group = [assembly(t) for t in ids if root in taxonomy(t)["parents"]]
            return json.dumps({"reports": group, "total_count": len(group)}).encode()
        stem = path.split("/")[-2]
        tid = int(stem.split("_")[-1][1:])
        if path.endswith("md5checksums.txt"):
            md5 = hashlib.md5(archive(tid)).hexdigest()
            return (f"{md5}  ./{stem}_protein.faa.gz\n{md5}  ./{stem}_feature_count.txt\n").encode()
        if path.endswith("_feature_count.txt"):
            return (
                "# Feature\tClass\tAssembly-unit name\tUnique Ids\tPlacements\n"
                "CDS\twith_protein\tall\t250000\t250003\n"
                "CDS\twith_protein\tPrimary Assembly\t249987\t249999\n"
            ).encode()
        assert path.endswith("_protein.faa.gz") and method == "HEAD"
        return len(archive(tid))

    monkeypatch.setattr(ncbi_metadata, "fetch", metadata)
    return calls


def preview(tmp_path, *extra):
    main(["protein-search", "--taxid", "70", "--out-dir", str(tmp_path), *extra])
    return ["protein-download", "--plan", str(tmp_path / "species.tsv")]


def rows(tmp_path):
    with (tmp_path / "species.tsv").open(encoding="utf-8") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def summary(tmp_path):
    return json.loads((tmp_path / "summary.json").read_text(encoding="utf-8"))


def test_species_name_matches_numeric_protein_plan(tmp_path, ncbi, monkeypatch):
    fetch = ncbi_metadata.fetch

    def respond(url, method="GET"):
        if "/taxonomy/taxon/Example%20species/" in url:
            tax = dict(
                taxonomy(7), rank="SPECIES", current_scientific_name={"name": "Example species"}
            )
            return json.dumps({"reports": [{"taxonomy": tax}], "total_count": 1})
        return fetch(url, method)

    monkeypatch.setattr(ncbi_metadata, "fetch", respond)
    main(["protein-search", "--species", "Example species", "--out-dir", str(tmp_path / "name")])
    main(["protein-search", "--taxid", "7", "--out-dir", str(tmp_path / "id")])
    assert rows(tmp_path / "name") == rows(tmp_path / "id")
    assert summary(tmp_path / "name") == summary(tmp_path / "id")


def test_stop_strictly_above_limit_and_exclude_target_strains(tmp_path, ncbi):
    cmd = preview(tmp_path)
    assert [r["species_taxid"] for r in rows(tmp_path)] == ["8", "9", "10"]
    assert [r["assembly_taxid"] for r in rows(tmp_path)] == ["80", "9", "10"]
    assert not any("/genome/taxon/3/" in path for _, path in ncbi)
    assert sum(method == "HEAD" for method, _ in ncbi) == 3
    s = summary(tmp_path)
    assert s["search"]["target_taxid"] == 7 and s["search"]["max_rank"] == "class"
    assert s["proteins_before_dedup"] == 750000 and s["target_exceeded"]
    assert s["download_bytes"] == sum(len(archive(i)) for i in (80, 9, 10))
    assert {p.name for p in tmp_path.iterdir()} == {"summary.json", "species.tsv"}
    before = len(ncbi)
    main(cmd)
    assert len(ncbi) == before
    with pytest.raises(SystemExit):
        main(cmd + ["--conf"])
    with pytest.raises(SystemExit):
        preview(tmp_path)


@pytest.mark.parametrize("rank,zh", list(zip(search.RANKS, "种属科目纲门界")))
def test_rank_boundary_and_scarce_species(tmp_path, ncbi, rank, zh):
    cmd = preview(tmp_path, "--max-rank", zh, "--protein-target", "5000000")
    assert summary(tmp_path)["search"]["max_rank"] == rank
    assert len(rows(tmp_path)) == 7 - ROOTS[rank]
    assert not summary(tmp_path)["target_exceeded"]
    searched = [int(path.split("/")[-2]) for _, path in ncbi if "/genome/taxon/" in path]
    assert searched == list(range(6, ROOTS[rank] - 1, -1))
    if rank == "species":
        with pytest.raises(SystemExit):
            main(cmd + ["--confirm"])
        assert not (tmp_path / "archives").exists()
    else:
        assert summary(tmp_path)["search"]["search_stop"] == "candidates_exhausted"


def test_review_gate_and_verified_exact_dedup(tmp_path, ncbi, monkeypatch):
    cmd = preview(tmp_path)
    data = rows(tmp_path)
    data[-1]["selected"] = "0"
    plan.write_table(tmp_path / "species.tsv", plan.FIELDS, data)
    with pytest.raises(SystemExit):
        main(cmd + ["--confirm"])
    main(cmd)
    assert summary(tmp_path)["proteins_before_dedup"] == 500000
    assert not summary(tmp_path)["target_exceeded"]
    calls = []

    def read(url, **kwargs):
        calls.append(url)
        assert url.startswith(search.GENOMES)
        return io.BytesIO(archive(80 if "_a80_" in url else 9))

    monkeypatch.setattr(plan, "urlopen", read)
    main(cmd + ["--confirm"])
    main(cmd + ["--confirm"])
    assert len(calls) == 2 and all("_a10_" not in name for name in calls)
    assert (tmp_path / "proteins.faa").read_text().splitlines()[1::2] == ["MAPA", "MAPE", "MASL"]


def test_metadata_edit_cannot_redirect_a_download(tmp_path, ncbi):
    cmd = preview(tmp_path)
    data = rows(tmp_path)
    data[0]["assembly_stem"] += "/../../file"
    plan.write_table(tmp_path / "species.tsv", plan.FIELDS, data)
    with pytest.raises(SystemExit):
        main(cmd)
    data = rows(tmp_path)
    data[0]["assembly_stem"] = data[0]["assembly_stem"].split("/")[0]
    data[0]["protein_count"] = "12"
    plan.write_table(tmp_path / "species.tsv", plan.FIELDS, data)
    with pytest.raises(SystemExit):
        main(cmd)
    assert not (tmp_path / "archives").exists()


def test_failed_transfer_never_publishes_fasta(tmp_path, ncbi, monkeypatch):
    cmd = preview(tmp_path, "--max-rank", "genus")
    monkeypatch.setattr(plan, "urlopen", lambda *a, **k: io.BytesIO(b"x" * len(archive(80))))
    with pytest.raises(SystemExit):
        main(cmd + ["--confirm"])
    assert not (tmp_path / "proteins.faa").exists()
    assert not list((tmp_path / "archives").iterdir())


def test_pagination_and_truncated_response(monkeypatch):
    data = [
        {"reports": [1], "total_count": 2, "next_page_token": "second page"},
        {"reports": [2], "total_count": 2},
        {"reports": [], "total_count": 1},
    ]

    def pages(url):
        if len(data) == 2:
            assert parse_qs(urlsplit(url).query)["page_token"] == ["second page"]
        return json.dumps(data.pop(0))

    monkeypatch.setattr(ncbi_metadata, "fetch", pages)
    assert list(ncbi_metadata.reports("test")) == [1, 2]
    with pytest.raises(ValueError, match="Incomplete"):
        list(ncbi_metadata.reports("test"))


def test_empty_refseq_result_is_distinct_from_network_error(tmp_path, ncbi, monkeypatch):
    monkeypatch.setattr(search, "_candidates", lambda *args: [])
    preview(tmp_path)
    assert summary(tmp_path)["selected_species"] == 0

    def failure(*args):
        raise OSError("offline")

    monkeypatch.setattr(ncbi_metadata, "fetch", failure)
    # A complete cached search still works offline. A fresh query must report an outage.
    preview(tmp_path / "cached")
    assert summary(tmp_path / "cached") == summary(tmp_path)
    with pytest.raises(SystemExit):
        preview(tmp_path / "failure", "--refresh-cache")
    assert not (tmp_path / "failure").exists()


def test_repeated_search_reuses_metadata_but_recalculates_selection(tmp_path, ncbi):
    cache = tmp_path / "shared"
    args = ("--cache-dir", str(cache))
    preview(tmp_path / "cold", *args)
    calls = list(ncbi)
    ncbi.clear()
    preview(tmp_path / "warm", *args)
    assert not ncbi
    for name in ("species.tsv", "summary.json"):
        assert (tmp_path / "cold" / name).read_bytes() == (tmp_path / "warm" / name).read_bytes()
    preview(tmp_path / "lower", *args, "--protein-target", "1")
    assert not ncbi
    assert summary(tmp_path / "lower")["selected_species"] == 1
    preview(tmp_path / "refresh", *args, "--refresh-cache")
    assert ncbi == calls
    ncbi.clear()
    preview(tmp_path / "disabled", *args, "--no-cache")
    assert ncbi == calls
    assert all(p.suffix == ".json" for p in cache.iterdir())


def test_cache_expiry_corruption_and_unwritable_cache(tmp_path, ncbi, capsys):
    cache = tmp_path / "cache"
    args = ("--cache-dir", str(cache), "--max-rank", "genus")
    preview(tmp_path / "cold", *args)
    files = list(cache.glob("*.json"))
    assert len(files) >= 2
    os.utime(files[0], (1, 1))
    files[1].write_text("broken", encoding="utf-8")
    ncbi.clear()
    preview(tmp_path / "fixed", *args)
    assert ncbi and summary(tmp_path / "fixed") == summary(tmp_path / "cold")
    ncbi.clear()
    preview(tmp_path / "warm", *args)
    assert not ncbi
    bad = tmp_path / "file"
    bad.write_text("keep", encoding="utf-8")
    preview(tmp_path / "fallback", "--cache-dir", str(bad), "--max-rank", "genus")
    assert summary(tmp_path / "fallback") == summary(tmp_path / "cold")
    assert bad.read_text() == "keep" and "Cannot write metadata cache" in capsys.readouterr().err


def test_skip_missing_archive_and_try_next_assembly_of_same_species(tmp_path, ncbi, monkeypatch):
    fetch = ncbi_metadata.fetch

    def missing(url, method="GET"):
        if method == "HEAD" and "_a80_" in url:
            raise HTTPError(url, 404, "not found", None, None)
        return fetch(url, method)

    monkeypatch.setattr(ncbi_metadata, "fetch", missing)
    preview(tmp_path / "first")
    assert [r["assembly_taxid"] for r in rows(tmp_path / "first")] == ["8", "9", "10"]
    s = summary(tmp_path / "first")
    assert s["proteins_before_dedup"] == 750000
    skipped = s["search"]["skipped_assemblies"]
    assert len(skipped) == 1 and skipped[0]["assembly"] == assembly(80)["accession"]
    assert "404" in skipped[0]["reason"]
    monkeypatch.setattr(ncbi_metadata, "fetch", fetch)
    ncbi.clear()
    preview(tmp_path / "recovered")
    assert rows(tmp_path / "recovered")[0]["assembly_taxid"] == "80"
    assert [method for method, _ in ncbi] == ["GET", "GET", "HEAD"]


@pytest.mark.parametrize("failure", ["md5checksums.txt", "_feature_count.txt", "_protein.faa.gz"])
def test_unusable_assemblies_not_counted_or_retried_at_wider_ranks(
    tmp_path, ncbi, monkeypatch, failure
):
    fetch = ncbi_metadata.fetch
    misses = []

    def incomplete(url, method="GET"):
        if url.endswith(failure) and ("_a80/" in url or "_a8/" in url):
            misses.append(url)
            return 0 if method == "HEAD" else b""
        return fetch(url, method)

    monkeypatch.setattr(ncbi_metadata, "fetch", incomplete)
    preview(tmp_path / "wider")
    assert len(misses) == 2
    assert [r["species_taxid"] for r in rows(tmp_path / "wider")] == ["9", "10", "11"]
    assert len(summary(tmp_path / "wider")["search"]["skipped_assemblies"]) == 2
    preview(tmp_path / "empty", "--max-rank", "genus")
    assert summary(tmp_path / "empty")["search"]["search_stop"] == "no_usable_assemblies"


def test_service_failure_preserves_good_cache_entries_for_retry(tmp_path, ncbi, monkeypatch):
    fetch = ncbi_metadata.fetch

    def outage(url, method="GET"):
        if "_a9/" in url:
            raise HTTPError(url, 503, "unavailable", None, None)
        return fetch(url, method)

    monkeypatch.setattr(ncbi_metadata, "fetch", outage)
    with pytest.raises(SystemExit):
        preview(tmp_path / "plan")
    assert not (tmp_path / "plan").exists()
    monkeypatch.setattr(ncbi_metadata, "fetch", fetch)
    ncbi.clear()
    preview(tmp_path / "plan")
    assert all("_a80/" not in path for _, path in ncbi)
    assert summary(tmp_path / "plan")["selected_species"] == 3
