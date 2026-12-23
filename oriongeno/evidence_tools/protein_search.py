"""Discover related eukaryotic RefSeq proteomes using only public metadata."""

from __future__ import annotations

import csv
import gzip
import io
import re
import sys
import zlib
from urllib.error import HTTPError

from . import ncbi_metadata
from .metadata_cache import MetadataCache

GENOMES = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/"
RANKS = ("species", "genus", "family", "order", "class", "phylum", "kingdom")
CHINESE_RANKS = dict(zip("种属科目纲门界", RANKS))
TARGET = 500_000


def _taxon_batch(batch):
    rows = [
        item["taxonomy"] for item in ncbi_metadata.reports(f"taxonomy/taxon/{batch}/dataset_report")
    ]
    missing = set(map(int, batch.split(","))) - {row["tax_id"] for row in rows}
    if missing or any(
        not isinstance(row.get("parents"), list)
        or not row.get("classification")
        or not row.get("current_scientific_name", {}).get("name")
        for row in rows
    ):
        raise ValueError(f"Missing or incomplete NCBI taxonomy records for {batch}")
    return [
        {k: row[k] for k in ("tax_id", "parents", "classification", "current_scientific_name")}
        for row in rows
    ]


def _taxonomy(ids, cache):
    ids = sorted(set(ids))
    result = {}
    for i in range(0, len(ids), 50):
        batch = ",".join(map(str, ids[i : i + 50]))
        for tax in cache.get("taxonomy:" + batch, lambda: _taxon_batch(batch)):
            result[tax["tax_id"]] = tax
    return result


def _assemblies(root):
    records = ncbi_metadata.reports(
        f"genome/taxon/{root}/dataset_report",
        **{"filters.assembly_source": "refseq", "filters.reference_only": "true"},
    )
    # Keep only ranking and archive fields, without BioSample or submitter details.
    refs = []
    for a in records:
        info = a["assembly_info"]
        ann = a.get("annotation_info") or {}
        genes = ann.get("stats", {}).get("gene_counts", {}).get("protein_coding")
        if (
            info.get("assembly_status") == "current"
            and a["accession"].startswith("GCF_")
            and ann
            and genes != 0
        ):
            refs.append(
                dict(
                    accession=a["accession"],
                    organism={"tax_id": a["organism"]["tax_id"]},
                    assembly_info={k: info.get(k) for k in ("assembly_name", "assembly_level")},
                    annotation_info={
                        k: ann[k] for k in ("provider", "busco", "name", "release_date") if k in ann
                    },
                )
            )
    return refs


def assembly_url(stem):
    match = re.fullmatch(r"GCF_([0-9]{3})([0-9]{3})([0-9]{3})\.[0-9]+_[A-Za-z0-9_.+-]+", stem)
    if not match:
        raise ValueError(f"Invalid RefSeq assembly file stem: {stem}")
    return GENOMES + "/".join(match.groups()) + "/" + stem + "/"


def _protein_count(data):
    rows = csv.DictReader(io.StringIO(data.decode("utf-8-sig")), delimiter="\t")
    counts = {}
    for row in rows:
        if row["# Feature"] == "CDS" and row["Class"] == "with_protein":
            counts[row["Assembly-unit name"]] = int(row["Unique Ids"] or "")
    # 'all' already includes any non-nuclear and alternate assembly units.
    if "all" in counts:
        return counts["all"]
    if len(counts) == 1:
        return next(iter(counts.values()))
    raise ValueError("Missing or ambiguous assembly-wide CDS protein ID count.")


def _files(assembly):
    acc = assembly["accession"]
    raw_name = assembly["assembly_info"]["assembly_name"]
    if not isinstance(raw_name, str) or not raw_name.strip():
        raise ValueError(f"Missing assembly name for {acc}")
    name = re.sub(r"[^A-Za-z0-9_.+-]", "_", raw_name)
    stem = acc + "_" + name
    url = assembly_url(stem)
    try:
        checks = ncbi_metadata.fetch(url + "md5checksums.txt")
    except HTTPError as exc:
        if exc.code != 404:
            raise
        # Older assembly folder names sometimes differ from the current display name.
        index = ncbi_metadata.fetch(url.rsplit("/", 2)[0] + "/").decode()
        folders = re.findall(r'href="(' + re.escape(acc) + r'_[A-Za-z0-9_.+-]+)/"', index)
        if len(folders) != 1:
            raise ValueError(f"Cannot resolve NCBI directory for {acc}") from exc
        stem = folders[0]
        url = assembly_url(stem)
        checks = ncbi_metadata.fetch(url + "md5checksums.txt")
    files = {
        name: md5 for md5, name in re.findall(r"(?m)^([a-f0-9]{32})\s+\./(\S+)", checks.decode())
    }
    fasta = stem + "_protein.faa.gz"
    if fasta not in files:
        raise ValueError(f"Missing protein checksum for {acc}")
    count_name = stem + "_feature_count.txt"
    if count_name in files:
        data = ncbi_metadata.fetch(url + count_name)
    elif count_name + ".gz" in files:
        data = gzip.decompress(ncbi_metadata.fetch(url + count_name + ".gz"))
    else:
        raise ValueError(f"Missing protein count metadata for {acc}")
    count = _protein_count(data)
    size = ncbi_metadata.fetch(url + fasta, "HEAD")
    if count <= 0 or size <= 0:
        raise ValueError(f"Empty protein archive or count for {acc}")
    return dict(
        protein_count=count,
        download_bytes=size,
        download_mb=f"{size / 1e6:.3f}",
        assembly_stem=stem,
        md5=files[fasta],
    )


def _candidates(assemblies, lineage, target, seen, skipped, cache):
    refs = [
        a
        for a in assemblies
        if a["organism"]["tax_id"] not in seen and a["accession"] not in skipped
    ]
    taxes = _taxonomy((a["organism"]["tax_id"] for a in refs), cache)
    ranked = []
    for a in refs:
        tax = taxes[a["organism"]["tax_id"]]
        species = tax["classification"].get("species")
        if not species or species["id"] == target or target in tax["parents"]:
            continue
        depth = max((i for i, node in enumerate(lineage) if node in tax["parents"]), default=-1)
        if depth < 0:
            continue
        info = a["assembly_info"]
        ann = a["annotation_info"]
        busco = ann.get("busco") or {}
        key = (
            -depth,
            info["assembly_level"] not in {"Complete Genome", "Chromosome"},
            ann.get("provider") != "NCBI RefSeq",
            -busco.get("complete", 0),
            busco.get("duplicated", 1),
            a["accession"],
        )
        ranked.append((key, a, species, lineage[depth]))
    for _, a, species, node in sorted(ranked, key=lambda item: item[0]):
        if species["id"] in seen:
            continue
        yield a, species, node


def discover(taxid, limit=TARGET, max_rank="class", *, cache=None):
    if cache is None:
        cache = MetadataCache(None)
    tax = _taxonomy([taxid], cache)[taxid]
    cl = tax["classification"]
    if cl.get("domain", {}).get("id") != 2759 or "species" not in cl:
        raise ValueError("Provide a eukaryotic species, subspecies or strain TaxID.")
    target = cl["species"]["id"]
    facts = dict(
        query_taxid=taxid,
        target_species=cl["species"]["name"],
        target_taxid=target,
        protein_target=limit,
        max_rank=max_rank,
    )
    ancestors = [cl[k]["id"] for k in RANKS[1 : RANKS.index(max_rank) + 1] if k in cl]
    if not ancestors:
        facts.update(searched_through=cl["species"]["name"], search_stop="target_species_excluded")
        return facts, []
    lineage = tax["parents"][tax["parents"].index(ancestors[-1]) :]
    if target in lineage:
        lineage = lineage[: lineage.index(target)]
    nodes = _taxonomy(lineage, cache)
    seen = {target}
    skipped = {}
    total = 0
    panel = []
    for root in ancestors:
        print(
            f"Searching RefSeq within {nodes[root]['current_scientific_name']['name']} ...",
            file=sys.stderr,
        )
        assemblies = cache.get(f"refseq-reference:{root}", lambda: _assemblies(root))
        for a, species, node in _candidates(
            assemblies, lineage[lineage.index(root) :], target, seen, skipped, cache
        ):
            ann = a["annotation_info"]
            acc = a["accession"]
            key = f"proteome:{acc}:{a['assembly_info']['assembly_name']}:{ann.get('name')}:{ann.get('release_date')}"
            try:
                files = cache.get(key, lambda: _files(a))
            except (
                HTTPError,
                ValueError,
                KeyError,
                csv.Error,
                EOFError,
                gzip.BadGzipFile,
                zlib.error,
            ) as exc:
                # A service outage must not cause the search to substitute more distant taxa.
                if isinstance(exc, HTTPError) and exc.code not in (404, 410):
                    raise
                skipped[acc] = dict(assembly=acc, species=species["name"], reason=str(exc))
                print(f"Skipping {acc} ({species['name']}): {exc}", file=sys.stderr)
                continue
            # Wider NCBI queries repeat both the species and its strain/subspecies records.
            seen.update((species["id"], a["organism"]["tax_id"]))
            total += files["protein_count"]
            print(
                f"{species['name']} ({a['accession']}): {total:,} protein IDs so far",
                file=sys.stderr,
            )
            panel.append(
                dict(
                    selected=1,
                    species=species["name"],
                    species_taxid=species["id"],
                    shared_taxon=nodes[node]["current_scientific_name"]["name"],
                    assembly=a["accession"],
                    assembly_taxid=a["organism"]["tax_id"],
                    level=a["assembly_info"]["assembly_level"],
                    provider=ann.get("provider", ""),
                    busco_complete=(ann.get("busco") or {}).get("complete", ""),
                    **files,
                )
            )
            if total > limit:
                break
        if total > limit:
            break
    facts.update(
        searched_through=nodes[root]["current_scientific_name"]["name"],
        search_stop="target_exceeded" if total > limit else "candidates_exhausted",
    )
    if skipped:
        facts["skipped_assemblies"] = list(skipped.values())
        if not panel:
            facts["search_stop"] = "no_usable_assemblies"
    return facts, panel
