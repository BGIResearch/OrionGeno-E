"""Preview a RefSeq selection offline. Only an unchanged, confirmed plan fetches proteins."""

from __future__ import annotations

import argparse
import csv
import filecmp
import gzip
import hashlib
import io
import json
import re
from http.client import HTTPException
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from .evidence_download import fetch_verified, write_table
from .metadata_cache import MetadataCache, add_cache_args
from .ncbi_metadata import add_target_args, resolve_taxid
from .protein_evidence.deduplication import deduplicate_protein_lines
from .protein_search import CHINESE_RANKS, RANKS, TARGET, assembly_url, discover

FIELDS = (
    "selected",
    "species",
    "species_taxid",
    "shared_taxon",
    "protein_count",
    "download_mb",
    "assembly",
    "assembly_taxid",
    "level",
    "provider",
    "busco_complete",
    "download_bytes",
    "assembly_stem",
    "md5",
)


def _read_selection(content, target):
    reader = csv.DictReader(io.StringIO(content.decode("utf-8-sig")), delimiter="\t")
    if tuple(reader.fieldnames or ()) != FIELDS:
        raise ValueError("Unexpected protein plan header. Edit only the selected column.")
    selected = []
    catalog = hashlib.sha256()
    seen = {int(target)}
    for line, row in enumerate(reader, 2):
        if None in row or None in row.values() or row["selected"] not in {"0", "1"}:
            raise ValueError(f"Invalid row {line}. Use selected=1 or 0.")
        # Allow edits to selection only. Keep the original species, counts and archives bound together.
        catalog.update(json.dumps([row[k] for k in FIELDS[1:]]).encode())
        if row["selected"] == "0":
            continue
        taxid = int(row["species_taxid"])
        stem = row["assembly_stem"]
        assembly_url(stem)
        if (
            taxid <= 0
            or taxid in seen
            or not stem.startswith(row["assembly"] + "_")
            or not re.fullmatch("[0-9a-f]{32}", row["md5"])
            or int(row["download_bytes"]) <= 0
            or int(row["protein_count"]) <= 0
        ):
            raise ValueError(f"Invalid archive, target species or repeated species on line {line}.")
        seen.add(taxid)
        selected.append(row)
    return selected, catalog.hexdigest()


def _protein_lines(paths):
    for path in paths:
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            first = handle.readline()
            if not first.startswith(">") or not first[1:].strip():
                raise ValueError(f"Invalid protein FASTA: {path}")
            yield first
            yield from handle
            yield "\n"


def _download(dest, selected):
    if not selected:
        raise ValueError("No selected proteomes to download.")
    cache = dest / "archives"
    cache.mkdir(exist_ok=True)
    paths = []
    for i, row in enumerate(selected, 1):
        stem = row["assembly_stem"]
        path = cache / (stem + "_protein.faa.gz")
        print(
            f"[{i}/{len(selected)}] {'Verifying' if path.exists() else 'Downloading'} {path.name}",
            flush=True,
        )
        fetch_verified(
            path, assembly_url(stem) + path.name, int(row["download_bytes"]), row["md5"], urlopen
        )
        paths.append(path)
    output = dest / "proteins.faa"
    with TemporaryDirectory(dir=dest) as work:
        staged = Path(work) / output.name
        lines = deduplicate_protein_lines(_protein_lines(paths))
        if not lines or any(not lines[i].strip() for i in range(1, len(lines), 2)):
            raise ValueError("Missing or empty protein sequence.")
        with staged.open("w", encoding="utf-8", newline="\n") as handle:
            handle.writelines(lines)
        if output.exists():
            if not filecmp.cmp(output, staged, shallow=False):
                raise ValueError(f"Existing {output} differs. Use a new plan directory.")
        else:
            staged.replace(output)
    print(f"{len(lines) // 2:,} unique protein sequences: {output}")


def review(plan: Path, *, confirm: bool, search=None):
    if plan.name != "species.tsv":
        raise ValueError("Use species.tsv from protein-search.")
    report = plan.parent / "summary.json"
    content = plan.read_bytes()
    saved = None
    if search is None:
        saved = json.loads(report.read_text(encoding="utf-8"))
        search = saved["search"]
    selected, catalog = _read_selection(content, search["target_taxid"])
    if "catalog_sha256" in search and search["catalog_sha256"] != catalog:
        raise ValueError("Species metadata changed. Restore the plan and edit selected only.")
    count = sum(int(row["protein_count"]) for row in selected)
    size = sum(int(row["download_bytes"]) for row in selected)
    summary = dict(
        search=dict(search, catalog_sha256=catalog),
        selected_species=len(selected),
        proteins_before_dedup=count,
        target_exceeded=count > search["protein_target"],
        download_bytes=size,
        download_mb=round(size / 1e6, 3),
        plan_sha256=hashlib.sha256(content).hexdigest(),
    )
    if confirm:
        if saved != summary:
            raise ValueError("Plan changed since preview. Re-run without --confirm first.")
    else:
        report.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        f"{search['target_species']}: {len(selected)} species, {count:,} protein IDs before "
        f"deduplication, estimated compressed download {size / 1e6:.3f} MB ({size:,} bytes)."
    )
    print(
        f"Search stopped: {search['search_stop']} (through {search['searched_through']}, boundary {search['max_rank']})."
    )
    if search["search_stop"] == "target_species_excluded":
        print("The target species and its strains are excluded. Choose a wider rank for relatives.")
    if skipped := search.get("skipped_assemblies"):
        print(f"Skipped {len(skipped)} assemblies. See search.skipped_assemblies in {report}.")
    print(f"Species: {plan}\nTotals: {report}")
    if confirm:
        _download(plan.parent, selected)
    else:
        print("No protein sequences downloaded. Edit selected (0 or 1) if needed.")
        print(f'Preview after changes: oriongeno protein-download --plan "{plan}"')
        if selected:
            print(f'After review: oriongeno protein-download --plan "{plan}" --confirm')


def main(argv):
    parser = argparse.ArgumentParser(prog="oriongeno " + argv[0], allow_abbrev=False)
    searching = argv[0] == "protein-search"
    if searching:
        parser.description = "Preview related RefSeq proteomes using public metadata only."
        add_target_args(parser)
        parser.add_argument(
            "--out-dir", type=Path, required=True, help="New or empty plan directory."
        )
        parser.add_argument(
            "--protein-target",
            type=int,
            default=TARGET,
            help="Stop after exceeding this pre-deduplication total (default 500000).",
        )
        parser.add_argument(
            "--max-rank",
            type=lambda value: CHINESE_RANKS.get(value, value.lower()),
            choices=RANKS,
            default="class",
            help="Outermost search rank (default class). Also accepts 种, 属, 科, 目, 纲, 门, 界.",
        )
        add_cache_args(parser)
    else:
        parser.description = "Review a protein plan offline. Only --confirm downloads FASTAs."
        parser.add_argument("--plan", type=Path, required=True, help="Path to species.tsv.")
        parser.add_argument(
            "--confirm",
            action="store_true",
            help="Download the last previewed selection and deduplicate sequences.",
        )
    args = parser.parse_args(argv[1:])
    try:
        if searching:
            if args.protein_target <= 0:
                raise ValueError("Protein target must be positive.")
            dest = args.out_dir.resolve()
            if dest.exists() and any(dest.iterdir()):
                raise ValueError(
                    f"Use a new or empty directory to preserve earlier reviews: {dest}"
                )
            cache = MetadataCache.from_args(args, "protein-search")
            taxid = resolve_taxid(args, cache)
            facts, panel = discover(taxid, args.protein_target, args.max_rank, cache=cache)
            if cache.directory:
                print(
                    f"RefSeq metadata cache: {cache.hits} hits, {cache.misses} misses ({cache.directory})"
                )
            dest.mkdir(parents=True, exist_ok=True)
            plan = dest / "species.tsv"
            write_table(plan, FIELDS, panel)
            review(plan, confirm=False, search=facts)
        else:
            review(args.plan.resolve(), confirm=args.confirm)
    except (OSError, ValueError, csv.Error, HTTPException, EOFError, KeyError) as error:
        parser.error(str(error))
