"""Opt-in discovery of paired bulk RNA-seq runs from public ENA metadata."""

from __future__ import annotations

import argparse
import csv
import io
import re
import sys
import time
from collections import Counter, defaultdict
from datetime import date
from http.client import HTTPException
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import urlopen

from .metadata_cache import MetadataCache, add_cache_args
from .ncbi_metadata import add_target_args, resolve_taxid
from .rna_plan import MAX_PER_TISSUE, RUN, fastq_pair, review, write_table
from .rnaseq_manifest import KNOWN_TAGS

PORTAL = "https://www.ebi.ac.uk/ena/portal/api/"
FIELDS = (
    "run_accession",
    "sample_accession",
    "study_accession",
    "experiment_accession",
    "tax_id",
    "base_count",
    "read_count",
    "instrument_platform",
    "library_strategy",
    "library_source",
    "library_layout",
    "library_selection",
    "tissue_type",
    "tissue_lib",
    "dev_stage",
    "cell_line",
    "cell_type",
    "disease",
    "sample_title",
    "experiment_title",
    "study_title",
    "library_name",
    "fastq_ftp",
    "fastq_bytes",
    "fastq_md5",
)
PLATFORMS = ("ILLUMINA", "BGISEQ", "DNBSEQ")
MIN_BASES = 2_000_000_000


def _request(endpoint, query, **kwargs):
    params = urlencode(dict(result="read_run", query=query, **kwargs))
    return urlopen(PORTAL + endpoint + "?" + params, timeout=120)


def _fetch(endpoint, query, **kwargs):
    # Retry the whole response, including a connection lost partway through a TSV.
    for attempt in range(3):
        try:
            with _request(endpoint, query, **kwargs) as response:
                return response.read()
        except (OSError, HTTPException) as exc:
            if attempt == 2 or (
                isinstance(exc, HTTPError) and exc.code not in (429, 500, 502, 503, 504)
            ):
                raise
            print(f"Retrying ENA {endpoint} after {exc}", file=sys.stderr)
            time.sleep(2**attempt)


def _count(query):
    lines = _fetch("count", query).decode("utf-8-sig").strip().splitlines()
    if not lines or not lines[-1].isdecimal() or lines[:-1] not in ([], ["count"]):
        raise ValueError("Invalid ENA run count. No plan written.")
    return int(lines[-1])


def _reader(data):
    reader = csv.DictReader(
        io.TextIOWrapper(io.BytesIO(data), encoding="utf-8-sig"),
        delimiter="\t",
        quoting=csv.QUOTE_NONE,
    )
    header = reader.fieldnames or []
    if len(header) != len(FIELDS) or set(header) != set(FIELDS):
        raise ValueError("Unexpected ENA read_run response. No plan written.")
    return reader


def _search(query, expected, batch):
    if expected is None:
        expected = _count(query)
    data = _fetch("search", query, fields=",".join(FIELDS), format="tsv", limit=0)
    if not data.endswith(b"\n") and data.count(b"\t", data.rfind(b"\n") + 1) != len(FIELDS) - 1:
        raise ValueError("Truncated ENA response. No plan written.")
    n = 0
    seen = set()
    for row in _reader(data):
        run = row["run_accession"]
        if batch and run not in batch:
            raise ValueError("ENA returned an unexpected accession. No plan written.")
        if run and run in seen:
            raise ValueError(f"Repeated ENA accession {run}. No plan written.")
        seen.add(run)
        n += 1
    if n != expected:
        raise ValueError(f"ENA returned {n} of {expected} records. Retry with --refresh-cache.")
    return data


def _part(cache, query, *, expected=None, batch=None):
    # Cache source rows, never a shortlist. Reapply all local filters on every search.
    key = f"ena:read_run:{','.join(FIELDS)}:{query}:{expected}"
    data = cache.get(key, lambda: _search(query, expected, batch), compressed=True)
    yield from _reader(data)


def ena_runs(taxid, runs, cache=None):
    if cache is None:
        cache = MetadataCache(None)
    platforms = " OR ".join(f'instrument_platform="{name}"' for name in PLATFORMS)
    query = (
        f'tax_eq({taxid}) AND library_strategy="RNA-Seq" '
        'AND library_source="TRANSCRIPTOMIC" AND library_layout="PAIRED" '
        f"AND ({platforms}) AND base_count>={MIN_BASES}"
    )
    if runs:
        for i in range(0, len(runs), 40):
            batch = runs[i : i + 40]
            group = " OR ".join(f'run_accession="{run}"' for run in batch)
            yield from _part(cache, f"{query} AND ({group})", batch=batch)
        return

    expected = cache.get("ena:count:" + query, lambda: _count(query))
    print(f"ENA matched {expected:,} runs before local filtering.", file=sys.stderr)
    # Split large searches to avoid a single long-lived HTTP response for model species.
    if expected <= 50_000:
        yield from _part(cache, query, expected=expected)
        return

    years = list(range(2015, date.today().year + 1))
    queries = [f"{query} AND first_public<{years[0]}-01-01"]
    queries.extend(
        f"{query} AND first_public>={a}-01-01 AND first_public<{b}-01-01"
        for a, b in zip(years, years[1:])
    )
    queries.append(f"{query} AND first_public>={years[-1]}-01-01")
    count = 0
    for part in queries:
        print(f"Searching ENA {part[len(query) + 5 :]} ...", file=sys.stderr)
        for row in _part(cache, part):
            count += 1
            yield row
    if count != expected:
        raise ValueError(f"ENA returned {count} of {expected} records. Retry with --refresh-cache.")


_MISSING = {
    "",
    "na",
    "n_a",
    "none",
    "not_applicable",
    "not_provided",
    "not_collected",
    "not_available",
    "missing",
    "unspecified",
    "unknown",
    "unreported",
    "null",
}
_SPECIAL = re.compile(
    r"single[ -]?(?:cell|nucle)|\b(?:sc|sn|small|mi|circ|lnc|si|non[ -]?coding)[ -]?rna"
    r"|\bnuclei\b|\bnucleus[ -]?rna|\b10[x×]|drop[ -]?seq|smart[ -]?seq"
    r"|spatial transcript|visium|cell type profiling"
    r"|cell[ -]?line|organoid|cultured cells|cell[ -]?free|ribosome profiling|ribo[ -]?seq"
    r"|amplicon|targeted sequencing|[35][ -]?(?:prime|['′] ?(?:end|tag|rna|mrna))"
    r"|technical[ -]?(?:replicate|repeat)|\btech[ -]?rep\d*"
)
_CONTROL = re.compile(r"\b(?:healthy|normal|untreated|wild[ -]?type|intact|control|ctrl|wt)\d*\b")
_REVIEW = re.compile(
    r"tumou?r|cancer|carcinoma|leukemia|lymphoma|metasta|infect|transfect|disease"
    r"|abnormal|treated|treatment|mutant|knock[ -]?(?:out|down)|knock[ -]?in|exposed|injur"
    r"|regenerat|blastema|stress|\b\d+ ?(?:dpa|hpa|dpl|dpi)\b"
)


def _label(text):
    name = re.sub(r"[\W_]+", "_", text.casefold()).strip("_")
    return "" if name in _MISSING or name in KNOWN_TAGS else name


def _candidate(row, taxid):
    if None in row or None in row.values():
        raise ValueError("Inconsistent ENA column count")
    if (
        row["tax_id"] != str(taxid)
        or row["library_strategy"] != "RNA-Seq"
        or row["library_source"] != "TRANSCRIPTOMIC"
        or row["library_layout"] != "PAIRED"
        or row["instrument_platform"] not in PLATFORMS
        or _label(row["cell_line"])
    ):
        return None
    if not row["sample_accession"] or not row["experiment_accession"]:
        raise ValueError("Missing sample or experiment accession")
    text = " ".join(
        row[k]
        for k in (
            "tissue_type",
            "tissue_lib",
            "cell_type",
            "sample_title",
            "experiment_title",
            "library_name",
            "library_selection",
        )
    )
    text = text.replace("_", " ").casefold()
    study = row["study_title"].replace("_", " ").casefold()
    if _SPECIAL.search(text) or _SPECIAL.search(study):
        return None
    try:
        bases, reads = int(row["base_count"]), int(row["read_count"])
    except ValueError as exc:
        raise ValueError("Invalid base or read count") from exc
    if reads <= 0:
        raise ValueError("Nonpositive read count")
    if bases < MIN_BASES:
        return None
    size = sum(n for _, n, _ in fastq_pair(row))

    tissue = _label(row["tissue_type"]) or _label(row["tissue_lib"])
    disease = _label(row["disease"])
    control = bool(_CONTROL.search(text))
    if not tissue:
        reason = "missing_tissue"
    elif (
        disease not in {"", "healthy", "normal", "control", "no_disease"}
        or _REVIEW.search(text.replace("untreated", ""))
        or (not control and _REVIEW.search(study))
    ):
        reason = "check_condition"
    else:
        reason = ""
    row.update(tissue=tissue, review=reason, download_bytes=size)
    # Prefer explicit controls, longer reads and depth near 10 Gb over very large runs.
    rank = (
        bool(reason),
        not control,
        -min(bases / (2 * reads), 100),
        abs(bases - 10_000_000_000),
        row["run_accession"],
    )
    return rank, row


def shortlist(rows, taxid, target=10, skipped=None):
    best = {}
    for row in rows:
        try:
            candidate = _candidate(row, taxid)
        except ValueError as exc:
            if skipped is not None:
                skipped.append(
                    {"run_accession": row.get("run_accession") or "", "reason": str(exc)}
                )
            continue
        if candidate:
            sample = row["sample_accession"]
            if sample not in best or candidate[0] < best[sample][0]:
                best[sample] = candidate

    groups = defaultdict(list)
    experiments = set()
    studies = Counter()
    for rank, row in sorted(best.values(), key=lambda item: item[0]):
        experiment = row["experiment_accession"]
        if experiment in experiments:
            continue
        experiments.add(experiment)
        key = row["tissue"], row["study_accession"]
        # Interleave studies before taking further replicates from the same project.
        groups[row["tissue"]].append((rank[0], studies[key], rank, row))
        studies[key] += 1
    for tissue in sorted(groups):
        ordered = sorted(groups[tissue], key=lambda item: item[:3])
        for i, (_, _, _, row) in enumerate(ordered[:MAX_PER_TISSUE]):
            row["selected"] = int(i < target and not row["review"])
            yield row


def search(args):
    if not 1 <= args.per_tissue <= MAX_PER_TISSUE:
        raise ValueError("Use 1 to 20 libraries per tissue.")
    runs = sorted(set(args.runs or []))
    if any(not RUN.fullmatch(run) for run in runs):
        raise ValueError("--runs expects SRR, ERR or DRR run accessions.")
    dest = args.out_dir.resolve()
    if dest.exists() and any(dest.iterdir()):
        raise ValueError(f"Choose a new or empty directory to preserve earlier reviews: {dest}")
    cache = MetadataCache.from_args(args, "rna-search")
    taxid = resolve_taxid(args, cache)
    skipped = []
    panel = list(shortlist(ena_runs(taxid, runs, cache), taxid, args.per_tissue, skipped))
    if cache.directory:
        print(f"RNA metadata cache: {cache.hits} hits, {cache.misses} misses ({cache.directory})")
    if runs:
        missing = set(runs) - {r["run_accession"] for r in panel}
        if missing:
            print("Not shortlisted: " + ", ".join(sorted(missing)), file=sys.stderr)
    if not panel:
        if skipped:
            print(
                f"Skipped {len(skipped)} invalid records. First: {skipped[0]['run_accession']} {skipped[0]['reason']}",
                file=sys.stderr,
            )
        raise ValueError("No eligible paired RNA-seq runs with verifiable FASTQs found.")
    dest.mkdir(parents=True, exist_ok=True)
    if skipped:
        skipped.sort(key=lambda row: row["run_accession"])
        write_table(dest / "skipped.tsv", ("run_accession", "reason"), skipped)
        print(
            f"Skipped {len(skipped)} invalid records. See {dest / 'skipped.tsv'}", file=sys.stderr
        )
    plan = dest / "libraries.tsv"
    write_table(plan, ("selected", "tissue", "review", "download_bytes", *FIELDS), panel)
    review(plan, confirm=False)


def main(argv):
    parser = argparse.ArgumentParser(prog="oriongeno " + argv[0], allow_abbrev=False)
    if argv[0] == "rna-search":
        parser.description = "Plan a tissue-balanced RNA search using public metadata only."
        add_target_args(parser)
        parser.add_argument(
            "--out-dir", type=Path, required=True, help="New or empty plan directory."
        )
        parser.add_argument(
            "--per-tissue", type=int, default=10, help="Target per tissue (1-20, default 10)."
        )
        parser.add_argument(
            "--runs", nargs="+", help="Restrict discovery to these SRR/ERR/DRR runs."
        )
        add_cache_args(parser)
    else:
        parser.description = "Preview a reviewed RNA plan. FASTQs require explicit --confirm."
        parser.add_argument("--plan", type=Path, required=True, help="Path to libraries.tsv.")
        parser.add_argument(
            "--confirm", action="store_true", help="Download the last previewed selection."
        )
    args = parser.parse_args(argv[1:])
    try:
        if argv[0] == "rna-search":
            search(args)
        else:
            review(args.plan.resolve(), confirm=args.confirm)
    except (OSError, ValueError, csv.Error, HTTPException) as error:
        parser.error(str(error))
