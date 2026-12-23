"""Review RNA plans offline and fetch only explicitly approved ENA FASTQ pairs."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import re
from collections import Counter
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen

from .evidence_download import fetch_verified, write_table
from .rnaseq_manifest import KNOWN_TAGS

MAX_PER_TISSUE = 20
RUN = re.compile(r"[SED]RR[0-9]+")
ENA_PATH = re.compile(r"ftp\.sra\.ebi\.ac\.uk/vol1/fastq/[SED]RR[0-9]{3}/(?:[0-9]{3}/)?")


def fastq_pair(row):
    """Validate both mate paths and their corresponding sizes and checksums together."""
    run = row["run_accession"]
    paths, sizes, hashes = (row[k].split(";") for k in ("fastq_ftp", "fastq_bytes", "fastq_md5"))
    if not RUN.fullmatch(run) or (len(paths), len(sizes), len(hashes)) != (2, 2, 2):
        raise ValueError(f"Expected an ENA FASTQ pair for {run}.")
    files = []
    for i, (path, size, md5) in enumerate(sorted(zip(paths, sizes, hashes)), start=1):
        prefix = ENA_PATH.match(path)
        if (
            not prefix
            or path[prefix.end() :] != f"{run}/{run}_{i}.fastq.gz"
            or int(size) <= 0
            or not re.fullmatch("[0-9a-fA-F]{32}", md5)
        ):
            raise ValueError(f"Invalid ENA mate, byte count or checksum for {run}.")
        files.append(("https://" + path, int(size), md5.lower()))
    return files


def _read_plan(content):
    reader = csv.DictReader(io.StringIO(content.decode("utf-8-sig")), delimiter="\t")
    required = {
        "selected",
        "tissue",
        "tax_id",
        "sample_accession",
        "experiment_accession",
        "run_accession",
        "fastq_ftp",
        "fastq_bytes",
        "fastq_md5",
        "download_bytes",
    }
    header = reader.fieldnames or []
    if not required.issubset(header) or len(header) != len(set(header)):
        raise ValueError("Missing or duplicate columns in RNA plan.")
    selected = []
    counts, sizes, listed = Counter(), Counter(), Counter()
    samples, experiments, runs, taxa = set(), set(), set(), set()
    for line, row in enumerate(reader, 2):
        if None in row or None in row.values() or row["selected"] not in {"0", "1"}:
            raise ValueError(f"Invalid row {line}. Use selected=1 or 0.")
        tissue = row["tissue"]
        listed[tissue] += 1
        if row["selected"] == "0":
            continue
        if not re.fullmatch(r"[\w][\w.-]*", tissue) or tissue in KNOWN_TAGS:
            raise ValueError(f"Provide a single tissue label without spaces on line {line}.")
        for key, seen in (
            ("sample_accession", samples),
            ("experiment_accession", experiments),
            ("run_accession", runs),
        ):
            if not row[key] or row[key] in seen:
                raise ValueError(f"Missing or duplicate {key} on line {line}.")
            seen.add(row[key])
        taxa.add(row["tax_id"])
        if len(taxa) > 1 or not row["tax_id"].isdecimal() or int(row["tax_id"]) <= 0:
            raise ValueError("Each selection requires one valid TaxID.")
        pair = fastq_pair(row)
        size = sum(n for _, n, _ in pair)
        if size != int(row["download_bytes"]):
            raise ValueError(f"Incorrect FASTQ byte total on line {line}.")
        counts[tissue] += 1
        if counts[tissue] > MAX_PER_TISSUE:
            raise ValueError(f"Select at most {MAX_PER_TISSUE} libraries for {tissue}.")
        sizes[tissue] += size
        selected.append((tissue, pair))
    distribution = [
        dict(
            tissue=t,
            selected=counts[t],
            unselected=listed[t] - counts[t],
            below_six=int(0 < counts[t] < 6),
            download_bytes=sizes[t],
            download_gb=f"{sizes[t] / 1e9:.3f}",
        )
        for t in sorted(listed)
    ]
    if not distribution:
        raise ValueError("RNA plan contains no libraries.")
    return selected, distribution


def _download(dest, selected):
    if not selected:
        raise ValueError("Select at least one library and preview the plan first.")
    if any(c.isspace() or c == "," for c in str(dest)):
        raise ValueError("RNA list paths cannot contain whitespace or commas.")
    reads = dest / "fastq"
    manifest = dest / "rnaseq.list"
    files, lines = [], []
    for tissue, pair in selected:
        mates = []
        for url, size, md5 in pair:
            path = reads / url.rsplit("/", 1)[-1]
            files.append((path, url, size, md5))
            mates.append(str(path))
        lines.append(" ".join([*mates, "fastq", tissue]) + "\n")
    content = "".join(lines)
    if manifest.exists() and manifest.read_text(encoding="utf-8") != content:
        raise ValueError(f"Existing {manifest} differs. Use a new plan directory.")
    reads.mkdir(exist_ok=True)
    for i, (path, url, size, md5) in enumerate(files, 1):
        print(
            f"[{i}/{len(files)}] {'Verifying' if path.exists() else 'Downloading'} {path.name}",
            flush=True,
        )
        fetch_verified(path, url, size, md5, urlopen)
    if not manifest.exists():
        with NamedTemporaryFile("w", encoding="utf-8", dir=dest, delete=False) as handle:
            handle.write(content)
        Path(handle.name).replace(manifest)
    print(f"Verified RNA list: {manifest}")


def review(plan: Path, *, confirm: bool):
    if plan.name != "libraries.tsv":
        raise ValueError("Use the libraries.tsv produced by rna-search.")
    content = plan.read_bytes()
    selected, distribution = _read_plan(content)
    dest = plan.parent
    total = sum(row["download_bytes"] for row in distribution)
    tissues = sum(row["selected"] > 0 for row in distribution)
    summary = dict(
        selected_libraries=len(selected),
        selected_tissues=tissues,
        download_bytes=total,
        download_gb=round(total / 1e9, 3),
        plan_sha256=hashlib.sha256(content).hexdigest(),
    )
    report = dest / "summary.json"
    if confirm:
        if not report.is_file() or json.loads(report.read_text(encoding="utf-8")) != summary:
            raise ValueError("Plan changed or not previewed. Re-run without --confirm first.")
    else:
        write_table(dest / "tissues.tsv", list(distribution[0]), distribution)
        report.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        f"{len(selected)} libraries in {tissues} tissues, estimated compressed FASTQ size "
        f"{total / 1e9:.3f} GB ({total:,} bytes)."
    )
    print(f"Selection: {plan}\nTissues: {dest / 'tissues.tsv'}\nTotals: {report}")
    if confirm:
        _download(dest, selected)
    else:
        print("No reads downloaded. Edit selected (0 or 1) and tissue if needed.")
        print(f'Preview after changes: oriongeno rna-download --plan "{plan}"')
        if selected:
            print(f'After review: oriongeno rna-download --plan "{plan}" --confirm')
