"""Resolve a small tissue sample sheet into sequencing libraries."""

from __future__ import annotations

import csv
import hashlib
import io
import os
import re
from dataclasses import dataclass, field
from pathlib import Path


@dataclass
class TissueLibrary:
    library_id: str
    tissue: str
    data_type: str
    layout: str
    paths: list[str] = field(default_factory=list)
    mates: list[str] = field(default_factory=list)
    strandedness: str = "unstranded"

    @property
    def assay(self) -> str:
        return "short_read" if self.data_type == "short" else "long_read"


READ_SUFFIX = re.compile(r"\.(fastq|fq|fasta|fa|fna)(\.gz)?$", re.IGNORECASE)
MATE_SUFFIX = re.compile(r"^(.*)[._-](?:R)?([12])([._-]\d{3})?$", re.IGNORECASE)
DATA_TYPES = {"short", "long", "isoform"}


def tissue_bam_rows(samples, work_dir):
    """Reuse evidence alignments while keeping short reads and isoform support separate."""
    rows = []
    seen_inputs = set()
    for sample in samples:
        if not sample.get("tissue") or sample.get("source") != "rnaseq":
            continue
        for filename in sample["files"]:
            source = Path(filename).resolve()
            if source in seen_inputs:
                raise ValueError(f"RNA input appears in multiple tissue-labelled libraries: {source}")
            seen_inputs.add(source)
        tag = sample["tag"]
        short = tag in {"fastq", "fasta", "bam", "mix", "bam_mix"}
        products = [("short_bam", "short" if short else "isoform", sample["sample_id"])]
        if tag in {"mix", "bam_mix"}:
            products.append(("long_bam", "isoform", sample["sample_id"] + "_long"))
        for key, kind, identifier in products:
            rows.append({"sample_path": str((Path(work_dir) / sample["expected"][key]).resolve()),
                         "tissue": sample["tissue"], "data_type": kind, "library_id": identifier})
    return rows


def write_tissue_bam_sheet(path, rows):
    """Publish a stable input sheet outside the tissue output directory."""
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=["sample_path", "tissue", "data_type", "library_id"],
                            delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    content = stream.getvalue()
    path = Path(path)
    if path.exists() and path.read_text(encoding="utf-8") == content:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(content, encoding="utf-8", newline="")
    os.replace(temporary, path)


def read_sample_sheet(path: str | Path, default_strandedness="unstranded") -> list[TissueLibrary]:
    """Pair terminal R1/R2 or _1/_2 names; never infer biological replication."""
    sheet = Path(path).resolve()
    records = {}
    with sheet.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(
            (line for line in handle if line.strip() and not line.lstrip().startswith("#")),
            delimiter="\t",
        )
        required = {"sample_path", "tissue"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("Sample sheet must be tab-separated with sample_path and tissue headers.")
        if len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError("Sample sheet contains duplicate column names.")
        allowed = required | {"data_type", "library_id", "strandedness"}
        unknown = set(reader.fieldnames) - allowed
        if unknown:
            raise ValueError(f"Unknown sample-sheet columns: {sorted(unknown)}")
        for number, row in enumerate(reader, 2):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{sheet}:{number}: inconsistent number of columns")
            row = {key: value.strip() for key, value in row.items()}
            tissue, name = row["tissue"], row["sample_path"]
            kind = row.get("data_type") or "short"
            strandedness = row.get("strandedness") or default_strandedness
            if strandedness not in {"unstranded", "forward", "reverse"}:
                raise ValueError(f"Unknown strandedness: {strandedness}")
            if not name or not tissue or kind not in DATA_TYPES:
                raise ValueError(f"{sheet}:{number}: require a path, tissue and short/long/isoform data_type")
            source = Path(name).expanduser()
            source = (sheet.parent / source).resolve() if not source.is_absolute() else source.resolve()
            if not source.is_file() or not source.stat().st_size:
                raise ValueError(f"Sample file is missing or empty: {source}")
            if str(source) in records:
                raise ValueError(f"Duplicate sample path: {source}")
            # HISAT2 treats commas as file-list separators, even inside one argv item.
            if any(c in str(source) for c in (",", "\n", "\r", "\t")):
                raise ValueError(f"Unsupported delimiter in sample path: {source}")
            suffix = READ_SUFFIX.search(source.name)
            is_bam = source.suffix.lower() == ".bam"
            if not is_bam and suffix is None:
                raise ValueError(f"Expected FASTQ, FASTA or BAM: {source}")
            if kind == "short" and suffix and suffix.group(1).lower() not in {"fastq", "fq"}:
                raise ValueError(f"FASTA transcript sequences need data_type=isoform or long: {source}")
            stem = source.stem if is_bam else source.name[:suffix.start()]
            mate = MATE_SUFFIX.fullmatch(stem) if kind == "short" and not is_bam else None
            pair_key = str(source.parent / (mate.group(1) + (mate.group(3) or ""))) if mate else str(source)
            records[str(source)] = (tissue, kind, row.get("library_id", ""), is_bam, mate, pair_key, stem, strandedness)
    if not records:
        raise ValueError("Sample sheet contains no data rows.")

    pairs = {}
    for source, record in records.items():
        tissue, kind, identifier, is_bam, mate, pair_key, stem, strandedness = record
        if mate:
            bucket = pairs.setdefault(pair_key, {})
            side = int(mate.group(2))
            if side in bucket:
                raise ValueError(f"Ambiguous R{side} files for {pair_key}")
            bucket[side] = source
    libraries = {}
    consumed = set()
    for source, record in records.items():
        if source in consumed:
            continue
        tissue, kind, identifier, is_bam, mate, pair_key, stem, strandedness = record
        mates = []
        if mate:
            pair = pairs[pair_key]
            if set(pair) != {1, 2}:
                raise ValueError(f"Missing R1/R2 mate for {source}")
            source, second = pair[1], pair[2]
            left, right = records[source], records[second]
            if left[:3] != right[:3] or left[7] != right[7]:
                raise ValueError(f"R1/R2 tissue, data_type, library_id or strandedness conflict: {source}, {second}")
            mates = [second]
            consumed.add(second)
            stem = mate.group(1)
        consumed.add(source)
        layout = "bam" if is_bam else "paired" if mate else "single"
        if not identifier:
            slug = re.sub(r"[^A-Za-z0-9_.-]", "_", stem)[:60] or "sample"
            identifier = slug + "_" + hashlib.sha256(pair_key.encode()).hexdigest()[:10]
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", identifier):
            raise ValueError(f"Invalid library_id {identifier!r}; use letters, digits, dot, dash or underscore.")
        if identifier in libraries:
            library = libraries[identifier]
            if (library.tissue, library.data_type, library.layout, library.strandedness) != (tissue, kind, layout, strandedness):
                raise ValueError(f"Conflicting tissue, type or layout for library_id={identifier}")
            if layout == "single":
                raise ValueError(f"Multiple single-read files need distinct library_id values: {identifier}")
            library.paths.append(source)
            library.mates.extend(mates)
        else:
            libraries[identifier] = TissueLibrary(identifier, tissue, kind, layout, [source], mates, strandedness)
    return sorted(libraries.values(), key=lambda item: item.library_id)
