"""Shared preview tables and integrity-checked file transfers for evidence commands."""

import csv
import hashlib
from contextlib import closing
from pathlib import Path
from tempfile import NamedTemporaryFile

CHUNK = 1024 * 1024


def write_table(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            # Protect spreadsheet users from formulas in free-text archive metadata.
            writer.writerow(
                {
                    k: "'" + v
                    if isinstance(v, str) and v.lstrip().startswith(("=", "+", "-", "@"))
                    else v
                    for k, v in row.items()
                }
            )


def fetch_verified(path, url, size, expected, opener):
    existing = path.exists()
    temp = None
    digest = hashlib.md5(usedforsecurity=False)
    total = 0
    try:
        if existing:
            source = path.open("rb")
        else:
            temp = NamedTemporaryFile(dir=path.parent, suffix=".part", delete=False)
            source = opener(url, timeout=120)
        with closing(source):
            for block in iter(lambda: source.read(CHUNK), b""):
                total += len(block)
                if total > size:
                    raise ValueError(f"File exceeds planned size: {path}")
                digest.update(block)
                if temp:
                    temp.write(block)
        if total != size or digest.hexdigest() != expected:
            raise ValueError(f"Size or MD5 mismatch: {path}. Check the file and retry.")
        if temp:
            temp.close()
            Path(temp.name).replace(path)
    finally:
        if temp:
            temp.close()
            Path(temp.name).unlink(missing_ok=True)
