"""Short-lived local cache for validated evidence search metadata only."""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import sys
import time
import zlib
from contextlib import suppress
from pathlib import Path
from tempfile import NamedTemporaryFile

MAX_AGE = 24 * 60 * 60


def default_cache_dir(command) -> Path:
    root = os.getenv("XDG_CACHE_HOME") or os.getenv("LOCALAPPDATA") or Path.home() / ".cache"
    return Path(root) / "oriongeno" / command


def add_cache_args(parser):
    parser.add_argument("--cache-dir", type=Path, help="Shared metadata cache (24 hours).")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--refresh-cache", action="store_true", help="Fetch fresh metadata and update the cache."
    )
    mode.add_argument(
        "--no-cache", action="store_true", help="Do not read or write the metadata cache."
    )


class MetadataCache:
    def __init__(self, directory: Path | None, *, refresh=False):
        self.directory = directory
        self.refresh = refresh
        self.hits = 0
        self.misses = 0

    @classmethod
    def from_args(cls, args, command):
        if args.no_cache:
            return cls(None)
        directory = (args.cache_dir or default_cache_dir(command)).expanduser().resolve()
        return cls(directory, refresh=args.refresh_cache)

    def get(self, key, load, *, compressed=False):
        if self.directory is None:
            return load()
        # Version the key so incompatible metadata formats never share entries.
        name = hashlib.sha256(("v1:" + key).encode()).hexdigest()
        path = self.directory / (name + (".gz" if compressed else ".json"))
        if not self.refresh:
            try:
                if 0 <= time.time() - path.stat().st_mtime < MAX_AGE:
                    if compressed:
                        # Read to EOF before exposing any rows, so gzip verifies the CRC.
                        with gzip.open(path, "rb") as f:
                            if f.read(len(name)) != name.encode():
                                raise ValueError("Wrong cache key")
                            data = f.read()
                            if not data:
                                raise ValueError("Empty cache entry")
                    else:
                        record = json.loads(path.read_bytes())
                        data = record["data"]
                        if record["key"] != key or record["digest"] != _digest(data):
                            raise ValueError("Invalid cache entry")
                    self.hits += 1
                    return data
            except (OSError, ValueError, KeyError, TypeError, EOFError, zlib.error):
                pass  # Missing, unreadable or damaged entries are cache misses.

        self.misses += 1
        data = load()  # Never cache a failed request or a partial list of pages.
        tmp = None
        try:
            self.directory.mkdir(parents=True, exist_ok=True)
            with NamedTemporaryFile("wb", dir=self.directory, delete=False) as f:
                tmp = Path(f.name)
                if compressed:
                    with gzip.GzipFile(fileobj=f, mode="wb", compresslevel=1) as stream:
                        stream.write(name.encode())
                        stream.write(data)
                else:
                    f.write(
                        json.dumps({"key": key, "digest": _digest(data), "data": data}).encode()
                    )
            tmp.replace(path)
        except OSError as exc:
            if tmp is not None:
                with suppress(OSError):
                    tmp.unlink(missing_ok=True)
            print(
                f"Cannot write metadata cache, continuing without caching: {exc}", file=sys.stderr
            )
            self.directory = None
        return data


def _digest(data):
    return hashlib.sha256(json.dumps(data, separators=(",", ":")).encode()).hexdigest()
