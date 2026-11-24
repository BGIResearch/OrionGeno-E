"""Read sequence intervals without keeping FASTA chromosomes in RAM."""

from bisect import bisect_right
from collections.abc import Mapping
import bz2
import gzip
import os
import tempfile
import threading


class FastaSequence:
    def __init__(self, source, runs, length, uppercase=False):
        self.source, self.runs, self.length = source, runs, length
        self.starts = [run[0] for run in runs]
        self.uppercase = uppercase

    def __len__(self):
        return self.length

    def upper(self):
        return FastaSequence(self.source, self.runs, self.length, True)

    def __str__(self):
        return FastaSequence.__getitem__(self, slice(None))

    def __getitem__(self, key):
        if isinstance(key, int):
            index = key + len(self) if key < 0 else key
            if not 0 <= index < len(self):
                raise IndexError(key)
            return self[index:index + 1]
        start, stop, step = key.indices(len(self))
        if step != 1:
            positions = range(start, stop, step)
            if not positions:
                return ""
            lo, hi = min(positions[0], positions[-1]), max(positions[0], positions[-1])
            return self[lo:hi + 1][start - lo::step][:len(positions)]
        parts = []
        while start < stop:
            run_index = bisect_right(self.starts, start) - 1
            base, offset, width, stride, count = self.runs[run_index]
            end = min(stop, base + width * count)
            first_line, first_col = divmod(start - base, width)
            last_line, last_col = divmod(end - base - 1, width)
            left = offset + first_line * stride + first_col
            right = offset + last_line * stride + last_col + 1
            with self.source.lock:
                self.source.handle.seek(left)
                raw = self.source.handle.read(right - left)
            # Only line-edge whitespace is omitted by the FASTA readers.
            parts.append(b"".join(line.strip() for line in raw.splitlines()).decode("ascii"))
            start = end
        text = "".join(parts)
        return text.upper() if self.uppercase else text


class FastaRecordSequence(FastaSequence):
    def __getitem__(self, key):
        from Bio.Seq import Seq
        value = super().__getitem__(key)
        return value if isinstance(key, int) else Seq(value)


class FastaRecord:
    """The small subset of SeqRecord used by prediction and CDS filtering."""
    def __init__(self, name, sequence):
        self.id = self.name = self.description = name
        self._sequence = sequence
        self.annotations, self.features, self.dbxrefs = {}, [], []

    @property
    def seq(self):
        sequence = self._sequence
        return FastaRecordSequence(sequence.source, sequence.runs, len(sequence), sequence.uppercase)


class PackedSequenceStore:
    def __init__(self):
        self.handle = tempfile.TemporaryFile()
        self.lock = threading.Lock()

    def record(self, name, text):
        offset = self.handle.seek(0, 2)
        self.handle.write(text.encode("ascii"))
        return FastaRecord(name, FastaSequence(self, [[0, offset, len(text), len(text), 1]], len(text)))


class IndexedFasta(Mapping):
    """Index runs of equally wrapped lines; compressed input uses a temporary file.

    The index is private to this reader, so read-only references and concurrent
    workflow jobs need no sidecars, locks on the reference, or stale-index checks.
    """
    def __init__(self, path, *, records=False):
        self.records = records
        self.lock = threading.Lock()
        self.entries = {}
        path = os.fspath(path)
        if path.endswith((".gz", ".bz2")):
            opener = gzip.open if path.endswith(".gz") else bz2.open
            self.handle = tempfile.TemporaryFile()
            try:
                with opener(path, "rb") as source:
                    while block := source.read(1024 * 1024):
                        self.handle.write(block)
                self.handle.seek(0)
            except BaseException:
                self.handle.close()
                raise
        else:
            self.handle = open(path, "rb")
        try:
            name, runs, length = None, [], 0
            continuation = False
            while True:
                offset = self.handle.tell()
                raw = self.handle.readline(1024 * 1024)
                if not raw:
                    break
                is_header = not continuation and raw.startswith(b">")
                continuation = not raw.endswith(b"\n")
                if is_header:
                    if name is not None:
                        self.entries[name] = FastaSequence(self, runs, length)
                    fields = raw[1:].split()
                    if not fields or (continuation and len(raw) == 1024 * 1024):
                        raise ValueError("Empty or excessively long FASTA header")
                    name = fields[0].decode("utf-8")
                    if records and name in self.entries:
                        raise ValueError(f"Duplicate FASTA identifier: {name}")
                    runs, length = [], 0
                elif name is not None:
                    data = raw.strip()
                    if not data:
                        continue
                    width = len(data)
                    offset += len(raw) - len(raw.lstrip())
                    if (runs and runs[-1][2:4] == [width, len(raw)]
                            and runs[-1][1] + runs[-1][3] * runs[-1][4] == offset):
                        runs[-1][4] += 1
                    else:
                        runs.append([length, offset, width, len(raw), 1])
                    length += width
            if name is not None:
                self.entries[name] = FastaSequence(self, runs, length)
        except BaseException:
            self.handle.close()
            raise

    def __getitem__(self, name):
        value = self.entries[name]
        return FastaRecord(name, value) if self.records else value

    def __iter__(self):
        return iter(self.entries)

    def __len__(self):
        return len(self.entries)

    def __del__(self):
        handle = getattr(self, "handle", None)
        if handle is not None:
            handle.close()
