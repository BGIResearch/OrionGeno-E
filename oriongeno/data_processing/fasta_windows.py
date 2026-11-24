"""Array-shaped FASTA windows that materialize only the requested rows."""

import copy
import numpy as np


def encoding_table(upper_only):
    table = np.zeros((256, 5 if upper_only else 9), dtype=np.uint8)
    table[:, 4] = 1
    for channel, base in enumerate("ACGT" if upper_only else "ACGTacgt"):
        table[ord(base)] = 0
        table[ord(base), channel if channel < 4 else channel + 1] = 1
    return table


class FastaWindows:
    def __init__(self, sequences, coordinates, core, flank, strand, upper_only):
        self.sequences, self.coordinates = sequences, coordinates
        self.core, self.flank, self.strand = core, flank, strand
        self.upper_only = upper_only
        self.rows = range(len(coordinates))
        self.columns = range(core + 2 * flank)
        self.table = encoding_table(upper_only)
        self.dtype = np.dtype(np.uint8)

    @property
    def shape(self):
        return len(self.rows), len(self.columns), self.table.shape[1]

    def __len__(self):
        return len(self.rows)

    def __getitem__(self, key):
        keys = key if isinstance(key, tuple) else (key,)
        row_key = keys[0]
        if isinstance(row_key, slice):
            view = copy.copy(self)
            view.rows = self.rows[row_key]
            if len(keys) > 1:
                view.columns = self.columns[keys[1]]
            return view
        name, _strand, start, _end = self.coordinates[self.rows[row_key]]
        sequence = self.sequences[name]
        left, right = start - 1 - self.flank, start - 1 + self.core + self.flank
        text = sequence[max(0, left):min(len(sequence), right)]
        if self.upper_only:
            text = text.upper()
        result = np.zeros((self.core + 2 * self.flank, self.table.shape[1]), dtype=np.uint8)
        result[:, 4] = 1
        offset = max(0, -left)
        result[offset:offset + len(text)] = self.table[np.frombuffer(text.encode("ascii"), dtype=np.uint8)]
        if self.strand == "-":
            channels = [3, 2, 1, 0, 4] if self.upper_only else [3, 2, 1, 0, 4, 8, 7, 6, 5]
            result = result[::-1, channels]
        # range slicing composes flank trimming and reversal without reading DNA.
        result = result[self.columns.start:self.columns.stop:self.columns.step]
        return result[keys[1:]] if len(keys) > 1 else result

    def __iter__(self):
        for index in range(len(self)):
            yield self[index]

    def __array__(self, dtype=None, copy=None):
        values = np.stack(list(self))
        return values.astype(dtype, copy=False) if dtype is not None else values
