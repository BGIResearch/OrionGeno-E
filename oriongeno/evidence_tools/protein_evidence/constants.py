"""Constants operations for protein evidence."""

from __future__ import annotations

import re

UNUSED_GENE_RE = re.compile(r"^ID=(\S+);geneID=(\S+);identity=(\S+);similarity=(\S+)")


OUTPUT_GENE_RE = re.compile(r"ID=(\S+);geneID=(\S+);identity=(\S+);similarity=(\S+)$")


CLUSTER_RE = re.compile(
    r"^ID=(\S+);exonCount=(\S+);exons=(\S+);CDS=(\S+);CDSphase=(\S+);locus=(\S+)"
)


EXT = 33


LENGTH_FRACTION = 0.75


CODE = {"A": 0, "a": 0, "C": 1, "c": 1, "G": 2, "g": 2, "T": 3, "t": 3, "N": 4, "n": 4}


# --- convert_miniprot_gff ---
MRNA_ATTR_RE = re.compile(
    r"^ID=(\S+);Rank=(\S+);Identity=(\d+.\d+);Positive=(\d+.\d+);.*Target=(\S+)\s\d+\s\d+$"
)
