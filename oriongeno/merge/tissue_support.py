"""Match filtered RNA assemblies to retained transcript structures."""

import json
from collections import Counter, defaultdict
from urllib.parse import quote

from ..annotation_io import GFF3_ATTRIBUTE_SAFE
from .annotation import open_text
from .models import TranscriptBundle
from .representatives import rna_signature


def transcript_tissue_attributes(path, refs):
    """Count each labelled library once, including across duplicate RNA structures."""
    wanted = {rna_signature(ref.transcript) for ref in refs}
    wanted.discard(None)
    support = defaultdict(set)
    with open_text(path) as source:
        labels = json.loads(source.readline())
        if not isinstance(labels, list) or not all(isinstance(t, str) for t in labels) or not any(labels):
            raise ValueError("Expected tissue labels in library order")
        sizes = Counter(labels)
        for line in source:
            seqid, strand, coords, members = line.rstrip("\r\n").split("\t")
            values = list(map(int, coords.split(",")))
            indices = set(map(int, members.split(",")))
            if (len(values) % 2 or any(a < 1 or b < a for a, b in zip(values[::2], values[1::2]))
                    or any(i < 1 or i > len(labels) or not labels[i - 1] for i in indices)):
                raise ValueError("Invalid tissue support coordinates or library indices")
            exons = [(seqid, strand, a, b) for a, b in zip(values[::2], values[1::2])]
            key = rna_signature(TranscriptBundle("", exon_segments=exons))
            if key in wanted:
                support[key].update(indices)

    attributes = {}
    for key, indices in support.items():
        counts = Counter(labels[i - 1] for i in indices)
        tissues = sorted(counts, key=lambda t: (counts[t] / sizes[t], counts[t], t), reverse=True)
        attributes[key] = {
            "tissue": ",".join(quote(t, safe=GFF3_ATTRIBUTE_SAFE) for t in tissues),
            "tissue_support": ",".join(f"{counts[t]}/{sizes[t]}" for t in tissues),
        }
    return attributes
