"""I/O helpers for merge feature preparation."""

import json
import subprocess
from pathlib import Path

from oriongeno.merge.annotation import read_annotation
from oriongeno.fasta_io import iter_fasta_entries


def annotation_models(path):
    result = {}
    for tid, model in read_annotation(path).transcripts.items():
        segments = model.cds_segments or model.exon_segments
        if not segments:
            continue
        result[tid] = {
            "seq": segments[0][0],
            "strand": segments[0][1],
            "CDS": sorted({(a, b) for _, _, a, b in model.cds_segments}),
            "exon": sorted({(a, b) for _, _, a, b in model.exon_segments}),
        }
    return result


def execute(command, log):
    with Path(log).open("w") as stream:
        result = subprocess.run(list(map(str, command)), stdout=stream, stderr=subprocess.STDOUT)
    if result.returncode:
        tail = "\n".join(Path(log).read_text(errors="replace").splitlines()[-40:])
        raise RuntimeError(f"{command[0]} failed ({result.returncode}):\n{tail}")


def save(path, value):
    Path(path).write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def fasta(path):
    with Path(path).open() as stream:
        yield from ((entry.identifier, entry.sequence) for entry in iter_fasta_entries(stream))
