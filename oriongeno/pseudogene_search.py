"""Candidate-only protein/genome search; reference pseudogene labels are not inputs."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

from .annotation_io import open_annotation_text, parse_attributes


def protein_records(path):
    name, parts = None, []
    with open_annotation_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name:
                    yield name, "".join(parts).upper().rstrip("*")
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name:
        yield name, "".join(parts).upper().rstrip("*")


def prepare_parents(proteins, output, models=None):
    """Longest supplied protein per gene, then collapse identical sequences.

    Unknown protein IDs remain independent; no naming convention is assumed.
    The source map preserves all aliases after sequence deduplication.
    """
    parents = {}
    if models:
        with open_annotation_text(models) as handle:
            for line in handle:
                fields = line.rstrip().split("\t")
                if len(fields) == 9 and fields[2] in {"mRNA", "transcript"}:
                    attrs = parse_attributes(fields[8])
                    if attrs.get("ID") and attrs.get("Parent"):
                        parents[attrs["ID"]] = attrs["Parent"]
    best = {}
    for name, seq in protein_records(proteins):
        if not seq or "*" in seq:
            continue
        gene = parents.get(name, name)
        if gene not in best or (len(seq), name) > (len(best[gene][1]), best[gene][0]):
            best[gene] = name, seq
    sequences = {}
    for gene, (name, seq) in sorted(best.items()):
        sequences.setdefault(seq, []).append({"gene_id": gene, "protein_id": name})
    source_map = {}
    with open(output, "w", encoding="utf-8") as handle:
        for seq, aliases in sorted(sequences.items(), key=lambda row: row[1][0]["protein_id"]):
            identifier = aliases[0]["protein_id"]
            handle.write(f">{identifier}\n{seq}\n")
            source_map[identifier] = aliases
    return source_map


def run_search(
    genome,
    proteins,
    output,
    *,
    models=None,
    executable="miniprot",
    threads=8,
    secondary_ratio=0.5,
    output_ratio=0.5,
    max_secondary=100,
    max_intron=300000,
):
    for value, name in [(secondary_ratio, "secondary_ratio"), (output_ratio, "output_ratio")]:
        if not 0 < value <= 1:
            raise ValueError(f"{name} must be in (0, 1]")
    if min(threads, max_secondary, max_intron) < 1:
        raise ValueError("threads, max_secondary and max_intron must be positive")
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    parent_fasta = str(output) + ".parents.faa"
    aliases = prepare_parents(proteins, parent_fasta, models)
    version = subprocess.run(
        [executable, "--version"], capture_output=True, text=True, check=True
    ).stdout.strip()
    command = [
        executable,
        "-p",
        str(secondary_ratio),
        "--outs=" + str(output_ratio),
        "-N",
        str(max_secondary),
        "-G",
        str(max_intron),
        "-t",
        str(threads),
        "--gff",
        str(genome),
        parent_fasta,
    ]
    manifest = {
        "command": command,
        "miniprot_version": version,
        "parent_sequences": len(aliases),
        "parent_aliases": aliases,
        "reference_annotation_used": False,
        "scope": "Candidate-only search; coding-model alignment parameters are unchanged.",
    }
    manifest_path = Path(str(output) + ".manifest.json")
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    temporary = Path(str(output) + ".tmp")
    if aliases:
        with (
            temporary.open("w", encoding="utf-8") as handle,
            open(str(output) + ".log", "w") as log,
        ):
            subprocess.run(command, stdout=handle, stderr=log, check=True)
    else:
        temporary.write_text("", encoding="utf-8")
    temporary.replace(output)
    digest = hashlib.sha256()
    with output.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    manifest.update(output_sha256=digest.hexdigest(), status="complete")
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--proteins", required=True)
    parser.add_argument("--models")
    parser.add_argument("--output", required=True)
    parser.add_argument("--miniprot", default="miniprot")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--secondary-ratio", type=float, default=0.5)
    parser.add_argument("--output-ratio", type=float, default=0.5)
    parser.add_argument("--max-secondary", type=int, default=100)
    parser.add_argument("--max-intron", type=int, default=300000)
    args = parser.parse_args(argv)
    manifest = run_search(
        args.genome,
        args.proteins,
        args.output,
        models=args.models,
        executable=args.miniprot,
        threads=args.threads,
        secondary_ratio=args.secondary_ratio,
        output_ratio=args.output_ratio,
        max_secondary=args.max_secondary,
        max_intron=args.max_intron,
    )
    print(json.dumps({k: v for k, v in manifest.items() if k != "parent_aliases"}, indent=2))


if __name__ == "__main__":
    main()
