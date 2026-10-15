#!/usr/bin/env python3
"""Maintainer utility: rebuild the 200 kb Arabidopsis fixture (requires pysam)."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path


CONTIG = "NC_003070.9"
LENGTH = 200_000


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            sha.update(block)
    return sha.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("genome", "bam", "proteins", "protein-alignments", "predictions", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    import pysam

    if args.output.exists() and any(args.output.iterdir()):
        parser.error("--output must be an empty or new directory")
    args.output.mkdir(parents=True, exist_ok=True)
    with pysam.FastaFile(str(args.genome)) as genome:
        sequence = genome.fetch(CONTIG, 0, LENGTH)
    if len(sequence) != LENGTH:
        parser.error("Expected the full Arabidopsis chromosome NC_003070.9")
    (args.output / "genome.fna").write_text(
        f">{CONTIG}\n" + "\n".join(sequence[i:i+80] for i in range(0, LENGTH, 80)) + "\n"
    )

    # The original coordinate-sorted BAM need not be indexed or modified.
    records = []
    with pysam.AlignmentFile(str(args.bam), "rb") as bam:
        if bam.header.to_dict().get("HD", {}).get("SO") != "coordinate":
            parser.error("Source BAM must be coordinate sorted")
        tid = bam.get_tid(CONTIG)
        if tid < 0:
            parser.error(f"Source BAM lacks {CONTIG}")
        for read in bam:
            if read.reference_id > tid or (read.reference_id == tid and read.reference_start >= LENGTH):
                break
            if (
                read.reference_id == tid and not read.is_unmapped
                and not read.is_secondary and not read.is_supplementary
                and read.reference_end <= LENGTH and read.mapping_quality >= 20
                and read.is_paired and not read.mate_is_unmapped
                and read.next_reference_id == tid and 0 <= read.next_reference_start < LENGTH
            ):
                records.append(read)
    counts = Counter(read.query_name for read in records)
    names = sorted(
        (name for name, count in counts.items() if count == 2),
        key=lambda name: hashlib.sha256(name.encode()).digest(),
    )[:10_000]
    if not names or any(not name.startswith("SRR10161355.") for name in names):
        parser.error("Expected paired RNA-seq alignments from SRR10161355")
    selected = set(names)
    header = pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": CONTIG, "LN": LENGTH}],
    })
    written = 0
    bam_path = args.output / "rnaseq.bam"
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as dest:
        for read in records:
            if read.query_name not in selected:
                continue
            fields = read.to_string().split("\t")
            # Drop source program paths and alternate alignments outside the slice.
            fields = fields[:11] + [
                field for field in fields[11:]
                if field.split(":", 1)[0] not in {"PG", "RG", "SA", "XA", "OA", "CC", "CP"}
            ]
            dest.write(pysam.AlignedSegment.fromstring("\t".join(fields), header))
            written += 1
    pysam.index(str(bam_path))

    protein_ids = set()
    with args.protein_alignments.open() as handle:
        for line in handle:
            fields = line.rstrip().split("\t")
            if (len(fields) == 9 and fields[0] == CONTIG and fields[2] == "gene"
                    and 1 <= int(fields[3]) <= int(fields[4]) <= LENGTH):
                attrs = dict(item.split("=", 1) for item in fields[8].split(";") if "=" in item)
                protein_ids.add(attrs["ID"].split(":")[0])
    found = set()
    with args.proteins.open() as source, (args.output / "proteins.faa").open("w") as dest:
        keep = False
        for line in source:
            if line.startswith(">"):
                key = line[1:].split()[0]
                keep = key in protein_ids and key not in found
                if keep:
                    found.add(key)
            if keep:
                dest.write(line)
    protein_path = args.output / "proteins.faa"
    protein_path.write_text(protein_path.read_text().rstrip() + "\n")

    included = set()
    genes = 0
    with args.predictions.open() as source, (args.output / "oriongeno.gff3").open("w") as dest:
        dest.write("##gff-version 3\n")
        for line in source:
            fields = line.rstrip().split("\t")
            if (len(fields) != 9 or fields[0] != CONTIG
                    or not 1 <= int(fields[3]) <= int(fields[4]) <= LENGTH):
                continue
            attrs = dict(item.split("=", 1) for item in fields[8].split(";") if "=" in item)
            if fields[2] == "gene" or any(p in included for p in attrs.get("Parent", "").split(",")):
                dest.write(line)
                if "ID" in attrs:
                    included.add(attrs["ID"])
                genes += fields[2] == "gene"
    if not written or not found or not genes:
        raise ValueError("Source inputs did not produce a usable BAM/protein/prediction fixture")
    metadata = {
        "species": "Arabidopsis thaliana", "assembly": "GCF_000001735.4",
        "region": f"{CONTIG}:1-{LENGTH}", "genome_bases": LENGTH,
        "rna_accession": "SRR10161355", "alignment_records": written,
        "rna_templates": len(selected), "protein_records": len(found), "prediction_genes": genes,
        "source_files": {
            "genome": {"sha256": digest(args.genome)},
            "proteins": {"sha256": digest(args.proteins)},
            "protein_alignments": {"sha256": digest(args.protein_alignments)},
            "predictions": {"sha256": digest(args.predictions)},
        },
        "selection": {
            "bam": "Primary pairs; MAPQ >= 20; both records fully contained; at most 10000 templates "
                   "selected by SHA-256(query name). Single-contig header; source program paths "
                   "and alternate alignment tags removed. Coordinates unchanged.",
            "proteins": "Homologs with fully contained miniprot gene spans in the existing "
                        "500k-protein alignment; selected from the corresponding protein pool.",
            "prediction": "Existing OrionGeno predictions; only fully contained gene hierarchies.",
            "purpose": "Installation and workflow smoke test, not accuracy evaluation.",
        },
        "files": {
            path.name: {"bytes": path.stat().st_size, "sha256": digest(path)}
            for path in sorted(args.output.iterdir()) if path.is_file()
        },
    }
    (args.output / "manifest.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps(metadata, indent=2))


if __name__ == "__main__":
    main()
