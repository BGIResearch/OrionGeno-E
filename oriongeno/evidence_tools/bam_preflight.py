"""Fail-fast validation for user-supplied BAM evidence."""

from __future__ import annotations

import argparse
import gzip
import json
import os
import subprocess
from collections.abc import Iterable
from pathlib import Path
from typing import TextIO

from oriongeno import __version__


def read_fasta_dictionary(path: str | os.PathLike[str]) -> dict[str, int]:
    """Return sequence lengths from a FASTA and reject duplicate names."""
    fasta_path = Path(path)
    opener = gzip.open if fasta_path.suffix.lower() == ".gz" else open
    sequences: dict[str, int] = {}
    current_name: str | None = None
    current_length = 0
    with opener(fasta_path, "rt", encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_name is not None:
                    sequences[current_name] = current_length
                fields = line[1:].split(None, 1)
                if not fields:
                    raise ValueError(f"Empty FASTA sequence name on line {line_number}: {path}")
                current_name = fields[0]
                if current_name in sequences:
                    raise ValueError(f"Duplicate FASTA sequence name {current_name!r}: {path}")
                current_length = 0
                continue
            if current_name is None:
                raise ValueError(f"FASTA sequence data precedes the first header: {path}")
            current_length += len(line)
    if current_name is not None:
        if current_name in sequences:
            raise ValueError(f"Duplicate FASTA sequence name {current_name!r}: {path}")
        sequences[current_name] = current_length
    if not sequences:
        raise ValueError(f"Genome FASTA contains no sequences: {path}")
    return sequences


def parse_sam_header(lines: Iterable[str]) -> tuple[dict[str, int], str]:
    """Parse ``@SQ`` reference lengths and ``@HD SO`` from a SAM header."""
    references: dict[str, int] = {}
    sort_order = "unknown"
    for raw_line in lines:
        line = raw_line.rstrip("\r\n")
        if line.startswith("@HD\t"):
            for field in line.split("\t")[1:]:
                if field.startswith("SO:"):
                    sort_order = field[3:] or "unknown"
        if not line.startswith("@SQ\t"):
            continue
        tags = {}
        for field in line.split("\t")[1:]:
            if ":" in field:
                key, value = field.split(":", 1)
                tags[key] = value
        name = tags.get("SN", "")
        length_text = tags.get("LN", "")
        if not name or not length_text:
            raise ValueError(f"Malformed BAM @SQ line (SN and LN are required): {line}")
        if name in references:
            raise ValueError(f"Duplicate BAM reference name: {name}")
        try:
            length = int(length_text)
        except ValueError as exc:
            raise ValueError(f"Invalid BAM reference length for {name!r}: {length_text!r}") from exc
        if length < 1:
            raise ValueError(f"BAM reference length must be positive for {name!r}: {length}")
        references[name] = length
    if not references:
        raise ValueError("BAM header contains no @SQ reference dictionary lines.")
    return references, sort_order


def compare_reference_dictionaries(
    bam_references: dict[str, int],
    genome_references: dict[str, int],
    *,
    require_complete_dictionary: bool = False,
) -> dict[str, object]:
    """Compare BAM and FASTA reference dictionaries, raising on unsafe mismatches."""
    unknown = sorted(set(bam_references) - set(genome_references))
    missing = sorted(set(genome_references) - set(bam_references))
    length_mismatches = [
        {
            "sequence": name,
            "bam_length": bam_references[name],
            "genome_length": genome_references[name],
        }
        for name in sorted(set(bam_references) & set(genome_references))
        if bam_references[name] != genome_references[name]
    ]
    problems: list[str] = []
    if unknown:
        problems.append("BAM contains references absent from the genome: " + ", ".join(unknown[:10]))
    if length_mismatches:
        preview = ", ".join(
            f"{item['sequence']}({item['bam_length']}!={item['genome_length']})"
            for item in length_mismatches[:10]
        )
        problems.append("BAM/genome reference lengths differ: " + preview)
    if require_complete_dictionary and missing:
        problems.append("BAM is missing genome references: " + ", ".join(missing[:10]))
    if problems:
        raise ValueError("; ".join(problems))
    return {
        "matched_reference_count": len(set(bam_references) & set(genome_references)),
        "unknown_bam_references": unknown,
        "missing_genome_references": missing,
        "length_mismatches": length_mismatches,
        "complete_dictionary_required": require_complete_dictionary,
    }


def validate_bam(
    bam: str,
    genome: str,
    *,
    samtools: str = "samtools",
    require_complete_dictionary: bool = False,
) -> dict[str, object]:
    """Run samtools integrity checks and validate the BAM reference dictionary."""
    bam_path = os.path.abspath(bam)
    genome_path = os.path.abspath(genome)
    for path, label in ((bam_path, "BAM"), (genome_path, "Genome FASTA")):
        if not os.path.isfile(path):
            raise FileNotFoundError(f"{label} does not exist: {path}")
        if os.path.getsize(path) == 0:
            raise ValueError(f"{label} is empty: {path}")

    quickcheck = subprocess.run(
        [samtools, "quickcheck", "-v", bam_path],
        capture_output=True,
        text=True,
        check=False,
    )
    if quickcheck.returncode != 0:
        details = (quickcheck.stderr or quickcheck.stdout).strip()
        raise ValueError(f"samtools quickcheck failed for {bam_path}: {details or 'invalid BAM'}")

    header = subprocess.run(
        [samtools, "view", "-H", bam_path],
        capture_output=True,
        text=True,
        check=False,
    )
    if header.returncode != 0:
        details = (header.stderr or header.stdout).strip()
        raise ValueError(f"Unable to read BAM header for {bam_path}: {details or 'samtools view failed'}")

    bam_references, sort_order = parse_sam_header(header.stdout.splitlines())
    genome_references = read_fasta_dictionary(genome_path)
    comparison = compare_reference_dictionaries(
        bam_references,
        genome_references,
        require_complete_dictionary=require_complete_dictionary,
    )
    return {
        "oriongeno_version": __version__,
        "status": "passed",
        "bam": bam_path,
        "genome": genome_path,
        "samtools": samtools,
        "samtools_quickcheck": "passed",
        "bam_sort_order": sort_order,
        "bam_reference_count": len(bam_references),
        "genome_reference_count": len(genome_references),
        **comparison,
    }


def main(argv: list[str] | None = None, stdout: TextIO | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Validate BAM integrity and reference compatibility before evidence assembly."
    )
    parser.add_argument("--bam", required=True, help="User-supplied BAM evidence.")
    parser.add_argument("--genome", required=True, help="Target genome FASTA.")
    parser.add_argument("--output", help="Optional JSON validation report.")
    parser.add_argument("--samtools", default="samtools", help="samtools executable.")
    parser.add_argument(
        "--require-complete-dictionary",
        action="store_true",
        help="Also require every genome contig to appear in the BAM dictionary.",
    )
    args = parser.parse_args(argv)
    try:
        report = validate_bam(
            args.bam,
            args.genome,
            samtools=args.samtools,
            require_complete_dictionary=args.require_complete_dictionary,
        )
    except (FileNotFoundError, OSError, ValueError) as exc:
        parser.error(str(exc))

    serialized = json.dumps(report, indent=2, sort_keys=True) + "\n"
    if args.output:
        output_path = Path(args.output)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(serialized, encoding="utf-8")
    if stdout is not None:
        stdout.write(serialized)


if __name__ == "__main__":
    main()
