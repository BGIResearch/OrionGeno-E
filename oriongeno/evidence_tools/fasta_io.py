"""Evidence-tool adapters built on the package-wide FASTA/GFF I/O primitives."""

from __future__ import annotations
from typing import Iterable

from ..annotation_io import parse_attributes
from ..fasta_io import iter_fasta_entries

def load_genome(lines: Iterable[str]) -> dict[str, str]:
    """Load a genome FASTA file into a dictionary.

    Args:
        lines: Iterable of lines from a FASTA file

    Returns:
        Dictionary mapping scaffold/chromosome names to sequences

    Notes:
        - Scaffold names are taken from the first word after '>'
        - Sequences are concatenated across multiple lines
        - Preserves case of input sequences

    Examples:
        >>> lines = [">chr1", "ATGC", "GGCC", ">chr2", "TTAA"]
        >>> genome = load_genome(lines)
        >>> genome["chr1"]
        'ATGCGGCC'
        >>> genome["chr2"]
        'TTAA'
    """
    return {entry.identifier: entry.sequence for entry in iter_fasta_entries(lines) if entry.identifier}


def load_transcripts_gff(
    lines: Iterable[str],
    *,
    return_headers: bool = False,
    feature_types: tuple[str, ...] = ("transcript", "mRNA"),
) -> dict[str, list[str]] | tuple[dict[str, str], dict[str, list[str]]]:
    """Load transcripts and their exons from a GFF file.

    Args:
        lines: Iterable of lines from a GFF file
        return_headers: If True, return (headers_dict, exons_dict) tuple.
                       If False (default), return only exons_dict.
        feature_types: Feature types to recognize as transcripts.
                      Default: ("transcript", "mRNA")
                      Use ("gene",) for gene-level features.

    Returns:
        If return_headers=False (default):
            Dictionary mapping transcript/gene IDs to lists of exon GFF lines
        If return_headers=True:
            Tuple of (headers_dict, exons_dict) where:
            - headers_dict: transcript/gene ID -> header line
            - exons_dict: transcript/gene ID -> list of exon lines

    Notes:
        - Expects GFF3 format with ID attribute in column 9
        - Collects 'exon' features under each transcript/gene
        - Skips lines with fewer than 9 columns
        - ID is extracted from first attribute (e.g., "ID=gene001" -> "gene001")

    Examples:
        >>> lines = [
        ...     "chr1\t.\tmRNA\t100\t500\t.\t+\t.\tID=tx1",
        ...     "chr1\t.\texon\t100\t200\t.\t+\t.\tID=tx1.exon1",
        ...     "chr1\t.\texon\t300\t500\t.\t+\t.\tID=tx1.exon2",
        ... ]
        >>> transcripts = load_transcripts_gff(lines)
        >>> len(transcripts["tx1"])
        2
        >>> headers, exons = load_transcripts_gff(lines, return_headers=True)
        >>> "tx1" in headers
        True
    """
    transcript: dict[str, str] = {}  # Track transcript header lines
    transcript_gff: dict[str, list[str]] = {}
    gene_id = ""
    exons: list[str] = []

    for raw_line in lines:
        line = raw_line.rstrip("\n")
        fields = line.split("\t")

        # Skip malformed lines
        if len(fields) < 9:
            continue

        # Parse attributes column
        attributes = parse_attributes(fields[8])

        # Check if this is a transcript/mRNA/gene record
        if fields[2] in feature_types:
            # Save previous transcript's exons
            if gene_id in transcript:
                transcript_gff[gene_id] = exons

            # Start new transcript
            exons = []
            gene_id = attributes.get("ID", "")
            transcript[gene_id] = line

        # Check if this is an exon for current transcript
        elif fields[2] == "exon" and gene_id in transcript:
            exons.append(line)

    # Save final transcript's exons
    if gene_id in transcript:
        transcript_gff[gene_id] = exons

    # Return based on return_headers flag
    if return_headers:
        return transcript, transcript_gff
    else:
        return transcript_gff
