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
    # File-backed callers can slice chromosomes after the input context closes.
    from ..indexed_fasta import IndexedFasta
    import os

    path = getattr(lines, "name", None)
    try:
        at_start = lines.tell() == 0
    except (AttributeError, OSError):
        at_start = False
    if at_start and isinstance(path, (str, os.PathLike)) and os.path.isfile(path):
        return IndexedFasta(path)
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
        - Collects 'exon' features by Parent, regardless of record order
        - Skips lines with fewer than 9 columns
        - Unparented legacy exon rows belong to the preceding header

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
    transcript: dict[str, str] = {}
    transcript_gff: dict[str, list[str]] = {}
    gene_id = ""

    for raw_line in lines:
        line = raw_line.rstrip("\n")
        fields = line.split("\t")

        if len(fields) < 9:
            continue
        attributes = parse_attributes(fields[8])
        if fields[2] in feature_types:
            gene_id = attributes.get("ID", "")
            transcript[gene_id] = line
        elif fields[2] == "exon":
            for parent in attributes.get("Parent", gene_id).split(","):
                if parent.strip():
                    transcript_gff.setdefault(parent.strip(), []).append(line)
    transcript_gff = {
        tid: sorted(transcript_gff.get(tid, []),
                    key=lambda line: tuple(int(value) for value in line.split("\t")[3:5]))
        for tid in transcript
    }
    if return_headers:
        return transcript, transcript_gff
    else:
        return transcript_gff
