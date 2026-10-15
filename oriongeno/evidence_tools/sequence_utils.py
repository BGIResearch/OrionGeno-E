"""Shared sequence utility functions for evidence_tools.

These functions were previously duplicated across 9+ files:
- get_splice_sites.py
- orf_predictor.py
- compute_junction_scores_bed.py
- filter_unused_proteins.py
- score_transcripts_with_hmms.py
- prediction_splice_qc.py
- check_cds.py
- combine_gene_protein_gff.py
- fix_palign_splice_sites.py

Consolidating them here eliminates ~200+ lines of duplicate code.
"""

from __future__ import annotations


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA/RNA sequence.

    Args:
        seq: DNA or RNA sequence (supports both upper and lowercase, and N for unknown)

    Returns:
        Reverse complement of the sequence

    Examples:
        >>> reverse_complement("ATGC")
        'GCAT'
        >>> reverse_complement("atgc")
        'gcat'
        >>> reverse_complement("ATNGC")
        'GCNAT'
    """
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def compat_substr(seq: str, start: int, length: int | None = None) -> str:
    """Extract substring with negative index support and boundary safety.

    This function provides PHP-like substr() behavior with optional length:
    - Supports negative start indices (count from end)
    - Clamps negative start that goes before beginning to 0
    - Returns empty string if start is beyond sequence length
    - Handles length exceeding remaining sequence gracefully
    - If length is None, returns from start to end of sequence

    Args:
        seq: Source sequence
        start: Starting position (negative counts from end)
        length: Number of characters to extract, or None for "to end"

    Returns:
        Extracted substring, or empty string if out of bounds

    Examples:
        >>> compat_substr("ATGCGATCG", 0, 3)
        'ATG'
        >>> compat_substr("ATGCGATCG", -3, 3)
        'TCG'
        >>> compat_substr("ATGCGATCG", -6, 3)
        'CGA'
        >>> compat_substr("ATGCGATCG", 3)
        'CGATCG'
        >>> compat_substr("ABCDEFG", 2)
        'CDEFG'
        >>> compat_substr("ATGC", 10, 5)
        ''
    """
    if start < 0:
        start = len(seq) + start
    if start < 0:
        start = 0
    if start >= len(seq):
        return ""
    if length is None:
        return seq[start:]
    if length <= 0:
        return ""
    return seq[start : start + length]
