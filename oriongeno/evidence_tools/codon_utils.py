"""Shared codon validation functions for evidence_tools.

These functions were previously duplicated across multiple files:
- combine_gene_protein_gff.py
- filter_unused_proteins.py
- And others that validate start/stop codons

Consolidating them here provides a single source of truth for genetic code logic.
"""

from __future__ import annotations


def valid_start(codon: str) -> bool:
    """Check if a codon is a valid start codon (ATG).

    Args:
        codon: Three-letter codon sequence (case-insensitive)

    Returns:
        True if codon is ATG (case-insensitive), False otherwise

    Examples:
        >>> valid_start("ATG")
        True
        >>> valid_start("atg")
        True
        >>> valid_start("AAA")
        False
        >>> valid_start("AT")
        False
    """
    return len(codon) == 3 and codon.upper() == "ATG"


def valid_stop(codon: str, code_type: int) -> bool:
    """Check if a codon is a valid stop codon.

    Args:
        codon: Three-letter codon sequence (case-insensitive)
        code_type: Genetic code type (0 = standard, 1 = vertebrate mitochondrial)

    Returns:
        True if codon is a stop codon for the given genetic code, False otherwise.
        Returns False for unknown code_type values (preserves original behavior).

    Notes:
        Standard genetic code (0): TAA, TAG, TGA
        Vertebrate mitochondrial (1): TAA, TAG, AGA, AGG
        Unknown code_type: returns False (not supported)

    Examples:
        >>> valid_stop("TAA", 0)
        True
        >>> valid_stop("TAG", 0)
        True
        >>> valid_stop("TGA", 0)
        True
        >>> valid_stop("ATG", 0)
        False
        >>> valid_stop("AGA", 1)
        True
        >>> valid_stop("TGA", 1)
        False
        >>> valid_stop("TAA", 99)
        False
    """
    codon = codon.upper()
    if code_type == 0:
        # Standard genetic code
        return len(codon) == 3 and codon in {"TAG", "TAA", "TGA"}
    elif code_type == 1:
        # Vertebrate mitochondrial genetic code
        return len(codon) == 3 and codon in {"TAA", "TAG", "AGA", "AGG"}
    else:
        # Unknown code type - return False (original behavior from check_cds.py)
        return False
