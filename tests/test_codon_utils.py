"""Tests for codon validation functions.

These functions were previously duplicated across multiple files in evidence_tools/.
Now they are consolidated in codon_utils.py - test the shared module directly.
"""

import pytest


class TestValidStart:
    """Test valid_start function from shared codon_utils module."""

    def test_valid_start_uppercase(self):
        """Test valid start codon in uppercase."""
        from oriongeno.evidence_tools.codon_utils import valid_start
        assert valid_start("ATG") is True

    def test_valid_start_lowercase(self):
        """Test valid start codon in lowercase."""
        from oriongeno.evidence_tools.codon_utils import valid_start
        assert valid_start("atg") is True

    def test_valid_start_mixed_case(self):
        """Test valid start codon in mixed case."""
        from oriongeno.evidence_tools.codon_utils import valid_start
        assert valid_start("AtG") is True
        assert valid_start("aTg") is True

    def test_invalid_start_codons(self):
        """Test invalid start codons."""
        from oriongeno.evidence_tools.codon_utils import valid_start
        assert valid_start("AAA") is False
        assert valid_start("GGG") is False
        assert valid_start("TAA") is False
        assert valid_start("TGA") is False

    def test_wrong_length(self):
        """Test codons with wrong length."""
        from oriongeno.evidence_tools.codon_utils import valid_start
        assert valid_start("AT") is False
        assert valid_start("ATGG") is False
        assert valid_start("") is False
        assert valid_start("A") is False

    def test_with_n(self):
        """Test codons containing N."""
        from oriongeno.evidence_tools.codon_utils import valid_start
        assert valid_start("ATN") is False
        assert valid_start("NTG") is False


class TestValidStop:
    """Test valid_stop function from shared codon_utils module."""

    def test_valid_stop_taa_standard_code(self):
        """Test TAA stop codon with standard genetic code."""
        from oriongeno.evidence_tools.codon_utils import valid_stop
        assert valid_stop("TAA", 0) is True
        assert valid_stop("taa", 0) is True
        assert valid_stop("TaA", 0) is True

    def test_valid_stop_tag_standard_code(self):
        """Test TAG stop codon with standard genetic code."""
        from oriongeno.evidence_tools.codon_utils import valid_stop
        assert valid_stop("TAG", 0) is True
        assert valid_stop("tag", 0) is True
        assert valid_stop("TaG", 0) is True

    def test_valid_stop_tga_standard_code(self):
        """Test TGA stop codon with standard genetic code."""
        from oriongeno.evidence_tools.codon_utils import valid_stop
        assert valid_stop("TGA", 0) is True
        assert valid_stop("tga", 0) is True
        assert valid_stop("TgA", 0) is True

    def test_invalid_stop_codons_standard_code(self):
        """Test invalid stop codons with standard genetic code."""
        from oriongeno.evidence_tools.codon_utils import valid_stop
        assert valid_stop("ATG", 0) is False
        assert valid_stop("AAA", 0) is False
        assert valid_stop("GGG", 0) is False
        assert valid_stop("CCC", 0) is False

    def test_mitochondrial_code(self):
        """Test vertebrate mitochondrial genetic code (code_type=1)."""
        from oriongeno.evidence_tools.codon_utils import valid_stop
        # Mitochondrial stops: TAA, TAG, AGA, AGG
        assert valid_stop("TAA", 1) is True
        assert valid_stop("TAG", 1) is True
        assert valid_stop("AGA", 1) is True
        assert valid_stop("AGG", 1) is True
        # TGA is NOT a stop in vertebrate mitochondrial code
        assert valid_stop("TGA", 1) is False

    def test_unknown_code_type_returns_false(self):
        """Test that unknown code_type returns False (original behavior)."""
        from oriongeno.evidence_tools.codon_utils import valid_stop
        # Unknown code types should return False, not fallback to standard
        assert valid_stop("TAA", 99) is False
        assert valid_stop("TAG", 2) is False
        assert valid_stop("TGA", -1) is False
        assert valid_stop("AGA", 100) is False

    def test_wrong_length(self):
        """Test codons with wrong length."""
        from oriongeno.evidence_tools.codon_utils import valid_stop
        assert valid_stop("TA", 0) is False
        assert valid_stop("TAAA", 0) is False
        assert valid_stop("", 0) is False

    def test_with_n(self):
        """Test stop codons containing N."""
        from oriongeno.evidence_tools.codon_utils import valid_stop
        assert valid_stop("TAN", 0) is False
        assert valid_stop("NGA", 0) is False


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
