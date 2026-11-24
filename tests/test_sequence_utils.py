"""Tests for sequence utility functions.

These functions were previously duplicated across 9+ files in evidence_tools/.
Now they are consolidated in sequence_utils.py.
"""

import pytest


class TestReverseComplement:
    """Test reverse_complement function from shared sequence_utils module."""

    def test_simple_sequence(self):
        """Test basic DNA sequence."""
        from oriongeno.evidence_tools.sequence_utils import reverse_complement
        assert reverse_complement("ATGC") == "GCAT"
        assert reverse_complement("CGA") == "TCG"
        assert reverse_complement("GCT") == "AGC"

    def test_lowercase(self):
        """Test lowercase sequence."""
        from oriongeno.evidence_tools.sequence_utils import reverse_complement
        assert reverse_complement("atgc") == "gcat"

    def test_mixed_case(self):
        """Test mixed case sequence."""
        from oriongeno.evidence_tools.sequence_utils import reverse_complement
        assert reverse_complement("ATgc") == "gcAT"

    def test_with_n(self):
        """Test sequence with N (unknown base)."""
        from oriongeno.evidence_tools.sequence_utils import reverse_complement
        assert reverse_complement("ATNGC") == "GCNAT"

    def test_empty(self):
        """Test empty sequence."""
        from oriongeno.evidence_tools.sequence_utils import reverse_complement
        assert reverse_complement("") == ""

    def test_long_sequence(self):
        """Test longer sequence."""
        from oriongeno.evidence_tools.sequence_utils import reverse_complement
        assert reverse_complement("ATGCGATCGTACGTAGCT") == "AGCTACGTACGATCGCAT"

    def test_palindrome(self):
        """Test palindromic sequence (reads same forward and reverse-complement)."""
        from oriongeno.evidence_tools.sequence_utils import reverse_complement
        # GAATTC is palindromic
        assert reverse_complement("GAATTC") == "GAATTC"


class TestCompatSubstr:
    """Test compat_substr function from shared sequence_utils module."""

    def test_positive_start(self):
        """Test with positive start index."""
        from oriongeno.evidence_tools.sequence_utils import compat_substr
        assert compat_substr("ATGCGATCG", 0, 3) == "ATG"
        assert compat_substr("ATGCGATCG", 3, 3) == "CGA"
        assert compat_substr("ATGCGATCGTACGTAGCT", 3, 3) == "CGA"

    def test_negative_start(self):
        """Test with negative start index (from end)."""
        from oriongeno.evidence_tools.sequence_utils import compat_substr
        assert compat_substr("ATGCGATCG", -3, 3) == "TCG"
        assert compat_substr("ATGCGATCG", -6, 3) == "CGA"
        assert compat_substr("ATGCGATCGTACGTAGCT", -3, 3) == "GCT"

    def test_start_beyond_length(self):
        """Test when start is beyond sequence length."""
        from oriongeno.evidence_tools.sequence_utils import compat_substr
        assert compat_substr("ATGC", 10, 5) == ""

    def test_negative_start_beyond_length(self):
        """Test when negative start goes before beginning."""
        from oriongeno.evidence_tools.sequence_utils import compat_substr
        # -10 + 4 = -6, clamped to 0
        result = compat_substr("ATGC", -10, 2)
        assert result == "AT"

    def test_length_exceeds_remaining(self):
        """Test when length exceeds remaining sequence."""
        from oriongeno.evidence_tools.sequence_utils import compat_substr
        assert compat_substr("ATGCGA", 3, 10) == "CGA"

    def test_zero_length(self):
        """Test with zero length."""
        from oriongeno.evidence_tools.sequence_utils import compat_substr
        assert compat_substr("ATGC", 0, 0) == ""

    def test_empty_sequence(self):
        """Test with empty sequence."""
        from oriongeno.evidence_tools.sequence_utils import compat_substr
        assert compat_substr("", 0, 5) == ""


if __name__ == "__main__":
    pytest.main([__file__, "-v"])


class TestCompatSubstrOptionalLength:
    """Test compat_substr with optional length parameter (None = to end)."""

    def test_no_length_from_start(self):
        """Test extracting from start to end when length is None."""
        from oriongeno.evidence_tools.sequence_utils import compat_substr
        assert compat_substr("ABCDEFG", 2) == "CDEFG"
        assert compat_substr("ATGCGATCG", 3) == "CGATCG"
        assert compat_substr("NNNNNNNNNATGCGATCG", 9) == "ATGCGATCG"

    def test_no_length_from_middle(self):
        """Test extracting from middle to end."""
        from oriongeno.evidence_tools.sequence_utils import compat_substr
        assert compat_substr("ATGCGATCG", 5) == "ATCG"
        assert compat_substr("ABCDEFG", 0) == "ABCDEFG"

    def test_no_length_from_negative_start(self):
        """Test extracting from negative start to end."""
        from oriongeno.evidence_tools.sequence_utils import compat_substr
        assert compat_substr("ATGCGATCG", -3) == "TCG"
        assert compat_substr("ABCDEFG", -4) == "DEFG"

    def test_no_length_beyond_start(self):
        """Test when start is beyond sequence length with no length."""
        from oriongeno.evidence_tools.sequence_utils import compat_substr
        assert compat_substr("ATGC", 10) == ""

    def test_no_length_at_end(self):
        """Test extracting from last position to end."""
        from oriongeno.evidence_tools.sequence_utils import compat_substr
        assert compat_substr("ATGC", 3) == "C"
