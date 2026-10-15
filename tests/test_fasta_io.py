"""Tests for FASTA/GFF I/O functions.

These functions were previously duplicated across 8+ files for genome loading
and 5+ files for transcript loading.
"""

import gzip

import pytest


class TestLoadGenome:
    """Test load_genome function from fasta_io module."""

    def test_simple_genome(self):
        """Test loading a simple genome with one scaffold."""
        from oriongeno.evidence_tools.fasta_io import load_genome

        lines = [
            ">chr1",
            "ATGCGATCG",
        ]
        genome = load_genome(lines)

        assert "chr1" in genome
        assert genome["chr1"] == "ATGCGATCG"

    def test_multi_line_sequence(self):
        """Test genome with sequence split across multiple lines."""
        from oriongeno.evidence_tools.fasta_io import load_genome

        lines = [
            ">chr1",
            "ATGC",
            "GATC",
            "GGCC",
        ]
        genome = load_genome(lines)

        assert genome["chr1"] == "ATGCGATCGGCC"

    def test_multiple_scaffolds(self):
        """Test genome with multiple scaffolds."""
        from oriongeno.evidence_tools.fasta_io import load_genome

        lines = [
            ">chr1",
            "ATGC",
            ">chr2",
            "GGCC",
            ">chr3",
            "TTAA",
        ]
        genome = load_genome(lines)

        assert len(genome) == 3
        assert genome["chr1"] == "ATGC"
        assert genome["chr2"] == "GGCC"
        assert genome["chr3"] == "TTAA"

    def test_scaffold_name_extraction(self):
        """Test that only first word of header is used as scaffold name."""
        from oriongeno.evidence_tools.fasta_io import load_genome

        lines = [
            ">chr1 length=100 description=test",
            "ATGC",
        ]
        genome = load_genome(lines)

        assert "chr1" in genome
        assert "chr1 length=100 description=test" not in genome

    def test_case_preservation(self):
        """Test that sequence case is preserved."""
        from oriongeno.evidence_tools.fasta_io import load_genome

        lines = [
            ">chr1",
            "ATGCatgc",
        ]
        genome = load_genome(lines)

        assert genome["chr1"] == "ATGCatgc"

    def test_empty_lines_ignored(self):
        """Test that empty sequence lines are handled."""
        from oriongeno.evidence_tools.fasta_io import load_genome

        lines = [
            ">chr1",
            "ATGC",
            "",
            "GGCC",
        ]
        genome = load_genome(lines)

        assert genome["chr1"] == "ATGCGGCC"

    def test_no_sequences(self):
        """Test empty genome file."""
        from oriongeno.evidence_tools.fasta_io import load_genome

        lines = []
        genome = load_genome(lines)

        assert len(genome) == 0


class TestLoadTranscriptsGFF:
    """Test load_transcripts_gff function from fasta_io module."""

    def test_simple_transcript(self):
        """Test loading a transcript with one exon."""
        from oriongeno.evidence_tools.fasta_io import load_transcripts_gff

        lines = [
            "chr1\t.\ttranscript\t100\t200\t.\t+\t.\tID=tx1",
            "chr1\t.\texon\t100\t200\t.\t+\t.\tID=tx1.exon1",
        ]
        transcripts = load_transcripts_gff(lines)

        assert "tx1" in transcripts
        assert len(transcripts["tx1"]) == 1

    def test_multiple_exons(self):
        """Test transcript with multiple exons."""
        from oriongeno.evidence_tools.fasta_io import load_transcripts_gff

        lines = [
            "chr1\t.\tmRNA\t100\t500\t.\t+\t.\tID=tx1",
            "chr1\t.\texon\t100\t200\t.\t+\t.\tID=tx1.exon1",
            "chr1\t.\texon\t300\t400\t.\t+\t.\tID=tx1.exon2",
            "chr1\t.\texon\t450\t500\t.\t+\t.\tID=tx1.exon3",
        ]
        transcripts = load_transcripts_gff(lines)

        assert "tx1" in transcripts
        assert len(transcripts["tx1"]) == 3

    def test_multiple_transcripts(self):
        """Test multiple transcripts."""
        from oriongeno.evidence_tools.fasta_io import load_transcripts_gff

        lines = [
            "chr1\t.\ttranscript\t100\t200\t.\t+\t.\tID=tx1",
            "chr1\t.\texon\t100\t200\t.\t+\t.\tID=tx1.exon1",
            "chr1\t.\tmRNA\t300\t400\t.\t+\t.\tID=tx2",
            "chr1\t.\texon\t300\t400\t.\t+\t.\tID=tx2.exon1",
        ]
        transcripts = load_transcripts_gff(lines)

        assert len(transcripts) == 2
        assert "tx1" in transcripts
        assert "tx2" in transcripts

    def test_transcript_and_mrna(self):
        """Test that both 'transcript' and 'mRNA' feature types work."""
        from oriongeno.evidence_tools.fasta_io import load_transcripts_gff

        lines = [
            "chr1\t.\ttranscript\t100\t200\t.\t+\t.\tID=tx1",
            "chr1\t.\texon\t100\t200\t.\t+\t.\tID=tx1.exon1",
            "chr1\t.\tmRNA\t300\t400\t.\t+\t.\tID=tx2",
            "chr1\t.\texon\t300\t400\t.\t+\t.\tID=tx2.exon1",
        ]
        transcripts = load_transcripts_gff(lines)

        assert len(transcripts) == 2

    def test_skip_malformed_lines(self):
        """Test that lines with fewer than 9 columns are skipped."""
        from oriongeno.evidence_tools.fasta_io import load_transcripts_gff

        lines = [
            "chr1\t.\ttranscript",  # Only 3 columns
            "chr1\t.\ttranscript\t100\t200\t.\t+\t.\tID=tx1",
            "chr1\t.\texon\t100\t200\t.\t+\t.\tID=tx1.exon1",
        ]
        transcripts = load_transcripts_gff(lines)

        assert "tx1" in transcripts
        assert len(transcripts["tx1"]) == 1

    def test_orphan_exon_ignored(self):
        """Test that exons without a parent transcript are ignored."""
        from oriongeno.evidence_tools.fasta_io import load_transcripts_gff

        lines = [
            "chr1\t.\texon\t100\t200\t.\t+\t.\tID=orphan.exon1",
            "chr1\t.\ttranscript\t300\t400\t.\t+\t.\tID=tx1",
            "chr1\t.\texon\t300\t400\t.\t+\t.\tID=tx1.exon1",
        ]
        transcripts = load_transcripts_gff(lines)

        assert "tx1" in transcripts
        assert len(transcripts["tx1"]) == 1
        assert "orphan" not in transcripts

    def test_empty_file(self):
        """Test empty GFF file."""
        from oriongeno.evidence_tools.fasta_io import load_transcripts_gff

        lines = []
        transcripts = load_transcripts_gff(lines)

        assert len(transcripts) == 0


if __name__ == "__main__":
    pytest.main([__file__, "-v"])


class TestLoadTranscriptsGFFReturnHeaders:
    """Test load_transcripts_gff with return_headers=True."""

    def test_return_headers_simple(self):
        """Test returning both headers and exons."""
        from oriongeno.evidence_tools.fasta_io import load_transcripts_gff

        lines = [
            "chr1\t.\ttranscript\t100\t200\t.\t+\t.\tID=tx1",
            "chr1\t.\texon\t100\t200\t.\t+\t.\tID=tx1.exon1",
        ]
        headers, exons = load_transcripts_gff(lines, return_headers=True)

        assert "tx1" in headers
        assert "tx1" in exons
        assert len(exons["tx1"]) == 1
        assert headers["tx1"].startswith("chr1")

    def test_return_headers_multiple(self):
        """Test return_headers with multiple transcripts."""
        from oriongeno.evidence_tools.fasta_io import load_transcripts_gff

        lines = [
            "chr1\t.\tmRNA\t100\t200\t.\t+\t.\tID=tx1",
            "chr1\t.\texon\t100\t200\t.\t+\t.\tID=tx1.exon1",
            "chr1\t.\ttranscript\t300\t400\t.\t+\t.\tID=tx2",
            "chr1\t.\texon\t300\t400\t.\t+\t.\tID=tx2.exon1",
        ]
        headers, exons = load_transcripts_gff(lines, return_headers=True)

        assert len(headers) == 2
        assert len(exons) == 2
        assert "tx1" in headers and "tx2" in headers

    def test_default_no_headers(self):
        """Test that default behavior returns only exons dict."""
        from oriongeno.evidence_tools.fasta_io import load_transcripts_gff

        lines = [
            "chr1\t.\ttranscript\t100\t200\t.\t+\t.\tID=tx1",
            "chr1\t.\texon\t100\t200\t.\t+\t.\tID=tx1.exon1",
        ]
        result = load_transcripts_gff(lines)

        # Should be a dict, not a tuple
        assert isinstance(result, dict)
        assert "tx1" in result


class TestLoadTranscriptsGFFFeatureTypes:
    """Test load_transcripts_gff with custom feature_types."""

    def test_gene_feature_type(self):
        """Test using 'gene' as feature type instead of 'transcript'."""
        from oriongeno.evidence_tools.fasta_io import load_transcripts_gff

        lines = [
            "chr1\t.\tgene\t100\t200\t.\t+\t.\tID=gene1",
            "chr1\t.\texon\t100\t200\t.\t+\t.\tID=gene1.exon1",
        ]
        transcripts = load_transcripts_gff(lines, feature_types=("gene",))

        assert "gene1" in transcripts
        assert len(transcripts["gene1"]) == 1

    def test_gene_with_return_headers(self):
        """Test gene feature type with return_headers."""
        from oriongeno.evidence_tools.fasta_io import load_transcripts_gff

        lines = [
            "chr1\t.\tgene\t100\t200\t.\t+\t.\tID=gene1",
            "chr1\t.\texon\t100\t150\t.\t+\t.\tID=gene1.exon1",
            "chr1\t.\texon\t160\t200\t.\t+\t.\tID=gene1.exon2",
        ]
        headers, exons = load_transcripts_gff(
            lines, return_headers=True, feature_types=("gene",)
        )

        assert "gene1" in headers
        assert "gene1" in exons
        assert len(exons["gene1"]) == 2

    def test_transcript_not_recognized_with_gene_type(self):
        """Test that 'transcript' is not recognized when feature_types=('gene',)."""
        from oriongeno.evidence_tools.fasta_io import load_transcripts_gff

        lines = [
            "chr1\t.\ttranscript\t100\t200\t.\t+\t.\tID=tx1",
            "chr1\t.\texon\t100\t200\t.\t+\t.\tID=tx1.exon1",
        ]
        transcripts = load_transcripts_gff(lines, feature_types=("gene",))

        # Should not recognize 'transcript' when looking for 'gene'
        assert len(transcripts) == 0

    def test_multiple_feature_types(self):
        """Test with multiple feature types."""
        from oriongeno.evidence_tools.fasta_io import load_transcripts_gff

        lines = [
            "chr1\t.\tgene\t100\t200\t.\t+\t.\tID=gene1",
            "chr1\t.\texon\t100\t200\t.\t+\t.\tID=gene1.exon1",
            "chr1\t.\tmRNA\t300\t400\t.\t+\t.\tID=tx1",
            "chr1\t.\texon\t300\t400\t.\t+\t.\tID=tx1.exon1",
        ]
        transcripts = load_transcripts_gff(lines, feature_types=("gene", "mRNA"))

        assert "gene1" in transcripts
        assert "tx1" in transcripts


class TestLoadTranscriptsGFFRealUsage:
    """Test actual usage patterns from score_transcripts_with_hmms and fix_palign_splice_sites."""

    def test_score_transcripts_with_hmms_pattern(self):
        """Test the usage pattern from score_transcripts_with_hmms.py:242."""
        from oriongeno.evidence_tools.fasta_io import load_transcripts_gff

        transcript_lines = [
            "chr1\t.\tmRNA\t100\t500\t.\t+\t.\tID=tx1",
            "chr1\t.\texon\t100\t200\t.\t+\t.\tID=tx1.exon1",
            "chr1\t.\texon\t300\t500\t.\t+\t.\tID=tx1.exon2",
        ]

        # This is the exact pattern used in the file
        _transcript, transcript_gff = load_transcripts_gff(
            transcript_lines, return_headers=True
        )

        assert "tx1" in _transcript
        assert "tx1" in transcript_gff
        assert len(transcript_gff["tx1"]) == 2

    def test_fix_palign_splice_sites_pattern(self):
        """Test the usage pattern from fix_palign_splice_sites.py:182."""
        from oriongeno.evidence_tools.fasta_io import load_transcripts_gff

        palign_gff_lines = [
            "chr1\t.\tgene\t100\t500\t.\t+\t.\tID=gene1",
            "chr1\t.\texon\t100\t200\t.\t+\t.\tID=gene1.exon1",
            "chr1\t.\texon\t300\t500\t.\t+\t.\tID=gene1.exon2",
        ]

        # This is the exact pattern used in the file (with gene feature type)
        transcript, transcript_gff = load_transcripts_gff(
            palign_gff_lines, return_headers=True, feature_types=("gene",)
        )

        assert "gene1" in transcript
        assert "gene1" in transcript_gff
        assert len(transcript_gff["gene1"]) == 2


class TestRealFunctionCalls:
    """Test actual function calls from real files to catch runtime errors."""

    def test_fix_palign_splice_sites_call(self):
        """Test the actual call from fix_palign_splice_sites.py:182.

        This catches runtime errors like NameError from missing quotes.
        """
        from oriongeno.evidence_tools.gff_annotation_tools import fix_palign_splice_site_lines

        # Minimal valid input
        palign_gff_lines = [
            "chr1\t.\tgene\t100\t500\t.\t+\t.\tID=gene1",
            "chr1\t.\texon\t100\t200\t.\t+\t.\tID=gene1.exon1",
            "chr1\t.\texon\t300\t500\t.\t+\t.\tID=gene1.exon2",
        ]
        genome_lines = [
            ">chr1",
            "ATGCGATCGATCGATCGATCG" * 50,  # Long enough sequence
        ]

        # This should not raise NameError or ValueError
        result = fix_palign_splice_site_lines(palign_gff_lines, genome_lines)

        # Basic sanity check
        assert isinstance(result, list)


def test_orf_reader_uses_shared_compressed_fasta_transport(tmp_path):
    from oriongeno.evidence_tools.orf_predictor import read_fasta

    path = tmp_path / "transcripts.fa.gz"
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(">tx1 a transcript\nATGC\n")

    assert read_fasta(path)[0].sequence == "ATGC"
