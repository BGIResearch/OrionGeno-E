import csv
import json
import random
import shutil
import subprocess

import pytest

from oriongeno.evidence_tools.sequence_utils import reverse_complement
from oriongeno.protein_genome_audit import load_alignments, model_support, parse_paf
from oriongeno.pseudogene_evidence import main


def paf(seq, cigar, aa, strand="+", protein="p", offset=0, contig_length=None, score=100):
    return "\t".join(map(str, [protein, aa, 0, aa, strand, "chr", contig_length or len(seq),
        offset, offset + len(seq), aa * 3, aa * 3, 60, f"AS:i:{score}", f"cg:Z:{cigar}"]))


def cds(seq):
    return [["chr", "X", "CDS", "1", str(len(seq)), ".", "+", "0", "Parent=t"]]


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("op,n,aa", [("F", 1, 2), ("G", 2, 3)])
def test_frameshift_coordinates(strand, op, n, aa):
    seq = "ATG" + "C" * n + "CAA"
    genome = {"chr": seq if strand == "+" else reverse_complement(seq)}
    hit = parse_paf(paf(seq, f"1M{n}{op}1M", aa, strand), genome)
    assert hit["analysis_status"] == "complete"
    defect = hit["defects"][0]
    assert defect["kind"] == "frameshift_" + op
    assert defect["genomic_positions"] == (list(range(4, 4 + n)) if strand == "+" else list(range(len(seq) - 3, len(seq) - 3 - n, -1)))


@pytest.mark.parametrize("op,left", [("U", 1), ("V", 2)])
def test_split_stop_across_intron(op, left):
    seq = "ATG" + "TAA"[:left] + "NNNN" + "TAA"[left:] + "CAA"
    hit = parse_paf(paf(seq, f"1M7{op}1M", 3), {"chr": seq})
    assert hit["analysis_status"] == "complete"
    assert hit["sequence_quality"] == "unambiguous"
    assert hit["defects"][0]["kind"] == "in_frame_stop"
    assert hit["defects"][0]["genomic_positions"] == list(range(4, 4 + left)) + list(range(8 + left, 11))
    assert sum(b - a + 1 for a, b in hit["blocks"]) == 9


def test_regular_intron_and_inframe_indels_are_not_frameshifts():
    seq = "ATGNNNNCAACAA"
    hit = parse_paf(paf(seq, "1M4N1D1I1M", 3), {"chr": seq})
    assert hit["analysis_status"] == "complete"
    assert not hit["defects"]
    assert hit["sequence_quality"] == "unambiguous"


def test_invalid_cigar_and_genome_are_not_negative_evidence():
    assert parse_paf(paf("ATG", "2M", 1), {"chr": "ATG"})["analysis_status"] != "complete"
    assert parse_paf(paf("ATG", "1M", 1), {})["analysis_status"] == "genome_length_mismatch"


def test_coding_retention_and_ambiguous_locus(tmp_path):
    seq = "ATGTAACAATAA"
    genome = {"chr": seq + "CCC" + seq}
    path = tmp_path / "raw.gff"
    path.write_text("##PAF\t" + paf(seq, "4M", 4, contig_length=27) + "\n")
    hits = load_alignments(path, genome)
    result = model_support(cds(seq), hits, genome)
    assert result["coding_retention_status"] == "coding_candidate_requires_review"
    assert result["orthology_status"] == "not_assessed"
    with path.open("a") as handle:
        handle.write("##PAF\t" + paf(seq, "4M", 4, offset=15, contig_length=27) + "\n")
    hits = load_alignments(path, genome)
    assert not any(h["unique_among_reported_alignments"] for h in hits)
    assert model_support(cds(seq), hits, genome)["coding_retention_status"] == "pseudogene_candidate_requires_review"
    assert model_support(cds("ATGCAATAA"), [], {"chr": "ATGCAATAA"})["coding_retention_status"] == "retain_coding"


def test_cli_reports_alignments_without_blastp_candidates(tmp_path):
    seq = "ATGTAACAATAA"
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr\n" + seq + "\n")
    gff = tmp_path / "models.gff"
    gff.write_text("\t".join(cds(seq)[0]) + "\n")
    raw = tmp_path / "raw.gff"
    raw.write_text("##PAF\t" + paf(seq, "4M", 4) + "\n")
    candidates = tmp_path / "candidates.tsv"
    candidates.write_text("candidate_transcript_id\n")
    report = tmp_path / "report.tsv"
    main(["--genome", str(genome), "--gff", str(gff), "--protein-alignments", str(raw),
          "--candidates", str(candidates), "--output", str(report)])
    with open(str(report) + ".alignments.tsv") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert json.loads(rows[0]["defects"])[0]["genomic_positions"] == [4, 5, 6]
    with open(str(report) + ".coding.tsv") as handle:
        assert len(list(csv.DictReader(handle, delimiter="\t"))) == 1


@pytest.mark.skipif(shutil.which("miniprot") is None, reason="miniprot not installed")
@pytest.mark.parametrize("defect", ["intact", "frameshift", "stop"])
def test_real_miniprot_cigar(tmp_path, defect):
    from Bio.Seq import Seq
    rng = random.Random(17)
    codons = ["GCT", "TGT", "GAT", "GAA", "TTT", "GGT", "CAT", "ATT", "AAA", "CTG",
              "ATG", "AAT", "CCT", "CAA", "CGT", "TCT", "ACT", "GTT", "TGG", "TAT"]
    original = "ATG" + "".join(rng.choice(codons) for _ in range(149))
    seq = original
    if defect == "frameshift":
        seq = seq[:150] + "A" + seq[150:]
    elif defect == "stop":
        seq = seq[:150] + "TAA" + seq[153:]
    seq += "TAA"
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr\n" + seq + "\n")
    protein = tmp_path / "protein.fa"
    protein.write_text(">p\n" + str(Seq(original).translate()) + "\n")
    run = subprocess.run(["miniprot", "-t", "1", "-k", "3", "-n", "2", "--gff", str(genome), str(protein)],
                         capture_output=True, text=True, check=True)
    raw = tmp_path / "raw.gff"
    raw.write_text(run.stdout)
    hits = load_alignments(raw, {"chr": seq})
    assert hits, run.stderr
    hit = max(hits, key=lambda h: h["alignment_score"])
    assert hit["analysis_status"] == "complete"
    if defect == "intact":
        assert not hit["defects"]
    elif defect == "stop":
        assert any(d["kind"] == "in_frame_stop" and d["genomic_positions"] == [151, 152, 153] for d in hit["defects"])
    else:
        assert any(d["kind"].startswith("frameshift_") and all(145 <= p <= 157 for p in d["genomic_positions"])
                   for d in hit["defects"])
