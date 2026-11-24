"""Small real-tool check; skipped unless the annotation executables are on PATH."""

import csv
import gzip
import hashlib
import json
import random
import shutil
import subprocess
import sys

import pytest


TOOLS = ("hisat2", "hisat2-build", "samtools", "stringtie", "minimap2")
pytestmark = pytest.mark.skipif(any(shutil.which(tool) is None for tool in TOOLS),
                                reason="requires HISAT2, samtools, StringTie and minimap2")


def reverse_complement(sequence):
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def read_table(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def fixture_inputs(folder):
    rng = random.Random(2703)
    sequence = list("".join(rng.choices("ACGT", k=16000)))
    annotation, transcripts = ["##gff-version 3\n"], {}
    for number in range(1, 5):
        start = 1000 + (number - 1) * 3000
        strand = "-" if number == 2 else "+"
        sequence[start + 300:start + 302] = "CT" if strand == "-" else "GT"
        sequence[start + 498:start + 500] = "AC" if strand == "-" else "AG"
        gid, tid = f"G{number}", f"T{number}"
        for feature, left, right, attributes in [
            ("gene", start + 1, start + 800, f"ID={gid}"),
            ("mRNA", start + 1, start + 800, f"ID={tid};Parent={gid}"),
            ("exon", start + 1, start + 300, f"Parent={tid}"),
            ("exon", start + 501, start + 800, f"Parent={tid}"),
        ]:
            annotation.append(f"chr1\ttest\t{feature}\t{left}\t{right}\t.\t{strand}\t.\t{attributes}\n")
        transcript = "".join(sequence[start:start + 300] + sequence[start + 500:start + 800])
        transcripts[gid] = reverse_complement(transcript) if strand == "-" else transcript
    annotation.append("chr1\ttest\tgene\t14001\t14500\t.\t+\t.\tID=G5\n")
    genome, gff, sheet = folder / "genome.fa", folder / "genes.gff3", folder / "samples.tsv"
    genome.write_text(">chr1\n" + "".join(sequence) + "\n")
    gff.write_text("".join(annotation))
    rows = ["sample_path\ttissue\n"]
    for library, counts in [("brain_1", [400, 0, 100]), ("brain_2", [350, 0, 100]),
                            ("liver_1", [5, 400, 100]), ("heart_1", [0, 0, 500])]:
        r1, r2 = folder / f"{library}_R1.fastq.gz", folder / f"{library}_R2.fastq.gz"
        with gzip.open(r1, "wt") as left, gzip.open(r2, "wt") as right:
            for gene, count in zip(["G1", "G2", "G3"], counts):
                for number in range(count):
                    start = rng.randrange(351)
                    fragment = transcripts[gene][start:start + 250]
                    name = f"{library}_{gene}_{number}"
                    left.write(f"@{name}/1\n{fragment[:100]}\n+\n{'I' * 100}\n")
                    right.write(f"@{name}/2\n{reverse_complement(fragment[-100:])}\n+\n{'I' * 100}\n")
        rows.extend(f"{path.name}\t{library.split('_')[0]}\n" for path in [r1, r2])
    sheet.write_text("".join(rows))
    return genome, gff, sheet, transcripts


def execute(genome, gff, sheet, output):
    command = [sys.executable, "-m", "oriongeno", "tissue-annotate", "--genome", str(genome),
               "--annotation", str(gff), "--samples", str(sheet), "--output-dir", str(output), "--threads", "2"]
    result = subprocess.run(command, capture_output=True, text=True, timeout=180)
    assert result.returncode == 0, result.stderr
    return json.loads(result.stdout)


def test_real_short_long_and_consensus_workflow(tmp_path):
    genome, gff, sheet, transcripts = fixture_inputs(tmp_path)
    original = hashlib.sha256(gff.read_bytes()).hexdigest()
    short_output = tmp_path / "short_results"
    assert execute(genome, gff, sheet, short_output)["libraries"] == 4
    summaries = {row["gene_id"]: row for row in read_table(short_output / "gene_tissue_summary.tsv")}
    assert summaries["G1"]["enriched_tissue"] == "brain"
    assert float(summaries["G1"]["fold_vs_second"]) > 4
    assert 0 < float(summaries["G1"]["tau"]) <= 1
    assert summaries["G4"]["specificity_class"] == "not_detected"
    assert summaries["G5"]["specificity_class"] == "not_evaluable"
    tissues = read_table(short_output / "gene_tissue_expression.tsv")
    brain = next(row for row in tissues if row["gene_id"] == "G1" and row["tissue"] == "brain")
    heart = next(row for row in tissues if row["gene_id"] == "G1" and row["tissue"] == "heart")
    assert brain["n_libraries"] == "2" and brain["expression_label"] == "enriched"
    assert heart["mean_TPM"] == "0" and heart["expression_label"] == "not_detected"
    timestamps = {path: path.stat().st_mtime_ns for path in (short_output / "work").glob("*.sorted.bam")}
    execute(genome, gff, sheet, short_output)
    assert all(path.stat().st_mtime_ns == stamp for path, stamp in timestamps.items())

    long_reads, consensus = tmp_path / "raw_long.fastq", tmp_path / "polished.fasta"
    with long_reads.open("w") as handle:
        for gid in ["G1", "G2", "G3"]:
            for number in range(20):
                sequence = transcripts[gid] if number % 2 else reverse_complement(transcripts[gid])
                handle.write(f"@{gid}_{number}\n{sequence}\n+\n{'I' * len(sequence)}\n")
    consensus.write_text(">polished_G1\n" + transcripts["G1"] + "\n")
    mixed = tmp_path / "mixed.tsv"
    with mixed.open("w") as handle:
        handle.write("sample_path\ttissue\tdata_type\tlibrary_id\n")
        for row in read_table(short_output / "samples.resolved.tsv"):
            bam = short_output / "work" / (row["library_id"] + ".sorted.bam")
            handle.write(f"{bam}\t{row['tissue']}\tshort\t{row['library_id']}\n")
        handle.write(f"{long_reads}\tbrain\tlong\tlong_brain\n{consensus}\tbrain\tisoform\tisoform_brain\n")
    mixed_output = tmp_path / "mixed_results"
    assert execute(genome, gff, mixed, mixed_output)["libraries"] == 6
    sample_rows = read_table(mixed_output / "gene_sample_expression.tsv")
    assert len(sample_rows) == 25 and {row["assay"] for row in sample_rows} == {"short_read", "long_read"}
    assert all(row["library_id"] != "isoform_brain" for row in sample_rows)
    long_summaries = [row for row in read_table(mixed_output / "gene_tissue_summary.tsv") if row["assay"] == "long_read"]
    assert all(row["tau"] == "NA" for row in long_summaries)
    support = read_table(mixed_output / "gene_long_read_support.tsv")
    for gid in ["G1", "G2", "G3"]:
        row = next(row for row in support if row["library_id"] == "long_brain" and row["gene_id"] == gid)
        assert row["exact_intron_chain_records"] == "20"
    row = next(row for row in support if row["library_id"] == "isoform_brain" and row["gene_id"] == "G1")
    assert row["exact_intron_chain_records"] == "1"
    assert hashlib.sha256(gff.read_bytes()).hexdigest() == original
    manifest = json.loads((mixed_output / "tissue_annotation.manifest.json").read_text())
    for filename, expected in manifest["outputs"].items():
        assert hashlib.sha256((mixed_output / filename).read_bytes()).hexdigest() == expected

    header = subprocess.run(["samtools", "view", "-H", str(next(iter(timestamps)))],
                            capture_output=True, text=True, check=True).stdout
    empty_bam = tmp_path / "empty.bam"
    subprocess.run(["samtools", "view", "-b", "-o", str(empty_bam), "-"],
                   input=header, text=True, check=True)
    empty_sheet = tmp_path / "empty.tsv"
    empty_sheet.write_text(f"sample_path\ttissue\n{empty_bam}\tbrain\n")
    failed_output = tmp_path / "empty_results"
    command = [sys.executable, "-m", "oriongeno", "tissue-annotate", "--genome", str(genome),
               "--annotation", str(gff), "--samples", str(empty_sheet), "--output-dir", str(failed_output)]
    result = subprocess.run(command, capture_output=True, text=True, timeout=60)
    assert result.returncode != 0 and "No quantifiable reference expression" in result.stderr
    assert not (failed_output / "tissue_annotation.manifest.json").exists()
