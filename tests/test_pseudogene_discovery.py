from contextlib import contextmanager
import csv
import hashlib
import json
import shutil
import subprocess
from types import SimpleNamespace

import pytest

from oriongeno.merge import MergeInputs, MergeOutputs, MergePolicy, MergeRequest, merge_annotation_files
from oriongeno.pseudogene_dna import validate_dna_bam
from oriongeno.pseudogene_config import resolve_pseudogene_config
from oriongeno.pseudogene_discovery import cluster_seeds, run_discovery


def test_cached_legacy_label_is_rechecked_and_cds_restored(tmp_path):
    genome = tmp_path / "target.fa"
    genome.write_text(">chr\nATGAAATAA\n")
    models = tmp_path / "models.gff"
    original = (
        "chr\tEvidence\tgene\t1\t9\t.\t+\t.\tID=g\n"
        "chr\tEvidence\tmRNA\t1\t9\t.\t+\t.\tID=t;Parent=g\n"
        "chr\tEvidence\tCDS\t1\t9\t.\t+\t0\tParent=t\n"
    )
    models.write_text(original)
    old = tmp_path / "old.gff"
    old.write_text("".join(line + ";geneID=g;gene_biotype=processed_pseudogene;pseudo=true\n"
                           for line in original.splitlines()[:2]))
    candidates = tmp_path / "candidates.tsv"
    candidates.write_text("candidate_gene_id\tcandidate_transcript_id\ng\tt\n")
    audit = tmp_path / "audit.tsv"
    audit.write_text("candidate_gene_id\tcandidate_transcript_id\tcoding_retention_status\tlabel_decision\n"
                     "g\tt\tretain_coding\tprocessed_pseudogene\n")
    prefix = tmp_path / "catalog"
    args = dict(genome_path=genome, raw_paths=[], prefix=prefix, annotation=old,
                legacy_candidates=candidates, legacy_audit=audit)
    with pytest.raises(ValueError, match="requires pre-label models"):
        run_discovery(models=None, **args)
    merge_output = tmp_path / "merged.gff"
    with pytest.raises(ValueError, match="obsolete OrionGeno pseudogene labels"):
        merge_annotation_files(MergeRequest(
            MergeInputs(oriongeno_path=models, evidence_path=old),
            MergeOutputs(output_path=merge_output), MergePolicy(mode="Original"),
        ))
    assert not merge_output.exists()
    summary = run_discovery(models=models, **args)
    assert summary["legacy_labeled_feature_ids_rebuilt"] == 2
    assert prefix.with_suffix(".gff3").read_text() == original
    assert _first_row(prefix.with_suffix(".candidates.tsv"))["label_decision"] == "retain_coding"


def _first_row(path):
    with path.open(newline="") as handle:
        return next(csv.DictReader(handle, delimiter="\t"))


@pytest.mark.parametrize("scenario,decision,reason", [
    ("no_bam", "review", "independent_DNA_evidence_unavailable"),
    ("confirmed", "supported_pseudogene", "validated_disabling_event_with_independent_DNA_support"),
    ("contradictory_reads", "review", "insufficient_independent_DNA_support"),
    ("no_templates", "review", "no_informative_independent_DNA_templates"),
    ("missing_contig", "review", "independent_DNA_contig_missing"),
    ("external_cds", "review", "external_coding_CDS_overlap"),
    ("intact_projection", "review", "competing_intact_raw_projection"),
])
def test_genomic_event_admission(tmp_path, monkeypatch, scenario, decision, reason):
    sequence = "A" * 40 + "TAA" + "A" * 117
    genome = tmp_path / "target.fa"
    genome.write_text(f">chr\n{sequence}\n")
    raw = tmp_path / "protein.paf"
    raw.write_text("".join(f"p{i}\t30\t0\t30\t+\tchr\t160\t10\t100\t30\t30\t60\t"
                           "cg:Z:30M\tAS:i:30\tst:i:1\n" for i in (1, 2)))
    if scenario == "intact_projection":
        with raw.open("a") as handle:
            handle.write("p3\t10\t0\t10\t+\tchr\t160\t39\t69\t10\t10\t60\t"
                         "cg:Z:10M\tAS:i:10\tst:i:0\n")
    coding_paths = []
    if scenario == "external_cds":
        gff = tmp_path / "trusted.gff3"
        gff.write_text("chr\tcurated\tCDS\t35\t55\t.\t+\t0\tParent=missing_local_model\n")
        coding_paths.append(gff)
    bam = None
    if scenario != "no_bam":
        bam = tmp_path / "reads.bam"
        bam.touch()
        bam.with_suffix(".bam.csi").touch()
        bases = sequence[30:60]
        reads = [f"template{i}\t0\tchr\t31\t60\t30M\t*\t0\t0\t{bases}\t{'I' * 30}\n"
                 for i in range(5)]
        reads.append(reads[0])
        if scenario in {"no_templates", "missing_contig"}:
            reads = []
        if scenario == "contradictory_reads":
            insertion = bases[:11] + "C" + bases[11:]
            reads.append(f"alt\t0\tchr\t31\t60\t11M1I19M\t*\t0\t0\t{insertion}\t{'I' * 31}\n")

        @contextmanager
        def samtools(command, **_):
            assert command[-2:] == [str(bam), str(bam) + ".csi"]
            yield SimpleNamespace(stdout=["@SQ\tSN:chr\tLN:160\n", *reads], returncode=0)

        bam_contigs = {"other"} if scenario == "missing_contig" else {"chr"}
        monkeypatch.setattr("oriongeno.pseudogene_discovery.validate_dna_bam",
                            lambda *_: (bam_contigs, {"sort_order": "coordinate"}))
        monkeypatch.setattr("oriongeno.pseudogene_dna.subprocess.Popen", samtools)
    prefix = tmp_path / "discovery"
    run_discovery(genome_path=genome, raw_paths=[raw], models=None, prefix=prefix,
                  dna_bam=bam, coding_paths=coding_paths, options={"minimum_aligned_aa": 1})
    row = _first_row(prefix.with_suffix(".raw.tsv"))
    assert row["label_decision"] == decision
    assert reason in row["label_decision_reason"]
    assert ("pseudogenic_transcript" in prefix.with_suffix(".gff3").read_text()) == (
        decision == "supported_pseudogene"
    )
    manifest = json.loads(prefix.with_suffix(".manifest.json").read_text())
    assert manifest["reference_annotation_used"] == bool(coding_paths)
    assert manifest["reference_pseudogene_labels_used"] is False
    assert manifest["external_cds_protection_used"] == bool(coding_paths)
    assert manifest["external_cds_protection_sources"] == [str(path) for path in coding_paths]
    assert (manifest["dna_bam_validation"] is None) == (bam is None)
    if scenario in {"confirmed", "contradictory_reads"}:
        event, = json.loads(row["disabling_events"])
        assert event["dna_matching_templates"] == 5
        assert event["dna_informative_templates"] == 5 + (scenario == "contradictory_reads")
    if scenario == "confirmed":
        monkeypatch.undo()
        evidence = prefix.with_suffix(".gff3")
        prediction = tmp_path / "prediction.gff"
        prediction.write_text("##gff-version 3\n")
        merged = tmp_path / "merged.gff"
        merge_annotation_files(MergeRequest(
            MergeInputs(oriongeno_path=prediction, evidence_path=evidence),
            MergeOutputs(output_path=merged), MergePolicy(mode="Original"),
        ))
        assert "pseudogenic_transcript" in merged.read_text()


@pytest.mark.skipif(shutil.which("samtools") is None, reason="requires samtools")
def test_dna_bam_preflight(tmp_path):
    genome = {"chr": "acgt" * 40, "other": "A" * 20}
    md5 = hashlib.md5(genome["chr"].upper().encode()).hexdigest()
    sam, bam, index = [tmp_path / name for name in ("reads.sam", "reads.bam", "custom.bai")]

    def write_bam(*, name="chr", length=160, digest=md5, sort_order="coordinate", program=""):
        sam.write_text(f"@HD\tVN:1.6\tSO:{sort_order}\n@SQ\tSN:{name}\tLN:{length}\tM5:{digest}\n"
                       "@SQ\tSN:extra\tLN:50\n" + program)
        subprocess.run(["samtools", "view", "-b", "-o", bam, sam], check=True)
        subprocess.run(["samtools", "index", "-o", index, bam], check=True)

    write_bam()
    assert validate_dna_bam(bam, index, genome) == ({"chr"}, {
        "sort_order": "coordinate",
        "matched_reference_count": 1,
        "md5_verified_reference_count": 1,
        "bam_only_reference_count": 1,
        "fasta_only_reference_count": 1,
    })
    index.write_text("not an index")
    with pytest.raises(ValueError, match="DNA BAM validation failed"):
        validate_dna_bam(bam, index, genome)
    with pytest.raises(ValueError, match="BAI/CSI"):
        validate_dna_bam(bam, tmp_path / "missing.bai", genome)
    for args, reason in [
        ({"name": "wrong"}, "share no reference sequence"),
        ({"length": 159}, "contig length"),
        ({"digest": "0" * 32}, "contig MD5"),
        ({"sort_order": "unsorted"}, "coordinate-sorted"),
        ({"program": "@PG\tID:hisat2\tPN:hisat2\n"}, "RNA alignment"),
        ({"program": "@PG\tID:minimap2\tPN:minimap2\tCL:minimap2 -ax splice:hq genome reads\n"}, "RNA alignment"),
    ]:
        write_bam(**args)
        with pytest.raises(ValueError, match=reason):
            run_discovery(genome_path=_write_fasta(tmp_path, genome), raw_paths=[], models=None,
                          prefix=tmp_path / "preflight", dna_bam=_with_standard_index(bam, index))


def _write_fasta(tmp_path, genome):
    fasta = tmp_path / "target.fa"
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in genome.items()))
    return fasta


def _with_standard_index(bam, index):
    shutil.copyfile(index, str(bam) + ".bai")
    return bam


def test_mitochondrial_code_is_contig_specific(tmp_path):
    genome = _write_fasta(tmp_path, {"chr": "AAATGAAAA", "chrM": "AAATGAAAA",
                                    "custom": "AAAAGAAAA", "org assembly mitochondrial DNA": "AAATGAAAA"})
    raw = tmp_path / "protein.paf"
    raw.write_text("".join(
        f"p\t3\t0\t3\t+\t{seqid}\t9\t0\t9\t3\t3\t60\t"
        f"cg:Z:3M\tAS:i:3\tst:i:{stop}\n"
        for seqid, stop in (("chr", 1), ("chrM", 1), ("custom", 0), ("org", 1))
    ))
    mito = tmp_path / "mito.txt"
    mito.write_text("custom\n")
    prefix = tmp_path / "discovery"
    args = dict(genome_path=genome, raw_paths=[raw], models=None, prefix=prefix, mito_contigs=mito)
    summary = run_discovery(**args, options={"minimum_aligned_aa": 1})
    assert summary["excluded_contigs"] == ["chrM", "custom", "org"]
    assert _first_row(prefix.with_suffix(".raw.tsv"))["seqid"] == "chr"
    summary = run_discovery(**args, options={"minimum_aligned_aa": 1, "genetic_codes": {"chrM": 2, "custom": 2}})
    assert summary["excluded_contigs"] == ["org"]
    assert summary["genetic_codes"] == {"chrM": 2, "custom": 2}
    with prefix.with_suffix(".raw.tsv").open() as handle:
        rows = {row["seqid"]: row for row in csv.DictReader(handle, delimiter="\t")}
    assert rows.keys() == {"chr", "custom"}
    event, = json.loads(rows["custom"]["disabling_events"])
    assert event["kind"] == "in_frame_stop"
    assert event["genomic_positions"] == [4, 5, 6]



def test_equal_overlap_prefers_the_earlier_representative_across_contig_exclusions():
    options = resolve_pseudogene_config({"cluster_overlap": 0.65})

    def hit(name, seqid, score, start, end):
        return {"alignment_id": name, "protein_id": name, "seqid": seqid, "strand": "+",
                "alignment_score": score, "start": start, "end": end, "blocks": [(start, end)]}

    first = hit("first", "nuclear", 100, 100, 199)
    second = hit("second", "nuclear", 90, 140, 239)
    tied = hit("tied", "nuclear", 80, 110, 229)
    unrelated = [hit(f"mt{i}", "chrM", 110 - i, i * 100 + 1, i * 100 + 40) for i in range(7)]
    for other_contigs in ([], unrelated):
        groups = cluster_seeds([first, second, tied, *other_contigs], options)
        assert [group for group in groups if group[0]["seqid"] == "nuclear"] == [[first, tied], [second]]
