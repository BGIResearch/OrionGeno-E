from contextlib import contextmanager
import csv
import json
from types import SimpleNamespace

import pytest

from oriongeno.merge import MergeInputs, MergeOutputs, MergePolicy, MergeRequest, merge_annotation_files
from oriongeno.pseudogene_discovery import run_discovery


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
        if scenario == "contradictory_reads":
            insertion = bases[:11] + "C" + bases[11:]
            reads.append(f"alt\t0\tchr\t31\t60\t11M1I19M\t*\t0\t0\t{insertion}\t{'I' * 31}\n")

        @contextmanager
        def samtools(command, **_):
            assert command[-2:] == [str(bam), str(bam) + ".csi"]
            yield SimpleNamespace(stdout=["@SQ\tSN:chr\tLN:160\n", *reads], returncode=0)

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
