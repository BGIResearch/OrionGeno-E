import io
import json

import pytest

from oriongeno.evidence_tools.protein_evidence import combine
from oriongeno.evidence_tools.protein_evidence.models import CombineResult


def test_retry_audit_preserves_structured_decisions(monkeypatch):
    decision = {
        "primary_protein": "primary",
        "reason": "failed_cds_validation",
        "strong_support": True,
        "attempts": [{"protein_id": "alternative", "success": True}],
        "winner": "alternative",
    }

    def record_retry(state):
        state.coding_failures["rna"] = decision

    monkeypatch.setattr(combine, "retry_failed_coding_transcripts", record_retry)
    result = combine.combine_gene_protein_gff_lines([], [], [], final_pass=True)
    assert json.loads(result.coding_retry_report) == {"transcript_id": "rna", **decision}


def test_final_combine_cli_writes_retry_audit(tmp_path, monkeypatch):
    annotated = tmp_path / "annotated.gff"
    genome = tmp_path / "genome.fa"
    prefix = tmp_path / "final"
    annotated.write_text("")
    genome.write_text("")
    report = '{"transcript_id": "rna", "winner": "alternative"}\n'
    monkeypatch.setattr(
        combine,
        "combine_gene_protein_gff_lines",
        lambda *args, **kwargs: CombineResult(coding_retry_report=report),
    )
    combine.combine_gene_protein_gff_main(
        ["--annotated", str(annotated), "--genome", str(genome),
         "--prefix", str(prefix), "--final_pass"],
        stdin=io.StringIO(),
        stdout=io.StringIO(),
    )
    assert (tmp_path / "final.coding_retries.jsonl").read_text() == report


def test_nonfinal_combine_does_not_change_upstream_candidate_selection(monkeypatch):
    calls = []
    monkeypatch.setattr(combine, "retry_failed_coding_transcripts", calls.append)
    combine.combine_gene_protein_gff_lines([], [], [], final_pass=False)
    assert calls == []


def test_cli_passes_each_explicit_raw_quality_source_and_closes_handles(tmp_path, monkeypatch):
    annotated = tmp_path / "annotated.gff"
    genome = tmp_path / "genome.fa"
    annotated.write_text("")
    genome.write_text("")
    raw_sources = [tmp_path / "first.raw.gff", tmp_path / "second.raw.gff"]
    for index, path in enumerate(raw_sources):
        path.write_text(f"raw source {index}\n")
    observed = []

    def record_sources(*arguments, **keywords):
        for source, handle in keywords["raw_protein_alignment_sources"]:
            observed.append((source, handle.read(), handle))
        return CombineResult()

    monkeypatch.setattr(combine, "combine_gene_protein_gff_lines", record_sources)
    combine.combine_gene_protein_gff_main(
        ["--annotated", str(annotated), "--genome", str(genome),
         "--prefix", str(tmp_path / "result"),
         "--raw-protein-alignments", str(raw_sources[0]),
         "--raw-protein-alignments", str(raw_sources[1])],
        stdin=io.StringIO(), stdout=io.StringIO(),
    )
    assert [(source, content) for source, content, _handle in observed] == [
        (str(path), f"raw source {index}\n") for index, path in enumerate(raw_sources)
    ]
    assert all(handle.closed for _source, _content, handle in observed)


def test_cli_does_not_silently_ignore_requested_missing_quality_source(tmp_path):
    annotated = tmp_path / "annotated.gff"
    genome = tmp_path / "genome.fa"
    annotated.write_text("")
    genome.write_text("")
    with pytest.raises(FileNotFoundError, match="Raw protein alignment quality source not found"):
        combine.combine_gene_protein_gff_main(
            ["--annotated", str(annotated), "--genome", str(genome),
             "--raw-protein-alignments", str(tmp_path / "missing.gff")],
            stdin=io.StringIO(), stdout=io.StringIO(),
        )
