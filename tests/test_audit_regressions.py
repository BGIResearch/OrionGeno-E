"""Regression cases from the repository audit; keep merge policy unchanged."""

import json
import os
from collections import Counter
from dataclasses import replace
from pathlib import Path

import pytest

from merge_fixtures import make_learned_request
from test_learned_merge import request_at
from oriongeno.evidence_tools.fasta_io import load_transcripts_gff
from oriongeno.evidence_tools.junction_tools import _load_transcripts_gff_cds, filter_junction_lines
from oriongeno.merge import MergePolicy, merge_annotation_files
from oriongeno.merge import engine, learned, run_artifacts, utr
from oriongeno.merge.models import AnnotationInputSpec, ParsedAnnotation, SourceAnnotation, TranscriptBundle
from oriongeno.merge.provenance import _sha256_file


def request_for(tmp_path, mode="Original"):
    request = request_at(tmp_path)
    if mode == "Original":
        return replace(request, policy=MergePolicy())
    return make_learned_request(request, mode=mode)


@pytest.mark.parametrize("feature", ["mRNA", "exon"])
def test_prefixed_id_collision_does_not_publish_an_annotation(tmp_path, feature):
    request = request_for(tmp_path)
    rows = []
    for index, identifier in enumerate(("t", "OrionGeno_t")):
        tid = identifier if feature == "mRNA" else f"transcript{index}"
        start, end = 100 * index + 1, 100 * index + 12
        rows.extend([
            f"c\tT\tmRNA\t{start}\t{end}\t.\t+\t.\tID={tid};Parent=g{index}\n",
            f"c\tT\texon\t{start}\t{end}\t.\t+\t.\tID={identifier}.e;Parent={tid}\n"
            if feature == "mRNA" else
            f"c\tT\texon\t{start}\t{end}\t.\t+\t.\tID={identifier};Parent={tid}\n",
            f"c\tT\tCDS\t{start}\t{end}\t.\t+\t0\tParent={tid}\n",
        ])
    request.inputs.oriongeno_path.write_text("".join(rows))
    request.outputs.output_path.write_text("previous annotation\n")
    with pytest.raises(ValueError, match="Output identifier .* collision"):
        merge_annotation_files(request)
    assert request.outputs.output_path.read_text() == "previous annotation\n"


def test_prefix_collision_in_gtf_without_transcript_headers_is_rejected(tmp_path):
    request = request_for(tmp_path)
    path = tmp_path / "raw.gtf"
    path.write_text("".join(
        f'c\tT\tCDS\t{100 * index + 1}\t{100 * index + 12}\t.\t+\t0\t'
        f'gene_id "g{index}"; transcript_id "{tid}";\n'
        for index, tid in enumerate(("t", "OrionGeno_t"))
    ))
    request = replace(request, inputs=replace(request.inputs, oriongeno_path=path))
    with pytest.raises(ValueError, match="Output identifier .* collision"):
        merge_annotation_files(request)
    assert not request.outputs.output_path.exists()


@pytest.mark.parametrize("headers", [[], ["@SQ\tSN:chr\tLN:8\n"],
                                    ["@HD\tSO:coordinate\n", "@SQ\tSN:chr\tLN:8\n", "# comment\n"]])
def test_junction_filter_removes_the_same_alignment_with_or_without_headers(headers):
    bad = "bad\t0\tchr\t1\t60\t2M4N2M\t*\t0\t0\tAAAA\tIIII\tXS:A:-\n"
    good = "good\t0\tchr\t1\t60\t8M\t*\t0\t0\tAAAAAAAA\tIIIIIIII\n"
    assert filter_junction_lines([">chr\n", "AAGTAGAA\n"], [*headers, bad, good]) == [*headers, good]


@pytest.mark.parametrize("children_first", [False, True])
def test_gff_readers_follow_parent_and_sort_each_transcripts_exons(children_first):
    headers = [f"c\tT\tmRNA\t1\t50\t.\t+\t.\tID={tid}\n" for tid in ("t1", "t2")]
    children = [
        "c\tT\texon\t30\t40\t.\t+\t.\tParent=t1\n",
        "c\tT\texon\t20\t25\t.\t+\t.\tParent=t2\n",
        "c\tT\texon\t1\t10\t.\t+\t.\tParent=t1\n",
        "c\tT\tCDS\t3\t10\t.\t+\t0\tParent=t1\n",
    ]
    lines = children + headers if children_first else headers + children
    expected = {"t1": [children[2].rstrip(), children[0].rstrip()], "t2": [children[1].rstrip()]}
    assert load_transcripts_gff(iter(lines)) == expected
    parsed_headers, exons, _starts, _stops = _load_transcripts_gff_cds(iter(lines))
    assert set(parsed_headers) == {"t1", "t2"}
    assert exons == expected


def existing_outputs(request, tmp_path):
    paths = {name: tmp_path / name / "result.txt"
             for name in ("summary_path", "provenance_tsv_path", "run_manifest_path", "attributes_tsv_path")}
    if request.policy.mode != "Original":
        paths["decision_summary_path"] = tmp_path / "decisions" / "result.tsv"
    request = replace(request, outputs=replace(request.outputs, **paths))
    before = {}
    for path in vars(request.outputs).values():
        if path:
            path = Path(path)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(f"previous result: {path}\n")
            before[path] = path.read_bytes()
    return request, before


@pytest.mark.parametrize("mode", ["Original", "Linear", "Nonlinear"])
@pytest.mark.parametrize("failure", ["provenance", "summary", "manifest", "attributes"])
def test_audit_write_failure_preserves_the_whole_previous_bundle(tmp_path, monkeypatch, mode, failure):
    request, before = existing_outputs(request_for(tmp_path, mode), tmp_path)

    def fail(*args, **kwargs):
        raise OSError("injected audit write failure")

    if failure == "attributes":
        monkeypatch.setattr(engine, "compact_annotation", fail)
    elif failure == "summary":
        monkeypatch.setattr(run_artifacts.json, "dump", fail)
    else:
        monkeypatch.setattr(run_artifacts, "write_provenance_tsv" if failure == "provenance"
                            else "write_run_manifest", fail)
    with pytest.raises(OSError, match="injected"):
        merge_annotation_files(request)
    assert {path: path.read_bytes() for path in before} == before
    assert not list(tmp_path.rglob(".merge-*"))


@pytest.mark.parametrize("old_outputs", [False, True])
def test_publication_failure_restores_old_files_and_removes_new_files(tmp_path, monkeypatch, old_outputs):
    request = request_for(tmp_path, "Linear")
    before = {}
    if old_outputs:
        request, before = existing_outputs(request, tmp_path)
    target = Path(request.outputs.provenance_tsv_path or str(request.outputs.output_path) + ".provenance.tsv")
    replace_file = os.replace
    failed = False

    def fail_once(source, destination):
        nonlocal failed
        if Path(destination) == target and not failed:
            failed = True
            raise OSError("injected publication failure")
        return replace_file(source, destination)

    monkeypatch.setattr(engine.os, "replace", fail_once)
    with pytest.raises(OSError, match="injected publication"):
        merge_annotation_files(request)
    assert failed
    assert {path: path.read_bytes() for path in before} == before
    if not old_outputs:
        assert not request.outputs.output_path.exists()
        assert not Path(str(request.outputs.output_path) + ".decision.tsv").exists()
    assert not list(tmp_path.rglob(".merge-*"))


def test_failed_rollback_keeps_every_previous_result_available_for_recovery(tmp_path, monkeypatch):
    request, before = existing_outputs(request_for(tmp_path, "Linear"), tmp_path)
    target = request.outputs.provenance_tsv_path
    replace_file = os.replace

    def fail_publish_and_restore(source, destination):
        if Path(destination) == target:
            raise OSError("injected persistent publication failure")
        return replace_file(source, destination)

    monkeypatch.setattr(engine.os, "replace", fail_publish_and_restore)
    with pytest.raises(OSError, match="injected persistent"):
        merge_annotation_files(request)
    recovery = {path.read_bytes() for path in tmp_path.rglob("previous")}
    recovery.update(path.read_bytes() for path in before if path.exists())
    assert set(before.values()) <= recovery
    assert not request.outputs.run_manifest_path.exists()


def test_interrupt_after_backing_up_a_file_restores_it(tmp_path, monkeypatch):
    request, before = existing_outputs(request_for(tmp_path), tmp_path)
    replace_file = os.replace
    interrupted = False

    def interrupt_after_move(source, destination):
        nonlocal interrupted
        result = replace_file(source, destination)
        if Path(source) == request.outputs.output_path and not interrupted:
            interrupted = True
            raise KeyboardInterrupt
        return result

    monkeypatch.setattr(engine.os, "replace", interrupt_after_move)
    with pytest.raises(KeyboardInterrupt):
        merge_annotation_files(request)
    assert interrupted
    assert {path: path.read_bytes() for path in before} == before
    assert not list(tmp_path.rglob(".merge-*"))


def test_directory_output_is_not_moved_or_replaced(tmp_path):
    request = request_for(tmp_path)
    directory = tmp_path / "summary"
    directory.mkdir()
    marker = directory / "keep.txt"
    marker.write_text("keep this directory\n")
    request = replace(request, outputs=replace(request.outputs, summary_path=directory))
    with pytest.raises(ValueError, match="regular file"):
        merge_annotation_files(request)
    assert marker.read_text() == "keep this directory\n"
    assert not request.outputs.output_path.exists()


def test_decision_write_failure_preserves_the_previous_bundle(tmp_path, monkeypatch):
    from oriongeno.merge import integration

    request, before = existing_outputs(request_for(tmp_path, "Linear"), tmp_path)

    def fail(*args):
        raise OSError("injected decision write failure")

    monkeypatch.setattr(integration, "write_decision_summary", fail)
    with pytest.raises(OSError, match="injected decision"):
        merge_annotation_files(request)
    assert {path: path.read_bytes() for path in before} == before
    assert not list(tmp_path.rglob(".merge-*"))


@pytest.mark.parametrize("compressed", [False, True])
def test_published_manifest_uses_final_paths_and_matching_fingerprints(tmp_path, compressed):
    request = request_for(tmp_path, "Linear")
    if compressed:
        request = replace(request, outputs=replace(request.outputs, output_path=tmp_path / "merged.gff.gz"))
    request, _before = existing_outputs(request, tmp_path)
    summary = merge_annotation_files(request)
    assert summary["decision_summary"] == str(request.outputs.decision_summary_path)
    manifest = json.loads(request.outputs.run_manifest_path.read_text())
    expected = {str(Path(path).absolute()) for name, path in vars(request.outputs).items()
                if path and name != "run_manifest_path"}
    assert {row["path"] for row in manifest["artifacts"]} == expected
    assert all(row["sha256"] == _sha256_file(row["path"]) for row in manifest["artifacts"])
    assert ".merge-" not in request.outputs.summary_path.read_text()
    assert ".merge-" not in request.outputs.run_manifest_path.read_text()
    if compressed:
        import gzip
        with gzip.open(request.outputs.output_path, "rt") as handle:
            assert handle.readline() == "##gff-version 3\n"


def test_learned_merge_hashes_feature_dependencies_once_before_publication(tmp_path, monkeypatch):
    request = request_for(tmp_path, "Linear")
    calls = Counter()
    original_hash = learned._sha256_file

    def counted_hash(path):
        calls[Path(path).resolve()] += 1
        return original_hash(path)

    monkeypatch.setattr(learned, "_sha256_file", counted_hash)
    merge_annotation_files(request)
    for path in (request.inputs.oriongeno_path, request.inputs.evidence_path,
                 request.inputs.coding_qc_genome_path, request.inputs.merge_features_path):
        assert calls[Path(path).resolve()] == 1


def test_single_cds_utr_matching_does_not_scan_every_rna_for_every_prediction(monkeypatch):
    predictions, rna = ParsedAnnotation("predictions.gff"), ParsedAnnotation("rna.gff")
    for index in range(500):
        segment = ("c", "+", index * 20000 + 1, index * 20000 + 99)
        rna.transcripts[str(index)] = TranscriptBundle(str(index), exon_segments=[segment])
        if index < 50:
            predictions.transcripts[str(index)] = TranscriptBundle(
                str(index), exon_segments=[segment], cds_segments=[segment],
            )
    iterations = 0

    class CountedSegments(list):
        def __iter__(self):
            nonlocal iterations
            iterations += 1
            return super().__iter__()

    normalize = utr.same_molecule_segments
    monkeypatch.setattr(utr, "same_molecule_segments", lambda value: CountedSegments(normalize(value)))
    monkeypatch.setattr(utr, "read_annotation", lambda _path: rna)
    source = SourceAnnotation("oriongeno", "OrionGeno", "OrionGeno", predictions)
    summary = utr.decorate_selected_oriongeno_utrs(
        [source], {"oriongeno": set(predictions.transcripts)}, [AnnotationInputSpec("rna.gff", "RNA")], [],
    )
    assert summary["rna_utr_updated_transcripts"] == 0
    assert iterations < 500 * 3 + 50 * 10


def test_single_cds_utr_index_finds_an_exon_starting_in_an_earlier_bin(monkeypatch):
    cds = ("c", "+", 30000, 30011)
    exon = ("c", "+", 5, 40000)
    prediction = TranscriptBundle("t", exon_segments=[cds], cds_segments=[cds])
    rna = ParsedAnnotation("rna.gff", transcripts={"r": TranscriptBundle("r", exon_segments=[exon])})
    annotation = ParsedAnnotation("predictions.gff", transcripts={"t": prediction})
    source = SourceAnnotation("oriongeno", "OrionGeno", "OrionGeno", annotation)
    monkeypatch.setattr(utr, "read_annotation", lambda _path: rna)
    rows = [{"source_key": "oriongeno", "transcript_id": "t"}]
    summary = utr.decorate_selected_oriongeno_utrs(
        [source], {"oriongeno": {"t"}}, [AnnotationInputSpec("rna.gff", "RNA")], rows,
    )
    assert summary["rna_utr_updated_transcripts"] == 1
    assert prediction.exon_segments == [exon]


def test_shared_fasta_adapters_preserve_case_empty_records_and_duplicate_names(tmp_path, monkeypatch):
    from oriongeno.evidence_tools.protein_evidence import unused
    from oriongeno.merge_features.common import fasta

    text = ">dup description\nAa\nCC\n>empty\n>other\ntt\n>dup\n"
    path = tmp_path / "genome.fa"
    path.write_text(text)
    assert list(fasta(path)) == [("dup", "AaCC"), ("empty", ""), ("other", "tt"), ("dup", "")]
    seen = {}

    def capture(_lines, contigs, *_args):
        seen.update(contigs)
        return [], {}

    monkeypatch.setattr(unused, "_score_clustered_transcripts", capture)
    unused.filter_unused_protein_lines(iter(text.splitlines(True)), [], [], [], [])
    assert seen == {"dup": "AaCC", "other": "tt"}
