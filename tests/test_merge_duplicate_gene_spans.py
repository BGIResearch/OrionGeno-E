from io import StringIO

import pytest

from oriongeno.merge.annotation import read_annotation
from oriongeno.merge.models import SourceAnnotation
from oriongeno.merge.writer import write_clustered_annotation_records


@pytest.mark.parametrize(
    "other_seq,other_strand,other_end,expected",
    [
        ("chr1", "+", 1000, 1),
        ("chr1", "-", 1000, 2),
        ("chr2", "+", 1000, 2),
        ("chr1", "+", 1001, 2),
    ],
)
def test_equal_outer_bounds_keep_distinct_cds_models(
    tmp_path,
    other_seq,
    other_strand,
    other_end,
    expected,
):
    rows = []
    for i, seq, strand, end, cds_start, cds_end in [
        (1, "chr1", "+", 1000, 100, 300),
        (2, other_seq, other_strand, other_end, 700, 900),
    ]:
        for feature, start, stop, attrs in [
            ("gene", 1, end, f"ID=g{i}"),
            ("mRNA", 1, end, f"ID=t{i};Parent=g{i}"),
            ("exon", 1, end, f"ID=e{i};Parent=t{i}"),
            ("CDS", cds_start, cds_end, f"ID=c{i};Parent=t{i}"),
        ]:
            rows.append(f"{seq}\tOrionGeno\t{feature}\t{start}\t{stop}\t.\t{strand}\t0\t{attrs}\n")
    path = tmp_path / "input.gff"
    path.write_text("".join(rows))
    source = SourceAnnotation(
        key="test", label="OrionGeno", id_prefix="", annotation=read_annotation(path)
    )
    output = StringIO()
    write_clustered_annotation_records(sources=[source], output_handle=output)
    records = [line.split("\t") for line in output.getvalue().splitlines()]
    genes = [r for r in records if r[2] == "gene"]
    txs = [r for r in records if r[2] == "mRNA"]
    assert len(genes) == expected
    assert len(txs) == 2
    assert {(r[3], r[4]) for r in records if r[2] == "CDS"} == {("100", "300"), ("700", "900")}
    gene_ids = {r[8].split(";")[0].split("=")[1] for r in genes}
    for tx in txs:
        attrs = dict(part.strip().split("=", 1) for part in tx[8].split(";") if part.strip())
        assert attrs["Parent"] in gene_ids
    if expected == 1:
        assert "transcript_count=2" in genes[0][8]


def test_equal_component_bounds_are_coalesced_after_cds_clustering():
    from oriongeno.merge.loci import cluster_transcript_refs
    from oriongeno.merge.models import ClusterTranscript, ParsedAnnotation, TranscriptBundle

    source = SourceAnnotation(
        key="s", label="OrionGeno", id_prefix="", annotation=ParsedAnnotation(path="test")
    )
    refs = []
    # The first two transcripts form a CDS component spanning 1..1000;
    # neither individually has the same bounds as the third transcript.
    for tid, start, end, cds_start, cds_end in [
        ("a", 1, 600, 100, 400),
        ("b", 200, 1000, 300, 500),
        ("c", 1, 1000, 700, 900),
    ]:
        span = ("chr1", "+", start, end)
        tx = TranscriptBundle(
            transcript_id=tid,
            gene_id=tid,
            transcript_span=span,
            cds_segments=[("chr1", "+", cds_start, cds_end)],
        )
        refs.append(ClusterTranscript(source=source, transcript=tx, span=span))
    clusters = cluster_transcript_refs(refs)
    assert len(clusters) == 1
    assert clusters[0][0] == ("chr1", "+", 1, 1000)
    assert {r.transcript.transcript_id for r in clusters[0][1]} == {"a", "b", "c"}
