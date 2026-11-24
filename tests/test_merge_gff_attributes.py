"""Compact GFFs retain biological meaning and every removed value is recoverable."""

import csv
import shutil
import subprocess
from dataclasses import replace
from urllib.parse import unquote

import pytest

from oriongeno.annotation_io import parse_attributes
from oriongeno.merge import MergeInputs, MergeOutputs, MergePolicy, MergeRequest, merge_annotation_files
from oriongeno.merge.annotation import open_text, read_annotation
from oriongeno.merge.gff_attributes import compact_annotation, compact_attributes


def values(attributes):
    return {key: unquote(value) for key, value in parse_attributes(attributes).items()}


def test_refseq_release_attributes_retain_their_meaning():
    # Representative attributes in GCF_031143425.1-RS_2024_08, downloaded 2026-11-23.
    examples = {
        "gene": "ID=gene-LOC138291559;Dbxref=GeneID:138291559;Name=LOC138291559;description=serine/threonine-protein kinase Wnk-like;gbkey=Gene;gene=LOC138291559;gene_biotype=protein_coding",
        "mRNA": "ID=rna-XM_069230319.1;Parent=gene-LOC138291559;Dbxref=GeneID:138291559,GenBank:XM_069230319.1;Name=XM_069230319.1;experiment=COORDINATES: polyA evidence [ECO:0006239];gbkey=mRNA;gene=LOC138291559;product=serine/threonine-protein kinase Wnk-like;transcript_id=XM_069230319.1",
        "CDS": "ID=cds-XP_069086420.1;Parent=rna-XM_069230319.1;Dbxref=GeneID:138291559,GenBank:XP_069086420.1;Name=XP_069086420.1;gbkey=CDS;gene=LOC138291559;product=serine/threonine-protein kinase Wnk-like;protein_id=XP_069086420.1",
    }
    for feature, original in examples.items():
        assert values(compact_attributes(feature, original)) == values(original)


def test_special_biology_and_escaped_identifiers_are_not_discarded():
    original = ("ID=t%2C1;Parent=g1,g2;Dbxref=DB:x%2Cy,DB:z;Note=alpha%3Bbeta;"
                "partial=true;start_range=.,10;end_range=90,.;pseudo=true;pseudogene=processed;"
                "exception=ribosomal slippage;transl_except=(pos:10..12%2Caa:Sec);"
                "transl_table=2;ncRNA_class=lncRNA;provenance_id=PRV_1;learned_threshold=0.5;"
                "custom_unknown=keep this in audit")
    rendered = compact_attributes("mRNA", original)
    result = values(rendered)
    expected = values(original)
    del expected["learned_threshold"], expected["custom_unknown"]
    assert result == expected
    assert "Parent=g1,g2" in rendered and "ID=t%2C1" in rendered
    assert "Dbxref=DB:x%2Cy,DB:z" in rendered
    assert "start_range=.,10" in rendered and "end_range=90,." in rendered
    alignment = "ID=match1;Target=protein%20name 1 40 +;Gap=M10 I1 M29"
    assert compact_attributes("protein_match", alignment) == alignment


@pytest.mark.parametrize("compressed", [False, True])
def test_audit_can_reconstruct_every_original_attribute_column(tmp_path, compressed):
    path = tmp_path / ("merged.gff.gz" if compressed else "merged.gff")
    audit = tmp_path / "attributes.tsv"
    rows = [
        "c\tO\tmRNA\t1\t100\t.\t+\t.\tID=t;Parent=g;provenance_id=P;decision_score=7;unknown=x%3By",
        "c\tO\tCDS\t1\t30\t.\t+\t0\tID=cds;Parent=t;old_score=1",
        "c\tO\tCDS\t61\t100\t.\t+\t0\tID=cds;Parent=t;old_score=2",
        "c\tO\texon\t1\t100\t.\t+\t.\tParent=t;custom_note=备注",
    ]
    with open_text(path, "wt") as handle:
        handle.write("##gff-version 3\n" + "\n".join(rows) + "\n")
    statistics = compact_annotation(path, audit)
    with open_text(path) as handle:
        compact = [line.rstrip().split("\t") for line in handle if not line.startswith("#")]
    with audit.open(encoding="utf-8", newline="") as handle:
        records = list(csv.DictReader(handle, delimiter="\t"))
    assert statistics["records"] == 4
    assert statistics["attribute_bytes_after"] < statistics["attribute_bytes_before"]
    assert [row["record_index"] for row in records] == ["1", "2", "3", "4"]
    for original, fields, archived in zip(rows, compact, records):
        assert original.split("\t")[:8] == fields[:8]
        assert "\t".join([*fields[:8], archived["attributes"]]) == original


def test_gtf_attributes_produce_gff_relationships_and_literal_escaping():
    transcript = compact_attributes("transcript", 'gene_id "g"; transcript_id "t"; product "50% activity";')
    exon = compact_attributes("exon", 'gene_id "g"; transcript_id "t"; cov "12";')
    assert values(transcript) == {"ID": "t", "Parent": "g", "transcript_id": "t", "product": "50% activity"}
    assert values(exon) == {"Parent": "t", "transcript_id": "t"}
    assert "product=50%25%20activity" in transcript


def test_final_bundle_keeps_ids_and_tracks_attributes_hash(tmp_path):
    raw, evidence, output = (tmp_path / name for name in ("raw.gff", "empty.gff", "merged.gff"))
    raw.write_text("c\tO\tmRNA\t1\t12\t.\t+\t.\tID=t;Parent=g;product=known protein;extra=42\n"
                   "c\tO\texon\t1\t12\t.\t+\t.\tParent=t\n"
                   "c\tO\tCDS\t1\t12\t.\t+\t0\tParent=t\n")
    evidence.write_text("##gff-version 3\n")
    request = MergeRequest(MergeInputs(raw, evidence), MergeOutputs(output), MergePolicy())
    summary = merge_annotation_files(request)
    result = output.read_text()
    assert "ID=OrionGeno_t" in result and "product=known protein" in result
    assert "provenance_id=PRV_" in result
    assert "extra=" not in result and "decision_score=" not in result and "GeneID:" not in result
    assert summary["gff_attributes"]["profile"] == "refseq-style-v1"
    assert summary["attributes_tsv"] == str(output) + ".attributes.tsv"
    before = output.read_bytes()
    request = replace(request, outputs=replace(request.outputs, attributes_tsv_path=raw))
    with pytest.raises(ValueError, match="conflicts"):
        merge_annotation_files(request)
    assert output.read_bytes() == before


def test_exon_only_gtf_gets_connected_parent_and_remains_quantifiable(tmp_path):
    from oriongeno.tissue_profiles import prepare_reference

    raw, empty, output = (tmp_path / name for name in ("raw.gtf", "empty.gff", "merged.gff"))
    raw.write_text('c\tO\texon\t1\t12\t.\t+\t.\tgene_id "g"; transcript_id "t"; cov "6";\n')
    empty.write_text("##gff-version 3\n")
    merge_annotation_files(MergeRequest(MergeInputs(raw, empty), MergeOutputs(output)))
    annotation = read_annotation(output)
    transcript = annotation.transcripts["OrionGeno_t"]
    assert transcript.gene_id in annotation.gene_records
    assert transcript.exon_segments == [("c", "+", 1, 12)]
    genes, _, _, _ = prepare_reference(output, tmp_path / "quant.gtf", {"c": 12})
    assert genes[transcript.gene_id]["status"] == "quantifiable"


@pytest.mark.skipif(not shutil.which("gffread"), reason="requires gffread")
def test_gffread_extracts_the_same_transcript_and_protein(tmp_path):
    genome, raw, empty, output = (tmp_path / name for name in ("genome.fa", "raw.gff", "empty.gff", "merged.gff"))
    genome.write_text(">c\n" + "ATGAAACCC" + "GT" + "C" * 16 + "AG" + "TTTGGGTAA\n")
    raw.write_text(
        "c\tO\tmRNA\t1\t38\t.\t+\t.\tID=t;Parent=g;product=known protein\n"
        "c\tO\texon\t1\t9\t.\t+\t.\tParent=t\n"
        "c\tO\texon\t30\t38\t.\t+\t.\tParent=t\n"
        "c\tO\tCDS\t1\t9\t.\t+\t0\tParent=t\n"
        "c\tO\tCDS\t30\t38\t.\t+\t0\tParent=t\n"
    )
    empty.write_text("##gff-version 3\n")
    merge_annotation_files(MergeRequest(MergeInputs(raw, empty), MergeOutputs(output)))
    detailed = tmp_path / "detailed.gff"
    compact = [line for line in output.read_text().splitlines() if not line.startswith("#")]
    with open(f"{output}.attributes.tsv") as handle:
        archived = list(csv.DictReader(handle, delimiter="\t"))
    detailed.write_text("##gff-version 3\n" + "\n".join(
        "\t".join([*line.split("\t")[:8], row["attributes"]]) for line, row in zip(compact, archived)
    ) + "\n")
    extracted = []
    for index, annotation in enumerate((detailed, output)):
        rna, protein = tmp_path / f"{index}.rna.fa", tmp_path / f"{index}.protein.fa"
        subprocess.run(["gffread", str(annotation), "-g", str(genome), "-w", str(rna), "-y", str(protein)],
                       check=True, capture_output=True, text=True)
        extracted.append((rna.read_text(), protein.read_text()))
    assert extracted[0] == extracted[1]
    assert "MKPFG" in extracted[1][1]
