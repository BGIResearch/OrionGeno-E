"""Disabling evidence must control CDS removal and remain a DAG dependency."""
import csv
import io
import os
from pathlib import Path
import subprocess
import sys

import pytest

from oriongeno.evidence_tools.streams.pseudogene import label_pseudogene_lines, pseudogene_label_decision

ROOT = Path(__file__).resolve().parents[1]
BLAST = ["copy-mRNA-1 100 98 99 200 parent-mRNA-1\n"]
GFF = [
    "chr\tX\tgene\t1\t12\t.\t+\t.\tID=copy;gene_biotype=protein_coding\n",
    "chr\tX\tmRNA\t1\t12\t.\t+\t.\tID=copy-mRNA-1;Parent=copy;transcript_biotype=protein_coding\n",
    "chr\tX\texon\t1\t12\t.\t+\t.\tParent=copy-mRNA-1\n",
    "chr\tX\tCDS\t1\t12\t.\t+\t0\tParent=copy-mRNA-1\n",
]


def audit_row(**overrides):
    return dict(dict(candidate_gene_id="copy", candidate_transcript_id="copy-mRNA-1",
        evidence_status="pseudogene_candidate_with_internal_stop",
        sequence_quality="unambiguous_reference_sequence", coding_retention_status="not_assessed",
        protein_alignment_defects="[]"), **overrides)


def audit_lines(rows):
    handle = io.StringIO()
    writer = csv.DictWriter(handle, fieldnames=list(audit_row()), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return handle.getvalue().splitlines(keepends=True)


@pytest.mark.parametrize("overrides,expected", [
    ({"coding_retention_status": "retain_coding"}, "retain_coding"),
    ({"evidence_status": "homology_without_detected_disabling_evidence"}, "retain_coding"),
    ({"coding_retention_status": "coding_candidate_requires_review"}, "review"),
    ({"sequence_quality": "ambiguous"}, "review"),
    ({"coding_retention_status": ""}, "review"),
    ({"evidence_status": "unresolved_model_or_sequence_defect"}, "review"),
    ({}, "processed_pseudogene"),
    ({"evidence_status": "unresolved_model_or_sequence_defect",
      "coding_retention_status": "pseudogene_candidate_requires_review",
      "protein_alignment_defects": '[{"kind":"frameshift_F","genomic_positions":[4]}]'}, "processed_pseudogene"),
    ({"evidence_status": "unresolved_model_or_sequence_defect",
      "coding_retention_status": "pseudogene_candidate_requires_review",
      "protein_alignment_defects": 'broken'}, "review"),
    ({"evidence_status": "unresolved_model_or_sequence_defect",
      "coding_retention_status": "pseudogene_candidate_requires_review",
      "protein_alignment_defects": '[{"kind":"inframe_deletion"}]'}, "review"),
])
def test_decision_controls_cds_removal(overrides, expected):
    row = audit_row(**overrides)
    assert pseudogene_label_decision(row)[0] == expected
    labeled = label_pseudogene_lines(BLAST, GFF, audit_lines([row]))
    if expected == "processed_pseudogene":
        assert not any("\tCDS\t" in line for line in labeled)
        assert "gene_biotype=processed_pseudogene" in labeled[0]
        assert "transcript_biotype=processed_pseudogene" in labeled[1]
        assert "protein_coding" not in labeled[1]
    else:
        assert labeled == GFF


def test_intact_sibling_keeps_cds_and_gene_biotype():
    gff = GFF + [
        "chr\tX\tmRNA\t1\t12\t.\t+\t.\tID=copy-mRNA-2;Parent=copy\n",
        "chr\tX\tCDS\t1\t12\t.\t+\t0\tParent=copy-mRNA-1,copy-mRNA-2\n",
    ]
    result = label_pseudogene_lines(BLAST, gff, audit_lines([audit_row()]))
    assert result[0] == GFF[0]
    assert "pseudo=true" not in result[-2]
    assert result[-1].endswith("Parent=copy-mRNA-2\n")


def test_noncoding_sibling_prevents_gene_wide_pseudogene_label():
    sibling = "chr\tX\tlnc_RNA\t1\t12\t.\t+\t.\tID=copy-nc;Parent=copy\n"
    result = label_pseudogene_lines(BLAST, GFF + [sibling], audit_lines([audit_row()]))
    assert result[0] == GFF[0]
    assert result[-1] == sibling


def test_classical_label_cli_cannot_bypass_catalog(capsys):
    from oriongeno.evidence_tools.evidence_inline import main
    with pytest.raises(SystemExit) as error:
        main(["label-pseudogenes", "missing.gff", "--defects", "missing.tsv"],
             stdin=io.StringIO(), stdout=io.StringIO())
    assert error.value.code == 2
    assert "oriongeno.pseudogene_discovery" in capsys.readouterr().err


@pytest.mark.parametrize("rows,error", [([], "Missing"), ([audit_row(), audit_row()], "Duplicate")])
def test_incomplete_or_conflicting_audit_is_rejected(rows, error):
    with pytest.raises(ValueError, match=error):
        label_pseudogene_lines(BLAST, GFF, audit_lines(rows))


def test_unaudited_blast_cannot_be_used_as_defect_report():
    with pytest.raises(ValueError, match="audited defects TSV"):
        label_pseudogene_lines(BLAST, GFF, BLAST)


@pytest.mark.skipif(sys.platform == "win32", reason="Snakemake shell requires bash")
def test_workflow_keeps_classical_audit_as_catalog_dependency(tmp_path):
    pytest.importorskip("snakemake")
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr\nATGTAACAATAA\n")
    loci = tmp_path / "loci.gff"
    loci.write_text("".join(GFF))
    blast = tmp_path / "blast.tsv"
    blast.write_text("".join(BLAST))
    raw = tmp_path / "miniprot.gff"
    raw.write_text("")
    prefix = tmp_path / "discovery"
    output = prefix.with_suffix(".gff3")
    candidates = tmp_path / "candidates.tsv"
    text = (ROOT / "workflow/rules/evidence_locus.smk").read_text()
    rules = text.split("rule oriongeno_evidence_pseudogene_candidates:", 1)[1].split("rule oriongeno_evidence_sequence_export:", 1)[0]
    variables = dict(EVIDENCE_LOCUS_GFF=str(loci), EVIDENCE_PSEUDOGENE_BLASTP=str(blast),
        EVIDENCE_RAW_PROTEIN_ALIGNMENT=str(raw),
        EVIDENCE_PSEUDOGENE_CANDIDATES=str(candidates), EVIDENCE_LOG_DIR=str(tmp_path / "logs"),
        EVIDENCE_INTEGRATED_PSEUDOGENE_GFF=str(output), EVIDENCE_CONFIG={},
        PSEUDOGENE_OPTIONS={"raw_enabled": False, "search_enabled": False},
        PSEUDOGENE_CATALOG_PREFIX=str(prefix), EVIDENCE_MINIPROT_MEM_MB=1024,
        RUN_CDS_EVIDENCE=False, ENV_PREFIX=sys.prefix, RUNNER=sys.executable)
    header = "import os\nfrom pathlib import Path\n" + f"REPO_ROOT=Path({str(ROOT)!r})\nconfig={{'genome': {str(genome)!r}}}\n"
    header += "from workflow.lib.runtime_resources import memory_request\n"
    header += "\n".join(f"{key}={value!r}" for key,value in variables.items())
    header += "\ndef _benchmark_file(name): return str(Path(EVIDENCE_LOG_DIR)/(name+'.benchmark.tsv'))\n"
    header += f"rule all:\n    input: {str(output)!r}\n"
    snakefile = tmp_path / "Snakefile"
    discovery = (ROOT / "workflow/rules/evidence_pseudogene_discovery.smk").read_text()
    snakefile.write_text(header + "\nrule oriongeno_evidence_pseudogene_candidates:" + rules + "\n" + discovery)
    command = [sys.executable, '-m', 'snakemake', '-s', str(snakefile), '--cores', '1', '--rerun-incomplete']
    env = dict(os.environ, PYTHONPATH=str(ROOT))
    def run():
        result = subprocess.run(command, cwd=tmp_path, env=env, capture_output=True, text=True, timeout=60)
        assert result.returncode == 0, result.stdout + result.stderr
        return result.stdout + result.stderr
    run()
    assert output.read_text() == "".join(GFF)
    catalog = prefix.with_suffix(".candidates.tsv")
    assert "awaiting_validated_genomic_disabling_event" in catalog.read_text()
    assert "Nothing to be done" in run()
    # Change only the audit result and check that the catalog refreshes.
    report = Path(str(candidates) + '.defects.tsv')
    rows = list(csv.DictReader(report.open(), delimiter='\t'))
    rows[0]['coding_retention_status'] = 'retain_coding'
    with report.open('w') as handle:
        writer=csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    stamp = blast.stat().st_mtime_ns
    run()
    assert output.read_text() == ''.join(GFF)
    assert "retain_coding" in catalog.read_text()
    assert blast.stat().st_mtime_ns == stamp
