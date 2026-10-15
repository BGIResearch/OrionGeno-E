"""Helper options must affect behavior or fail explicitly before touching inputs."""
from pathlib import Path

import pytest

from oriongeno.evidence_tools.cli import main


@pytest.mark.parametrize('arguments', [
    ['fasta-tool', 'sizes', '-H', 'missing.fa'],
    ['fasta-tool', 'n50', '-S', 'missing.fa'],
    ['orf-long', '-S', '-t', 'missing.fa'],
    ['orf-long', '--unsupported-option', '-t', 'missing.fa'],
    ['orf-predict', '--unsupported-option', '-t', 'missing.fa'],
])
def test_removed_or_unknown_flags_fail_before_reading_inputs(arguments, capsys):
    with pytest.raises(SystemExit) as error:
        main(arguments)
    assert error.value.code == 2
    assert 'unrecognized arguments:' in capsys.readouterr().err


@pytest.mark.parametrize('command,expected', [
    ('sizes', 'a 4\nb 6\n'),
    ('n50', 'Sequence 10\n'),
])
def test_fasta_workflow_output_without_compatibility_flags(command, expected, tmp_path, capsys):
    fasta = tmp_path/'genome.fa'
    fasta.write_text('>a description\nAC\nGT\n>b\nACGTNN\n')
    main(['fasta-tool', command, str(fasta)])
    assert capsys.readouterr().out == expected


def test_orf_workflow_runs_without_sense_strand_switch(tmp_path):
    fasta = tmp_path/'transcripts.fa'
    # A long complete ORF is retained without requiring a fitted score model.
    sequence = 'ATG' + 'CAA' * 900 + 'TAA'
    fasta.write_text('>tx\n' + sequence + '\n')
    main(['orf-long', '-t', str(fasta), '-m', '100'])
    longest = Path(str(fasta) + '.transdecoder_dir')/'longest_orfs.pep'
    assert '>tx.p1' in longest.read_text()
    main(['orf-predict', '-t', str(fasta), '--single_best_only'])
    cds = Path(str(fasta) + '.transdecoder.cds').read_text()
    assert ''.join(cds.splitlines()[1:]) == sequence
    bed = Path(str(fasta) + '.transdecoder.bed').read_text().splitlines()
    records = [line.split('\t') for line in bed if line and not line.startswith(('track', '#'))]
    assert len(records) == 1
    assert records[0][0] == 'tx'
    assert records[0][5] == '+'
