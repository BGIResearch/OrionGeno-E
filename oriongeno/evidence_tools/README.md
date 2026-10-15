# Evidence helper tools

These commands process RNA alignments, transcript models, splice evidence, and
protein alignments for the Snakemake workflow.

For a complete annotation run, use the [workflow guide](../../workflow/README.md).
To inspect individual helpers:

```bash
python -m oriongeno.evidence_tools.cli --help
python -m oriongeno.evidence_tools.cli bam-preflight --help
python -m oriongeno.evidence_tools.cli junction-read-stats --help
```

`bam-preflight` checks BAM integrity and assembly compatibility.
`junction-read-stats` produces per-junction read support and quality tables.
Other registered helpers handle RNA manifests, GFF transformations, splice
scoring, ORF construction, CDS checks, and annotation export. Their `--help`
output describes the supported arguments.

FASTA `sizes` always writes identifier/length rows without a header, and ORF
discovery always uses the sense strand. The former no-op flags `fasta-tool sizes
-H`, `fasta-tool n50 -S`, and `orf-long -S` have been removed; omit them from old
commands. Both ORF commands reject unknown arguments instead of silently ignoring
them.
