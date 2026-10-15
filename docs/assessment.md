# Annotation assessment

The supplied tools assess annotation structure against a reference and protein
completeness against a BUSCO lineage. Run commands from the repository root.
Use the same genome assembly and sequence names for query and reference inputs.

## Benchmark results

[Benchmark](benchmark.md).

## Protein-coding structure

```bash
bash tools/evaluate_gffcompare_protein_coding.sh \
  --reference /absolute/path/reference.gff3 \
  --query outputs/results/oriongeno_evidence.merged.gff \
  --genome /absolute/path/genome.fna \
  --output-dir assessment/protein_coding
```

This wrapper evaluates transcripts with CDS, excluding explicitly annotated
noncoding biotypes and pseudogenes. Unknown-strand records are excluded from the
evaluation copy. The supplied scripts require `gffread` and
`trmap` from the gffcompare distribution. Inputs may be GTF, GFF/GFF3, or supported
gzip-compressed variants.

For assessment without the protein-coding prefilter:

```bash
bash tools/evaluate_gffcompare.sh \
  --reference /absolute/path/reference.gff3 \
  --query outputs/results/oriongeno_evidence.merged.gff \
  --genome /absolute/path/genome.fna \
  --output-dir assessment/all_transcripts
```

The scripts report sensitivity (recall), precision, and F1 for transcript
structure, strict CDS equivalence, and gene loci. Transcript and CDS matches
measure different aspects of an annotation; transcript-level changes need not
represent a change in coding sequence. Output directories retain normalized
annotations and match tables for inspecting the counts.

Reference-unmatched predictions are disagreements with the supplied annotation;
the comparison alone does not establish whether they are biologically incorrect.

## BUSCO completeness

Install BUSCO and supply a downloaded lineage dataset:

```bash
bash tools/busco_annotation.sh \
  -q outputs/results/oriongeno_evidence.merged.gff \
  -g /absolute/path/genome.fna \
  -b /absolute/path/lineage_odb12 \
  -o assessment/busco \
  -c 8 \
  -n oriongeno_e
```

The utility selects the longest-CDS isoform per gene, translates with gffread,
and runs BUSCO in offline protein mode. Completeness complements structural
assessment; it does not measure the precision of all predicted genes.
