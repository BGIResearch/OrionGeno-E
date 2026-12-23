# Annotation assessment

| What do you want to check? | What you need |
| --- | --- |
| [Do coding structures match a reference?](#protein-coding-structure) | The genome FASTA, a reference annotation and the final GFF for that assembly |
| [How many expected proteins are present?](#busco-completeness) | The final GFF, genome FASTA and a matching BUSCO lineage dataset |
| [Where do pseudogene predictions overlap?](#pseudogene-overlap) | Query and reference pseudogene annotations |

Run the commands from the repository root. Check that sequence names
match across the genome, annotation and reference.

## Benchmark results

[Compare methods across 19 species](benchmark.md).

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

## Pseudogene overlap

Assess formal pseudogene labels in the final merged GFF at the gene-locus level.
Use explicit `gene_biotype`/`gene_type` values or `pseudo=true`; protein-description
text alone does not establish a pseudogene label. Parse GFF attribute keys and
values with surrounding delimiter whitespace removed.

For an at-least-1-bp comparison, use the complete gene span, including introns,
on identical sequence accession.version names. Report unstranded overlap as the
primary metric and same-strand overlap separately when needed. Deduplicate gene
IDs independently on the two sides:

- Recall: reference pseudogenes overlapping at least one predicted pseudogene,
  divided by all reference pseudogenes.
- Precision: predicted pseudogenes overlapping at least one reference pseudogene,
  divided by all predicted pseudogenes.

Multiple loci may overlap, so the two numerators can differ. Keep the full
reference set as the denominator. See the [pseudogene guide](pseudogene-candidates.md)
for final-label products and support checks.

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
