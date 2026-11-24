# Tissue expression in the annotation workflow

Tissue expression analysis is part of the annotation workflow. Add tissue names
to the RNA evidence list and run the normal Snakemake command. After annotation
merging, the workflow reuses the RNA alignments to quantify the final gene models
and reports expression by tissue in tables linked by the final gene IDs.

## Use tissue labels in the RNA evidence list

The annotation workflow accepts a tissue name after the read type:

```text
/data/brain_R1.fastq.gz /data/brain_R2.fastq.gz fastq brain
/data/liver_R1.fastq.gz /data/liver_R2.fastq.gz fastq liver
/data/heart.fastq.gz fastq heart
```

Set `external_evidence.rnaseq_list` to this list in your local configuration,
along with the genome, checkpoint, and other evidence paths. From the repository
root, run:

```bash
snakemake -s workflow/Snakefile \
  --configfile workflow/config/evidence_merge.local.yaml --cores 8
```

The default target automatically quantifies the final merged annotation and
writes the tables below to `<merged-output>.tissue/`. With the default output
path, this is `results/oriongeno_evidence.merged.gff.tissue/` under `base_dir`.
Existing sorted BAMs are reused; each labelled library receives fixed-reference
StringTie quantification. No extra switch, command, or user-prepared sample sheet
is needed. The workflow generates its own `<annotation>.tissue.samples.tsv`.
The standalone evidence CLI also runs this stage for labelled RNA inputs,
writing reports to `<evidence-output>.tissue/`.

Rows without a tissue label participate in annotation construction only. Each
labelled row is one library, with IDs such as `tissue1` retained across label
changes. Multiple rows may share a tissue name, but may not reuse the same input
file. Expression tables use the final annotation's gene IDs; `brain` identifies
the input tissue and does not imply every predicted gene is brain-expressed.
A single sampled tissue supports expression levels and detection labels; Tau
and tissue enrichment require comparisons with other tissues.

`isoseq`, `bam_isoseq`, and the long-read part of `mix`/`bam_mix` may include
collapsed transcripts. Their inline tissue labels therefore provide structural
support only. For expression from uncollapsed long reads, use the standalone
sample sheet with explicit `data_type=long`, described below.

## Reuse an existing annotation (optional)

For an already completed GFF3/GTF, `python -m oriongeno tissue-annotate` provides
the same reports as a standalone CPU command. It preserves gene IDs and does not
modify the input annotation. Supply a separate sample sheet for this use case.

### Input and pairing

Supply the matching uncompressed genome FASTA, final annotation with explicit
exon records, and a tab-separated sheet. Relative sample paths resolve from the
sheet's directory. A UTF-8 BOM, empty lines, and comment lines beginning with `#`
are accepted. Start with [the two-column template](../examples/tissue_annotation/samples.tsv).

```tsv
sample_path	tissue
/data/brain_1_R1.fastq.gz	brain
/data/brain_1_R2.fastq.gz	brain
/data/brain_2_R1.fastq.gz	brain
/data/brain_2_R2.fastq.gz	brain
/data/liver_1_R1.fastq.gz	liver
/data/liver_1_R2.fastq.gz	liver
/data/heart_1_R1.fastq.gz	heart
/data/heart_1_R2.fastq.gz	heart
```

These are four paired libraries, not eight samples. Terminal `_R1/_R2`,
`.R1/.R2`, `_1/_2`, and Illumina `_R1_001/_R2_001` patterns are recognized.
Pair members must have the same directory, remaining filename, tissue and metadata.
Missing or ambiguous mates, duplicate paths, and conflicting labels are errors.
A short-read FASTQ without a mate suffix is treated as single-end, not interleaved.
BAM paths are also accepted and must have the complete reference sequence dictionary.

Optional columns:

| Column | Values and interpretation |
| --- | --- |
| `data_type` | `short` (default), `long` (uncollapsed RNA reads), `isoform` (consensus/assembled transcripts; structure only) |
| `library_id` | Explicit identity shared by paired files; sharing it across multiple paired lanes or sorted BAMs combines technical lanes before quantification |
| `strandedness` | `unstranded`, `forward`, `reverse`; overrides the CLI default for short reads |

Only assign the same `library_id` to technical runs of the same library. Different
animals or independent tissue pools must remain separate. The program does not
infer biological replication from names, run IDs or BioSample accessions. Without
`library_id`, each pair/file is one library; lane names are not automatically
collapsed. Commas in input paths are rejected because HISAT2 uses them as separators.

### Run

The annotation runtime already supplies `samtools`, `stringtie`, `hisat2`,
`hisat2-build`, and `minimap2`. Only tools needed by the supplied data are required:
BAM-only expression analysis needs samtools and StringTie. The Python module
uses the standard library and existing OrionGeno helpers, with no GPU/checkpoint.

```bash
python -m oriongeno tissue-annotate \
  --genome /data/genome.fna \
  --annotation /data/results/oriongeno_evidence.merged.gff \
  --samples /data/samples.tsv \
  --output-dir /data/results/tissue \
  --threads 8 --dry-run
```

Remove `--dry-run` to execute. Dry-run validates file presence and pairing and
prints the resolved library plan; annotation, assembly and tool validation occur
in the execution run. If available, pass `--hisat2-index /data/index/genome` to
reuse the original eight-component index for the exact same assembly. Otherwise
the module builds one inside the output directory. The default intron limit is
at least 500 kb and long enough for the annotation's largest intron;
`--max-intron` can override it without truncating known reference introns.

Use a dedicated output directory outside the input files. A new nonempty directory
is rejected; an existing module run can be resumed. Completed alignment and
quantification stages are cached by commands, versions of the tools used by that stage, and input/output
path, size and modification time. Large reads/genome files are not fully hashed;
do not replace them while preserving their size and timestamp. Annotation and
sample-sheet SHA-256 hashes are recorded in the final manifest. One process may
write each output directory at a time. Changing expression thresholds reuses
the expensive stages. Results are staged before publication; the manifest is
published last and its output hashes identify a complete result set.

### Long reads

Use the same sheet, adding `data_type` where needed:

```tsv
sample_path	tissue	data_type
/data/brain_R1.fq.gz	brain	short
/data/brain_R2.fq.gz	brain	short
/data/brain.flnc.fastq.gz	brain	long
/data/brain.polished_isoforms.fasta	brain	isoform
```

Uncollapsed long RNA reads use minimap2 spliced alignment and StringTie `-L -e`.
Use `--long-read-preset splice:hq` (default) for accurate cDNA, or `splice` for
noisier reads. Provided long BAMs are accepted with `data_type=long`.
Long-read TPM and labels are a separate `long_read` assay; they are never averaged
with short-read TPM. One long-read tissue cannot establish tissue enrichment or Tau.

Polished Iso-Seq isoforms, collapsed transcript FASTA and assemblies use
`data_type=isoform`. They supply structural support, never TPM or molecular counts.
Use this type for collapsed transcript sequences. A support-only run produces the
gene support table and header-only expression tables.

For raw and consensus long-read inputs, the support table counts primary,
MAPQ >= 20, strand-resolved alignment records matching an entire annotated intron
chain. Shorter fragments from separate records are never combined into a chain.
Single-exon support is a separate >=80% reciprocal span-overlap category.
Transcript ends, molecule counts and tissue exclusivity are not established by
these record counts. Strand-ambiguous records are excluded.

## Expression rules and outputs

Short reads use HISAT2 followed by StringTie `-e -G` on one fixed reference GTF.
All genes remain in the reports. Genes without complete explicit exon models and
genes absent from StringTie's gene abundance report have `NA`, not invented zeroes.
An explicit zero in a successful abundance report remains zero. A failed tool
stops the run instead of generating absence labels.
A library with no positive quantifiable reference expression also stops the run;
an empty or entirely uninformative alignment must not imply that every gene is absent.

Within each assay and tissue, library TPM values are averaged with equal library
weight. Each tissue then contributes one value to specificity calculations,
regardless of how many libraries it has. Reports also retain median, sample SD,
number of quantified libraries and number detected. Unquantifiable members make
that tissue's summary `NA`; any missing tissue blocks the gene-wide specificity call.

Default configurable rules:

- `TPM < 1`: `not_detected`; `1 <= TPM < 5`: `low`; otherwise `expressed`.
- `enriched`: tissue mean TPM >= 5 and >=4 times every other tissue, with a
  denominator floor of the detection threshold. If the comparator is below
  detection, the fold is explicitly flagged as a lower bound, never infinity.
- Tau uses `x = log1p(mean_TPM)`, then `sum(1 - x/max(x)) / (n_tissues - 1)`.
  Tau is `NA` for one tissue, missing tissue estimates, or all tissues below detection.
- Classification is descriptive, within the sampled tissue panel. The label
  evidence level is `descriptive_replicates_unverified`; no p-value or FDR is inferred.

These are **HPA-inspired rules on StringTie TPM**, not a reproduction of HPA nTPM
normalization or its full group-enriched/enhanced classifier. Raw sample TPM is
retained. Do not mix projects, developmental stages, treatments or incompatible
library protocols as if normalization removed those confounders. Use separate
sample sheets for biologically comparable tissue panels or state comparisons.
`not_detected` means below the configured expression cutoff, not gene absence.

| File | Content |
| --- | --- |
| `samples.resolved.tsv` | Auditable pairing, library identity, type, protocol and source paths |
| `gene_sample_expression.tsv` | Every gene's TPM and quantification status in each expression library |
| `gene_tissue_expression.tsv` | Every gene × tissue × assay: mean/median/SD TPM, detection, label and fold |
| `gene_tissue_summary.tsv` | Gene-wide class, enriched tissue, Tau, fold vs second tissue, panel and confidence |
| `gene_long_read_support.tsv` | Every gene × long-read library: chain/overlap evidence, including zero support |
| `tissue_annotation.manifest.json` | Rules, inputs, tools, parameters, limitations and result hashes |
| `work/` | Reference GTF, sorted alignments, per-library quantification, logs and stage checkpoints |

For mean TPM `[50, 2, 0.2]` in brain/liver/heart, the descriptive labels are
`brain: enriched; liver: low; heart: not_detected`, the brain/second-tissue fold
is 25, and log1p Tau is approximately 0.837107. Linear-scale Tau would differ;
the transform is therefore always exported. Reported library counts are not
biological sample-size estimates.

Methods references: [HPA specificity](https://www.proteinatlas.org/humanproteome/tissue/tissue%2Bspecific),
[HPA Tau transform](https://www.proteinatlas.org/humanproteome/evolutionary/method),
[StringTie estimation mode](https://ccb.jhu.edu/software/stringtie/index.shtml?t=manual),
[TAGADA assembly/quantification design](https://pmc.ncbi.nlm.nih.gov/articles/PMC10578202/).

Single-exon long-read support queries use an interval index before applying the
same reciprocal-overlap threshold. This avoids rescanning all same-strand models
for every read and preserves the existing support definition.
