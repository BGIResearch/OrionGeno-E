# Input formats

For a first run, find your genome FASTA, RNA files and related proteins.
Use a [checkpoint or a prediction GFF](model-inputs.md) for the same genome.
[Copy the five-path configuration](../workflow/README.md#2-set-five-paths) once
you have written the RNA list.

## Genome and annotations

| Input | Format and requirement |
| --- | --- |
| Genome | FASTA with unique sequence identifiers; use one assembly throughout the run. |
| Sequence checkpoint | Compatible OrionGeno checkpoint directory; see [model inputs](model-inputs.md). |
| RNA manifest | Text file with one library per line. |
| Homologous proteins | Protein FASTA, preferably from related species. |
| Existing prediction or evidence annotation | GFF/GFF3 or GTF with transcript relationships and matching contig identifiers. |
| Optional CDS evidence | CDS-bearing GFF/GTF annotation through `external_evidence.cds`. |

The external-evidence branch requires at least one RNA manifest or EST input.
Proteins are strongly recommended for coding-model construction and repair.
If both `external_evidence.proteins` and `.cds` are empty, the evidence branch
uses SwissProt as its protein source. Supply `external_evidence.swissprot` for a
local copy; otherwise the workflow downloads it. Functional annotation also
uses SwissProt and downloads it when no local copy is configured.

Use absolute input paths to avoid ambiguity between launch and working directories.
Avoid whitespace in manifest paths.

## RNA manifest modes

Create a plain text file named `rnaseq.list` with no header. For each library,
write the path or paths, then a type tag and an optional tissue name.
Use spaces between fields. Pick a row below and replace filenames with
absolute paths. A paired-end library occupies one line.

| Input type | Manifest line |
| --- | --- |
| Paired short reads | `read_1.fastq.gz read_2.fastq.gz fastq` |
| Single short reads | `reads.fastq.gz fastq` |
| Short reads in FASTA | `reads.fasta fasta` or `read_1.fasta read_2.fasta fasta` |
| Short-read alignment | `short.bam bam` |
| Long-read transcript sequences | `transcripts.fasta isoseq` |
| Long-read alignment | `long.bam bam_isoseq` |
| Paired short reads plus long reads | `read_1.fastq.gz read_2.fastq.gz long.fasta mix` |
| Short and long alignments | `short.bam long.bam bam_mix` |

**Add the last column to compare tissues.** In this example, `brain`,
`liver` and `heart` are labels you choose. With at least one label, the
workflow produces [two GFFs with tissue support](tissue-annotation.md#transcript-support-by-tissue).

```text
/data/brain_R1.fastq.gz /data/brain_R2.fastq.gz fastq brain
/data/liver_R1.fastq.gz /data/liver_R2.fastq.gz fastq liver
/data/heart.fastq.gz fastq heart
```

Each row is one library; both mates share its tissue label. Labels are single
whitespace-delimited fields, so use underscores for multiword names. Unlabelled
rows still contribute to the global transcript support count. Labelled rows
also count toward the [20% support cutoff within each tissue](tissue-annotation.md#transcript-support-by-tissue).
After annotation, the workflow reuses the labelled BAM alignments to produce
[gene-level tissue expression tables](tissue-annotation.md).

Provided BAMs undergo `samtools quickcheck` and genome sequence-dictionary checks
before sorting and StringTie assembly. Unknown contigs or conflicting lengths
fail validation. The optional [`bam_preflight` target](../workflow/README.md#configure-and-launch)
runs these checks separately. A BAM index is not required. Set
`external_evidence.bam_require_complete_dictionary: true` if every genome contig
must appear in each BAM header.

## Prepare paired-end inputs with the helper

```text
data/my_species/
  genome.fna
  rna_short_reads/
    sample1_1.fastq.gz
    sample1_2.fastq.gz
  protein_closest_relatives/
    species_a.faa
    species_b.faa
```

```bash
bash workflow/prepare_evidence_inputs.sh data/my_species
```

The helper writes `data/my_species/oriongeno_evidence_rnaseq.list` and
`data/my_species/protein_closest_relatives.faa`. Set `external_evidence.rnaseq_list`
and `external_evidence.proteins` to their absolute paths. For BAM or mixed modes,
create the manifest directly.

The helper pairs only `*_1.fastq.gz` with `*_2.fastq.gz` and concatenates `.faa`
or `.faa.gz` files found recursively under `protein_closest_relatives/`.

## Additional evidence

The [complete configuration](../workflow/config/evidence_merge.yaml) also exposes
`est`, `swissprot`, `mito_contigs`, and `extra_gff`. Additional merge annotations
and RNA/protein alignment inputs are described in the [merge guide](evidence-merge-guide.md).
