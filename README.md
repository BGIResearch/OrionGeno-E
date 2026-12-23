<h1 align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/figures/oriongeno-e-logo-dark.png">
    <img src="docs/figures/oriongeno-e-logo.png" width="152" alt="">
  </picture><br>
  OrionGeno-E
</h1>

<p align="center">
  <strong>Eukaryotic genome annotation with RNA and protein evidence</strong>
</p>

<p align="center">
  <a href="#quick-start">Quick start</a>&nbsp;·
  <a href="docs/quickstart.zh-CN.md">中文入门</a>&nbsp;·
  <a href="#benchmark">Benchmark</a>&nbsp;·
  <a href="docs/README.md">Guides</a>&nbsp;·
  <a href="CHANGELOG.md#v110">v1.1.0</a>&nbsp;·
  <a href="#license">License</a>
</p>

**OrionGeno-E** combines predictions from genome sequence with RNA and protein
evidence to annotate genes, transcripts and coding regions in eukaryotic
genomes. The final GFF3 records the sources of each transcript and can also
include [tissue labels](docs/tissue-annotation.md) from RNA libraries.

## Quick start

**First time here?** Try the small CPU example below. It includes all the data.
If you have your own files, pick **one** route.

| I have… | Start here |
| --- | --- |
| No data yet | [Try the CPU example](#try-the-cpu-example) |
| A genome, RNA reads, proteins and an OrionGeno checkpoint | [Annotate a new assembly](#annotate-a-new-assembly) |
| A genome, OrionGeno predictions, RNA data and proteins | [Reuse predictions on a CPU](workflow/README.md#reuse-annotations) |
| Two annotation files for the same genome | [Merge existing annotations](#merge-existing-annotations) |
| Predictions from AUGUSTUS, BRAKER or another tool | [Add external predictions](#add-external-predictions) |

### Try the CPU example

Open a Linux terminal with Git and Conda available. Choose a directory
whose path contains no spaces. Run these commands in order.

```bash
git clone https://github.com/BGIResearch/OrionGeno-E.git
cd OrionGeno-E
conda env create -f examples/bam_protein/environment.yml
conda activate oriongeno-demo
python examples/bam_protein/run_demo.py --cores 4
```

Look for **`Demo completed`** followed by the path to your GFF. The example
uses a small region of the *Arabidopsis* genome and precomputed predictions.
To count the genes it found, run this in the same terminal.

```bash
gff=outputs/bam_protein_demo/results/oriongeno_evidence.merged.gff
awk -F '\t' '$3=="gene" {n++} END {print n+0,"genes"}' "$gff"
```

The count should be positive. Tool versions can change the exact number.
You can also [use your own BAM and proteins](examples/bam_protein/README.md#test-your-own-bam-and-proteins).

### Annotate a new assembly

Only sequence prediction needs an NVIDIA GPU. OrionGeno-E v1.1.0 uses
[OrionGeno v1.0.2 prediction weights](docs/model-inputs.md#sequence-prediction-checkpoint).
The merge models are included in this repository.

1. [Install the GPU environment](docs/installation.md#environment).
2. [Download the checkpoint for your species group](docs/model-inputs.md#download-a-checkpoint).
3. [List your RNA libraries](docs/input-formats.md#rna-manifest-modes).
   For example, `/data/reads.bam bam brain` labels one library as brain.
4. [Set your paths and run the workflow](workflow/README.md#configure-and-launch).
   Keep the defaults for your first run. Snakemake runs the steps in order.

Missing evidence? Preview available [RNA reads](docs/rna-search.md) or
[related proteins](docs/protein-search.md) before downloading them.

### Merge existing annotations

Use a CPU for an OrionGeno annotation and an evidence annotation. From the
cloned repository, run the following in a Python 3.10+ environment.
Replace the three `/data/` paths with files from the same genome assembly.

```bash
python -m pip install .
python -m oriongeno evidence-merge --mode Original \
  --oriongeno /data/oriongeno.gff3 \
  --evidence /data/evidence.gff3 \
  --genome /data/genome.fna \
  --output results/merged.gff3
```

The genome lets OrionGeno-E check sequence names and coordinates.
[See the merge guide](docs/evidence-merge-guide.md#original) for other options.

<a id="4-add-external-predictions"></a>

### Add external predictions

Run the predictor on the same assembly. Add its GFF3 or GTF to your
[workflow configuration](docs/candidate-processing.md#enable-the-option)
before starting Snakemake. Give each predictor its own label.

## Read your results

Start with **`results/oriongeno_evidence.merged.gff`** inside the workflow run
directory. With RNA tissue labels, you also get `oriongeno_evidence.merged.global.gff`
for comparison. The two files share alignments and assemblies.

| Where to look | How to read it |
| --- | --- |
| Column 2 on an `mRNA` row | `Evidence,OrionGeno` means both sources contributed to that transcript. |
| Column 9 on a supported transcript | `tissue=brain;tissue_support=4/5` means four of five brain libraries support its structure. |
| `gene_tissue_expression.tsv` in the primary GFF’s `.tissue/` directory | Look up gene expression by tissue. |

The final annotation keeps [one transcript per exact CDS chain](docs/evidence-merge-guide.md#one-transcript-per-cds-chain).
This reduces duplicate coding models but removes alternative UTR structures
from the final GFF. Keep the merged RNA GTF for studies of UTR diversity.

[Export protein and transcript FASTA files](docs/outputs.md#export-final-sequences)
from the merged GFF. If a run stops, see [how to resume](workflow/README.md#resume-and-inspect-failures).

## Choose a merge mode

Leave **Nonlinear** selected for a normal workflow run. Use **Original**
for the two-file merge above. **Linear** provides an alternative statistical
model for comparison. [Compare the three modes](docs/evidence-merge-guide.md).

## Run individual stages

The command is `oriongeno`. See the [command list](oriongeno/README.md)
for individual steps and the [parameter guide](docs/oriongeno-parameter-guide.md)
for prediction settings.

## Features

- [RNA and protein evidence, optional CDS and assembled transcripts](docs/input-formats.md)
- [Single- and multi-GPU prediction](docs/oriongeno-parameter-guide.md#sequence-prediction)
- [Optional tissue labels and expression reports](docs/tissue-annotation.md)
- [Pseudogene review](docs/pseudogene-candidates.md) and [project-specific merge models](docs/project-training.md)

## Benchmark

The figure compares **gene-level precision and sensitivity** across 19 species.
Six methods have results for all 19 species. EGAPx (teal plus signs) has
results for 13. Asterisks mark the six species used to train the OrionGeno-E
merge classifier.

![Gene-level precision versus sensitivity by species, with red triangles for OrionGeno-E and teal plus signs for EGAPx](docs/figures/benchmark-gene-by-species.png)

[Full-size figure](docs/figures/benchmark-gene-by-species.png) ·
[Benchmark results](docs/benchmark.md) ·
[Per-species scores (CSV)](docs/benchmark-data/benchmark.csv)

## Documentation

[All guides](docs/README.md) · [How the workflow works](docs/pipeline-overview.md) ·
[Output files](docs/outputs.md) · [Assess an annotation](docs/assessment.md) ·
[Release notes](CHANGELOG.md)

## License

OrionGeno-E is distributed under the [OrionGeno End-User License Agreement](LICENSE)
for academic and non-commercial use. Commercial use requires prior written
authorization from BGI-Research.
