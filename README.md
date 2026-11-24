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
  <a href="#4-add-external-predictions">Other <em>ab initio</em> predictors</a>&nbsp;·
  <a href="#benchmark">Benchmark</a>&nbsp;·
  <a href="#documentation">Documentation</a>&nbsp;·
  <a href="CHANGELOG.md#v108">v1.0.8</a>&nbsp;·
  <a href="#license">License</a>
</p>

**OrionGeno-E** combines OrionGeno predictions with RNA and protein evidence to
annotate genes, transcripts and coding sequences. You can include
[GFF3 or GTF predictions from other tools](#4-add-external-predictions) such as
**AUGUSTUS** and **BRAKER**, and trace each retained transcript to its sources.

The Snakemake workflow accepts short and long RNA reads, alignments, assembled
transcripts, homologous proteins and optional CDS evidence.

## Quick start

| What do you have? | Start here | Runtime |
| --- | --- | --- |
| No input files yet | [1. Try the bundled example](#1-try-the-cpu-example) | CPU |
| Genome, checkpoint and RNA or EST evidence | [2. Annotate a new assembly](#2-annotate-a-new-assembly) | NVIDIA GPU |
| OrionGeno and evidence annotations | [3. Merge existing annotations](#3-merge-existing-annotations) | CPU |
| Additional predictions in GFF3 or GTF | [4. Add external predictions](#4-add-external-predictions) | CPU or NVIDIA GPU |

Only the OrionGeno sequence prediction step requires an NVIDIA GPU.
Clone the repository and run the examples from its root on Linux.

```bash
git clone https://github.com/BGIResearch/OrionGeno-E.git
cd OrionGeno-E
```

### 1. Try the CPU example

The bundled *Arabidopsis thaliana* example includes a genome fragment, a BAM
file, proteins and precomputed predictions. It runs without a checkpoint.

```bash
mamba env create -f examples/bam_protein/environment.yml
conda activate oriongeno-demo
python examples/bam_protein/run_demo.py --cores 4
```

Use `conda env create` if Mamba is unavailable. The example processes the BAM
and protein evidence and runs a Nonlinear merge. The merged GFF is
`outputs/bam_protein_demo/results/oriongeno_evidence.merged.gff`.
See the [demo guide](examples/bam_protein/README.md) for the expected outputs and
the command to reuse predictions with your own BAM and proteins.

### 2. Annotate a new assembly

For **OrionGeno-E v1.0.8**, use the [OrionGeno v1.0.2 weights on Hugging Face](https://huggingface.co/BGI-Research/OrionGeno/tree/main/checkpoints/v1.0.2).
Choose the [checkpoint folder for your species group](docs/model-inputs.md#sequence-prediction-checkpoint).

Install the [GPU runtime](docs/installation.md). The supplied environment targets Linux
x86-64, Python 3.10, PyTorch 2.7.0, and CUDA 12.6.

```bash
mamba env create -f environment.min.yml
conda activate oriongeno
python -m pip install --no-cache-dir --no-deps -r requirements.native-cu126.txt
python -m pip install .
```

From the repository root, download just the checkpoint you need. Replace
`Angiosperm` (flowering plants) with your group's folder name.

```bash
weights=checkpoints/v1.0.2/Angiosperm
hf download BGI-Research/OrionGeno --include "$weights/*" --local-dir .
printf 'checkpoint: "%s"\n' "$PWD/$weights"
```

Prepare a whitespace-delimited RNA list with one library per line. Put paired
reads on the same line and add an optional tissue name after the type tag:

```text
/data/brain_R1.fastq.gz /data/brain_R2.fastq.gz fastq brain
/data/liver_R1.fastq.gz /data/liver_R2.fastq.gz fastq liver
/data/heart.bam bam heart
```

Copy the [minimal RNA configuration](workflow/config/evidence_merge.minimal.yaml).

```bash
cp workflow/config/evidence_merge.minimal.yaml workflow/config/evidence_merge.local.yaml
```

In the local copy, replace the top-level `checkpoint` line with the line
printed above. It points to the folder containing `config.json` and
`pytorch_model.bin`. Set `external_evidence.rnaseq_list` to your RNA list.
Give each assembly its own absolute `base_dir`. For
assembled transcript or EST input, copy the
[EST configuration](workflow/config/evidence_merge.est.minimal.yaml), which
clears the inherited RNA manifest, to the same local filename. With no local
homolog FASTA or CDS input,
set `external_evidence.proteins: ""` to use SwissProt. See the
[input guide](docs/input-formats.md) for the manifest formats and offline inputs.

If you also have predictions from another tool, [add them to the same configuration](#4-add-external-predictions)
before launching Snakemake.

After editing the configuration, run the whole workflow from the repository root:

```bash
snakemake -s workflow/Snakefile \
  --configfile workflow/config/evidence_merge.local.yaml --cores 8
```

This command runs prediction, evidence processing, annotation merging, and tissue
expression analysis for labelled RNA libraries. It reuses the RNA alignments and
quantifies the final gene models automatically; no separate tissue command or
sample sheet is needed. Rows without a tissue name still contribute to annotation.

The final GFF is `results/oriongeno_evidence.merged.gff` under `base_dir`.
Its `.provenance.tsv` and `.run_manifest.json` record transcript sources and
input fingerprints.
With tissue labels, `results/oriongeno_evidence.merged.gff.tissue/` also contains
gene expression and tissue summary tables linked by the final gene IDs. See
[tissue annotation](docs/tissue-annotation.md) for the labels and output files.
Check `logs/failure_diagnostics.md` and the rule logs after
a failed job. See the [output reference](docs/outputs.md) for final protein and
transcript export.

Input BAMs are checked automatically before sorting. To preview the job graph,
add `-n`. To resume interrupted jobs with incomplete outputs, add
`--rerun-incomplete --show-failed-logs`; completed products are reused.

### 3. Merge existing annotations

For two annotations of the same assembly, use the standalone Original merge.
Include the assembly FASTA when available to verify sequence names and
coordinates for both annotations.

```bash
python -m pip install .

python -m oriongeno evidence-merge --mode Original \
  --oriongeno /absolute/path/oriongeno.gff3 \
  --evidence /absolute/path/evidence.gff3 \
  --genome /absolute/path/genome.fna \
  --output results/merged.gff3
```

You can omit `--genome` if the FASTA is unavailable and the inputs share
sequence names. For Snakemake, use the
[merge-only configuration](workflow/config/evidence_merge.reuse.minimal.yaml).
The [workflow guide](workflow/README.md#reuse-annotations) also covers reusing
one branch and running the other.

### 4. Add external predictions

Run the other *ab initio* predictor separately and add its **GFF3 or GTF output**
as a candidate source. Include transcript, exon and CDS relationships on the
same assembly with matching contig names and coordinates. Keep the primary
OrionGeno prediction separate so each tool retains its own source label.

Start with the [workflow configuration in step 2](#2-annotate-a-new-assembly).
Keep the genome and evidence inputs. Add the following block to
`workflow/config/evidence_merge.local.yaml`, or edit the existing
`evidence_merge` block. Keep one entry per file and give each source a unique label.

```yaml
evidence_merge:
  mode: Nonlinear
  candidate_processing: full
  candidate_annotations:
    - label: AUGUSTUS
      path: /data/target/augustus.gff3
    - label: BRAKER
      path: /data/target/braker.gtf
```

**If you already have an OrionGeno GFF**, add these top-level settings
outside `evidence_merge`. This skips GPU prediction and removes the need for
a checkpoint. Otherwise, keep the checkpoint from step 2.

```yaml
enable_oriongeno_prediction: false
oriongeno_gff: /data/target/oriongeno.gff3
```

Keep the evidence workflow and splice QC enabled so Snakemake can prepare
the required features. Replace the example paths, then run from the repository root.

```bash
snakemake -s workflow/Snakefile \
  --configfile workflow/config/evidence_merge.local.yaml --cores 8
```

| `candidate_processing` | How external predictions are handled |
| --- | --- |
| `rules` (default) | Candidates must meet the structural support rules. |
| `full` | Candidates undergo the same coding checks, evidence-guided repair and model selection as OrionGeno predictions. |

Both options require **Linear** or **Nonlinear**. **Original** accepts only
the two annotations in step 3. To see which candidates were retained, check
`source_label`, `transcript_id` and `selected` in
`results/oriongeno_evidence.merged.gff.decision.tsv` under `base_dir`.

For a [standalone learned merge](docs/evidence-merge-guide.md#linear-and-nonlinear),
repeat `--candidate-annotation LABEL=PATH` for each file. To use
`--candidate-processing full`, supply a matching feature table and completion
manifest prepared with the same candidates and settings. See the
[external prediction guide](docs/candidate-processing.md) for details.

## Choose a merge mode

| Mode | How it merges | When to use it |
| --- | --- | --- |
| **Original** | Applies structural rules, uses evidence UTRs when CDS structures match, and rebuilds gene loci. | Merge existing annotations while preserving their input CDS structures. |
| **Linear** | Uses logistic regression to select eligible OrionGeno candidates whose CDS structures lack an exact match in the evidence annotation. | Compare a linear selector with Nonlinear under the same evidence and merge rules. |
| **Nonlinear** | Uses histogram gradient boosting to select candidates from the same eligible set. | Run the standard evidence-aware annotation workflow. |

The full Snakemake workflow defaults to **Nonlinear**. Set `evidence_merge.mode`
to change it. The standalone `oriongeno evidence-merge` command defaults to
**Original**. In Snakemake, Linear and Nonlinear automatically use their
packaged models, enable coding QC, and generate the required feature table and
manifest from the current inputs. See the [merge guide](docs/evidence-merge-guide.md)
for candidate eligibility and standalone examples.

## Run individual stages

`OrionGeno` is the sequence predictor behind OrionGeno-E. The Python package
and command-line tool are both named `oriongeno`. For standalone prediction,
pass the [checkpoint folder from step 2](#2-annotate-a-new-assembly) to
`--checkpoint`. This example uses the flowering plant weights.

```bash
python -m oriongeno multi \
  --genome genome.fna --checkpoint checkpoints/v1.0.2/Angiosperm \
  --output results/oriongeno.gff3 --devices auto
```

Use `--help` with a command for its full interface. See the
[parameter guide](docs/oriongeno-parameter-guide.md) and [workflow guide](workflow/README.md).

## v1.0.8 changes

Column 2 of the merged GFF now lists the sources of each gene and transcript.
For example, when OrionGeno supplies the CDS and RNA evidence supplies the
UTRs, the transcript shows `Evidence,OrionGeno`. The CDS keeps `OrionGeno`
and the UTRs show `Evidence`. A second transcript from OrionGeno alone keeps
`OrionGeno`, even within the same gene.

The workflow also supports [tissue expression profiles](docs/tissue-annotation.md)
and resumable prediction windows. See the [output guide](docs/outputs.md#read-annotation-provenance)
for source labels and the [changelog](CHANGELOG.md#v108) for the full release notes.

<details>
<summary>v1.0.7 pseudogene classification and input requirements</summary>

- Apply one pseudogene admission policy to legacy and newly discovered candidates.
- Require independent genomic DNA support for formal pseudogene labels.
- Protect coding loci using local and external CDS blocks and intact protein projections.
- Validate independent genomic DNA BAMs against the assembly, including sort
  order and index usability.
- Use per-contig translation tables for pseudogene detection and resolve tied
  protein projections consistently.
- Record external CDS protection and BAM validation in the pseudogene catalog
  manifest and link it from the final merge manifest.

Configure the input paths in
[`evidence_merge.minimal.yaml`](workflow/config/evidence_merge.minimal.yaml).
The final merged GFF includes supported protein-coding genes and lncRNAs.
For formal pseudogene labels, set `external_evidence.pseudogene_dna_bam` to a
coordinate-sorted BAM of independently sequenced genomic DNA aligned to the
input assembly. Provide a `.bai` or `.csi` index. Set
`external_evidence.pseudogene.genetic_codes` to assign translation tables by
contig ID, for example `{chrM: 2}` for a vertebrate mitochondrial contig named
`chrM`. Detected mitochondrial contigs require an explicit table to enter
pseudogene discovery.
See the [pseudogene guide](docs/pseudogene-candidates.md) for the admission rules and outputs.

</details>

## Features

- Predict gene structures from a genome FASTA using a supplied OrionGeno checkpoint.
- Run prediction on one or multiple NVIDIA GPUs.
- Build evidence-derived annotations from RNA reads or BAMs and protein sequences.
- Reuse existing prediction and evidence annotations.
- Combine annotations with **Original**, **Linear**, or **Nonlinear** merging.
- [Include predictions from other tools](#4-add-external-predictions) and track their sources.
- Optionally [train and update project-specific merge models](docs/project-training.md)
  from annotated assemblies for pangenome annotation.
- Export annotations with transcript provenance and input fingerprints.
- Assess annotations against a reference or with BUSCO using the supplied utilities.

## Benchmark

The benchmark compares six methods across 20 species: OrionGeno-E 1.0.6,
OrionGeno 1.0.2, EviANN 2.0.7, BRAKER4 0.6.0-beta, ANNEVO 2.3.3, and
Tiberius 2.0.7. See the [benchmark results](docs/benchmark.md) for tables
and clade-specific checkpoints.

![Mean precision and sensitivity across 20 species at the gene, CDS chain, and transcript levels](docs/figures/benchmark-overview.svg)

[View the overview as SVG](docs/figures/benchmark-overview.svg).

<details>
<summary>View gene-level results for all 20 species</summary>

![Gene-level precision and sensitivity for six annotation methods across 20 species](docs/figures/benchmark-gene-by-species.svg)

[View the species-level figure as SVG](docs/figures/benchmark-gene-by-species.svg).

</details>

<details>
<summary>View CDS chain-level results for all 20 species</summary>

![CDS chain-level precision and sensitivity for six annotation methods across 20 species](docs/figures/benchmark-cds-by-species.svg)

[View the CDS chain-level figure as SVG](docs/figures/benchmark-cds-by-species.svg).

</details>

<details>
<summary>View transcript-level results for all 20 species</summary>

![Transcript-level precision and sensitivity for six annotation methods across 20 species](docs/figures/benchmark-transcript-by-species.svg)

[View the transcript-level figure as SVG](docs/figures/benchmark-transcript-by-species.svg).

</details>

## Documentation

| Topic | Guides |
| --- | --- |
| Getting started | [Overview](docs/pipeline-overview.md) · [Installation](docs/installation.md) · [Model inputs](docs/model-inputs.md) |
| Preparing a run | [Input formats](docs/input-formats.md) · [Workflow](workflow/README.md) · [Parameters](docs/oriongeno-parameter-guide.md) |
| Combining predictions | [External predictions](docs/candidate-processing.md) · [Merge modes](docs/evidence-merge-guide.md) · [Project training](docs/project-training.md) |
| Interpreting results | [Output files](docs/outputs.md) · [Tissue expression](docs/tissue-annotation.md) · [Assessment](docs/assessment.md) |
| Reference | [All documentation](docs/README.md) · [Development tests](tests/README.md) |

## License

OrionGeno-E is distributed under the [OrionGeno End-User License Agreement](LICENSE)
for academic and non-commercial use. Commercial use requires prior written
authorization from BGI-Research.
