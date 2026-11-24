# OrionGeno-E v1.0.7

**Eukaryotic genome annotation from DNA sequence, RNA evidence, and homologous proteins.**

OrionGeno-E combines the OrionGeno sequence predictor with an external-evidence
annotation workflow to produce gene, transcript, and coding-sequence annotations.
It supports short and long RNA reads, existing RNA alignments, homologous protein
sequences, and optional CDS evidence. Snakemake coordinates prediction, evidence
processing, and annotation merging.

`OrionGeno-E` is the complete workflow; `OrionGeno` is the sequence predictor,
Python package, and command-line tool.

## Quick start

Clone the repository and run the examples from the checkout.

```bash
git clone https://github.com/BGIResearch/OrionGeno-E.git
cd OrionGeno-E
```

Choose the path that matches your inputs.

| Goal | Inputs | Runtime |
| --- | --- | --- |
| [Try the bundled example](#1-try-the-cpu-example) | Included Arabidopsis genome, BAM, proteins, and predictions | Linux CPU |
| [Annotate a new assembly](#2-annotate-a-new-assembly) | Genome FASTA, compatible OrionGeno checkpoint, RNA or EST evidence, and optionally homologous proteins | Linux x86-64 and NVIDIA GPU |
| [Merge two existing annotations](#3-merge-existing-annotations) | OrionGeno and evidence GFF/GTF for the same assembly | CPU |
| [Add tissue expression labels](docs/tissue-annotation.md) | Final annotation, matching genome, and two-column RNA sample sheet | Linux CPU |

### 1. Try the CPU example

```bash
mamba env create -f examples/bam_protein/environment.yml
conda activate oriongeno-demo
python examples/bam_protein/run_demo.py --cores 4
```

Use `conda env create` if Mamba is unavailable. All inputs are included. The
example reuses OrionGeno predictions and runs BAM/protein evidence processing
and Nonlinear merging. The merged GFF is
`outputs/bam_protein_demo/results/oriongeno_evidence.merged.gff`.
See the [demo guide](examples/bam_protein/README.md) for the expected outputs and
the command to reuse predictions with your own BAM and proteins.

### 2. Annotate a new assembly

Prepare a [compatible OrionGeno checkpoint](docs/model-inputs.md) and install the
[GPU runtime](docs/installation.md). The supplied environment targets Linux
x86-64, Python 3.10, PyTorch 2.7.0, and CUDA 12.6.

```bash
mamba env create -f environment.min.yml
conda activate oriongeno
python -m pip install --no-cache-dir --no-deps -r requirements.native-cu126.txt
python -m pip install .
```

Prepare a whitespace-delimited RNA manifest with one sample per line. For
example, these lines supply paired reads and a previously aligned RNA BAM.

```text
/absolute/path/sample1_1.fastq.gz /absolute/path/sample1_2.fastq.gz fastq
/absolute/path/sample2.bam bam
```

Copy the [minimal RNA configuration](workflow/config/evidence_merge.minimal.yaml)
and fill in the paths. Give each assembly its own absolute `base_dir`. For
assembled transcript or EST input, copy the
[EST configuration](workflow/config/evidence_merge.est.minimal.yaml), which
clears the inherited RNA manifest, to the same local filename. With no local
homolog FASTA or CDS input,
set `external_evidence.proteins: ""` to use SwissProt. See the
[input guide](docs/input-formats.md) for the manifest formats and offline inputs.

```bash
cp workflow/config/evidence_merge.minimal.yaml workflow/config/evidence_merge.local.yaml
```

After editing the configuration, inspect the job graph with `-n`. If the
manifest lists BAMs, run `bam_preflight` without `-n` to check their integrity
and reference dictionaries before starting annotation. Both BAMs in a
`bam_mix` entry are checked.

```bash
snakemake -s workflow/Snakefile \
  --configfile workflow/config/evidence_merge.local.yaml --cores 8 -n

snakemake -s workflow/Snakefile \
  --configfile workflow/config/evidence_merge.local.yaml --cores 8 \
  --rerun-incomplete --show-failed-logs bam_preflight
```

After the checks pass, run the whole workflow. Use the same command to resume.

```bash
snakemake -s workflow/Snakefile \
  --configfile workflow/config/evidence_merge.local.yaml --cores 8 \
  --rerun-incomplete --show-failed-logs
```

The final GFF is `results/oriongeno_evidence.merged.gff` under `base_dir`.
Its `.provenance.tsv` and `.run_manifest.json` record transcript sources and
input fingerprints. Check `logs/failure_diagnostics.md` and the rule logs after
a failed job. See the [output reference](docs/outputs.md) for final protein and
transcript export.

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

Predict from sequence:

```bash
python -m oriongeno multi \
  --genome genome.fna --checkpoint /absolute/path/oriongeno_checkpoint \
  --output results/oriongeno.gff3 --devices auto
```

Use `--help` with a command for its full interface. See the
[parameter guide](docs/oriongeno-parameter-guide.md) and [workflow guide](workflow/README.md).

## v1.0.7 changes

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

See the [changelog](CHANGELOG.md) for version history.

## Features

- Predict gene structures from a genome FASTA using a supplied OrionGeno checkpoint.
- Run prediction on one or multiple NVIDIA GPUs.
- Build evidence-derived annotations from RNA reads or BAMs and protein sequences.
- Reuse existing prediction and evidence annotations.
- Combine annotations with **Original**, **Linear**, or **Nonlinear** merging.
- Optionally apply [full prediction processing](docs/candidate-processing.md) to
  external candidate annotations, preserving their sources.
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

- [Documentation index](docs/README.md)
- [Pipeline overview](docs/pipeline-overview.md)
- [Installation](docs/installation.md) and [model inputs](docs/model-inputs.md)
- [Input formats](docs/input-formats.md) and [workflow usage](workflow/README.md)
- [Parameters](docs/oriongeno-parameter-guide.md) and [evidence merging](docs/evidence-merge-guide.md)
- [Output files](docs/outputs.md) and [annotation assessment](docs/assessment.md)
- [Development tests](tests/README.md)

## License

OrionGeno-E is distributed under the [OrionGeno End-User License Agreement](LICENSE)
for academic and non-commercial use. Commercial use requires prior written
authorization from BGI-Research.
