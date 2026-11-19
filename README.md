# OrionGeno-E v1.0.7

**Eukaryotic genome annotation from DNA sequence, RNA evidence, and homologous proteins.**

OrionGeno-E combines the OrionGeno sequence predictor with an external-evidence
annotation workflow to produce gene, transcript, and coding-sequence annotations.
It supports short and long RNA reads, existing RNA alignments, homologous protein
sequences, and optional CDS evidence. Snakemake coordinates prediction, evidence
processing, and annotation merging.

`OrionGeno-E` is the complete workflow; `OrionGeno` is the sequence predictor,
Python package, and command-line tool.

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

## Installation

The supplied environment targets Linux x86-64, Python 3.10, PyTorch 2.7.0, and
CUDA 12.6. Sequence prediction requires a compatible NVIDIA GPU and a separately
provided checkpoint; sequence prediction weights are not included in the source repository.

```bash
git clone https://github.com/BGIResearch/OrionGeno-E.git
cd OrionGeno-E
mamba env create -f environment.min.yml
conda activate oriongeno
python -m pip install --no-cache-dir --no-deps -r requirements.native-cu126.txt
python -m pip install .
```

Use `conda env create` if Mamba is unavailable. See the
[installation guide](docs/installation.md) and [model inputs](docs/model-inputs.md).

## Quick start

Run these commands from the repository root with the environment activated.

### Try the bundled demo first

No data preparation is needed for the [small BAM + protein demo](examples/bam_protein/README.md).
It includes a 200 kb Arabidopsis genome region, a real RNA-seq BAM, homologous
proteins, and existing OrionGeno predictions (about 1.6 MB total). It runs the
evidence workflow and default Nonlinear merge on CPUs, without a checkpoint:

```bash
python examples/bam_protein/run_demo.py --dry-run
python examples/bam_protein/run_demo.py --cores 4
```

The demo guide also provides a lightweight CPU environment, a GPU/checkpoint
option, and commands for testing your own genome, BAM, and proteins.

### 1. Prepare your inputs

You need a genome FASTA, an OrionGeno checkpoint directory, RNA evidence, and
preferably proteins from related species. Create a whitespace-delimited RNA
manifest with one sample per line:

```text
/absolute/path/sample1_1.fastq.gz /absolute/path/sample1_2.fastq.gz fastq
/absolute/path/sample2_1.fastq.gz /absolute/path/sample2_2.fastq.gz fastq
```

Existing short-read alignments can be supplied as `/absolute/path/sample.bam bam`.
All alignments must use the same assembly and contig names as the genome.
See [input formats](docs/input-formats.md) for other modes and the input helper.

### 2. Configure the run

```bash
cp workflow/config/evidence_merge.minimal.yaml workflow/config/evidence_merge.local.yaml
```

Edit the local file with your input paths:

```yaml
base_dir: outputs
validate_input_files: true
genome: /absolute/path/genome.fna
checkpoint: /absolute/path/oriongeno_checkpoint
external_evidence:
  rnaseq_list: /absolute/path/rnaseq.list
  proteins: /absolute/path/related_species_proteins.faa
```

The workflow inherits omitted settings from the
[complete configuration](workflow/config/evidence_merge.yaml). Relative paths are
resolved against `base_dir`; a relative `base_dir` is resolved from your launch
directory. Species conditioning is optional and disabled by default.

### 3. Validate and run

```bash
snakemake -s workflow/Snakefile \
  --configfile workflow/config/evidence_merge.local.yaml --cores 8 -n

snakemake -s workflow/Snakefile \
  --configfile workflow/config/evidence_merge.local.yaml --cores 8
```

The final annotation is `outputs/results/oriongeno_evidence.merged.gff` with this
configuration. See [outputs](docs/outputs.md) for the accompanying files.

## Choose a merge mode

| Mode | Behavior |
| --- | --- |
| **Original** | Retains input structures, uses evidence UTRs for matching CDS structures, and rebuilds gene loci. |
| **Linear** | Selects eligible OrionGeno-only CDS candidates using the packaged Linear merge model. |
| **Nonlinear** (default) | Selects eligible OrionGeno-only CDS candidates using the packaged Nonlinear merge model. |

The full workflow defaults to **Nonlinear**. Set `evidence_merge.mode` to choose another mode. In the full Snakemake
workflow, Linear and Nonlinear automatically use their packaged models, enable
coding QC, and prepare the required features from the RNA/protein evidence.
No manually prepared feature table or completion manifest is needed.
Original preserves input CDS structures. Linear and Nonlinear apply additional
selection and coding QC. Choose the mode that suits your annotation requirements.
See the [merge guide](docs/evidence-merge-guide.md) for details.

## Run individual stages

Predict from sequence:

```bash
python -m oriongeno multi \
  --genome genome.fna --checkpoint /absolute/path/oriongeno_checkpoint \
  --output results/oriongeno.gff3 --devices auto
```

Merge existing annotations:

```bash
python -m oriongeno evidence-merge --mode Original \
  --oriongeno results/oriongeno.gff3 --evidence results/evidence.gff3 \
  --output results/merged.gff3
```

Use `--help` with a command for its full interface. See the
[parameter guide](docs/oriongeno-parameter-guide.md) and [workflow guide](workflow/README.md).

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
