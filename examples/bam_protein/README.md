# Small BAM + protein demo

Use a CPU to annotate a short region of the *Arabidopsis* genome.
The repository includes the genome, aligned RNA reads, proteins and
precomputed OrionGeno predictions. [中文操作指南](../../docs/quickstart.zh-CN.md)

## Install and run

From the repository root on Linux, create the environment once.
Skip the first two commands if your OrionGeno environment is already active.

```bash
conda env create -f examples/bam_protein/environment.yml
conda activate oriongeno-demo
python examples/bam_protein/run_demo.py --cores 4
```

The runner reads the checkout directly. It checks the input files, assembles
RNA transcripts, aligns proteins and merges the annotations with Nonlinear.
It uses local data and needs no prediction checkpoint.

## Results

Look for **`Demo completed`**. Print the first gene in the final annotation.

```bash
gff=outputs/bam_protein_demo/results/oriongeno_evidence.merged.gff
awk -F '\t' '$3=="gene" {print; exit}' "$gff"
```

The third column should say `gene`. Column 9 gives the gene ID.
[Read the remaining columns](../../docs/outputs.md) or
[try a tissue label](../../docs/tissue-annotation.md#try-the-bundled-example).

If the example stops, check `outputs/bam_protein_demo/logs/failure_diagnostics.md`.
Repeat the same command to resume. Use a new `--output` when changing
inputs, merge mode, interpreter or core count. Avoid spaces in paths.

<details>
<summary>Preview jobs, inspect settings and check the input files</summary>

`--dry-run` writes `outputs/bam_protein_demo/config.json` and `rnaseq.list`
and previews the jobs. `--prepare-only` writes those files without starting
Snakemake. The runner checks the bundled input checksums before either step.
StringTie uses one thread. Other tools share the specified CPU budget.

### Included data

| File under `inputs/` | Content |
| --- | --- |
| `genome.fna` | Arabidopsis thaliana, GCF_000001735.4, NC_003070.9:1–200000 |
| `rnaseq.bam` and `.bai` | 10,000 paired templates / 20,000 primary alignments from SRR10161355 |
| `proteins.faa` | 737 homologous protein records with alignments inside the region |
| `oriongeno.gff3` | 59 complete gene predictions retained from an existing OrionGeno run |
| `manifest.json` | Input counts, selection rules, source fingerprints, and per-file SHA-256 |

The genome coordinates are unchanged. The BAM header contains only the 200 kb
reference, and both mates of every retained pair fit inside it. Program headers
containing source machine paths and alternate alignment tags were removed.
Only fully contained gene hierarchies were retained in the prediction GFF.
Protein accession IDs and descriptions remain in the FASTA. These are biological
data from the project's existing benchmark inputs; the precomputed GFF is model
output, not a reference annotation.

The runner checks for CDS records in the final GFF. This example checks
the installation. For accuracy estimates see the [benchmark](../../docs/benchmark.md).

</details>

## Test your own BAM and proteins

A genome matching the BAM assembly and contig names is required. With existing
OrionGeno predictions for that same genome:

```bash
python examples/bam_protein/run_demo.py \
  --genome /absolute/path/genome.fna \
  --bam /absolute/path/rnaseq.bam \
  --proteins /absolute/path/homologs.faa \
  --oriongeno-gff /absolute/path/oriongeno.gff3 \
  --output outputs/my_bam_protein_test --cores 4
```

Alternatively replace `--oriongeno-gff` with `--checkpoint` to predict on a GPU.
Custom inputs must supply all three of `--genome`, `--bam`, and `--proteins`, plus
one prediction source. The runner never mixes a custom genome with the bundled
predictions by default. This helper accepts one short-read BAM; use the regular
[RNA manifest](../../docs/input-formats.md) for multiple samples or long reads.
It uses the complete supplied files, so select a small dataset for a quick test.

Choose `--merge-mode Original` or `--merge-mode Linear` with a separate output
directory to exercise another merge mode. `--env-prefix /path/to/tool_environment`
can locate external tools in that environment's `bin/` directory; Python and
Snakemake still run under the active interpreter.

## Test neural prediction too

Activate the [full GPU runtime](../../docs/installation.md), supply your compatible
checkpoint, and use a separate output directory:

```bash
python examples/bam_protein/run_demo.py \
  --checkpoint /absolute/path/oriongeno_checkpoint --devices 0 --cores 4 \
  --output outputs/bam_protein_gpu_demo
```

This reruns OrionGeno on the bundled genome instead of reusing the bundled GFF.
The checkpoint is not distributed with the example.

## Rebuild the bundled inputs (maintainers)

Normal users do not need this step. `build_fixture.py` requires `pysam`, the
original genome with its FASTA index, the coordinate-sorted SRR10161355 BAM,
the matching 500k homolog pool and converted miniprot GFF, and the original
OrionGeno prediction GFF. Source fingerprints are in `inputs/manifest.json`.
The script leaves source files unchanged and requires a new or empty output:

```bash
python examples/bam_protein/build_fixture.py \
  --genome /source/genome.fa --bam /source/SRR10161355.bam \
  --proteins /source/related_proteins_nearest_whole_species_500k.faa \
  --protein-alignments /source/proteins.uniq.palign.gff \
  --predictions /source/oriongeno.gff3 --output /new/demo_inputs
```

Run `python -m pytest tests/test_bam_protein_demo.py -q` after updating the inputs.

## 中文速用

[查看中文示例、如何换成自己的数据，以及如何解读结果](../../docs/quickstart.zh-CN.md)。
