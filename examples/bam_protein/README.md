# Small BAM + protein demo

Run a real, small OrionGeno-E example without preparing input data. The default
run reuses bundled OrionGeno predictions and executes RNA assembly, protein
alignment, evidence annotation, splice QC, feature preparation, and **Nonlinear**
merging. It needs Linux and CPU tools; it does not need a GPU or checkpoint.

This is an installation/workflow smoke test. The region and homologs were
selected for a compact example, so its output is not an accuracy benchmark.
Neural inference is tested only when you supply `--checkpoint`.

## Install and run

From the repository root, either activate your existing OrionGeno environment,
or create the lightweight CPU environment:

```bash
mamba env create -f examples/bam_protein/environment.yml
conda activate oriongeno-demo
```

Use `conda env create` if Mamba is unavailable. The runner loads the source
checkout directly; installing the Python package or GPU dependencies is not
required for this CPU demo.

```bash
python examples/bam_protein/run_demo.py --dry-run
python examples/bam_protein/run_demo.py --cores 4
```

All inputs are bundled. No sequence database or model download occurs during
the run. The runner checks input SHA-256 digests, generates absolute paths in
`outputs/bam_protein_demo/config.json` and `rnaseq.list`, and calls the main
Snakemake workflow. `--dry-run` writes these two setup files but does not run
annotation tools. `--prepare-only` writes them without invoking Snakemake.

Repeat the same command to resume. Use a new `--output` when changing inputs,
merge mode, interpreter, or resource settings. Paths must not contain whitespace.
StringTie uses one thread for reproducibility; other evidence tools share the
specified CPU budget. The full workflow's algorithm defaults are inherited.

## Included data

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

## Results

The final annotation is:

```text
outputs/bam_protein_demo/results/oriongeno_evidence.merged.gff
```

Also inspect:

- `results/evidence/oriongeno_evidence.gff`: newly generated evidence annotation.
- `results/oriongeno_evidence.merged.summary.json`: merge counts and decisions.
- `results/oriongeno_evidence.merged.gff.provenance.tsv`: transcript provenance.
- `logs/benchmark_summary.tsv`: stage timings.
- `logs/workflow_environment.tsv`: executable paths and version probes.
- `logs/failure_diagnostics.md`: diagnostics if a workflow job fails.

The runner exits nonzero on workflow failure or a final annotation without CDS
records. Exact gene/transcript counts can change with tool versions; successful
execution does not establish annotation accuracy.

Validated on Linux on 2026-10-15 with the CPU environment above: all 71 workflow
tasks completed in 10.6 seconds with four cores, producing 54 genes, 66 mRNAs,
and 326 CDS features. A second invocation reused all completed outputs. These
timings exclude environment installation and depend on the machine.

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

仓库已附带约 1.6 MB 的拟南芥样例，不需要自己准备测试数据。激活上面的 CPU
环境后，运行 `python examples/bam_protein/run_demo.py --cores 4` 即可。默认复用
已有 OrionGeno 预测，实际执行 BAM/蛋白证据处理和 Nonlinear 合并；若要测试
模型推理，需要另行提供 checkpoint 和 GPU。自己的 BAM 必须配套同一版本的
genome，不能只提供 BAM 和 protein。
