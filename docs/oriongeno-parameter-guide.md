# Parameters

**First run?** Start with the [five paths](../workflow/README.md#2-set-five-paths).
The workflow fills in the rest from [the full configuration](../workflow/config/evidence_merge.yaml).
Use this reference to change a specific setting. For a standalone command,
append `--help` to see its options.

## Sequence prediction

Single GPU:

```bash
python -m oriongeno --genome genome.fna \
  --checkpoint /absolute/path/checkpoint --output results/oriongeno.gff3
```

Multiple GPUs:

```bash
python -m oriongeno multi --genome genome.fna \
  --checkpoint /absolute/path/checkpoint --output results/oriongeno.gff3 \
  --devices 0,1
```

With the optional Numba backend installed, single-GPU inference overlaps GPU
forward passes with CPU HMM decoding; otherwise HMM decoding falls back to the
GPU. In a fresh CLI process, `multi --devices 0` uses the same in-process pipeline without
starting a worker. With multiple devices, persistent workers share model windows
automatically; there is no `--schedule` option.

| Option | Default | Purpose |
| --- | --- | --- |
| `--genome` | Required, or `ORIONGENO_GENOME` | Genome FASTA; direct prediction supports plain, gzip, and bzip2 inputs. |
| `--checkpoint` | Required, or `ORIONGENO_CHECKPOINT` | OrionGeno checkpoint directory. |
| `--output` | Required, or `ORIONGENO_OUT` | Gene annotation destination. |
| `--length` | `640000` | Central output window length, in bases. |
| `--flank` | `40000` | Context added on each side; model input length is `length + 2 * flank`. |
| `--batch-size` | `auto` | Model-forward windows per batch. |
| `--hmm-decode-batch` | `auto` | Structure-decoding batch; `0` reuses the model-forward batch. |
| `--gene-filter-mode` | `none` | `none` preserves candidates; `strict` applies final gene filtering. |
| `--output-gene` | `True` | Write gene annotations. |
| `--output-repeat` | `False` | Write repeat annotations beside the gene output. |
| `--species-name` | Empty | Optional conditioning key; see [model inputs](model-inputs.md). |
| `--devices` (multi only) | `auto` | GPU IDs or automatic discovery. |
| `--window-task-size` (multi only) | `32` | Maximum windows per worker job with multiple GPUs. |
| `--window-sizing` | `legacy` | Keep fixed padding, or choose `compact-short` for short scaffolds / `compact` for short scaffolds and tail windows. Reduced padding can change predictions. |
| `--work-dir` (multi only) | Derived from output for multiple GPUs | Dedicated directory for resumable decoded windows. Also enables caching with one GPU. |
| `--keep-work-dir` (multi only) | Disabled | Retain decoded windows and worker logs after success. |

The workflow uses `prediction.gene_filter_mode: none` for evidence integration.
Workflow configuration also exposes `prediction.window_sizing` and
`prediction.window_task_size`, and uses `prediction.threads` as the CPU budget
across its GPU workers. See [workflow resources](../workflow/README.md#resources).
At least one prediction output must be enabled. With a work directory, failed
runs retain completed decoded windows. Repeat the same command to resume:
matching windows skip model-forward and HMM decoding, while annotation assembly
runs again in its original order. Cache keys include actual encoded window data,
model weights, prediction parameters, code and runtime library/environment settings.
Incomplete or invalid cache files are recomputed; NumPy object loading is disabled.
Use one dedicated work directory per concurrent run and keep genome/model inputs
outside it. Successful runs remove the work directory unless `--keep-work-dir`
is set. Single-GPU `multi` without `--work-dir` keeps the in-process path without
a disk cache. Snakemake supplies `prediction.work_dir` for either GPU layout.

## Memory and assembly controls

Use `prediction.batch_size: auto` initially. Reduce a fixed batch if GPU memory is
limited. `CUDA_VISIBLE_DEVICES` controls which allocated GPUs are visible to the
process. The multi-GPU command distributes windows dynamically, so even one long
chromosome can use multiple GPUs. The coordinator restores coordinates and builds
annotations in the original order.

| Environment variable | Default | Purpose |
| --- | --- | --- |
| `ORIONGENO_HMM_CPU_VITERBI` | `1` | Request CPU decoding when the optional Numba backend is available; `0` requests the GPU path. |
| `ORIONGENO_HMM_PARALLEL_FACTOR` | `0` | Automatic GPU decoding parallel factor. |
| `ORIONGENO_DETERMINISTIC_CUDNN` | `1` for window workers and single-device `multi`; unset for `predict` | Select deterministic cuDNN convolutions. An unset value preserves the caller's backend policy. |
| `ORIONGENO_MAX_CHUNKS_PER_INFERENCE_GROUP` | `256` | Lower to reduce CPU-side inference memory. |
| `ORIONGENO_BATCH_BOTH_STRANDS` | `True` | Set `False` to process strands separately. |
| `ORIONGENO_ASSEMBLY_MODE` | `auto` | `auto`, `native`, or `packed` fragmented-assembly processing. |
| `ORIONGENO_PACK_SPACER_LEN` | `4096` | Artificial N spacer between packed scaffolds. |
| `ORIONGENO_PACK_TARGET_SIZE` | `51200000` | Approximate packed pseudo-contig size. |

Packed processing restores original coordinates. Structures crossing artificial
spacers trigger scaffold-native re-prediction. For independent processing of each
original FASTA record, set `ORIONGENO_ASSEMBLY_MODE=native`.

Numba is not listed in the supplied runtime dependency files. See the
[optional CPU decoder setup](installation.md#optional-cpu-decoding) to enable it.

Deterministic cuDNN settings do not guarantee identical GFF output across entry
points or GPU layouts. Validation found matching CDS records but differing UTR
and repeat boundaries between single-device entry points on a scaffold sample.

## Evidence settings

These keys belong under `external_evidence` in the YAML.

| Key | Default | Purpose |
| --- | --- | --- |
| `rnaseq_list`, `est` | Input-dependent | Provide at least one RNA/EST input. |
| `proteins` | Input-dependent | Homologous protein FASTA. |
| `cds` | Empty | Optional CDS-bearing GFF/GTF annotation on the same genome. |
| `swissprot` | Empty | Optional protein resource for fallback evidence and functional annotation. |
| `max_intron` | Empty | Override inferred maximum intron size. |
| `min_protein_length` | `75` | Minimum ORF length in amino acids. |
| `stringtie_min_tpm` | `0.25` | Short-read/mixed assembly abundance filter. |
| `stringtie_extra_args` | Empty | Additional StringTie arguments. |
| `run_snap` | `false` | Enable SNAP training/prediction integration. |
| `functional` | `false` | Enable functional annotation. |
| `partial` | `false` | Keep partial coding models. |
| `bam_require_complete_dictionary` | `false` | Require every genome contig in provided BAM headers. |
| `junction_read_stats.enabled` | `false` | Generate per-library junction counts and complete long-read chain counts for [CDS representative selection](evidence-merge-guide.md#one-transcript-per-cds-chain). |

Read [input formats](input-formats.md) for RNA manifest field order. The
`external-evidence` CLI runs the staged Snakemake branch; use
`python -m oriongeno external-evidence --help` for direct invocation.

## Merge settings

Set `evidence_merge.mode` to `Original`, `Linear`, or `Nonlinear`. For a full
workflow, selecting a learned mode automatically resolves its packaged model,
enables coding QC, and prepares the feature table and completion manifest from
this run's evidence products.

| Key under `evidence_merge` | Default behavior |
| --- | --- |
| `mode` | `Nonlinear`. |
| `feature_work_dir` | `work/merge_features` for generated feature artifacts. |
| `merge_model` | Empty selects the packaged model for the requested mode. |
| `merge_features` | Empty generates features from the enabled evidence workflow. |
| `merge_features_manifest` | Completion manifest beside the table. |
| `decision_summary` | `<merged_output>.decision.tsv` in learned modes. |
| `provenance_tsv` | `<merged_output>.provenance.tsv`. |
| `run_manifest` | `<merged_output>.run_manifest.json`. |

Explicit model and feature paths support advanced reuse. Direct `evidence-merge`
calls require their intermediate inputs because they do not run the upstream
workflow. See the [merge guide](evidence-merge-guide.md) for this interface,
classifier scope, coding QC, and shared structural rules.
