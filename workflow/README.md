# Run the annotation workflow

Use this page for your own genome. If you want to see a working example
first, [run the CPU demo](../README.md#try-the-cpu-example).

| What you have | Start with |
| --- | --- |
| Genome, RNA reads or BAMs, proteins and a checkpoint | [Configure and launch](#configure-and-launch) |
| The same inputs but an existing OrionGeno prediction instead of a checkpoint | [Reuse annotations](#reuse-annotations) |
| Assembled transcripts or EST sequences | [EST configuration](#assembled-transcripts) |
| Two finished annotations | [Merge only](../README.md#merge-existing-annotations) |

## Configure and launch

Run from the repository root in your [installed environment](../docs/installation.md).
The example uses `/data` as the input directory. Substitute your own absolute
paths, with no spaces. Only the sequence prediction step needs a GPU.

### 1. List the RNA files

Create `/data/rnaseq.list` in a text editor. Each line is one library.
Put paired reads on the same line. The last word is an optional tissue name.

```text
/data/brain_R1.fastq.gz /data/brain_R2.fastq.gz fastq brain
/data/liver_R1.fastq.gz /data/liver_R2.fastq.gz fastq liver
/data/heart.bam bam heart
```

Tissue labels are optional. [See how labels appear in the GFF](#tissue-labels-in-rna-evidence).

Keep only rows for files you have. For single reads, long reads and mixed
libraries, copy the appropriate [input format](../docs/input-formats.md#rna-manifest-modes).

### 2. Set five paths

Create `my_run.yaml` in the repository root. Copy the block below, keeping
the indentation. Use a new `base_dir` for each assembly. The other four
paths point to existing inputs.

```yaml
base_dir: /data/runs/my_species
validate_input_files: true
genome: /data/genome.fna
checkpoint: /data/oriongeno_checkpoint
external_evidence:
  rnaseq_list: /data/rnaseq.list
  proteins: /data/proteins.faa
```

- `genome` is the target assembly in FASTA format.
- `checkpoint` is a [model directory](../docs/model-inputs.md). If you have
  a prediction GFF, [replace this line](#reuse-annotations).
- `proteins` contains protein sequences from related species.
  [See alternatives](../docs/input-formats.md#genome-and-annotations) if you lack a local FASTA.

The [minimal template](config/evidence_merge.minimal.yaml) contains the same
settings. Snakemake fills in the other values from [the defaults](config/evidence_merge.yaml).
Relative data paths resolve against `base_dir`. A relative `base_dir` resolves
from the launch directory.

### 3. Check the plan and run

Preview the jobs. If Snakemake reports a missing file, correct the path
before starting the run.

```bash
snakemake -s workflow/Snakefile --configfile my_run.yaml --cores 8 -n
```

Remove `-n` to run. Choose a core count that fits your machine.

```bash
snakemake -s workflow/Snakefile --configfile my_run.yaml --cores 8
```

Open **`/data/runs/my_species/results/oriongeno_evidence.merged.gff`** if
you used the example `base_dir`. [Read the results](../docs/outputs.md)
or [resume a stopped run](#resume-and-inspect-failures).

### Assembled transcripts

Use the [EST template](config/evidence_merge.est.minimal.yaml) for transcript
FASTA files. Set `external_evidence.est` and keep `rnaseq_list: ""` to clear
the inherited RNA list. With no local proteins or CDS, the workflow uses SwissProt.

<details>
<summary>Check BAMs separately or use the single-node wrapper</summary>

BAM integrity and sequence dictionaries are checked automatically before
sorting. To run these checks alone, append `bam_preflight` to the command.
Reports are stored under `external_evidence.work_dir`.

The wrapper reads `workflow/config/evidence_merge.local.yaml` when present.
To use it, save your configuration there and set an absolute `base_dir`.
A relative `base_dir: outputs` resolves to `workflow/outputs/` with this wrapper.

```bash
cd workflow
bash run_workflow.sh
```

</details>

## Reuse annotations

**Already have OrionGeno predictions?** In [the configuration above](#2-set-five-paths),
replace the `checkpoint` line with these two top-level lines. Use predictions for
the same genome. Keep the genome, RNA and protein paths.

```yaml
enable_oriongeno_prediction: false
oriongeno_gff: /data/oriongeno.gff3
```

[Run the same commands](#3-check-the-plan-and-run). This skips GPU prediction.
For one short-read BAM you can also use the
[CPU demo runner](../examples/bam_protein/README.md#test-your-own-bam-and-proteins).

**Already have both annotations?** Use the
[merge-only template](config/evidence_merge.reuse.minimal.yaml) with Original.
Set `genome` when available so the workflow can check coordinates. Without a
FASTA, the two annotations must share a sequence name if both contain records.

<details>
<summary>Reuse only the external evidence annotation</summary>

```yaml
enable_external_evidence_run: false
evidence_gff: /data/evidence.gff3
```

For learned merges with the evidence branch disabled, provide a matching feature
table and completion manifest. Supply the genome and the same RNA, protein,
and splice-support inputs
used to prepare the table. If independent splice QC remains enabled without
evidence generation, supply its required model/training inputs. See the
[merge guide](../docs/evidence-merge-guide.md).

</details>

## Select a merge mode

Keep **Nonlinear** for the standard run. Choose **Original** to combine two
existing annotations using structural rules, or **Linear** to compare the
two statistical models. [Compare the modes](../docs/evidence-merge-guide.md).
For custom models see [project training](../docs/project-training.md).

<details>
<summary>Change the mode or reuse prepared features</summary>

```yaml
evidence_merge:
  mode: Nonlinear  # default; Linear and Original are also available
```

The workflow selects the corresponding packaged model, enables coding QC, and
prepares the feature table and completion manifest from its evidence products.
Automatic preparation requires both `enable_external_evidence_run: true` and
`oriongeno_splice_qc.enabled: true`.
Generated files are stored under `evidence_merge.feature_work_dir`, defaulting to
`work/merge_features` beneath `base_dir`. No reference annotation is required for the merge run.

Advanced users may override `merge_model`, `merge_features`, and
`merge_features_manifest` to reuse separately prepared assets. When the external
evidence branch is disabled, an explicit matching feature table is required.

Protein predictors are cached in a `protein/` directory beside the generated
feature table. Updating RNA evidence or merge policy regenerates the table
without rerunning unchanged CDS translation or DIAMOND searches. Content hashes
bind the protein cache to its query, genome, homolog FASTA, tools and extraction
code; changes to those dependencies or corrupted results trigger recomputation.

Prediction uses `prediction.work_dir` to retain completed decoded windows after
an interruption. Resume with the same workflow command. Window contents, model,
parameters, code and runtime settings must match for reuse; final annotation
assembly still runs in its original order. Successful prediction removes this
work directory. Protein alignment can run alongside RNA assembly when the
configured CPU and memory budgets permit.

</details>

## Tissue labels in RNA evidence

Adding a tissue name to any RNA row gives you two final GFFs from the same
alignments and assemblies. The primary GFF adds the within-tissue rule.
The `.global.gff` uses the global and TPM rules. Both report `tissue` and
`tissue_support` on supported transcripts. The primary GFF also has a
`.tissue/` directory of gene-level reports.

For a custom `sample.gff3`, the companion is `sample.global.gff3`.
Linear and Nonlinear prepare a separate global feature table under
`work/merge_features/global/` by default. [Try tissue labels and read the fractions](../docs/tissue-annotation.md).

## Resources

Use `--cores` for the CPU budget. For GPU prediction, `prediction.devices: auto`
lets OrionGeno find available devices.

<details>
<summary>Adjust thread counts, RAM, disk usage or GPU settings</summary>

- `--cores` limits the total CPUs available to a direct Snakemake invocation.
- `external_evidence.tool_threads` configures individual tool thread requests.
- `run_workflow.sh` automatically budgets 80% of available host/container RAM.
  Set top-level `memory_mb: 8192` to lower that cap, in MB. A CLI
  `--resources mem_mb=...` can lower it further; other resources such as `gpu`
  are retained. Direct Snakemake calls still need `--resources mem_mb=...`.
  Readable cgroup limits cap the host estimate. If the container hides its cgroup
  files, set `memory_mb` to a budget within the container's known RAM limit.
- `external_evidence.tool_memory_mb` supplies individual scheduling requests.
  Jobs whose requests exceed the total budget fail before launch, with a clear
  error, rather than having their declared RAM silently reduced. Requests are
  estimates, not operating-system limits; measure tools on the target assembly.
  Rules without a specific request receive a 2048 MB default in the launcher.
- `prediction.devices` accepts `auto` or a comma-separated GPU list.
- `prediction.threads` (default 4) sets the combined CPU budget for prediction
  workers. The allocated value is passed as `ORIONGENO_CPU_BUDGET`; BLAS/OpenMP
  pools use one thread to avoid multiplying Snakemake's thread setting in each
  GPU process. Explicit `ORIONGENO_*` thread overrides still take precedence.
- `prediction.mem_mb` (default 16000) declares host memory, not GPU memory.
  The `gpu` resource counts the selected devices; use `--resources gpu=1` with
  `prediction.devices: "0"` for one GPU. This is a scheduling limit, not GPU
  assignment. For remote executors select devices appropriate to that worker;
  `auto` resolves visible devices on the host loading the workflow.
- `prediction.batch_size: auto` estimates a model-forward batch and reduces it
  on CUDA out-of-memory errors. A fixed smaller batch can reduce memory use.
- `env_prefix` optionally locates tool executables in a separate environment.

The default 8-core layout reserves 4 CPUs per prediction job and at most 4 for
each major evidence job: index construction, protein alignment, and assembly use
4; RNA alignment uses 3 plus 1 for sorting. Prediction has higher scheduling
priority so CPU-only jobs do not occupy all eight slots before it starts. For one
GPU, use `prediction.devices: "0"` and
`--cores 8 --resources mem_mb=64000 gpu=1`. Both branches can then run concurrently.
Insufficient memory, fewer cores, or larger explicit per-tool overrides can still
serialize them. The launcher derives its total cores from top-level `threads`,
independently of `external_evidence.threads`; an explicit `--cores` overrides it.

Prediction and Python evidence helpers index FASTA line offsets and read genomic
intervals on demand. Prediction materializes at most 32 MiB of normal one-hot
window inputs per internal group (one window is the minimum); boundary inputs
are also generated in batches. Decoded label canvases larger than 64 MiB spill
to temporary disk, and UTR conflict checks avoid copying whole chromosomes.
Packed short scaffolds and compressed direct FASTA inputs also use temporary
disk. Set `TMPDIR` to a fast local disk with enough free space before launching.
These changes preserve window coordinates, strand encodings and annotation rules,
including tissue labels. They trade additional disk I/O for lower RAM use.
Models, annotation records and third-party indexes still need RAM; concurrent
unrelated jobs can reduce headroom after launch, so this cannot guarantee immunity
from an operating-system OOM kill. Resume the same command to reuse completed
workflow products and compatible decoded-window checkpoints.

Short-read and long-read alignments now stream SAM directly into `samtools sort`,
avoiding a complete unsorted BAM write/read. Their thread and memory requests
are the **sum** of the simultaneous tools. When Snakemake reduces a job's CPUs,
the aligner and sorter share that allocation; the sort setting includes its
main thread (`samtools -@` receives one less). With only one allocated CPU, the
two serial processes time-share it. EST filtering retains its required input BAM.
Changing the allocated aligner threads can affect HISAT2 alignments and downstream
assembly; keep the effective aligner count and StringTie threads fixed when
comparing annotations. Streaming alone preserved all alignment records and GTF
features in the paired-read regression with matched aligner threads.

HISAT2 index construction uses the allocated threads and stages a complete build
in a temporary directory. All eight components are declared outputs and direct
inputs of the alignment rules. When resumed mapping needs a missing component,
Snakemake rebuilds the index automatically; an old `align-build.success` file is
ignored. Completed downstream results can still be reused without recreating
unused intermediates. A short checkpoint after genome decompression records the
index format in `<genome>.hst.format.txt`: FASTA byte size below 2**32 safely
selects `.ht2`, otherwise construction explicitly uses `--large-index` / `.ht2l`.
This determines the required filenames before building, without scanning the
whole FASTA. The first run after this dependency change may rebuild old indexes.
Alignment rules also check that every component is nonempty; this is not a full
index-content integrity check.

`prediction.window_sizing` accepts `legacy` (default), `compact-short`, or
`compact`; `prediction.window_task_size` defaults to 32. Reduced padding can
change model predictions. Repeat output remains disabled by default.

Setting `threads` alone in a small override does not rewrite every per-tool value
inherited from the complete YAML. Set the required `tool_threads` entries explicitly
when changing resource allocations. See [prediction parameters](../docs/oriongeno-parameter-guide.md)
for GPU visibility and memory controls.

For direct Snakemake debugging, use `--keep-incomplete` and `--printshellcmds`.
The evidence CLI exposes these as `--debug` and `--verbose`.

</details>

## Pseudogene evidence and final labels

The workflow searches for pseudogene candidates by default. A formal label
requires support from independent genomic DNA. Without that evidence, candidates
remain available for review. See [pseudogene inputs and decisions](../docs/pseudogene-candidates.md)
for BAM requirements, genetic codes and the candidate tables.

## Resume and inspect failures

Rerun the same Snakemake command after correcting a failure. Snakemake reuses
completed jobs whose inputs and configuration remain current. Add
`--rerun-incomplete` when an interrupted job left incomplete outputs. The wrapper
uses the [local profile](profiles/local/config.yaml) for resumption settings.
Prediction tracks `config.json` and the selected weight file or indexed shards,
so replacing these files in the same checkpoint directory invalidates its output.
The configuration report tracks resolved configuration values, including command-line
overrides. Changing values refreshes the report and dependent merge provenance;
reformatting or reordering an otherwise identical configuration does not. Keep
Snakemake's default `params` rerun trigger enabled for this behavior. These report
updates do not by themselves rebuild indexes or rerun upstream alignments.

Check `logs/failure_diagnostics.md`, individual rule logs under `logs/`, and
`logs/workflow_environment.tsv` to identify missing tools or failed inputs.
Paths are relative to `base_dir`. Preserve the run configuration and logs with
your annotation.

The default target generates `logs/benchmark_summary.tsv` after all requested
annotation products complete, including prediction and merge timings. Nested
scan directories are deduplicated. A partial run targeting an intermediate file
does not generate the final summary; existing benchmark TSVs remain available.

## Outputs

The main result is `results/oriongeno_evidence.merged.gff` beneath `base_dir`.
See the [output reference](../docs/outputs.md) for sequence exports, provenance,
merge decisions, and run manifests.
