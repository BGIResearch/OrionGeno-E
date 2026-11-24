# Run the annotation workflow

The Snakemake workflow connects sequence prediction, external evidence, optional
prediction QC, final annotation merging, and tissue expression analysis when RNA
libraries have tissue labels. Run commands from the repository root.

For optional supervised project models, use the
[`project-train` / `project-update` guide](../docs/project-training.md). Select an
exported version with `evidence_merge.mode` and `evidence_merge.merge_model` in
each target config; the annotation workflow needs no target reference labels.

## Configure and launch

Install the [runtime](../docs/installation.md), prepare your
[inputs](../docs/input-formats.md), and copy the minimal configuration:

```bash
cp workflow/config/evidence_merge.minimal.yaml workflow/config/evidence_merge.local.yaml
```

Set the genome, checkpoint, RNA manifest, and protein paths in the local file:

```yaml
base_dir: /absolute/path/to/runs/my_assembly
validate_input_files: true
genome: /absolute/path/genome.fna
checkpoint: /absolute/path/oriongeno_checkpoint
external_evidence:
  rnaseq_list: /absolute/path/rnaseq.list
  proteins: /absolute/path/proteins.faa
```

The Snakefile loads [config/evidence_merge.yaml](config/evidence_merge.yaml) as its
complete defaults. Omitted keys inherit those defaults. Relative paths resolve
against `base_dir`; a relative `base_dir` resolves from the launch directory.
Use a different `base_dir` for each independent run.

In `rnaseq.list`, each row supplies one library. Add a tissue name after the
type tag to include it in the final gene expression reports:

```text
/data/brain_R1.fastq.gz /data/brain_R2.fastq.gz fastq brain
/data/liver_R1.fastq.gz /data/liver_R2.fastq.gz fastq liver
/data/heart.bam bam heart
```

Run the complete workflow with one command:

```bash
snakemake -s workflow/Snakefile \
  --configfile workflow/config/evidence_merge.local.yaml --cores 8
```

The default target runs all configured stages, including tissue reports after
the final merge when the list contains tissue labels. No extra target, switch,
or sample sheet is needed. See [tissue labels](#tissue-labels-in-rna-evidence).

Keep `validate_input_files: true` to check configured input files early. Input
BAM integrity and sequence dictionaries are checked automatically before sorting;
reports are stored under `external_evidence.work_dir`. To run just those checks,
append the optional `bam_preflight` target. To preview the job graph, add `-n`.
To resume interrupted jobs with incomplete outputs, add
`--rerun-incomplete --show-failed-logs`; completed products are reused.

For EST or assembled transcripts, use the
[EST template](config/evidence_merge.est.minimal.yaml). It explicitly clears
the RNA manifest. Set `external_evidence.proteins: ""` if you have no homolog
FASTA. Without a local protein or CDS input the workflow uses SwissProt.

Alternatively, the single-node wrapper loads the local override when present:

```bash
cd workflow
bash run_workflow.sh
```

The wrapper changes to `workflow/` before launching Snakemake, so a relative
`base_dir: outputs` writes to `workflow/outputs/`. Set an absolute `base_dir`
in the local configuration to share the same run directory between wrapper and
repository-root invocations.

## Reuse annotations

To merge two existing annotations with Original, copy the
[merge-only template](config/evidence_merge.reuse.minimal.yaml) and fill in the
GFF and run-directory paths. Set `genome` to the assembly FASTA when available.
Without a FASTA, two nonempty annotations need at least one shared sequence name.
The template clears the inherited genome path and disables splice QC.

To reuse only one branch, start from the [RNA template](config/evidence_merge.minimal.yaml)
and disable just the completed branch. Use the matching annotation setting below.

```yaml
enable_oriongeno_prediction: false
oriongeno_gff: /absolute/path/oriongeno.gff3
enable_external_evidence_run: false
evidence_gff: /absolute/path/evidence.gff3
```

For learned merges with the evidence branch disabled, provide a matching feature
table and completion manifest. Supply the genome and the same RNA, protein,
and splice-support inputs
used to prepare the table. If independent splice QC remains enabled without
evidence generation, supply its required model/training inputs. See the
[merge guide](../docs/evidence-merge-guide.md).

## Select a merge mode

Nonlinear is the default. Its packaged model and feature preparation are automatic.
To set the mode explicitly:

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

## Tissue labels in RNA evidence

Tissue names in the RNA list activate this stage automatically. The workflow
reuses sorted BAMs and quantifies the final merged gene models. It writes
`gene_sample_expression.tsv`, `gene_tissue_expression.tsv`, and
`gene_tissue_summary.tsv` under `<merged-output>.tissue/`, with the final gene IDs.
Unlabelled rows contribute to annotation construction only. Long-read transcript
and consensus inputs provide tissue support records. See
[tissue annotation](../docs/tissue-annotation.md) for output definitions and
requirements for comparing tissues.

## Resources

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

The ineffective YAML keys `external_evidence.debug` and `.verbose` have been
removed and are rejected even when set to false. For direct Snakemake execution,
use `--keep-incomplete` and `--printshellcmds`. The evidence CLI retains `--debug`
and `--verbose`, which translate to these functioning Snakemake options without
writing unused fields into its generated configuration.

## Pseudogene evidence and final labels

The workflow builds the final evidence GFF from pre-label models and preserves
their CDS. Single-exon similarity to a multi-exon gene and the classical defect
audit provide candidate-level evidence. The catalog recomputes the classical
decision and sends any proposed label through the same admission policy as the
raw and dedicated search branches. The classical audit runtime is recorded in
`12b_pseudogene_defects.benchmark.tsv`.

The default homology thresholds require identity and query coverage strictly
greater than 80%. Raw PAF/CIGAR discovery and a dedicated miniprot search
can nominate genomic loci without a complete coding model. A formal label
requires protein consensus and independent genomic DNA reads supporting the same
projected event. A conflicting intact projection or same-strand CDS sends the
candidate to review. CDS protection includes configured external CDS and can use
an additional `external_evidence.pseudogene_coding_gff`. Supply independently
sequenced genomic DNA via `external_evidence.pseudogene_dna_bam`. Candidate and
review tables retain projections, conflicts, and DNA template counts.

Both discovery branches are enabled by default. Fill the input paths in
`config/evidence_merge.minimal.yaml` and run the standard command above.
With no independent DNA BAM, discovered pseudogenes remain in review.
Set `excluded_contigs` in the local pseudogene configuration for sequences
requiring a separate translation policy. See
[pseudogene configuration](../docs/pseudogene-candidates.md) for thresholds,
conflict handling, output files, and independent branch switches.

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
