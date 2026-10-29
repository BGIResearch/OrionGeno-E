# Project models for pangenome annotation

`oriongeno project-train` optionally fits project-specific **Linear** and
**Nonlinear** merge models from one or more annotated assemblies.
`oriongeno project-update` adds annotated assemblies and refits using cumulative
project data. Ordinary annotation continues to use the packaged models unless
you explicitly select a project model.

These commands train the existing CDS admission classifiers, not the DNA
sequence predictor. They do not change CDS repair, shared-structure handling,
locus arbitration, pseudogene discovery, or final-output rules.

To include external predictions in both feature generation and supervised
training, opt into [full candidate processing](candidate-processing.md). The
ordinary primary-only input manifest and annotation defaults remain unchanged.

## Inputs and environment

Use the existing Linux evidence-workflow environment and a source checkout with
`workflow/Snakefile`. Install the merge dependencies with
`python -m pip install '.[merge]'`; training and model loading require
**scikit-learn 1.7.2**. A wheel installation can run the commands with
`--snakefile /path/to/OrionGeno/workflow/Snakefile` from a compatible checkout.
Prediction from a checkpoint needs the usual GPU runtime. Reusing existing
predictions allows CPU-only training and evidence processing.

Each assembly supplies:

| Field | Required input |
| --- | --- |
| `id` | Unique identifier: 1–64 letters, numbers, underscores or hyphens; starts with a letter or number |
| `genome` | Assembly FASTA, optionally gzipped |
| `reference` | Trusted GFF3/GTF annotation in that assembly's coordinates |
| `rnaseq_list` | RNA manifest in the [existing format](input-formats.md), using FASTQ/FASTA reads or compatible BAMs |
| `proteins` | Homologous protein FASTA |
| `checkpoint` or `oriongeno_gff` | Compatible DNA checkpoint directory, or existing raw OrionGeno predictions for this assembly |

RNA should represent the annotated training species. In a pangenome project,
the same raw reads may be reused across compatible assemblies, with alignment
performed separately for each genome. A supplied BAM must match its genome;
alignments and GFF/GTF coordinates cannot simply be copied between assemblies.
Reference sequence names and coordinates must match the paired FASTA.

Use independent homologous protein evidence. Proteins translated directly from
the training reference can reveal its answer and inflate performance. The
command rejects a reference annotation also supplied as a prediction/evidence
file, but it cannot infer the biological provenance of a protein FASTA.

## Manifest and initial training

JSON and YAML are accepted; YAML additionally requires PyYAML (included in the
workflow environment). Paths are relative to the manifest directory. Paths
inside an RNA list are relative to that list's directory. Use paths without
whitespace, as required by the evidence workflow. A top-level `checkpoint` is
an optional fallback for assemblies without existing predictions.

```json
{
  "checkpoint": "/models/oriongeno_checkpoint",
  "assemblies": [
    {
      "id": "reference_A",
      "genome": "/data/A/genome.fna",
      "reference": "/data/A/reference.gff3",
      "rnaseq_list": "/data/A/rna.list",
      "proteins": "/data/homologs.faa"
    },
    {
      "id": "reference_B",
      "genome": "/data/B/genome.fna",
      "reference": "/data/B/reference.gtf",
      "rnaseq_list": "/data/B/rna.list",
      "proteins": "/data/homologs.faa",
      "oriongeno_gff": "/data/B/oriongeno.raw.gff3"
    }
  ]
}
```

The second assembly reuses predictions instead of the shared checkpoint. A
single assembly is sufficient if it contains enough independent labeled loci.

```bash
# Check input files and the per-assembly feature DAGs.
oriongeno project-train --manifest project.json --project /results/my_project \
  --cores 16 --dry-run

# Train both models (the default).
oriongeno project-train --manifest project.json --project /results/my_project \
  --cores 16 --devices 0
```

Use `--models Linear` or `--models Nonlinear` to train only one type, `--seed`
to choose a reproducible initial partition, and `--env-prefix` for evidence
executables under an environment's `bin/` directory. `--devices` applies only
to checkpoint prediction. Dry runs write run configurations/RNA lists and may
write Snakemake metadata; they do not fit models or publish a registry.

Evidence preparation resumes through Snakemake. After a failed initial fit,
rerun the same command to reuse completed feature work. Keep all original
inputs and intermediate evidence available for fingerprint validation.

## Labels and separation from annotation

For each assembly, the command runs the ordinary prediction/evidence workflow
only as far as the existing 53-column merge feature table. The reference path
is never passed to that workflow. Completion manifests retain
`reference_labels_read: false`; a separate training stage then reads the reference.

By default, training is restricted to coding-valid, unrepaired raw OrionGeno CDS absent
from raw Evidence. Duplicate raw CDS representatives count once. External
coding replacement donors are outside this raw OrionGeno training set.
With `candidate_processing: full`, the same labeling scope also covers external
prediction sources, deduplicating identical raw CDS across all predictions.

| Label | Definition |
| --- | --- |
| `1` | Exact CDS chain match to a complete trusted reference isoform on the same sequence and strand |
| `0` | Different CDS chain within one unambiguous complete reference coding locus, with at least 80% of candidate CDS bases overlapping that gene's reference CDS union |
| Excluded | Outside known coding loci, insufficient overlap, overlapping distinct reference genes, incomplete/ambiguous/pseudogene/noncoding reference isoforms, ambiguous sequence, failed raw coding QC, shared CDS, replacements, or duplicate CDS |

Reference CDS require a complete start/stop ORF, valid coding phases when
declared, no internal stops, and unambiguous A/C/G/T sequence. A gene with any
incomplete or explicitly uncertain coding isoform is excluded as a whole.
GTF `stop_codon` rows are combined with CDS for comparison, including negative
strands and split stops. Stop-exclusive annotations without explicit terminal
stop rows are excluded if they cannot pass complete-ORF validation.

Negatives mean **strict disagreement with this reference**, not proof of a
biological false gene. Unannotated regions never become negatives merely
because the reference omits them. Inspect `labels_features.tsv` for every label,
exclusion reason, group and partition.

## Fitting and validation

Reference isoforms in one gene, identical translated reference proteins across
assemblies, and identical candidate CDS sequences are linked into groups. A
whole group belongs to one partition. A seeded partition targets roughly 60%
training, 20% calibration and 20% validation by group. Each partition must
contain at least two positive and two negative CDS; otherwise training fails
without publishing a model. More representative loci are strongly preferable
to this mechanical minimum.

Linear uses median imputation, scaling and logistic regression. Nonlinear uses
histogram gradient boosting with internal row-wise early stopping disabled.
The estimator sees only training data. Isotonic calibration and maximum-F1
threshold selection use only calibration data; ties favor precision and then
the higher cutoff. Validation data are used only for reporting precision,
recall, F1, ROC AUC, average precision, Brier score and a confusion matrix.

This grouping prevents direct duplicate/isoform leakage. Divergent homologs
are not automatically clustered into orthogroups, so the report is not a
species-held-out transfer benchmark. Validate the chosen model separately on
independent assemblies before interpreting it as an improvement over packaged
models. Small or unrepresentative references can produce poor models; the
command does not promise better accuracy or automatically select between the
two model types.

## Outputs and use on target assemblies

```text
my_project/
  project.json                     # current version and cumulative source registry
  runs/<assembly_id>/              # source-specific evidence/feature work
  versions/v0001/
    linear.pkl                     # when selected
    nonlinear.pkl                  # when selected
    annotation.linear.json         # workflow overlay selecting this version
    annotation.nonlinear.json
    labels_features.tsv
    metrics.json
    training_manifest.json
    split_links.json
    artifacts.json                 # SHA-256 fingerprints of version artifacts
```

Select the frozen model explicitly for every target assembly:

```yaml
base_dir: /results/target_haplotype_01
validate_input_files: true
genome: /data/target_haplotype_01.fna
checkpoint: /models/oriongeno_checkpoint
external_evidence:
  rnaseq_list: /data/target_rna.list
  proteins: /data/homologs.faa
evidence_merge:
  mode: Nonlinear
  merge_model: /results/my_project/versions/v0001/nonlinear.pkl
```

Run this through the ordinary [workflow](../workflow/README.md). No target
reference annotation is needed. Model type and `mode` must match. Existing
prediction reuse remains available. By default, generated `annotation.*.json` files
contain the two merge settings, for combining with a target's config.
Models trained with full candidate processing additionally select that option
in their generated overlay; target candidate files are supplied separately.
Use an explicit version path consistently across a pangenome cohort.

The portable model bundles contain the fitted estimator, isotonic calibrator,
cutoff and existing feature schema. Inference does not need the training
registry or reference annotations. As with existing merge bundles, load only
trusted pickle files and use the matching scikit-learn version.

## Updating a project

Prepare another manifest with newly annotated assemblies and run:

```bash
oriongeno project-update --manifest additional_assemblies.json \
  --project /results/my_project --cores 16 --devices 0
```

The command retains the project's model types and seed, validates original
source and current-version artifact fingerprints, regenerates/reuses features
through Snakemake, and refits on all accumulated assemblies. It does not
warm-start a frozen classifier on a different feature distribution. Identical
existing entries may be included in the incoming manifest; at least one new
assembly is required. Existing IDs with changed inputs are rejected. To correct
an existing reference or change the biological inputs for an existing assembly,
create a separate project with the corrected cumulative manifest.

Previously assigned groups retain their partitions. If new data connect groups
from different old partitions, the update fails and requests a separate project
for a fresh split. This preserves validation separation across updates, although
the addition of new validation groups means aggregate metrics across versions
need not describe exactly the same evaluation cohort.

Only a successful complete fit publishes `versions/v0002` and atomically updates
`project.json`. Failed updates preserve the active registry and old models;
previous versions remain available. A project lock prevents concurrent writers.
After a crashed process, remove `.training.lock` only after confirming that the
process has stopped. Target configurations already pointing at `v0001` keep
using that version; change their explicit model paths when adopting `v0002`.
