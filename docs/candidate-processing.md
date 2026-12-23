# Add predictions from another tool

Use this option if you have an extra GFF3 or GTF from AUGUSTUS, BRAKER or
another predictor. Run that tool separately on the same genome. Check that
contig names match and that transcripts link to their exons and coding regions.

Keep your OrionGeno prediction separate. Give each extra file a unique label.
After the run, check `source_label`, `transcript_id` and `selected` in
`results/oriongeno_evidence.merged.gff.decision.tsv`. The
[final GFF](outputs.md#read-annotation-provenance) lists contributing
sources in column 2.

## Enable the option

Edit the `evidence_merge` block in [your workflow configuration](../workflow/README.md#configure-and-launch).
Create the block if absent. This example applies full processing to both files.

```yaml
evidence_merge:
  mode: Nonlinear
  candidate_processing: full
  candidate_annotations:
    - label: BRAKER
      path: /data/target/braker.gtf
    - label: AUGUSTUS
      path: /data/target/augustus.gff3
```

The default is `candidate_processing: rules`: candidates retain the existing
agreement/structural-support gates. `full` applies to every entry in
`candidate_annotations`; `trusted_annotations` and `utr_annotations` retain their
respective roles. The full option requires Linear or Nonlinear.

Candidate annotations must already use the target FASTA's sequence names and
coordinates. Supply transcript/exon/CDS structures in GFF3 or GTF. Separate GTF
terminal `stop_codon` rows are combined with CDS for consistent comparison,
including split stops. The option does not map annotations between assemblies.
Malformed coordinates and conflicting transcript IDs within one file produce
an input error.
When a GTF omits transcript containers or exon rows, full processing materializes
the transcript and the union of explicitly declared CDS/UTR/stop-codon blocks.
It does not infer additional genomic sequence or UTR boundaries.

For a direct merge with matching prepared features, add
`--candidate-processing full` alongside the repeatable
`--candidate-annotation LABEL=PATH` arguments. The complete feature table and its
completion manifest must have been generated with the full option and the same
sources. The Snakemake workflow prepares these automatically.

## Selection and evidence

Each prediction source receives coding checks against the genome and can be
repaired from compatible independent evidence. Raw predictions do not repair
each other. Repaired models follow the existing repaired-model admission rule.
Coding-valid, unrepaired CDS absent from raw Evidence enter the selected learned
model. Shared structures retain the structural rules. Explicitly classified
noncoding RNAs and pseudogenes retain their dedicated admission rules.
Full candidates use the configured `trusted_prior` just like the primary
prediction. Their learned admission is not additionally blocked by the
candidate-only structural-support gate.

The feature schema remains the same 53 numeric predictors. Full-mode feature
rows use unique internal query IDs derived from source key and transcript ID.
`completion.json` maps those IDs back to the original source/transcript and
contains per-query splice QC. A candidate named `t1` cannot inherit the QC of an
unrelated OrionGeno `t1`. Candidate splice scores use the same PWM, training-count
policy and configured cutoffs. Primary QC is reused when its intron count matches
the canonical scoring structure; otherwise QC is regenerated for that structure.

Full-mode output IDs receive source namespaces, while decision rows retain
`source_key`, `source_label` and the original `transcript_id`. Shared GFF3 child
records are split by parent internally so dropping a duplicate transcript does
not remove a retained sibling's CDS.

Identical CDS within or across prediction sources share a deterministic learned
representative, with the primary source considered first. They are collapsed
by the existing CDS/isoform arbitration rules, preserving different transcript
structures where appropriate. Prediction sources are one prediction family for
evidence voting and do not independently support one another. Content-identical
annotation files count once; duplicate RNA/protein annotation inputs are
deduplicated, and a prediction file reused as RNA/protein evidence cannot vote
for itself. The usual raw-protein/Evidence double-counting guard still applies.

`learned_admission` records classifier admission; `selected` records the final
result after arbitration. `prediction_coding_qc_by_source` in the merge summary
reports coding checks, repairs and replacements by source. Primary OrionGeno
coding-QC counters continue to describe the primary source.

## Train and update project models with external candidates

Use the existing [project training commands](project-training.md) and add the
option and candidate files to the training manifest:

A ready-to-edit [full manifest template](../examples/project_training/project.full.json)
contains the same example below.

```json
{
  "candidate_processing": "full",
  "assemblies": [
    {
      "id": "donor_A",
      "genome": "/data/donor/genome.fna",
      "reference": "/data/donor/reference.gff3",
      "rnaseq_list": "/data/donor/rna.list",
      "proteins": "/data/homologs.faa",
      "oriongeno_gff": "/data/donor/oriongeno.gff3",
      "candidate_annotations": [
        {"label": "BRAKER", "path": "/data/donor/braker.gtf"}
      ]
    }
  ]
}
```

`candidate_processing` can also be set per assembly. Candidate training requires
`full`; omit the candidate fields for the existing primary-only training path.
A checkpoint can be used instead of the existing primary prediction.

Feature generation still never reads `reference`. The reference labeling stage
now covers all opted-in prediction sources using the existing strict CDS match,
conservative mismatch and exclusion rules. Identical raw CDS count once across
sources, so adding copies does not multiply training votes. Source/query columns
in `labels_features.tsv` identify every row, including excluded duplicates.
Gene/sequence grouping and frozen partitions on update also apply across sources.

Candidate files and the processing option are retained in project snapshots;
candidate file contents are fingerprinted. Updates refit cumulative data and
preserve old versions on failure. Full-mode model bundles record their training
scope and represented sources. Reports include validation by source, with
undefined ROC AUC represented as `null` for a single-class source subset.
Generated annotation overlays also select `candidate_processing: full`; provide
the target assembly's own candidate files separately.

The packaged models remain loadable with the unchanged numeric feature schema.
Their existing annotation results do not establish accuracy on another predictor's
candidates. Train/calibrate with representative candidate sources and inspect
held-out results before adopting a model for a pangenome cohort.
