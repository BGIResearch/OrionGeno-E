# Changelog

## v1.1.0

- Report supporting tissues and per-tissue library fractions in column 9 of
  matching transcripts in both GFFs when the RNA list includes tissue labels.
- Write an additional `.global.gff` annotation when the RNA list includes
  tissue labels. Both annotations share alignments, per-library assemblies
  and the initial gffcompare merge.
- Raise the within-tissue support threshold from 10% to 20%, rounded up
  to at least one library. The global 10% and maximum TPM ≥ 100 criteria
  remain unchanged.
- Keep one coding transcript per exact genomic CDS chain in the final merge.
  Prefer the best supported complete RNA splice chain. Noncoding transcripts
  are outside this filter.
- Preview [public RNA libraries](docs/rna-search.md) and
  [related protein sets](docs/protein-search.md) before confirming downloads.
- Follow the [CPU example](README.md#try-the-cpu-example) or the
  [Chinese quick start](docs/quickstart.zh-CN.md) to run the workflow and
  [compare tissue support in both GFFs](docs/tissue-annotation.md#try-the-bundled-example).
- Link the [OrionGeno v1.0.2 weights](docs/model-inputs.md#sequence-prediction-checkpoint)
  to their species groups and show how to download a single checkpoint.

## v1.0.9

- Use the optional tissue column in the RNA list to count library support
  within each tissue during transcript merging. A transcript passes if at
  least 10% of libraries in any one labelled tissue support it.
- Keep the global 10% rule and the maximum TPM threshold of 100. Unlabelled
  libraries contribute to the global count. Transcript IDs retain the
  total support count and maximum TPM across all libraries.

## v1.0.8

### GFF output and provenance

- List each transcript's contributing sources in GFF column 2. Rebuilt genes
  combine the sources of their retained transcripts. Multiple labels are
  unique, alphabetically sorted and separated by commas.
- Label UTRs supplied or confirmed by compatible RNA as `Evidence`. Keep
  existing UTRs and their predictor labels when RNA covers only the CDS.
- Document how to [include external predictions](README.md#4-add-external-predictions)
  and [trace their sources](docs/outputs.md#read-annotation-provenance).
- Keep biological qualifiers and provenance links in compact GFF attributes
  across all three merge modes. Archive the complete ninth column in a
  checksummed `.attributes.tsv` file and report merge diagnostics separately.

### Tissue expression

- Accept optional tissue names after RNA-list type tags and automatically
  quantify final gene models using the existing alignments.
- Add standalone `tissue-annotate` for fixed-reference gene expression profiles,
  two-column sample sheets with checked R1/R2 pairing, tissue labels, TPM,
  log1p Tau and enrichment evidence. Preserve unquantifiable models as NA.
- Support raw long-read expression as a separate assay and consensus isoforms
  as structural evidence only, with resumable alignment and quantification.
- Limit tissue-stage cache invalidation to tools used by each stage and index
  single-exon long-read support without changing overlap criteria.

### Inference and workflow

- Link the [OrionGeno v1.0.2 weights](docs/model-inputs.md#sequence-prediction-checkpoint)
  to their species groups and show how to download a single checkpoint.
- Read FASTA intervals and generate inference windows on demand. Store large
  decoded label arrays and packed scaffold sequences on temporary disk.
- Budget workflow jobs from available host/container RAM, with configurable
  memory caps and validation of individual job requests before launch.
- Schedule protein alignment independently of RNA assembly and cache protein
  predictors across RNA/policy updates, with input/tool/code content checks.
- Resume decoded prediction windows from dedicated work directories, with atomic
  numeric caches bound to window contents, models, settings, code and runtime.

## v1.0.7

- Apply one pseudogene admission policy to legacy and newly discovered candidates.
- Require independent genomic DNA support for a projected disabling event.
- Protect overlapping coding sequences using local CDS, external CDS and intact
  protein projections.
- Validate DNA BAM format, sort order, index and assembly reference dictionary.
  Reject configured RNA BAMs and distinguish missing coverage from insufficient support.
- Apply contig-specific translation tables, skip detected mitochondrial contigs
  without an assigned table, and keep tied protein projections independent of
  other contigs.
- Record BAM validation and external CDS protection in the pseudogene catalog
  manifest and link it from the final merge run manifest.
- Correct the README repository URL and clone directory.

## v1.0.6

- Add optional `evidence_merge.candidate_processing: full` for external predictions
  to receive coding QC, evidence-guided repair, full features and learned selection.
- Preserve source identities with namespaced IDs, share identical-CDS learned
  representatives, and prevent duplicate predictions from voting for one another.
- Support external candidate sources in project training and updating, including
  source-specific validation and full-mode annotation overlays.
- Keep the default candidate-processing mode and annotation behavior unchanged.

## v1.0.5

- Add optional `project-train` and `project-update` commands for supervised
  project-specific Linear/Nonlinear merge models from annotated assemblies.
- Keep reference labeling separate from evidence generation, group related
  training examples across partitions, and freeze existing partitions on update.
- Export calibrated versioned models, label/feature audits and held-out metrics;
  retain earlier models and the active registry if an update fails.
- Document project training and reuse across pangenome assemblies. Default
  annotation continues to use the existing packaged models.

## v1.0.4

- Validate fingerprints for current merge inputs and recorded feature-generation
  dependencies while allowing unchanged declared inputs to move.
- Pass the resolved SwissProt source to automatic merge-feature preparation.
- Document exact-boundary locus grouping and the per-alignment coverage limits
  on pseudogene fragment joining.

## v1.0.3

- Parameterize pseudogene candidate identity and query coverage, defaulting to
  strictly greater than 80%/80% while retaining the historical coverage formula.
- Enable pre-repair PAF/CIGAR discovery and a separate sensitive protein-to-genome
  search by default, with explicit secondary and output-score thresholds.
- Export a unified candidate catalog with disabling positions, parent projections,
  repaired CDS conflicts and input fingerprints; preserve existing coding isoforms.
- Integrate supported pseudogene labels into evidence export and the final merge,
  using gene roots with explicit pseudogene biotypes for consistent locus rebuilding.
- Keep the minimal input configuration sufficient for final annotations containing
  supported protein-coding genes, lncRNAs, and pseudogenes.

## v1.0.2

- Retry compatible protein CDS candidates before restoring unresolved models to
  their original RNA exon structures, with repair coordinates isolated per attempt.
- Use one lncRNA admission decision for formal GFF output and candidate audits.
- Treat long ORFs and local coding overlaps as review warnings while retaining
  supported full and partial CDS conflict checks.
- Record protein alignment quality, optional domain evidence, and projected
  defect locations separately with their input provenance.
- Cap local-abundance thresholds at each group's highest weight so the leading
  model is not removed solely because its weight is below one.
- Skip optional start refinement when either class lacks training or validation
  features, preserving the selected ORF and protein hit.

## v1.0.1

- Baseline release of the genome annotation workflow combining DNA sequence
  prediction, RNA evidence, and homologous proteins, with Original, Linear, and
  Nonlinear merge modes.
