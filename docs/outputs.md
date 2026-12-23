# Output reference

## Which file should I open?

Start in the `results/` directory inside your configured `base_dir`.
The default workflow writes the following files.

| I want to… | Open |
| --- | --- |
| See final gene and transcript locations | **`oriongeno_evidence.merged.gff`** |
| Compare global and within-tissue RNA filtering | `oriongeno_evidence.merged.global.gff`, available with tissue labels |
| Find out which inputs contributed to a transcript | Column 2 and `oriongeno_evidence.merged.gff.provenance.tsv` |
| Look up expression by tissue | `oriongeno_evidence.merged.gff.tissue/gene_tissue_expression.tsv` |
| Obtain final protein or RNA sequences | [Export FASTA files](#export-final-sequences) |
| Investigate a failed job | [Workflow reports](#workflow-reports) |

### Read one transcript

A GFF row has nine columns. This shortened example shows the ones you
usually need first.

| Column | Example | Meaning |
| --- | --- | --- |
| 1 | `chr1` | Sequence name in your genome FASTA |
| 2 | `Evidence,OrionGeno` | Both sources contributed to this transcript. This field describes origin, without assigning a confidence score. |
| 3 | `mRNA` | A coding transcript. Count `gene` rows for genes and `mRNA` rows for coding transcripts. |
| 4, 5, 7 | `101`, `900`, `+` | Start, end and strand. Coordinates start at 1 and include both ends. |
| 9 | `ID=t1;Parent=g1` | Transcript `t1` belongs to gene `g1`. Its exon and CDS rows refer back to `t1`. |
| 9 | `tissue=brain,liver;tissue_support=4/5,1/3` | Four of five brain libraries and one of three liver libraries support the structure. |

Both GFFs report [tissue support](tissue-annotation.md#transcript-support-by-tissue)
when a labelled library matches. For expression levels, look up the parent
gene in the primary annotation's `.tissue/` tables. Gene IDs can differ
between the two annotations.

## Export final sequences

The FASTA files in `results/evidence/` describe the evidence branch.
To get sequences for the **final** models, use the merged GFF and the same
genome FASTA that you used for annotation. Replace both absolute paths.

```bash
run_dir=/absolute/path/to/runs/my_assembly
gffread "$run_dir/results/oriongeno_evidence.merged.gff" \
  -g /absolute/path/genome.fna \
  -w "$run_dir/results/merged.transcripts.fasta" \
  -y "$run_dir/results/merged.proteins.fasta"
```

## Annotation and sequence files

| Path | Contents |
| --- | --- |
| `results/oriongeno/oriongeno.gff` | Sequence-derived OrionGeno predictions. |
| `results/evidence/oriongeno_evidence.gff` | External-evidence annotation. |
| `results/evidence/oriongeno_evidence.proteins.fasta` | Proteins from the evidence annotation. |
| `results/evidence/oriongeno_evidence.transcripts.fasta` | Transcripts from the evidence annotation. |
| `results/evidence/oriongeno_evidence.pseudogene_candidates.tsv` | BLASTP similarity candidates for the subsequent defect audit. |
| `results/evidence/oriongeno_evidence.pseudogene_candidates.tsv.defects.tsv` | Defect audit with `label_decision` and `label_decision_reason`; companion `.alignments.tsv` and `.coding.tsv` files retain supporting checks. |
| `results/evidence/oriongeno_evidence.pseudogene_catalog.gff3` | Integrated evidence annotation, including new raw/search loci that pass the support and coding-conflict policy. |
| `results/evidence/oriongeno_evidence.pseudogene_catalog.candidates.tsv` | Unified homology/raw/search candidate catalog, including review decisions. |
| `results/evidence/oriongeno_evidence.pseudogene_catalog.selected.tsv` | Homology candidates plus supported raw/search loci, for candidate review. |
| `results/evidence/oriongeno_evidence.pseudogene_catalog.events.tsv` | Genomic disabling positions and supporting proteins. |
| `results/evidence/oriongeno_evidence.pseudogene_catalog.manifest.json` | Discovery settings, input fingerprints, counts, and support definition. |
| `results/evidence/oriongeno_evidence.summary.json` | Source/destination paths and sizes of the exported evidence products. |
| `results/oriongeno_evidence.merged.gff` | Primary annotation. Includes the within-tissue support rule when tissue labels are present. |
| `results/oriongeno_evidence.merged.global.gff` | Additional annotation for labelled runs. Uses global RNA support ≥10% or maximum TPM ≥100. |
| `results/oriongeno_evidence.merged.summary.json` | Merge counts and settings. |

With a custom `merged_output` such as `results/sample.gff3`, the additional
file is `results/sample.global.gff3`. Each annotation has its own provenance
and run manifest. The global run stores its summary in `results/global/`
and its evidence products in `results/evidence/global/` by default.
Expression tables and the optional `.dropped_transcripts.gff3` export
use the primary annotation only.

The candidate report alone does not change the annotation. Subsequent labeling
removes CDS records only for audited transcripts with validated disabling
defects. Intact candidates, candidates requiring review, and unaffected sibling
isoforms keep their CDS.
The exported evidence GFF and protein FASTA reflect those labeling decisions.
When enabled, raw/search discovery appends supported pseudogenes to the integrated
annotation, which is exported as `oriongeno_evidence.gff` and supplied to the final
merge. Review loci stay in the audit tables. Final gene-locus counts come from
`oriongeno_evidence.merged.gff` after locus rebuilding. See the
[pseudogene guide](pseudogene-candidates.md) for all catalog products and settings.

## Merge sidecars

The final GFF contains [one coding transcript per exact CDS chain](evidence-merge-guide.md#one-transcript-per-cds-chain).
In Linear and Nonlinear runs, look for `lower_same_cds_chain_rank` in the
decision table and follow `replaced_by_provenance_id` to the retained transcript.

The default sidecar prefix is the full merged output filename.

| Suffix | Availability | Contents |
| --- | --- | --- |
| `.provenance.tsv` | All modes | Origin and concrete evidence relationships for final transcripts. |
| `.attributes.tsv` | All modes | Complete column 9 before compaction, one row per final feature record; includes diagnostics and unknown input attributes. |
| `.run_manifest.json` | All modes | Merge settings, version information, and SHA-256 input/output fingerprints. |
| `.decision.tsv` | All Linear/Nonlinear merges | Candidate scores, coding QC, classifier decisions, and final selection. |
| `.dropped_transcripts.gff3` | Linear/Nonlinear workflow runs | OrionGeno models with `action=drop`; same-CDS duplicates removed during deduplication are excluded. |

Direct learned-mode CLI merges also write `<output>.decision.tsv` by default;
use `--decision-summary` to override its path. Use
`python -m oriongeno dropped-transcripts --help` for a separate rejected-model
export. Use `--summary` to request a merge summary.

The merge stages the GFF, attributes table, provenance table, decision report and optional summary
before replacing existing files, and restores previous outputs if publication
fails. The run manifest is published
last and marks a complete bundle; replacement of multiple files is not a single
filesystem transaction. If the process is killed during publication or recovery
fails, retain the `.merge-*` directories beside the outputs: their `previous`
files may be needed for recovery.

## Automatically prepared merge inputs

Linear/Nonlinear workflow runs write `work/merge_features/features.tsv` and
`work/merge_features/completion.json` beneath `base_dir`, together with
`preparation.json` and `preparation.log`. The manifest records input and tool
fingerprints, per-transcript protein-search status, and sample inputs.
These files are generated by the workflow; users do not prepare them manually.

## Read annotation provenance

Final GFFs use a compact **RefSeq-style attribute layout**. This follows the
[NCBI GFF3 attribute conventions](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/file-formats/annotation-files/about-ncbi-gff3/),
with project-local feature identifiers and retained biological qualifiers.

The GFF keeps `ID`, `Parent`, existing `Name`, `Dbxref`, `product`, other standard
GFF relationships and biological qualifiers, biotypes, and `provenance_id`.
Transcripts with labelled RNA support also carry `tissue` and `tissue_support`.
Qualifiers such as `pseudo`, `partial`, `start_range`, `end_range`, `exception`,
`transl_except`, `transl_table`, `experiment` and `inference` remain available.
Region/biosource qualifiers are retained. Rebuilt genes without a display name
use their existing local gene ID as `Name`; no GeneID, XM/XP accession, gene
symbol, product name or `gbkey` is invented. The complete retained-key list is in
[`gff_attributes.py`](../oriongeno/merge/gff_attributes.py).

The workflow stores merge scores, confidence labels, model probabilities,
source paths, repair details and duplicate counts in the companion tables. Their complete
pre-compaction values remain in `.attributes.tsv`; decision and provenance reports
continue to provide their structured views. Main CLI/workflow merges apply this
layout after selection and locus rebuilding in Original, Linear and Nonlinear
modes. Coordinates, strand, CDS phase, selection and existing feature IDs do not change.
GTF attribute syntax is converted to GFF3 syntax with explicit ID/Parent links
where the corresponding transcript/gene identifiers are supplied.
Exon/CDS-only input transcripts receive a parent transcript row spanning their
existing model so the GFF3 hierarchy remains connected.

The attributes table's `record_index` is the **1-based feature-record ordinal**,
excluding comments and blank lines. Use it together with the matching GFF and run
manifest; exon IDs may be absent and a multi-part CDS may reuse an ID. `feature_id`,
`parent`, coordinates and `provenance_id` aid lookup. The `attributes` column stores
the exact pre-compaction ninth column, including its ordering and duplicate keys.
Replacing each feature's ninth column with this value reconstructs the detailed
attributes. Keep this table with the GFF; its checksum is included in the run
manifest. Read merge scores and custom diagnostics from the companion TSV reports.
Tissue expression remains in the separate
gene expression tables.

Rebuilt gene IDs use an `OREV` prefix. Input transcript IDs carry a source prefix.
Column 2 of each `mRNA` or `transcript` row lists the sources that contributed to
that transcript. A single source keeps its label. Multiple sources appear once
each, in alphabetical order, separated by commas. Each `gene` row combines the
sources of all its retained transcripts. The archived `merged_sources` field
contains that gene's source list.

UTR rows use `Evidence` when the evidence annotation supplies them or a compatible
RNA transcript supplies or confirms their boundaries. Without UTR evidence, an
existing UTR keeps the predictor's label. For example, a BRAKER transcript with
RNA-derived UTRs has `BRAKER` on the CDS, `Evidence` on the UTRs and
`BRAKER,Evidence` on the transcript. A second transcript from BRAKER alone
keeps `BRAKER` even though the gene lists both sources.

Use a final transcript's `provenance_id` to join it to the provenance TSV. Each
final transcript has an origin row and may have additional RNA, protein, or
coding-QC relationships. The GFF header records the version and merge implementation
hash; the run manifest records input fingerprints.

## Read learned decisions

| Field | Interpretation |
| --- | --- |
| `learned_eligible` | Whether the candidate is in the classifier's selection scope. |
| `learned_representative_id` | Raw CDS representative used for classifier inference. |
| `learned_cds_probability` | Calibrated model probability for the eligible CDS candidate. |
| `learned_threshold` | Decision threshold from the supplied bundle. |
| `learned_admission` | Classifier select/drop result. |
| `selected` | Final selection after deduplication and locus processing. |
| `decision_score` | Fixed evidence score used as a feature and by shared rules. |

A classifier-admitted candidate may still be removed during deduplication.
Use `selected` to determine final membership.

## Interpret evidence support

- RNA `complete_splice` means every predicted intron occurs somewhere in the
  supplied transcript set. Multiple records may collectively provide that support.
  `rna_exact_intron_chain` identifies the stronger single-record chain relationship.
- `protein_support_level=none` means no support under the exact-CDS/shared-intron
  rules. It does not mean the protein has no homolog.
- `protein_alignment_level` distinguishes `exact_cds`, `cds_overlap`, and
  `no_cds_overlap` using same-strand CDS blocks from the supplied alignments.
- Alignment CDS coverage measures those alignment blocks, not the full length of
  the source protein. An overlap alone does not establish amino-acid identity or
  compatible reading frame.
- Optional junction audit columns describe reads, MAPQ, overhang, strand, and
  sample support. The full learned feature table is a separate input.

## Workflow reports

`logs/workflow_config.json` stores resolved configuration;
`logs/workflow_environment.tsv` records tools and versions. Rule logs,
`logs/benchmark_summary.tsv`, and `logs/failure_diagnostics.md` support resource
inspection and troubleshooting. Preserve these with the run's input configuration.
