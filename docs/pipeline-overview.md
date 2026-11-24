# Pipeline overview

OrionGeno-E combines sequence-derived predictions and external-evidence gene
models into a merged genome annotation.

```text
Genome FASTA + OrionGeno checkpoint
    -> sequence prediction -----------------------+
                                                  |
Genome FASTA + RNA evidence + protein/CDS evidence  |
    -> alignment and transcript assembly           |
    -> coding-sequence construction and checks     |
    -> external-evidence annotation ---------------+
                                                  |
    optional prediction QC -> annotation merge <--+
                                  |
                merged annotation + provenance + run manifest
```

## Sequence prediction

OrionGeno processes genome windows with flanking context and decodes gene
structures. The workflow supports automatic GPU discovery and batch sizing.
With the optional Numba backend installed, single-GPU inference overlaps GPU
forward passes with CPU HMM decoding; otherwise HMM decoding falls back to the
GPU. The multi-GPU entry point distributes model windows across persistent workers, while
the coordinator assembles annotations and restores original scaffold coordinates.

FASTA intervals and one-hot windows are read as needed. Large decoded label
arrays and packed scaffold sequences use temporary disk instead of resident
whole-genome copies. The workflow launcher limits concurrent stages with an
automatic host/container RAM budget; see [workflow resources](../workflow/README.md#resources).

The workflow uses `prediction.gene_filter_mode: none` to retain candidates for
integration. Direct prediction also defaults to `none`; use
`--gene-filter-mode strict` to apply final gene filtering. See
[model inputs](model-inputs.md) for checkpoint and optional species-conditioning
requirements.

## External evidence

RNA reads are aligned and assembled into transcripts, or existing BAMs are
validated and used for assembly. Protein-to-genome alignments and optional CDS
evidence help construct coding models. Transcript orientation, splice-site,
ORF, and coding-integrity checks precede evidence annotation and sequence export.

SNAP training and prediction can be enabled with `external_evidence.run_snap`;
it is disabled by default. Optional functional annotation uses SwissProt.
BLASTP similarity nominates pseudogene candidates for a separate
defect audit. Validated disabling defects can trigger pseudogene labeling and
CDS removal for the audited transcript in the evidence annotation. Intact
transcripts and sibling isoforms retain their CDS records.

## Annotation merging

**Original** preserves input structures, applies same-CDS evidence UTR replacement,
and reconstructs loci. It applies no additional score or coding-QC filtering.

**Nonlinear** is the default workflow mode. **Linear** and **Nonlinear** select
coding-valid, unrepaired OrionGeno CDS candidates absent from the input evidence
annotation using their corresponding packaged merge assets.

Shared structures, coding repair, UTR decoration, and locus reconstruction use
fixed structural rules. The workflow resolves packaged models, generates features from its evidence
products, and enables coding QC automatically. See [evidence merging](evidence-merge-guide.md).

Either upstream branch can be disabled when its annotation is already available.
See [workflow usage](../workflow/README.md), the [output reference](outputs.md),
and [assessment utilities](assessment.md).
