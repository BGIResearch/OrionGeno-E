# Processing UTR round-trip fixtures

`processing_utr_roundtrip.json` is a portable record of actual output from the
processing branch at commit `73d7225543e578d0f76a35269cc384ae13878f7d`.
The generator calls `gene_annotation.build_label_h5.build_h5_files`, reads the
strand-oriented 20-state H5 labels, and verifies that the generated gold GFF
preserves the original input exon/CDS coordinates and CDS phases.

The nine cases cover seven groups: plus/minus 5-prime UTR introns, plus/minus
3-prime UTR introns, multiple UTR introns, mixed CDS/UTR introns, and contig/window
edges. The mixed cases include CDS phases 0, 1, and 2. Edge cases are replayed
with core widths 64, 8, 4, 2, and 1 on both strands, including windows entirely
inside a UTR intron and cuts immediately before/after its exon-side markers.

Each case retains both comparison fixtures:

- `legacy_outputs`: actual public GFF emitted by original main commit
  `90442a2899172c7bdd2bbda19d81c8853082cdb4`, with the erroneous UTR exon endpoints.
- `processing_gold_gff3` and `corrected_expected`: the independently generated
  gold GFF and its expected exon/intron/CDS-phase structure. The current main
  implementation must reproduce this structure, rather than a snapshot of its
  own output.

Input FASTA/GFF, gold GFF, label bytes, legacy GFF, relevant source files, and
the canonical fixture payload have SHA-256 provenance. Absolute paths and
timestamps are omitted so the artifact can be replayed elsewhere.

## Replay

From the repository root, with its normal Python dependencies installed:

```sh
python -m pytest tests/test_processing_utr_roundtrip.py -q
```

This runs the real `PredictionAnnotator.create_gene_annotation`, transcript
normalization/gene grouping, and `write_prediction_annotation`. It verifies
internal UTR identity, exons/introns, public GFF coordinates, strand, start/stop
codon metadata, and CDS phases. The fixtures supply perfect state labels, so
the test does not load a checkpoint, run neural inference, or run the HMM.
Small synthetic CDS fixtures use `filt=False`; boundary re-prediction is disabled.

## Regenerate or verify against the processing checkout

The tool requires an explicitly supplied clean checkout at the pinned commit;
it does not download or modify either source checkout.

```sh
python tests/fixtures/regenerate_processing_utr_fixtures.py \
  --processing-root /path/to/processing-checkout --check
```

This regenerates processing labels and gold and verifies byte-derived content
and provenance, while retaining the recorded legacy GFF. To independently
regenerate the legacy GFF as well:

```sh
python tests/fixtures/regenerate_processing_utr_fixtures.py \
  --processing-root /path/to/processing-checkout \
  --legacy-main-root /path/to/original-main-checkout --check
```

Omit `--check` to update the fixture deliberately. First-time generation
requires both checkouts. `--output PATH` selects a different artifact path.
Alternatively set `ORIONGENO_PROCESSING_ROOT` when running pytest to enable its
optional processing-regeneration check; otherwise that one test is skipped.
