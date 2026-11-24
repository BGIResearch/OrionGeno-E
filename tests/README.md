# Development tests

From a clean source checkout, install the package and development tools:

```bash
python -m pip install -e '.[dev]'
python -m ruff check .
python -m pytest -q
python -m build
```

Tests cover CLI dispatch, sequence utilities, evidence processing, coding QC,
merge selection, and workflow configuration. Optional dependencies may cause
some tests to be skipped. Unit tests use small fixtures and do not require full
genomes or prediction checkpoints.

`test_project_training.py` covers reference-only labels, stop-codon conventions,
grouped and frozen update partitions, cumulative fitting, immutable versions,
failed-update preservation, provenance checks and loading trained models through
the existing merge API. With Snakemake it also checks the real training feature
DAG; with DIAMOND/gffread it generates real features, fits both model types and
merges annotations. These integration checks run in the existing CPU workflow CI.
With the full Linux evidence toolchain it also runs the default-mode training CLI
on bundled real RNA/protein evidence plus controlled labeled loci.

`test_full_candidate_processing.py` covers opt-in candidate coding QC/repair,
source/ID isolation, shared GFF3 children, GTF stop conventions, duplicate votes,
learned admission and external-source training. Its Linux integration test runs
project training, cumulative updating and annotation through the real toolchain.

Run a focused test file while making a change:

```bash
python -m pytest tests/test_learned_merge.py -q
```

Use [annotation assessment](../docs/assessment.md) to inspect biological outputs
when changing annotation behavior. Keep large input data and generated outputs
outside the test fixtures.
