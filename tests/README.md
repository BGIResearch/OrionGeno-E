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

Run a focused test file while making a change:

```bash
python -m pytest tests/test_learned_merge.py -q
```

Use [annotation assessment](../docs/assessment.md) to inspect biological outputs
when changing annotation behavior. Keep large input data and generated outputs
outside the test fixtures.
