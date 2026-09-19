# Contributing

Please work on a branch and open a pull request. Add or update tests whenever behavior changes.

For every scientific metric, document:

- the evidence used to calculate it
- its units and assumptions
- what happens when data are missing
- whether and how it has been validated

A failed measurement must never be replaced by a simulated or hard-coded value. Accuracy, runtime, and clinical claims need a reproducible benchmark and clear provenance.

Run these checks before opening a pull request:

```bash
python -m pip install -e '.[dev]'
ruff check ffpe_omicsqc tests
pytest
```
