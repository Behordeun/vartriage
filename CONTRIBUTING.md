# Contributing to vartriage

Thanks for considering a contribution. Here's how to get set up, run tests, and open a PR.

## Development Setup

Clone the repository and install in editable mode with development dependencies:

```bash
git clone https://github.com/Behordeun/vartriage.git
cd vartriage
pip install -e ".[dev]"
```

This installs pytest, hypothesis, pytest-cov, and mypy alongside the core package.

### Pre-commit Hooks

Install pre-commit to run formatting and lint checks on every commit:

```bash
uv pip install pre-commit
pre-commit install
```

The hooks run ruff (lint + format), trailing whitespace/EOF fixes, YAML/TOML validation, and secret detection. They take about 2 seconds per commit.

### Accelerated Backends

For the optional fast backends (polars, pyranges) and PDF support:

```bash
pip install -e ".[all]"
```

This pulls in polars, pyranges, and reportlab.

## Running Tests

Run the full test suite with:

```bash
pytest
```

A passing run looks like:

```text
tests/ ... N passed in Xs
```

The project uses [Hypothesis](https://hypothesis.readthedocs.io/) for property-based testing with three profiles:

| Profile   | Max Examples | Usage                          |
| --------- | ------------ | ------------------------------ |
| `dev`     | 50           | Default for local development  |
| `ci`      | 500          | Used in CI pipelines           |
| `debug`   | 10           | Quick iteration when debugging |

Switch profiles via the `HYPOTHESIS_PROFILE` environment variable:

```bash
HYPOTHESIS_PROFILE=ci pytest
```

To skip slow performance benchmarks during local development:

```bash
pytest -m "not slow"
```

### Coverage

CI measures coverage with `coverage run -m pytest tests/` followed by `coverage report`, and fails below the `fail_under` value in `[tool.coverage.report]` in `pyproject.toml` (currently 85%). Run the same two commands locally to get the CI number. `pytest --cov` can report lower totals because module-level lines are imported before measurement starts.

Modules listed under `omit` in `[tool.coverage.run]` are not measured. The aim is to shrink that list, so do not add to it; write tests instead. Only `protocols.py`, `models/warnings.py` and `reporting/pdf_writer.py` are still excluded. The gate was raised in steps (75, 80, 85) and each bump needs a measured total above the new value.

CLI tests (`tests/unit/test_cli_commands.py`, `tests/unit/test_bundle_cli.py`) call `vartriage.cli.main` with the fixture VCFs in `tests/fixtures/`. They need no reference data and no network.

## Type Checking

Strict mypy is enforced:

```bash
mypy --strict
```

This uses the config in `pyproject.toml` (Python 3.10 target, strict mode). A clean run means zero errors.

## Code Style

We use **ruff** for both formatting and linting, run through `pre-commit`. Before opening a PR:

```bash
pre-commit run --all-files
```

That runs `ruff` and `ruff format` in an isolated environment, so nothing else needs installing. To run ruff directly, install it first with `pip install ruff`, then use `ruff format .` and `ruff check .`.

Fix any auto-fixable lint issues with:

```bash
ruff check --fix .
```

## Branch Naming

Use the following prefixes for your branches:

- `feature/`: new functionality (e.g., `feature/streaming-reports`)
- `fix/`: bug fixes (e.g., `fix/score-loader-nan-handling`)
- `docs/`: documentation changes (e.g., `docs/update-api-reference`)

## Pull Request Process

1. Create a branch from `main` using the naming convention above.
2. Make your changes, keeping commits focused on a single logical change.
3. Make sure CI passes:
   - `pytest` (full suite)
   - `mypy --strict` (zero errors)
   - `pre-commit run --all-files` (ruff format + ruff check)
4. Open a pull request against `main`.
5. PRs require at least one approval before merging.
6. Keep the PR description short: what changed, what you tested, open questions if any.

## Project Structure

```text
vartriage/
├── annotation/       # Variant annotation engine (consequence, frequency, ClinVar)
├── api/              # Remote annotation backend (Ensembl VEP, ClinVar, CADD, SpliceAI)
├── bundle/           # Reference file downloader and manager
├── classification/   # ACMG classification and combining rules
├── cohort/           # Multi-sample cohort analysis
├── filter/           # Quality, region, gene, sample, inheritance, secondary findings
├── io/               # VCF parser and error hierarchy
├── models/           # Data models (Variant, AnnotatedVariant, CohortVariant, configs)
├── prioritization/   # Scoring and prioritization engine
├── reporting/        # Report generation (JSON, CSV, PDF, VCF, clinical)
├── data/             # Package data (ACMG SF gene list)
├── _internal/        # Internal utilities (cache, normalization, genetic code)
├── pipeline.py       # Top-level orchestrator
├── protocols.py      # Protocol interfaces
├── exceptions.py     # Warning and exception hierarchy
├── cli.py            # Command-line interface
└── py.typed          # PEP 561 marker
```
