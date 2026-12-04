# Contributing

Thanks for your interest in contributing to `cheml-smiles-standardization`.

## Development setup

```bash
git clone https://github.com/ArrePath/cheml-smiles-standardization
cd cheml-smiles-standardization
pip install -e ".[dev,docs]"
```

## Running tests

```bash
pytest tests/ -v                    # full suite with default RDKit
pytest tests/test_consistency.py -v # golden consistency only
```

To test against multiple RDKit versions locally:

```bash
nox -s test          # full suite, default RDKit
nox -s test_min      # consistency with oldest supported RDKit
nox -s test_latest   # consistency with latest available RDKit
nox -s test_all      # compatibility tests for every supported RDKit release
nox -s test_candidates  # also test excluded releases in the candidate window
```

## Building docs

```bash
cd docs
make html
```

The HTML lands in `docs/build/html/`. Read the Docs builds the same content
on every push to `main` and on tag pushes.

## Pull requests

- Add tests for new behavior. The golden consistency tests
  (`tests/test_consistency.py`) catch regressions in standardization output
  across RDKit versions; if your change deliberately changes that output,
  regenerate the goldens (see below) and call out the diff in your PR.
- Update `docs/` if the public API changes.
- One logical change per PR.

## Regenerating the golden test set

To compare RDKit releases on the same molecules, regenerate from the committed inputs:

```bash
nox -s regenerate_golden -- --input-csv tests/golden/input_smiles.csv
```

To rebuild the input set from the public ChEMBL release on EBI's mirror, run
the same session without arguments. This requires access to `ftp.ebi.ac.uk`.

```bash
nox -s regenerate_golden
```

This rewrites `tests/golden/input_smiles.csv` and
`tests/golden/expected_output.csv` in place. Commit them alongside the
behavior change that motivated regeneration.

## Releasing

1. Bump `__version__` in `cheml_smiles_standardization/__init__.py`.
2. Add a section to `CHANGELOG.md` and `docs/releases.md` describing the change.
3. After CI passes on `main`, create and push a bare SemVer tag matching the
   package version (for example, `3.1.2`).
4. Run the manual `Publish to PyPI` workflow (`workflow_dispatch`) with `ref`
   set to that tag—first targeting `testpypi` to verify the package, then
   targeting `pypi`. The workflow runs the full RDKit release gate
   (`nox -s validate_rdkit_policy test_reference test_all`), builds and checks
   the distributions, and publishes from an isolated job.
5. Create a GitHub Release for the tag. Read the Docs builds the tagged version
   automatically.
