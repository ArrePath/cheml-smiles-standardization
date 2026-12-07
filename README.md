# cheml-smiles-standardization

[![CI](https://github.com/ArrePath/cheml-smiles-standardization/actions/workflows/ci.yml/badge.svg)](https://github.com/ArrePath/cheml-smiles-standardization/actions/workflows/ci.yml)
[![PyPI](https://img.shields.io/pypi/v/cheml-smiles-standardization.svg)](https://pypi.org/project/cheml-smiles-standardization/)
[![Docs](https://readthedocs.org/projects/cheml-smiles-standardization/badge/?version=latest)](https://cheml-smiles-standardization.readthedocs.io)
[![License](https://img.shields.io/badge/license-Apache--2.0-blue.svg)](https://github.com/ArrePath/cheml-smiles-standardization/blob/main/LICENSE)

A Python library for standardizing chemical molecule representations (SMILES,
InChI) into canonical forms using [RDKit](https://www.rdkit.org/). It provides
single-molecule, parallel batch, pandas DataFrame, and scaffold APIs.

## Install

```bash
pip install cheml-smiles-standardization
```

Canonicalization v4 uses RDKit 2026.9.3 as its reference. The supported builds
are 2026.3.1–2026.3.6 and 2026.9.1–2026.9.3.
[Release guide and RDKit support by version](https://github.com/ArrePath/cheml-smiles-standardization/blob/main/docs/releases.md)

The package supports Python 3.11–3.14. CI validates Linux x86-64/AArch64,
Windows x86-64, and Apple Silicon macOS boundaries.

## Usage

```python
from cheml_smiles_standardization import (
    get_canonicalization_policy,
    standardize_many,
    standardize_one,
)

options = {
    "key_type": "smiles",
    "bad_atoms_check": True,
    "wildcard_check": True,
    "tautomerize": False,
    "return_cxsmiles": True,
}
policy = get_canonicalization_policy(**options)
result = standardize_one("N[C@@H](C)C(=O)O", **options)
results = standardize_many(
    ["N[C@@H](C)C(=O)O", "[N+]Cc1ccc(C(C)(C)C)cc1"],
    **options,
)
```

`policy["canonicalization_id"]` identifies canonicalization v4 plus the
identity-affecting options. Compatible package and RDKit builds share that ID;
`policy["implementation"]` records their exact versions for reproduction.

`standardize_one` runs cleanup → fragment parent → uncharge → optional
tautomerization → stereo analysis → canonical SMILES/InChI generation. Strict
mode raises errors; `forgiving=True` returns a serializable error result.

With `return_cxsmiles=False`, the parent API writes ring cis/trans stereo
as directional SMILES. For example, `C1CCCC=CCCCC1 |t:4|` gives the same
plain key as `C1CCC/C=C/CCCC1`. If the standardized stereochemistry requires
CXSMILES, strict mode raises `SmilesStandardizationInvalidInputError` and
forgiving mode returns an error status with empty keys. Examples include a
surviving relative stereo group, an explicit unknown bond configuration, and
axial bond stereo. An explicit CX ring geometry that RDKit discards during
sanitization also produces an error. Wavy marks on non-stereogenic sites
can be omitted from plain output. Carbon-bound organic azides use the same resonance drawing
in both parent and microstate keys. For example, `C[N-][N+]#N` and `CN=N#N`
both give `CN=[N+]=[N-]`.

`standardize_one` returns repeatable SMILES and stereo-stripped keys. If the
RDKit writer cycles, it selects the smallest periodic SMILES that preserves
the standardized molecule's identity. Strict mode raises
`SmilesStandardizationError` if the cycle exceeds eight distinct states or
has no faithful representation. `standardize_orbit` exposes the underlying
single-pass outputs in traversal order for lookup and diagnosis.

For a 2D molfile or molecule, InChI and InChIKey use the molecule’s assigned
stereochemistry. The returned `smiles_mol`, when requested, keeps the drawing
coordinates.

`standardize_many` uses `joblib`; pass `n_jobs=-1` for all cores or `n_jobs=1`
for serial execution.

### Admission of compound records

For molecule ingestion, call `cheml_smiles_standardization.standardize_compound`
on the original SMILES, CXSMILES, InChI, or RDKit molecule. It checks for
variable structures before fragment selection and uses the v4 canonicalization
profile for accepted inputs. Defined salts and unresolved stereochemistry are
eligible. CXSMILES output retains relative stereo groups. For plain SMILES
output, their members are left unspecified and independently specified
stereocenters are retained. Use the default CXSMILES keys for grouping when
relative configuration matters; syn and anti configurations in a multi-member
stereo group can share the same plain key. A missing source or an unusable
standardized SMILES also rejects the record. Use
`compound_rejection_reason(source, standardized_smiles)` for precomputed keys
and retain rejected source rows with their reasons before aggregation. Batch
and molfile inputs use `standardize_compounds` and
`standardize_compound_molfile_frame`.

## Documentation

Full API docs: [cheml-smiles-standardization.readthedocs.io](https://cheml-smiles-standardization.readthedocs.io)

## Contributing

See [`CONTRIBUTING.md`](https://github.com/ArrePath/cheml-smiles-standardization/blob/main/CONTRIBUTING.md). All contributions are Apache-2.0
licensed.

## License

Apache-2.0. See [`LICENSE`](https://github.com/ArrePath/cheml-smiles-standardization/blob/main/LICENSE).

## Python formatting

Use the Ruff version pinned in `.pre-commit-config.yaml` with a 120-character
line length. Install the hook once per clone, then run the formatter used by CI:

```sh
uvx --from pre-commit==4.6.2 pre-commit install
uvx --from pre-commit==4.6.2 pre-commit run ruff-format --all-files
```

The check formats Python source and notebooks subject to the repository's
existing exclusions; Markdown documentation snippets are left unchanged.
