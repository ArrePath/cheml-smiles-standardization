"""
Copyright 2022-2026 ArrePath, Inc. and contributors.
Licensed under the Apache License, Version 2.0; see LICENSE for terms.

Golden-file consistency tests for SMILES standardization.

Compares standardize_one() output against expected_output.csv to detect
behavioral changes across RDKit versions.
"""

import pytest

from cheml_smiles_standardization import standardize_one


def pytest_configure(_config):
    """Print RDKit version at test session start for CI log visibility."""
    from rdkit import rdBase

    print(f"\nRDKit version: {rdBase.rdkitVersion}")


def test_golden_consistency(golden_input_smiles: list[dict], golden_expected_output: list[dict]) -> None:
    """Compare both profiles to the goldens and round-trip their actual keys on this RDKit."""
    expected_by_id = {row["id"]: row for row in golden_expected_output}

    diffs = []
    for input_row in golden_input_smiles:
        mol_id = input_row["id"]
        smiles = input_row["smiles"]

        expected = expected_by_id.get(mol_id)
        if expected is None:
            diffs.append(f"  {mol_id}: missing from expected_output.csv")
            continue

        for profile, use_cx in (("cxsmiles", True), ("smiles", False)):
            first = standardize_one(smiles, return_cxsmiles=use_cx)["result"]
            for field in ("smiles", "smiles_nostereo", "inchi", "inchikey"):
                expected_val = expected[profile if field == "smiles" else field]
                if first[field] != expected_val:
                    diffs.append(
                        f"  {mol_id} {profile} {field}:\n    expected: {expected_val}\n    actual: {first[field]}"
                    )

            repeated = standardize_one(first["smiles"], return_cxsmiles=use_cx)["result"]
            for field in ("smiles", "smiles_nostereo"):
                if repeated[field] != first[field]:
                    diffs.append(
                        f"  {mol_id} {profile} {field} round trip:\n    first: {first[field]}\n    repeated: {repeated[field]}"
                    )

    if diffs:
        n_changed = len({d.split()[0] for d in diffs})
        total = len(golden_input_smiles)
        report = "\n".join(diffs)
        pytest.fail(f"\nGolden consistency check failed: {n_changed}/{total} molecules differ\n\n{report}")
