"""
Copyright 2022-2026 ArrePath, Inc. and contributors.
Licensed under the Apache License, Version 2.0; see LICENSE for terms.

Testing for `standardize_many` method of `cheml_smiles_standardization`.
"""

from collections.abc import Callable

import pytest
from rdkit import Chem

from cheml_smiles_standardization import standardize_compounds, standardize_many


def test_penicillin_standardization_many(test_smiles):
    input_smiles = [test_smiles for _ in range(5)]
    all_output = standardize_many(input_smiles)
    for smiles_out in all_output:
        assert isinstance(smiles_out, dict)
        assert smiles_out["status"] == "ok"
        result = smiles_out["result"]
        assert result["query"] == test_smiles
        assert result["smiles"] == "CC1(C)SC2C(NC(=O)Cc3ccccc3)C(=O)N2C1C(=O)O"


def test_wildcard_check(smiles_with_wildcard):
    """
    Test that each result will error out. Note: there is no `forgiving` = False
    in standardize_many mode so that cannot be checked.
    """
    input_smiles = [smiles_with_wildcard for _ in range(5)]
    out = standardize_many(input_smiles, wildcard_check=True)
    # Check that this holds for _all_ of them - they are the same
    for o in out:
        assert isinstance(o, dict)
        assert "error, exception: Molecule contains wildcard character. Cannot standardize" in o["status"]
        for k, r in o["result"].items():
            if k == "query":
                assert r == smiles_with_wildcard
            else:
                assert r in [None, "smiles"]


def test_return_cxsmiles_true_many(cxsmiles_example):
    """Test that CXSMILES are returned for many inputs when return_cxsmiles is True."""
    input_smiles = [cxsmiles_example for _ in range(3)]
    all_output = standardize_many(input_smiles, key_type="smiles", return_cxsmiles=True)
    for smiles_out in all_output:
        assert smiles_out["status"] == "ok"
        assert "|&" in smiles_out["result"]["smiles"]


def test_plain_output_reports_stereo_loss_only_on_affected_rows(cxsmiles_example: str) -> None:
    rejected, accepted = standardize_many([cxsmiles_example, "C[C@H](F)Cl"], n_jobs=1, return_cxsmiles=False)
    assert rejected["status"] != "ok"
    assert rejected["result"]["query"] == cxsmiles_example
    assert rejected["result"]["smiles"] is None
    assert accepted["status"] == "ok"
    assert accepted["result"]["smiles"] == "C[C@H](F)Cl"


@pytest.mark.parametrize("operation", [standardize_many, standardize_compounds])
def test_process_batch_preserves_explicit_unknown_bond(operation: Callable[..., list[dict]]) -> None:
    source = "CC(F)Br |w:1.0|"
    mol = Chem.MolFromSmiles(source, sanitize=False)
    (outcome,) = operation([mol], key_type="mol", n_jobs=2, return_mol=True)
    assert outcome["status"] == "ok"
    result = outcome["result"]
    assert result["smiles"] == source
    assert Chem.MolToCXSmiles(result["query"]) == source
    assert Chem.MolToCXSmiles(result["smiles_mol"]) == source

    (rejected,) = operation([mol], key_type="mol", n_jobs=2, return_cxsmiles=False)
    assert "Plain SMILES" in rejected["status"]
    assert rejected["result"]["smiles"] is None
    assert Chem.MolToCXSmiles(rejected["result"]["query"]) == source
