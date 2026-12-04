"""
Copyright 2022-2026 ArrePath, Inc. and contributors.
Licensed under the Apache License, Version 2.0; see LICENSE for terms.

Testing for `standardize_one` method of `cheml_smiles_standardization`.
"""

import pytest

from cheml_smiles_standardization import standardize_one
from cheml_smiles_standardization.standardization import (
    SmilesStandardizationWildcardError,
)


def test_penicillin_standardization(test_smiles):
    out = standardize_one(test_smiles)
    assert isinstance(out, dict)
    assert out["status"] == "ok"
    result = out["result"]
    assert result["query"] == test_smiles
    assert result["smiles"] == "CC1(C)SC2C(NC(=O)Cc3ccccc3)C(=O)N2C1C(=O)O"


def test_error_on_wildcard_with_wc_check(smiles_with_wildcard):
    with pytest.raises(SmilesStandardizationWildcardError):
        standardize_one(smiles_with_wildcard, wildcard_check=True)


def test_no_error_on_wildcard_without_explicit_removal(smiles_with_wildcard):
    expected = {
        "result": {
            "query": "*C(=O)OC",
            "key_type": "smiles",
            "smiles": "*C(=O)OC",
            "inchi": "",
            "inchikey": "",
            "smiles_nostereo": "*C(=O)OC",
            "stereo_constrained": None,
        },
        "status": "ok",
    }
    out = standardize_one(smiles_with_wildcard, wildcard_check=False, return_cxsmiles=False)
    assert out == expected


def test_wildcard_check_forgiving(smiles_with_wildcard):
    out = standardize_one(smiles_with_wildcard, wildcard_check=True, forgiving=True)
    assert isinstance(out, dict)
    assert "error, exception: Molecule contains wildcard character. Cannot standardize" in out["status"]
    for k, r in out["result"].items():
        if k == "query":
            assert r == smiles_with_wildcard
        else:
            assert r in [None, "smiles"]


def test_return_cxsmiles_true(cxsmiles_example):
    """Test that CXSMILES are returned when return_cxsmiles is True."""
    out = standardize_one(cxsmiles_example, key_type="smiles", return_cxsmiles=True)
    assert out["status"] == "ok"
    # Exact SMILES can change based on RDKit version and standardization,
    # so we check for the presence of the CXSMILES extension.
    assert "|&" in out["result"]["smiles"]


def test_return_cxsmiles_false(cxsmiles_example):
    """Test that standard SMILES are returned when return_cxsmiles is False."""
    out = standardize_one(cxsmiles_example, key_type="smiles", return_cxsmiles=False)
    assert out["status"] == "ok"
    # Check that the CXSMILES extension is NOT present.
    assert "|" not in out["result"]["smiles"]


def test_standardize_one_cxsmiles_has_no_coordinate_block():
    """A Mol parsed from a molfile carries a conformer; standardize_one's
    CX-SMILES output must not embed an atom-coordinate block."""
    from rdkit import Chem

    molblock = """ethanol
  Mrv0541 06292112102D

  3  2  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.7145   -0.4125    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.4289    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  2  3  1  0  0  0  0
M  END
"""
    mol = Chem.MolFromMolBlock(molblock)
    assert mol.GetNumConformers() == 1  # the molfile gave it coordinates
    out = standardize_one(mol, key_type="mol", forgiving=True)
    assert out["status"] == "ok"
    assert "|(" not in out["result"]["smiles"]  # no coordinate block
    assert out["result"]["smiles"] == "CCO"
