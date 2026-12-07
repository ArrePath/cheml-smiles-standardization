"""
Copyright 2022-2026 ArrePath, Inc. and contributors.
Licensed under the Apache License, Version 2.0; see LICENSE for terms.

Testing for `standardize_one` method of `cheml_smiles_standardization`.
"""

from collections.abc import Callable

import pytest
from rdkit import Chem

from cheml_smiles_standardization import standardize_compound, standardize_one
from cheml_smiles_standardization.standardization import (
    SmilesStandardizationInvalidInputError,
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


def test_plain_output_reports_unrepresentable_relative_configuration(cxsmiles_example: str) -> None:
    with pytest.raises(SmilesStandardizationInvalidInputError, match="Plain SMILES"):
        standardize_one(cxsmiles_example, return_cxsmiles=False)


@pytest.mark.parametrize("operation", [standardize_one, standardize_compound])
def test_axial_configurations_roundtrip_in_cx_and_report_plain_loss(operation: Callable[..., dict]) -> None:
    biphenyl = "Cc1cccc(Cl)c1-c1c(Br)cccc1I"
    for wedge, expected in (("7.6", Chem.BondStereo.STEREOATROPCW), ("7.7", Chem.BondStereo.STEREOATROPCCW)):
        source = f"{biphenyl} |wU:{wedge}|"
        cx = operation(source)["result"]["smiles"]
        mol = Chem.MolFromSmiles(cx)
        axis = next(
            b
            for b in mol.GetBonds()
            if b.GetBeginAtom().GetIsAromatic() and b.GetEndAtom().GetIsAromatic() and not b.IsInRing()
        )
        assert axis.GetStereo() == expected
        with pytest.raises(SmilesStandardizationInvalidInputError, match="Plain SMILES"):
            operation(source, return_cxsmiles=False)


@pytest.mark.parametrize(
    "source",
    [
        "C1CCCC=CCCCC1 |ctu:5|",
        "C1CCC/C=C/CCCC1 |t:3|",
        "C1CCCC=CCCCC1 |c:5|",
        "CC=CC |ctu:1|",
    ],
)
def test_rejects_cx_stereo_on_an_ineligible_bond(source: str) -> None:
    with pytest.raises(SmilesStandardizationInvalidInputError):
        standardize_one(source)


@pytest.mark.parametrize(
    ("source", "expected"),
    [
        ("CC(C)(C)C |w:1.0|", "CC(C)(C)C"),
        ("CC(C)=C(C)C |w:2.1|", "CC(C)=C(C)C"),
        ("C[NH+](CC)CCC |w:1.0|", "CCCN(C)CC"),
        ("C[C@H](F)CC(C)(C)C |w:4.3|", "C[C@H](F)CC(C)(C)C"),
    ],
)
def test_plain_smiles_omits_wavy_bond_without_stereogenic_element(source: str, expected: str) -> None:
    assert standardize_one(source, return_cxsmiles=False)["result"]["smiles"] == expected


def test_plain_smiles_accepts_tert_butanol_from_a_wavy_v2000_bond() -> None:
    drawn = Chem.MolFromSmiles("CC(C)(C)O")
    drawn.GetBondWithIdx(0).SetBondDir(Chem.BondDir.UNKNOWN)
    mol = Chem.MolFromMolBlock(Chem.MolToMolBlock(drawn, forceV3000=False))
    assert standardize_one(mol, key_type="mol", return_cxsmiles=False)["result"]["smiles"] == "CC(C)(C)O"


def test_plain_smiles_reports_wavy_bond_next_to_stereogenic_alkene() -> None:
    with pytest.raises(SmilesStandardizationInvalidInputError, match="Plain SMILES"):
        standardize_one("CC=CF |w:1.0|", return_cxsmiles=False)


def test_acyclic_cx_double_bond_geometry_has_a_plain_representation() -> None:
    assert standardize_one("FC=CF |c:1|", return_cxsmiles=False)["result"]["smiles"] == r"F/C=C\F"


def test_cx_geometry_on_ring_closure_uses_cx_bond_order() -> None:
    result = standardize_one("C1CCCCCCCCC=1C |t:9|", return_cxsmiles=False)
    assert result["result"]["smiles"] == r"C/C1=C\CCCCCCCC1"


def test_standardize_one_cxsmiles_has_no_coordinate_block():
    """A Mol parsed from a molfile carries a conformer; standardize_one's
    CX-SMILES output must not embed an atom-coordinate block."""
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
