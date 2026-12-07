"""Behavioral contract for the single-structure microstate API."""

import csv
import hashlib
import json
from pathlib import Path

import pytest
from rdkit import rdBase

import cheml_smiles_standardization.policy as policy_module
from cheml_smiles_standardization import (
    SmilesStandardizationBadAtomsError,
    SmilesStandardizationInvalidInputError,
    SmilesStandardizationWildcardError,
    __version__,
    get_microstate_policy,
    standardize_microstate,
    standardize_one,
)


def _goldens() -> list[dict[str, str]]:
    with (Path(__file__).parent / "golden" / "microstates.csv").open(newline="") as stream:
        return list(csv.DictReader(stream))


@pytest.mark.parametrize("case", _goldens(), ids=lambda case: case["case"])
def test_microstate_golden(case: dict[str, str]) -> None:
    result = standardize_microstate(case["input_smiles"])
    assert result.microstate_smiles == case["microstate_smiles"]
    assert result.net_charge == int(case["net_charge"])
    assert standardize_microstate(result.microstate_smiles) == result


def test_nitro_resonance_preserves_oxygen_isotope_across_input_order() -> None:
    keys = {
        standardize_microstate(smiles)
        for smiles in ("CN(=[18O])=O", "CN(=O)=[18O]", "C[N+]([18O-])=O", "C[N+](=[18O])[O-]")
    }
    (result,) = keys
    assert "18O" in result.microstate_smiles
    assert result.net_charge == 0
    assert standardize_microstate(result.microstate_smiles) == result


@pytest.mark.parametrize(
    "smiles",
    ["", "C1CC", "C[NH4+]", "C[NH3+].[Cl-]", "C.C", "C\nN", "CC |atomProp:0.a.b|.Cl", "C[C@H](F)Br |o1:1,&1:1|"],
)
def test_invalid_or_disconnected_input(smiles: str) -> None:
    with pytest.raises(SmilesStandardizationInvalidInputError):
        standardize_microstate(smiles)


@pytest.mark.parametrize("smiles", ["C[C@H](C)F", "C/C=C(/F)F", "C[C@H](C)F |&1:1|"])
def test_ignored_specified_stereo(smiles: str) -> None:
    with pytest.raises(SmilesStandardizationInvalidInputError, match="input_stereo_ignored"):
        standardize_microstate(smiles)


def test_element_and_wildcard_options() -> None:
    with pytest.raises(SmilesStandardizationBadAtomsError):
        standardize_microstate("[Fe+2]")
    assert standardize_microstate("[Fe+2]", bad_atoms_check=False) == ("[Fe+2]", 2)
    with pytest.raises(SmilesStandardizationWildcardError):
        standardize_microstate("*C", bad_atoms_check=False)
    assert standardize_microstate("*C", bad_atoms_check=False, wildcard_check=False) == ("*C", 0)


def test_bad_element_takes_precedence_when_both_checks_reject_a_wildcard() -> None:
    for operation in (standardize_microstate, standardize_one):
        with pytest.raises(SmilesStandardizationBadAtomsError):
            operation("*C", bad_atoms_check=True, wildcard_check=True)


def test_microstate_policy_payload_and_versioned_digest() -> None:
    identity = {
        "canonicalization": {
            "name": "microstate",
            "version": 1,
            "parameters": {"bad_atoms_check": True, "wildcard_check": True},
        },
        "implementation": {"package_version": __version__, "rdkit_version": rdBase.rdkitVersion},
    }
    payload = json.dumps(identity, sort_keys=True, separators=(",", ":")).encode()
    assert get_microstate_policy() == {
        **identity,
        "canonicalization_id": "sha256:" + hashlib.sha256(payload).hexdigest(),
    }


def test_microstate_policy_digest_depends_on_each_option() -> None:
    default = get_microstate_policy()["canonicalization_id"]
    assert get_microstate_policy(bad_atoms_check=False)["canonicalization_id"] != default
    assert get_microstate_policy(wildcard_check=False)["canonicalization_id"] != default


def test_microstate_policy_digest_depends_on_each_runtime_version(monkeypatch: pytest.MonkeyPatch) -> None:
    default = get_microstate_policy()["canonicalization_id"]
    with monkeypatch.context() as patch:
        patch.setattr(policy_module, "PACKAGE_VERSION", "0.0.1")
        assert get_microstate_policy()["canonicalization_id"] != default
    monkeypatch.setattr(rdBase, "rdkitVersion", "2000.1.1")
    assert get_microstate_policy()["canonicalization_id"] != default


@pytest.mark.parametrize(
    "smiles", ["C/C=C", "CC(F)Br |wU:1.1|", "F[C@H](Cl)Br |&1:1,19|", "CC |wU:0.8|", "C[C@H](F)Br |wD:1.1|"]
)
def test_unresolved_stereo_specification_is_rejected(smiles: str) -> None:
    with pytest.raises(SmilesStandardizationInvalidInputError, match="input_stereo_ignored"):
        standardize_microstate(smiles)


def test_cx_bond_and_wedge_stereo() -> None:
    assert standardize_microstate("CC(F)Br |(0,0,;1,0,;1,1,;2,0,),wU:1.1|") == ("C[C@H](F)Br", 0)
    assert standardize_microstate("FC=CF |c:1|") == ("F/C=C\\F", 0)
    assert standardize_microstate("FC=CF |t:1|") == ("F/C=C/F", 0)
    with pytest.raises(SmilesStandardizationInvalidInputError, match="input_stereo_ignored"):
        standardize_microstate("F/C=C/F |c:1|")
    with pytest.raises(SmilesStandardizationInvalidInputError, match="input_stereo_ignored"):
        standardize_microstate("C[C@@H](F)Br |(0,0,;1,0,;1,1,;2,0,),wU:1.1|")


@pytest.mark.parametrize("smiles", ["F[C@H](Cl)Br |r|", "CC(F)Cl |w:1.0|", "FC=CF |ctu:1|"])
def test_unrepresentable_cx_stereo_is_rejected(smiles: str) -> None:
    with pytest.raises(SmilesStandardizationInvalidInputError, match="input_stereo_ignored"):
        standardize_microstate(smiles)


def test_substance_groups() -> None:
    assert standardize_microstate("C[NH3+] |SgD:1:pKa:10.6::::|") == ("C[NH3+]", 1)
    with pytest.raises(SmilesStandardizationInvalidInputError):
        standardize_microstate("CCO |Sg:n:0,1,2::ht|")


def test_explicit_radical_must_survive() -> None:
    assert standardize_microstate("[CH3]") == standardize_microstate("[CH3] |^1:0|") == ("[CH3] |^1:0|", 0)
    with pytest.raises(SmilesStandardizationInvalidInputError):
        standardize_microstate("[O-][N+](=O)C |^1:0|")
