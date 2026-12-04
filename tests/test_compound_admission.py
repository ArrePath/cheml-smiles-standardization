"""Compound admission through SMILES, molecule, batch and molfile inputs."""

import numpy as np
import pandas as pd
import pytest
from rdkit import Chem

from cheml_smiles_standardization import (
    AmbiguousCompoundError,
    SmilesStandardizationInvalidInputError,
    compound_rejection_reason,
    require_defined_compound,
    standardize_compound,
    standardize_compound_molfile_frame,
    standardize_compounds,
)

ETHER = "C*.C*.COCCOCCO |lp:5:2,8:2,11:2,m:1:6.7,3:9.10|"
PHENOL = "C*.OC1=CC=CC=C1 |c:4,6,t:2,lp:2:2,m:1:6.7.8|"


@pytest.mark.parametrize(
    "source",
    [
        ETHER,
        PHENOL,
        "*c1ccccc1",
        "CCCO |m:0:2.3|",
        "CCC |LN:1:1.5|",
        "CC |Sg:n:0,1:n:ht|",
        "C~N",
        "CC |$;ALK_p$|",
    ],
)
def test_variable_structure_rejected_before_parent_selection(source: str) -> None:
    with pytest.raises(AmbiguousCompoundError):
        standardize_compound(source)


@pytest.mark.parametrize(
    "source",
    [
        "CC(=O)[O-].[Na+]",
        "FC(Cl)Br",
        "F[C@H](Cl)Br |&1:1|",
        "ClC=CCl",
        "c1ccccc1",
        "CC |$;example$|",
    ],
)
def test_defined_structure_retains_canonical_key(source: str) -> None:
    from cheml_smiles_standardization import standardize_one

    assert standardize_compound(source) == standardize_one(source)


def test_batch_preserves_row_correspondence_and_rejection_reason() -> None:
    outcomes = standardize_compounds([PHENOL, "Oc1ccccc1", ETHER], n_jobs=1)
    assert [row["result"]["smiles"] for row in outcomes] == [None, "Oc1ccccc1", None]
    assert "attachment" in outcomes[0]["status"].lower()


def test_batch_quarantines_invalid_valence() -> None:
    results = standardize_compounds(["C(C)(C)(C)(C)C", "CCO"], n_jobs=1)
    assert [row["result"]["smiles"] for row in results] == [None, "CCO"]


def test_variable_v3000_endpoints_rejected_before_smiles_conversion() -> None:
    mol = Chem.MolFromSmiles("CCCO |m:0:2.3|")
    source = Chem.MolToV3KMolBlock(mol)
    assert "ENDPTS" in source
    df = pd.DataFrame({"molfile": [source, Chem.MolToMolBlock(Chem.MolFromSmiles("CCCO"))]})
    result = standardize_compound_molfile_frame(df)
    assert result.smiles.tolist() == [None, "CCCO"]
    assert result.standard_smiles.tolist() == [None, "CCCO"]
    assert result.molfile.tolist() == df.molfile.tolist()
    assert "attachment" in result.rejection_reason.iloc[0]
    assert pd.isna(result.rejection_reason.iloc[1])


def test_generic_sup_group_and_atom_list() -> None:
    mol = Chem.MolFromSmiles("CC")
    group = Chem.CreateMolSubstanceGroup(mol, "SUP")
    group.SetProp("LABEL", "ARY")
    group.AddAtomWithIdx(1)
    with pytest.raises(AmbiguousCompoundError):
        require_defined_compound(mol)
    with pytest.raises(AmbiguousCompoundError):
        require_defined_compound(Chem.MolFromSmarts("[C,N]O"))


def test_unexpected_errors_propagate_in_forgiving_mode(monkeypatch: pytest.MonkeyPatch) -> None:
    def fail(*args: object, **kwargs: object) -> None:
        raise RuntimeError("worker failed")

    monkeypatch.setattr("cheml_smiles_standardization.compound.standardize_one", fail)
    with pytest.raises(RuntimeError, match="worker failed"):
        standardize_compound("CC", forgiving=True)


def test_parallel_molecules_preserve_variable_repeat_metadata() -> None:
    molecules = [Chem.MolFromSmiles("CCC |LN:1:1.5|"), Chem.MolFromSmiles("CCC")]
    results = standardize_compounds(molecules, key_type="mol", n_jobs=2)
    assert [row["result"]["smiles"] for row in results] == [None, "CCC"]


@pytest.mark.parametrize(
    "source,standardized,reason",
    [
        (None, "CC", "Missing source"),
        ("  ", "CC", "Missing source"),
        (ETHER, "COCCOCCO", "attachment"),
        ("CC", None, "Missing standardized"),
        ("CC", "", "Missing standardized"),
        ("CC", "C(C)(C)(C)(C)C", "Unusable standardized"),
        ("CC", "C*", "Unusable standardized"),
        ("C(C)(C)(C)(C)C", "CC", "valence"),
    ],
)
def test_precomputed_keys_cannot_rescue_ineligible_rows(
    source: str | None, standardized: str | None, reason: str
) -> None:
    assert reason in compound_rejection_reason(source, standardized)


def test_precomputed_keys_cannot_hide_standardization_failure(monkeypatch: pytest.MonkeyPatch) -> None:
    def fail(*args: object, **kwargs: object) -> None:
        raise SmilesStandardizationInvalidInputError("source rejected during standardization")

    monkeypatch.setattr("cheml_smiles_standardization.compound.standardize_one", fail)
    assert compound_rejection_reason("CC", "CC") == "source rejected during standardization"


@pytest.mark.parametrize("source", [None, ETHER])
def test_strict_record_rejections_use_standardizer_error_type(source: str | None) -> None:
    with pytest.raises(SmilesStandardizationInvalidInputError):
        standardize_compound(source)


def test_invalid_success_output_preserves_original_with_reason(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(
        "cheml_smiles_standardization.compound.standardize_one",
        lambda *args, **kwargs: {"status": "ok", "result": {"smiles": None}},
    )
    outcome = standardize_compound("CO", forgiving=True)
    assert outcome["result"]["query"] == "CO"
    assert outcome["result"]["smiles"] is None
    assert "Missing standardized" in outcome["status"]


def test_unsupported_input_representation_fails_closed() -> None:
    with pytest.raises(ValueError, match="key_type"):
        standardize_compound("CC", key_type="new_format", forgiving=True)


def test_trailing_structure_is_not_a_smiles_title() -> None:
    assert compound_rejection_reason("CC C*", "CC")
    assert compound_rejection_reason("CC", "CC C*")


def test_haptic_centroid_is_a_defined_attachment() -> None:
    explicit = Chem.MolFromSmiles("C1->[Fe]<-C1")
    centroid = Chem.DativeBondsToHaptic(explicit)
    outcome = standardize_compound(centroid, key_type="mol")["result"]
    assert outcome["query"] is centroid
    assert outcome["smiles"] == standardize_compound(explicit, key_type="mol")["result"]["smiles"]
    source = Chem.MolToV3KMolBlock(centroid)
    assert "ATTACH=ALL" in source
    frame = standardize_compound_molfile_frame(pd.DataFrame({"molfile": [source]}))
    assert pd.isna(frame.rejection_reason.iloc[0])
    assert frame.standard_smiles.iloc[0] == standardize_compound(explicit, key_type="mol")["result"]["smiles"]


def test_haptic_expansion_preserves_original_polymer_rejection() -> None:
    mol = Chem.DativeBondsToHaptic(Chem.MolFromSmiles("C1->[Fe]<-C1"))
    group = Chem.CreateMolSubstanceGroup(mol, "SRU")
    group.AddAtomWithIdx(next(atom.GetIdx() for atom in mol.GetAtoms() if atom.GetAtomicNum() == 0))
    with pytest.raises(AmbiguousCompoundError, match="Polymer"):
        require_defined_compound(mol)


def test_molfile_outputs_protect_original_columns() -> None:
    frame = pd.DataFrame({"molfile": [None], "smiles": ["original"]})
    with pytest.raises(ValueError, match="smiles"):
        standardize_compound_molfile_frame(frame)


@pytest.mark.parametrize("stereo_group", ["&1", "o1"])
@pytest.mark.parametrize("plain_output", [False, np.bool_(False)])
def test_plain_keys_do_not_claim_absolute_configuration_for_relative_stereo(
    stereo_group: str, plain_output: bool
) -> None:
    source = f"C[C@H](F)[C@H](Br)Cl |{stereo_group}:1|"
    out = standardize_compound(source, return_cxsmiles=plain_output)["result"]
    expected = Chem.MolToSmiles(Chem.MolFromSmiles("CC(F)[C@H](Br)Cl"))
    assert out["smiles"] == expected
    assert out["query"] == source
    assert out["inchikey"] == Chem.MolToInchiKey(Chem.MolFromSmiles(expected))
    assert stereo_group in standardize_compound(source, return_cxsmiles=True)["result"]["smiles"]


def test_batch_retains_relative_group_relationships_in_default_cx_keys() -> None:
    sources = ["C[C@H](F)[C@H](Br)Cl |&1:1,3|", "C[C@H](F)[C@@H](Br)Cl |&1:1,3|"]
    cx = [row["result"]["smiles"] for row in standardize_compounds(sources, n_jobs=1)]
    assert all("&1:" in key for key in cx)
    assert cx[0] != cx[1]
    plain = standardize_compounds(sources, n_jobs=1, return_cxsmiles=False)
    assert [row["result"]["smiles"] for row in plain] == ["CC(F)C(Cl)Br"] * 2
