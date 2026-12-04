import pandas as pd
import pytest
from rdkit import Chem
from rdkit.Chem import rdDepictor

from cheml_smiles_standardization import (
    SmilesStandardizationBadAtomsError,
    SmilesStandardizationWildcardError,
    standardize_many,
    standardize_molfile_frame,
    standardize_one,
)

CANONICAL_FIELDS = ("smiles", "smiles_nostereo", "inchi", "inchikey")
CUBANES = [
    ("CN[C@]12[C@H]3[C@@H]4[C@H]1[C@H]1[C@@H]2[C@H]3[C@@]41[C@@H](C)C(=O)O", "KLXKEESNLITTAV-LSQHLDJUSA-N"),
    ("CN[C@]12[C@H]3[C@H]4[C@H]1[C@@H]1[C@@H]2[C@H]3[C@@]41[C@@H](C)C(=O)O", "KLXKEESNLITTAV-BTBJIIFQSA-N"),
]


def _canonical(outcome):
    if outcome["status"] != "ok":
        return None
    return {key: outcome["result"][key] for key in CANONICAL_FIELDS}


def _options(case):
    return {
        name: case[name]
        for name in (
            "key_type",
            "bad_atoms_check",
            "wildcard_check",
            "tautomerize",
            "return_cxsmiles",
        )
    }


def test_validation_checks_define_rejected_outcomes():
    assert standardize_one("[Fe]", bad_atoms_check=False)["status"] == "ok"
    with pytest.raises(SmilesStandardizationBadAtomsError):
        standardize_one("[Fe]", bad_atoms_check=True)
    assert standardize_one("*C", wildcard_check=False)["status"] == "ok"
    with pytest.raises(SmilesStandardizationWildcardError):
        standardize_one("*C", wildcard_check=True)


def test_inchi_input_matches_equivalent_smiles():
    inchi = standardize_one("InChI=1S/CH4/h1H4", key_type="inchi", forgiving=True)
    smiles = standardize_one("C", key_type="smiles", forgiving=True)
    assert _canonical(inchi) == _canonical(smiles)


def test_salt_parent_matches_parent_alone():
    salt = standardize_one("CC(=O)O.[Na+]", forgiving=True)
    parent = standardize_one("CC(=O)O", forgiving=True)
    assert _canonical(salt) == _canonical(parent)


def test_isotope_is_preserved():
    outcome = standardize_one("[13CH3]CO", forgiving=True)
    assert "13" in outcome["result"]["smiles"]


def test_disabled_validation_profiles_are_byte_pinned(adversarial_cases):
    cases = {case["id"]: case for case in adversarial_cases}
    for case_id in ("bad_atom_allowed", "wildcard_allowed"):
        case = cases[case_id]
        outcome = standardize_one(case["key"], forgiving=True, **_options(case))
        assert _canonical(outcome) == {field: case[f"expected_{field}"] for field in CANONICAL_FIELDS}


def test_single_and_serial_batch_have_identical_canonical_outcomes(
    adversarial_cases,
):
    standardizable = [
        case for case in adversarial_cases if case["category"] not in {"atypical_atom", "wildcard", "invalid", "inchi"}
    ]
    for case in standardizable:
        options = _options(case)
        one = standardize_one(case["key"], forgiving=True, **options)
        many = standardize_many([case["key"]], n_jobs=1, **options)[0]
        assert _canonical(many) == _canonical(one)


def test_each_adversarial_case_matches_reference_outcome(adversarial_cases):
    for case in adversarial_cases:
        outcome = standardize_one(case["key"], forgiving=True, **_options(case))
        canonical = _canonical(outcome)
        actual_status = "ok" if canonical is not None else "rejected"
        assert actual_status == case["expected_status"], case["id"]
        if canonical is not None:
            assert canonical == {field: case[f"expected_{field}"] for field in CANONICAL_FIELDS}, case["id"]


def test_molfile_frame_matches_single_molecule_defaults():
    mol = Chem.MolFromSmiles("N[C@@H](C)C(=O)O")
    frame = pd.DataFrame({"molfile": [Chem.MolToMolBlock(mol)]})
    actual = standardize_molfile_frame(frame).iloc[0]
    expected = standardize_one(mol, key_type="mol", forgiving=True)
    assert actual["standard_smiles"] == expected["result"]["smiles"]
    assert actual["standard_smiles_nostereo"] == expected["result"]["smiles_nostereo"]


@pytest.mark.parametrize(
    "smiles",
    [
        "C1=C/COCc2cc(ccc2OCCN2CCCC2)Nc2nccc(n2)-c2ccc(o2)COC/1",
        "C1=C2COC/C=C/COCc3cc(ccc3OCCN3CCCC3)Nc3nccc(n3)C(=C1)O2",
    ],
)
def test_pacritinib_v2_cycle_members_converge(smiles: str) -> None:
    # RDKit #9908: repeated standardization used to alternate between these forms.
    result = standardize_one(smiles)["result"]
    assert result["smiles"] == "C1=C/COCc2cc(ccc2OCCN2CCCC2)Nc2nccc(n2)-c2ccc(o2)COC/1"
    assert result["smiles_nostereo"] == "C1=CCOCc2cc(ccc2OCCN2CCCC2)Nc2nccc(n2)-c2ccc(o2)COC1"
    assert result["inchikey"] == "NNXDIGHYPZHXTR-ONEGZZNKSA-N"


@pytest.mark.parametrize(("smiles", "inchikey"), CUBANES, ids=("cubane-a", "cubane-b"))
@pytest.mark.parametrize("key_type", ["smiles", "mol", "inchi"])
@pytest.mark.parametrize("return_cxsmiles", [False, True], ids=("plain", "cxsmiles"))
def test_cubane_preserves_stereo_identity(smiles: str, inchikey: str, key_type: str, return_cxsmiles: bool) -> None:
    # RDKit #9907: serializing either cage can yield the other stereoisomer.
    mol = Chem.MolFromSmiles(smiles)
    rdDepictor.Compute2DCoords(mol)
    inchi = Chem.MolToInchi(mol)
    key = {"smiles": smiles, "mol": mol, "inchi": inchi}[key_type]
    result = standardize_one(key, key_type=key_type, return_mol=True, return_cxsmiles=return_cxsmiles)["result"]
    assert result["query"] == key
    assert result["key_type"] == key_type
    assert result["smiles"] == smiles
    assert result["smiles_nostereo"] == "CNC12C3C4C1C1C2C3C41C(C)C(=O)O"
    assert result["inchikey"] == inchikey
    assert result["inchi"] == inchi
    assert Chem.MolToInchi(Chem.MolFromSmiles(result["smiles"])) == inchi
    assert Chem.MolToInchi(result["smiles_mol"]) == inchi
    if key_type == "mol":
        assert result["smiles_mol"].GetConformer().GetPositions() == pytest.approx(mol.GetConformer().GetPositions())


def test_batch_and_molfile_frame_keep_cubane_stereoisomers_distinct() -> None:
    smiles = [key for key, _ in CUBANES]
    batch = standardize_many(smiles, n_jobs=1)
    assert [item["result"]["smiles"] for item in batch] == smiles
    molblocks = []
    for key in smiles:
        mol = Chem.MolFromSmiles(key)
        # The ring template separates overlapping cage atoms in the 2D V2000 drawing.
        rdDepictor.Compute2DCoords(mol, useRingTemplates=True)
        molblocks.append(Chem.MolToMolBlock(mol))
    frame = standardize_molfile_frame(pd.DataFrame({"molfile": molblocks}))
    assert frame["standard_smiles"].tolist() == smiles


@pytest.mark.parametrize(
    "chembl_id", ["CHEMBL1201098", "CHEMBL1433292"], ids=["cefotetan-2d", "cyanine-unknown-stereo"]
)
def test_molfile_depiction_preserves_explicit_chemistry(
    chembl_id: str, golden_input_smiles: list[dict], golden_expected_output: list[dict]
) -> None:
    source = next(row["smiles"] for row in golden_input_smiles if row["id"] == chembl_id)
    expected = next(row for row in golden_expected_output if row["id"] == chembl_id)
    depicted = Chem.MolFromSmiles(source)
    rdDepictor.Compute2DCoords(depicted)
    block = Chem.MolToMolBlock(depicted)
    result = standardize_one(Chem.MolFromMolBlock(block), key_type="mol", return_mol=True)["result"]

    assert result["smiles_mol"].GetNumConformers() == 1
    assert not result["smiles_mol"].GetConformer().Is3D()
    assert result["smiles"] == expected["cxsmiles"]
    for field in ("smiles_nostereo", "inchi", "inchikey"):
        assert result[field] == expected[field]
    assert Chem.MolToInchi(Chem.MolFromSmiles(result["smiles"])) == result["inchi"]

    frame = standardize_molfile_frame(pd.DataFrame({"molfile": [block]}))
    assert frame.loc[0, "standard_smiles"] == expected["cxsmiles"]
    assert frame.loc[0, "standard_smiles_nostereo"] == expected["smiles_nostereo"]
