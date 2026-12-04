"""Tests for Uncharger stereo cleanup and standardize_orbit."""

from itertools import pairwise

import pytest
from rdkit import Chem

import cheml_smiles_standardization.standardization as std_module
from cheml_smiles_standardization import (
    SmilesStandardizationBadAtomsError,
    SmilesStandardizationError,
    SmilesStandardizationInvalidInputError,
    standardize_one,
    standardize_orbit,
)


@pytest.mark.parametrize(
    ("charged_input", "expected_smiles"),
    [
        # Protonated tertiary amine: neutral 3-coordinate N is not a tetrahedral stereocenter.
        ("C[N@H+](CC)CCC", "CCCN(C)CC"),
        ("C[N@@H+](CC)CCC", "CCCN(C)CC"),
        # 1,4-substituted piperidine: deprotonation removes both the N center and ring cis/trans stereo.
        ("C[C@H]1CC[N@H+](C)CC1", "CC1CCN(C)CC1"),
        # Charged center that becomes symmetric after neutralizing the carboxylate.
        ("C[C@H](C(=O)[O-])C(=O)O", "CC(C(=O)O)C(=O)O"),
        ("N[C@H](C(=O)[O-])C(=O)O", "NC(C(=O)O)C(=O)O"),
    ],
)
def test_standardize_one_clears_stale_stereo_after_uncharger(charged_input, expected_smiles):
    first = standardize_one(charged_input)["result"]
    second = standardize_one(first["smiles"])["result"]
    assert first["smiles"] == expected_smiles
    assert second["smiles"] == first["smiles"]
    assert second["smiles_nostereo"] == first["smiles_nostereo"]


def test_standardize_one_preserves_valid_stereo_and_enhanced_stereo_after_uncharger():
    charged_chiral = standardize_one("C[C@H](C(=O)[O-])c1ccccc1 |&1:1|")["result"]
    neutral_chiral = standardize_one("C[C@H](C(=O)O)c1ccccc1 |&1:1|")["result"]
    assert charged_chiral["smiles"] == "C[C@H](C(=O)O)c1ccccc1 |&1:1|"
    assert charged_chiral["smiles"] == neutral_chiral["smiles"]
    assert standardize_one(charged_chiral["smiles"])["result"]["smiles"] == charged_chiral["smiles"]


def test_standardize_orbit_idempotent_molecule_returns_single_entry_excluding_raw():
    orbit = standardize_orbit("CC(=O)O.[Na+]")
    assert len(orbit) == 1
    assert orbit[0]["status"] == "ok"
    assert orbit[0]["result"]["query"] == "CC(=O)O.[Na+]"
    assert orbit[0]["result"]["smiles"] == "CC(=O)O"
    assert orbit[0]["result"]["smiles_nostereo"] == "CC(=O)O"


def test_standardize_orbit_closes_synthetic_cubane_two_cycle_from_either_side():
    # Synthetic 1,4-disubstituted cubane whose cage stereo enters an RDKit 2-cycle.
    form_a = "CN[C@]12[C@H]3[C@@H]4[C@H]1[C@H]1[C@@H]2[C@H]3[C@@]41[C@@H](C)C(=O)O"
    form_b = "CN[C@]12[C@H]3[C@H]4[C@H]1[C@@H]1[C@@H]2[C@H]3[C@@]41[C@@H](C)C(=O)O"

    orbit_from_a = standardize_orbit(form_a)
    orbit_from_b = standardize_orbit(form_b)

    pairs_a = {(entry["result"]["smiles"], entry["result"]["smiles_nostereo"]) for entry in orbit_from_a}
    pairs_b = {(entry["result"]["smiles"], entry["result"]["smiles_nostereo"]) for entry in orbit_from_b}

    assert len(orbit_from_a) == 2
    assert pairs_a == pairs_b
    assert {smiles for smiles, _ in pairs_a} == {form_a, form_b}
    assert len({nostereo for _, nostereo in pairs_a}) == 1


def test_standardize_orbit_supports_non_smiles_input_key_types():
    inchi_orbit = standardize_orbit("InChI=1S/CH4/h1H4", key_type="inchi")
    assert len(inchi_orbit) == 1
    assert inchi_orbit[0]["result"]["key_type"] == "inchi"
    assert inchi_orbit[0]["result"]["smiles"] == "C"

    mol = Chem.MolFromSmiles("C[N@H+](CC)CCC")
    mol_orbit = standardize_orbit(mol, key_type="mol")
    assert len(mol_orbit) == 1
    assert mol_orbit[0]["result"]["key_type"] == "mol"
    assert mol_orbit[0]["result"]["smiles"] == "CCCN(C)CC"


def test_standardize_orbit_rejects_invalid_and_disallowed_inputs():
    with pytest.raises(SmilesStandardizationInvalidInputError):
        standardize_orbit("not-a-smiles")
    with pytest.raises(SmilesStandardizationBadAtomsError):
        standardize_orbit("[Fe]", bad_atoms_check=True)


@pytest.mark.parametrize("bad_steps", [0, -1, True, False, 1.5])
def test_standardize_orbit_rejects_invalid_max_steps(bad_steps):
    with pytest.raises(ValueError, match="max_steps"):
        standardize_orbit("CCO", max_steps=bad_steps)


def _simulate_writer(monkeypatch: pytest.MonkeyPatch, next_smiles: dict[str, str]) -> None:
    # Keep the cleaned molecule and its identifiers real while forcing rare writer behavior.
    standardize_once = std_module._standardize_once

    def simulated_pass(key: str, *args: object, **kwargs: object) -> dict:
        outcome = standardize_once(key, *args, **kwargs)
        outcome["result"]["smiles"] = next_smiles[key]
        return outcome

    monkeypatch.setattr(std_module, "_standardize_once", simulated_pass)


def test_standardize_raises_when_orbit_does_not_close(monkeypatch: pytest.MonkeyPatch) -> None:
    raw = "C1CCCCC1"
    spellings = [raw, *(f"C%{i}CCCCC%{i}" for i in range(10, 30))]
    _simulate_writer(monkeypatch, dict(pairwise(spellings)))
    with pytest.raises(SmilesStandardizationError, match="did not close within 3 steps"):
        standardize_orbit(raw, max_steps=3)
    with pytest.raises(SmilesStandardizationError, match="did not close"):
        standardize_one(raw)
    failed = standardize_one(raw, forgiving=True)
    assert "did not close" in failed["status"]
    assert failed["result"]["query"] == raw
    assert failed["result"]["smiles"] is None


@pytest.mark.parametrize("successor", ["CCO", "OCC"], ids=("fixed-point", "two-cycle"))
def test_standardize_discards_transient_before_selecting_key(monkeypatch: pytest.MonkeyPatch, successor: str) -> None:
    # The transient C(C)O sorts before both periodic spellings of ethanol.
    raw = "[CH3][CH2][OH]"
    _simulate_writer(monkeypatch, {raw: "C(C)O", "C(C)O": "OCC", "OCC": "CCO", "CCO": successor})
    assert [entry["result"]["smiles"] for entry in standardize_orbit(raw)] == ["C(C)O", "OCC", "CCO"]
    result = standardize_one(raw)["result"]
    assert result["query"] == raw
    assert result["smiles"] == standardize_one("CCO")["result"]["smiles"] == "CCO"
    assert result["inchikey"] == "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"


@pytest.mark.parametrize("orbit", ["direct-fixed-point", "transient-to-fixed-point", "two-cycle"])
def test_standardize_rejects_loss_of_enhanced_stereo(monkeypatch: pytest.MonkeyPatch, orbit: str) -> None:
    # These three distinct enhanced-stereo states share an InChI.
    absolute = "C[C@H](O)C(=O)O"
    relative = absolute + " |&1:1|"
    raw = absolute + " |o1:1|"
    first = absolute if orbit == "direct-fixed-point" else relative
    _simulate_writer(
        monkeypatch, {raw: first, relative: absolute, absolute: relative if orbit == "two-cycle" else absolute}
    )
    with pytest.raises(SmilesStandardizationError):
        standardize_one(raw)
    failed = standardize_one(raw, forgiving=True, return_mol=True)
    assert failed["status"] != "ok"
    assert failed["result"]["query"] == raw
    assert failed["result"]["key_type"] == "smiles"
    assert all(failed["result"][field] is None for field in ("smiles", "smiles_nostereo", "inchi", "inchikey"))


def test_standardize_orbit_max_steps_one_allows_idempotent_but_rejects_two_cycle():
    assert len(standardize_orbit("CCO", max_steps=1)) == 1
    cubane = "CN[C@]12[C@H]3[C@@H]4[C@H]1[C@H]1[C@@H]2[C@H]3[C@@]41[C@@H](C)C(=O)O"
    with pytest.raises(SmilesStandardizationError, match="did not close within 1 steps"):
        standardize_orbit(cubane, max_steps=1)


def test_standardize_one_is_invariant_to_atom_order_on_spiro_dioxane_ring_stereo():
    # ChEMBL 1781265: dependent spiro-dioxane ring stereo where RDKit's
    # chirality-aware CanonicalRankAtoms assigns atom-order-dependent ranks.
    canonical = "CO[C@H]1CO[C@@]2(CN(c3ncc(C(=O)O)s3)CC[C@H]2NC(=O)c2[nH]c(C)c(Cl)c2Cl)OC1"
    renumbered = "N1(c2sc(C(O)=O)cn2)CC[C@@H](NC(c2c(Cl)c(Cl)c(C)[nH]2)=O)[C@]2(OC[C@H](OC)CO2)C1"
    diastereomer = "CO[C@@H]1CO[C@@]2(CN(c3ncc(C(=O)O)s3)CC[C@H]2NC(=O)c2[nH]c(C)c(Cl)c2Cl)OC1"

    base = standardize_one(canonical, bad_atoms_check=True, wildcard_check=True)["result"]
    alt = standardize_one(renumbered, bad_atoms_check=True, wildcard_check=True)["result"]
    other = standardize_one(diastereomer, bad_atoms_check=True, wildcard_check=True)["result"]

    for field in ("smiles", "smiles_nostereo", "inchi", "inchikey"):
        assert alt[field] == base[field]
    assert other["smiles"] != base["smiles"]
    assert other["smiles_nostereo"] == base["smiles_nostereo"]


@pytest.mark.parametrize(
    ("left_smiles", "right_smiles", "expected"),
    [
        # Meso compound vs reverse atom order (identical) and enantiomer (distinct)
        ("F[C@H](Cl)CCCC[C@H](Cl)F", "F[C@@H](Cl)CCCC[C@@H](Cl)F", True),
        ("F[C@H](Cl)CCCC[C@H](Cl)F", "F[C@H](Cl)CCCC[C@@H](Cl)F", False),
        # 1,4-disubstituted cyclohexane cis vs trans ring stereochemistry
        ("C[C@H]1CC[C@@H](C)CC1", "C[C@@H]1CC[C@H](C)CC1", True),
        ("C[C@H]1CC[C@@H](C)CC1", "C[C@H]1CC[C@H](C)CC1", False),
        # Non-stereogenic symmetric diphenyl attached to an asymmetric chiral center
        ("O[C@H](C)C(c1ccccc1)(c1ccccc1)C", "CC(c1ccccc1)(c1ccccc1)[C@@H](C)O", True),
        ("O[C@H](C)C(c1ccccc1)(c1ccccc1)C", "O[C@@H](C)C(c1ccccc1)(c1ccccc1)C", False),
        # Enhanced stereo AND group invariance vs diastereomer and absolute
        ("C[C@H](O)[C@H](O)C |&1:1,3|", "C[C@@H](O)[C@@H](O)C |&1:1,3|", True),
        ("C[C@H](O)[C@H](O)C |&1:1,3|", "C[C@H](O)[C@@H](O)C |&1:1,3|", False),
        ("C[C@H](O)[C@H](O)C |&1:1,3|", "C[C@H](O)[C@H](O)C", False),
    ],
)
def test_same_stereo_graph_preserves_symmetric_and_enhanced_stereo_distinctions(
    left_smiles: str, right_smiles: str, expected: bool
) -> None:
    params = Chem.SubstructMatchParameters()
    params.useChirality = True
    params.useEnhancedStereo = True
    left = Chem.MolFromSmiles(left_smiles)
    right = Chem.MolFromSmiles(right_smiles)
    assert std_module._same_stereo_graph(left, right, params) is expected


def test_same_stereo_graph_handles_repetitive_molecule_mismatch_without_backtracking() -> None:
    # CHEMBL3085476 has 36 non-stereogenic symmetry classes of size 2 (2^36 automorphisms).
    big = (
        "CC1(C)SC(C(NC(=O)Cc2ccccc2)C(=O)NCCCC[C@@H](N)C(=O)"
        "N[C@H](CCCCNC(=O)C(NC(=O)Cc2ccccc2)C2N[C@H](C(=O)O)C(C)(C)S2)C(=O)"
        "N[C@@H](CCCCNC(=O)C(NC(=O)Cc2ccccc2)C2N[C@@H](C(=O)O)C(C)(C)S2)C(=O)"
        "N[C@H](CCCCNC(=O)C(NC(=O)Cc2ccccc2)C2N[C@@H](C(=O)O)C(C)(C)S2)C(=O)"
        "N[C@@H](CCCCNC(=O)C(NC(=O)Cc2ccccc2)C2N[C@H](C(=O)O)C(C)(C)S2)C(=O)"
        "N[C@H](CCCCNC(=O)C(NC(=O)Cc2ccccc2)C2N[C@H](C(=O)O)C(C)(C)S2)C(=O)"
        "N[C@@H](CCCCNC(=O)C(NC(=O)Cc2ccccc2)C2N[C@H](C(=O)O)C(C)(C)S2)C(=O)"
        "N[C@H](CCCCNC(=O)C(NC(=O)Cc2ccccc2)C2N[C@@H](C(=O)O)C(C)(C)S2)C(=O)"
        "N[C@@H](CCCCNC(=O)C(NC(=O)Cc2ccccc2)C2N[C@H](C(=O)O)C(C)(C)S2)C(=O)"
        "N[C@H](CCCCNC(=O)C(NC(=O)Cc2ccccc2)C2N[C@H](C(=O)O)C(C)(C)S2)C(=O)"
        "N[C@@H](CCCCNC(=O)C(NC(=O)Cc2ccccc2)C2N[C@H](C(=O)O)C(C)(C)S2)C(=O)"
        "N[C@@H](CCCCNC(=O)C(NC(=O)Cc2ccccc2)C2N[C@@H](C(=O)O)C(C)(C)S2)C(=O)O)N[C@@H]1C(=O)O"
    )
    flipped = big[:-12] + big[-12:].replace("@@", "@")
    mol_big = Chem.MolFromSmiles(big)
    mol_alt = Chem.MolFromSmiles(Chem.MolToSmiles(mol_big, rootedAtAtom=100))
    mol_flipped = Chem.MolFromSmiles(flipped)

    params = Chem.SubstructMatchParameters()
    params.useChirality = True
    params.useEnhancedStereo = True
    assert std_module._same_stereo_graph(mol_big, mol_alt, params) is True
    assert std_module._same_stereo_graph(mol_big, mol_flipped, params) is False
    # Caller's SubstructMatchParameters must not be mutated.
    assert list(params.atomProperties) == []
    assert params.uniquify is True


def test_same_stereo_graph_bounds_repeated_ring_stereo_fallback() -> None:
    # 20 repeated trans-1,4-cyclohexylene units produce 2^20 stereo-coupled symmetries.
    chain = "C" + "N[C@H]1CC[C@@H](CC1)C(=O)" * 20 + "O"
    mol_chain = Chem.MolFromSmiles(chain)
    mol_enh = Chem.MolFromSmiles(chain + " |&1:2,5|")
    idx = chain.rfind("[C@@H]")
    mol_flipped = Chem.MolFromSmiles(chain[:idx] + "[C@H]" + chain[idx + len("[C@@H]") :])

    params = Chem.SubstructMatchParameters()
    params.useChirality = True
    params.useEnhancedStereo = True
    # Enhanced-stereo count mismatch rejects immediately without entering fallback VF2.
    assert std_module._same_stereo_graph(mol_chain, mol_enh, params) is False
    # Single-center flip with 2^20 stereo-coupled symmetries stops at the match budget.
    with pytest.raises(SmilesStandardizationError, match="match budget"):
        std_module._same_stereo_graph(mol_chain, mol_flipped, params)
