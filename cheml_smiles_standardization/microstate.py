"""
Copyright 2022-2026 ArrePath, Inc. and contributors.
Licensed under the Apache License, Version 2.0; see LICENSE for terms.

Canonicalize the spelling of a single, supplied protonation state.
"""

from typing import NamedTuple

from rdkit import Chem

from ._stereo import _input_stereo, _ligand_index, _stereo
from .connectivity import SmilesStandardizationInvalidInputError
from .standardization import (
    _check_atoms,
    _coordinate_free_cxsmiles,
    _normalize_organic_azides,
    _same_stereo_graph,
    _single_smiles_record,
)


class MicrostateResult(NamedTuple):
    """Canonical isomeric CXSMILES and total formal charge of the supplied microstate."""

    microstate_smiles: str
    net_charge: int


# The queries describe the whole valence environment of each edited atom.
# Edits retain atom and bond indices, including neighbor order at chiral sulfur.
_NITRO = tuple(
    Chem.MolFromSmarts("[!$([#8;D1;H0])]-" + pattern)
    for pattern in ("[N+0;D3;H0](=[O+0;D1;H0])=[O+0;D1;H0]", "[N+;D3;H0](=[O+0;D1;H0])-[O-;D1;H0]")
)
_SULFOXIDE = Chem.MolFromSmarts("[#6]-[S+;D3;H0](-[#6])-[O-;D1;H0]")


def _normalize_valence(mol: Chem.Mol) -> None:
    for pattern in _NITRO:
        for _, nitrogen, first, second in mol.GetSubstructMatches(pattern, maxMatches=0):
            # Labelled oxygens make the choice of resonance drawing observable.
            double, single = sorted((first, second), key=lambda i: mol.GetAtomWithIdx(i).GetIsotope())
            mol.GetAtomWithIdx(nitrogen).SetFormalCharge(1)
            mol.GetAtomWithIdx(double).SetFormalCharge(0)
            mol.GetAtomWithIdx(single).SetFormalCharge(-1)
            mol.GetBondBetweenAtoms(nitrogen, double).SetBondType(Chem.BondType.DOUBLE)
            mol.GetBondBetweenAtoms(nitrogen, single).SetBondType(Chem.BondType.SINGLE)

    for _, sulfur, _, oxygen in mol.GetSubstructMatches(_SULFOXIDE, maxMatches=0):
        mol.GetAtomWithIdx(sulfur).SetFormalCharge(0)
        mol.GetAtomWithIdx(oxygen).SetFormalCharge(0)
        mol.GetBondBetweenAtoms(sulfur, oxygen).SetBondType(Chem.BondType.DOUBLE)

    _normalize_organic_azides(mol)


def _composition(mol: Chem.Mol) -> dict[int, tuple[int, int]]:
    return {
        a.GetIntProp("_microstateSource"): (a.GetIsotope(), a.GetTotalNumHs(includeNeighbors=True))
        for a in mol.GetAtoms()
        if _ligand_index(a) != -1
    }


def _microstate_mol(smiles: str, bad_atoms_check: bool, wildcard_check: bool) -> Chem.Mol:
    params = Chem.SmilesParserParams()
    params.sanitize = params.removeHs = params.parseName = False
    mol = Chem.MolFromSmiles(smiles, params)
    if mol is None or not mol.GetNumAtoms():
        raise SmilesStandardizationInvalidInputError("Could not parse microstate")
    if len(Chem.GetMolFrags(mol)) != 1:
        raise SmilesStandardizationInvalidInputError("Microstate must be a single connected structure")
    _check_atoms(mol, bad_atoms_check=bad_atoms_check, wildcard_check=wildcard_check)
    groups = Chem.GetMolSubstanceGroups(mol)
    if mol.HasProp("_molLinkNodes") or any(group.GetProp("TYPE") != "DAT" for group in groups):
        raise SmilesStandardizationInvalidInputError("Structural substance groups and link nodes are unsupported")
    Chem.ClearMolSubstanceGroups(mol)  # Data SGroups are annotations.
    for atom in mol.GetAtoms():
        # Public atom properties include arbitrary CX metadata and atom maps.
        for prop in atom.GetPropNames():
            atom.ClearProp(prop)
        atom.SetIntProp("_microstateSource", atom.GetIdx())
    mol.UpdatePropertyCache(strict=False)
    stereo = _input_stereo(mol, smiles, microstate=True)
    if any(
        a.GetChiralTag()
        not in (
            Chem.ChiralType.CHI_TETRAHEDRAL_CCW,
            Chem.ChiralType.CHI_TETRAHEDRAL_CW,
            Chem.ChiralType.CHI_UNSPECIFIED,
        )
        for a in mol.GetAtoms()
    ):
        raise SmilesStandardizationInvalidInputError("Unsupported non-tetrahedral stereochemistry")
    if any(
        b.GetStereo() in (Chem.BondStereo.STEREOANY, Chem.BondStereo.STEREOATROPCW, Chem.BondStereo.STEREOATROPCCW)
        for b in mol.GetBonds()
    ):
        raise SmilesStandardizationInvalidInputError("Unsupported bond stereochemistry")
    composition = _composition(mol)
    # Bracket SMILES radicals may be inferred during sanitization. Only the
    # radical counts already supplied by the input are constraints here.
    radicals = {a.GetIdx(): a.GetNumRadicalElectrons() for a in mol.GetAtoms() if a.GetNumRadicalElectrons()}
    charge = Chem.GetFormalCharge(mol)
    _normalize_valence(mol)
    flags = Chem.SanitizeFlags
    Chem.SanitizeMol(mol, flags.SANITIZE_ALL ^ flags.SANITIZE_CLEANUP ^ flags.SANITIZE_CLEANUP_ORGANOMETALLICS)
    if any(mol.GetAtomWithIdx(idx).GetNumRadicalElectrons() != count for idx, count in radicals.items()):
        raise SmilesStandardizationInvalidInputError("Explicit radical count changed")
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    mol = Chem.RemoveHs(mol, Chem.RemoveHsParameters(), sanitize=False)
    mol.UpdatePropertyCache()
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    if _stereo(mol, [a.GetIntProp("_microstateSource") for a in mol.GetAtoms()]) != stereo:
        raise SmilesStandardizationInvalidInputError("input_stereo_ignored")
    if Chem.GetFormalCharge(mol) != charge or _composition(mol) != composition:
        raise SmilesStandardizationInvalidInputError("Microstate charge, hydrogen occupancy or isotopes changed")
    return mol


def standardize_microstate(
    smiles: str, *, bad_atoms_check: bool = True, wildcard_check: bool = True
) -> MicrostateResult:
    """Canonicalize one connected structure while preserving its supplied protonation state.

    Args:
        smiles: Input SMILES or CXSMILES.
        bad_atoms_check: Reject atoms outside the package's usual element set.
        wildcard_check: Reject wildcard atoms.

    Returns:
        The canonical coordinate-free CXSMILES and its net formal charge.

    Raises:
        SmilesStandardizationInvalidInputError: The input is invalid, disconnected,
            loses specified stereo or cannot yield a stable key.
        SmilesStandardizationBadAtomsError: An element failed the element check.
        SmilesStandardizationWildcardError: A wildcard failed the wildcard check.
    """
    smiles = _single_smiles_record(smiles)
    if not smiles:
        raise SmilesStandardizationInvalidInputError("Expected a nonempty SMILES string")
    try:
        mol = _microstate_mol(smiles, bad_atoms_check, wildcard_check)
        result = MicrostateResult(_coordinate_free_cxsmiles(mol), Chem.GetFormalCharge(mol))
        reread = _microstate_mol(result.microstate_smiles, bad_atoms_check, wildcard_check)
        if (
            _coordinate_free_cxsmiles(reread) != result.microstate_smiles
            or Chem.GetFormalCharge(reread) != result.net_charge
        ):
            raise SmilesStandardizationInvalidInputError("Microstate CXSMILES is not idempotent")
        # A writer can converge on a different stereoisomer after the first pass.
        match = Chem.SubstructMatchParameters()
        match.useChirality = match.useEnhancedStereo = True
        if not _same_stereo_graph(mol, reread, match):
            raise SmilesStandardizationInvalidInputError("input_stereo_ignored")
    except Chem.rdchem.MolSanitizeException as exc:
        raise SmilesStandardizationInvalidInputError(str(exc)) from exc
    return result
