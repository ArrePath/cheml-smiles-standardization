"""
Copyright 2022-2026 ArrePath, Inc. and contributors.
Licensed under the Apache License, Version 2.0; see LICENSE for terms.

Canonicalize the spelling of a single, supplied protonation state.
"""

import re
from itertools import combinations
from typing import NamedTuple

from rdkit import Chem

from .connectivity import SmilesStandardizationInvalidInputError
from .standardization import _check_atoms, _coordinate_free_cxsmiles, _same_stereo_graph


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
_AZIDE = tuple(
    Chem.MolFromSmarts("[#6]-" + pattern)
    for pattern in ("[N-;D2;H0]-[N+;D2;H0]#[N+0;D1;H0]", "[N+0;D2;H0]=[N+0;D2;H0]#[N+0;D1;H0]")
)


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

    for pattern in _AZIDE:
        for _, attached, central, terminal in mol.GetSubstructMatches(pattern, maxMatches=0):
            mol.GetAtomWithIdx(attached).SetFormalCharge(0)
            mol.GetAtomWithIdx(central).SetFormalCharge(1)
            mol.GetAtomWithIdx(terminal).SetFormalCharge(-1)
            mol.GetBondBetweenAtoms(attached, central).SetBondType(Chem.BondType.DOUBLE)
            mol.GetBondBetweenAtoms(central, terminal).SetBondType(Chem.BondType.DOUBLE)


def _source(atom: Chem.Atom) -> int:
    # An ordinary H occupies the same ligand slot before and after RemoveHs.
    if atom.GetAtomicNum() == 1 and not atom.GetIsotope() and not atom.GetFormalCharge():
        return -1
    return atom.GetIntProp("_microstateSource") if atom.HasProp("_microstateSource") else atom.GetIdx()


def _composition(mol: Chem.Mol) -> dict[int, tuple[int, int]]:
    return {
        _source(a): (a.GetIsotope(), a.GetTotalNumHs(includeNeighbors=True)) for a in mol.GetAtoms() if _source(a) != -1
    }


def _tetrahedral_parity(atom: Chem.Atom) -> bool:
    neighbors = [_source(other) for other in atom.GetNeighbors()]
    if len(neighbors) == 3:
        neighbors.append(-1)  # RDKit places a virtual fourth ligand last.
    odd = sum(a > b for a, b in combinations(neighbors, 2)) % 2
    return bool(odd) ^ (atom.GetChiralTag() == Chem.ChiralType.CHI_TETRAHEDRAL_CW)


_CIS = (Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOZ)
_TRANS = (Chem.BondStereo.STEREOTRANS, Chem.BondStereo.STEREOE)
_DIRECTIONS = (Chem.BondDir.ENDUPRIGHT, Chem.BondDir.ENDDOWNRIGHT)


def _alkene_parity(bond: Chem.Bond) -> bool:
    # Compare cis/trans with respect to the same ligand at each end even when
    # AssignStereochemistry chooses a different reference atom for E/Z.
    same_side = bond.GetStereo() in _CIS
    left, right = bond.GetBeginAtom(), bond.GetEndAtom()
    for end, opposite, ref in zip((left, right), (right, left), bond.GetStereoAtoms(), strict=True):
        refs = [_source(other) for other in end.GetNeighbors() if other.GetIdx() != opposite.GetIdx()]
        if len(refs) == 1:
            refs.append(-1)
        same_side ^= _source(end.GetOwningMol().GetAtomWithIdx(ref)) != min(refs)
    return same_side


class _Stereo(NamedTuple):
    centers: dict[int, bool]
    alkenes: dict[tuple[int, int], bool]
    groups: set[tuple[Chem.StereoGroupType, frozenset[int]]]


def _stereo(mol: Chem.Mol) -> _Stereo:
    centers = {}
    for atom in mol.GetAtoms():
        tag = atom.GetChiralTag()
        if tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            centers[_source(atom)] = _tetrahedral_parity(atom)
        elif tag != Chem.ChiralType.CHI_UNSPECIFIED:
            raise SmilesStandardizationInvalidInputError("Unsupported non-tetrahedral stereochemistry")

    alkenes = {}
    for bond in mol.GetBonds():
        if bond.GetStereo() in _CIS + _TRANS:
            alkenes[(_source(bond.GetBeginAtom()), _source(bond.GetEndAtom()))] = _alkene_parity(bond)
        elif bond.GetStereo() != Chem.BondStereo.STEREONONE:
            raise SmilesStandardizationInvalidInputError("Unsupported bond stereochemistry")

    groups = {(g.GetGroupType(), frozenset(_source(a) for a in g.GetAtoms())) for g in mol.GetStereoGroups()}
    members = [a.GetIdx() for g in mol.GetStereoGroups() for a in g.GetAtoms()]
    if len(members) != len(set(members)):
        raise SmilesStandardizationInvalidInputError("Overlapping enhanced stereo groups")
    return _Stereo(centers, alkenes, groups)


def _stereo_from_directions(mol: Chem.Mol) -> _Stereo:
    directed = {b.GetIdx() for b in mol.GetBonds() if b.GetBondDir() in _DIRECTIONS}
    Chem.SetBondStereoFromDirections(mol)
    # An orphan slash or an internally conflicting set of slashes can vanish
    # even before AssignStereochemistry cleans non-stereogenic centers.
    encoded = {
        neighbor.GetIdx()
        for bond in mol.GetBonds()
        if bond.GetStereo() in _CIS + _TRANS
        for end in (bond.GetBeginAtom(), bond.GetEndAtom())
        for neighbor in end.GetBonds()
        if neighbor.GetBondDir() in _DIRECTIONS
    }
    if directed != encoded:
        raise SmilesStandardizationInvalidInputError("input_stereo_ignored")
    return _stereo(mol)


def _input_stereo(mol: Chem.Mol, smiles: str, params: Chem.SmilesParserParams) -> _Stereo:
    """Check stereo annotations that RDKit can discard or overwrite while parsing CX."""
    if not mol.HasProp("_CXSMILES_Data"):
        return _stereo_from_directions(mol)

    base, extension = smiles.split(maxsplit=1)
    if extension != mol.GetProp("_CXSMILES_Data"):
        raise SmilesStandardizationInvalidInputError("Unexpected text after the CXSMILES block")
    cx = re.sub(r"\$[^$]*\$", "", extension)
    # Global racemic flags and explicitly unknown stereo have no supported
    # single-key representation. RDKit silently drops some of these fields.
    if re.search(r"(?:\||,)(?:r(?=,|\||:)|w:|ctu:)", cx):
        raise SmilesStandardizationInvalidInputError("input_stereo_ignored")
    for members in re.findall(r"(?:\||,)(?:a|[&o]\d+):(\d+(?:,\d+)*)", cx):
        if any(int(idx) >= mol.GetNumAtoms() for idx in members.split(",")):
            raise SmilesStandardizationInvalidInputError("input_stereo_ignored")

    for pairs in re.findall(r"(?:\||,)w[UD]:(\d+\.\d+(?:,\d+\.\d+)*)", cx):
        # RDKit interprets CX wedging only in the presence of coordinates.
        if not mol.GetNumConformers():
            raise SmilesStandardizationInvalidInputError("input_stereo_ignored")
        for pair in pairs.split(","):
            atom, bond_index = map(int, pair.split("."))
            if atom >= mol.GetNumAtoms() or bond_index >= mol.GetNumBonds():
                raise SmilesStandardizationInvalidInputError("input_stereo_ignored")

    for bond in mol.GetBonds():
        if (
            bond.HasProp("_MolFileBondCfg")
            and bond.GetIntProp("_MolFileBondCfg") in (1, 3)
            and bond.GetBeginAtom().GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
        ):
            raise SmilesStandardizationInvalidInputError("input_stereo_ignored")

    # CX c/t fields encode geometry directly on the bond. Reading slash
    # directions can overwrite those fields when the two spellings conflict.
    cis_trans = [b.GetStereo() for b in mol.GetBonds() if b.GetStereo() in _CIS + _TRANS]
    cx_alkenes = _stereo(mol).alkenes
    parsed = _stereo_from_directions(mol)
    for field, geometry in (("c", _CIS), ("t", _TRANS)):
        entries = re.findall(rf"(?:\||,){field}:(\d+(?:,\d+)*)", cx)
        if sum(len(entry.split(",")) for entry in entries) > sum(tag in geometry for tag in cis_trans):
            raise SmilesStandardizationInvalidInputError("input_stereo_ignored")
    if not cx_alkenes.items() <= parsed.alkenes.items():
        raise SmilesStandardizationInvalidInputError("input_stereo_ignored")

    # CX wedges/coordinates can override an explicit SMILES tag during parsing.
    if "@" in base or "/" in base or "\\" in base:
        plain = Chem.MolFromSmiles(base, params)
        plain.UpdatePropertyCache(strict=False)
        declared = _stereo_from_directions(plain)
        if not (
            declared.centers.items() <= parsed.centers.items() and declared.alkenes.items() <= parsed.alkenes.items()
        ):
            raise SmilesStandardizationInvalidInputError("input_stereo_ignored")
    if cx_alkenes:
        Chem.SetDoubleBondNeighborDirections(mol)
    return parsed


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
    stereo = _input_stereo(mol, smiles, params)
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
    if _stereo(mol) != stereo:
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
    if not isinstance(smiles, str) or not smiles.strip():
        raise SmilesStandardizationInvalidInputError("Expected a nonempty SMILES string")
    smiles = smiles.strip()
    if len(smiles.splitlines()) != 1:
        raise SmilesStandardizationInvalidInputError("Expected a single SMILES record")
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
