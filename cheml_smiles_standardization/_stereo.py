"""
Copyright 2022-2026 ArrePath, Inc. and contributors.
Licensed under the Apache License, Version 2.0; see LICENSE for terms.

Read specified stereo before RDKit cleanup and compare configurations across graph edits.
"""

import re
from itertools import combinations
from typing import NamedTuple

from rdkit import Chem

from .connectivity import SmilesStandardizationInvalidInputError


def _ligand_index(atom: Chem.Atom, source_indices: list[int] | None = None) -> int:
    # An ordinary H occupies the same ligand slot before and after RemoveHs.
    if atom.GetAtomicNum() == 1 and not atom.GetIsotope() and not atom.GetFormalCharge():
        return -1
    return source_indices[atom.GetIdx()] if source_indices is not None else atom.GetIdx()


def _tetrahedral_parity(atom: Chem.Atom, indices: list[int]) -> bool:
    neighbors = [indices[other.GetIdx()] for other in atom.GetNeighbors()]
    if len(neighbors) == 3:
        neighbors.append(-1)  # RDKit places a virtual fourth ligand last.
    odd = sum(a > b for a, b in combinations(neighbors, 2)) % 2
    return bool(odd) ^ (atom.GetChiralTag() == Chem.ChiralType.CHI_TETRAHEDRAL_CW)


_CIS = (Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOZ)
_TRANS = (Chem.BondStereo.STEREOTRANS, Chem.BondStereo.STEREOE)
_ATROP = (Chem.BondStereo.STEREOATROPCW, Chem.BondStereo.STEREOATROPCCW)
_DIRECTIONS = (Chem.BondDir.ENDUPRIGHT, Chem.BondDir.ENDDOWNRIGHT)


def _alkene_parity(bond: Chem.Bond, indices: list[int]) -> bool:
    # Compare cis/trans with respect to the same ligand at each end even when
    # AssignStereochemistry chooses a different reference atom for E/Z.
    same_side = bond.GetStereo() in _CIS
    left, right = bond.GetBeginAtom(), bond.GetEndAtom()
    for end, opposite, ref in zip((left, right), (right, left), bond.GetStereoAtoms(), strict=True):
        refs = [indices[other.GetIdx()] for other in end.GetNeighbors() if other.GetIdx() != opposite.GetIdx()]
        if len(refs) == 1:
            refs.append(-1)
        same_side ^= indices[ref] != min(refs)
    return same_side


def _unknown_bond_stereo(bond: Chem.Bond) -> bool:
    # RDKit stores CX wavy bonds on the raw graph as a private property and
    # uses a bond direction when the SMILES reader removes hydrogens.
    return (
        bond.HasProp("_UnknownStereo")
        or bond.GetBondDir() == Chem.BondDir.UNKNOWN
        or bond.GetStereo() == Chem.BondStereo.STEREOANY
    )


def _has_unknown_configuration(mol: Chem.Mol) -> bool:
    if not any(_unknown_bond_stereo(b) for b in mol.GetBonds()):
        return False
    perceived = Chem.Mol(mol)
    # FindPotentialStereo uses the bond direction to detect unknown E/Z
    # from a neighboring wavy bond. Raw CX input can carry only the property.
    for bond in perceived.GetBonds():
        if bond.HasProp("_UnknownStereo"):
            bond.SetBondDir(Chem.BondDir.UNKNOWN)
    return any(info.specified == Chem.StereoSpecified.Unknown for info in Chem.FindPotentialStereo(perceived))


class _Stereo(NamedTuple):
    centers: dict[int, bool | tuple[Chem.ChiralType, int]]
    alkenes: dict[tuple[int, int], bool]
    other_bonds: dict[tuple[int, int], Chem.BondStereo]
    groups: set[tuple[Chem.StereoGroupType, frozenset[int | tuple[int, int]]]]


def _stereo(mol: Chem.Mol, source_indices: list[int] | None = None) -> _Stereo:
    indices = [_ligand_index(atom, source_indices) for atom in mol.GetAtoms()]
    centers = {}
    for atom in mol.GetAtoms():
        tag = atom.GetChiralTag()
        if tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            centers[indices[atom.GetIdx()]] = _tetrahedral_parity(atom, indices)
        elif tag != Chem.ChiralType.CHI_UNSPECIFIED:
            # Non-tetrahedral SMILES uses a permutation relative to neighbor order.
            perm = atom.GetIntProp("_chiralPermutation") if atom.HasProp("_chiralPermutation") else 0
            centers[indices[atom.GetIdx()]] = (tag, perm)

    alkenes = {}
    other_bonds = {}
    for bond in mol.GetBonds():
        ends = (indices[bond.GetBeginAtomIdx()], indices[bond.GetEndAtomIdx()])
        if bond.GetStereo() in _CIS + _TRANS:
            alkenes[ends] = _alkene_parity(bond, indices)
        elif bond.GetStereo() in _ATROP:
            other_bonds[ends] = bond.GetStereo()
        elif _unknown_bond_stereo(bond):
            other_bonds[ends] = Chem.BondStereo.STEREOANY

    groups = set()
    seen = set()
    for group in mol.GetStereoGroups():
        # Before stereo assignment CX groups identify an atropisomeric axis by
        # either endpoint. After assignment RDKit puts the bond into the group.
        members = {(indices[b.GetBeginAtomIdx()], indices[b.GetEndAtomIdx()]) for b in group.GetBonds()}
        for atom in group.GetAtoms():
            axes = [b for b in atom.GetBonds() if b.GetStereo() in _ATROP]
            if axes and atom.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
                members.update((indices[b.GetBeginAtomIdx()], indices[b.GetEndAtomIdx()]) for b in axes)
            else:
                members.add(indices[atom.GetIdx()])
        if seen.intersection(members):
            raise SmilesStandardizationInvalidInputError("Overlapping enhanced stereo groups")
        seen.update(members)
        groups.add((group.GetGroupType(), frozenset(members)))
    return _Stereo(centers, alkenes, other_bonds, groups)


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


def _sanitized_stereo(mol: Chem.Mol) -> _Stereo:
    checked = Chem.Mol(mol)
    Chem.SanitizeMol(checked)
    Chem.AssignStereochemistry(checked, cleanIt=True, force=True)
    return _stereo(checked)


def _input_stereo(mol: Chem.Mol, smiles: str, *, microstate: bool) -> _Stereo:
    """Check stereo annotations that RDKit can discard or overwrite while parsing CX."""
    if not mol.HasProp("_CXSMILES_Data"):
        return _stereo_from_directions(mol)

    base, remainder = smiles.strip().split(maxsplit=1)
    extension = mol.GetProp("_CXSMILES_Data")
    trailing = remainder.removeprefix(extension)
    if trailing and (microstate or not trailing[0].isspace()):
        raise SmilesStandardizationInvalidInputError("Unexpected text after the CXSMILES block")
    cx = re.sub(r"\$[^$]*\$", "", extension)
    # Global racemic flags and explicitly unknown stereo have no supported
    # single-key representation. RDKit silently drops some of these fields.
    if re.search(r"(?:\||,)r(?=,|\||:)", cx) or microstate and re.search(r"(?:\||,)(?:w|ctu):", cx):
        raise SmilesStandardizationInvalidInputError("input_stereo_ignored")
    for members in re.findall(r"(?:\||,)(?:a|[&o]\d+):(\d+(?:,\d+)*)", cx):
        if any(int(idx) >= mol.GetNumAtoms() for idx in members.split(",")):
            raise SmilesStandardizationInvalidInputError("input_stereo_ignored")

    # RDKit maps CX bond indices (including ring closures) onto its own
    # bond order, but will also attach them to singles. Acyclic c/t can be
    # written with slashes; RDKit only writes ctu on rings.
    for field, tag in (
        ("c", Chem.BondStereo.STEREOCIS),
        ("t", Chem.BondStereo.STEREOTRANS),
        ("ctu", Chem.BondStereo.STEREOANY),
    ):
        entries = re.findall(rf"(?:\||,){field}:(\d+(?:,\d+)*)", cx)
        if entries:
            marked = [b for b in mol.GetBonds() if b.GetStereo() == tag]
            if sum(len(entry.split(",")) for entry in entries) > len(marked) or any(
                b.GetBondType() != Chem.BondType.DOUBLE or (field == "ctu" and not b.IsInRing()) for b in marked
            ):
                raise SmilesStandardizationInvalidInputError("input_stereo_ignored")
    entries = re.findall(r"(?:\||,)w:(\d+\.\d+(?:,\d+\.\d+)*)", cx)
    if entries and sum(len(entry.split(",")) for entry in entries) > sum(
        b.HasProp("_UnknownStereo") for b in mol.GetBonds()
    ):
        raise SmilesStandardizationInvalidInputError("input_stereo_ignored")

    # Tetrahedral wedging needs coordinates. Axial stereo uses a wedge on
    # a bond adjacent to the atropisomeric axis, even without coordinates.
    atrop_ends = {
        atom_idx
        for bond in mol.GetBonds()
        if bond.GetStereo() in _ATROP
        for atom_idx in (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
    }
    for pairs in re.findall(r"(?:\||,)w[UD]:(\d+\.\d+(?:,\d+\.\d+)*)", cx):
        for pair in pairs.split(","):
            atom, bond_index = map(int, pair.split("."))
            if (
                atom >= mol.GetNumAtoms()
                or bond_index >= mol.GetNumBonds()
                or (not mol.GetNumConformers() and atom not in atrop_ends)
            ):
                raise SmilesStandardizationInvalidInputError("input_stereo_ignored")

    wedged = {
        b.GetBeginAtomIdx()
        for b in mol.GetBonds()
        if b.HasProp("_MolFileBondCfg") and b.GetIntProp("_MolFileBondCfg") in (1, 3)
    }
    for idx in wedged - atrop_ends:
        if mol.GetAtomWithIdx(idx).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
            raise SmilesStandardizationInvalidInputError("input_stereo_ignored")

    # CX c/t fields encode geometry directly on the bond. Reading slash
    # directions can overwrite those fields when the two spellings conflict.
    cx_alkenes = _stereo(mol).alkenes
    parsed = _stereo_from_directions(mol)
    if not cx_alkenes.items() <= parsed.alkenes.items():
        raise SmilesStandardizationInvalidInputError("input_stereo_ignored")

    # CX wedges/coordinates can override an explicit SMILES tag during parsing.
    plain = None
    if "@" in base or "/" in base or "\\" in base:
        plain = Chem.MolFromSmiles(base, sanitize=False)
        plain.UpdatePropertyCache(strict=False)
        declared = _stereo_from_directions(plain)
        if not (
            declared.centers.items() <= parsed.centers.items() and declared.alkenes.items() <= parsed.alkenes.items()
        ):
            raise SmilesStandardizationInvalidInputError("input_stereo_ignored")
    if cx_alkenes:
        Chem.SetDoubleBondNeighborDirections(mol)
    if not microstate:
        # Check before fragment selection or neutralization can legitimately
        # remove stereo. Native tags at non-stereogenic sites follow the
        # same cleanup as the base SMILES, including when it has CX metadata.
        verified = _sanitized_stereo(mol)
        if parsed != verified and plain is not None:
            native = _sanitized_stereo(plain)
            redundant_atoms = declared.centers.keys() - native.centers.keys()
            redundant_bonds = declared.alkenes.keys() - native.alkenes.keys()
            for atom in redundant_atoms - wedged - verified.centers.keys():
                del parsed.centers[atom]
            for bond in redundant_bonds - cx_alkenes.keys() - verified.alkenes.keys():
                del parsed.alkenes[bond]
        if parsed != verified:
            raise SmilesStandardizationInvalidInputError("input_stereo_ignored")
    return parsed
