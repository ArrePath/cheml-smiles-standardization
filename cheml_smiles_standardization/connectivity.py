"""
Copyright 2022-2026 ArrePath, Inc. and contributors.
Licensed under the Apache License, Version 2.0; see LICENSE for terms.

Identify variable structures before converting source molecules to canonical keys.
"""

from __future__ import annotations

from rdkit import Chem


class SmilesStandardizationError(Exception):
    """A molecule could not be standardized."""


class SmilesStandardizationInvalidInputError(SmilesStandardizationError):
    """The molecular parser or sanitizer rejected the input."""


class InvalidCompoundInputError(SmilesStandardizationInvalidInputError, ValueError):
    """The source contains no parseable molecule."""


class AmbiguousCompoundError(SmilesStandardizationInvalidInputError, ValueError):
    """The source represents a family of compounds."""


# CTfile polymer S-groups encode a distribution of chain lengths or compositions.
_POLYMER_GROUPS = {"SRU", "MON", "COP", "CRO", "MOD", "MER", "GRA", "ANY"}


def require_defined_compound(source: str | Chem.Mol) -> Chem.Mol:
    """Require a source with defined atoms, bonds and attachment sites.

    Args:
        source: Original SMILES/CXSMILES or parsed molfile, before fragment selection.

    Returns:
        The source graph, with explicit dative bonds for haptic attachments.

    Raises:
        InvalidCompoundInputError: The source is missing or unparseable.
        AmbiguousCompoundError: Its atom identities, bonds or repeat units vary.
    """
    if not isinstance(source, (str, Chem.Mol)) or isinstance(source, str) and not source.strip():
        raise InvalidCompoundInputError("Missing source structure")
    if isinstance(source, str):
        params = Chem.SmilesParserParams()
        params.parseName = False
        params.sanitize = False
        mol = Chem.MolFromSmiles(source.strip(), params)
    else:
        mol = source
    if not isinstance(mol, Chem.Mol) or not mol.GetNumAtoms():
        raise InvalidCompoundInputError("Could not parse compound input")

    if mol.HasProp("_molLinkNodes"):
        raise AmbiguousCompoundError("Link node with repeat connectivity")
    haptic = False
    for bond in mol.GetBonds():
        if bond.HasProp("_MolFileBondAttach"):
            if bond.GetProp("_MolFileBondAttach") == "ANY":
                raise AmbiguousCompoundError("Variable attachment site")
            if bond.GetProp("_MolFileBondAttach") == "ALL" and bond.HasProp("_MolFileBondEndPts"):
                haptic = True
        if bond.HasQuery() or bond.GetBondType() == Chem.BondType.UNSPECIFIED:
            raise AmbiguousCompoundError("Unspecified or query bond")

    groups = Chem.GetMolSubstanceGroups(mol)
    if any(group.GetProp("TYPE") in _POLYMER_GROUPS for group in groups):
        raise AmbiguousCompoundError("Polymer group with unspecified connectivity")
    if haptic:
        # A haptic centroid is notation for bonds to every listed endpoint.
        mol = Chem.HapticBondsToDative(mol)
    defined = mol
    if groups or any(atom.HasProp("atomLabel") for atom in mol.GetAtoms()):
        # RDKit recognizes generic groups in either a CX atom label or a CTfile
        # superatom. Assign on a copy because it consumes the source annotations.
        mol = Chem.Mol(mol)
        Chem.SetGenericQueriesFromProperties(mol)
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 0 or atom.HasQuery() or atom.HasProp("_QueryAtomGenericLabel"):
            raise AmbiguousCompoundError("Unspecified substituent or query atom")
    return defined


def is_defined_compound(source: str | Chem.Mol) -> bool:
    """Return whether the original input identifies a compound for ingestion."""
    try:
        require_defined_compound(source)
    except (InvalidCompoundInputError, AmbiguousCompoundError):
        return False
    return True
