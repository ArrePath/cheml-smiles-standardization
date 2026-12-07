"""
Copyright 2022-2026 ArrePath, Inc. and contributors.
Licensed under the Apache License, Version 2.0; see LICENSE for terms.

Admission and standardization of source records representing individual compounds.
"""

from __future__ import annotations

from collections.abc import Collection
from typing import Any

import pandas as pd
from joblib import Parallel, delayed
from rdkit import Chem

from .connectivity import (
    AmbiguousCompoundError,
    InvalidCompoundInputError,
    SmilesStandardizationError,
    SmilesStandardizationInvalidInputError,
    is_defined_compound,
    require_defined_compound,
)
from .standardization import (
    _RelativeStereoLoss,
    _coordinate_free_cxsmiles,
    _rejected_result,
    standardize_one,
)


class UnusableStandardizedCompoundError(SmilesStandardizationInvalidInputError):
    """Standardization produced no eligible molecular structure."""


def require_usable_standardized(smiles: str | None) -> None:
    """Require a nonempty, sanitizable, fully specified standardized structure."""
    if not isinstance(smiles, str) or not smiles.strip():
        raise UnusableStandardizedCompoundError("Missing standardized SMILES")
    params = Chem.SmilesParserParams()
    params.parseName = False
    mol = Chem.MolFromSmiles(smiles.strip(), params)
    if mol is None or not is_defined_compound(mol):
        raise UnusableStandardizedCompoundError(f"Unusable standardized SMILES: {smiles}")


def compound_rejection_reason(source: str | Chem.Mol | None, standardized_smiles: str | None) -> str | None:
    """Explain why a source record and its existing standardized key cannot be ingested."""
    try:
        standardize_compound(source, key_type="mol" if isinstance(source, Chem.Mol) else "smiles")
        require_usable_standardized(standardized_smiles)
    except (SmilesStandardizationError, Chem.rdchem.MolSanitizeException) as exc:
        return str(exc)
    return None


def _project_relative_stereo(mol: Chem.Mol) -> str:
    """Project relative stereo into plain SMILES without asserting an absolute configuration."""
    relative = [g for g in mol.GetStereoGroups() if g.GetGroupType() != Chem.StereoGroupType.STEREO_ABSOLUTE]
    projected = Chem.RWMol(mol)
    for group in relative:
        for atom in group.GetAtoms():
            projected.GetAtomWithIdx(atom.GetIdx()).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        for bond in group.GetBonds():
            projected.GetBondWithIdx(bond.GetIdx()).SetStereo(Chem.BondStereo.STEREONONE)
    projected.SetStereoGroups([])
    return Chem.MolToSmiles(projected)


def standardize_compound(
    key: str | Chem.Mol | None,
    key_type: str = "smiles",
    forgiving: bool = False,
    **options: Any,
) -> dict:
    """Admit the original compound, then use the v4 canonicalization profile.

    Args:
        key: Source molecule before normalization.
        key_type: Input representation accepted by the standardizer.
        forgiving: Represent a rejected record with empty keys and an error status.
        **options: Options passed through to standardize_one.

    Returns:
        The standardizer result including source identity and row status.
    """
    try:
        canonicalizer_input = key
        if key_type == "inchi":
            if not isinstance(key, str) or not key.strip():
                raise InvalidCompoundInputError("Missing source structure")
            mol = Chem.MolFromInchi(key, sanitize=False)
            if mol is None:
                raise InvalidCompoundInputError("Could not parse source InChI")
            require_defined_compound(mol)
        elif key_type in {"smiles", "mol"}:
            defined = require_defined_compound(key)
            if key_type == "mol":
                canonicalizer_input = defined
        else:
            raise ValueError(f"No compound admission rule for key_type {key_type!r}")
        try:
            outcome = standardize_one(canonicalizer_input, key_type=key_type, forgiving=False, **options)
        except _RelativeStereoLoss as exc:
            # Only compound admission offers this lossy projection. Working
            # from the cleaned parent preserves other, representable stereo.
            canonicalizer_input = _project_relative_stereo(exc.parent)
            outcome = standardize_one(canonicalizer_input, key_type="smiles", forgiving=False, **options)
        if outcome["status"] != "ok":
            raise RuntimeError(f"Unexpected strict standardizer status: {outcome['status']}")
        require_usable_standardized(outcome["result"]["smiles"])
        if canonicalizer_input is not key:
            outcome["result"]["query"] = key
            outcome["result"]["key_type"] = key_type
        return outcome
    except (SmilesStandardizationError, Chem.rdchem.MolSanitizeException) as exc:
        if not forgiving:
            raise
        return _rejected_result(key, key_type, options.get("return_mol", False), f"error, exception: {exc}")


def _standardize_batch_row(key: str | Chem.Mol | bytes, key_type: str, options: dict) -> dict:
    if isinstance(key, bytes):
        key = Chem.Mol(key)
    return standardize_compound(key, key_type=key_type, forgiving=True, **options)


def standardize_compounds(
    keys: Collection[str | Chem.Mol],
    key_type: str = "smiles",
    *,
    backend: str = "multiprocessing",
    n_jobs: int = -1,
    **options: Any,
) -> list[dict]:
    """Standardize source compounds in order, recording individual rejections.

    Args:
        keys: Source records in output order.
        key_type: Input representation.
        backend: Joblib parallel backend.
        n_jobs: Number of parallel jobs.
        **options: Per-record standardization options.

    Returns:
        One result per input row.
    """
    # RDKit's default process pickle drops link nodes and generic atom labels.
    # Preserve the original properties across the process boundary.
    rows = (
        key.ToBinary(Chem.PropertyPickleOptions.AllProps) if isinstance(key, Chem.Mol) and n_jobs != 1 else key
        for key in keys
    )
    return Parallel(n_jobs=n_jobs, backend=backend)(
        delayed(_standardize_batch_row)(key, key_type, options) for key in rows
    )


def standardize_compound_molfile_frame(df: pd.DataFrame, *, molfile_col: str = "molfile") -> pd.DataFrame:
    """Derive source and standardized SMILES for eligible molfiles.

    Args:
        df: Input records, including the original molfile.
        molfile_col: Column carrying CTfile blocks.

    Returns:
        Original records, source and standard SMILES, and a rejection reason
        for each ineligible record.
    """
    columns = ["smiles", "standard_smiles", "standard_smiles_nostereo", "rejection_reason"]
    overlap = df.columns.intersection(columns)
    if len(overlap):
        raise ValueError(f"Compound outputs would overwrite source columns: {list(overlap)}")
    output = df.copy()
    rows = []
    for block in df[molfile_col]:
        mol = Chem.MolFromMolBlock(block, sanitize=False, removeHs=False) if isinstance(block, str) else None
        try:
            if mol is None and isinstance(block, str) and block.strip():
                raise InvalidCompoundInputError("Could not parse source molfile")
            require_defined_compound(mol)
        except (InvalidCompoundInputError, AmbiguousCompoundError) as exc:
            rows.append((None, None, None, str(exc)))
            continue
        # Match the canonicalizer's molfile reader (including H removal) after
        # inspecting the raw graph for query features.
        mol = Chem.MolFromMolBlock(block)
        if mol is None:
            rows.append((None, None, None, "Could not sanitize source molfile"))
            continue
        smiles = _coordinate_free_cxsmiles(mol)
        outcome = standardize_compound(mol, key_type="mol", forgiving=True)
        result = outcome["result"]
        reason = None if outcome["status"] == "ok" else outcome["status"]
        rows.append((smiles, result["smiles"], result["smiles_nostereo"], reason))
    output[columns] = pd.DataFrame(rows, columns=columns, index=df.index, dtype=object)
    return output
