"""
Copyright 2022-2026 ArrePath, Inc. and contributors.
Licensed under the Apache License, Version 2.0; see LICENSE for terms.

SMILES Standardization Module.

This module provides methods to standardize SMILES strings or rdkit molecules.
Standardization is necessary because SMILES strings are not unique. Two SMILES
strings can represent the same molecule. If two different SMILES strings that
represent the same molecule are standardized, they become the same string. We
use standardized SMILES strings to look for molecules across different
databases that might denote the same molecule with different SMILES strings.
"""

from collections import Counter, defaultdict, deque
from collections.abc import Callable
from traceback import format_exc
from typing import Collection, Dict, List, NamedTuple, Optional, Union

from joblib import Parallel, delayed
import pandas as pd
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem.EnumerateStereoisomers import (
    EnumerateStereoisomers,
    StereoEnumerationOptions,
)
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.rdmolops import MurckoDecompose

from ._stereo import _ATROP, _has_unknown_configuration, _input_stereo
from .connectivity import SmilesStandardizationError, SmilesStandardizationInvalidInputError

logger = RDLogger.logger()

ST_PARAMS = rdMolStandardize.CleanupParameters()
ST_PARAMS.maxTautomers = 10000
ST_PARAMS.maxTransforms = 10000
ST_PARAMS.tautomerRemoveBondStereo = False
ST_PARAMS.tautomerRemoveSp3Stereo = False
STEREO_PARAMS = StereoEnumerationOptions(tryEmbedding=False, maxIsomers=2)

BAD_ATOMS = Chem.MolFromSmarts("[!$([#1,#3,#11,#19,#4,#12,#20,#5,#6,#14,#7,#15,#8,#16,#9,#17,#35,#53,#30])]")
"""
SMARTS pattern that matches atoms not commonly found in organic molecules.

This is used to identify molecules with atypical elements where standardization may not be
appropriate. The pattern matches any atom that is NOT one of the following common elements:

- #1: Hydrogen (H)
- #3: Lithium (Li)
- #11: Sodium (Na)
- #19: Potassium (K)
- #4: Beryllium (Be)
- #12: Magnesium (Mg)
- #20: Calcium (Ca)
- #5: Boron (B)
- #6: Carbon (C)
- #14: Silicon (Si)
- #7: Nitrogen (N)
- #15: Phosphorus (P)
- #8: Oxygen (O)
- #16: Sulfur (S)
- #9: Fluorine (F)
- #17: Chlorine (Cl)
- #35: Bromine (Br)
- #53: Iodine (I)
- #30: Zinc (Zn)

When `bad_atoms_check=True` is specified in standardization functions, molecules containing
atoms not in this list will raise a `SmilesStandardizationBadAtomsError`.
"""

# supported key types are the types of strings or input you can query
# smiles: a SMILES string
# inchi: an InChi string
# mol: an rdkit.Chem.Molecule type
SUPPORTED_KEY_TYPES = ("smiles", "inchi", "mol")


class SmilesStandardizationKeyTypeError(SmilesStandardizationError):
    pass


class SmilesStandardizationBadAtomsError(SmilesStandardizationError):
    pass


class SmilesStandardizationWildcardError(SmilesStandardizationError):
    pass


_AZIDE = tuple(
    Chem.MolFromSmarts("[#6]-" + pattern)
    for pattern in ("[N-;D2;H0]-[N+;D2;H0]#[N+0;D1;H0]", "[N+0;D2;H0]=[N+0;D2;H0]#[N+0;D1;H0]")
)


def _normalize_organic_azides(mol: Chem.Mol) -> None:
    """Use the double-bond resonance drawing for carbon-bound azides in place."""
    for pattern in _AZIDE:
        for _, attached, central, terminal in mol.GetSubstructMatches(pattern, maxMatches=0):
            mol.GetAtomWithIdx(attached).SetFormalCharge(0)
            mol.GetAtomWithIdx(central).SetFormalCharge(1)
            mol.GetAtomWithIdx(terminal).SetFormalCharge(-1)
            mol.GetBondBetweenAtoms(attached, central).SetBondType(Chem.BondType.DOUBLE)
            mol.GetBondBetweenAtoms(central, terminal).SetBondType(Chem.BondType.DOUBLE)


class _RelativeStereoLoss(SmilesStandardizationInvalidInputError):
    """The cleaned parent has a relative configuration requiring CXSMILES."""

    def __init__(self, parent: Chem.Mol) -> None:
        super().__init__("Plain SMILES cannot represent the parent's enhanced stereo group")
        self.parent = parent


def _plain_parent_smiles(parent: Chem.Mol) -> str:
    relative = [g for g in parent.GetStereoGroups() if g.GetGroupType() != Chem.StereoGroupType.STEREO_ABSOLUTE]
    grouped_axes = {b.GetIdx() for g in relative for b in g.GetBonds()}
    if _has_unknown_configuration(parent) or any(
        b.GetStereo() in _ATROP and b.GetIdx() not in grouped_axes for b in parent.GetBonds()
    ):
        raise SmilesStandardizationInvalidInputError("Plain SMILES cannot preserve the parent's explicit bond stereo")
    if grouped_axes:
        # Even a single absolute axial configuration needs a CX wedge.
        raise _RelativeStereoLoss(parent)
    if relative:
        # A meso structure can have a redundant relative group describing only
        # one distinct configuration. RDKit removes such groups by symmetry.
        parent = Chem.CanonicalizeStereoGroups(parent, Chem.StereoGroupAbsOptions.NeverInclude)
        if parent.GetStereoGroups():
            raise _RelativeStereoLoss(parent)
    return Chem.MolToSmiles(parent)


def _check_atoms(mol: Chem.Mol, *, bad_atoms_check: bool, wildcard_check: bool) -> None:
    if bad_atoms_check and mol.HasSubstructMatch(BAD_ATOMS):
        raise SmilesStandardizationBadAtomsError("Molecule contains atypical elements. Cannot standardize.")
    if wildcard_check and any(atom.GetAtomicNum() == 0 for atom in mol.GetAtoms()):
        raise SmilesStandardizationWildcardError("Molecule contains wildcard character. Cannot standardize")


def _coordinate_free_cxsmiles(mol: Chem.Mol) -> str:
    """Write canonical isomeric CXSMILES including enhanced stereo and excluding coordinates."""
    return Chem.MolToCXSmiles(mol, Chem.SmilesWriteParams(), Chem.CXSmilesFields.CX_ALL_BUT_COORDS)


def _disable_rdkit_logging() -> None:
    """Disable warnings from logger and rdkit as standardization can generate many."""
    logger.setLevel(RDLogger.CRITICAL)
    rdBase.DisableLog("rdApp.error")
    RDLogger.DisableLog("rdApp")


def _enable_rdkit_logging() -> None:
    """Re-enable logger and rdkit warnings."""
    logger.setLevel(RDLogger.WARNING)
    rdBase.EnableLog("rdApp.error")
    RDLogger.EnableLog("rdApp")


def _single_smiles_record(smiles: str) -> str:
    if not isinstance(smiles, str):
        raise SmilesStandardizationInvalidInputError("Expected a SMILES string")
    # RDKit stops reading at a newline, even when stereo annotations follow it.
    smiles = smiles.strip()
    if len(smiles.splitlines()) > 1:
        raise SmilesStandardizationInvalidInputError("Expected a single SMILES record")
    return smiles


def _dispatch_key(key: str, key_type: str, sanitize: bool = False) -> Chem.rdchem.Mol:
    if key_type == "smiles":
        return Chem.MolFromSmiles(_single_smiles_record(key), sanitize=sanitize)
    elif key_type == "inchi":
        return Chem.MolFromInchi(key, sanitize=sanitize)
    elif key_type == "mol":
        return key
    else:
        raise SmilesStandardizationKeyTypeError(f"`key_type` must be one of {SUPPORTED_KEY_TYPES}, not {key_type}")


def get_scaffold(key: Union[str, Chem.rdchem.Mol], key_type: str = "smiles") -> str:
    """MurckoDecompose does not work if sanitize=False."""
    mol = _dispatch_key(key, key_type, sanitize=True)
    return Chem.MolToSmiles(MurckoDecompose(mol))


def _standardize_once(
    key: Union[str, Chem.Mol],
    key_type: str = "smiles",
    bad_atoms_check: bool = False,
    wildcard_check: bool = False,
    tautomerize: bool = False,
    get_stereo_constrained: bool = False,
    return_mol: bool = False,
    return_cxsmiles: bool = True,
) -> Dict:
    """Apply the RDKit standardization pipeline once, raising on failure."""
    try:
        # dispatch key
        mol = _dispatch_key(key, key_type)
        if mol is None:
            raise SmilesStandardizationInvalidInputError("Could not parse molecular input")
        _disable_rdkit_logging()

        _check_atoms(mol, bad_atoms_check=bad_atoms_check, wildcard_check=wildcard_check)
        if key_type == "mol":
            mol = Chem.Mol(mol)  # Keep the caller's resonance drawing intact.
        if mol.NeedsUpdatePropertyCache():
            mol.UpdatePropertyCache(strict=False)
        if key_type == "smiles" and mol.HasProp("_CXSMILES_Data"):
            _input_stereo(mol, key, microstate=False)
        elif key_type == "mol":
            # A caller may have assigned E/Z on the double bond without
            # materializing the neighboring directions consumed by Cleanup.
            Chem.SetDoubleBondNeighborDirections(mol)
        _normalize_organic_azides(mol)
        # remove Hs, disconnect metals, normalize and reionize the molecule
        clean_mol = rdMolStandardize.Cleanup(mol)

        # if many fragments, get the "parent"
        parent_clean_mol = rdMolStandardize.FragmentParent(clean_mol)

        # try to neutralize molecule
        uncharger = rdMolStandardize.Uncharger()
        uncharged_parent_clean_mol = uncharger.uncharge(parent_clean_mol)

        # note that no attempt is made at reionization at this step
        # nor at ionization at some pH (rdkit has no pKa calculator)
        # the main aim to to represent all molecules from different sources
        # in a (single) standard way, for use in ML, catalogue, etc.
        if tautomerize:
            te = rdMolStandardize.TautomerEnumerator(ST_PARAMS)
            parent_taut = te.Canonicalize(uncharged_parent_clean_mol)
            parent_taut = rdMolStandardize.Cleanup(parent_taut)
        else:
            parent_taut = uncharged_parent_clean_mol

        # Re-perceive stereochemistry after uncharging/tautomerization so
        # deprotonated nitrogens ([N@H+] -> N) and newly symmetric centers do
        # not retain stale tetrahedral tags on the first pass.
        Chem.AssignStereochemistry(parent_taut, cleanIt=True, force=True)

        # check if we are missing any stereo information
        if return_cxsmiles:
            smiles = _coordinate_free_cxsmiles(parent_taut)
        else:
            smiles = _plain_parent_smiles(parent_taut)

        if get_stereo_constrained:
            stereo_constrained = len(tuple(EnumerateStereoisomers(parent_taut, options=STEREO_PARAMS))) == 1
        else:
            stereo_constrained = None

        smiles_nostereo = Chem.MolToSmiles(parent_taut, isomericSmiles=False)
        inchi_mol = parent_taut
        if parent_taut.GetNumConformers() and not parent_taut.GetConformer().Is3D():
            # InChI can infer E/Z from a 2D layout even when the bond stereo is
            # unspecified. Use the explicit chemistry while retaining the drawing.
            inchi_mol = Chem.Mol(parent_taut)
            inchi_mol.RemoveAllConformers()
        inchi = Chem.MolToInchi(inchi_mol)
        inchikey = Chem.MolToInchiKey(inchi_mol)

        result_ = {
            "query": key,
            "key_type": key_type,
            "smiles": smiles,
            "inchi": inchi,
            "inchikey": inchikey,
            "smiles_nostereo": smiles_nostereo,
            "stereo_constrained": stereo_constrained,
        }

        if return_mol:
            result_.update({"smiles_mol": parent_taut})

        return {
            "result": result_,
            "status": "ok",
        }
    except Chem.rdchem.MolSanitizeException as exc:
        raise SmilesStandardizationInvalidInputError(str(exc)) from exc
    finally:
        _enable_rdkit_logging()


DEFAULT_MAX_ORBIT_STEPS = 8


def _walk_orbit(key: Union[str, Chem.Mol], key_type: str, max_steps: int, **options: bool) -> tuple[list[dict], int]:
    """Return distinct single-pass outcomes and the index where the cycle begins."""
    orbit = []
    seen = {}
    current_key, current_type = key, key_type
    while True:
        outcome = _standardize_once(current_key, key_type=current_type, **options)
        result = outcome["result"]
        pair = (result["smiles"], result["smiles_nostereo"])
        if pair in seen:
            return orbit, seen[pair]
        if len(orbit) == max_steps:
            raise SmilesStandardizationError(
                f"Standardization orbit did not close within {max_steps} steps for {key!r}"
            )
        seen[pair] = len(orbit)
        orbit.append(outcome)
        # A deterministic pass on this identical input would return the same pair.
        if current_type == "smiles" and current_key == pair[0]:
            return orbit, seen[pair]
        current_key, current_type = pair[0], "smiles"


def _stereo_active_atoms(mol: Chem.Mol, use_enhanced_stereo: bool) -> set[int]:
    """Return atom indices that participate in assigned atom, bond or enhanced stereo."""
    active: set[int] = set()
    for atom in mol.GetAtoms():
        if atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
            active.add(atom.GetIdx())
    for bond in mol.GetBonds():
        if bond.GetStereo() not in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY):
            active.add(bond.GetBeginAtomIdx())
            active.add(bond.GetEndAtomIdx())
            active.update(bond.GetStereoAtoms())
    if use_enhanced_stereo:
        for group in mol.GetStereoGroups():
            for atom in group.GetAtoms():
                active.add(atom.GetIdx())
            for bond in group.GetBonds():
                active.add(bond.GetBeginAtomIdx())
                active.add(bond.GetEndAtomIdx())
    return active


def _hybrid_stereo_ranks(mol: Chem.Mol, base: list[int], active_ranks: set[int]) -> list[int]:
    """Break constitutional ties only on blocks decoupled from all assigned stereo.

    Each rank-closed union of tied components whose atoms and boundary neighbors
    are outside ``active_ranks`` admits independent constitutional automorphisms
    (such as phenyl rings or gem-dimethyls in ``CHEMBL3085476``), so fixing one
    canonical labeling on those blocks prevents combinatorial backtracking while
    leaving stereogenically coupled symmetries (spiro rings, meso chains, etc.)
    unconstrained for the chirality-aware matcher.
    """
    by_rank: dict[int, list[int]] = defaultdict(list)
    for idx, rank in enumerate(base):
        by_rank[rank].append(idx)
    tied = {idx for atoms in by_rank.values() if len(atoms) > 1 for idx in atoms}
    if not tied:
        return base

    visited: set[int] = set()
    broken: list[int] | None = None
    ranks = list(base)
    for start in tied:
        if start in visited:
            continue
        block: set[int] = set()
        queue = deque([start])
        visited.add(start)
        while queue:
            u = queue.popleft()
            block.add(u)
            for nb in mol.GetAtomWithIdx(u).GetNeighbors():
                v = nb.GetIdx()
                if v in tied and v not in visited:
                    visited.add(v)
                    queue.append(v)
            for v in by_rank.pop(base[u], ()):
                if v not in visited:
                    visited.add(v)
                    queue.append(v)

        if any(base[u] in active_ranks for u in block):
            continue
        if any(
            base[nb.GetIdx()] in active_ranks
            for u in block
            for nb in mol.GetAtomWithIdx(u).GetNeighbors()
            if nb.GetIdx() not in block
        ):
            continue
        if broken is None:
            broken = list(Chem.CanonicalRankAtoms(mol, breakTies=True, includeChirality=False))
        for u in block:
            ranks[u] = broken[u]
    return ranks


def _set_rank_prop(mol: Chem.Mol, ranks: Collection[int]) -> None:
    for atom, rank in zip(mol.GetAtoms(), ranks):
        atom.SetIntProp("_standardizationRank", rank)


_MAX_STEREO_MATCH_CHECKS = 10_000


class _StereoMatchBudgetExceeded(SmilesStandardizationError):
    """Raised when fallback stereo-graph search exceeds its mapping budget."""


def _has_mixed_relative_stereo(mol: Chem.Mol) -> bool:
    return any(
        g.GetGroupType() != Chem.StereoGroupType.STEREO_ABSOLUTE and g.GetAtoms() and g.GetBonds()
        for g in mol.GetStereoGroups()
    )


def _strip_mixed_relative_stereo(mol: Chem.Mol) -> Chem.Mol:
    stripped = Chem.RWMol(mol)
    stripped.SetStereoGroups(
        [
            g
            for g in stripped.GetStereoGroups()
            if not (g.GetGroupType() != Chem.StereoGroupType.STEREO_ABSOLUTE and g.GetAtoms() and g.GetBonds())
        ]
    )
    return stripped.GetMol()


def _same_stereo_graph(target: Chem.Mol, candidate: Chem.Mol, params: Chem.SubstructMatchParameters) -> bool:
    """Check both directions to distinguish specified, unspecified and enhanced stereo."""
    left, right = Chem.Mol(target), Chem.Mol(candidate)
    for mol in (left, right):
        # A molfile's "either" double bond and an unspecified SMILES double
        # bond both lack an assigned E/Z configuration.
        for bond in mol.GetBonds():
            if bond.GetStereo() == Chem.BondStereo.STEREOANY:
                bond.SetStereo(Chem.BondStereo.STEREONONE)
        # RDKit's Mol-to-Mol substructure match ignores implicit hydrogen counts.
        for atom in mol.GetAtoms():
            atom.SetIntProp("_standardizationHs", atom.GetTotalNumHs())
        _set_rank_prop(mol, Chem.CanonicalRankAtoms(mol))

    match_params = Chem.SubstructMatchParameters()
    match_params.useChirality = params.useChirality
    match_params.useEnhancedStereo = params.useEnhancedStereo
    match_params.atomProperties = ["_standardizationRank", "_standardizationHs"]
    # A full-graph match has only one atom set; stop at the first valid bijection.
    match_params.uniquify = False
    match_params.maxMatches = 1
    matched = left.HasSubstructMatch(right, match_params) and right.HasSubstructMatch(left, match_params)

    if not matched:
        if match_params.useEnhancedStereo and Counter(g.GetGroupType() for g in left.GetStereoGroups()) != Counter(
            g.GetGroupType() for g in right.GetStereoGroups()
        ):
            return False

        # RDKit's chirality-aware CanonicalRankAtoms can break ties in an atom-order-
        # dependent way on dependent ring stereocenters (e.g. spiro-dioxanes). Fall back
        # to constitutional symmetry classes with tie-breaking only on non-stereogenic blocks.
        left_base = list(Chem.CanonicalRankAtoms(left, breakTies=False, includeChirality=False))
        right_base = list(Chem.CanonicalRankAtoms(right, breakTies=False, includeChirality=False))
        if sorted(left_base) != sorted(right_base):
            return False
        active_ranks = {left_base[idx] for idx in _stereo_active_atoms(left, match_params.useEnhancedStereo)} | {
            right_base[idx] for idx in _stereo_active_atoms(right, match_params.useEnhancedStereo)
        }
        _set_rank_prop(left, _hybrid_stereo_ranks(left, left_base, active_ranks))
        _set_rank_prop(right, _hybrid_stereo_ranks(right, right_base, active_ranks))

        checks = 0

        def check_budget(_mol: Chem.Mol, _match: Collection[int]) -> bool:
            nonlocal checks
            checks += 1
            if checks > _MAX_STEREO_MATCH_CHECKS:
                raise _StereoMatchBudgetExceeded("Stereochemical equivalence check exceeded match budget")
            return True

        match_params.setExtraFinalCheck(check_budget)
        matched = left.HasSubstructMatch(right, match_params) and right.HasSubstructMatch(left, match_params)

    if not matched:
        return False

    if match_params.useEnhancedStereo and (_has_mixed_relative_stereo(left) or _has_mixed_relative_stereo(right)):
        # RDKit's substructure matcher ignores atropisomeric bond parity, so it
        # cannot verify that an axial bond inverted alongside tetrahedral atoms
        # in the same relative group. Require those tetrahedral centers not to flip.
        return _same_stereo_graph(_strip_mixed_relative_stereo(left), _strip_mixed_relative_stereo(right), params)

    return True


def _faithful_smiles(target: Chem.Mol, cycle: list[dict], return_cxsmiles: bool) -> tuple[str, str, str, str]:
    """Select a periodic representation of the initially standardized structure."""
    if target.GetNumConformers() and target.GetConformer().Is3D():
        graph_only = Chem.Mol(target)
        graph_only.RemoveAllConformers()
        if Chem.MolToInchi(target) != Chem.MolToInchi(graph_only):
            raise SmilesStandardizationError("No periodic SMILES preserves the standardized molecular identity")
    params = Chem.SubstructMatchParameters()
    params.useChirality = True
    params.useEnhancedStereo = return_cxsmiles
    pairs = sorted((entry["result"]["smiles"], entry["result"]["smiles_nostereo"]) for entry in cycle)
    for smiles, nostereo in pairs:
        candidate = Chem.MolFromSmiles(smiles)
        if candidate is None or (candidate.GetNumAtoms(), candidate.GetNumBonds()) != (
            target.GetNumAtoms(),
            target.GetNumBonds(),
        ):
            continue
        try:
            matched = _same_stereo_graph(target, candidate, params)
            if not matched:
                # RDKit #9908 can assign aromatic flags differently to identical furan
                # bonds. Verify the explicit bond orders while retaining all stereo.
                kekule_target = Chem.Mol(target)
                kekule_candidate = Chem.Mol(candidate)
                Chem.KekulizeIfPossible(kekule_target, clearAromaticFlags=True)
                Chem.KekulizeIfPossible(kekule_candidate, clearAromaticFlags=True)
                matched = _same_stereo_graph(kekule_target, kekule_candidate, params)
            if matched:
                return smiles, nostereo, Chem.MolToInchi(candidate), Chem.MolToInchiKey(candidate)
        except _StereoMatchBudgetExceeded:
            continue
    raise SmilesStandardizationError("No periodic SMILES preserves the standardized molecular identity")


def standardize_one(
    key: Union[str, Chem.Mol],
    key_type: str = "smiles",
    forgiving: bool = False,
    bad_atoms_check: bool = False,
    wildcard_check: bool = False,
    tautomerize: bool = False,
    get_stereo_constrained: bool = False,
    return_mol: bool = False,
    return_cxsmiles: bool = True,
) -> Dict:
    """Standardize a single molecule to a repeatable, identity-preserving key.

    Args:
        key (str or rdkit Mol): Identifier for molecule of type key_type.
        key_type (str): One of 'smiles', 'inchi', 'mol'.
        forgiving (bool): If True, this method will not raise explicit errors.
            Defaults to False.
        bad_atoms_check (bool): If True, the method will raise an exception
            when encountering atoms from `BAD_ATOMS` are found in the key.
        wildcard_check (bool): If True, the method will raise an an exception when
            encountering SMILES that contain a wildcard string, '*'.
        tautomerize (bool): If True, determine canonical tautomer for molecule.
        get_stereo_constrained (bool): If True, determine if only one stereo isomer.
        return_mol (bool): If True, the returned dictionary will contain
            the key 'return_mol', the value of which is the rdkit Mol object of
            the standardized molecule. Only use this if specifically needed,
            otherwise it will make the returned dict un-serializable.
        return_cxsmiles (bool): Return coordinate-free CXSMILES by default. If False,
            return plain SMILES when it can express the standardized stereochemistry.
            Otherwise raise SmilesStandardizationInvalidInputError in strict mode
            or return empty canonical fields in forgiving mode.


    Returns:
        dict: A dictionary that contains the standardized strings and a status
        message. Structure::

            {
                "result": {
                    "query": <the queried key argument>,
                    "key_type": <the queried key_type>,
                    "smiles": <the standard SMILES>,
                    "inchi": <the standard InChI>,
                    "inchikey": <the standard InChI key>,
                    "smiles_nostereo": <the standard SMILES without stereo>,
                    "stereo_constrained": <True if only one stereo isomer>
                },
                "status": <'ok' if successful, error message otherwise>,
            }

        Cycles are resolved among representations matching the original standardized
        structure. An unclosed or unrepresentable cycle raises SmilesStandardizationError
        in strict mode or yields empty canonical fields in forgiving mode.
    """

    try:
        orbit, cycle_start = _walk_orbit(
            key,
            key_type,
            DEFAULT_MAX_ORBIT_STEPS,
            bad_atoms_check=bad_atoms_check,
            wildcard_check=wildcard_check,
            tautomerize=tautomerize,
            get_stereo_constrained=get_stereo_constrained,
            return_mol=True,
            return_cxsmiles=return_cxsmiles,
        )
        first = orbit[0]
        result = first["result"]
        if len(orbit) > 1 or key_type != "smiles" or key != result["smiles"]:
            with rdBase.BlockLogs():
                result["smiles"], result["smiles_nostereo"], result["inchi"], result["inchikey"] = _faithful_smiles(
                    result["smiles_mol"], orbit[cycle_start:], return_cxsmiles
                )
        if not return_mol:
            del result["smiles_mol"]
        return first
    except Exception as e:
        if not forgiving:
            raise
        return _rejected_result(key, key_type, return_mol, f"error, exception: {e}; traceback: {format_exc()}")


def _rejected_result(key: str | Chem.Mol | None, key_type: str, return_mol: bool, status: str) -> dict:
    result = {
        "query": key,
        "key_type": key_type,
        "smiles": None,
        "inchi": None,
        "inchikey": None,
        "smiles_nostereo": None,
        "smiles_constrained": None,
    }
    if return_mol:
        result["result_mol"] = None
    return {"result": result, "status": status}


def standardize_orbit(
    key: Union[str, Chem.Mol],
    key_type: str = "smiles",
    bad_atoms_check: bool = False,
    wildcard_check: bool = False,
    tautomerize: bool = False,
    get_stereo_constrained: bool = False,
    return_mol: bool = False,
    return_cxsmiles: bool = True,
    max_steps: int = DEFAULT_MAX_ORBIT_STEPS,
) -> List[Dict]:
    """Standardize a molecule and follow repeated standardization until the orbit closes.

    Most molecules reach a fixed point in one standardization pass and return a
    single-element list. Molecules that enter a finite canonicalization cycle
    (for example certain cage-stereo cubanes, axially chiral spiranes, or
    aromatic/Kekulé oscillations in RDKit) return every distinct standardized
    outcome reached before the cycle repeats, in traversal order.

    Args:
        key: Molecule identifier of type ``key_type``.
        key_type: One of ``'smiles'``, ``'inchi'``, or ``'mol'``.
        bad_atoms_check: Reject molecules containing atoms matching ``BAD_ATOMS``.
        wildcard_check: Reject molecules containing wildcard atoms (``*``).
        tautomerize: Canonicalize tautomers.
        get_stereo_constrained: Include ``stereo_constrained`` in each result.
        return_mol: Include the standardized RDKit ``Mol`` in each result.
        return_cxsmiles: Emit coordinate-free CXSMILES instead of plain SMILES.
        max_steps: Maximum number of distinct standardized states allowed before
            raising :class:`SmilesStandardizationError`. Must be at least 1.

    Returns:
        List of underlying single-pass response dicts (each with ``"status": "ok"``
        and ``"result"``), ordered from the first standardization pass through the
        closed orbit. The raw unstandardized input is never included.

    Raises:
        ValueError: If ``max_steps`` is not a positive integer.
        SmilesStandardizationError: If standardization rejects the input or the
            orbit does not close within ``max_steps`` distinct states.
    """
    if isinstance(max_steps, bool) or not isinstance(max_steps, int) or max_steps < 1:
        raise ValueError("max_steps must be a positive integer")
    orbit, _ = _walk_orbit(
        key,
        key_type,
        max_steps,
        bad_atoms_check=bad_atoms_check,
        wildcard_check=wildcard_check,
        tautomerize=tautomerize,
        get_stereo_constrained=get_stereo_constrained,
        return_mol=return_mol,
        return_cxsmiles=return_cxsmiles,
    )
    return orbit


# RDKit's default pickle omits properties carrying wavy stereo and compound
# annotations. Retain them in both directions across process boundaries.
_MOL_PICKLE_FLAGS = Chem.PropertyPickleOptions.AllProps | Chem.PropertyPickleOptions.CoordsAsDouble


class _PackedMol(NamedTuple):
    binary: bytes


def _standardize_batch_row(operation: Callable[..., dict], key: str | _PackedMol, options: dict) -> dict:
    source = Chem.Mol(key.binary) if isinstance(key, _PackedMol) else key
    outcome = operation(source, forgiving=True, **options)
    result = outcome["result"]
    result["query"] = key
    if isinstance(result.get("smiles_mol"), Chem.Mol):
        result["smiles_mol"] = _PackedMol(result["smiles_mol"].ToBinary(_MOL_PICKLE_FLAGS))
    return outcome


def _standardize_batch(
    operation: Callable[..., dict], keys: Collection[str | Chem.Mol], backend: str, n_jobs: int, **options: object
) -> list[dict]:
    if n_jobs == 1:
        return [operation(key, forgiving=True, **options) for key in keys]
    rows = (_PackedMol(key.ToBinary(_MOL_PICKLE_FLAGS)) if isinstance(key, Chem.Mol) else key for key in keys)
    outcomes = Parallel(n_jobs=n_jobs, backend=backend)(
        delayed(_standardize_batch_row)(operation, k, options) for k in rows
    )
    for outcome in outcomes:
        result = outcome["result"]
        for field in ("query", "smiles_mol"):
            if isinstance(result.get(field), _PackedMol):
                result[field] = Chem.Mol(result[field].binary)
    return outcomes


def standardize_many(
    keys: Collection[Union[str, Chem.Mol]],
    key_type: str = "smiles",
    bad_atoms_check: bool = False,
    wildcard_check: bool = False,
    tautomerize: bool = False,
    get_stereo_constrained: bool = False,
    return_mol: bool = False,
    return_cxsmiles: bool = True,
    backend: str = "multiprocessing",
    n_jobs: int = -1,
) -> List[Dict]:
    """Standardize many molecules.

    Will run in parallel by default. As a rule of thumb, use n_jobs != -1 when
    querying more than a thousand keys.

    Args:
        keys (Collection[Union[str, Chem.Mol]]): Iterable of identifiers for
            molecules of type key_type.
        key_type (str): One of 'smiles', 'inchi', 'mol'.
        bad_atoms_check (bool): If True, the method will raise an exception
            when encountering atoms from `BAD_ATOMS` are found in the key.
        wildcard_check (bool): If True, the method will raise an an exception when
            encountering SMILES that contain a wildcard string, '*'.
        tautomerize (bool): If True, determine canonical tautomer for molecule.
        get_stereo_constrained (bool): If True, determine if only one stereo isomer.
        return_mol (bool): If True, the returned dictionary will contain
            the key 'return_mol', the value of which is the rdkit Mol object of
            the standardized molecule. Only use this if specifically needed,
            otherwise it will make the returned dict un-serializable.
        return_cxsmiles (bool): Return coordinate-free CXSMILES by default. If False,
            return plain SMILES when it can express the standardized stereochemistry.
            Record an error status and empty canonical fields for each row whose
            stereo cannot be expressed in plain SMILES.
        backend (str): The name of the parallel backend to use when `n_jobs` is
            not 1. Available backends: 'multiprocessing', 'loky', 'threading'.
            The default is 'multiprocessing'. See
            https://joblib.readthedocs.io/en/latest/generated/joblib.Parallel.html.
        n_jobs (int): Number of cores to use for parallelization, -1 means all
            available.

    Returns:
        List[Dict]: A list of standardization results for all queried
        molecules. See standardize_one for the format.
    """

    return _standardize_batch(
        standardize_one,
        keys,
        backend,
        n_jobs,
        key_type=key_type,
        bad_atoms_check=bad_atoms_check,
        wildcard_check=wildcard_check,
        tautomerize=tautomerize,
        get_stereo_constrained=get_stereo_constrained,
        return_mol=return_mol,
        return_cxsmiles=return_cxsmiles,
    )


def standardize_molfile_frame(df: pd.DataFrame, *, molfile_col: str = "molfile") -> pd.DataFrame:
    """Standardize a DataFrame of V2000 molfiles into clean SMILES columns.

    For each row, parse ``df[molfile_col]`` with RDKit, derive a clean
    CX-SMILES, and run :func:`standardize_one`. Three columns are added (or
    overwritten) on a *copy* of the input frame:

    - ``smiles`` — RDKit-roundtripped CX-SMILES (``CX_ALL_BUT_COORDS``).
    - ``standard_smiles`` — :func:`standardize_one`'s coordinate-free
      CX-SMILES (enhanced stereo retained, no coordinate block).
    - ``standard_smiles_nostereo`` — the stereo-stripped variant.

    This provides a deterministic molfile-to-SMILES standardization helper
    for a given RDKit and ``standardize_one`` version.

    Per-stage failure handling — no exception escapes:

    - If ``Chem.MolFromMolBlock`` or ``Chem.MolToCXSmiles`` fails, there is
      no clean SMILES, so all three columns are ``None`` for that row.
    - If those succeed but ``standardize_one`` fails, the clean ``smiles``
      is kept and ``standard_smiles`` / ``standard_smiles_nostereo`` are
      ``None``.

    ``standard_smiles IS NULL`` is therefore the single uniform marker of a
    standardization failure.

    Parameters
    ----------
    df : pandas.DataFrame
        Input frame; must contain ``molfile_col``. All other columns are
        carried through unchanged.
    molfile_col : str, keyword-only, default "molfile"
        Name of the column holding V2000 molfile strings.

    Returns
    -------
    pandas.DataFrame
        A copy of ``df`` with ``smiles``, ``standard_smiles`` and
        ``standard_smiles_nostereo`` columns added/overwritten. No RDKit
        ``Mol`` objects are retained.

    Raises
    ------
    KeyError
        If ``molfile_col`` is not a column of ``df``.
    """
    if molfile_col not in df.columns:
        raise KeyError(
            f"standardize_molfile_frame: column {molfile_col!r} not found; frame has columns {list(df.columns)}"
        )

    result = df.copy()

    smiles_col: List[Optional[str]] = []
    standard_col: List[Optional[str]] = []
    standard_nostereo_col: List[Optional[str]] = []

    for molblock in result[molfile_col]:
        smiles: Optional[str] = None
        standard_smiles: Optional[str] = None
        standard_smiles_nostereo: Optional[str] = None

        mol = None
        try:
            mol = Chem.MolFromMolBlock(molblock)
        except Exception:
            mol = None

        if mol is not None:
            try:
                smiles = _coordinate_free_cxsmiles(mol)
            except Exception:
                smiles = None
            if not smiles:
                smiles = None

        # standardize_one runs only when a clean SMILES was produced. If
        # smiles is None (MolFromMolBlock or MolToCXSmiles failed) all three
        # columns stay None — there is no clean structure to standardize.
        # standardize_one returns coordinate-free CX-SMILES, so
        # standard_smiles carries stereo without the coordinate block.
        if smiles is not None:
            outcome = standardize_one(mol, key_type="mol", forgiving=True, return_cxsmiles=True)
            if outcome.get("status") == "ok":
                standard_smiles = outcome["result"]["smiles"]
                standard_smiles_nostereo = outcome["result"]["smiles_nostereo"]

        smiles_col.append(smiles)
        standard_col.append(standard_smiles)
        standard_nostereo_col.append(standard_smiles_nostereo)

    result["smiles"] = pd.Series(smiles_col, index=result.index, dtype="object")
    result["standard_smiles"] = pd.Series(standard_col, index=result.index, dtype="object")
    result["standard_smiles_nostereo"] = pd.Series(standard_nostereo_col, index=result.index, dtype="object")
    return result
