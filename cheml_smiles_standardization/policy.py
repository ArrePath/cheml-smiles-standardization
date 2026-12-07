"""
Copyright 2022-2026 ArrePath, Inc. and contributors.
Licensed under the Apache License, Version 2.0; see LICENSE for terms.

Canonicalization compatibility identity and runtime provenance.
"""

import hashlib
import json
from typing import Any

from rdkit import rdBase

from . import __version__ as PACKAGE_VERSION
from .standardization import (
    SUPPORTED_KEY_TYPES,
    SmilesStandardizationKeyTypeError,
)

CANONICALIZATION_VERSION = 4


def get_canonicalization_policy(
    *,
    key_type: str = "smiles",
    bad_atoms_check: bool = False,
    wildcard_check: bool = False,
    tautomerize: bool = False,
    return_cxsmiles: bool = True,
) -> dict:
    """Return canonical identity inputs separately from runtime provenance."""
    if key_type not in SUPPORTED_KEY_TYPES:
        raise SmilesStandardizationKeyTypeError(f"`key_type` must be one of {SUPPORTED_KEY_TYPES}, not {key_type}")

    canonicalization = {
        "version": CANONICALIZATION_VERSION,
        "parameters": {
            "key_type": key_type,
            "bad_atoms_check": bool(bad_atoms_check),
            "wildcard_check": bool(wildcard_check),
            "tautomerize": bool(tautomerize),
            "return_cxsmiles": bool(return_cxsmiles),
        },
    }
    payload = json.dumps(canonicalization, sort_keys=True, separators=(",", ":")).encode()
    return {
        "canonicalization": canonicalization,
        "canonicalization_id": "sha256:" + hashlib.sha256(payload).hexdigest(),
        "implementation": {
            "package_version": PACKAGE_VERSION,
            "rdkit_version": rdBase.rdkitVersion,
        },
    }


def get_microstate_policy(*, bad_atoms_check: bool = True, wildcard_check: bool = True) -> dict[str, Any]:
    """Describe the microstate canonicalization policy and compute its identity.

    Args:
        bad_atoms_check: Whether to reject atypical elements.
        wildcard_check: Whether to reject wildcard atoms.

    Returns:
        The effective policy, implementation versions, and a SHA-256 digest
        covering both. Changing the package or RDKit version changes the ID.
    """
    policy = {
        "canonicalization": {
            "name": "microstate",
            "version": 1,
            "parameters": {
                "bad_atoms_check": bool(bad_atoms_check),
                "wildcard_check": bool(wildcard_check),
            },
        },
        "implementation": {
            "package_version": PACKAGE_VERSION,
            "rdkit_version": rdBase.rdkitVersion,
        },
    }
    payload = json.dumps(policy, sort_keys=True, separators=(",", ":")).encode()
    return {**policy, "canonicalization_id": "sha256:" + hashlib.sha256(payload).hexdigest()}
