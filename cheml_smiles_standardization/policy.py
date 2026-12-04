"""
Copyright 2022-2026 ArrePath, Inc. and contributors.
Licensed under the Apache License, Version 2.0; see LICENSE for terms.

Canonicalization compatibility identity and runtime provenance.
"""

import hashlib
import json

from rdkit import rdBase

from . import __version__ as PACKAGE_VERSION
from .standardization import (
    SUPPORTED_KEY_TYPES,
    SmilesStandardizationKeyTypeError,
)

CANONICALIZATION_VERSION = 3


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
