import hashlib
import json

import pytest

import cheml_smiles_standardization.policy as policy_module
from cheml_smiles_standardization import (
    SmilesStandardizationKeyTypeError,
    __version__,
    get_canonicalization_policy,
)


def _digest(block):
    payload = json.dumps(block, sort_keys=True, separators=(",", ":")).encode()
    return "sha256:" + hashlib.sha256(payload).hexdigest()


def test_policy_contains_canonicalization_v3_and_runtime_provenance():
    policy = get_canonicalization_policy(
        key_type="smiles",
        bad_atoms_check=True,
        wildcard_check=True,
        tautomerize=False,
        return_cxsmiles=True,
    )
    assert policy["canonicalization"] == {
        "version": 3,
        "parameters": {
            "key_type": "smiles",
            "bad_atoms_check": True,
            "wildcard_check": True,
            "tautomerize": False,
            "return_cxsmiles": True,
        },
    }
    assert policy["canonicalization_id"] == _digest(policy["canonicalization"])
    assert policy["implementation"]["package_version"] == __version__
    assert policy["implementation"]["rdkit_version"]


def test_identity_changes_for_every_identity_parameter():
    baseline = get_canonicalization_policy()["canonicalization_id"]
    variants = [
        {"key_type": "inchi"},
        {"bad_atoms_check": True},
        {"wildcard_check": True},
        {"tautomerize": True},
        {"return_cxsmiles": False},
    ]
    assert all(get_canonicalization_policy(**variant)["canonicalization_id"] != baseline for variant in variants)


def test_identity_ignores_implementation_provenance(monkeypatch):
    before = get_canonicalization_policy()["canonicalization_id"]
    monkeypatch.setattr(policy_module, "PACKAGE_VERSION", "2.1.0")
    monkeypatch.setattr(policy_module.rdBase, "rdkitVersion", "2026.3.5")
    changed = get_canonicalization_policy()
    assert changed["canonicalization_id"] == before
    assert changed["implementation"] == {
        "package_version": "2.1.0",
        "rdkit_version": "2026.3.5",
    }


def test_policy_rejects_unknown_key_type():
    with pytest.raises(SmilesStandardizationKeyTypeError):
        get_canonicalization_policy(key_type="molfile")
