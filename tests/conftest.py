"""
Copyright 2022-2026 ArrePath, Inc. and contributors.
Licensed under the Apache License, Version 2.0; see LICENSE for terms.

Test configuration for all test sets.
"""

import csv
import os

import pytest

GOLDEN_DIR = os.path.join(os.path.dirname(__file__), "golden")
COMPATIBILITY_DIR = os.path.join(os.path.dirname(__file__), "compatibility")
BOOLEAN_FIELDS = (
    "bad_atoms_check",
    "wildcard_check",
    "tautomerize",
    "return_cxsmiles",
)


@pytest.fixture(scope="session")
def adversarial_cases():
    """Read public edge cases and normalize their boolean options."""
    path = os.path.join(COMPATIBILITY_DIR, "adversarial.csv")
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    for row in rows:
        for field in BOOLEAN_FIELDS:
            row[field] = row[field] == "true"
    return rows


@pytest.fixture(scope="session")
def golden_input_smiles():
    """Read golden input SMILES from CSV."""
    path = os.path.join(GOLDEN_DIR, "input_smiles.csv")
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        return list(reader)


@pytest.fixture(scope="session")
def golden_expected_output():
    """Read golden expected output from CSV."""
    path = os.path.join(GOLDEN_DIR, "expected_output.csv")
    if not os.path.exists(path):
        pytest.fail(
            f"Golden expected output not found at {path}. Regenerate it with: python scripts/generate_golden.py"
        )
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        return list(reader)


@pytest.fixture(scope="module")
def test_smiles():
    """Penicilin G"""
    return "CC1(C(N2C(S1)C(C2=O)NC(=O)CC3=CC=CC=C3)C(=O)O)C"


@pytest.fixture(scope="module")
def smiles_with_wildcard():
    return "*C(=O)OC"


@pytest.fixture
def cxsmiles_example():
    """A SMILES string with CXSMILES extension for testing."""
    return "C[C@H](C(=O)O)c1ccc(CC(C)C)cc1 |&1:1|"
