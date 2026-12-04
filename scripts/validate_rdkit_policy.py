#!/usr/bin/env python3
"""
Copyright 2022-2026 ArrePath, Inc. and contributors.
Licensed under the Apache License, Version 2.0; see LICENSE for terms.

Validate that package metadata admits exactly the evidence-backed RDKit set.
"""

import argparse
import csv
from pathlib import Path

from packaging.requirements import Requirement
from packaging.version import Version

try:
    import tomllib
except ModuleNotFoundError:  # Python 3.10
    import tomli as tomllib


def validate_rdkit_policy(pyproject_path, matrix_path, *, reference):
    """Return admitted versions or raise when metadata and evidence disagree."""
    with open(pyproject_path, "rb") as f:
        project = tomllib.load(f)["project"]
    rdkit = next(Requirement(value) for value in project["dependencies"] if Requirement(value).name == "rdkit")
    with open(matrix_path, newline="") as f:
        rows = list(csv.DictReader(f))

    passed = tuple(row["version"] for row in rows if row["status"] == "pass")
    admitted = tuple(row["version"] for row in rows if Version(row["version"]) in rdkit.specifier)
    if admitted != passed:
        raise ValueError(f"metadata admits {admitted}, evidence passes {passed}")
    if not passed or passed[-1] != reference:
        raise ValueError(f"reference {reference} is not the newest passing release")
    return passed


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--pyproject", default="pyproject.toml")
    parser.add_argument("--matrix", default="docs/compatibility/v3-rdkit-matrix.csv")
    parser.add_argument("--reference", default="2026.9.2")
    args = parser.parse_args()
    versions = validate_rdkit_policy(Path(args.pyproject), Path(args.matrix), reference=args.reference)
    print("RDKit policy validated:", ", ".join(versions))


if __name__ == "__main__":
    main()
