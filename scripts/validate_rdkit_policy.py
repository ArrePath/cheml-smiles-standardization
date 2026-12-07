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


RDKIT_REFERENCE = "2026.9.3"


def validate_rdkit_policy(pyproject_path: Path, matrix_path: Path, *, reference: str) -> tuple[str, ...]:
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
    if not passed or reference not in passed:
        raise ValueError(f"reference {reference} is not in passing releases {passed}")

    newest = max(Version(v) for v in passed)
    if not any(spec.operator in ("<=", "<", "==", "===") for spec in rdkit.specifier):
        raise ValueError(f"metadata requirement {rdkit} lacks a finite upper bound")
    untested_probes = (
        Version(f"{newest.major}.{newest.minor}.{newest.micro + 1}"),
        Version(f"{newest.major}.{newest.minor + 1}.1"),
        Version(f"{newest.major + 1}.1.1"),
    )
    for probe in untested_probes:
        if probe in rdkit.specifier:
            raise ValueError(f"metadata requirement {rdkit} admits untested release {probe} beyond {newest}")
    return passed


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--pyproject", default="pyproject.toml")
    parser.add_argument("--matrix", default="docs/compatibility/v4-rdkit-matrix.csv")
    parser.add_argument("--reference", default=RDKIT_REFERENCE)
    args = parser.parse_args()
    versions = validate_rdkit_policy(Path(args.pyproject), Path(args.matrix), reference=args.reference)
    print("RDKit policy validated:", ", ".join(versions))


if __name__ == "__main__":
    main()
