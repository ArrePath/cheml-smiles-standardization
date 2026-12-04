#!/usr/bin/env python3
"""
Copyright 2022-2026 ArrePath, Inc. and contributors.
Licensed under the Apache License, Version 2.0; see LICENSE for terms.

Generate golden test CSVs from a public ChEMBL SQLite release.

Downloads the ChEMBL SQLite tarball from EBI's public FTP mirror, queries it
locally for approved (non-withdrawn) drugs, standardizes each molecule, and
writes:
  - tests/golden/input_smiles.csv   (id, smiles)
  - tests/golden/expected_output.csv (id, cxsmiles, smiles, smiles_nostereo, inchi, inchikey)

Usage:
    nox -s regenerate_golden

Network access to https://ftp.ebi.ac.uk is required. No AWS credentials,
no third-party Python dependencies (uses only the stdlib for download and
SQLite access). To bump the ChEMBL version, change CHEMBL_VERSION below;
EBI keeps prior releases under the same path layout.

Use the nox session to generate the golden test set with RDKIT_REFERENCE.
"""

import argparse
import csv
import os
import sqlite3
import sys
import tarfile
import tempfile
import urllib.request

from cheml_smiles_standardization import standardize_one

CHEMBL_VERSION = "35"

CHEMBL_URL = (
    f"https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/"
    f"chembl_{CHEMBL_VERSION}/chembl_{CHEMBL_VERSION}_sqlite.tar.gz"
)

GOLDEN_DIR = os.path.join(os.path.dirname(__file__), "..", "tests", "golden")

QUERY = """\
SELECT
    md.chembl_id,
    cs.canonical_smiles
FROM
    molecule_dictionary md
    JOIN compound_structures cs ON md.molregno = cs.molregno
WHERE
    md.max_phase > 0
    AND md.max_phase IS NOT NULL
    AND md.withdrawn_flag = 0
"""


def download_chembl_sqlite(workdir):
    """Download and extract the ChEMBL SQLite tarball into workdir.

    Returns the path to the extracted .db file.
    """
    tarball_path = os.path.join(workdir, "chembl.tar.gz")
    print(f"Downloading {CHEMBL_URL}...", file=sys.stderr)
    urllib.request.urlretrieve(CHEMBL_URL, tarball_path)
    print(f"  Downloaded to {tarball_path}", file=sys.stderr)

    print("Extracting...", file=sys.stderr)
    with tarfile.open(tarball_path, "r:gz") as tar:
        tar.extractall(path=workdir)

    db_filename = f"chembl_{CHEMBL_VERSION}.db"
    for root, _dirs, files in os.walk(workdir):
        if db_filename in files:
            return os.path.join(root, db_filename)
    raise RuntimeError(f"Could not find {db_filename} after extracting {tarball_path}")


def query_molecules(db_path):
    """Run the approved-drugs query against the ChEMBL SQLite and return rows."""
    print(f"Querying {db_path}...", file=sys.stderr)
    conn = sqlite3.connect(db_path)
    try:
        cur = conn.cursor()
        cur.execute(QUERY)
        rows = [(chembl_id, smiles) for chembl_id, smiles in cur if chembl_id and smiles]
    finally:
        conn.close()
    print(f"  Got {len(rows)} molecules.", file=sys.stderr)
    return rows


def standardize_molecules(molecules):
    """Standardize molecules and return (input_rows, output_rows).

    Failures are logged to stderr and skipped.
    """
    input_rows = []
    output_rows = []
    total = len(molecules)

    for i, (chembl_id, smiles) in enumerate(molecules, 1):
        if i % 1000 == 0 or i == total:
            print(f"  Standardizing {i}/{total}...", file=sys.stderr)

        cx_result = standardize_one(smiles, forgiving=True, bad_atoms_check=True)
        if cx_result["status"] != "ok":
            continue

        plain_result = standardize_one(smiles, forgiving=True, return_cxsmiles=False, bad_atoms_check=True)
        if plain_result["status"] != "ok":
            continue

        input_rows.append({"id": chembl_id, "smiles": smiles})
        output_rows.append(
            {
                "id": chembl_id,
                "cxsmiles": cx_result["result"]["smiles"],
                "smiles": plain_result["result"]["smiles"],
                "smiles_nostereo": plain_result["result"]["smiles_nostereo"],
                "inchi": plain_result["result"]["inchi"],
                "inchikey": plain_result["result"]["inchikey"],
            }
        )

    return input_rows, output_rows


def read_input_csv(path):
    """Read existing id/SMILES inputs without downloading ChEMBL."""
    with open(path, newline="") as f:
        return [(row["id"], row["smiles"]) for row in csv.DictReader(f)]


def write_csvs(input_rows, output_rows, golden_dir=GOLDEN_DIR):
    """Write sorted golden CSVs."""
    input_rows.sort(key=lambda r: r["id"])
    output_rows.sort(key=lambda r: r["id"])

    os.makedirs(golden_dir, exist_ok=True)

    input_path = os.path.join(golden_dir, "input_smiles.csv")
    with open(input_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["id", "smiles"], quoting=csv.QUOTE_ALL)
        writer.writeheader()
        writer.writerows(input_rows)
    print(f"Wrote {len(input_rows)} rows to {input_path}", file=sys.stderr)

    output_path = os.path.join(golden_dir, "expected_output.csv")
    with open(output_path, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "id",
                "cxsmiles",
                "smiles",
                "smiles_nostereo",
                "inchi",
                "inchikey",
            ],
            quoting=csv.QUOTE_ALL,
        )
        writer.writeheader()
        writer.writerows(output_rows)
    print(f"Wrote {len(output_rows)} rows to {output_path}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-csv", help="use an existing id/smiles CSV instead of ChEMBL")
    parser.add_argument("--output-dir", default=GOLDEN_DIR, help="golden CSV destination")
    args = parser.parse_args()

    from rdkit import rdBase

    print(
        f"Starting golden test set generation (RDKit {rdBase.rdkitVersion})...",
        file=sys.stderr,
    )

    if args.input_csv:
        molecules = read_input_csv(args.input_csv)
        print(f"Read {len(molecules)} molecules from {args.input_csv}.", file=sys.stderr)
    else:
        print(f"Downloading source molecules from ChEMBL{CHEMBL_VERSION}.", file=sys.stderr)
        with tempfile.TemporaryDirectory() as workdir:
            db_path = download_chembl_sqlite(workdir)
            molecules = query_molecules(db_path)

    print("Standardizing molecules...", file=sys.stderr)
    input_rows, output_rows = standardize_molecules(molecules)

    print("Writing CSVs...", file=sys.stderr)
    write_csvs(input_rows, output_rows, golden_dir=args.output_dir)

    print("Done.", file=sys.stderr)


if __name__ == "__main__":
    main()
