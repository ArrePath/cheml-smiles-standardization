#!/usr/bin/env python3
"""
Copyright 2022-2026 ArrePath, Inc. and contributors.
Licensed under the Apache License, Version 2.0; see LICENSE for terms.

Compare two golden-output CSVs field by field.
"""

import argparse
import csv

DIFF_FIELDS = ("id", "field", "legacy", "reference")


def _index(rows):
    indexed = {}
    for row in rows:
        row_id = row["id"]
        if row_id in indexed:
            raise ValueError(f"duplicate id: {row_id}")
        indexed[row_id] = row
    return indexed


def compare_rows(legacy_rows, reference_rows):
    """Return deterministic field-level differences keyed by row id."""
    legacy = _index(legacy_rows)
    reference = _index(reference_rows)
    differences = []
    for row_id in sorted(legacy.keys() | reference.keys()):
        old = legacy.get(row_id, {})
        new = reference.get(row_id, {})
        for field in sorted((old.keys() | new.keys()) - {"id"}):
            if old.get(field) != new.get(field):
                differences.append(
                    {
                        "id": row_id,
                        "field": field,
                        "legacy": old.get(field, ""),
                        "reference": new.get(field, ""),
                    }
                )
    return differences


def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("legacy")
    parser.add_argument("reference")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    differences = compare_rows(read_csv(args.legacy), read_csv(args.reference))
    with open(args.output, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=DIFF_FIELDS, quoting=csv.QUOTE_ALL)
        writer.writeheader()
        writer.writerows(differences)
    print(f"Wrote {len(differences)} field differences to {args.output}")


if __name__ == "__main__":
    main()
