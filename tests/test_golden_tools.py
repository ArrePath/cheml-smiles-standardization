import csv

from scripts.compare_golden import compare_rows
from scripts.generate_golden import read_input_csv, write_csvs


def test_compare_outputs_reports_only_changed_fields():
    old = [{"id": "A", "smiles": "C", "inchikey": "OLD"}]
    new = [{"id": "A", "smiles": "C", "inchikey": "NEW"}]
    assert compare_rows(old, new) == [
        {
            "id": "A",
            "field": "inchikey",
            "legacy": "OLD",
            "reference": "NEW",
        }
    ]


def test_read_input_csv_preserves_ids_and_smiles(tmp_path):
    path = tmp_path / "input.csv"
    path.write_text('"id","smiles"\n"B","CC"\n"A","C"\n')
    assert read_input_csv(path) == [
        ("B", "CC"),
        ("A", "C"),
    ]


def test_write_csvs_sorts_rows_and_writes_expected_columns(tmp_path):
    input_rows = [
        {"id": "B", "smiles": "CC"},
        {"id": "A", "smiles": "C"},
    ]
    output_rows = [
        {
            "id": "B",
            "cxsmiles": "CC",
            "smiles": "CC",
            "smiles_nostereo": "CC",
            "inchi": "InChI-B",
            "inchikey": "KEY-B",
        },
        {
            "id": "A",
            "cxsmiles": "C",
            "smiles": "C",
            "smiles_nostereo": "C",
            "inchi": "InChI-A",
            "inchikey": "KEY-A",
        },
    ]

    write_csvs(input_rows, output_rows, golden_dir=tmp_path)

    with (tmp_path / "input_smiles.csv").open(newline="") as f:
        assert [row["id"] for row in csv.DictReader(f)] == ["A", "B"]
    with (tmp_path / "expected_output.csv").open(newline="") as f:
        reader = csv.DictReader(f)
        assert reader.fieldnames == [
            "id",
            "cxsmiles",
            "smiles",
            "smiles_nostereo",
            "inchi",
            "inchikey",
        ]
        assert [row["id"] for row in reader] == ["A", "B"]
