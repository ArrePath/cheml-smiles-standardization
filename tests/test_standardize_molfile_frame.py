"""Tests for standardize_molfile_frame — the shared molfile→SMILES helper."""

import pandas as pd
import pytest

from cheml_smiles_standardization import standardize_molfile_frame
from cheml_smiles_standardization import standardization as _std

# A minimal valid V2000 molfile for ethanol (CCO).
ETHANOL_MOLFILE = """ethanol
  Mrv0541 06292112102D

  3  2  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.7145   -0.4125    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.4289    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  2  3  1  0  0  0  0
M  END
"""

GARBAGE_MOLFILE = "this is not a molfile"

# L-alanine with a stereo wedge bond — chiral, exercises stereo retention.
ALANINE_MOLFILE = """alanine
     RDKit          2D

  6  5  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
    1.2990    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.5981    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.2990    2.2500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.8971    0.7500    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    2.5981   -1.5000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  1  0
  2  4  1  1
  3  5  1  0
  3  6  2  0
M  END
"""


def test_known_molfile_produces_expected_smiles():
    df = pd.DataFrame({"formatted_id": ["CMPD-1"], "molfile": [ETHANOL_MOLFILE]})
    out = standardize_molfile_frame(df)
    assert out["smiles"].tolist() == ["CCO"]
    assert out["standard_smiles"].tolist() == ["CCO"]
    assert out["standard_smiles_nostereo"].tolist() == ["CCO"]


def test_chiral_molecule_keeps_stereo_but_strips_coordinates():
    """standard_smiles is CX-SMILES carrying stereo, with no coordinate
    block — locks in the standardize_one coordinate-free CX fix end-to-end."""
    df = pd.DataFrame({"molfile": [ALANINE_MOLFILE]})
    out = standardize_molfile_frame(df)
    std = out["standard_smiles"].iloc[0]
    assert std is not None
    assert "@" in std  # tetrahedral stereo preserved
    assert "|(" not in std  # no CX coordinate block
    # the pre-standardization `smiles` column is coordinate-free too
    assert "|(" not in out["smiles"].iloc[0]


def test_unparseable_molfile_nulls_all_three_columns():
    df = pd.DataFrame({"formatted_id": ["CMPD-1"], "molfile": [GARBAGE_MOLFILE]})
    out = standardize_molfile_frame(df)
    assert out["smiles"].isna().all()
    assert out["standard_smiles"].isna().all()
    assert out["standard_smiles_nostereo"].isna().all()


def test_no_exception_escapes_on_bad_input():
    # A garbage block, a None cell, and a good block in one frame.
    df = pd.DataFrame({"molfile": [GARBAGE_MOLFILE, None, ETHANOL_MOLFILE]})
    out = standardize_molfile_frame(df)  # must not raise
    assert len(out) == 3
    assert out["standard_smiles"].tolist()[0] is None
    assert out["standard_smiles"].tolist()[1] is None
    assert out["standard_smiles"].tolist()[2] == "CCO"


def test_standardize_failure_keeps_smiles_nulls_standard(monkeypatch):
    """A molfile that parses but fails standardize_one keeps the clean
    `smiles` and nulls only the two standard_* columns."""

    def _failing_standardize_one(*args, **kwargs):
        return {
            "result": {
                "query": None,
                "key_type": "mol",
                "smiles": None,
                "inchi": None,
                "inchikey": None,
                "smiles_nostereo": None,
                "smiles_constrained": None,
            },
            "status": "error, exception: synthetic failure",
        }

    monkeypatch.setattr(_std, "standardize_one", _failing_standardize_one)
    df = pd.DataFrame({"molfile": [ETHANOL_MOLFILE]})
    out = standardize_molfile_frame(df)
    assert out["smiles"].tolist() == ["CCO"]  # clean SMILES kept
    assert out["standard_smiles"].isna().all()  # standardize failed → null
    assert out["standard_smiles_nostereo"].isna().all()


def test_preserves_other_columns_and_does_not_mutate_input():
    df = pd.DataFrame(
        {
            "formatted_id": ["CMPD-1"],
            "reg_date": ["2024-01-01"],
            "molfile": [ETHANOL_MOLFILE],
        }
    )
    original = df.copy()
    out = standardize_molfile_frame(df)
    assert out["formatted_id"].tolist() == ["CMPD-1"]
    assert out["reg_date"].tolist() == ["2024-01-01"]
    pd.testing.assert_frame_equal(df, original)  # input untouched


def test_custom_molfile_column_name():
    df = pd.DataFrame({"mol_v2000": [ETHANOL_MOLFILE]})
    out = standardize_molfile_frame(df, molfile_col="mol_v2000")
    assert out["standard_smiles"].tolist() == ["CCO"]


def test_missing_molfile_column_raises_keyerror():
    df = pd.DataFrame({"formatted_id": ["CMPD-1"]})
    with pytest.raises(KeyError, match="molfile"):
        standardize_molfile_frame(df)


def test_empty_frame_returns_empty_with_columns():
    df = pd.DataFrame({"molfile": pd.Series([], dtype="object")})
    out = standardize_molfile_frame(df)
    assert len(out) == 0
    assert {"smiles", "standard_smiles", "standard_smiles_nostereo"} <= set(out.columns)
