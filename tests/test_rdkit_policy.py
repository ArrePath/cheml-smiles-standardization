from pathlib import Path

import pytest

from scripts.validate_rdkit_policy import validate_rdkit_policy

ROOT = Path(__file__).parents[1]
MATRIX = ROOT / "docs/compatibility/v3-rdkit-matrix.csv"
REFERENCE = "2026.9.2"


def test_package_requirement_matches_admitted_evidence() -> None:
    assert validate_rdkit_policy(ROOT / "pyproject.toml", MATRIX, reference=REFERENCE) == (
        "2026.3.1",
        "2026.3.2",
        "2026.3.3",
        "2026.3.4",
        "2026.3.5",
        "2026.3.6",
        "2026.9.1",
        "2026.9.2",
    )


def test_validation_rejects_incompatible_earlier_release(tmp_path: Path) -> None:
    pyproject = tmp_path / "pyproject.toml"
    pyproject.write_text('[project]\ndependencies = ["rdkit>=2025.9.6,<=2026.9.2"]\n')
    with pytest.raises(ValueError, match="metadata admits"):
        validate_rdkit_policy(pyproject, MATRIX, reference=REFERENCE)
