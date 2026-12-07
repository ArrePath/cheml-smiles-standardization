from pathlib import Path

import pytest

from scripts.validate_rdkit_policy import RDKIT_REFERENCE, validate_rdkit_policy

ROOT = Path(__file__).parents[1]
MATRIX = ROOT / "docs/compatibility/v4-rdkit-matrix.csv"


def test_package_requirement_matches_admitted_evidence() -> None:
    assert validate_rdkit_policy(ROOT / "pyproject.toml", MATRIX, reference=RDKIT_REFERENCE) == (
        "2026.3.1",
        "2026.3.2",
        "2026.3.3",
        "2026.3.4",
        "2026.3.5",
        "2026.3.6",
        "2026.9.1",
        "2026.9.2",
        "2026.9.3",
    )


@pytest.mark.parametrize(
    ("requirement", "match"),
    [
        ("rdkit>=2025.9.6,<=2026.9.3", "metadata admits"),
        ("rdkit>=2026.3.1,<=2026.9.4", "admits untested release"),
        ("rdkit>=2026.3.1", "lacks a finite upper bound"),
    ],
)
def test_validation_rejects_invalid_requirement(tmp_path: Path, requirement: str, match: str) -> None:
    pyproject = tmp_path / "pyproject.toml"
    pyproject.write_text(f'[project]\ndependencies = ["{requirement}"]\n')
    with pytest.raises(ValueError, match=match):
        validate_rdkit_policy(pyproject, MATRIX, reference=RDKIT_REFERENCE)


def test_validation_rejects_non_passing_reference(tmp_path: Path) -> None:
    pyproject = tmp_path / "pyproject.toml"
    pyproject.write_text('[project]\ndependencies = ["rdkit>=2026.3.1,<=2026.9.3"]\n')
    with pytest.raises(ValueError, match="not in passing releases"):
        validate_rdkit_policy(pyproject, MATRIX, reference="2025.9.6")
