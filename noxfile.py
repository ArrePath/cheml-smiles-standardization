import csv
import os
from pathlib import Path

import nox

nox.options.default_venv_backend = "uv"

# Candidate window, reference, and evidence-backed supported range.
RDKIT_CANDIDATE_MIN = "2024.3.1"
RDKIT_REFERENCE = "2026.9.2"
PYTHON = os.environ.get("NOX_PYTHON", "3.11")
MATRIX_PATH = Path(__file__).parent / "docs/compatibility/v3-rdkit-matrix.csv"


def _get_supported_rdkit_versions():
    with MATRIX_PATH.open(newline="") as f:
        return tuple(row["version"] for row in csv.DictReader(f) if row["status"] == "pass")


RDKIT_SUPPORTED = _get_supported_rdkit_versions()
RDKIT_MIN = RDKIT_SUPPORTED[0]


def _get_candidate_rdkit_versions():
    """Query stable PyPI releases in the finite candidate window."""
    import json
    import urllib.request
    from packaging.version import Version

    minimum = Version(RDKIT_CANDIDATE_MIN)
    maximum = max(Version(RDKIT_REFERENCE), Version(RDKIT_SUPPORTED[-1]))
    with urllib.request.urlopen("https://pypi.org/pypi/rdkit/json") as response:
        releases = json.loads(response.read())["releases"]
    return [
        str(version)
        for version in sorted(
            Version(value)
            for value, files in releases.items()
            if files and not Version(value).is_prerelease and minimum <= Version(value) <= maximum
        )
    ]


def _install_for_rdkit(session, rdkit_version):
    session.install(f"rdkit=={rdkit_version}")
    session.install("-e", ".[tests]", "--no-deps")
    session.install("joblib>=1.2.0", "pandas>=1.0.4", "pillow>=13.0.0", "pytest>=9.0.3", "pytest-cov")


def _print_rdkit_version(session):
    session.run(
        "python",
        "-c",
        "from rdkit import rdBase; print(f'RDKit: {rdBase.rdkitVersion}')",
    )


def _run_pytest(session, *paths):
    session.run("python", "-m", "pytest", *paths, "-v", *session.posargs)


def _run_compatibility(session):
    _print_rdkit_version(session)
    _run_pytest(
        session,
        "tests/test_consistency.py",
        "tests/test_compatibility_contract.py",
        "tests/test_compound_admission.py",
    )


@nox.session(python=PYTHON)
def validate_rdkit_policy(session):
    """Fail when package metadata and committed compatibility evidence drift."""
    session.install("packaging", "tomli")
    session.run(
        "python",
        "scripts/validate_rdkit_policy.py",
        "--reference",
        RDKIT_REFERENCE,
    )


@nox.session(python=PYTHON)
def test(session):
    """Full test suite with normal dependency resolution."""
    session.install("-e", ".[tests]")
    _print_rdkit_version(session)
    _run_pytest(session, "tests/")


@nox.session(python=PYTHON)
def test_min(session):
    """Compatibility tests with the earliest supported RDKit."""
    _install_for_rdkit(session, RDKIT_MIN)
    _run_compatibility(session)


@nox.session(python=PYTHON)
def test_reference(session):
    """Full suite with the canonicalization reference RDKit."""
    _install_for_rdkit(session, RDKIT_REFERENCE)
    _print_rdkit_version(session)
    _run_pytest(session, "tests/")


@nox.session(python=PYTHON)
def test_latest(session):
    """Non-authoritative compatibility canary with latest RDKit."""
    session.install("--upgrade", "rdkit")
    session.install("-e", ".[tests]", "--no-deps")
    session.install("joblib>=1.2.0", "pandas>=1.0.4", "pillow>=13.0.0", "pytest>=9.0.3", "pytest-cov")
    _run_compatibility(session)


@nox.session(python=PYTHON)
@nox.parametrize("rdkit_version", _get_candidate_rdkit_versions())
def test_candidates(session, rdkit_version):
    """Compare one candidate RDKit release with the compatibility contract."""
    _install_for_rdkit(session, rdkit_version)
    _run_compatibility(session)


@nox.session(python=PYTHON)
@nox.parametrize("rdkit_version", RDKIT_SUPPORTED)
def test_all(session, rdkit_version):
    """Compatibility tests for every RDKit release in the supported range."""
    _install_for_rdkit(session, rdkit_version)
    _run_compatibility(session)


@nox.session(python=PYTHON)
def regenerate_golden(session):
    """Regenerate golden CSVs with the canonicalization reference RDKit."""
    session.install(f"rdkit=={RDKIT_REFERENCE}")
    session.install("-e", ".", "--no-deps")
    session.install("joblib", "pandas")
    _print_rdkit_version(session)
    session.run("python", "scripts/generate_golden.py", *session.posargs)
