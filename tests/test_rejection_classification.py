import pytest

import cheml_smiles_standardization as package
from cheml_smiles_standardization import standardization


@pytest.mark.parametrize("value", ["not-smiles", "[", "C(C)(C)(C)(C)C"])
def test_invalid_input_has_domain_rejection(value: str) -> None:
    with pytest.raises(package.SmilesStandardizationInvalidInputError):
        package.standardize_one(value, forgiving=False, bad_atoms_check=True)


@pytest.mark.parametrize("error_type", [OSError, RuntimeError])
def test_runtime_error_is_not_invalid_input(monkeypatch, error_type) -> None:
    def fail(mol):
        raise error_type("injected runtime failure")

    monkeypatch.setattr(standardization.rdMolStandardize, "Cleanup", fail)
    with pytest.raises(error_type, match="injected runtime failure"):
        package.standardize_one("CCO", forgiving=False)


def test_forgiving_invalid_input_keeps_rejected_disposition() -> None:
    result = package.standardize_one("[", forgiving=True, bad_atoms_check=True)
    assert result["result"]["smiles"] is None
    assert result["status"] != "ok"
