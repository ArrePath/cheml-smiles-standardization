"""
Copyright 2022-2026 ArrePath, Inc. and contributors.
Licensed under the Apache License, Version 2.0; see LICENSE for terms.

Chemical standardization package for SMILES and molecular structures.

This package provides utilities for standardizing chemical structures represented as SMILES
or RDKit molecule objects. It implements a standardization pipeline that follows best practices
for consistent chemical representation.

For more information about standardization, see:

* bitsilla: https://bitsilla.com/blog/2021/06/standardizing-a-molecule-using-rdkit
* Greg Landrum: https://github.com/greglandrum/RSC_OpenScience_Standardization_202104/blob/main/MolStandardize%20pieces.ipynb
* YouTube explanation: https://www.youtube.com/watch?v=eWTApNX8dJQ

"""

__version__ = "3.1.2"
__all__ = [
    "CANONICALIZATION_VERSION",
    "AmbiguousCompoundError",
    "InvalidCompoundInputError",
    "is_defined_compound",
    "require_defined_compound",
    "UnusableStandardizedCompoundError",
    "compound_rejection_reason",
    "require_usable_standardized",
    "standardize_compound",
    "standardize_compound_molfile_frame",
    "standardize_compounds",
    "SmilesStandardizationBadAtomsError",
    "SmilesStandardizationError",
    "SmilesStandardizationInvalidInputError",
    "SmilesStandardizationKeyTypeError",
    "SmilesStandardizationWildcardError",
    "get_canonicalization_policy",
    "get_microstate_policy",
    "MicrostateResult",
    "standardize_microstate",
    "standardize_one",
    "standardize_orbit",
    "standardize_many",
    "standardize_molfile_frame",
    "get_scaffold",
]

from .standardization import (
    SmilesStandardizationBadAtomsError,
    SmilesStandardizationError,
    SmilesStandardizationInvalidInputError,
    SmilesStandardizationKeyTypeError,
    SmilesStandardizationWildcardError,
    get_scaffold,
    standardize_many,
    standardize_molfile_frame,
    standardize_one,
    standardize_orbit,
)
from .microstate import MicrostateResult, standardize_microstate
from .policy import CANONICALIZATION_VERSION, get_canonicalization_policy, get_microstate_policy
from .connectivity import (
    AmbiguousCompoundError,
    InvalidCompoundInputError,
    is_defined_compound,
    require_defined_compound,
)
from .compound import (
    UnusableStandardizedCompoundError,
    compound_rejection_reason,
    require_usable_standardized,
    standardize_compound,
    standardize_compound_molfile_frame,
    standardize_compounds,
)
