# Releases and RDKit compatibility

The package major identifies the canonicalization contract. Two package
versions can support the same RDKit wheel and still produce different keys.
When upgrading a system that stores canonical keys, choose the package major
first, then an RDKit build from its row.

Releases before 3.1.2 were distributed privately and are not available on PyPI.

| Package release | Supported RDKit builds | What changed |
| --- | --- | --- |
| 4.0.1 | 2026.3.1–2026.3.6 and 2026.9.1–2026.9.3 | Fixes false rejections on non-canonical `STEREO_AND`/`STEREO_OR` enhanced-stereo drawings by verifying periodic candidates with the stereo graph matcher and deriving returned InChI/InChIKey from the canonical candidate. Retains v4 golden outputs and parent profile IDs unchanged from 4.0.0. |
| 4.0.0 | 2026.3.1–2026.3.6 and 2026.9.1–2026.9.3 | Uses RDKit 2026.9.3 as the v4 reference. Parent canonicalization preserves representable CX stereo in plain SMILES, reports unrepresentable relative stereo, and unifies organic azide resonance drawings. |
| 3.1.2 | 2026.3.1–2026.3.6 and 2026.9.1–2026.9.2 | First public Apache-2.0 release on PyPI. Retains v3 golden outputs, profile IDs, and compound admission behavior unchanged from 3.1.1. |
| 3.1.1 | 2026.3.1–2026.3.6 and 2026.9.1–2026.9.2 | Fixes atom-order-dependent stereo ranking in `_same_stereo_graph()` on ring-stereo molecules while keeping v3 golden outputs and profile IDs unchanged. |
| 3.1.0 | 2026.3.1–2026.3.6 and 2026.9.1–2026.9.2 | Adds compound admission before standardization. Its plain keys leave relative stereocenters unspecified and can differ from `standardize_one()`. Existing canonicalization functions keep their v3 keys and profile IDs. |
| 3.0.0 | 2026.3.1–2026.3.6 and 2026.9.1–2026.9.2 | Stabilizes SMILES keys across writer cycles and keeps distinct cubane stereoisomers separate. Pacritinib’s three SMILES fields change. InChI identifiers for 2D molfiles follow explicit stereo. Uses 2026.9.2 as the reference and assigns new v3 profile IDs. |
| 2.1.0 | 2026.3.5 and 2026.3.6 | Clears stale stereochemistry after uncharging and adds `standardize_orbit()` for multi-step lookups. Retains v2 golden outputs and profile IDs. |
| 2.0.1 | 2026.3.5 and 2026.3.6 | Adds a typed invalid-input error so callers can distinguish rejected molecules from runtime failures. Retains v2 golden outputs and profile IDs. |
| 2.0.0 | 2026.3.5 and 2026.3.6 | Introduces versioned canonicalization profiles with 2026.3.6 as the reference. SMILES serialization changes for 19 ChEMBL molecules relative to the legacy release. |

The [v4 matrix](compatibility/v4-rdkit-matrix.csv) records results for the v4 contract. Older builds outside the v4 compatibility run are marked untested.

The [v3 matrix](compatibility/v3-rdkit-matrix.csv) and [v2 matrix](compatibility/v2-rdkit-matrix.csv)
record the comparison for each candidate wheel. The [changelog](../CHANGELOG.md)
gives migration details.

## Historical date-based releases

These are the RDKit requirements declared in the tagged packages. Early releases
predate the golden compatibility tests.

| Package release | Declared RDKit requirement | What changed |
| --- | --- | --- |
| 2026.5.20 | `>=2024.3.1,!=2024.9.5,<2025.9.5` | Adds molfile DataFrame standardization and coordinate-free CXSMILES. The public ChEMBL goldens use RDKit 2025.3.2. |
| 2026.3.4 | `>=2024.3.1,!=2024.9.5,<2025.9.5` | Adds golden-output comparisons across RDKit versions and bounds the dependency range. |
| 2025.5.15 | `>=2021.01.1` | Adds CXSMILES handling and removes disk caching. |
| 2024.10.1 | `>=2021.01.1` | Makes the stereo-constraint check optional. |
| 2024.04.12 | `>=2021.01.1` | Adds a fallback for environments where the disk cache cannot initialize. |
| 2024.03.11 | `>=2021.01.1` | Adds optional rejection of molecules containing wildcard atoms. |

[Tagged release notes](https://github.com/ArrePath/cheml-smiles-standardization/releases)
