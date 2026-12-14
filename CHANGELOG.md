# Changelog

All notable changes to this project are documented in this file. The format
is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the
project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## 4.0.1

### Fixed

- Dropped the Standard InChI gate in `_faithful_smiles()` so valid molecules
  with `STEREO_AND`/`STEREO_OR` enhanced stereo groups drawn in a non-canonical
  enantiomer orientation (e.g., V3000 `MDLV30/STERAC1` molfiles or
  non-canonical CXSMILES) are no longer falsely rejected, and derived returned
  `inchi` and `inchikey` from the selected canonical candidate so equivalent
  drawings converge to identical identifiers.
- Hardened `_same_stereo_graph()` and `_faithful_smiles()` without the InChI
  gate: matched atoms now verify total hydrogen counts, mixed
  axial/tetrahedral relative stereo groups cannot silently invert their
  tetrahedral centers without verifiable axial inversion, and 3D conformers
  whose coordinates disagree with the explicit stereo graph are rejected.
- Parent canonicalization compatibility version (v4), profile IDs, supported
  RDKit range, and golden outputs are unchanged from 4.0.0.

## 4.0.0

- Parent keys now preserve cis/trans geometry supplied in CXSMILES and reject
  contradictory or discarded stereo declarations. Plain output from
  `standardize_one` reports a loss for stereo that requires CXSMILES, including
  enhanced stereo relationships and axial bond stereo. The compound API retains its explicit plain-output projection.
- Carbon-bound organic azides use the same local resonance drawing in both
  parent and microstate standardization. Parent neutralization still applies
  to other ionizable groups.
- Parent canonicalization v4 uses RDKit 2026.9.3 as its reference.
  Recompute v4 keys from the original structures when migrating stored
  results. A v3 key can already have lost a cis/trans distinction. The
  package version also contributes to the microstate policy digest.

## 3.1.2

First public open-source release on PyPI. Releases before 3.1.2 were
distributed privately and are not available on PyPI.

### Added

- Added the `LICENSE` file (Apache-2.0) and PEP 639 license metadata.
- Public distribution on PyPI with documentation on Read the Docs.

### Changed

- Migrated CI license and vulnerability audits to public tooling
  (`pip-licenses` and `pip-audit` on installed runtime dependencies).
- Canonicalization compatibility version, profile IDs, supported RDKit range,
  and golden outputs are unchanged from 3.1.1.

## 3.1.1

### Fixed

- `_same_stereo_graph()` now falls back from RDKit's chirality-aware
  `CanonicalRankAtoms()` tie-breaking to constitutional symmetry classes with
  tie-breaking limited to non-stereogenic blocks, fixing false
  `SmilesStandardizationError` rejections on atom-renumbered spellings of
  ring-stereo molecules (such as spiro-dioxanes) while keeping large repetitive
  molecules (`CHEMBL3085476`) fast. Canonicalization compatibility version,
  profile IDs and golden outputs are unchanged.

## 3.1.0

### Added

- `standardize_compound()` checks the original structure for a defined graph before applying v3 canonicalization and requires a usable standardized key. Defined salts and unresolved stereochemistry are eligible. Batch, molfile and precomputed-key admission helpers use the same rule. Plain output from the compound API leaves relative stereocenters unspecified, which can change SMILES and InChI keys compared with `standardize_one()`. Existing standardization functions retain their v3 canonicalization profile.

## 3.0.0

### Changed

- `standardize_one()` produces repeatable SMILES keys for bounded RDKit writer
  cycles. Each synthetic cubane stereoisomer retains its own canonical SMILES
  and InChIKey. `standardize_orbit()` still exposes the raw cycle. Strict
  callers receive `SmilesStandardizationError` if no faithful periodic key
  can be returned. [Upstream cubane report](https://github.com/rdkit/rdkit/issues/9907)
- Canonicalization v3 uses RDKit 2026.9.2 as its reference. Pacritinib
  (CHEMBL2035185) now converges to the same aromatic SMILES from either
  member of its former two-cycle. [RDKit issue #9908](https://github.com/rdkit/rdkit/issues/9908)
- For inputs with a 2D conformer, InChI and InChIKey now use the stereo RDKit
  assigned when reading and standardizing the structure. InChI no longer adds
  E/Z from the drawing on bonds RDKit left unassigned. The optional molecule
  retains its conformer.
- Supported RDKit builds are 2026.3.1–2026.3.6 and 2026.9.1–2026.9.2.
  Environments on 2026.3.5 or 2026.3.6 can keep their RDKit pin when moving
  from package v2 to v3. The new cycle handling stabilizes pacritinib on both.
  [Compatibility matrix](docs/compatibility/v3-rdkit-matrix.csv)
- Of the 12,376 ChEMBL golden inputs, only pacritinib changes, in CXSMILES,
  SMILES and stereo-stripped SMILES. Every InChI and InChIKey matches v2.
  Consumers with stored SMILES keys should re-standardize their inputs when
  migrating to v3. All canonicalization profile IDs change with this major version.

## 2.1.0

### Added

- Public `standardize_orbit()` API that follows repeated `standardize_one()`
  calls until the standardized `(smiles, smiles_nostereo)` orbit closes,
  allowing downstream search/lookup callers to handle finite RDKit
  canonicalization cycles without re-implementing orbit traversal.

### Fixed

- Re-perceive stereochemistry (`Chem.AssignStereochemistry(..., cleanIt=True, force=True)`)
  after `Uncharger` and optional tautomerization in `standardize_one()`. Neutralizing
  protonated tertiary amines (`[N@H+]`) or charged centers that become symmetric
  no longer leaves stale `@`/`@@` tags on the first pass. Canonicalization v2
  golden (12,376 ChEMBL) and adversarial outputs are unchanged.

## 2.0.1

### Added

- Public `SmilesStandardizationInvalidInputError` for parser rejection and typed
  RDKit sanitization failures. Correctness-sensitive consumers use
  `forgiving=False`, catch the documented rejection classes, and let unexpected
  runtime/IO errors fail the invocation. The forgiving API remains compatible.
- Compatibility and fault-injection tests confirm unchanged canonical values and
  accepted/rejected disposition on supported RDKit builds 2026.3.5 and 2026.3.6.
  Canonicalization compatibility version and profile identities remain unchanged.

## 2.0.0

This release started the supported SemVer line (no SemVer 1.x release was
published). Historical date-based releases (`2026.5.20` and earlier) are
unmaintained.

### Added

- Canonicalization v2 policy descriptors and stable IDs derived from the
  compatibility version plus identity-affecting parameters.
- Separate package/RDKit implementation provenance that does not partition
  byte-compatible canonical identities.
- Public adversarial chemistry fixtures and a 12,376-molecule ChEMBL golden
  compatibility contract.
- PyPI publication workflow, Read the Docs configuration, and Apache-2.0
  project metadata.

### Changed

- Adopted RDKit 2026.3.6 as the canonical reference; exhaustive testing found
  RDKit 2026.3.5 and 2026.3.6 byte-compatible with canonicalization v2.
- Raised the Python requirement from 3.9 to 3.10.
- Accepted 19 RDKit canonical-writer bug-fix changes; InChI and InChIKey values
  remain unchanged.
- `scripts/generate_golden.py` can regenerate from committed public inputs
  without downloading ChEMBL.
- Documentation and notebooks no longer depend on internal packages or data.

### Removed

- The inaccurate claim that an open-source `1.0.0` artifact was released.
- The undocumented cache behavior previously described in the README; the
  current package does not implement a cache.
