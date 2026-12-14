## 2026-12-14 — Verify periodic stereo identity without a Standard InChI gate

Verify periodic SMILES candidates using the enhanced-stereo-aware graph matcher alone, and derive returned `inchi` and `inchikey` from the selected canonical candidate. Standard InChI ignores enhanced stereo groups, so RDKit's CXSMILES canonicalization of `STEREO_AND`/`STEREO_OR` groups legitimately flips drawn enantiomers and changes not only `/m` but also `/t` when combined with an absolute center or another relative group—rejecting a full-InChI or `/m`-ignored gate. Pre-canonicalizing with `Chem.CanonicalizeStereoGroups` was also rejected because it chooses different canonical representatives than `Chem.MolToCXSmiles`.

## 2026-12-07 — Plain parent keys must identify the standardized stereoisomer

A caller can use a plain `standardize_one` key as a molecular identifier.
Choosing an arbitrary member of a relative stereo group, or erasing the
group's relationship between centers, would give that identifier a different
meaning. Report unrepresentable stereo in v4. Preserve the compound API's
documented projection for callers that explicitly request it. Recompute keys
from source records because a v3 key can already have lost that information.
[Design](docs/plans/completed/2026-12/parent-cx-and-azides.md)

## 2026-11-26 — Relative stereochemistry in plain compound keys

Plain SMILES cannot specify that several centers have a relative configuration while their absolute configurations remain unknown. Explicit plain-key requests therefore lose that relationship. Choosing an arbitrary enantiomer would attach measurements to an unsupported absolute structure. The default CXSMILES key preserves the relative configuration for grouping.

## 2026-11-25 — Preserve stereochemical identity when a writer cycles

Use the smallest periodic SMILES that represents the standardized input. An
unconditional minimum would give the two cubane stereoisomers in RDKit #9907
the same lookup key despite their distinct stereo InChIKeys. Rejecting every
such cycle would lose inputs that have a faithful representation. The orbit
API continues to expose the individual writer outputs for lookup and diagnosis.
[Design](docs/plans/completed/2026-11/stable-canonical-keys.md) ·
[Upstream cubane report](https://github.com/rdkit/rdkit/issues/9907)

For 2D inputs, use the explicitly assigned stereo graph for InChI and
InChIKey. InChI can infer double-bond stereo from a drawing when the molecular
graph leaves it unspecified. Choosing the coordinate-derived identifier
would make a lookup key depend on the layout. Preserve the original
coordinates in the optional molecule for callers that need the depiction.

## 2026-12-07 — Microstate policy identity includes the runtime versions

A microstate key identifies the supplied protonation sites and stereo. We
include the package and RDKit versions in its policy digest because a change
in the CXSMILES writer can change that key. The parent policy can rely on its
separate cross-version compatibility matrix. Extending that guarantee to
microstates would require equivalent evidence for the new transformations.
[Design](docs/plans/completed/2026-12/charge-preserving-microstates.md)
