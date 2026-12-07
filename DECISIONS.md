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
