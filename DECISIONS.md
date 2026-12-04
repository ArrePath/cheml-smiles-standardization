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
