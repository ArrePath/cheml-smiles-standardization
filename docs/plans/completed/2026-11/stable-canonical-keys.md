# Stable canonical keys for release 3.0.0

## Contract

With the same output options, feeding a successful standardized SMILES back into
`standardize_one` must reproduce the same SMILES and stereo-stripped SMILES.
The guarantee applies to results reached through SMILES, InChI and mol inputs,
including batch and DataFrame callers. Preserve the original query and input
type in the response. Keep the public `standardize_orbit` API for inspecting
the underlying sequence, including transient steps and both sides of a cycle.

## Selecting a representation

Use the existing single-pass chemistry pipeline and bounded orbit traversal.
Verify the common fixed point with a second pass when the emitted SMILES differs
from the input. An identical SMILES input and output already establish that
the same deterministic pass will reproduce the result. For a repeated cycle, discard
any transient prefix. Select the lexicographically smallest periodic SMILES
whose parsed structure represents the initially standardized molecule under the
requested output profile. For a stereo-bearing cycle, verify that candidate
against the cleaned molecule using a whole-molecule, chirality-aware comparison
including enhanced stereo, and check the corresponding InChI when available.
If the writer perceived aromaticity differently on successive passes, compare
the explicit Kekulé bond orders with chirality enabled. Return
consistent identifiers for the selected structure. Preserve optional molecule
data, including original coordinates where available. Compute identifiers for
2D depictions from RDKit’s assigned stereo graph. This preserves E/Z assigned
when reading the drawing and prevents InChI from inferring additional E/Z on
bonds left unassigned. Treat an “either” double bond in a
molfile as unspecified E/Z when matching it to its SMILES representation. For a transient ending
in a fixed point, verify that the fixed point preserves the intended identity.
Honor the existing strict and forgiving error conventions when the orbit
exceeds its bound or no faithful representation can be established.

The unconditional orbit minimum proposed in issue 56 would give one lookup
key to both forms of the synthetic cubane. On RDKit 2026.9.2 their stereo
InChIKeys differ, and a chirality-aware match distinguishes them. Each has a
faithful SMILES within the two-cycle, so restricting the choice to that
structure can give both stable, distinct keys. Rejecting the entire cycle is
simpler but would discard both of these representable inputs.

## Acceptance

- Verify first-pass and repeated output on the 12,376 committed inputs in plain
  and CXSMILES modes, including field-by-field comparisons with the v3 goldens.
- Exercise the cubane from both sides, pacritinib, uncharging, enhanced stereo,
  transient prefixes, an unclosed orbit and strict/forgiving failures. Confirm
  that the selected SMILES and returned chemistry agree for the cubane.
- Measure the common-case cost against the current PR on the same inputs.
  Re-evaluate all candidates in the compatibility window because stabilizing
  the public outputs could admit builds excluded by the single-pass pipeline.
  Update metadata, the matrix, goldens and the release guide from those results.

The upstream cubane writer problem is tracked in [RDKit issue 9907](https://github.com/rdkit/rdkit/issues/9907). The v3
contract concerns repeatability of successful standardized outputs. It cannot
recover stereochemistry already lost by another producer.
