# Charge-preserving microstate standardization

## Public contract

For issue 3, add a SMILES/CXSMILES entry point for a single connected structure. Two spellings of methylammonium should yield the same key. Methylamine and methylammonium should yield different keys. Moving a proton between chemically distinct atoms must also yield a different key, even when the total charge stays the same.

Export `standardize_microstate(smiles, *, bad_atoms_check=True, wildcard_check=True)`. Return a two-field named tuple with `microstate_smiles: str` and `net_charge: int`. This supports named access and unpacking. Use the package's existing exception hierarchy for invalid input, disallowed elements and wildcards. Report discarded specified stereo as `input_stereo_ignored`. Treat a disconnected graph as invalid input. Both atom checks follow the package's element definitions. A wildcard can also fail the element check.

Export `get_microstate_policy(*, bad_atoms_check=True, wildcard_check=True)`. Use the existing policy dictionary layout with a separate microstate policy name and version starting at 1. Hash canonical compact, sorted-key JSON containing the policy name, version, effective options, RDKit version and package version. The runtime versions belong in the digest because toolkit upgrades can change canonical output. Keep the existing parent policy and entry points on their current code path.

## Producing the key

1. Parse with sanitization and hydrogen removal disabled. Capture specified atom stereo, directional bond stereo and enhanced group membership before cleanup. Reject empty or disconnected graphs. Apply the requested atom checks.
2. Sanitize and assign stereo. Verify the disposition of each specified center and each directed double-bond specification, including specifications RDKit clears as invalid. Track corresponding atoms and relative configurations through hydrogen removal. Raw CW/CCW tags depend on neighbor order and cannot be compared directly after reordering.
3. Remove ordinary explicit hydrogens when the equivalent implicit or bracket H preserves the chemistry. Retain isotope H and H needed to encode stereo. Compare the total number of attached hydrogens at each corresponding heavy atom across normalization, counting implicit, bracket and neighboring hydrogen atoms exactly once.
4. Scope valence normalization to nitro, sulfoxide and organic azide resonance spellings. Document the input/output forms with examples. Prefer narrowly matched bond-order and local formal-charge edits that retain atom correspondence. Account for RDKit's own valence changes during sanitization. Exclude rules that tautomerize, migrate a proton, choose a fragment or neutralize the molecule. Verify net charge, isotope placement, per-site H occupancy, stereo and enhanced groups after processing. Reject any structure for which preservation fails.
5. Remove nonchemical atom properties, including reaction metadata. Write canonical isomeric CXSMILES with the package's coordinate-free writer flags. Reparse and run the same single pass on the emitted key. Require identical text and charge before returning. This costs a second pass but provides a fixed-point check on every accepted key.

## Evidence for acceptance

Use a separate, hand-checked microstate golden fixture. Include atom-order and explicit-H variants of amines and ammonium ions, each supported resonance pair, inequivalent sites with equal net charge, zwitterions, isotopic hydrogen, opposite tetrahedral and double-bond configurations, and enhanced stereo groups. Include asymmetric substituted examples so a proton transfer or stereo inversion remains observable. Verify exact expected strings and charges and reapply the public API to every accepted key. Exercise a normalized functional group in a molecule containing a stereocenter.

Cover invalid and discarded stereo, salts and mixtures, the two atom-check options, exclusion of nonchemical properties, and the policy digest inputs. Run the existing parent standardization and policy suite against its checked-in expectations. The microstate fixture has an independent compatibility contract.

## Alternatives

Adding an option to the parent pipeline would expose this API to its fragment selection, reionization and uncharging steps. Using the entire RDKit normalization catalog would allow transformations beyond the three reviewed families. The dedicated entry point and small rule set make the allowed chemistry explicit.
