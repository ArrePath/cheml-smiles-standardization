# Parent canonicalization of CX stereo and organic azides

## Identity and compatibility

A valid cis or trans ring alkene supplied as CXSMILES should produce the same parent key as the corresponding directional SMILES. For example, RDKit 2026.09.2 with parent policy v3 gives both `C1CCCC=CCCCC1 |c:4|` and `C1CCCC=CCCCC1 |t:4|` the key `C1=CCCCCCCCC1`. A corrected key can therefore differ for a valid input. Reusing a v3 profile ID would let a caller look up an old result that merged these two structures. Use a new parent canonicalization version (v4) and align the package major with the repository's compatibility convention. Historic keys remain reproducible with the previous package.

The existing parent API signatures, strict and forgiving result conventions, and neutralization, tautomerization and fragment-selection chemistry continue to apply.

## Validate CX stereo at input

Extract the relevant CX handling from the microstate implementation into shared code. Validate the original declaration while the input text is available, before RDKit cleanup or a compound wrapper's projection to plain SMILES. Materialize valid ring double-bond geometry so it survives cleanup. Accept consistent SMILES and CX stereo, including wedges resolved by coordinates. Reject contradictory declarations, unresolved wedges, discarded group members, and global racemic flags that would otherwise become absolute stereo. Preserve the existing handling of representable unknown stereo, including wavy bonds and ring `ctu` in parent CX output. For plain output, write the exact standardized stereo whenever possible. If a relative relationship survives cleanup and cannot be expressed in plain SMILES, `standardize_one` reports a loss. The compound API retains its documented plain-output projection for that case.

The parent compares stereo with the input structure at admission and with the cleaned parent at serialization. Deprotonation can remove a nitrogen stereocenter. Selecting a parent fragment can discard stereocenters on the other fragment. Either change is allowed. Keep the microstate-specific hydrogen and stereo conservation checks in the microstate API. Retain support for named SMILES and for parent inputs whose stereo survives the current pipeline, including stereo types beyond the microstate checker. For Mol and InChI inputs, work with the information available in the parsed structure.

## Recommended azide rule

Normalize the three supported spellings of a carbon-bound organic azide to R–N=[N+]=[N−]. The representations `C[N-][N+]#N`, `CN=N#N` and `CN=[N+]=[N-]` must agree within each API. Share the narrowly matched rule used by the microstate path and apply it before parent operations that depend on local charge or valence. Each API continues to apply its own protonation policy elsewhere on the molecule. Keep isotope placement and stereo on neighboring atoms. Other functional-group conventions are outside this change.

A CX-only change would fix stereo loss while leaving the demonstrated azide split. Including azides in the same new parent policy gives both fixes one compatibility transition.

## Acceptance

- Compare ring cis and trans, a valid wedge against its tetrahedral SMILES equivalent, conflicting and unresolvable stereo, and representable unknown and enhanced stereo. Exercise strict and forgiving behavior, batch and compound entry points, and plain output projection.
- Check equivalent azide spellings, including reversed atom order, isotope-labeled azides and an adjacent stereocenter. Include an ionizable group elsewhere and confirm each API's intended protonation behavior.
- Regenerate and compare the existing parent goldens from the committed inputs. None of the 12,376 inputs has a parsed CX block or matches a noncanonical azide query, so also add permanent compatibility cases for these changes. Run the parent reference suite, check supported RDKit compatibility against the new cases, and verify the microstate suite.
- Document which inputs can change, the new profile identity and what callers with stored keys need to recompute. Identify the reference release and supported RDKit builds using the repository's existing compatibility evidence process.
