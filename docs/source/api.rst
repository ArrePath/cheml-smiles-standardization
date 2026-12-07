cheml-smiles-standardization API Reference
==========================================

Core Functions
--------------

.. automodule:: cheml_smiles_standardization
   :members:
   :undoc-members:
   :show-inheritance:
   :noindex:

Constants
---------

.. autodata:: cheml_smiles_standardization.standardization.BAD_ATOMS
   :annotation: SMARTS pattern for atoms not commonly found in organic molecules

Charge-preserving microstates
-----------------------------

Use ``standardize_microstate`` for a single connected molecule whose supplied
protonation sites matter. For example, spelling out all three ammonium H atoms
gives the same key as writing the bracket H count.

.. code-block:: python

    from cheml_smiles_standardization import standardize_microstate

    charged = standardize_microstate("[H][N+]([H])([H])C")
    assert charged.microstate_smiles == "C[NH3+]"
    assert charged.net_charge == 1
    assert standardize_microstate("CN").net_charge == 0

The operation preserves isotopes, attached hydrogen counts, tetrahedral and
double-bond configurations, and enhanced stereo groups. It accepts ordinary
explicit hydrogens and writes a coordinate-free canonical isomeric CXSMILES.
Atom maps, nonchemical atom properties and data substance groups are omitted.
The key must reproduce itself and preserve the stereo graph when read back.
Explicit enhanced stereo groups are part of the key, including an absolute
group such as ``|a:1|``. A wedge annotation requires coordinates so RDKit can
resolve its direction before writing the key.

Three families of functional groups have equivalent resonance drawings.

* Nitro groups such as ``CN(=O)=O`` are written as ``C[N+](=O)[O-]``.
  When the terminal oxygens differ in isotope, the lower isotope number
  receives the double bond (an unspecified isotope has number zero).
* A sulfoxide with two carbon substituents, such as ``C[S+](C)[O-]``,
  is written with an S=O bond, ``CS(C)=O``.
* Carbon-bound organic azides ``C[N-][N+]#N`` and ``CN=N#N`` both give
  ``CN=[N+]=[N-]``.

Other functional groups, including amidinium and guanidinium, retain their
supplied resonance drawings. Those drawings can produce distinct keys.

Salts, mixtures, structural substance groups, global racemic flags, wavy
bonds and stereo specifications that cannot be preserved raise
``SmilesStandardizationInvalidInputError``. The optional element and wildcard
checks default to enabled and use the package's usual exceptions.
Use ``get_microstate_policy()`` with the same options to obtain the policy
identity. Its digest covers the policy version, both checks and the installed
RDKit and package versions.
