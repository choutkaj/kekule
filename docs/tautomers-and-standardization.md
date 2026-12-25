# Tautomers and standard forms

`kekule::tautomers` enumerates the tautomers of a molecule and picks one of
them as canonical. `kekule::standardization` writes the molecules of a record
one way. This page says what each does, how both were validated against RDKit's
`MolStandardize`, and where they differ from it.

## Which one to use

| You want | Call |
| --- | --- |
| The forms a ligand may bind in | `enumerate_tautomers` |
| One form per compound, to find duplicates | `standardize`, then `canonical_tautomer` |
| The neutral parent of a salt | `standardize` |
| One step alone, such as charges only | `standardize` with `StandardizationOptions::with_steps` |

```rust
use kekule::molecule::AtomId;
use kekule::tautomers::{enumerate_tautomers, TautomerOptions};

// `ligand` is bonded to a cysteine through atom 7, which must not change.
let options = TautomerOptions::default().with_fixed_atoms([AtomId::new(7)]);
let set = enumerate_tautomers(&ligand, &options)?;
for tautomer in set.tautomers() {
    for moved in tautomer.moved_hydrogens() {
        println!("{} to {}", moved.from(), moved.to());
    }
    // `atom_map()[i]` is the input atom of atom `i`.
    let coordinates_follow = tautomer.atom_map();
}
```

Neither function guesses. Enumeration does not say which tautomer is stable,
and standardization reports every change with the input atoms it touched.

## Tautomers

37 transforms move one hydrogen along a path of up to eleven atoms: keto and
enol, imine and enamine, amide and imidic acid, lactam and lactim, the annular
hydrogens of azoles and their fused systems, amidines and guanidines, nitroso
and oxime, nitro and aci-nitro, furanones, cyanic and isocyanic acids, and
phosphonic acids. They are applied to every new tautomer until none is new, or
until `max_tautomers` (1,000) or `max_transforms` (1,000) is reached, which
`completion()` reports.

Two forms are one tautomer when their canonical SMILES are equal, so symmetric
positions count once, unless a fixed atom tells them apart. The order is that in which they are found; it does not
depend on threads, hashing or installed perception.

**Closed sets.** RDKit applies transforms forward only, and some have no
reverse. The set it finds can then depend on the tautomer it starts from. Kekule
also undoes each transform, so all members of a set give the same set. With
`with_reversible(false)` it follows RDKit.

**Canonical tautomer.** The highest score wins, with RDKit's terms and weights:
aromatic rings, then quinones, oximes, carbonyls, methyl groups, guanidines,
and penalties for aci-nitro groups and for hydrogens on S, P, Se and Te. Equal
scores are resolved by the least canonical SMILES, which is Kekule's and not
RDKit's, so the two may choose differently among equals.

**Stereo.** A label a transform destroys is cleared from every member. RDKit
does the same for the labels it calls stereogenic; it lists some tautomers
twice, with and without a label, where Kekule clears it.

## Standard forms

By default `standardize` runs normalize, reionize, remove salts and solvents,
keep the largest fragment, neutralize, normalize, reionize.

| Step | Rules |
| --- | --- |
| Normalize | RDKit's 22 rules: nitro, sulfone, pyridine oxide, azide, diazo, sulfoxide, phosphate, and recombining or moving conjugated charges |
| Reionize | Charges bare Li, Na, K, Mg, Ca and Cl, then moves protons from the strongest acid to the weakest base over 33 acid and base pairs |
| Remove salts and solvents | 61 counterions and solvents; never the last component |
| Keep the largest fragment | Most atoms, then greatest weight, then least canonical SMILES |
| Neutralize | Adds and removes hydrogens; anions that balance a quaternary cation stay unless `with_neutralize_all(true)` |

Differences from RDKit, all intended:

- Among equally strong acids the choice follows the canonical atom ranking, so
  that the result does not depend on the order of atoms. RDKit's reionizer
  takes the first in the input.
- When lasting cations outnumber the anions, no anion is neutralized. RDKit
  neutralizes them all, which moves the total charge away from zero.
- Pyridine is recognized as a solvent. RDKit's pattern for it has localized
  bonds and matches nothing.
- Metals are not disconnected from organic ligands. RDKit's `Cleanup` does so
  first.
