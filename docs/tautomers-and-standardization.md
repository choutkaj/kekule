# Tautomers and standard forms

`kekule::tautomers` enumerates the tautomers of a molecule and picks one of
them as canonical. `kekule::standardization` writes the molecules of a record
one way. This page says what each does, how both were validated against RDKit's
`MolStandardize`, and where they differ from it.

## Which one to use

| You want | Call |
| --- | --- |
| The forms a ligand may bind in | `enumerate_tautomers` |
| One way to write a record, with every component kept | `standardize` |
| The neutral parent of a salt | `neutral_parent` |
| One form per compound, to find duplicates | `neutral_parent`, then `canonical_tautomer`; see the warning below |
| One step alone, such as charges only | `standardize_with` and `StandardizationOptions::steps` |

```rust
use std::collections::BTreeSet;

use kekule::tautomers::{enumerate_tautomers_with, TautomerOptions};
use kekule::topology::AtomIndex;

// `ligand` is bonded to a cysteine through atom 7, which must not change.
let options = TautomerOptions {
    fixed_atoms: BTreeSet::from([AtomIndex::new(7)]),
    ..TautomerOptions::default()
};
let set = enumerate_tautomers_with(&ligand, &options)?;
for tautomer in set.tautomers() {
    for moved in &tautomer.moved_hydrogens {
        println!("{} to {}", moved.from, moved.to);
    }
    // `edit_map` carries the ligand's coordinates to the tautomer.
    let coordinates_follow = &tautomer.edit_map;
}
```

**Duplicates and stereo.** The canonical tautomer clears a configuration
that tautomerism destroys, such as the centre alpha to a carbonyl of alanine
or ibuprofen, so the two enantiomers of such a compound have one canonical
tautomer. RDKit does the same by default. When enantiomers must stay apart,
fix the specified stereocentres, which keeps their configurations and lets
every other site tautomerize:

```rust
use kekule::stereo::StereoElementKind;
use kekule::tautomers::{canonical_tautomer_with, TautomerOptions};

let parent = neutral_parent(&record)?.topology;
let fixed_atoms = parent
    .stereo_elements()
    .filter(|(_, element)| element.is_specified())
    .filter_map(|(_, element)| match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => Some(stereo.center),
        _ => None,
    })
    .collect();
let options = TautomerOptions { fixed_atoms, ..TautomerOptions::default() };
let key = canonical_tautomer_with(&parent, &options)?.tautomer.canonical_smiles;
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
positions count once, unless a fixed atom tells them apart. The order is that
in which they are found; it does not depend on threads, hashing or an earlier
perception.

**Closed sets.** RDKit applies transforms forward only, and some have no
reverse. The set it finds can then depend on the tautomer it starts from. Kekule
also undoes each transform, so all members of a set give the same set. With
`reversible: false` it follows RDKit.

**Canonical tautomer.** The highest score wins, with RDKit's terms and weights:
aromatic rings, then quinones, oximes, carbonyls, methyl groups, guanidines,
and penalties for aci-nitro groups and for hydrogens on S, P, Se and Te. Equal
scores are resolved by the least canonical SMILES, which is Kekule's and not
RDKit's, so the two may choose differently among equals.

**Stereo.** A label a transform destroys is cleared from every member, and all
others stay. That holds for a double bond that becomes part of a cumulene, as
in the aci-nitro form of nitrostyrene; RDKit keeps this label in the other
members.

## Standard forms

`standardize` runs normalize and reionize, and keeps every component, so sodium
acetate stays sodium acetate. `neutral_parent` runs normalize, reionize, remove
salts and solvents, keep the largest fragment, neutralize, normalize, reionize,
so sodium acetate gives acetic acid. `standardize_with` runs the steps of its
options.

| Step | Rules |
| --- | --- |
| Normalize | RDKit's 22 rules: nitro, sulfone, pyridine oxide, azide, diazo, sulfoxide, phosphate, and recombining or moving conjugated charges |
| Reionize | Charges bare Li, Na, K, Mg, Ca and Cl, then moves protons from the strongest acid to the weakest base over 33 acid and base pairs |
| Remove salts and solvents | 61 counterions and solvents; never the last component |
| Keep the largest fragment | Most atoms, then greatest weight, then least canonical SMILES |
| Neutralize | Adds and removes hydrogens; anions that balance a quaternary cation stay unless `neutralize_all` is set, and so do cations without a hydrogen |

Differences from RDKit, all intended:

- Among equally strong acids the choice follows the canonical atom ranking, so
  that the result does not depend on the order of atoms. RDKit's reionizer
  takes the first in the input.
- When lasting cations outnumber the anions, no anion is neutralized. RDKit
  neutralizes them all, which moves the total charge away from zero.
- Pyridine is recognized as a solvent. RDKit's pattern for it has localized
  bonds and matches nothing.
- Dimethyl sulfoxide is removed as a solvent also after normalization has
  written it `C[S+](C)[O-]`. RDKit then misses it and may keep it as the largest
  fragment.
- Metals are not disconnected from organic ligands. RDKit's `Cleanup` does so
  first.
- An isotope-labelled hydrogen is removed only when no ordinary one is left,
  also where RDKit refuses to.

Among the limits: no ring-chain tautomers, no estimate of stability or of the
charge at a pH, and at most 1,000 tautomers and transforms unless told
otherwise.

## Validation

The reference is RDKit 2026.03.3 on the SMILES of the wwPDB Chemical Component
Dictionary (CC0), run with `tools/tautomer-reference`. RDKit canonicalizes both
sides. Tautomers are compared with `reversible: false`.

### Tautomers

51,642 components of one fragment. Kekule could not read 303 of them when this
was run: in 284 the two ends of a ring bond carry equal `/` or `\` marks, and 19
are malformed or have stereo marks that contradict each other or stand where no
stereocenter is. It now reads all but two; see
[stereo support](stereo-support.md). Two more were enumerated only after this run.

| Both complete: 50,311 | Molecules | Share |
| --- | ---: | ---: |
| Same set | 49,576 | 98.5 % |
| Same set but for stereo labels | 642 | 1.3 % |
| Kekule has more | 86 | 0.2 % |
| RDKit has more | 5 | |
| Each has others | 2 | |
| **Same canonical tautomer** | 49,546 | 98.5 % |
| Same but for stereo labels | 621 | 1.2 % |
| Another of equal score | 131 | 0.3 % |
| Another of higher score | 13 | |

What the differences are:

- *Convention.* 560 of the stereo differences are at P, S or As with `=O` and
  `-OH` or `-O⁻` on it, which Kekule does not take for a stereocenter because
  a proton shift inverts it. Equal scores are resolved by each tool's own
  SMILES.
- *Other labels, 82.* RDKit lists 24 sets with a form twice, with and without a
  label. The other 58 are nitroalkenes, as above; adamantanes whose labels
  distinguish nothing; polyenes where RDKit loses the label of a double bond no
  transform touched; and ring atoms of three neighbors, whose chirality RDKit
  reads differently at a ring closure.
- *RDKit's set depends on where it starts.* 77 of the 86 larger sets are found
  by RDKit too when it enumerates its own results again. The other 9, mostly
  3H-indoles and quinoid forms of fused rings, are not.
- *RDKit has more.* The closed set has the missing ones in 3 of the 5. In the
  other 2, RDKit cannot read the SMILES it wrote. The 2 where each has others
  are two Kekulé forms of one eight-membered ring.
- *Score.* RDKit's own scoring function gives Kekule's choice the higher score
  in all 13.

One tool or both reached a limit on 1,026 molecules, whose sets are not
compared. The canonical tautomers of 931 of them agree.

| Other checks | |
| --- | --- |
| Every member gives the same set and canonical tautomer | 1,310 of 1,310 molecules, 11,950 tautomers |
| 1 and 8 threads give the same result | 1,987 of 1,987 |
| Tautobase, 524 pairs, each partner found from the other | 98.9 % (RDKit and `reversible: false` 96.0 %) |
| Tautobase, both partners have one canonical tautomer | 98.9 % (RDKit 97.1 %) |

The round trips are over a sample of 1,476 components, without those of more
than 40 tautomers. The 6 Tautobase pairs that are not found are 4 pyridines
with an acidic CH beside the ring, anthrone and anthrol, and cyanamide and
carbodiimide. RDKit has no transform for them.

### Standard forms

52,440 components, salts and mixtures included; 51,747 that both read.

| Step | Same | Stereo label | Charge or Kekulé form | Other |
| --- | ---: | ---: | ---: | ---: |
| Normalize | 51,106 | 639 | 2 | 0 |
| Reionize | 51,104 | 632 | 11 | 0 |
| Remove salts and solvents | 51,109 | 631 | 2 | 5 |
| Keep the largest fragment | 51,114 | 631 | 2 | 0 |
| Neutralize | 51,079 | 632 | 21 | 15 |
| Neutralize all | 51,106 | 627 | 5 | 9 |
| All steps | 51,089 | 640 | 8 | 10 |

- The labels are those at P, S and As above, and symmetric cages. In 8
  sulfoxides, normalized to `[S+][O-]`, both tools hold the same configuration
  and RDKit reads the text of a charged sulfur that closes a ring as the other
  one.
- Charges on other atoms are choices among equally strong acids; P07 and FL5
  are two Kekulé forms of one eight-membered ring.
- The 5 salts are the pyridine that RDKit's pattern misses.
- The others are metal complexes, cyclopentadienyl ions RDKit cannot write, and
  ions whose hydrogens are all deuterium.

### Speed

On a desktop shared with other work, per thread: 19 molecules/s forward and 12/s closed
over the whole dictionary, against 2.1/s for RDKit from Python. The median is
3 ms forward and 6 ms closed. The slowest take 14 to 24 s and have 500 to 1,000
tautomers (L0T, A1J0C, DC9, WJW). Standardization runs at about 110 molecules/s
per thread for all seven option sets of the table together.
