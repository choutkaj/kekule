# Bond order perception

`kekule::bond_orders` reads bond orders, formal charges and hydrogen counts
from 3D coordinates. This page says what it does, how to call it, how it was
validated, and where it is wrong. The method and its references are in the
[module documentation](../crates/kekule/src/bond_orders.rs).

## When to use it

Bond orders and charges are represented chemistry: Kekule never guesses them
unasked. A source that states none gives single bonds and a report that says
so. Perception is the explicit step from there:

| You hold | Call |
| --- | --- |
| A `Molecule` and its `Positions` | `infer_bond_orders` (no change) |
| A `MoleculeEditor` and its `Positions` | `assign_bond_orders` |
| A `StructureEditor` and the atoms of a ligand or residue | `assign_structure_bond_orders` |
| An XYZ document | `XyzInterpretOptions::with_bond_orders(Some(options))` |
| An mmCIF or PDB entry with residues that have no template | `ConnectivityOptions::with_perceive_bond_orders(true)` |

A residue with a component template never needs it: the template states its
orders. The mmCIF and PDB option only touches residues reported as
`ResidueBondsInferred` or `ResidueBondOrdersUnstated`, and reports each one
again as `ResidueBondOrdersPerceived`. A bond of such a residue whose order a
record gives, as a `_struct_conn` row with a value order or a `CONECT` record
that lists the bond twice does, keeps that order and counts toward the
valence of its atoms.

```rust
use kekule::bond_orders::{assign_structure_bond_orders, BondOrderOptions};

// `structure` has a ligand whose bonds are all single; `ligand` lists its atoms.
let mut editor = structure.to_editor();
let assignment = assign_structure_bond_orders(&mut editor, &ligand, &BondOrderOptions::default())?;
for issue in assignment.issues() {
    eprintln!("{issue}");
}
if !assignment.alternatives().is_empty() {
    // A tautomer or protonation state fits nearly as well: decide, or ask.
}
let structure = editor.finish()?;
```

## What the result says

A `BondOrderAssignment` has, for every atom it covered, the formal charge and
implicit hydrogen count with the geometry they were read from (neighbour
count, pyramidality, bond angle), and for every bond the order with its
length. Beyond that:

- `alternatives()`: the other assignments within
  `BondOrderOptions::ambiguity_margin` of the best, each as the atoms and
  bonds that differ. Resonance forms of the result are not alternatives; a
  tautomer, another protonation state or another total charge is.
- `issues()`: atoms that no bond orders, charge and hydrogen count give an
  allowed valence (`AtomUnresolved`; they are left neutral and nothing is
  made a radical), a requested total charge no assignment has
  (`TotalChargeUnreachable`), and hydrogens found incomplete
  (`HydrogensIncomplete`).
- `hydrogens()`: how the hydrogens were read. With no hydrogen atoms every
  atom takes the hydrogens its valence lacks; with hydrogens only on atoms
  other than carbon, carbons do; otherwise hydrogens are taken as complete,
  unless the complete reading needs a charged or unresolved atom and the
  geometry fits much better with hydrogens added.
- `coordination_bonds()`: the bonds to metals, which kept their order.

## What it cannot know

Coordinates without hydrogens do not show protonation. Each group then takes
the neutral form its geometry fits: a carboxylic acid, not a carboxylate; an
amine, not an ammonium; an amidine, not an amidinium. A charge is assigned
only where no neutral form gives every atom a valence: a quaternary nitrogen,
a nitro group, an N-oxide, an azide. State the total charge
(`BondOrderOptions::with_total_charge`) when you know it, or run protonation
afterwards ([protonation](protonation.md)).

Tautomers differ by a few hundredths of an ångström in their bond lengths.
With ideal coordinates the right one is usually found; with coordinates from
a 2 Å crystal structure it often is not, and the alternatives say so when the
two fit about equally.

Metal complexes are assigned ligand by ligand: bonds to metals stay as they
are and donors take the charge of their anion. The oxidation state of the
metal, and carbon donors such as carbenes and cyclopentadienyl rings, are
outside the model.

## Validation

The test set is the wwPDB Chemical Component Dictionary (snapshot of
2026-12-25, 52,450 components). Every released component with at least two
heavy atoms and complete coordinates is perceived from its ideal and from its
model coordinates, with and without its hydrogens, and compared with the
dictionary's own bond orders and charges. The harness is part of the
benchmark suite ([benchmarks](../benchmarks/README.md), "Bond order
perception"): `python benchmarks/bench.py perception --ccd components.cif`.

Kekule gets the dictionary's connectivity with every bond single, every atom
neutral and no hydrogen counts; hydrogen completeness is left to detection,
and no total charge is given unless a column says so.

### Equivalence

Two assignments of one component are compared at these levels, each
containing the one before:

| Level | Meaning |
| --- | --- |
| `exact` | Every bond order and every formal charge is equal. |
| `kekule` | Every heavy atom has the same formal charge and hydrogen count: only the placement of double bonds differs, as between the two drawings of benzene. |
| `kekule-symmetric` | The same up to a symmetry of the molecular graph, as when the charge of a carboxylate sits on its other oxygen. |
| `resonance` | Every heavy atom has the same hydrogen count, the net charge is equal and no atom is unresolved: two Lewis structures of one species, as a nitro group drawn with five bonds or with separated charges. |
| `resonance-symmetric` | The same up to a symmetry of the molecular graph, as when the hydrogen of a carboxylic acid is on its other oxygen. |
| `tautomer` | Hydrogen counts are equal on every atom other than N, O, P, S and Se, and those hold the same number of hydrogens between them, at the same net charge. |
| `protonation` | As `tautomer`, but the hydrogens on N, O, P, S and Se may differ in number when the net charge differs by as much: the same compound in another protonation state. |

Symmetry is decided by Weisfeiler-Leman colour refinement of the heavy-atom
graph, which separates all but contrived graphs.

A component counts as assigned correctly at the `resonance-symmetric` level:
the same compound in the same protonation state, drawn as any of its Lewis
structures. `tautomer` and `protonation` say how the failures without
hydrogens divide.

### Results

Components without a metal whose dictionary valences Kekule's valence model
allows ("organic", about 50,300 with ideal and 48,700 with model
coordinates), in per cent of components:

| Coordinates | Hydrogens | Total charge | `kekule-symmetric` | `resonance-symmetric` | `tautomer` | `protonation` |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| ideal | present | not given | 99.60 | **99.86** | 99.86 | 99.90 |
| model | present | not given | 99.34 | **99.76** | 99.76 | 99.80 |
| ideal | absent | not given | 96.99 | **97.09** | 97.57 | 99.45 |
| ideal | absent | given | 97.96 | **98.12** | 99.51 | 99.51 |
| model | absent | not given | 75.66 | **75.72** | 84.23 | 86.29 |
| model | absent | given | 76.77 | **76.95** | 86.44 | 86.44 |

With hydrogens, RDKit's `rdDetermineBonds.DetermineBondOrders` (2026.03.3)
reaches 98.97 % on the ideal and 98.98 % on the model coordinates of the same
components at `resonance-symmetric`, given the net charge that Kekule is not
given; it fails or exceeds ten seconds on 1.0 % of them, and takes 1,390 s
where Kekule takes 23 s. It has no mode without hydrogens.

Model coordinates are those of one deposited structure and carry its errors.
By the root mean square difference of the model and ideal lengths of the
bonds between heavy atoms:

| Difference of bond lengths | Components | With hydrogens | Without: `resonance-symmetric` | Without: `tautomer` | Without: `protonation` |
| --- | ---: | ---: | ---: | ---: | ---: |
| below 0.02 Å | 9,349 | 99.97 | 94.12 | 97.48 | 99.05 |
| 0.02 to 0.04 Å | 20,239 | 99.90 | 83.85 | 93.52 | 95.22 |
| 0.04 to 0.08 Å | 16,195 | 99.68 | 62.80 | 73.37 | 75.70 |
| 0.08 Å and above | 2,817 | 98.76 | 31.59 | 37.10 | 41.43 |

So with hydrogens the assignment stays above 98 % through coordinate errors
of 0.1 Å.
Without them it holds on coordinates as good as the ideal ones and decays
with the error: hydrogen atoms fix the valence of every atom, and without
them a carbon with an error of 0.05 Å in its bonds is as well trigonal as
tetrahedral. Where hydrogens are absent and the coordinates are
experimental, read the alternatives, or supply the hydrogens' count from
elsewhere: a template, a SMILES, or the total charge.

Hydrogens that are partly present are not a mode of the benchmark. Measured
once during development, with each hydrogen atom of the dictionary removed
with a probability of 0.2: the default detection reads 96 % of the
components that then lack a hydrogen as incomplete, and assigns 79 % of them
on ideal and 75 % on model coordinates at `resonance`, 94 % and 93 % at
`protonation`. Of the complete components of the benchmark it reads 0.06 %
and 0.12 % as incomplete.

Components with a metal reach 49 % with and 20 % without hydrogens. The
dictionary draws metal bonds as covalent bonds of a neutral donor; Kekule
keeps them as coordination and gives the donor the charge of its anion, and
the comparison reads the dictionary that way. What remains are donors with
charges below −1, carbon donors, and clusters.

Every assignment of the six runs finishes within the default search limit.
The whole dictionary takes 23 s with hydrogens and 34 s without on one core;
the slowest component takes 0.2 s, and 8 s when a total charge is stated.

### Failures

With hydrogens, 68 organic components fail on ideal and 116 on model
coordinates:

- 18 and 20 are ions without a hydrogen atom, such as phosphate, carbonate,
  nitrate and azide. The default takes a component without hydrogen atoms as
  one whose hydrogens are missing and assigns the neutral acid. Stating
  `HydrogenCompleteness::Complete` or the total charge gives the ion.
- 7 and 9 are other components without a hydrogen atom, read the same way:
  the fullerene becomes its hydride, carbon monoxide formaldehyde.
- 5 and 35 are read as lacking hydrogens although the dictionary gives every
  one, because the geometry contradicts them: an azide bent to 123° in its
  model coordinates reads as a triazene.
- 38 and 51 take another net charge than the dictionary's. With every
  hydrogen present, a cation and the anion two electrons richer are both
  closed-shell drawings of the same atoms, and the geometry seldom tells them
  apart. The total charge decides them.

Besides the tiers, the benchmark counts two kinds of assignment that pass
them but that a chemist would not draw. None with hydrogens gives an atom a
higher valence than the dictionary does, as a thiophene sulfur with four
bonds would be (RDKit: 21 and 19). 2 and 12 with hydrogens have more
charged atoms than the dictionary's drawing of the same species.

Without hydrogens, of the 1,466 organic failures on ideal coordinates 946
are another protonation state of the dictionary's compound, 242 another
tautomer, and 278 another compound. On model coordinates 4,146 of 11,830 are
another tautomer and 1,003 another protonation state; the rest follow the
coordinate error, as the table above shows.

181 components are compared apart, because the dictionary's own orders and
charges give an atom a valence that Kekule's valence model does not allow,
so that no assignment could equal them.

`benchmarks/perception-known-differences.toml` bounds each of these classes,
so that a change that adds failures fails the benchmark.

## Known gaps

- Protonation states and, on experimental coordinates, tautomers are not
  determined without hydrogens (above).
- Coordinates with errors of 0.1 Å in bond lengths decide single against
  double bonds unreliably where no other evidence exists. Planarity, angles
  and valence carry most assignments through such errors; an isolated C–O or
  C–N bond of in-between length does not survive them.
- Two neighbouring atoms that both lack a hydrogen read as a double bond when
  hydrogens are otherwise present. State `HydrogenCompleteness::Incomplete`
  when hydrogens are known to be missing.
- Formal charges are −1, 0 or +1, with −2 only for an oxide or sulfide held
  by metals. Carbon and nitrogen donors of metals with higher charges, and
  radicals, are reported as unresolved or read as the nearest closed-shell
  form.
- Elements that take part are B, C, N, O, F, Si, P, S, Cl, Ge, As, Se, Br,
  Sb, Te, I and At. Bonds between other atoms keep their order.
