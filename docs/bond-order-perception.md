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
again as `ResidueBondOrdersPerceived`.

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

RESULTS

### Failures

FAILURES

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
