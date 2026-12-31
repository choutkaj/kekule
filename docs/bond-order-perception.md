# Bond order perception

`kekule::bond_orders` reads bond orders, formal charges and hydrogen counts
from 3D coordinates. This page says what it does, how to call it, how it was
validated, and where it is wrong. The method and its references are in the
[module documentation](../crates/kekule-chem/src/bond_orders.rs).

## When to use it

Bond orders and charges are represented chemistry: Kekule never guesses them
unasked. A source that states none gives single bonds and a report that says
so. Perception is the explicit step from there:

| You hold | Call |
| --- | --- |
| A `Topology` and its `Positions` | `infer_bond_orders` (no change) |
| A `Topology` and its `Positions`, to change | `assign_bond_orders` (a `Rewrite`: the new topology, its `EditMap` and the assignment) |
| A `Topology`, its `Positions`, and the atoms of a ligand or residue | `assign_listed_bond_orders` (a `Rewrite`: the new topology, its `EditMap` and the assignment) |
| An XYZ frame | `XyzReadOptions::bond_orders` set to `Some(options)` |
| An mmCIF or PDB entry with residues that have no template | `ConnectivityOptions::perceive_bond_orders` set to `true` |

A residue with a component template never needs it: the template states its
orders. The mmCIF and PDB option only touches residues reported as
`ResidueBondsInferred` or `ResidueBondOrdersUnstated`, and reports each one
again as `ResidueBondOrdersPerceived`. A bond of such a residue whose order a
record gives, as a `_struct_conn` row with a value order or a `CONECT` record
that lists the bond twice does, keeps that order and counts toward the
valence of its atoms.

```rust
use kekule::bond_orders::assign_listed_bond_orders;
use kekule::topology::Rewrite;

// `structure` has a ligand whose bonds are all single; `ligand` lists its atoms.
let Rewrite { topology, edit_map: map, report: assignment } =
    assign_listed_bond_orders(structure.topology(), structure.positions(), &ligand)?;
for issue in &assignment.issues {
    eprintln!("{issue}");
}
if !assignment.alternatives.is_empty() {
    // A tautomer or protonation state fits nearly as well: decide, or ask.
}
let structure = structure.edited(topology, &map, &[])?;
```

## What the result says

A `BondOrderAssignment` has, for every atom it covered, the formal charge and
implicit hydrogen count with the geometry they were read from (neighbour
count, pyramidality, bond angle), and for every bond the order with its
length. Beyond that:

- `alternatives`: the other assignments within
  `BondOrderOptions::ambiguity_margin` of the best, each as the atoms and
  bonds that differ. Resonance forms of the result are not alternatives; a
  tautomer, another protonation state or another total charge is. One more
  is listed whatever its penalty, the reading without disputed bonds
  (`BondOrderAlternative::without_disputed_bonds`, see
  [models that are wrong](#models-that-are-wrong)).
- `issues`: atoms that no bond orders, charge and hydrogen count give an
  allowed valence (`AtomUnresolved`; they are left neutral and nothing is
  made a radical), a requested total charge no assignment has
  (`TotalChargeUnreachable`), and hydrogens found incomplete
  (`HydrogensIncomplete`).
- `hydrogens`: how the hydrogens were read. With no hydrogen atoms every
  atom takes the hydrogens its valence lacks; with hydrogens only on atoms
  other than carbon, carbons do; otherwise hydrogens are taken as complete,
  unless the complete reading needs a charged or unresolved atom and the
  geometry fits much better with hydrogens added, or a hydroxyl group lacks
  its hydrogen and the caller says that models do
  ([hydroxyl groups without their hydrogen](#hydroxyl-groups-without-their-hydrogen)).
- `coordination_bonds`: the bonds to metals, which kept their order.

## What it cannot know

Coordinates without hydrogens do not show protonation. Each group then takes
the neutral form its geometry fits: a carboxylic acid, not a carboxylate; an
amine, not an ammonium; an amidine, not an amidinium. A charge is assigned
only where no neutral form gives every atom a valence: a quaternary nitrogen,
a nitro group, an N-oxide, an azide. State the total charge
(`BondOrderOptions::total_charge`) when you know it, or run protonation
afterwards ([protonation](protonation.md)).

Tautomers differ by a few hundredths of an ångström in their bond lengths.
With ideal coordinates the right one is usually found; with coordinates from
a 2 Å crystal structure it often is not, and the alternatives say so when the
two fit about equally.

Strong acids are an exception a caller can ask for.
`BondOrderOptions::strong_acids_ionized`, set to `true`, gives the acids of
phosphorus, sulfur, arsenic and selenium, and nitric acid, their anions
where hydrogens are missing: an oxygen whose only neighbour is one of these
elements, or a nitrogen that holds three such oxygens and nothing else,
takes -1 where it would take a hydrogen. A phosphate monoester is then the
dianion, a phosphate diester and a sulfonate the anion, free phosphate,
sulfate and nitrate the ions without a hydrogen. A nitro group, whose nitrogen holds a
carbon, and a nitrate ester are read as before. This is the state the
wwPDB's dictionary gives the nucleotides of a chain and the nitrate ion, and
most reference force fields expect. It is off by default because the
dictionary draws the same groups of free ligands, ATP among them, as neutral
acids, and because the second hydrogen of a phosphate (pKa near 6.5) is a
question of pH. Carboxylic acids and other weak acids
stay neutral: their state depends on their surroundings, and a protonation
step decides it. The oxygens of an oxo-anion of a metal, such as tungstate,
are not covered either: perception assigns a metal no charge, so it cannot
state the charge of the whole ion.

Metal complexes are assigned ligand by ligand: bonds to metals stay as they
are and donors take the charge of their anion. The oxidation state of the
metal, and carbon donors such as carbenes and cyclopentadienyl rings, are
outside the model.

### Hydroxyl groups without their hydrogen

A model with hydrogen atoms often lacks those of hydroxyl groups: their
positions depend on hydrogen bonds, so refinement leaves them out, and a
neutron model has them only where the density shows them. An oxygen without
a hydrogen atom whose one neighbour is a carbon is then a hydroxyl group, or
an alkoxide, and the atoms do not say which.

Where the hydrogens read as incomplete, stated so or found so, the carbon
decides. On a carbon that stands as a saturated one (four neighbours, three
that make a pyramid, or two at an angle below 117°) the oxygen takes an
implicit hydrogen, and its bond stays single at 1.38 Å or more. On a flat
carbon it keeps the charge of a phenolate, an enolate or a carboxylate, as
its bond lengths have it.

Where every other hydrogen is an atom, detection reads the hydrogens as
complete and the oxygen as an alkoxide. Seven components of the dictionary
are drawn that way, and they are right as read.
`BondOrderOptions::hydroxyl_hydrogens_added`, set to `true`, reads the hydrogens
as incomplete instead, with `HydrogensIncomplete` among the issues, and the
oxygen takes its hydrogen. Set it for deposited models: of the five glucose
residues of the cellopentaose of the neutron model 3X2P, three have every
hydrogen but those of one or two hydroxyl groups. It decides nothing where
the completeness of the hydrogens is stated, or where no carbon holds a
hydrogen atom. Nor does it where the oxygen reads as that of a carbonyl
group, because its carbon lacks a hydrogen as well: over the dictionary's
model coordinates, which have every hydrogen, 168 components have a carbonyl
group on a carbon that the model leaves pyramidal, 1.38 Å or more from its
oxygen.

### Models that are wrong

Perception reads the coordinates it is given. A deposited model can hold a
bond that the molecule does not have at that length, because a restraint was
wrong or missing, and three such errors are common enough to name:

- A bond between two carbons as short as a double or triple bond, while the
  other bonds of both stand as those of saturated carbons do. The octyl chain
  of the octyl glucoside 752 of 1Q4G has bonds of 1.37 Å between carbons whose
  angles are near 112°.
- A bond between two carbons as short as a triple bond, while the bonds of
  neither are in line. The detergent `C8E` 1174 of 1QJP has a bond of 1.14 Å
  between carbons with angles of 146° and 139°.
- A bond between two carbons as long as a single bond, 1.48 Å or more, while
  the carbons lie flat among their neighbours. The pyranose ring of the octyl
  glucoside 501 of 1M2Z has flat carbons 1.54 Å apart.

From the lengths and angles alone, the first two are an alkene and an
alkyne and the third an alkene drawn too long, and the assignment says so,
since a strained ring or a conjugated chain has exactly these shapes.
Outside rings, where a double bond of 1.48 Å or more is wrong two times in
three over the dictionary's model coordinates, it is not assigned where
hydrogens are missing, unless the valence of both atoms needs it. In rings such a bond is right nineteen times
in twenty, mostly in aromatic systems refined loosely, and stays.

In each case the assignment lists one more alternative, the reading in
which every such bond is single, with its penalty, however large
(`BondOrderAlternative::without_disputed_bonds`). A caller that knows what
the ligand is, or that shows the choice to a person, finds there what else
the atoms may be. It is listed only where hydrogens are missing: hydrogen
atoms decide these cases.

Two more rules weigh what such errors most often make of a group, where
hydrogens are missing. A double bond from a carbon to a nitrogen that has no
other neighbour costs a penalty of 1, and one to a carbon that has no other
neighbour a penalty of 3: an amino group and a methyl group are far more
common than an imino group and a methylidene group, and an error of 0.05 Å
makes one of the other. An amidine drawn as `C(=N)N` in the dictionary can
come out as its other tautomer for it.

A carbon and an oxygen bonded to nothing else but a metal, without hydrogen
atoms, are carbon monoxide up to 1.20 Å and formaldehyde beyond: two atoms
have no geometry but their distance.

What stays undecided on deposited coordinates, and is no error of the
assignment:

- A group whose bonds have the lengths of another group. The quinone and
  the ketone of the doxorubicin of 1D12 have C–O bonds of 1.36 to 1.42 Å,
  those of a hydroquinone and an enol, and read as such. The keto forms cost
  far more than the margin; a larger margin lists them among many others.
- A bond to another residue that should be double. Bonds to atoms out of
  scope keep their order, so the retinal of 2L6X, bound to its lysine as a
  Schiff base by a single bond, has a carbon with three bonds and a hydrogen,
  which reads as a carbanion.
- Hydrogens that are atoms on some heteroatoms and missing on others, as in a
  model from neutron diffraction with partly exchanged deuterium (0QS of
  2JJJ). Detection reads the hydrogens of heteroatoms as complete, and an
  amide without its hydrogen atom becomes an imidate. State
  `HydrogenCompleteness::Missing` for such a model: its hydrogen atoms still
  count, and every atom takes the hydrogens its valence lacks.
- A residue whose neighbours are not in the model. The first modelled
  residue of a chain reads with a free amine, and a sugar whose bond to its
  asparagine the entry does not state, as N-acetylglucosamine 1 of 1HZH, with
  two hydrogens on its anomeric carbon.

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
| model | present | not given | 99.35 | **99.77** | 99.77 | 99.82 |
| ideal | absent | not given | 97.05 | **97.15** | 97.63 | 99.50 |
| ideal | absent | given | 98.00 | **98.16** | 99.56 | 99.56 |
| model | absent | not given | 78.60 | **78.69** | 84.90 | 86.98 |
| model | absent | given | 79.80 | **80.01** | 87.14 | 87.14 |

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
| below 0.02 Å | 9,349 | 99.97 | 95.72 | 97.59 | 99.18 |
| 0.02 to 0.04 Å | 20,239 | 99.90 | 87.74 | 94.19 | 95.88 |
| 0.04 to 0.08 Å | 16,195 | 99.71 | 65.75 | 74.33 | 76.70 |
| 0.08 Å and above | 2,817 | 98.83 | 32.62 | 37.84 | 42.35 |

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
`protonation`. Of the complete components of the benchmark it reads 0.05 %
and 0.09 % as incomplete, 28 and 47 of them.

Components with a metal reach 50 % with and 22 % without hydrogens. The
dictionary draws metal bonds as covalent bonds of a neutral donor; Kekule
keeps them as coordination and gives the donor the charge of its anion, and
the comparison reads the dictionary that way. What remains are donors with
charges below −1, carbon donors, and clusters.

Every assignment of the six runs finishes within the default search limit.
The whole dictionary takes 23 s with hydrogens and 34 s without on one core;
the slowest component takes 0.2 s, and 8 s when a total charge is stated.

### Failures

With hydrogens, 68 organic components fail on ideal and 110 on model
coordinates:

- 18 and 20 are ions without a hydrogen atom, such as phosphate, carbonate,
  nitrate and azide. The default takes a component without hydrogen atoms as
  one whose hydrogens are missing and assigns the neutral acid. Stating
  `HydrogenCompleteness::Complete` or the total charge gives the ion.
- 7 and 8 are other components without a hydrogen atom, read the same way:
  the fullerene becomes its hydride, and carbon monoxide at the 1.21 Å of
  its ideal coordinates formaldehyde.
- 5 and 30 are read as lacking hydrogens although the dictionary gives every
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

Without hydrogens, of the 1,436 organic failures on ideal coordinates 941
are another protonation state of the dictionary's compound, 245 another
tautomer, and 250 another compound. On model coordinates 3,025 of 10,385 are
another tautomer and 1,015 another protonation state; the rest follow the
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
