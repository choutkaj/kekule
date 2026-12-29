# Specification

This document defines Kekule's ownership boundaries, cross-module invariants,
and API rules: what each owner is responsible for and what must hold between
owners. How an operation works — its options, limits, numerical policies, and
per-format details — belongs in Rustdoc beside the implementation; the links
below point to it, and `cargo doc --workspace --all-features --no-deps --locked`
builds it. The [capability index](docs/capabilities.md) lists supported features
and their limits.

Change this document in the same change that alters ownership, vocabulary, or a
cross-module rule.

## Ownership map

| Owner | Authoritative responsibility | Must not own |
| --- | --- | --- |
| `Molecule` | One nonempty connected graph, derived `Perception`, `MoleculeProperties` | Coordinates, hierarchy, system classification |
| `Topology` | Reusable definitions and their complete molecule instances, qualified identities, dense atom and bond order, one `Hierarchy`, classification, `TopologyProperties`, layout identity | Geometry or bonds between separate instances |
| `Hierarchy` | Chains, residues, and atom sites over live instance atoms, with source labels and author identifiers | Atoms, bonds, or molecule boundaries |
| `Geometry` | The one owned coordinate payload, shared and copied on write: one arrangement of a topology's atoms in dense atom order, with positions, optional cell, occupancies, B factors, velocities, forces, and `GeometryProperties` | A topology; a place in an order; a weight; owner values while a set in memory holds it |
| `Structure` | One shared `Topology` and one `Geometry` bound to it | A second chemical or hierarchy model; a place in an order |
| `StructureSet` | One shared topology, set properties, `Geometry` values in a stable order, an optional `Order` with one value per geometry, per-geometry columns (`PropertyTable<GeometryIndex>`), the only home of its geometries' scalars, and the `Period` of each periodic column | An order value on a geometry; a scalar on a geometry; weights or a clustering; how it was sampled; a codec's frame state or a reader's failure types |
| `StructureSetDescription` | A set without its geometries: the shared topology, their number, and the set's properties, order, columns, and periods | Geometries; where they are kept; a codec's record layout |
| `Clustering` | One optional cluster per geometry of a set, and one representative geometry per cluster | Geometries; the set; weights or populations; persistence |
| `FrameBuffer` | One `Geometry` bound to its topology plus the frame's time and step, reused across the frames of a stream | A second in-memory trajectory type |
| `PartialCharges` | One checked partial charge per atom of one shared topology, in dense atom order, with one `ChargeOrigin` per instance identifying the model that charged it | Geometry; force-field parameters; a charge model or its state |

### Vocabulary

Kekule names what a system is made of with these words and uses no others for
these concepts.

A **definition** is a molecule's reusable chemistry stored once in a topology,
and an **instance** is one placement of a definition in a topology. A method
named `molecule()` returns a `Molecule`.

A **geometry** is where the atoms of one topology are, plus the per-atom state
recorded at that arrangement: positions in dense atom order, an optional
periodic cell, occupancies, B factors, velocities, forces, and geometry
properties. A cell spans its three vectors from its origin, the coordinate
origin unless placed elsewhere. A geometry carries no topology; it is *bound* to one when it has a
property row per atom and bond of that topology.

A **structure** is a topology and one geometry of it. The topology stays
coordinate-free and may be shared with other structures, sets, frames,
selections, and prepared potentials.

A **structure set** is one shared topology and many geometries of it, in a
stable order, with an optional `Order` saying what that order means.

**Log weights** are one optional natural-log weight per geometry of a set, a
plain `&[Option<f64>]` that a set reduction or a clustering takes; a geometry
without one is left out. A **cluster** is a group of geometries with one
representative member, and a **clustering** groups some geometries of a set
into clusters. Log weights and clusterings are values beside a set, indexed
by its geometries.

A **frame** is a geometry as a trajectory file stores it, with its time and
step. Frames belong to `kekule::traj` alone.

`Model` never names a structure. It stays for perception models
(`AromaticityModel`, `ValenceModel`), physical and machine-learning models
(`WaterModel`, NAGL bundles), and the `MODEL` records of PDB and mmCIF, which
this document calls coordinate models.

A salt, solvent box, or protein-ligand complex is a topology containing
connected molecules. Covalent connectedness determines molecule boundaries;
hierarchy and noncovalent interactions do not. Adding a bond between instances
constructs a new connected molecule and publishes a new topology.

Dense numerical containers carry values and units, not atom identity or
topology handles. The owning topology or structure translates semantic IDs to
dense indices and validates every associated array and property column.

See the [crate overview](crates/kekule/src/lib.rs),
[molecular owner](crates/kekule/src/molecule/owner.rs),
[topology types](crates/kekule/src/topology/mod.rs),
[structure types](crates/kekule/src/structure/mod.rs), and
[structure sets](crates/kekule/src/structure/structure_set.rs).

## Represented and derived chemistry

A molecule's graph is authoritative atom, bond, connectivity, and represented
stereo state. Its storage is private: `Molecule` and `MoleculeEditor` answer the
same graph reads (`atoms`, `bonds`, `neighbors`, `bond_between`, stereo) as
their own methods. Local `AtomId` and `BondId` identify entities within one
molecule. A published graph is dense in every ID space and never changes
structure in place. Only a `MoleculeEditor` edits structure, on a draft of the
same graph whose deleted entities leave empty slots. Publication renumbers survivors in draft
order and reports the correspondence; a draft without deletions keeps its IDs.
Whole-molecule transformations, such as hydrogen addition and removal, edit a
draft and republish. Atom
chemistry includes element, isotope, charge, radical, hydrogen declaration, and
atom map; annotations use properties instead of extending every atom or bond
with a map. Bonds carry localized orders. Aromaticity is perceived state, not a
bond order. Source aromatic and stereo syntax is normalized during
interpretation, which drops and reports a configuration asserted at an atom or
double bond that is not stereogenic.

Represented stereo is configurational: tetrahedral centers, double bonds,
cumulenes, and atropisomeric axes on a single bond, each with a specified or
unknown configuration. A cumulene with an odd number of double bonds is
cis/trans, stored on its middle bond with the chain's ends as focus atoms;
an allene or longer even cumulene is an axis, stored at its middle atom.
`Molecule::cumulated_chain` is the one reading of such a chain, for Kekule and
its callers: the ordered atoms and bonds, the ends, and the middle atom or
bond. A chain that closes into a ring has no ends, so there is none.
The [stereo support](docs/stereo-support.md) contract lists what each format
reads and writes, and what is not represented, such as helicenes.

Represented stereo must refer to valid focuses and adjacent carriers, with the
required focus bond order and consistent assertions and groups, and
implicit-hydrogen carriers must agree with the atom's implicit hydrogens: its
fixed count, or the valence model's inference. One
validator checks these conditions for explicit stereo edits, publication, and
`MoleculeEditor::validate`, before canonicalization; graph-edit pruning checks
references alone, since hydrogen transforms change a carrier and its
declaration in separate steps. An edit that invalidates stereo — changing a
focus order, adding a bond to a focus, deleting a carrier bond — prunes the
affected stereo and group memberships locally, and the editor reports every
pruned element; so does a bond order or a deleted atom that breaks a
cumulated chain or changes its length. A carrier that can follow an edit does: a deleted
substituent hands its place to the implicit hydrogen its single bond leaves,
so `F[C@](C)(Cl)CC` without its methyl is `F[C@H](Cl)CC`, and a single bond
that takes an atom's only implicit hydrogen takes its place, as a bond at an
atom whose stereo has a lone pair takes the lone pair's. A chemistry edit — an
atom's element, isotope, charge, radical, or hydrogen count, a bond order, a
bond, or an atom deleted — rechecks stored stereo when the edits are
complete, before the draft is checked or published: an element that the
local candidate rules or the full symmetry analysis admitted before the edits
and refuse after them is pruned and reported, however far from it the edit
was, so a carbinol carbon made a carbonyl loses its center, as does the
center of hexan-3-ol made pentan-3-ol, and an atropisomer axis whose
biaryl ring an element edit makes symmetric, and the edit stands. So is an element
whose focus atom the edits leave in no valence state its element and charge
allow, as a carbinol carbon whose C–O bond was made double keeping its
hydrogen. An element they refused before stays, and so does one while the
valence cannot be perceived. The edits between two checks are not judged
one by one, so a sulfoxide made a sulfonium oxide in one draft keeps its
center, while a draft published in a state outside them, as a quaternary
carbon made a neutral nitrogen, loses it. A center that gains or loses its implicit hydrogen trades it with
a lone pair carrier. Hydrogen transforms recheck nothing. Placing atoms at a
stored center — adding its hydrogen, attaching in its hydrogen's or lone
pair's place, fusing a ring, settling — realizes
the stored configuration where the placement decides it, as at a center drawn
flat; a configuration the coordinates already contradict stays as found.
`StructureEditor::invert_stereocenter` and `flip_double_bond` invert a
center or a double bond by moving atoms: the center's two smallest branches
outside a ring swap places by a half turn each, and the double bond's
smaller side turns half a turn about it, so no other configuration changes
and nothing is mirrored; stored stereo at the focus is inverted with them
(`StereoElement::inverted`), keeping its group.
`cleanup_stereo` removes, and reports, the stored assertions the full
symmetry analysis proves non-stereogenic, such as the center of 3-pentanol
stated through an editor, and a group keeps its other members.
`state_coordinate_stereo` restates stored stereo as coordinates show it and
keeps every assertion and group: an ungrouped or absolute element they
contradict is inverted, a relative group's members invert together or the
group is reported, and each focus left unasserted that they define gains an
absolute element.
Enhanced stereo groups
belong to a connected molecule: splitting a correlated group across components
is rejected at publication, while absolute memberships may split. Formats that
cannot encode a relationship fail explicitly.
The stereo value types (`StereoElement`, `TetrahedralStereo`,
`DoubleBondStereo`, `AxisStereo`, `AlleneStereo`, `StereoGroup`) are
non-exhaustive: callers build them with `new` and read their fields. Their
fields stay public and writable (an element's group excepted, which only
group edits set), so the constructors check nothing and nothing relies on
them: the molecule editor validates every element and group it is given,
and readers build stereo through it.
`StereoElement::inverted` states the other configuration of the same focus
and carriers. `StereoDescriptor::opposite` is the descriptor of an element
inverted alone (`S` for `R`, `s` for `r`, `Z` for `E`), not of the mirror
image, and `StereoDescriptor::grouped_name` writes the label of a member of
an enhanced stereo group: `RS`, `SR`, `MP`, or `PM` for a center or axis of
an AND or racemic group, the descriptor with a star (`R*`, `E*`) otherwise.

`Perception` is reconstructible state derived from the exact represented graph
under an explicit model or policy: valence, rings, aromaticity, conjugation,
resonance delocalization, and installed CIP descriptors. Resonance
delocalization marks, per bond, whether moving a formal charge changes its
order; it reads the graph locally and enumerates no contributor. Resonance
contributors are separately requested results borrowing the source molecule;
default perception never enumerates them or rewrites represented bond orders
and charges. Task-specific descriptors, force-field typing, scoring, and
analyses belong in separate result objects; attaching selected values as
properties is deliberate. Hybridization is such a result, not a section:
`perception::hybridization` assigns it by RDKit's rules, on request, from
installed conjugation and implicit hydrogens, for companion crates and
other consumers to share, and an edit leaves an earlier result stale.
`perception::prepare` is the one preparation that charge models and force
fields type from: a perceived private copy with every hydrogen explicit, and
by a `PreparationPolicy` the charges of pentavalent nitrogen and phosphorus
separated without changing the total charge, radicals refused, and valences
the valence model has no opinion on accepted. Each companion crate states its
policy instead of keeping its own copy.
A charge model's failure is `ChargeError::Model`, naming the definition it
failed on; the built-in Gasteiger and EEQ-graph models give one
`ChargeModelError` as its source, which names the model whose parameters an
atom lacks and carries a perception or preparation failure unchanged.

`Perception` exposes only its sections, and each section owns its queries and
records mandatory provenance: the model, the model's revision, plus the
policy where results depend on it. A revision numbers one model's outputs and
rises whenever they change for any input. Consumers that perceive what is
missing reuse an installed section only when its model, revision, and policy
match what they would perceive themselves, rather than revalidating it.
Stepwise perception (`perceive_aromaticity` reading valence,
`perceive_conjugation`, `perceive_resonance`) and consumers that require
installed perception, such as the SMILES writers and substructure matching,
read the installed sections as they are, of any model or revision. Ring
membership has no model or revision. Perceive again to bring stored sections
to this Kekule's revisions. Perception that
succeeds less completely than its model intends, such as a ring set of
depth-first cycles, says so in `Perception::warnings`, derived from that
provenance.

Chemical edits invalidate dependent perception; property changes do not.
Detached perception is checked against graph references and dimensions before
installation, and installation never repairs or rewrites represented chemistry.
Default perception does not add atoms, materialize stereo, or assign CIP.

Every perception step, resonance enumeration, hybridization, and building or
installing a detached `Perception` fail with one `perception::PerceptionError`.
Its `step()` names the step, and its `kind()`, a `PerceptionErrorKind`, says
what went wrong; a kind that names one atom, bond or limit carries it, and
list data read through accessors (`violations()`, `uncovered_bonds()`).
Perception over a topology, structure or structure set also names the failing
molecule definition (`definition()`). The message's first sentence names the
step and the definition: `Cannot perceive valence in molecule definition 3.`

Bond orders, formal charges and hydrogen counts are represented chemistry, so
a source that states none of them (XYZ, or an mmCIF or PDB residue without a
template) gives single bonds and says so. `bond_orders` reads them from
coordinates, as an explicit operation that is an inference and reports as
one. `infer_bond_orders` returns a typed assignment without changing the
molecule; `assign_bond_orders` and `assign_structure_bond_orders` apply it to
a molecule draft or to listed atoms of a structure draft, transactionally.
The assignment gives, for every atom and bond it covers, the charge, hydrogen
count and order with the geometry they were read from, the other assignments
that fit nearly as well, and the atoms it could give no valence; it assigns
no radical, and leaves bonds to metals, dative bonds and bonds to atoms out
of scope as they are. Interpretation uses it only where an option asks
(`XyzInterpretOptions::with_bond_orders`,
`ConnectivityOptions::with_perceive_bond_orders`) and reports what it read;
[bond order perception](docs/bond-order-perception.md) gives the method and
its measured accuracy.

Explicit hydrogens are separate graph atoms. Implicit hydrogens are all
attached hydrogens represented without graph atoms; total counts also include
explicit hydrogen neighbors. An atom's implicit count is either fixed or wholly
inferred, never a mix. Fixed counts remain known without perception, and
perception never overwrites them; inferred counts are unknown after chemical
edits until perception is recomputed. Topology and structure edits keep fixed
counts whole: an atom gains a hydrogen for each unit of bond valence a
deletion, a lower order, or a subset cut takes from it, and gives one up for
each unit it gains. A gain takes a declared radical electron first, then a
hydrogen, then fills open valence; past the largest allowed valence it is
owed, later losses pay it back first, and publication fails while any is
owed. A loss fills the atom only up to the smallest valence its element and
charge allow at or above what remains with its hydrogens and radical
electrons, so a sulfoxide that loses its oxygen is a sulfide. Batch
deletions settle once for the whole set, as a subset of the survivors caps
them. Every bond counts with its order's valence: a single bond to a metal
trades a hydrogen, as for a chloride or a methyl cut from its metal, and
coordination that trades none is a dative bond. A metal's count never
changes.
`perception::valence::open_valences` names fixed atoms still short of their
valence. Explicit/implicit conversion
preserves composition and stereo. It has two levels, `Molecule` and
`StructureEditor` (which also places hydrogens), and both report in one
vocabulary: `AddHydrogensReport` and `RemoveHydrogensReport`, generic over the
level's atom ID (`AtomId` or `EditAtomId`). A molecule's removal also returns the
correspondence of its renumbered atoms; an editor keeps its handles. CIP assignment is transactional, respects
represented stereo, and reports unsupported or exhausted ranking rather than
treating unfinished work as a tie. A separate function installs the
descriptors that can be ranked and reports the elements that cannot; no
descriptor it installs rests on the unknown one of an unranked element.
Stereo symmetry searches, CIP ranking and assignment, and coordinate stereo
fail with one `stereo::StereoError`; a failed CIP assignment lists every
failure (`StereoError::cip_failures`), and a stereo validation failure every
violation (`StereoValidationError::violations`).

Perception runs once per reusable definition and publishes atomically: a
definition whose installed default perception is unchanged since perception
installed it is shared rather than perceived again, so perceiving after an edit
costs the definitions the edit changed, which a run's executor perceives in
parallel with the one-thread result. A definition read from a native file
never counts as perceived by the default profile: its stored perception is
installed as stored, and topology perception perceives it again whole, so a
perceived topology never mixes revisions. Perceiving a structure or structure set
installs a new topology snapshot that keeps the source's layout identity, so
selections, prepared potentials, and streaming bindings stay usable. Failure
leaves all definitions and geometry state intact.

See [graph storage](crates/kekule/src/molecule/graph.rs),
[represented stereo](crates/kekule/src/molecule/stereo.rs),
[perception state](crates/kekule/src/molecule/perception.rs),
[chemical perception](crates/kekule/src/algorithms/perception.rs), and
[stereo algorithms](crates/kekule/src/algorithms/stereo.rs).

## Topology, hierarchy, and classification

A published topology is nonempty and contains only complete connected molecule
instances and used definitions. Definition reuse is explicit; ordinary
construction does not intern chemically equal inputs, and structure-file
interpretation reuses definitions by the rule in
[Parsing, interpretation, and export](#parsing-interpretation-and-export).
Public traversal is instance-first. A definition is a storage and reuse
mechanism, not another chemical owner.

`Topology` is one flat owner. Definitions and instances are peers, and neither
nests inside a separate layout object. Dense orders, hierarchy, classification
overrides, and properties sit beside them. Layout identity is an explicit token
minted when a topology is published, not a consequence of how fields are
allocated or shared.

System atom and bond identities qualify a molecule-local ID with its instance.
Chain, residue, and atom-site IDs are topology-global. Dense indices are a
separate coordinate and property ordering, never interchangeable with semantic
IDs; publication establishes complete, deterministic, constant-time mappings
between them. Dense atom order is stored, not derived: format interpretation
keeps source atom-row order, and editors and subsets keep surviving atoms in
source order and append added atoms in the order they were added. Dense bond order is instance order, then local bond ID.

`Hierarchy` is owned exactly once by `Topology`. Its storage is private and
columnar: chain, residue, and atom-site views read the columns directly and are
the only read path. The topology editor stages edits by handle over its
source, format interpretation stages it by ID, and both publish the same
columns. Atom sites refer to live `InstanceAtomId`
values and do not copy atoms. One chain or residue may span molecules, and one
molecule may span chains. Source labels and author identifiers remain typed
metadata with their namespaces and insertion codes. Hierarchy membership never
fabricates covalent bonds. Publication derives a private hierarchy index shared
by every snapshot of the layout, so hierarchy walks cost what they return.

Each reusable definition has one `MoleculeClass` shared by all its instances,
and each residue has one `ResidueClass`. These are intrinsic classifications,
not contextual roles such as receptor or ligand, and do not affect molecular
identity. Inference runs at topology publication without chemical perception
and combines conservative component recognition, graph evidence, and
inter-residue connectivity; conflicting strong evidence yields `Other`.
Explicit assignments keep their intent separately from inferred values, and
`ClassAssignment` reports which one a published class is. Unchanged complete
entities keep their classifications through subsets and appends; changed
chemistry or informative new context reclassifies the affected entities. See
[classification](crates/kekule/src/topology/classification.rs),
[builder publication](crates/kekule/src/topology/builder.rs), and
[topology editing](crates/kekule/src/topology/editor.rs).

One-letter codes and sequences are derived, not hierarchy state. A residue's
code follows from its component identity, and only a monomer of a polymer has
one; a chain's sequence joins the codes of the monomers it holds. The
alignment of two chain sequences is a result object; the chains' polymer kind
chooses its scoring. The sequence
a file states for a polymer entity, including unobserved monomers, is format
metadata owned by the structure's provenance. See
[sequences](crates/kekule/src/sequence.rs),
[sequence alignment](crates/kekule/src/sequence/alignment.rs),
[hierarchy](crates/kekule/src/topology/hierarchy.rs), and
[qualified lookups](crates/kekule/src/topology/lookup.rs).

Polymer vocabulary has one home, `topology::polymer`. A residue's
`PolymerKind` follows from its class: an amino acid is a monomer of a
peptide, and a DNA or RNA nucleotide one of a nucleic acid. Its backbone is
the atoms whose name has a `BackboneRole` of that kind: `N CA C O` of an
amino acid, with `OXT` at a C terminus, and `P OP1 OP2 OP3 O5' C5' C4' C3'
O3'` of a nucleotide. The roles accept one alias table (CHARMM's and
GROMACS's C-terminal oxygens, the PDB format version 2 phosphate and sugar
names), and they read one atom name: an atom site's label atom name, else its
author atom name. The guide atom a trace follows is an amino acid's `CA`, and
a nucleotide's `P`, else `O5'`, else `C5'`. The selection language's
`backbone` and `sidechain`, DSSP, sequences and classification use this
vocabulary; the selection language's identifier terms, such as `name`, follow
author identifiers instead. See
[the polymer vocabulary](crates/kekule/src/topology/polymer.rs).

## Construction, editing, and subsets

Published structural state changes through editors or explicit
transformations. Editors are the one construction and mutation route: `new()`
starts an empty editor that builds a value from scratch, and `to_editor()` or
`into_editor()` starts one from a published value. Adding one shared
`Arc<Molecule>` several times publishes instances of one definition, and so
does `add_instance` with one of the source's definitions. Such an instance
takes its definition's class as it is; residues reclassify only new
definitions. An edit of an instance's chemistry or class gives it a
definition of its own.
`Topology::from_molecules`, `Topology::from_molecule`, and
`Structure::from_molecule` publish complete molecules in one call. Every draft
publishes an owned value. Drafts may
temporarily violate connectedness; publication may not. Checked boundaries
reject invalid references, dimensions, and empty systems. `validate` and
`try_finish` support recovery without consuming the draft.
Mutable access must preserve safety immediately, without depending on a
mutation guard's destructor being called. A structure draft reads its topology
draft through `topology()`, and `topology_mut()` reaches the topology edits
that need no coordinates. `StructureEditor` repeats a `TopologyEditor` edit as
its own method only when the edit must keep the draft's geometry in step
(slots resized, annotations cleared, rows of deleted atoms dropped); an edit
that needs no such coordination is reached through `topology_mut()` and is
never repeated.

| Surface | Scope of work | Publication |
| --- | --- | --- |
| `MoleculeEditor` | One molecular graph, possibly disconnected while editing | Exactly one nonempty connected molecule |
| `TopologyEditor` | Complete molecules, instance-local atom and bond changes, whole instances, hierarchy, classification, properties | Immutable topology |
| `StructureEditor` | The same edits coordinated with explicit or derived coordinates | Topology and coordinates together |

`MoleculeEditor` is a draft, not a molecule view: it owns its draft graph,
perception, and properties. Mutable chemistry access invalidates perception
immediately; validated no-op replacements retain state.
Drafts copy on write: a draft reads its source snapshot until an edit changes,
moves, or deletes an entity, publication shares every untouched definition and
its perception with the source, and the source snapshot is never written, so an
edit costs what it changes and undo histories keep every snapshot intact.
Stable draft handles reject deleted or foreign entities. Joining or splitting
instances follows asserted connectivity. Surviving coordinates are preserved;
new atoms require supplied coordinates, unless the host asks a placement
operation on a `StructureEditor` draft (`structure::placement`) to derive them
from ideal local geometry. Placement is part of the host's edit and its one
publication, never moves an existing atom, and relaxes nothing. Settling, the
builder's completion of an edit, moves only what it reports: an atom's
hydrogens and the smaller sides of a bond or of an atom's neighbors, never
a side in a ring. Settling in place moves only hydrogens.
Builder hydrogen counts follow their own valence table, separate from the
valence model that reading uses. Geometry-only
edits retain the exact shared topology.

Append-oriented construction preserves existing IDs and dense order. General
structural edits keep surviving atoms in source dense order and append new
atoms in creation order, except that an added atom placed in a residue that
holds earlier atoms follows the last of them, so residues stay contiguous.
An added residue ends its chain, or stands just before or after the residue
the edit names, and its atoms follow the same order.
The editor's own per-atom APIs, `atom_ids` and position and property columns
among them, keep handle order: surviving source atoms, then added atoms in
creation order. Repartitioned molecules receive deterministic new definitions and
instances. Hierarchy is filtered and empty nodes are pruned; its partition is
independent of molecule splits and merges. Per-entity annotations follow the
operation's explicit correspondence: an editor maps surviving handles to
published identities and, densely, source atom and bond indices, residues, and
chains to the published ones and back. Generic owner annotations are
conservatively cleared when their owner changes; no-op edits preserve them.

Appending a complete structure imports its definitions, perception,
classification, hierarchy, coordinates, and entity properties into the draft
without merging equal hierarchy labels. A molecule identical to a definition
the draft already holds, with equal perception and class, becomes an instance
of that definition, as interpretation shares identical molecules; publication
never searches for identical definitions. Coordinates stay in the supplied
coordinate system. Incompatible cells, property types, or units reject the
whole append, and owner-property omissions are reported. See the
[append contract](crates/kekule/src/structure/structure_editor/append.rs).

Selections bind to one topology layout, including empty selections and set
operations. Atom and bond selections hold unique entities in dense order.
Atom-to-bond conversion explicitly chooses both, either, or exactly one selected
endpoint; bond-to-atom conversion selects both endpoints. Structural subsets
may cut molecules and repartition the induced graph into connected output
definitions; one operation-specific mapping transfers hierarchy,
classification, properties, and every structure array. There is no universal
topology remapping or provenance framework.

The selection language (`select`) is text that evaluates to an
`AtomSelection`; it is a query surface over these owners, not a second
selection type. A parsed `SelectionExpr` is independent of any topology and
prints canonically. Evaluation binds the result to the evaluated topology,
reads hierarchy, classification, properties, and installed perception without
changing them, and reads coordinates only when evaluated on a structure, so
`within` is one structure's result like other spatial selections. Hosts extend
the language through the `SelectionResolver` extension trait, whose answers
must bind to the evaluated layout or be points.

The language is append-only, because hosts store expressions. Existing
keywords, operators, and results never change meaning. New keywords and
operators may be added; a keyword is never removed. The conformance corpus
pins every keyword, operator, unit, and class name with expected atoms on
fixed structures, and its lines never change.

See [molecular editing](crates/kekule/src/molecule/editor.rs),
[system editing](crates/kekule/src/topology/editor.rs),
[structure editing](crates/kekule/src/structure/structure_editor.rs),
[selections](crates/kekule/src/topology/selection.rs),
[subsets](crates/kekule/src/topology/transform.rs), the
[selection grammar](docs/selection-language.md), and the
[evaluator](crates/kekule/src/selection_language/eval.rs).

## Properties and units

Properties are annotations owned at the narrowest scope whose lifetime matches
their validity. Each scope has one typed owner built from `OwnerProperties`
scalars and `PropertyTable<R>` columns, where the row type `R` names the entity
domain. Do not introduce parallel atom or bond data containers, or maps inside
every repeated entity.

| Scope | Owner | Row domains |
| --- | --- | --- |
| Molecule definition | `MoleculeProperties` | `AtomId`, `BondId` |
| Topology | `TopologyProperties` | Instances, dense atoms and bonds, chains, residues, atom sites |
| Geometry | `GeometryProperties` (owner values only outside a set) | Dense atoms and bonds |
| Structure set | `OwnerProperties`, `PropertyTable<GeometryIndex>` | Geometries of the set |

Unsupported domains are unrepresentable rather than rejected at runtime. Reads
take the table's row type. Writes go through one length-preserving table guard,
`PropertyTableMut<R>`, handed out by each scope's `*Mut` guard: whole-column
replacement or removal, single-cell writes, and transactional batches. Its row
key `R` (`TableRow`) is an identifier or a draft's editing handle, and sets the
error type. Published tables have one row per entity. Draft tables have one row per slot: a molecule draft addresses them
by `AtomId` and `BondId`, and its graph decides which rows are live; topology
and structure drafts address them by editing handle, with columns in live-handle
order. Writing to a deleted slot or handle fails. `StructureEditor` does not
dereference to its topology draft: `topology()` reads it, `topology_mut()`
reaches edits that need no geometry, and its own `properties_mut()` holds
structure-scoped values, so the two scopes never shadow each other.

Keys are validated and never reserved. A column has one type and, for real
values, one physical unit; missing entries are explicit; column length matches
the owner's domain. Generic properties do not define chemical identity,
topology layout, or perception. Editing a published topology's properties keeps
its layout identity. Transformations transfer entity values explicitly and do
not infer annotation validity. Arbitrary source fields stay in format sidecars
unless canonical semantics, scope, and domain justify promotion. Occupancy and
B factors are typed site fields, independent of any generic property with the
same name. Positions, cells, weights, energies, time, steps, velocities, and
forces keep their dedicated APIs. Per-geometry scalars of a set, such as each
frame's potential energy, bias, or collective variable, are the set's
columns, and nothing else: a geometry a set in memory holds has no owner
values.

A single physical value in kekule's API is a typed scalar: `Length`, `Area`,
`Angle`, `Time`, `MolarEnergy`, `Charge` or `Temperature`. Each holds one `f64`
in the fixed unit of its kind (nm, nm², rad, ps, kJ/mol, e, K) and converts
only through named constructors and readers, so a value of the wrong kind does
not compile. Quantities without a scalar type are plain `f64` in a unit their
documentation states: masses in Da, concentrations in mol/L, volumes in nm³,
polarizabilities in nm³ and XTC precision in 1/nm. Bulk values are raw `f64`
arrays and vectors in the same fixed units: positions, cell vectors and
translations in nm, velocities in nm/ps, forces in kJ/(mol·nm), times in ps,
charges in e and B-factors in nm². Positions read from another length unit
through named constructors (`Positions::from_angstrom`, `from_bohr`), and
`CellParameters` keep the Å and degrees crystallographic formats state, so they
round-trip exactly. A coordinate file that writes another length unit names it
with a `LengthUnit` (Å, nm, bohr, m), whose fixed factors convert to and from
nm. A real property value or column carries a `PropertyUnit`, one of a fixed
list of named units, each with a symbol and a kind (length, molar energy,
angle, ...); a value converts to another unit of the same kind by the ratio of
their SI scales and never to a unit of another kind. There is no unit algebra
and no runtime unit type beyond these two. Checked numerical storage rejects
nonfinite values. See
[units](crates/kekule/src/units.rs) and
[properties](crates/kekule/src/properties.rs).

## Geometries and structures

A `Geometry` holds all the coordinates and per-atom state of one arrangement,
and it is the one owned coordinate payload: a structure is a topology plus one
geometry, a structure set is a topology plus many, and a frame buffer holds
one for a stream. A geometry is shared and copied on write, so moving one
between owners (`Structure::into_parts`, `from_parts`, `to_structure`,
`from_structures`) copies no coordinates. A place in an order belongs to the
set and a weight to the log weights beside it, never to a geometry. Coordinate kernels share code
through the borrowed `StructureView`.

A structure or structure set owns its shared topology once. A detached
geometry has atom rows only and acquires bond rows when a structure, set, or
frame buffer binds it. `StructureView`, obtained through the sealed
`AsStructureView` or a frame buffer, borrows a topology and a geometry, so
coordinate algorithms and writers share kernels across structures,
geometries, frames, and buffers, and read the geometry's velocities and forces
from the view. A view's `kind()` is `StructureKind::Standalone` or
`StructureKind::InSet` with a `SetContext` reporting the geometry's place and
its set's properties, its row of the set's columns (`SetContext::row`, a
`RowView`), so writers and reductions never
lose that state silently. Structure and trajectory writers hold a geometry's or frame's
place, time, step, velocities, forces, occupancies, and B factors to one
policy, `geometry_metadata`, per-atom, per-bond, own, and set properties, a
and a geometry's row of set columns to a second, `properties`, and a periodic cell to a third, `cell`; each fails by
default. Owned projections
(`to_structure`) materialize a structure with the whole geometry while sharing
the topology; a set geometry's row cells become the structure's owner values,
which copies that geometry once. A set built from structures (`from_structures`) consumes them
and requires equal layouts (`same_layout`), keeping the first structure's
topology.

Reads go through views: `Topology` lookups return `Option` views, a structure
reads its geometry through `Deref`, and `Structure::atom` joins an `AtomView`
with that atom's geometry state. Mutation goes through explicit,
dimension-preserving setters on detached geometries, the `GeometryMut` guard
an owner lends for a geometry it keeps bound (`Structure::geometry_mut`,
`FrameBuffer::geometry_mut`), the `SetGeometryMut` guard of a set in memory
(`StructureSet::get_mut`), which edits everything but
owner values and offers the atom and bond tables, and `properties_mut()`
(`topology_properties_mut()` on structures and sets, which replaces a shared
topology with a snapshot of it). The owner checks lengths, property domains,
and table dimensions on insertion, replacement, or publication. Empty property
tables may acquire their owner's dimensions; populated tables may not be
silently resized or discarded.

Building, editing, and validating a structure or geometry fail with one
`StructureError`: `Structure`, `Geometry`, `GeometryMut`, the
`StructureEditor`, and structure building share it, and its variants name
the fault (a non-finite position, a count mismatch, an incompatible cell) or
wrap the topology edit, topology build, or hierarchy error that caused it.

`crystal` holds space groups and the copies of a model in its crystal. A
`SpaceGroup` is one setting: its operations in order, read by name from a
bundled table of the 230 groups in the settings and spellings of the
International Tables and the wwPDB archive, or from a list of operations
that is a group. The library parses no Hall or Hermann-Mauguin symbol;
`tools/space-groups` generates the table and records its sources. A
`Crystal` is a periodic cell with a space group whose operations keep the
cell's lengths and angles. A `SymmetryCopy` is an operation followed by
whole cells, written `2_655`, and the model is `1_555`. `symmetry_mates`
gives, for a structure and a distance, every atom of another copy within
that distance of an atom of the structure, with its source atom, copy and
position, in the order of copies and then atoms on any number of threads.
An image within 0.5 Å of its own source atom is that atom on a special
position, never a mate, and is listed apart. `SymmetryMates::to_structure`
gives the structure followed by the residues or molecules of its mates as
one structure without a cell, with the source atom and copy of every atom,
so that perception runs across the contact; it refuses a copy by an
improper operation, whose represented stereo would be the mirror image's.
See [crystal symmetry](docs/crystal-symmetry.md).

Measurements and spatial selections operate on borrowed structures. Cartesian
measurements do not silently apply periodic imaging. A spatial selection is
one structure's result; reevaluating it across frames is explicit. Cartesian
geometry edits change coordinates atomically while keeping the exact topology,
cell, and properties. A rigid motion of a whole structure, geometry, or frame
moves its cell with its coordinates, origin included, so every atom keeps its
fractional coordinates; selection edits keep the cell. Prepared
distance, angle, and dihedral edits bind references and moving selections to a
layout, never to cached coordinates, and perform no ring closure, relaxation,
or periodic imaging. Making molecules whole across the periodic boundary is
an explicit edit of a structure (`Structure::make_molecules_whole`), and the
periodic operations of `traj` run its kernel on many geometries. See
[positions](crates/kekule/src/structure/positions.rs),
[structures](crates/kekule/src/structure/owned.rs),
[measurements](crates/kekule/src/structure/measure.rs), and the
[geometry editing contract](crates/kekule/src/structure/geometry_edit.rs).

## Structure sets and clusterings

`StructureSet` is the one container for many geometries of one topology. What
makes a set a trajectory, a scan, or a weighted sample is stated beside the
geometries, never carried by its type. Sources differ along two independent
axes and real ones combine them: an MCMC chain is ordered and its draws weigh
the same, a metadynamics run is time-ordered and weighted, a clustered
trajectory is ordered and clustered.
A reader cannot know which it has — a multi-model PDB may be an NMR bundle or
an MD run, a multi-frame XYZ conformers or an optimization history — so a
reader loads geometries and the caller states what they mean, which is an
annotation rather than a conversion.

The two axes divide on what the source recorded against what an analysis
infers.

An order is recorded, so it belongs to the set. An MD engine writes each
frame's time and step, an optimizer numbers its steps, and a scan driver
records its coordinate. An order, when present, places every geometry: a time
axis for a path produced by dynamics, steps for an optimization, or values of
one coordinate in a unit for a scan or reaction path (values need not
increase). A time axis has times, steps, both, or neither, and each column
covers every geometry or none. Order values belong to the order, not to the
geometries: selecting keeps each selected geometry's value, and a removed
geometry takes its value with it.

Columns are recorded too: per-geometry scalars, such as each frame's energy,
bias, or collective variable, in one `PropertyTable<GeometryIndex>` with a row
per geometry and missing cells allowed. They belong to the set as the order
does, and they are the only home of a geometry's scalars. A geometry entering
a set in memory (`push`, `replace`, `from_geometries`, `from_structures`,
`from_reader`) moves its owner values into its row: a new key adds a column
whose earlier cells are missing, a real converts to its column's unit, and a
value of another type or unit fails with `ColumnTypeMismatch`. A geometry
leaving (`remove`, `replace`'s returned geometry, `into_geometries`,
`to_structure`, a frame copied or collected from the set) carries its row's
cells as owner values again. Selecting, loading through a reader, an atom
subset, and a `Processed` reader keep each geometry's row; a removed geometry
takes its row; a geometry added later, pushed or appended to a growing file,
has missing cells unless it brings values. A geometry read from a file
(a set over an `IndexedFile`) keeps its codec's per-frame values, such as a
TRR frame's lambda, as its own; they are no columns until `from_reader` moves
them. `columns_mut` edits them without changing the
row count, `row` reads one geometry's cells, and `column_values` reads a real or integer column, or the order's
times, steps, or coordinates (`ColumnRef`), as one number per geometry. The
native format stores them; SDF writes a geometry's cells as data fields of its
record and its set reader reads them back, though SDF carries no types, so
text that reads as a number or a boolean comes back as one. A missing cell
writes no field. An empty value reads as a missing cell, and so do `NaN`,
`N/A`, and `NA` (any case) in a field of numbers; a field of only these
gives no column. TRR writes a frame's lambda cell. Other writers refuse
them, or omit them under the `properties` policy.

A column whose values lie on a circle, such as a dihedral from −180° to
180°, has a `Period` in the set (`StructureSet::period`), so that analyses
go round the circle. The period belongs to the column's key: the column
stays real numbers of the period's dimension or is absent, and the
operations that keep columns keep the periods. Only the native format stores
them; other writers refuse them or omit them under the `properties` policy.

Weights and clusterings are inferred, so they are values beside the set and
never fields of it. Reweighting a biased run, Boltzmann weights from
energies, and clustering are interpretations, and one set often carries
several at once; how a set was sampled, its thermodynamic state, and its
estimators belong to the host. Kekule takes log weights as a plain slice,
one optional natural log per geometry (`Option<&[Option<f64>]>`): any finite
value is one, since weights of a biased run span hundreds of orders of
magnitude, and a geometry without one is left out. A method refuses log
weights of another geometry count, or one that is not finite
(`LogWeightError`). Without log weights, every geometry counts with weight
one.

`Clustering` holds an optional cluster per geometry and a representative
geometry per cluster; every cluster has members, and its representative is
one of them. A host that selects geometries of the set selects them in the
clustering too (`Clustering::select`). A cluster's population needs log
weights: it is the exact log-sum-exp of its members' log weights, normalized
among the clusters (`Clustering::log_populations`), so the populations of a
cluster's parts add up to the cluster's. Kekule does not persist
clusterings.

A geometry is shared through `Arc` and copied on write, so selecting copies
no coordinates, and editing one geometry copies that geometry alone. Set
operations fail with one `StructureSetError`, whose `Missing` variant names
the `SetRequirement` an operation lacks; a geometry's own edits fail with
`StructureError`. Clusterings fail with `ClusteringError`.

`Order`
holds one coordinate, so a multi-dimensional scan uses `Order::Step` with the
coordinate values as set columns.

Where the geometries live is not part of the type: `StructureSet` keeps them
in memory, or reads them from a file behind a private storage, so no
signature names a storage. A set in memory lends them by reference, so its
accessors cannot fail. A set over an indexed trajectory file holds none: it
reads geometry `i` as an owned `Geometry`, a read can fail, and
`StructureSet::indexed_file` reaches the file. Both share the topology,
properties, order, columns, and the operations on them. Only a set in memory
lends or edits geometries: `get`, `get_mut`, and `iter` lend none of a file's
set, and its edits fail with `SetRequirement::InMemory`. Every set
reads through the object-safe `StructureSetRead` trait, which is open to hosts.
Everything in Kekule that reads many geometries takes a `&dyn StructureSetRead`.
A read fails with `StructureSetReadError`; a reader's own failure, such as a
trajectory file's `TrajectoryIoError` or a processing step's
`ProcessingStepError`, is the source of its `Reader` variant.
Kekule keeps no geometries a reader read and starts no threads: caching,
read-ahead, and parallel observation belong to the host.

A reader describes geometries and their order and never weights.
`StructureSet::from_reader` loads chosen geometries of any reader, in any
order, as a faithful copy with the reader's order values, column rows, and set properties; a repeated index is
read once and shared. The host changes what geometries mean with `set_order`
and by building weights and clusterings beside the set. See
[structure sets](crates/kekule/src/structure/structure_set.rs),
[readers](crates/kekule/src/structure/structure_set/read.rs), and
[clusterings](crates/kekule/src/clustering/clusters.rs).

## Trajectories and streaming

`kekule::traj` owns file codecs, streaming reader and writer contracts, the
reusable `FrameBuffer`, the `IndexedFile` storage of structure sets, periodic
preprocessing, streaming superposition, and lazy processing (`Processed`). It
owns no second in-memory trajectory type. A trajectory writer takes a
`FrameView`: a borrowed `Geometry` with its topology, time, and step, the one
view of a geometry outside any reader, because a `FrameBuffer` streams frames
that no set holds. `StructureSetRead` is the random access to geometries;
`SeekableTrajectoryReader` reads a codec's frame by index into a reused
`FrameBuffer`.
`read_structure_set` reads a file as a structure set of a time order, and
`write_structure_set` writes a set of a time order or of none. A file opens
one way per access: `open_trajectory` streams its frames, and
`open_indexed_trajectory` verifies and indexes them for random access, from
a cached frame index its options hold, and its reader becomes a structure set
of `IndexedFile` storage.

A trajectory represents one fixed-topology epoch. Changing chemistry or
hierarchy requires a new topology and explicitly constructed geometry for the
next epoch. Frame selection is separate from atom subsetting: requested order,
duplicates, and empty selections are supported without renumbering stored time
or step.

File readers receive the topology and interpret file atom index as its dense
atom index. They validate counts and available metadata; equal counts alone do
not prove atom identity. Structure writers emit dense order, so a coordinate
file written in a structure file's row order addresses the same atoms through
that file's topology.

A trajectory failure is one `TrajectoryIoError`: its kind classifies it, its
accessors give the facts a caller can act on (operation, format, frame, byte
offset, counts, limit, field), and a sentence of text states the rest of what
went wrong. An opened reader's report notes the conventions it applied
as typed `TrajectoryOpenNote`s.

An indexed reader never returns a frame it has not verified. A file that only
grew by appending is the same file with more frames, and refreshing verifies
and indexes only the appended frames; a file whose existing bytes changed is
not the same file. A `TrajectoryFileFingerprint` identifies a file's content.
It is frozen at version 1, its sampling, hash, and encoding included, because
hosts store it. A `TrajectoryFrameIndex` is a cache: opening from one scans
the file instead when the index does not fit, whatever the reason, and its
layout version changes freely. See
[the fingerprint and frame index](docs/trajectory-fingerprint.md). A final frame its writer has not finished is pending, not
corrupt. `append_trajectory` continues a checkpointed run's file so that it
equals a file written straight through.

Streaming buffers bind to one topology layout and publish complete frames
transactionally; a published frame replaces every field. Path writers publish
only a completed nonempty trajectory, and codec writers append whole frames in
order and never rewrite one, so a flushed stream can be read while it grows.
Frame state a codec cannot carry fails unless the caller explicitly allows
omitting it, and the writer reports what it left out. A codec never invents
frame state, except times and steps numbered under an explicit timing policy,
which it reports.

A set over an `IndexedFile` decodes geometry `i` from frame `i` on every read,
from any number of threads at once, and reads whatever bytes the file holds at
the indexed offsets; `refresh` takes appended frames and fails without change
when the indexed bytes changed. A clone shares the set's reader and index and
refreshes independently. The set, its clones, and all their readers read one
file handle: `IndexedFile::release` closes it for all of them once the reads
running finish, and `IndexedFile::reopen` opens the file at a path again for
all of them when it begins with the bytes any of them indexed, keeping the
index. A refresh takes a replaced file under the same check. In between,
reads and refreshes fail as released. Log weights of the set extend over
appended frames by leaving them out (`None`).
`StructureSet::from_reader` reads listed geometries into a set in memory. See
[structure sets read from files](crates/kekule/src/traj/io/indexed_file.rs).

`Processed` reads another `StructureSetRead` and runs `ProcessingSteps` on each
geometry as it is read, in a fixed order. Processing neither removes nor
reorders geometries, so indices are preserved, and log weights of the source
weigh the processed geometries.
Its steps call the same kernels as the in-memory functions and give the same
bits. See [lazy processing](crates/kekule/src/traj/processed.rs).

Loaded and streaming transformations share kernels. Collection operations,
including superposition and periodic preprocessing, change the collection in
place and stage all affected state before publication; clone first to keep the
source. Superposition moves cells with the atoms and rotates velocities and
forces. Periodic work measures from a cell's origin: fractional coordinates,
the cell's center for centering and wrapping, and unwrapping. A periodic box
added for solvation is centered on the solute, and solvation fills the cell
where it stands.
Periodic reconstruction uses asserted bonds and checks ring closure. Imaging
acts on whole molecules, per frame and in any frame order. Unwrapping keeps
temporal state, requires ordered and sufficiently close geometries, and
precedes downsampling. Failed streaming operations change neither the frame
buffer nor temporal state. See
[frame buffers](crates/kekule/src/traj/trajectory/buffer.rs),
[file I/O](crates/kekule/src/traj/io/mod.rs),
[periodic operations](crates/kekule/src/traj/periodic.rs), and
[streaming contracts](crates/kekule/src/traj/trajectory/mod.rs).

## Analysis

Analyses are separate result objects, never new topology state or a generic
reduction framework. Preprocessing such as alignment or imaging is explicit.
Operations that may run on a `parallel::Executor` return the single-threaded
result or error for every executor and thread count.

Kekule keeps only the weighted reductions that belong to a domain: RMSF with
alignment (`kekule::alignment`) and contact and group-contact occupancy with
interactions (`kekule::interactions`). Estimators, reweighting, landscapes,
and per-step records of a run belong to the host. Every observation is a
borrowed structure with an explicit, finite, positive weight, so no structure
is reduced with an implied weight. `StructureSet` methods take optional log
weights: with them they observe each weighted geometry with its probability,
computed by a shifted log-sum-exp, and leave other geometries out, and
without them every geometry with weight one. Streamed frames reach the same
accumulators through their buffer's `StructureView`. Accumulator memory is
bounded by the selected atoms, pairs, or groups, not by observation count.
Failed observations leave accumulators unchanged. Accumulators of the same
selection merge, so a host observes ranges on any threads and merges them in
range order with the same result on every executor. Results keep their atom
and pair associations; observation indices are diagnostic labels. They fail
with `ObservationError`. See [RMSF](crates/kekule/src/alignment/rmsf.rs) and
[contact occupancy](crates/kekule/src/interactions/contacts.rs).

Clustering groups the geometries of a structure set into a `Clustering` and
never changes the set. With log weights, it groups the weighted geometries
and leaves the others in no cluster: radius clustering visits them by
descending weight, the first of equal ones by index, and medoids minimize the
exactly weighted distances. Without weights, it groups every geometry equally, in
index order. Hierarchical clustering cuts a `Dendrogram` of a
`DistanceMatrix`, a separate result. The weighted medoids represent its
clusters; `Dendrogram::clustering`, which has no distances, represents each by
its heaviest member, the first of equal ones. See
[clustering](crates/kekule/src/clustering.rs).

RMSD is one family of free functions over a scope: `rmsd` measures
coordinates as stored, `fitted_rmsd` after fitting the same pairs, and
`aligned_rmsd` over one pairing after fitting another, each with a `_with`
form that takes a `Run`. The scope says what is measured: a `Pair` of views
gives one value, `Geometries` of any `StructureSetRead` against one of its
geometries or an independent view gives one value per listed geometry, and
`clustering::AllPairs` gives a `DistanceMatrix` of every pair of listed
geometries. Every scope reads geometries through `StructureSetRead`, so a set
over a file is measured one geometry at a time. `superpose` fits a structure
set in memory or a `FrameBuffer` in place through one kernel. `fit` and
`fit_pruned` return a fit without moving anything. No other entry point
measures RMSD or superposes.
Geometric correspondence explicitly pairs selected atoms from two exact
snapshots, one to one, without claiming chemical equivalence. Pairing by
hierarchy labels reads one namespace, reports unpaired atoms, and counts
paired residues whose names differ. Pairing by sequence aligns one polymer
chain of each side, pairs atom names within aligned residues, and reports
unpaired atoms with the alignment. A pruned fit leaves out pairs beyond a
cutoff and fits again; it reports the pairs it kept and never changes the
correspondence.
Symmetry-corrected alignment keeps the smallest RMSD over the permutations of
equivalent atoms, found by an exact, bounded automorphism search that never
exchanges molecule instances; exceeding a bound is an error, never a truncated
result. See
[alignment](crates/kekule/src/alignment.rs),
[correspondence](crates/kekule/src/alignment/correspondence.rs),
[sequence pairing](crates/kekule/src/alignment/correspondence/sequence.rs),
[pruned fits](crates/kekule/src/alignment/pruning.rs), and
[symmetry permutations](crates/kekule/src/alignment/symmetry.rs).

Structure validation reads one structure, or the atoms of a selection, and
returns a report of issues against the builder's rules: valences and charges
of its table, ideal bond lengths, clashes, and the angles of perceived atom
shapes. It needs and installs no perception, and its thresholds are a plain
options value. An opt-in hydrogen-bond allowance lets a donor and an
acceptor, read from the structure as represented, come closer before they
clash, as MolProbity's Probe does; by default every pair has the same least
distance. See [validation](crates/kekule/src/structure/validation.rs).

DSSP assignment reads one structure and returns a snapshot result. A `DsspPlan`
prepares what it reads from the topology once and binds that layout, so the
frames of a trajectory reuse it. See [DSSP](crates/kekule/src/dssp/mod.rs).

Non-covalent interactions split by what they depend on. `InteractionFeatures`
classifies one topology's interaction features once per reusable definition
and is reused for every structure sharing that layout; it never changes the
topology. A search reads one structure or two and returns a snapshot of
interactions addressed by dense indices of each side's topology, with criteria
as a plain options value of typed lengths and angles. Hydrogen-bond occupancy is a
weighted, mergeable accumulator with the rules of the weighted reductions. See
[interactions](crates/kekule/src/interactions/mod.rs).

## Parsing, interpretation, and export

The authoritative input pipeline is:

```text
reader -> record/block splitter -> format document (typed syntax + locations)
                                            |
                         options + context -+
                                            v
                         interpretation { canonical owner, report } -> projections
```

The unit of parsing and interpretation is the independent record or block: one
Molfile, one SDF record, one SMILES line, one CIF data block, or one PDB entry.
SDF and SMILES readers split records by line framing alone, so a malformed
record fails alone and these formats stream with memory bounded by one record.
CIF block boundaries are lexical, so malformed framing fails the rest of the
input. XYZ frames stream one at a time with memory bounded by one frame; each
frame's atom count frames it, so the first malformed frame ends the stream.
A file-level document is a convenience collection of parsed records;
interpretation is always per record and never depends on a sibling record.

Each format family has one entry to a structure set:

| Family | Entry |
| --- | --- |
| mmCIF, PDB | `interpret_structure_set` on the parsed document (or an mmCIF block), returning `StructureSetInterpretation` |
| XYZ, with a topology the frames imply | `XyzDocument::interpret_structure_set` |
| SDF | `sdf::structure_set` over interpreted records |
| DCD, TRR, XTC, XYZ, with a caller's topology | `traj::io::read_structure_set` into memory, or `traj::io::open_indexed_trajectory` then `into_structure_set` for a file-backed set |
| Native | `native::read`, then `NativeObject::into_structure_set` |

Four pairs that look alike are intended, because each member does what the
other cannot:
- An in-memory set, from `read_structure_set`, accepts writers and
  superposition, which a file-backed set from `open_indexed_trajectory`
  refuses.
- The two XYZ homes share one frame grammar and one wording of its faults
  (`io::xyz::frame`). `kekule::xyz` infers the topology and gives an
  unordered set; `traj::io::xyz` takes the caller's topology, checks the
  element order, and gives a time-ordered set.
- `into_sourced_structure_set` keeps the source record, which
  `into_structure_set` drops.
- `MemoryTrajectoryWriter` is the sink of the trajectory-writer contract, not
  a file entry.

A format document is the typed syntax of one record or block, with source
locations: what the source states, before chemistry. Reading source text,
including CXSMILES extensions and Molfile property records, belongs to parsing;
interpretation consumes typed syntax and never re-reads text. CIF documents
stay generic data trees.

Interpretation takes a document, explicit options, and optional context —
external resources a format needs but does not carry, such as component
templates. It constructs represented chemistry, hierarchy, classification, and
available geometry once into the richest canonical owner plus a report, and for
macromolecular formats the source's provenance; it
does not run general perception, standardization, or tautomerization.
Macromolecular residues take the protonation their hydrogens, links, metal
coordination, and stated charges support. Residues without hydrogens take
the pH 7 state of their acid groups, and polymer residues that of a true N
terminus. Each case is reported (see [protonation](docs/protonation.md)).
Format convenience functions compose this pipeline without reimplementing it.

mmCIF, PDB, and XYZ interpretation gives identical molecules one definition, so
perception runs once per distinct molecule. Two molecules are identical when
their local atoms, bonds, represented stereo, properties, and the atom labels
the format gives (component and atom name for mmCIF and PDB) are equal.
Hierarchy and classes stay per instance, and editors copy a shared definition
when an edit touches one instance. See
[definition reuse](crates/kekule/src/io/definition_reuse.rs) and
[sharing on append](crates/kekule/src/topology/editor/sharing.rs).

Interpretation never silently discards source content. Unsupported content is
rejected by default; an explicit option downgrades it to typed report entries
naming the record and the kind of content omitted. A deliberately lossy
projection, such as base-only SMILES, says so in its name. Every stage reports
through one diagnostics model: parse, interpretation, and write failures of
every format are one `diagnostics::FormatError` with a structured kind and a
location relative to the original input. Every interpretation report states
its non-fatal findings as one `diagnostics::Issue`: a severity, a message
following the error-message rules, the source location, and the atoms and
residues of the result it concerns. A note records a choice the reader made
that a caller may want to see; a warning says the result may not mean what
the source intended. Reports keep only issues that change what the data
means, and say once what recurs: rows of other alternate locations and other
coordinate models are one issue each, not one per row.

Coordinate-only trajectory formats are the deliberate exception: they carry no
chemistry, so codecs decode frames against a caller-supplied topology. XYZ is
read both ways with one frame reader: `kekule::xyz` interprets its frames
into structures through this pipeline, and `kekule::traj` streams its
coordinates against a topology. Both accept and reject the same text; each
words its errors in its own error type.
`kekule::xyz::write` writes a structure or a structure set, and the
`kekule::traj` codec streams frames in the same text.

`formats::detect_structure_format` names the format of a file or of
pasted text from its extension, else its content; each format family has one
structure-set route: `interpret_structure_set` of the macromolecular
documents, whose options select coordinate models and alternate-location
conformations, `sdf::structure_set`, `XyzDocument::interpret_structure_set`,
and `traj::io::read_structure_set` with the indexed reader's set for
coordinate-only files.

| Format scope | Interpretation and projection |
| --- | --- |
| SMILES record | All connected components, with topology projection |
| Molfile | One structure with topology and molecule projections |
| SDF record | Structure, title, fields, and reports; each record independent |
| CIF data block | One structure, or compatible coordinate models as a structure set |
| PDB entry | One structure, or compatible coordinate models as a structure set |
| Chemical component entry | One structure of one residue at its ideal or model coordinates |
| XYZ file | One frame as a structure, or frames of the same atoms and inferred bonds as a structure set; bond orders and charges read from one frame's coordinates on request |

A standalone Molfile keeps SDF data items after `M  END`, as sources such as
ChEMBL append them, as document metadata like its header; any other text
after `M  END`, a `$$$$` line included, is unsupported content. Records and
their fields belong to SDF.

Sibling SDF records and mmCIF blocks never merge implicitly. Records a caller
assembles into a structure set (`sdf::structure_set`) give it columns: each
data field named by a property key, other than the place fields, is a column
of integers, reals, or booleans when every value reads as one, and of text
otherwise, so a field whose type differs between records never fails the
read; a `<name>.unit` field naming a `PropertyUnit` by its symbol gives a
real column its unit. Writing a set's geometry writes its cells back as those
fields. A
geometry's energy goes by convention in the real column and field
`sdf::ENERGY_FIELD` (`kekule.energy`), its unit in `kekule.energy.unit`;
Kekule reserves no name for it. Singular
projections check cardinality; plural molecule projections keep every connected
component in source order. In a conformation the coordinates are the
configuration: annotations that contradict them yield to them with a warning.
mmCIF keeps label and author hierarchy identities; PDB carries author
identities only. An mmCIF atom site that states no chain reads in a blank
chain, as a PDB record with a blank chain identifier does, and the report
names its line. A residue without alternate locations may name several atoms
alike, as converters that name atoms by element write ligands: each record
is an atom of its own, a template that names a repeated atom does not fit,
and the report names the residue. With alternate locations a repeated name
fails, since it leaves unclear which records alternate. The PDB and mmCIF
writers refuse such a residue, since their bond records name atoms. A PDB atom without an element symbol takes its element from
its residue's template, else from its name by the column convention. A name
that reads as two elements fails, unless it starts with `H`, which makes it a
hydrogen; the report names the atoms either way. Water and ion residue
names of the PDB and of simulation programs are never polymer. Multiple coordinate models do not imply a time order, and the
formats state no weights: every coordinate model becomes a geometry, a host
that reads the models as draws builds log weights beside the set, and occupancy
is never converted into a weight. Interpretation selects whole alternate-location
alternatives and records its choices in the report; occupancy ranks
representatives, not structure probabilities. A residue without a complete
alternative takes the one that lacks the fewest heavy atoms, never atoms of
another, and the report names what it lacks. A ligand, ion or water whose atoms
all carry one label is an alternative as a whole: it is left out and reported
where kept atoms of another label lie at its place, unless the selection keeps
such residues. Its decision states, as typed fields rather than message text,
its component and the residue, component, and label kept at its place, so a
host needs no second reading to locate it. An atom of element `X`, which the
wwPDB gives atoms nobody identified, fails; `UnknownElementPolicy::Omit`
leaves it out and reports it.

Macromolecular formats do not carry complete bonds, and molecule boundaries
follow bonds, so one resolver shared by mmCIF and PDB derives connectivity
from ranked evidence: explicit source bonds, component templates supplied as
context, polymer linkage within bonding distance, and distance inference,
which is on by default and reported: bonds within residues nothing else
covers, and disulfides between cysteine `SG` atoms within bonding distance
that carry no hydrogen and no stated link. Explicit bonds outrank the levels
below them, and close contacts no evidence bonds are counted, never bonded.
A template always applies to a residue whose atoms fit it, and records
within the residue are checked against it: a bond it lacks and an order a
record states that it does not give are kept and reported. Stated orders
outrank hydrogens: a residue takes only a protonation variant that gives
every stated order. When none gives them with the residue's hydrogens, its
charges follow from both, and it is reported. A residue whose atoms fit no template takes the bonds records state when
they bond each of its heavy atoms, and is reported; otherwise it fails to
read. Records that state no order, such as PDB `LINK` records
and `CONECT` records in a bonded group that lists no bond twice, give
single bonds. A residue without a template that takes its bonds from them
is reported; such a bond between residues is not. When
`ConnectivityOptions::perceive_bond_orders` asks, a residue whose bond orders
nothing states has them read from its coordinates (`bond_orders`), with its
charges and hydrogen counts, and is reported again
(`ResidueBondOrdersPerceived`); bonds to other residues and to metals, and
bonds whose order a record gives, keep their order. A standard polymer link
is made unless a record bonds one of its atoms to another residue, and a
missing linking atom is reported when both residues have linking atoms and
no bond joins them. A covalent link to another residue takes the place of as many of an atom's
hydrogens as its order, as a disulfide replaces cysteine's `HG`, so it
charges no atom that has them. Where the template leaves an atom no hydrogen
to give, the residue is what the bond made of it: a carbon opens its double or
triple bond, as a ketone that a serine added to is a hemiketal, and another
atom takes the charge its bonds need, as a boronic acid's boron takes -1. The
report says so.
Metal coordination between residues is not a bond: the
provenance keeps it as connection metadata, which writers state again for the
atoms that carry its partners' identity: chain, residue identifiers and
occurrence among the chain's residues that share them, and atom names, with
the recorded atom ID deciding between equals.
`StructureProvenance::follow_edit` re-keys provenance through an
edit's correspondence, so renamed chains and residues keep it, a renamed
residue renames its monomer of the source's sequence, and a residue the edit
adds with the label sequence number and component of a position the sequence
has unobserved in its chain becomes that position's residue;
`follow_append` re-keys an appended structure's provenance. Coordination
within one residue is a dative bond, so a metal complex that is one component
stays one molecule.
A record that states a bond without its type, such as PDB `CONECT`, states
coordination between a metal and a non-metal of different residues. Within
one residue a source or template flag decides. Without one, explicit
hydrogens do. The bond is covalent when one more bond leaves the non-metal at
an allowed valence, as for a chloride or a phosphonate phosphorus. It is
dative when the non-metal's valence is allowed without it, as for an ammine or
a phosphine. A non-metal in an aromatic ring given as aromatic bonds takes
the reading under which the ring localizes. A carbene carbon satisfies
neither reading, so its bond stays covalent. Such bonds, a non-metal bonded
to several metals, and every such bond of a residue without hydrogens stay
covalent, and the report says so. The dative reading is the metal donor
rule of every reader: a non-metal with inferred hydrogens whose single bonds
to metals leave it at a valence its element does not allow, while fewer
would, donates to them and takes no hydrogens. The PDB writer lists a metal
bond within one residue only when this reading gives its order back.
Hydrogen bonds, salt bridges, and links to symmetry mates are never bonds.
A crystallographic entry's model is its asymmetric unit, so its structure has
no periodic cell, and the provenance holds its `Crystal` instead
(`StructureProvenance::crystal`): the cell and the space group, also when
the space group is P 1 and the structure has the cell too. The operations an
entry lists (`REMARK 290`, `_space_group_symop`, `_symmetry_equiv`) outrank
its space-group name, and their order numbers the copies its records name; a
list that is another group than the named one is used and reported, and a
list that is no group is reported and the name read. An unqualified
rhombohedral name on a hexagonal cell reads as the hexagonal setting and is
reported. A fractionalization the entry states (`SCALEn`,
`_atom_sites.fract_transf_matrix`) places the cell when it orients it or
sets its origin otherwise than the standard one and is of the same lengths
and angles, and is reported either way; the stated lengths and angles are
always the cell's. A crystal that cannot be read, from an unknown name or a
cell the operations do not keep, is left out and reported. So are operators
of non-crystallographic symmetry whose copies the entry leaves out
(`MTRIXn` without the given flag, `_struct_ncs_oper` with code `generate`):
nothing applies them, so the model is then less than the asymmetric unit. A
link whose partners are in different copies is kept in the provenance as a
`SymmetryLink` with both copies and reported with the distance between the
placed partners; when no crystal places the partner it is an unresolved
connection. The native format stores the crystal and these links; the PDB
and mmCIF writers state neither.
Kekule bundles Chemical Component Dictionary templates for standard residues,
the chain caps `ACE` and `NME`, water, common ions, cofactors, and crystallization additives, plus the neutral
histidine tautomers; callers supply more as context: a `ComponentLibrary` held
in memory, or a `ComponentDictionary`, a file of the complete dictionary whose
entries are read when a residue names them (see
[component dictionary files](docs/component-dictionary.md)). A residue takes
the template of the caller's library, else the bundled one, else a force
field's, else the dictionary file's, so a dictionary adds templates and never
replaces one; one that does not fit the residue's atoms and hydrogens does
not apply, and the report says so. An entry that cannot be read fails the interpretation. The file is
never bundled. Kekule also bundles the formal charges of every dictionary component with a charged or unknown atom
charge (`components::DictionaryCharges`). A residue of a component without a
template takes them by atom name and element, where neither the source nor a
bonded hydrogen states a charge, and is reported; a residue with atoms the
entry does not name takes none. A dictionary entry also reads as a
structure of its own: one molecule in one residue named by the component,
at its ideal coordinates, else its model coordinates, with every atom it
lists and stereo from those coordinates. The configurations the entry
states never replace that stereo: the report lists each difference, the
coordinates used, atoms without ideal ones, and charges the entry's own
hydrogens contradict, which follow the hydrogens as in a residue. A
residue whose atoms do not fit its template otherwise takes, when one names
all its heavy atoms, the dictionary template under CHARMM atom names, as for isoleucine's `CD`,
with the dictionary's hydrogens and charges; else the AMBER, else the
CHARMM, template of that name, as AMBER `CYX` names a cysteine in a
disulfide. The report says so. Writers state the bonds a reader cannot
derive by these same rules: reader and writers call one set of functions over
the atoms and bonds a source shows, and no writer repeats a rule. See
[the shared residue-bond rules](crates/kekule/src/io/residue_bonds.rs),
[what readers infer](crates/kekule/src/io/residue_bonds/inference.rs),
[mmCIF and PDB bond resolution](crates/kekule/src/io/macromolecular/connectivity.rs),
and [structure interpretation](crates/kekule/src/io/macromolecular/mod.rs).

Interpretations own format reports, metadata, and source correspondence.
A structure interpretation keeps two records apart. `StructureProvenance` is
what the source states and the canonical owner does not hold: source
identifiers, metal coordination, polymer entities, and assemblies. It is data
of the structure: it follows edits, writers state it again, and native files
store it. `StructureInterpretationReport` is how one reading went: its
issues, the counts of its choices, and the evidence of each bond. It describes that reading only, so it
follows no edit and is never stored.
Borrowed projections reuse canonical owners; consuming projections explicitly
discard richer information. Document-level reports borrow record reports
instead of duplicating them. Format-specific constructors and save methods do
not belong on canonical owners.

Writers live in format namespaces as one `write(source, options)` returning
the text with its `WriteReport` and one `write_to(writer, source, options)`
streaming into the caller's writer without buffering it and returning the
report. Each source type is a struct with private fields
that converts from the inputs the format can represent. Coordinate-bearing
writers emit atoms in dense order. Unsupported representational content fails
explicitly: set or frame state the format cannot carry fails unless the caller
sets `UnrepresentablePolicy::Omit` for that kind of content, each kind with its
own policy, and the writer's `WriteReport` names every omission. The PDB and
mmCIF writers treat represented chemistry the same way: fixed
implicit-hydrogen counts have one policy, and stereo, radicals, atom maps,
isotopes the format cannot name, bonds its connectivity records cannot
state, and atoms the structure leaves unbonded that a reader bonds from
distance, a standard polymer link or a disulfide within bonding distance,
have another, the chemistry policy. Each writer
states what its format carries as one constant, and one shared check builds
both the error and the report entries, in one order: cell, or the origin of
a cell the format carries, which formats state from the coordinate origin and
writers always omit and report; place on an order;
time and step; velocities and forces; occupancies and B factors; properties.
Writers state
what their reader cannot derive and no more, never invent assertions, and
never write a distribution as a field of a record. There is no universal save
trait or implicit trajectory-to-structure export. Writer failures say why no
output was produced: the format cannot encode the content, the source lacks
required perception, a work limit was reached, the source is inconsistent, or
the sink failed. Per-format rules live with the
[format namespaces](crates/kekule/src/lib.rs) and their writers.

## Identity and reconstruction

Molecular queries own predicate graphs, recursive subqueries, output tags, and
local stereo carrier frames; they do not reuse represented molecular graphs.
Matching reads explicit target perception without installing or changing it.
Prepared molecular targets borrow their source; topology matches keep the exact
shared snapshot. See the [SMARTS contract](crates/kekule/src/query/dialect.md).

Molecular equality compares authoritative represented chemistry, excluding
perception, annotations, hierarchy, and classification. Topology layout
equality is separate: it includes definitions, instances, classifications,
hierarchy, semantic IDs, and dense order, but excludes perception and
properties. Layout identity is stricter than equal layout: every publication
mints a new layout identity, and perception and property edits create
snapshots that keep it. Operations that address atoms and bonds by index accept
any snapshot sharing their layout and never substitute an independently equal
topology; operations that read perception bind the exact snapshot.

Export to scientific formats is not exact persistence and must not weaken
the owners' boundaries.

Exact persistence is the `native` format module, the one owner of Kekule's
binary encoding of molecules, topologies, structures, structure sets, and
structure provenance. Like every writer, `native::write` returns its
`WriteReport` with the bytes, and `native::write_to` returns it; it is always
empty, since the format omits nothing. It stores each owner's authoritative state; analysis
results such as weights and clusterings are not native objects. A file is a
header and tagged chunks: an unknown ancillary chunk is skipped, an unknown
critical chunk is refused as written by a newer Kekule, and every chunk's
fields are append-only. An unknown code of an annotation enum, such as a
molecule or residue class, reads as its unknown or default value; an unknown
code of a structural enum, such as a bond order, refuses the file. The
native format document lists which enums are which. Perception sections
are ancillary chunks with their provenance.

Decoding restores owners through a crate-private restore path, never through
editor or builder publication. The decoder checks codes, value ranges, finite
values, and counts as it reads. The restore module then makes a fixed set of
checks of how the parts relate: references, permutations, connectedness,
stereo, and hierarchy, which the in-memory types need so that no later use
can panic. Chemistry policy, such as normalization and publication rules,
belongs to editors and importers; a change that tightens such a rule makes
editors repair molecules restored from older files rather than fail on them.
The restore checks are frozen: removing one is allowed, adding one is a
format break, and a test rejects one case for each, so the files a reader
accepts never shrink. Restoring brings stored stereo into its canonical form;
when that changes an element, stored CIP descriptors are dropped. Stored
perception is checked against the decoded graph; a section that fails is
discarded, never rejecting the file. A decoded
topology keeps every semantic ID but is a new publication with a fresh layout
identity. Its residues that store equal labels share one row of them, as do
its sites. Decoding is bounded before allocation and never trusts the input.

The format has one version, which changes only for a break of the container.
Additions (chunks, trailing fields, property types, codes) need
no new version, and a break of one chunk gets a new tag with its own decoder
for the old one. An older reader assumes the default of a trailing field it
does not know, so a trailing field holds only data whose default it may
safely assume; anything else needs a new critical chunk. A trailing field's
presence never depends on the value of an earlier field: a field that exists
is always written. Property values,
property columns, and units are length-prefixed entries, so an older reader
skips a value or column of a type it does not know.
A Kekule release freezes the newest fixture generation, marked by a
`RELEASED` file in its folder. After the first freeze `NATIVE_FORMAT_OLDEST`
never rises, and frozen fixtures are never regenerated.

An identifier is a position in the stored owner. Decoding and encoding never
change it; an edit does. A molecule edit's correspondence maps old atoms,
bonds, stereo elements, and stereo groups to new ones, and a topology edit's
maps atoms, bonds, residues, and chains only. Interpreting a source again may
give other IDs. The `raw()` and
`InstanceAtomId::to_bits` encodings are frozen, so applications can store
references next to native files. See the
[format specification](docs/native-format.md) and
[topology reconstruction](crates/kekule/src/topology/reconstruct.rs).

## API and maintenance rules

The public API of every crate follows these rules. Code that breaks one is a
defect to fix, not a precedent.

### Publication and module layout

Implementation modules are private. Each public module is an explicit list of
re-exports: no glob re-exports and no public implementation files. Every public
item has exactly one public path; `prelude` is the only module that repeats
items. An item that no public path reaches is `pub(crate)`. Workspace lints
(`unreachable_pub`, `missing_docs`, `missing_debug_implementations`) enforce
this.

A public module's file holds only its docs, `mod` declarations, and re-export
lists. Its implementation, entry-point functions included, lives in private
child or sibling modules named for what they hold. The `module_layers` test
checks every public module file, inline public modules included. Format implementations live
in the private `io` module, one directory per format holding its parser,
document types, interpretation, writer, and entry points; plumbing shared by
several formats stays at the `io` level. CIF syntax (`cif`) and the chemical
component dictionary (`ccd`) are modules of their own, because `structure` and
`sequence` read component templates.

The public modules of `kekule`, by domain:

| Domain | Modules |
| --- | --- |
| Foundations | `units`, `math`, `properties`, `diagnostics`, `parallel` |
| Chemistry | `molecule`, `stereo` (`cip`, `coordinates`, `cleanup`), `perception` (`valence`, `rings`, `aromaticity`, `conjugation`, `resonance`, `hybridization`), `hydrogens`, `descriptors`, `sequence` |
| Queries | `query`, `smarts`, `substructure`, `select` |
| Standard forms | `tautomers`, `standardization` |
| Systems and structures | `topology` (`edit`, `polymer`), `structure` (`measure`, `placement`, `validation`), `build`, `charges`, `bond_orders`, `crystal`, `assembly`, `provenance` |
| Analysis | `alignment`, `clustering`, `dssp`, `interactions` |
| Formats | `formats`, `smiles`, `molfile`, `sdf`, `mmcif`, `pdb`, `xyz`, `components`, `native` |
| Trajectories | `traj` (`io` with `xyz`, `dcd`, `trr`, `xtc`; `periodic`) |

The top-level modules, private ones included, form layers, and a module uses
only layers below its own. From the bottom:

1. Foundations: `units`, `math`, `properties`, `parallel`, and the private
   `failure` (payloads and wording that errors of every area share), `draft`,
   `crc32`, `fixed_u32_id` and `named_enum`.
2. `molecule`, then what is derived from one molecule: `algorithms`, `query`,
   `perception`, `hydrogens`, `descriptors`; then `topology`.
3. `diagnostics`, `substructure`, `smarts`, `cif`, `ccd`.
4. `sequence` and `structure`, then what analyzes them: `stereo` and
   `bond_orders` (which infer from coordinates), `alignment`, `clustering`,
   `charges`, `crystal`, `assembly`, `dssp`, `interactions`, `select`; and
   `build`, whose fragment library is a table that reads no format; then
   `provenance`, which holds a structure's crystal and assemblies.
5. `io`, and above it the format modules and `formats`, `traj` and
   `prelude`, and
   `tautomers` and `standardization`, which compare molecules by their canonical
   SMILES.

The `module_layers` test holds the exact list and names the file and line of a
reference that points up or sideways. When it fails, move the item to the
module that owns it; do not add a re-export or raise a module. An inherent
method may be implemented in a higher module than its type: `molecule` defines
`MoleculeEditor`, and `algorithms` implements its `finish`, which checks stereo
by perceiving it. The test reads paths, not method calls, so code below such a
method must not call it.

A public path can lie above the implementation: `molecule` implements the
represented stereo that `stereo` publishes.

`diagnostics` names no format's own terms. A failure that only one format
has, such as an mmCIF writer's `mmcif::MmcifWriteErrorKind` or a native
reader's `native::NativeReadErrorKind`, lives with its format and reaches
callers as the typed `FormatError::format_detail`, so a format adds its
details without changing `diagnostics`.

A type lives in the module of the domain that owns it: perception state with
its perception step, represented stereo in `stereo`, derived per-molecule
results in `descriptors`, the reader options and reports that mmCIF and PDB
share in `formats`, and the shared failure vocabulary in `diagnostics`. Format
modules stay at the crate root, except the trajectory codecs, which live in
`traj::io` beside the streaming contracts they implement. `structure` depends
on neither `traj` nor `alignment`: codec frame state stays in `traj`, and a
reader's own failure reaches `structure` only as an error source. The foundational
crate has no optional features.

### Names, conversions, and identifiers

- **Names.** Every public type name is unique across the crate, so no import
  needs renaming. A type takes its owner's prefix (`GeometryProperties`,
  `StructureSetError`, `FrameView`) when its plain name would be ambiguous.
- **Conversions.** `as_*` for cheap borrowed views, `to_*` for owned conversion
  keeping the source, `into_*` for consuming conversion, which should transfer
  compatible storage.
- **Mutation verbs.** `perceive` changes its receiver in place; `perceived`
  returns a new value and leaves the receiver unchanged.
- **Ownership.** Constructors that take ownership of chemistry accept values
  (`Molecule`, `Structure`), and callers clone explicitly.
- **Getters.** No `get_` prefix, except `get_ref` and `get_mut` where they mean
  what they do in the standard library. Counts are `*_count()`; `len()`
  belongs only to collection types.
- **Properties.** Use full `properties` names.
- **Units.** No public name carries a unit (`_angstrom`, `_degrees`), except
  the constructors and readers of the typed scalars (`Length::from_angstrom`).
- **Identifiers.** Semantic IDs and dense indices are distinct types; dense atom
  and bond indices are `TopologyAtomIndex` and `TopologyBondIndex`. A method
  taking a dense index is named `*_at` when a twin takes the semantic ID
  (`atom` and `atom_at`). Frame indices are `usize`; `u64` is used only for
  byte offsets. Identifiers display in one style.

- **Enum names.** A data-less enum whose values applications show or store
  gets its texts from `named_enum!`: `ALL`, a `name()` that `Display` writes,
  and a `FromStr` that reads exactly the name and fails with
  `diagnostics::UnknownName`. Released names do not change. They are the
  field's own notation (`seqCis`, `sp2`, `XTC`), the selection language's word
  where it has one, or else lowercase words. Enums only a program chooses,
  such as policies, have none.

### Entry points

Every operation has exactly one home.

- **Lifecycle operations** of an owner are its methods: perception and
  hydrogen transforms on `Molecule`, drafts on owners, interpretation on
  format documents, projections on interpretations.
- **Expert algorithms** are free functions in their domain module.
- **Formats** provide parsing and writing as free functions of the format
  module.
- **Options** are always an explicit parameter, and `Default` reproduces the
  documented default behaviour. There are no `*_with_options` twins.
- **Long operations** have a plain form, which runs on the calling thread
  without cancellation or progress, and exactly one `*_with` form that adds a
  final `run: parallel::Run` carrying an optional executor, cancellation, and
  progress callback. Options hold no thread counts or executors, and there are
  no `_cancellable`, `_with_observer`, or `_parallel` names. Interpretation,
  which has many entry points taking options by value, is the one exception:
  its options carry the cancellation.
- **Shortcuts.** The only one-call shortcuts that compose several steps are
  `smiles::to_molecules`, `smiles::to_topology`, and `Molecule::perceive`.
- **Reusable work** is prepared explicitly: substructure search, for example,
  runs only on prepared targets.
- **Shared computations.** A computation Kekule performs that hosts also
  need (geometry kernels, residue vocabularies, radius cascades) is public,
  and Kekule uses the public copy itself. The point kernels of `math`
  (angles, dihedrals, centroids, principal axes, plane fits, symmetric
  eigen-decomposition) are the one copy; a module keeps its own arithmetic
  only where it reproduces a reference program's precision, as DSSP's
  single-precision geometry does. `Element::display_radius` is the one
  radius cascade (Bondi–Mantina, then Bondi, then Alvarez) that structure
  validation measures clashes with, and `AtomView::is_polar_hydrogen` the
  one polar-hydrogen rule (a hydrogen bonded to N, O, or S) that the
  selection language's `polar_hydrogen` applies.
- **Reads** live once on their owner and are reached through `Deref` or a
  view, never through forwarding wrappers. Storage types are never a `Deref`
  target: `Molecule` and `MoleculeEditor` share one set of graph reads,
  implemented once, as their own methods.
- **Mutation** stays on editors, `*_mut` guards, and semantic owner APIs. A
  guard over a value that must stay bound to its topology, such as a set's
  geometry, has no `DerefMut`; whole values are replaced through the owner.
- **Avoid** redundant owner wrappers, compatibility aliases, and generic
  target or remapping abstractions.

### Options, results, and enums

- **Options structs** have private fields, `Default`, `#[must_use]` chainable
  `with_*` setters that validate their argument, and getters. The getters of
  `Default::default()` report the defaults, and their documentation states
  them; no constant repeats a default. Named presets are constructors such as
  `SmilesWriteOptions::canonical()`.
- **Results and reports** have private fields with accessors, have no
  `Default`, and return collections as slices or `ExactSizeIterator`s.
- **Public enums** are `#[non_exhaustive]` unless their documentation
  declares them closed, which is reserved for variant sets fixed by
  definition: orientations, sides, byte order.

### Lookups, errors, and panics

**Lookups.**
- Identity lookups return `Option`.
- Searches by name or label return `Result`, with typed not-found and
  ambiguous cases.
- A lookup that can also fail returns `Result<Option<_>>`, whose `None` means
  only that the value is absent, and its documentation says what absence
  means. A lookup that cannot fail does not return `Result`.

**Errors.**
- Each functional area has one error type. Its variants or kind classify
  what a caller can act on, and payloads type the facts a caller reads, such
  as indexes, counts, and limits. What only explains a malformed input to a
  person, such as which field of a corrupt record is wrong, is the text of
  its message: no type names a fact that no caller matches on. A cause is
  never stringified; it stays the typed source.
- `source()` returns the underlying cause, and `Display` does not repeat it.
  A wrapper keeps its cause as a typed value, never as text. A variant that
  adds nothing to its cause is transparent: it displays the cause and returns
  the cause's own source.
- A fact that several areas report has one payload in `diagnostics`, with one
  message: `IndexOutOfRange` (`Geometry 7 does not exist. There are 5
  geometries.`), `LengthMismatch` (`There are 4 weights instead of 5.`),
  `TopologyMismatch`, `CapacityExceeded`, and `UnknownHydrogenCount`. A
  `Countable` names what is counted. An area error holds the payload in a
  tuple variant and displays it unchanged. Writers name what they cannot
  write with the shared `GeometryField`, `AtomField`, and `CellReason`.
- An error is at most 120 bytes, the `large-error-threshold` that
  `clippy.toml` sets; a variant whose payload would pass it boxes the
  payload.
- "Issue" names only a non-fatal entry of a report. The entries of a failure
  that lists several problems are violations or failures, and a writer's
  fatal problems are its `*WriteErrorKind`.
- `diagnostics::ErrorChain` writes an error and its source chain as
  consecutive sentences: `Cannot build the solvated structure. Atom 12 overlaps
  atom 3.`
- Every format's parse, interpretation, and write failures, SMARTS included,
  are one `diagnostics::FormatError`. It carries the stage, a
  `DiagnosticKind`, the format, the source location, and the record; a
  shared `FormatErrorDetail` where formats share the failure, and the
  format's own detail type, such as a writer's `*WriteErrorKind`, where
  only that format has it.
- Resource exhaustion is reported everywhere as
  `diagnostics::LimitExceeded`, naming the resource, the limit, and the
  observed value. The error of the operation names it in its own sentence:
  `Ring perception exceeded its work limit: 69,400,898 steps of 69,248,000.`
  An options value reports its default limits; a built-in bound that no
  option sets is not exported.
- Cancellation is cooperative. A long-running operation accepts an optional
  `diagnostics::Cancellation` through the `parallel::Run` of its `*_with`
  form, or through interpretation options. It polls the cancellation between
  stages and inside long loops, and fails with `diagnostics::Cancelled`, or
  `DiagnosticKind::Cancelled` in a `FormatError`. The error keeps `Cancelled`
  as its source: `Resonance perception stopped. The operation was
  cancelled.` It never returns a partial result. Without a cancellation, it
  does not poll.
- A recoverable draft (`try_build`, `try_finish`) fails with
  `DraftError<D, E>`, which returns the draft with the error. It is the only
  generic error wrapper.

**Error messages.** Applications show `Display` texts to their users. A
message is one or two short plain sentences. It states the fact first, then
the one action if there is an obvious one: `Atom 7 has no coordinates. Add
them before measuring.` It names its objects with their numbers and units,
quotes text taken from the input, and names no Rust API. A wrapper's sentence
says what failed at its level, `Cannot build the solvated structure.`, so that
its cause reads as the next sentence, and a `FormatError`'s first sentence
names the stage, the format, and the place: `Cannot parse the PDB input at
line 12.` Identifiers display as lowercase noun phrases, such as `atom 3`.

**Panics.** Public functions do not panic on any input their types allow.
Internal invariants may use `expect`, and the message names the invariant;
code outside tests never calls `unwrap`, which `clippy::unwrap_used` checks
in every library crate.
The one exception is a `const fn` constructor from static text, such as
`kekule_potentials::ComponentKey::from_static`: it exists for constants and
statics, where its panic on invalid text is a compile error, and a fallible
twin takes text known only at run time.

### Units, topology handles, and traits

**Units.** Every public value with a physical dimension, input or output, is a
typed scalar, a raw value or array in a documented fixed unit, or a real
property value with its `PropertyUnit` (see Properties and units). Gradients
are raw: `kekule_potentials::Workspace::begin` and `begin_split` lend a
potential its gradient buffer as a bare slice in kJ/(mol nm), so repeated
evaluations write in place, and callers read the result back as the same
slice.

**Topology handles.**
- Owners and views expose `topology() -> &Topology` and
  `shared_topology() -> Arc<Topology>`.
- Arguments take `&Topology` when only layout identity is checked, and
  `impl Into<Arc<Topology>>` when the topology is stored.
- Layout compatibility uses `shares_layout` or `same_layout`, never pointer
  identity.

**Traits.** Traits that are not extension points are sealed. An extension
trait documents the contract its implementors must keep.

### Stability

From 1.0, a public module is stable unless it is listed here: it changes
only in a major release. That covers the owners of molecules, topologies,
structures, properties and units, the chemistry and queries over them, the
formats (`traj::io` included), `select`, and `native`, whose written files
every later version reads. These may change in a minor release:

- the analyses: `alignment`, `clustering`, `dssp`, and `interactions`;
- `structure::placement`;
- the entries of `build::fragments`, though not the types that hold them;
- the heuristics of `build`, whose placements and choices may improve.

Every change is a CHANGELOG entry, marked **Breaking:** when it breaks
callers. Before 1.0, the crate documentation says only that any minor
release may break the API; at 1.0 it lists the second tier beside its module
table.

### Maintenance

When adding state, choose its owner from the ownership map. Substantial derived
results deserve their own concrete types. Format metadata stays with the format
unless deliberate promotion defines its canonical meaning and validity scope.
API inventories, algorithms, and per-format policies live in Rustdoc beside the
implementation, stated once; this document links to them rather than restating
them.

### Tests

A module's unit tests live in its `tests.rs` beside it (`<module>/tests.rs`),
declared once as `#[cfg(test)] mod tests;`. A large one splits by topic into
files under `<module>/tests/`. There are no inline test modules and no
`*_tests.rs` files. Unit-test fixtures that several modules share live in
`crate::test_fixtures`, which tests import by name, never by glob.

The integration tests of `kekule` build one binary per public domain of the
table above: `tests/<domain>/main.rs` (`foundations`, `chemistry`, `queries`,
`systems`, `analysis`, `formats`, `traj`) with one file per topic, sharing
`tests/support/`. Two binaries stand apart: `invariants`, which checks
cross-domain invariants over the external corpus and the module layers, and
`reading_threads`, whose counting global allocator must not see other tests'
allocations. A test that needs only the public API is an integration test; a
unit test is for behaviour that needs crate internals. A topic can therefore
have tests in both trees.

### Companion packages

The unpublished `kekule-bench` workspace package (`benchmarks/observer`)
reports what Kekule's public APIs compute, keyed by source positions, for
comparison with pinned reference toolkits. Datasets, reference adapters,
comparison, and the list of known differences stay outside the runtime crates;
reference toolkits are never runtime dependencies. See the
[benchmark README](benchmarks/README.md).

`kekule-nagl` owns native OpenFF NAGL charge models: loaded bundles and their
lookup and inference. Model bundles own feature ordering, network
configuration, and lookup data. `NaglModel` charges one explicit-hydrogen
molecule at a time on a private copy from `perception::prepare`, never
mutating the input, and is a `kekule::charges::ChargeModel` that charges each
definition of a topology once. Its models share the name `openff.nagl`, so
their origins carry the model's file name without `.pt` as the model ID; the
checkpoint's SHA-256 stays in the `NaglOrigin` detail. Its preparation policy
separates a nitrogen's charges twice, as RDKit does, and refuses radicals. The
converted Ash model ships as data in the separate `kekule-openff-ash` crate,
behind the default `ash` feature, so it works without external files while
this crate stays within the crates.io size limit. Every failure is one typed
error with a stable kind and every atom it concerns. The crate is pure Rust;
of Kekule's crates it depends only on `kekule` and, for the `ash` feature, the
Ash crate.

`kekule-potentials` owns the evaluation contract and geometry optimization;
the foundational crate owns no potential, and this crate owns no force field.
A prepared `Potential` binds one topology layout, does not change during
evaluation, and accepts any `StructureView` sharing that layout; an
independently equal topology is incompatible. Energies and gradients are
separate result objects in fixed units, not geometry properties. The
contract is open to potentials in other crates: energy components and
singular terms are named by validated, namespaced `ComponentKey`s and
`TermKey`s beside a fixed set of well-known ones, a potential declares its
component keys for its whole life, and `Sum` composes potentials of one
layout, keying each undecomposed part by its label. A custom key is a
`kekule::properties::NamespacedName`, the name a charge model has too. A
potential implements one computation into a `Workspace`, and every entry
point checks the structure's layout and cell before calling it, so no
potential repeats those checks; one that can skip gradients also implements an
energy-only computation. Buffers
and coordinate-dependent caches that repeated evaluations reuse live in a
caller-owned `Workspace`, never in the potential, and never change a result.
Nor does the `Run` that the computation takes: the potential may spread
its work over the run's executor, and the minimizer passes its own run's
executor and cancellation to every evaluation.
Unsupported geometry state, such as a periodic cell, is rejected rather than
ignored. Gradients are exact and never capped. Minimization reads a borrowed
view and returns new positions without changing chemistry, topology, cell, or
properties; fixed atoms keep their input coordinates bit for bit, and position
restraints add to the minimized energy without becoming part of a potential.
One `MinimizeOptions` holds every setting, the scope of moving atoms included.
The crate depends only on `kekule`. See the
[potential contract](crates/kekule-potentials/src/lib.rs),
[keys](crates/kekule-potentials/src/key.rs),
[sums](crates/kekule-potentials/src/sum.rs), and
[workspaces](crates/kekule-potentials/src/workspace.rs).

`kekule-mm` owns classical molecular-mechanics systems, their evaluation, and
the force fields that lower to them: OpenFF in `kekule_mm::openff` and UFF in
`kekule_mm::uff`. An `MmSystem` is a validated, immutable description of one
topology snapshot's terms, nonbonded parameters, exclusions and scaled pairs,
constraints, and masses, in fixed units and dense atom indices, keeping
the caller's `Arc<Topology>`; it knows no force-field rules and holds no rule
provenance. Force fields lower to it, preserving the order of every term list
so that provenance stays readable by index in their own results, and
exporters read it. `MmPotential` prepares a system once and evaluates it
through the `kekule-potentials` contract with private kernels; it reports
electrostatics only for a system with charges, and ignores constraints and
masses. Cutoffs and the dielectric are part of the Hamiltonian, so the
`MmSystem` holds them and defaults to none. How pairs are found and on how
many threads is not: neighbor lists live in the caller's `Workspace`, the
executor in its `Run`, and energies and gradients have the same bits as the
plain sum over pairs in order, whatever list, skin or executor serves them. A
system built without charges opts into vacuum Coulomb
electrostatics only through `MmSystem::with_electrostatics`, which keeps its
exclusions and scaled pairs; no force-field lowering adds charges a force
field does not define. The crate is pure Rust and depends on `kekule` and
`kekule-potentials`; charge-model crates are test and example dependencies
only. See the [system and its evaluation](crates/kekule-mm/src/lib.rs).

Both force fields type a private copy of each molecule definition from
`perception::prepare` and expand per-definition results to instance-qualified
atoms with `Topology::expand_definition_values`, without mutating the
topology or adding hydrogens. Their results keep the caller's
`Arc<Topology>`, carry fixed units, and keep complete force-field state
rather than molecule properties. Each failure is one typed error naming the
failing molecule definition and every atom it concerns.

`kekule_mm::openff` owns compiled SMIRNOFF rules and typed
`ParameterizedTopology` results. Its preparation policy is NAGL's, so a NAGL
model charges the copy that was typed. Charges come from complete library
charges, then any `kekule::charges::ChargeModel` for each remaining
definition; a caller may instead supply checked `PartialCharges` for the
whole topology, or use library charges only. When the force field names a
NAGL model and the charges come from `openff.nagl`, the origin's model ID must
match it; other models are the caller's choice. Each atom's charge keeps its
origin, and the result's charges convert to checked
`kekule::charges::PartialCharges`. Labels list what no rule matches beside
what one does; parameterization fails on it unless the caller asks for a
partial result, which returns the same list and never invents a parameter.
Checkpoint conversion and the provenance of shipped data live in
`tools/openff`. Every failure, lowering to an `MmSystem` included, is one
`OpenffError` with a stable kind. See the
[OpenFF contract](crates/kekule-mm/OPENFF.md).

`kekule_mm::uff` owns UFF atom typing and typed `UffParameters` results; its
preparation separates a nitrogen's charges once. Coordinates are read only to
choose the opposite neighbors of a center. Typing and parameters follow one
pinned RDKit release rule for rule, and the module documents each departure.
It departs only where the UFF paper or the center's coordination contradicts
RDKit, not to improve on UFF elsewhere. Every atom must be typed. An atom
whose label the table lacks takes a row of its element, and the result lists
the bonded ones as approximated; only an element without a row fails.
Hybridization comes from the core's `perception::hybridization`; the module
owns only the UFF-specific rules.

`kekule-solvation` owns implicit-solvent models: the ALPB implicit-water
model and its parameter sets, and OBC2 GBSA.
`AlpbPotential` prepares the model for checked
`kekule::charges::PartialCharges` and evaluates it through the
`kekule-potentials` contract, with one component per term; it adds to a vacuum
force field in a `Sum` and is not part of `kekule-mm`. It types a private
copy of each molecule definition from `perception::prepare`, as UFF does,
without mutating the topology or adding hydrogens. A parameter set names the one charge
model it was fitted for, and preparing a potential rejects charges of another
unless the caller asks. The check compares that name with the `ChargeOrigin`'s
model ID, or with its model name when it has none; it compares names, not
weights or digests, and reads no provider's detail. A set for a new charge
model is a data file, not new code: the crate ships sets for Ash NAGL
and EEQ-graph charges and reads others. Fitting happens in the `alpb-ff` repository. The
crate depends on `kekule` and `kekule-potentials`, and on charge-model crates
only for tests. Its CC BY-SA parameter data stays in this crate. Reading a
parameter set and preparing either potential fail with one `SolvationError`,
whose `kind()` carries the typed payload and whose source is the cause. See
the [model](crates/kekule-solvation/MODEL.md).

`GbsaPotential` in the same crate is OBC2 GBSA with published constants, for
the elements and charge models that no ALPB set covers. It is approximate and
nothing in it is fitted, so it accepts the charges of any model and takes no
parameter file. An element without a radius in the model's own set gets a
tabulated van der Waals radius, and the potential lists such atoms.
