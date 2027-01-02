# Specification

This document defines kekule's architecture: the crates, the owners of state,
the invariants between them, and the rules every public API follows. How an
operation works (its options, algorithms, limits and per-format details)
belongs in Rustdoc beside the code and is stated there once.
`cargo doc --workspace --all-features --no-deps --locked` builds it, and the
[capability index](docs/capabilities.md) lists what is supported.

Change this document in the same change that alters a crate boundary, an
owner, the vocabulary, or a rule below.

## Principles

- **One concept, one type.** No owned/borrowed twins of one concept, no
  editor that mirrors another editor, no second container for the same data.
- **Derived state is derived.** What follows from the represented chemistry
  (connected components, perception, classification, unique molecules) is
  computed from it, never kept as a second truth. A topology may memoize
  values for its layout that no edit can make stale, such as its components;
  perception is a value beside the topology, never inside it.
- **Prefer deleting to generalizing.** No storage generics, remapping
  frameworks, reduction frameworks, or extension traits without two real
  implementations. A feature nobody uses is removed, not kept configurable.
- **Explicit over implicit.** Options are parameters, lossy steps say so,
  unsupported content fails unless the caller allows omitting it.
- **No stability machinery before 1.0.** Plain data is public data; the 1.0
  release decides what becomes `#[non_exhaustive]` or private.
- **Short documentation.** Reports keep only findings that change what the
  data means. Rustdoc says what a function does in a few sentences.

## Crates

| Crate | Owns | Depends on |
| --- | --- | --- |
| `kekule-core` | Units, math, diagnostics, elements, atoms and bonds, `Topology` and its editor, molecules, hierarchy and polymer vocabulary, represented stereo, properties, selections, geometries, structures, structure sets and multi-topology sets, crystal symmetry | — |
| `kekule-chem` | Perception (valence, rings, aromaticity, conjugation, resonance, CIP), kekulization and normalization of source chemistry, stereo perception and stereo from coordinates, bond orders from coordinates, hydrogens, canonical labels, SMILES, SMARTS and substructure search, tautomers, standardization, descriptors and mass-weighted geometry, preparation, charges (`ChargeModel`, Gasteiger, EEQ) | `kekule-core` |
| `kekule-io` | File formats: Molfile and SDF, XYZ, CIF and mmCIF, PDB, chemical component dictionary files, templates and residue naming, the macromolecular bond resolver, structure provenance and assembly definitions; format detection, which names every format, the native one by its magic | `kekule-core`, `kekule-chem` |
| `kekule-analysis` | Work on coordinates: building (placement, hydrogens, solvent and ion boxes, assemblies), alignment and RMSD, sequence alignment, clustering, DSSP, interactions, structure validation, the selection language | `kekule-core`, `kekule-chem`, `kekule-io` |
| `kekule-native` | The native format, and reading or writing a structure file by its name | `kekule-core`, `kekule-chem`, `kekule-io` |
| `kekule` | Re-exports the crates above under one path per module, and `prelude` | the crates above |
| `kekule-traj` | Trajectory codecs (DCD, TRR, XTC, XYZ), streaming readers and writers, indexed trajectories | `kekule-core`, `kekule-chem`, `kekule-io` |
| `kekule-potentials` | The potential contract and geometry optimization | `kekule-core` |
| `kekule-mm` | Molecular-mechanics systems and the force fields that lower to them (OpenFF, UFF) | `kekule-core`, `kekule-chem`, `kekule-potentials` |
| `kekule-solvation` | Implicit-solvent potentials (ALPB, GBSA) | `kekule-core`, `kekule-chem`, `kekule-potentials` |
| `kekule-nagl` | OpenFF NAGL charge models | `kekule-core`, `kekule-chem` |
| `kekule-openff-ash` | The converted Ash NAGL model as data | — |

Dependencies point one way. A crate uses only the public API of the crates
below it: an item a higher crate needs is a public, checked operation of the
lower one, and an operation that needs a higher crate moves up (alignment is a
function of `kekule-analysis`, not a method of `StructureSet`). Plumbing that
only the workspace's own crates share, such as error constructors, cancellation
and parallel helpers, reader steps, editor internals, and the fields native
persistence reads, is public but `#[doc(hidden)]`, outside the API, and may
change in any release; it is never a second path to a documented item. Methods
that only the tests of other workspace crates call, such as the unchecked edits
that inject malformed state, are not public in a normal build: they are public,
and hidden, only with their crate's `test-support` feature, which only those
crates' dev-dependencies enable. Hidden plumbing only shrinks: an invariant
test holds each crate's count of `#[doc(hidden)]` items in a normal build at a
checked-in number, a change that hides fewer lowers it, and no change raises
it. Readers build topologies with the public editor and call the public kernels
of `kekule-chem`. SMILES and SMARTS live in `kekule-chem` because canonical
labels, tautomers, and standardization use them. Trajectories are a separate
crate because their codecs need only a geometry and a frame grammar;
multi-frame XYZ streams there, with the frame grammar of `kekule_io::xyz`,
which itself reads one frame as a structure. Potentials are a contract crate so
that molecular mechanics, implicit solvent, and later quantum or
machine-learned potentials stay separate crates of their own.

Optional features are `parallel` in `kekule-core` and the crates above it,
which runs independent work on `rayon`, and `kekule-nagl`'s `ash`, which bundles
the Ash model. Reference toolkits (RDKit, gemmi, Biotite, DSSP) are benchmark
references only, never runtime dependencies.

## Vocabulary

A **topology** is the represented chemistry of a system: atoms, bonds,
represented stereo, and an optional residue and chain hierarchy. A SMILES
string, a ligand, a salt, and a solvated protein are each one topology.

A **molecule** is one connected component of a topology's bond graph. It is
derived, never stored: `Topology::molecules()` computes the components on
demand. Molecules are what charge models, force fields, and machine-learning
models work on.

A **unique molecule** is a class of molecules with equal represented
chemistry. A thousand waters are a thousand molecules and one unique molecule.

A **geometry** is one arrangement of a topology's atoms: positions, an
optional periodic cell, and optional per-atom state.

A **structure** is a topology and one geometry of it. A **structure set** is a
topology and many geometries of it. A **multi-topology set** is many geometries
of the same atoms under several topologies, such as the path of a reaction.

A **frame** is a geometry as a trajectory file stores it. Its time and step
are fields of the geometry.

`Model` names perception models (`AromaticityModel`), physical and
machine-learning models (`ChargeModel`, NAGL models), and the `MODEL` records of
PDB and mmCIF, which this document calls coordinate models. It never names a
structure.

## Owners

| Owner | Holds | Does not hold |
| --- | --- | --- |
| `Topology` | Atoms, bonds, represented stereo, hierarchy, topology properties, a layout token | Coordinates, perception |
| `Molecule<'a>` | A borrowed view: a topology and the atoms and bonds of one component | Anything of its own |
| `Geometry` | Positions, optional cell, occupancies, B factors, velocities, forces, time and step, geometry properties | A topology |
| `Structure` | One shared `Arc<Topology>` and one `Geometry` of it | A second chemical model |
| `StructureSet` | One shared `Arc<Topology>`, geometries in a stable order, set properties | Orders, weights, clusterings, file storage |
| `MultiTopologySet` | Several `Arc<Topology>`s of the same atoms, geometries in a stable order, the topology index of each, set properties | As `StructureSet`, and how the topologies were found |

Everything else (perception, partial charges, analysis results,
reports, provenance, force-field parameters) is a value that refers to one of
these owners.

## Topology

### Atoms, bonds, and indices

A topology stores atoms and bonds in flat columns. An atom's identity is its
position: `AtomIndex`, `BondIndex`, `ResidueIndex`, and `ChainIndex` are dense
`u32` indices into those columns, and there is no second identifier space.
Atom order is the order of construction: format readers keep the source's
atom-row order, so coordinate-file index `i` is atom `i`. An edit keeps
surviving atoms in order and appends added atoms, and returns an `EditMap`
from the old indices of atoms, bonds, residues, and chains to the new ones
(`None` for removed ones). Native files keep every index exactly.

An atom carries element, isotope, formal charge, radical electrons, its
implicit-hydrogen declaration, and atom map number. A bond joins two distinct
atoms with a localized order (`Zero`, `Single`, `Double`, `Triple`,
`Quadruple`, `Dative`); at most one bond joins two atoms. Aromaticity is
perceived, never a bond order. Source aromatic and stereo syntax is normalized
when a format is read.

A topology may be empty or disconnected. Connectivity is a query:
`molecules()`, `molecule_of(atom)`, `is_connected()`.

### Molecules

`Molecule<'a>` borrows a topology and one component: its atoms in topology
order, its bonds, and the topology's reads restricted to them. Its reads take
topology indices; `local_index(atom)` gives the dense `0..n` order that models
consume. It is connected by construction, so code that needs one connected
graph (charge models, conformer embedding, internal coordinates) takes a
`Molecule`. Molecules are ordered by their first atom. `Molecule::to_topology`
copies one out as a topology of its own, with the `EditMap` of the copy.

`Topology::unique_molecules()` groups equal molecules and maps each one's
atoms onto its class's representative, the class's first molecule. Two
molecules are equal when their atoms, in molecule order, have equal element,
isotope, charge, radicals, hydrogen declaration, and atom map, and their bonds
and stereo are equal; no perception is involved. It is the one place that
decides molecular equality for reuse: perception, charges, force fields, and
the mmCIF entity writer do work once per unique molecule through it and copy
the result to every member.

### Hydrogens

Explicit hydrogens are atoms. Implicit hydrogens are a per-atom declaration:
either a fixed count, known without perception and never overwritten by it, or
inferred by the valence model as part of a perception. Edits keep fixed counts
consistent with valence: a source atom whose bond valence the edit lowers gains
hydrogens and one whose bond valence it raises gives them up, and `finish`
fails while an atom owes a hydrogen it does not have. An atom fills up to the
smallest valence its element and charge allow at or above what remains,
counting the hydrogens it held before it gained any; a later change of its
charge, element, or radical settles the hydrogens it gained again. So neither
the order nor the batching of an editor's edits decides the count. This applies
to atoms of the source topology and to atoms a subset cuts bonds from; atoms
the edit adds keep the counts they were declared with, except where a ring
fused onto them bonds them, which settles them as it settles source atoms.
Adding and removing explicit hydrogens preserves composition and stereo.

### Represented stereo

Represented stereo is configurational: tetrahedral centers, double bonds,
cumulenes, and atropisomeric axes, each specified or unknown, optionally in an
enhanced stereo group. One validator checks every stereo element against its
focus and carriers. `finish` compares the result with the source: a source
element the result can no longer carry is pruned and reported, one whose
carrier only moved follows it, and an invalid element set in the editor fails
`finish`. Whether a carried element is still stereogenic is chemistry, which
`finish` does not decide:
`kekule_chem::stereo::cleanup::prune_ineligible_stereo` removes and reports
the source elements chemistry edits left without a stereo focus, and a caller
that changed chemistry runs it before `finish`. Canonical SMILES and canonical
tautomers read stereo without what
`kekule_chem::stereo::cleanup::cleanup_stereo` removes, so they do not depend
on whether a caller cleaned up; CIP labels each stated configuration on its
own, so cleanup leaves the descriptors of the elements it keeps unchanged. Groups may span molecules; a
`Molecule` and its copy restrict a group to their own members. CIP descriptors
are perceived, transactional, and report what cannot be ranked rather than
treating it as a tie. The [stereo support](docs/stereo-support.md) document
lists what each format reads and writes.

### Hierarchy

The hierarchy is part of the topology: chains hold residues, residues hold
atoms. Every atom belongs to at most one residue and every residue to exactly
one chain, and residues and chains are never empty: an edit that empties one
removes it. Atom names are two atom columns, the label and the author name.
Residues and chains carry their source labels: name, sequence number, insertion
code, and the mmCIF label and author identifiers in their own namespaces.
Residues need not be contiguous in atom order. A residue may span molecules and
a molecule may span residues; hierarchy never implies bonds.

Polymer vocabulary (backbone roles, guide atoms, one-letter codes, chain
sequences) is derived from residue names and lives in `topology::polymer`.

### Classification

`MoleculeClass` (protein, nucleic acid, water, ion, ligand, ...) of a
molecule and `ResidueClass` of a residue are derived from the topology on
request and never stored or overridden. They are intrinsic, not contextual
roles such as receptor.

### Layout

The chemistry and hierarchy of a topology are immutable: only its properties
change in place. Every other edit goes through an editor and gives a new
topology, and a function that takes `&mut Topology` replaces the value whole.
What is bound to a topology by index therefore never goes stale. Clones share
their storage, so cloning a topology is cheap and functions take `&Topology`,
an owned one, or an `Arc` alike.

Every topology carries a layout token. `finish` mints a new one unless the
edit changed only properties, and decoding a file mints one; property edits
and clones keep it. `shares_layout` compares tokens. Values that address atoms
by index (selections, structures, perceptions, potentials, prepared analyses)
accept any topology sharing their layout. `PartialEq` compares content: atoms,
bonds, stereo, and hierarchy including atom names, in order, without
properties. A `Structure` equals another when topology and geometry are equal,
whatever their layouts.

## Perception

`Perception` is a value derived from a topology under explicit
`PerceptionOptions`: valence, rings, aromaticity, conjugation, resonance
delocalization, and CIP descriptors. `Perception::perceive(&topology)` computes
the default profile, and `perceive_with` takes the options. They choose a model
where there are several (`AromaticityModel`), and a model with one
implementation is a defaulted field, not an argument. A perception records the
layout it was computed for and is used only with a topology of that layout; it
records no model revision, because whoever holds it computed it. Two
perceptions of one topology may coexist. An operation that reads a perception
takes `(&topology, &perception)` and fails when the two do not belong together.

Perception runs once per unique molecule and is copied to the others. It
never rewrites represented chemistry: it adds no atoms, changes no bond
orders or charges, and materializes no stereo. Operations that need perception
take one or compute the default profile themselves; nothing reads a
perception from a topology, because a topology holds none. None is remembered
on it as a default either: a caller that forgot to pass another model's
perception would silently get the default's.

Integer bond orders and formal charges are represented chemistry, which
perception reads. Continuous ones, such as a machine-learning model predicts,
are a result of their own beside the topology, as `PartialCharges` is, one per
geometry when they depend on coordinates; they are never a `Perception`. An
operation that needs integer chemistry from them takes a new topology, which
an explicit conversion makes and which is perceived as any other.

Task-specific results (hybridization, descriptors, force-field types,
resonance contributors) are separate result objects. `prepare` is the one
preparation that charge models and force fields type from: a copy of a
molecule with every hydrogen explicit and its perception, under a stated
`PreparationPolicy`.

Bond orders, charges, and hydrogen counts that a source does not state are
not invented. `bond_orders` infers them from coordinates as an explicit
operation, and format readers use it only when an option asks.

## Charges

Partial charges are the result of a charge model applied to a topology. They
are neither represented chemistry nor force-field parameters. A `ChargeModel`
charges one `Molecule`, and models of other crates (NAGL) plug in through it.
`charges::assign` charges a whole topology once per unique molecule and
copies each result to the members.

`PartialCharges` is the checked result: one finite charge per atom in atom
order, one `ChargeOrigin` per molecule naming the model that gave it, and each
molecule's charges summing to its formal charge within `CHARGE_SUM_TOLERANCE`.
Charges are never rescaled. It keeps the topology it charged and holds no
geometry or force-field parameters. It is the one charge type between crates:
OpenFF and the solvation potentials take it as input.

## Editing

There is one graph type. `TopologyEditor` is the one way to change a topology's
atoms, bonds, stereo, and hierarchy: a transaction over a plain `Topology`, not
a second graph. `new()` starts an empty one and `Topology::edit()` starts one
from a topology. It adds and removes atoms and bonds, changes atom and bond
chemistry, stereo, hierarchy, and properties, appends other topologies, and
finishes into a new topology and its `EditMap`. Source atoms keep their indices
and added atoms take the next ones; removals take effect in `finish`, which
renumbers once. `finish` checks structural invariants and the canonical
representation of source chemistry (bond endpoints, hierarchy, stereo carriers,
owed hydrogens, oxohalogens as `[X+n]` with `[O-]`) and returns the editor with
the error on failure; chemistry it does not check (stated valence, stereo an
edit left non-stereogenic) is reported by perception under strict valence
validation or removed, before `finish`, by `prune_ineligible_stereo` of
`kekule-chem`, which every chemistry edit of the library runs. Operations of
`kekule-core` that edit without an editor (subsets, hierarchy views, appends)
keep the stereo they carry. Appending fails as a whole on conflicting property
types. `Topology::appended` and `Structure::appended` append in one call and
return one `EditMap` per source.

Chemistry kernels read topologies, never an editor. A kernel that rewrites
represented chemistry (kekulizing source aromaticity, decoding source stereo
marks, normalizing source representations, assigning stereo from coordinates)
is a public function that computes the rewrite, which readers apply through the
editor as any caller does; one that takes a finished topology, as hydrogen
conversion does, may apply the rewrite itself; it then returns
`topology::Rewrite<R>`, the new topology, its `EditMap` and a report `R`.
`TopologyEditor::as_topology` lends a draft's working state to kernels as a
topology.

A structure is edited by editing its topology and remapping its geometry:
`Geometry::remap(&EditMap, &new_topology, added)` keeps the rows of surviving
atoms and takes positions for added atoms, either supplied or computed by
`build::placement` from the current geometry. Added atoms have missing
occupancies and B factors; remap fails when the geometry has velocities or
forces and the added atoms' are not supplied. `Structure::edited` is the same
for a whole structure. There is no structure editor that repeats topology
edits.

Subsets (`Topology::subset`, `Structure::subset`) take an atom selection and
keep the induced bonds; they may cut molecules freely, since molecules are
derived. Properties follow every edit through the `EditMap`; rows of added
entities are missing.

`build` constructs structures: fragment placement, hydrogen placement,
settling, explicit-water and ion boxes. Placement never moves an existing atom
unless the operation says it does and reports what it moved.

## Selections and queries

`AtomSelection` and `BondSelection` hold unique indices in order and bind to
one layout. Atom-to-bond conversion states which endpoints must be selected.
`Topology::select_atoms`, `select_residues`, `select_chains` and
`select_molecules` select by a condition in code, and `remap` carries a
selection through an edit.

The selection language (`select`) is text that evaluates to an `AtomSelection`.
A parsed expression is independent of any topology and prints canonically.
Evaluation reads hierarchy, classification, properties, and a perception the
caller supplies, and coordinates only when evaluated on a structure;
`select::atoms` parses and evaluates in one call, and perceives the topology
when a term needs it. Text that could mean two things fails to parse. From 1.0,
keywords keep their meaning; the conformance corpus pins them.

Molecular queries (SMARTS) own their predicate graphs. Matching runs on
prepared targets, each a topology and its perception.

## Properties and units

Properties are annotations. There is one table type, `PropertyTable<R>`,
whose row type names the entity domain, and one scalar map,
`OwnerProperties`. They appear in two owners and two containers:

| Owner | Rows | Scalars |
| --- | --- | --- |
| `Topology` | Atoms, bonds, residues, chains | Yes |
| `Geometry` | Atoms | Yes |
| `StructureSet`, `MultiTopologySet` | — | Yes |

Per-geometry values, such as each frame's energy or the fields a source
states per record or coordinate model, are scalar properties of each
geometry. A `StructureSet` checks that a key has one type across its
geometries when a geometry enters or is edited, so `StructureSet::column`,
which reads one key across the set, cannot fail. A key is a plain string. A
column has one type, missing entries are explicit, and a column always has one
row per entity. Properties never
define identity, layout, or perception. Arbitrary source fields stay in format
reports unless their meaning is defined; occupancy, B factors, positions,
cells, velocities, forces, time, and step have dedicated fields.

A single physical value is a typed scalar (`Length`, `Area`, `Angle`, `Time`,
`MolarEnergy`, `Charge`, `Temperature`): one `f64` in the fixed unit of its
kind (nm, nm², rad, ps, kJ/mol, e, K), converted only by named constructors and
readers. Bulk values are raw `f64` arrays in the same fixed units: positions
in nm, velocities in nm/ps, forces in kJ/(mol·nm). Values without a scalar
type state their unit in their documentation (masses in Da), and so does a
real property column: properties carry no unit objects. There is no unit
algebra. Stored numbers are finite.

## Geometries, structures, and sets

`Geometry` is a plain value. It is bound to a topology by atom count: one
position per atom, and one entry per atom in every per-atom column it has. A
periodic cell spans three vectors from its origin. A rigid motion of a whole
geometry moves its cell with it. Cartesian measurements never apply periodic
imaging implicitly. Periodic kernels (fractional coordinates, wrapping,
centering, making molecules whole, unwrapping through time) are explicit
operations in `kekule-core`. Unwrapping reads the geometries of a set, or the
frames a caller numbers, in time order: it keeps each atom's image continuous
from one frame to the next, needs consecutive frames, and expects molecules
made whole first.

`Structure` pairs an `Arc<Topology>` with one geometry and checks the atom
count when built. `StructureView<'a>` borrows a topology and a geometry, so
coordinate kernels and writers work on a structure, a geometry of a set, or a
frame alike.

`StructureSet` is an `Arc<Topology>`, a `Vec<Geometry>` in a stable order, and
set properties. It is always in memory. It knows nothing about what its order
means or how it was sampled: times, steps, and energies are geometry fields
and properties, and weights and clusterings are values beside the set.
Selecting, removing, and subsetting atoms keep each geometry's own fields.

`MultiTopologySet` holds geometries whose bonds differ, such as the path of a
reaction: its topologies, its geometries, and the index of the topology each
geometry belongs to. Every topology has the same elements in the same order,
so an `AtomIndex` names one atom across the set; bonds, charges, radicals,
stereo, and hierarchy may differ. The caller provides the topologies and the
indices, and the set never detects bonds. Structures of different atoms are a
`Vec<Structure>`. Operations on many geometries still take a `&StructureSet`:
`unify_topology` gives one of every geometry on one topology, for what reads
atoms alone, and `filter_topology` one of the geometries of one topology, for
what reads bonds. Both share the coordinates.

Out-of-core access is `kekule_traj::IndexedTrajectory`: it reads geometry `i`
of a file by index and loads chosen geometries into a `StructureSet`.
Operations on many geometries take a `&StructureSet`; out-of-core callers loop
over frames and call the single-geometry operation or feed an accumulator.

`crystal` holds space groups and symmetry copies. A crystallographic model is
its asymmetric unit, so its structure has no cell; the provenance holds its
`Crystal`. `symmetry_mates` lists atoms of other copies near a structure.

## Analysis

Analyses return result objects and never add topology state. Preprocessing
(alignment, imaging) is explicit.

- **Alignment.** `rmsd`, `fitted_rmsd`, and `aligned_rmsd` over pairs of
  views or a set against a reference; `superpose` fits a set in place; `fit`
  returns a transform. Atom correspondence is explicit: by selection, by
  hierarchy labels, or by sequence alignment. Symmetry-corrected RMSD searches
  automorphisms exactly within a bound and fails beyond it.
- **Weights.** Weighted reductions take log weights as `&[Option<f64>]`, one
  per geometry; a geometry without one is left out, and no weights means
  weight one each. Estimators and reweighting belong to the host.
- **Accumulators.** RMSF and contact and hydrogen-bond occupancy observe one
  view at a time with an explicit weight, merge across threads in range order,
  and use memory bounded by their selection.
- **Clustering.** `Clustering` assigns each geometry index of a set at most
  one cluster and names a representative per cluster. It refers to the set by
  indices, holds no reference to it, and is not persisted.
- **DSSP, interactions, validation.** DSSP prepares a plan per layout and
  assigns per structure. Interaction features are classified once per layout
  and searched per structure. Structure validation reports valence, bond
  length, clash, and angle issues against the builder's rules.

With the `parallel` feature, independent work runs on `rayon` and every
result equals the single-threaded one, for every thread count.

## Formats

Each format is one public module of `kekule-io` (SMILES of `kekule-chem`),
with its code at that path; SMARTS is a query language, not a format.
`kekule-io`'s `formats` names the format of a file from its name and first
bytes, the native format included, and its `interpretation` holds the options
and reports the macromolecular readers share. Reading or writing a structure
file by its name needs every codec, so it is `kekule-native`'s.

In every format `read(text)` returns the owner alone: a topology from SMILES,
a structure from the others. Line formats (SMILES, XYZ, Molfile and SDF) read
one record; `read_record(text)` also returns what the record says beside the
owner, such as its name, and its issues, and `records(reader)` streams
several. Strict reading is the default and one option allows lenient reading.
Macromolecular formats (CIF and mmCIF, PDB) keep their raw records: `parse`
turns text into a document (typed syntax with source locations), and the
document's `interpret` gives an owner and a report, under options and optional
context (component templates). Their `read` is both steps with the default
options, for one block and one model. Reading never runs general perception, standardization, or
tautomerization. The unit of reading is one record or block (one SMILES line,
one SDF record, one CIF data block, one PDB entry); records never merge
implicitly. Readers build owners only through the public checked API of
`kekule-core` and `kekule-chem`.

Interpretation never silently drops source content: unsupported content fails
unless an option allows omitting it, and the report says what was omitted.
Every failure of every stage is one `FormatError` with a kind and a location
in the original input. A report's findings are `Issue`s: severity, message,
location, and the atoms or residues concerned. A note records a choice a
caller may want to see, a warning says the result may not mean what the source
intended, and a recurring finding is reported once.

Macromolecular formats do not state complete bonds. One resolver shared by
mmCIF and PDB derives them from ranked evidence: explicit bond records,
component templates, polymer links within bonding distance, and distance
inference, each reported. Stated metal coordination is kept as connection
records by default; an explicit option turns it into `Dative` bonds. Alternate
locations are selected as whole alternatives, one along the bonded residues of
a polymer, and recorded in the report. Residues take the protonation their
hydrogens, links, and charges support, otherwise their pH 7 state, as
[protonation](docs/protonation.md) describes.

`StructureProvenance` holds what a source states that the owners do not:
source identifiers, metal coordination records, polymer entities and their
sequences, assemblies, the crystal, and symmetry links. It follows edits
through an `EditMap`, and writers state it again. The interpretation report
describes one reading and is never stored.

Writers are `write(source)` returning text and a `WriteReport`, and
`write_to(sink, source)` returning the report. SMILES never leaves content
out, and the native format holds everything its objects do, so their writers
return no report. Writers write atoms in topology order, state
what their reader cannot derive and no more, and fail on content the format
cannot carry unless the caller allows omitting that kind of content; the
report names every omission. Occupancies, B factors, times, and MD steps
record where a geometry came from and leave its chemistry and positions as
they are, so writers leave them out by default and report it; the caller can
refuse them instead. A failure names the content and that omitting it writes
the rest.

The native format (`kekule-native`) is exact persistence of topologies,
structures, structure sets, multi-topology sets, and provenance. It stores
represented state and properties, one object or a stream of them per file, and
the kekule version that wrote it; perception and other derived state are
computed again after reading. Decoding is bounded before allocation, trusts no
input, and builds owners through the same checked API as other readers. Before
1.0 the format changes freely; the [format document](docs/native-format.md)
describes the current version.

## Trajectories

`kekule-traj` reads and writes coordinate trajectories against a caller's
topology: file atom `i` is topology atom `i`. A streaming reader fills a
caller's `Geometry` frame by frame; a writer takes a `StructureView`.
`IndexedTrajectory` verifies and indexes a file for random access, refreshes
when the file grows by appending, refuses a file whose indexed bytes changed,
and identifies content by a `TrajectoryFileFingerprint`.

A trajectory has one fixed topology. Frame selection never renumbers stored
times or steps. Codecs never invent frame state, except times and steps
numbered under an explicit policy, which they report.

## Companion crates

**`kekule-potentials`.** A prepared `Potential` binds one topology layout and
evaluates any structure or `StructureView` sharing it, taken by reference.
Energies and gradients are result objects in fixed units, with energy
components named by `&'static str` names each potential defines. Buffers and
caches live in a caller's `Workspace`, never in the potential, and never change
a result. `Sum` composes potentials of one layout. Minimization returns new
positions and changes nothing else; fixed atoms keep their coordinates bit for
bit.

**`kekule-mm`.** An `MmSystem` is an immutable description of one topology's
terms, nonbonded parameters, exclusions, constraints, and masses, in fixed
units and atom indices. Force fields lower to it; `MmPotential` evaluates it.
OpenFF (`kekule_mm::openff`) and UFF (`kekule_mm::uff`) type each unique
molecule once from `prepare` and copy the result to its members.
OpenFF charges come from library charges, then any `ChargeModel`, or from
supplied `PartialCharges`. UFF follows one pinned RDKit release and documents
each departure.

**`kekule-solvation`.** ALPB with fitted parameter sets, each naming the one
charge model it was fitted for, and unfitted OBC2 GBSA for everything else,
labeled approximate.

**`kekule-nagl`.** `NaglModel` is a `ChargeModel` that charges one molecule at
a time on a prepared copy, never mutating its input.

## API rules

The public API of every crate follows these rules. Code that breaks one is a
defect to fix, not a precedent.

### Layout and names

- Code lives at its public path: a public module is the directory that
  implements it, never a file of re-exports over a private tree. No glob
  re-exports. Every public item has one public path within its crate; the
  `kekule` crate and `prelude` are the only places that repeat items.
- Public type names are unique within a crate. A type takes its owner's prefix
  only when its plain name would be ambiguous.
- `as_*` borrows cheaply, `to_*` converts keeping the source, `into_*`
  consumes.
- No `get_` prefix except `get` and `get_mut` as in the standard library.
  Counts are `*_count()`.
- No public name carries a unit, except the constructors and readers of typed
  scalars (`Length::from_angstrom`).
- A data-less enum that applications show or store gets its texts from
  `named_enum!`; from 1.0 its names never change.

### Entry points

- Every operation has one home: lifecycle operations are owner methods,
  algorithms are free functions of their domain module, formats are free
  functions of their format module.
- An operation with options has two forms: `name(..)` runs with the default
  options, and `name_with(.., &options)` takes them, last and by reference.
  Only the plain form is documented in full. An operation has one form, with
  `&options`, when it is a step of another operation (`perceive_rings`), when
  a further parameter follows the options, or when no default can work (a
  stream writer that must be told its format). No other twins.
- An operation a user waits for (enumerating tautomers or resonance forms,
  reading a large file, minimizing, indexing a trajectory) takes cancellation
  and progress through its options; nothing else does.
- Reads live once on their owner. No forwarding wrappers, compatibility
  aliases, or generic target abstractions.
- Mutation goes through editors and `*_mut` guards. A guard over a value that
  must stay bound to its topology has no `DerefMut`.
- Options and reports are plain structs with public fields. Options implement `Default` as the documented behavior, and an operation checks its options when it runs. They have no `with_*` setters.
- A value with an invariant of its own (owners, `Perception`,
  `PartialCharges`, `MmSystem`) has private fields and checked constructors.
- No `#[non_exhaustive]` before 1.0.
- Traits that are not extension points are sealed. An extension trait states
  the contract its implementors keep.

### Lookups, errors, and panics

- Identity lookups return `Option`. Searches by name return `Result` with
  typed not-found and ambiguous cases.
- Each crate has few error types: one per kind of failure a caller handles
  differently (editing, chemistry, formats, evaluation). Variants classify what a caller can act on, payloads type what a caller reads (indices, counts, limits), and
  everything else is message text. A cause stays a typed `source()`, never
  text, and `Display` does not repeat it.
- Facts several crates report share one payload in `kekule_core::diagnostics`
  (`IndexOutOfRange`, `LengthMismatch`, `TopologyMismatch`, `LimitExceeded`,
  `Cancelled`).
- An error is at most 120 bytes; larger payloads are boxed.
- An operation that fails or is cancelled leaves its receiver unchanged: a
  superposition, `refresh`, an accumulator, a reader
  filling a caller's geometry. A mutation guard keeps invariants without
  relying on `Drop`.
- Cancellation is cooperative and fails with `diagnostics::Cancelled`; an
  operation never returns a partial result.
- A work limit fails with `diagnostics::LimitExceeded`, never with a silently
  truncated result. A result less complete than its model intends says so.
- Public functions do not panic on any input their types allow. Internal
  invariants use `expect` naming the invariant; library code never calls
  `unwrap`.

### Error messages

Applications show `Display` texts to their users. A message is one or two
short plain sentences: the fact first, then the one obvious action if there is
one (`Atom 7 has no coordinates. Add them before measuring.`). It names objects
with their numbers and units, quotes input text, and names no Rust API. A
wrapper says what failed at its level (`Cannot build the solvated
structure.`), so its cause reads as the next sentence when an application writes
the `source()` chain. A `FormatError` starts with the stage, the format,
and the place: `Cannot parse the PDB input at line 12.` Identifiers display as
lowercase noun phrases, such as `atom 3`.

### Tests

A module's unit tests live in `<module>/tests.rs` (or files under
`<module>/tests/` when large), declared once as `#[cfg(test)] mod tests;`. No
inline test modules. Shared unit fixtures live in `crate::test_fixtures`.

A test that needs only the public API is an integration test, in the lowest
crate whose dependencies it needs. Each crate's integration tests build one
binary per domain under `tests/<domain>/main.rs`, sharing `tests/support/`,
and read the fixtures in `crates/kekule/tests/fixtures`. Cross-domain
invariants over the external corpus, and tests of the paths `kekule`
re-exports, are the umbrella's.

Benchmark fixtures are externally supplied; toy molecules belong only in
focused unit regressions. Comparisons are never weakened, tolerances never
widened, and known-difference bounds never raised to hide a mismatch. The
unpublished `kekule-bench` package (`benchmarks/observer`) reports what the
public API computes for comparison with pinned reference toolkits; see the
[benchmark README](benchmarks/README.md).

### Stability

Nothing is stable before 1.0, the release that seekdelta's first public
release ships with. Until then any release may break the API, the formats,
`select`, the texts of `named_enum!` enums, the native format, and
`TrajectoryFileFingerprint`, and a break keeps no reader, alias, or shim for
what it replaced. The 1.0 release decides which types become
`#[non_exhaustive]`. The compatibility rules of the format documents start at
1.0. From 1.0 the owners, formats, `select`, the native format, and
`TrajectoryFileFingerprint` (which hosts store) are stable; the analyses,
`build`, and its fragment entries may change in a minor release. Every change
is a CHANGELOG entry, marked **Breaking:** when it breaks callers.
