# Changelog

All notable changes to the Kekule workspace crates are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and the crates adhere to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).
Before 1.0, a minor release (0.x to 0.(x+1)) may break the API; such entries
are marked **Breaking:**.

## [Unreleased]

This release rebuilds the structure layer around one word per concept: a
`Topology`, a `Geometry`, a `Structure` of one geometry, and a `StructureSet`
of many, with optional log weights and a `Clustering` of its geometries beside
it. The library is five crates under the `kekule` umbrella, and `kekule-traj`
builds on the public API of `kekule-core`, `kekule-chem` and `kekule-io` alone.
Trajectory files read lazily by frame, including files still being written. It
adds a native binary format, a selection language, a PDB writer, XYZ
interpretation, builder geometry, non-covalent interactions, sequences and
assemblies, and analyses that run on rayon with the `parallel` feature. Error
messages are sentences, and breaking changes run through the workspace.

### Added

- `descriptors::polar_surface_area` gives the topological polar surface
  area of Ertl, Rohde and Selzer, and `polar_surface_area_with` counts
  sulfur and phosphorus too.
- `descriptors::crippen_log_p` and `crippen_molar_refractivity` give the
  Wildman and Crippen atom-contribution estimates, and
  `crippen_descriptors` both of them with each atom's type and share.
- `descriptors::hydrogen_bond_donors` and `hydrogen_bond_acceptors` count
  hydrogen-bond donors and acceptors by their substructures, and
  `nitrogen_oxygen_count` and `nitrogen_oxygen_hydrogens` give Lipinski's
  own counts of N and O atoms and of their hydrogens.
- `structure::measure::center_of_mass` and `radius_of_gyration` measure a
  structure's mass-weighted centre, in nm, and the spread of its mass, with
  `center_of_mass_of` and `radius_of_gyration_of` for one selection, such as
  a ligand's atoms. An implicit hydrogen weighs at its atom, and an atom
  outside a selection needs no known mass.
- `ChemistryErrorKind::Geometry`, which carries the geometry error of a
  structure a descriptor rejected.
- `build::add_hydrogens(&structure)` and `add_hydrogens_with` make a
  structure's implicit hydrogens explicit and place them in one call; the
  report's indices are the result's.
- `formats::read_structure(path)` and `formats::write_structure(path,
  &structure)` read or write a structure file in the format its name or
  content shows, with `StructureFileError` naming why a file failed.
- `Perception::ring_set()` gives the perceived rings in one call.
- `SdfRead::field`, `set_field` and `remove_field` read and edit a record's
  data fields by name.
- `stereo::stereocenters(&topology)` lists every tetrahedral stereocenter,
  stated or not, with the CIP descriptor of each stated one.
- `stereo::coordinates::stereo_from_coordinates(&structure)` states the
  stereo a structure's coordinates show, so a ligand from mmCIF or PDB
  writes to SDF with its configurations instead of as unknown. The Molfile
  and SDF writer docs say so.
- `mmcif::write` and `sdf::write` take one structure, view or record as
  well as a list: `mmcif::write(&structure)`. mmCIF inputs are named by the
  new `MmcifWriteInput`.
- `Topology::appended(sources)` merges topologies in one call: one
  (`ethanol.appended(&water)`) or a list (`[&ligand, &water]`), with one
  `EditMap` per source.
- The molecular formula, average and monoisotopic masses, and rotatable
  bonds describe one molecule of a topology too: pass a `Molecule` from
  `topology.molecules()` with the topology's perception, as in
  `average_mass(ligand, &perception)`. `&topology` still describes the
  whole topology.
- `select::atoms(&source, text)` parses selection text, perceives the
  topology when a term reads chemistry, and evaluates it against a topology,
  structure, or other structure view in one call. Its parse failures are
  `AnalysisErrorKind::SelectionText`.
- `AtomSelection::iter`, `IntoIterator for &AtomSelection`,
  `AtomSelection::residues` and `AtomSelection::molecules` (the residues and
  molecules with a selected atom), and `AtomSelection::remap`, which carries
  a selection through an edit's `EditMap`.
- The native format stores a `MultiTopologySet` exactly
  (`NativeKind::MultiTopologySet`, `NativeObject::MultiTopologySet`,
  `NativeObject::into_multi_topology_set`).
- `native::objects` and `objects_with` iterate over the objects that follow
  each other in one stream (`NativeObjects`). The end of the stream is no
  error; input that ends inside an object is one, at its byte offset in the
  stream.
- A native file names the Kekule version that wrote it, which
  `native::inspect` reports (`NativeInspection::writer_version`). Files of
  different Kekule versions therefore differ in their bytes for equal values.
- `structure::MultiTopologySet` holds geometries of the same atoms whose
  bonds differ, such as the path of a reaction: several topologies, the
  geometries, and the index of the topology each geometry belongs to.
  `filter_topology` and `unify_topology` give a `StructureSet` of one
  topology without copying coordinates. The caller provides the topologies;
  nothing detects bonds. `EditErrorKind` gains `AtomMismatch`, and
  `Countable` gains `Topology` and `TopologyIndex`.
- The operations the higher crates of the workspace need from the lower ones
  are public and checked: `molecule::valence_model` reads the RDKit valence
  model of a topology (`explicit_valence`, `explicit_valence_of` for a draft,
  `rdkit_inferred_hydrogen_count` and its strict form,
  `rdkit_valence_violation`, the default and allowed valences); `stereo`
  has `has_tetrahedral_stereo`, `has_double_bond_stereo`,
  `has_allene_stereo`, and `has_axis_stereo`, `StereoFocus` with
  `StereoElementKind::focus`, and `inverted` on the three orientations;
  `topology::validate_represented_stereo` checks a topology's stereo;
  `Topology` and `Perceived` read cumulated chains (`is_cumulated_interior`,
  `allene_chain_ends`, `odd_cumulene_ends`, `allene_stereo_ends`) and
  canonicalize a stereo element; `hydrogens` has `removable_hydrogen`,
  `stereo_hydrogen_is_collapsible`, and `stereo_hydrogen_parents`;
  `TopologyEditor` gains `collapse_hydrogens_into_counts`,
  `add_hydrogens_from_counts`, `validate_stereo`, `set_settles`,
  `clear_stereo`, and `residue_label_comp_id`; and `Bond::connects`,
  `Bond::other_atom`, `AtomRadical::has_explicit_spin`,
  `Molecule::stereo_ids`, `Molecule::chemistry`, `ValenceViolation::atom`,
  `WriteReport::empty`, `topology::is_water`, `topology::is_ion`, and
  `descriptors::most_abundant_isotope` are public.
- Readers rewrite source chemistry through the public API, with public
  kernels that read a topology and return the rewrite:
  `perception::aromaticity::localize_aromatic_bonds` gives the Kekulé orders
  of the bonds a source states as aromatic (`AromaticLocalizationError` when
  they have none), `stereo::marks::stereo_from_marks` decodes directional
  bonds, wedges and drawn double bonds (`BondMark`, `BondMarkKind`,
  `AtomPositionSource`) into stereo elements with `MarkWarning`s for marks
  that state none (`MarkError` for marks it cannot read),
  `stereo::cleanup::plan_stereo_cleanup` gives what `cleanup_stereo` would
  remove, and `standardization::oxohalogen_rewrites` gives the
  `OxohalogenRewrite`s that `TopologyEditor::normalize_oxohalogens` applies.
  `TopologyEditor::as_topology` lends a draft's working chemistry to them as
  a topology.
- `Topology::in_hierarchy_order` returns the topology with each residue's
  atoms in residue order, and the `EditMap` that `Geometry::remap` and
  `StructureProvenance::follow_edit` take, so an edited structure writes to
  PDB.
- `Element::display_radius` gives the van der Waals radius molecular
  graphics draws an element with (Bondi–Mantina, else Bondi, else Alvarez),
  which structure validation now uses; `AtomView::is_polar_hydrogen` tells a
  hydrogen bonded to N, O, or S, which the selection language's
  `polar_hydrogen` now uses; and `sdf::ENERGY_FIELD` (`kekule.energy`) names
  the conventional field and column of a geometry's energy, a real in
  kJ/mol.
- `kekule::math` has public point kernels: `angle` and `dihedral` of points
  (atan2 forms in radians, missing only where a vector they need has no
  direction), `centroid`, `weighted_centroid`, `principal_axes`
  (`PrincipalAxes`), `fit_plane` (`Plane`), `Matrix3::symmetric_eigen`
  (`SymmetricEigen`) and `Vector3::normalized`. `structure::measure`, bond
  order inference, stereo perception from coordinates, interactions and
  structure validation use them instead of private copies; DSSP keeps its
  single-precision kernels, which reproduce DSSP 4.6.1.
- **Breaking:** `topology::polymer` is the one home of the polymer
  vocabulary: `PolymerKind` (`Peptide`, `NucleicAcid`), `BackboneRole` with
  its PDB names, `backbone_role` with one alias table (`OT1`/`OC1` for `O`,
  `OT2`/`OC2` for `OXT`, `O1P`/`O2P`/`O3P`, `*` for `'`), and `atom_name`,
  the one rule of which name roles read: the label atom name, else the
  author atom name. `ResidueView::{polymer_kind, backbone_atom,
  backbone_atoms, guide_atom}` apply it, with `BackboneOptions` for the C
  terminus's `OXT` and bonded hydrogens. The selection language's `backbone`
  and `sidechain`, DSSP, sequences and classification use it, so `backbone`
  now reads label atom names first and also takes `O3P` and `O5*`-style
  names, and DSSP takes a C terminus's `O` under its CHARMM and GROMACS
  names. `ChainSequence::kind()` returns `None` for a chain of both kinds.
  `dssp::DsspBackboneAtom` is replaced by `BackboneRole` in
  `DsspSkipReason::MissingBackboneAtoms` and
  `DsspError::AmbiguousBackboneAtom`.
- `StereoDescriptor::opposite` gives the descriptor of an element inverted
  alone, `StereoDescriptor::grouped_name` the label of a member of an
  enhanced stereo group (`RS`, `R*`, `MP`), and `StereoElement::inverted`
  and `StereoElementKind::inverted` the other configuration of the same
  focus and carriers.
- `perception::prepare` makes the private copy that charge models and force
  fields type from: perceived, every hydrogen explicit, and by a
  `PreparationPolicy` pentavalent nitrogen and phosphorus charge-separated,
  radicals refused, and unopinionated valences accepted. Failures are one
  `PreparationError` naming every atom. NAGL, UFF, OpenFF, ALPB, GBSA and
  EEQ-graph use it instead of private copies.
- `properties::NamespacedName` is the one validated name of open vocabularies:
  `ChargeModelName` wraps it.
- **Breaking:** `diagnostics` names no format's own terms.
  `FormatError::format_detail::<T>()` returns the detail only one format
  has, by its type: `mmcif::MmcifWriteErrorKind`, `pdb::PdbWriteErrorKind`,
  or `native::NativeReadErrorKind` (`Magic`, `PreRelease`, `Chunk`,
  `Version`, `Checksum`, `Kind`). `FormatErrorDetail` keeps the details
  formats share and loses `MmcifWrite`. Match
  `error.format_detail::<MmcifWriteErrorKind>()` where code matched
  `error.detail()` against `FormatErrorDetail::MmcifWrite(issue)`.
  `EntityKind`, `MmcifSharedCategory`, `MmcifWriteErrorKind`,
  `PdbWriteErrorKind` and `NativeKind` keep their public paths and move
  into their formats' implementation.
- `kekule::formats::detect_structure_format(name, bytes)` names the
  `StructureFormat` of a file or of pasted text (SMILES, Molfile, SDF,
  mmCIF, PDB, XYZ, chemical component, native): from the extension, and
  else from the content, so hosts need not sniff formats themselves.
- `StructureProvenance::follow_edit` and `follow_append` give a residue that
  an edit adds its position in the sequence. A position of a
  `PolymerEntityInstance` that no source residue fills takes the residue of
  the instance's chain with the label sequence number of the position's
  monomer, no insertion code or the position's, and the name of that monomer
  or of one of its alternatives: the first in chain order, and none twice.
  The six residues built into the gap of 2OXP's chain A were unobserved
  positions before. A residue of another name at that number fills none,
  and a position whose residue an edit deletes is unobserved until another
  replaces it.
- `SourcedStructure::from_parts` joins a structure with its provenance, as
  `into_parts` gives them. A provenance that names an atom, a chain or a
  residue the structure lacks, or a symmetry operation its crystal lacks,
  fails with the new `SourcedStructureError`. Native writing and reading
  make the same check and reject a mismatch as `Inconsistent`.
- `kekule-mm` evaluates proteins. `VdwCutoff::Switched` and the new
  `CoulombCutoff` (`ShiftedForce`, `Switched`) end the nonbonded interactions
  at a distance with a continuous energy and gradient, and a new `Dielectric`
  divides the Coulomb energy by a constant or by a multiple of the distance;
  `MmSystem` and its builder take each (`with_vdw_cutoff`,
  `with_coulomb_cutoff`, `with_dielectric`). When both interactions end, pairs
  come from a neighbor list that the caller's `Workspace` keeps between
  evaluations, with a skin set by `MmPotential::with_list_skin`.
  `MmPotential::with_fixed_atoms` leaves out the pairs of atoms that do not
  move. Defaults are unchanged, and lists and threads change no bit of any
  energy or gradient.
- `kekule-mm`: with the `parallel` feature, `MmPotential` spreads its
  nonbonded pairs over rayon threads.
- `kekule_mm::openff`: `ForceField::parameterize_partially` leaves out the
  bonds, angles and proper torsions that match no rule and returns them as
  `UnassignedInteractions`.
- `kekule_mm::openff`: `ForceField::divalent_ions_opc3` gives Lennard-Jones
  parameters and charges of twelve divalent metal ions (Mg, Ca, Mn, Fe, Co,
  Ni, Cu, Zn, Sr, Cd, Ba, Hg) to append to Rosemary: the 12-6 compromise set
  of Li, Song, Li and Merz (2020) for OPC3 water.
- `tautomers::enumerate_tautomers` gives the tautomers of a molecule under the
  37 transforms of RDKit 2026.03.3, each with its atom map to the input, the
  hydrogens that moved, the transforms that lead to it, and a score.
  `canonical_tautomer` gives the one that identifies them all. Transforms are
  also undone, so every tautomer has the same set and canonical tautomer.
  `TautomerOptions` limits the enumeration, fixes atoms, excludes transforms,
  or follows RDKit in one direction only.
- `standardization::standardize` writes the functional groups of a record one
  way and places charges on the strongest acids, and keeps every component.
  `standardization::neutral_parent` also drops salts, solvents and smaller
  components and neutralizes what is left, so every salt of an acid gives the
  acid; `StandardizationOptions::neutral_parent()` holds its steps. Both follow
  the rules of RDKit's `MolStandardize` and report every change with the input
  atoms it touched.
- SMARTS reads RDKit's `z` and `zN`, the count of neighbors that are neither
  carbon nor hydrogen, as `AtomPredicate::HeteroatomNeighbors`.
- `crystal` gives a model its crystal neighbours. `SpaceGroup::from_name`
  reads the 230 space groups in 532 settings by the names the wwPDB archive
  and the International Tables write (`P 1 21 1`, `C 1 2 1`, `P 21 21 2 A`,
  `H 3`, `R 3 :H`, `P 1-`, `I 41/a :2`), with the operations in the order
  the archive's `REMARK 290` numbers them, and `SpaceGroup::from_operations`
  takes a list that is a group. A `Crystal` is a periodic cell with a space
  group that keeps its lengths and angles, and a `SymmetryCopy` an operation
  followed by whole cells, written `2_655`. `symmetry_mates` finds every atom of another copy within a distance of
  a structure, each with its source atom, copy and position
  (`SymmetryMates`, `SymmetryMate`), the same on any number of threads;
  atoms on special positions are not their own mates and are listed
  (`SpecialPosition`). `SymmetryMates::to_structure` gives the model and the
  residues or molecules of its mates (`MateScope`) as one structure
  (`CrystalEnvironment`) whose `model` and `environment` selections feed
  `interactions`, so hydrogen bonds are found across a crystal contact.
  Failures are `CrystalError`. The table of settings is bundled data that
  `tools/space-groups` generates with cctbx's `sgtbx` and the archive's
  operator lists. See [crystal symmetry](docs/crystal-symmetry.md), which
  gives the conventions and the validation against cctbx.
- PDB and mmCIF interpretation reads an entry's crystal into its provenance
  (`StructureProvenance::crystal`): the cell with the space group, from the
  operations the entry lists (`REMARK 290`, `_space_group_symop`,
  `_symmetry_equiv`) or else its space-group name, placed by the
  fractionalization it states (`SCALEn`, `_atom_sites.fract_transf_matrix`)
  when that differs from the standard one. What it finds is reported as
  issues: a name that cannot be read, listed operations that are no group or
  another group than the named one, a rhombohedral name read on hexagonal
  axes, a cell the operations do not keep, a stated fractionalization used
  or refused, and non-crystallographic operators whose copies the entry
  leaves out (`MTRIXn`, `_struct_ncs_oper`), which nothing applies. A link
  to a symmetry mate (`_struct_conn.ptnr2_symmetry`, the symmetry fields of
  `LINK` and `SSBOND`) is placed by the crystal, kept in the provenance
  (`StructureProvenance::symmetry_links`, `SymmetryLink`) and reported with
  its distance; it is never a bond. The native format stores the crystal and
  these links at the end of a provenance record, and edits carry them
  (`follow_edit`).
- An entry whose listed symmetry operations are more than the identity has
  no periodic cell, also when it names no space group or names `P 1`. Its
  structure had the cell.
- `bench.py crystal` checks space groups, links to symmetry mates and
  symmetry mates over PDB or mmCIF entries the caller supplies, and against
  stored counts of cctbx (`kbench.references.crystal`).
- mmCIF and PDB interpretation reads a residue whose every alternate location
  lacks atoms, such as lysine 1 of 2VB1, from the alternative that lacks the
  fewest heavy atoms and the unlabelled atoms. An issue and
  `AltLocDecision::missing_atoms` name what it lacks. An exact label selects
  such an alternative too.
- mmCIF and PDB interpretation leaves out a ligand, ion or water whose atoms
  all carry one alternate location where kept atoms of another label lie
  within 2.2 Å of it, as the sulfate with label `B` at the place of the
  inhibitor with label `A` in 4BD0, and reports it (an issue, and a
  decision with `AltLocSelectionReason::ResidueOmitted { kept,
  kept_component_id, kept_label }`, naming the residue kept at its place).
  Both were read before. `AltLocDecision::component_id` gives the component
  of every decision's residue (the selected one where a residue has
  alternative components). Of such
  residues at one place those of the preferred label stay, then the most
  occupied. Residues of polymers and oligosaccharides, residues without a
  label, and residues with a place of their own are read as before; an
  override or group of an `AltLocSelection` reads the residue it names, and
  `AltLocSelection::with_overlapping_residues_kept(true)` reads them all.
  The label of each atom read is its
  `AtomProvenance::selected_alternate_location`.
- `UnknownElementPolicy::Omit`, set by `with_unknown_elements` on
  `StructureInterpretOptions` and `StructureSetInterpretOptions`, leaves out
  atoms of element `X`, such as the `UNX` of 5PTI, and reports each. They
  fail by default.
- `TopologyEditor::add_residue_before` and `add_residue_after` insert a
  residue in chain order, and `set_residue_name` renames one with its
  component identifiers. `StructureProvenance::follow_edit` renames the
  monomer of a renamed residue and gives polymer entities the chains and
  residues of the edited structure.
- `Placement::with_components` names added hydrogens by the templates of a
  supplied `ComponentLibrary`, such as `ComponentDictionary::library` loads.
- The bundled component library has the chain caps `ACE` and `NME`.
- A bond to another residue first fills the valence that a component
  template leaves open, and replaces a hydrogen only when none is left. The
  amide cap `NH2`, which a component dictionary gives as the amino group,
  keeps both hydrogens and no charge at the end of a chain, where it read as
  +2 (1A93, 1FMH, 1U2U, 1ZNF); a methyl group given as the residue `74C`
  keeps three hydrogens.
- `bond_orders` reads bond orders, formal charges and hydrogen counts from
  coordinates, with hydrogens present, partly present or absent.
  `infer_bond_orders` returns a `BondOrderAssignment` without changing the
  topology; `assign_bond_orders` applies it to a `TopologyEditor`. The
  assignment gives each atom's
  charge and hydrogen count and each bond's order with the geometry behind
  them, the alternatives that fit nearly as well (`BondOrderAlternative`,
  within `BondOrderOptions::ambiguity_margin`), and the atoms it could give
  no valence (`BondOrderIssue`); it assigns no radical and keeps metal
  coordination as coordination. `BondOrderOptions` states which hydrogens
  are atoms (`HydrogenCompleteness`, detected by default), an optional total
  charge, and a bound on the search. Interpretation uses it only on request,
  so defaults are unchanged: `XyzInterpretOptions::with_bond_orders` assigns
  a frame (`XyzInterpretationReport::bond_orders`, with issues for what it
  perceived, could not resolve, or found ambiguous), and
  `ConnectivityOptions::with_perceive_bond_orders` assigns each mmCIF or PDB
  residue whose bond orders nothing states, with an issue for each.
  [Bond order perception](docs/bond-order-perception.md) describes the
  method and its accuracy over the wwPDB Chemical Component Dictionary.
- `BondOrderOptions::with_strong_acids_ionized(true)` assigns the acids of
  phosphorus, sulfur, arsenic and selenium, and nitric acid, as their anions
  where hydrogens are missing: a phosphate monoester is the dianion, a
  sulfonate the anion, and a nitrogen that holds three oxygens bonded to
  nothing else nitrate. Off by default; carboxylic acids, nitro groups,
  nitrate esters and oxygens that metals hold are not touched.
- Where bond order perception reads hydrogens as incomplete, an oxygen
  without a hydrogen atom on a carbon that stands as a saturated one is a
  hydroxyl group: it takes an implicit hydrogen and keeps its single bond,
  where it read as an alkoxide or, beside a carbon that also lacks
  hydrogens, as a carbonyl group (glucose 1 of chain B of 3X2P,
  dexamethasone 301 of 1M2Z). On a flat carbon it keeps the charge of a
  phenolate, an enolate or a carboxylate.
  `BondOrderOptions::with_hydroxyl_hydrogens_added(true)` reads the
  hydrogens as incomplete, with `BondOrderIssue::HydrogensIncomplete`, also
  where such an oxygen is all that lacks a hydrogen. It is off by default:
  with every hydrogen an atom the oxygen is an alkoxide, as in seven
  components of the dictionary. Set it for deposited models. Over the
  dictionary's model coordinates with hydrogens, five more components read
  as drawn (99.77 %, from 99.76 %); the other modes of the benchmark are
  unchanged.
- A `BondOrderAssignment` without hydrogens lists, whatever its penalty, the
  alternative in which no bond between two carbons is multiple where length
  and shape disagree (`BondOrderAlternative::is_without_disputed_bonds`): a
  bond as short as a double bond between carbons that stand as saturated
  ones, a triple bond between carbons whose bonds are not in line, or a bond
  of 1.48 Å or more between flat carbons. Deposited models have all three,
  and the coordinates cannot tell them from the molecule they show.
  Reports count only the alternatives within the margin, as before.
- Bond order perception without hydrogens reads deposited coordinates
  better: a bond of 1.48 Å or more between carbons outside a ring is single
  unless both need a multiple bond, a carbon prefers an amino group to an
  imino group and a methyl group to a methylidene group where the lengths
  leave it open, and a carbon and an oxygen bonded to nothing else are carbon
  monoxide up to 1.20 Å, not formaldehyde. Over the Chemical Component
  Dictionary without hydrogens, 78.69 % of the components without a metal
  read as the dictionary draws them from model coordinates (75.72 % before)
  and 97.15 % from ideal ones (97.09 %).
- `Graph::cumulated_chain`, so also `Molecule::cumulated_chain`, gives the
  maximal chain of cumulated double bonds through a double bond as a
  `stereo::CumulatedChain`: its `atoms` and `bonds` in order, its `ends`, and
  its `center`, a `stereo::CumulatedChainCenter`: the middle atom of an
  allene, or the middle bond of an odd cumulene. A chain that closes into a
  ring gives `None`.
- `structure::StructureSet` holds many `Geometry`s of one topology in memory,
  copied on write, and set properties beside them. Each geometry has optional
  occupancies, B factors, velocities, and forces, its own time and step
  (`Geometry::time`, `step`, `set_time`, `set_step`;
  `StructureError::NonFiniteTime`), and its own properties. The set does not
  know what its order means: times, steps, and energies are geometry fields
  and properties. `from_structures` takes structures of equal layout
  (`Topology::same_layout`). `select`, `remove`, and `subset` keep each
  geometry's time, step, and properties.
- `StructureSet::column(&key)` reads one geometry property across the set as
  a `PropertyColumn`. A geometry without it has a missing cell.
- `kekule_traj::IndexedTrajectory` (`IndexedFileTrajectoryReader::into_indexed_trajectory`)
  reads geometry `i` of an indexed XYZ, DCD, TRR, or XTC file (`read`) and
  loads chosen indices into a `StructureSet` (`load`), from many threads at
  once. It is `Clone` and takes appended frames with `refresh`. `release`
  closes the file of it, its clones, and all their readers, so a host can
  move the folder that holds it, and `reopen` opens it again at a path
  without scanning; reads in between fail with
  `TrajectoryIoErrorKind::Released`.
- `StructureSet` gains `superpose`, `rmsd`, `aligned_rmsd`, `rmsf`, contact
  occupancy, and clustering; `rmsf`, contact occupancy, and clustering take
  optional log weights, one natural log per geometry
  (`Option<&[Option<f64>]>`), leave out a geometry without one, and weigh
  every geometry 1 without them; `structure::LogWeightError` refuses log
  weights of another geometry count or one that is not finite.
- `interpret_structure_set` on `pdb::PdbDocument`, mmCIF documents and blocks,
  and `xyz::XyzDocument`; `sdf::structure_set` assembles records into a set;
  `kekule_traj::io::read_structure_set` reads a trajectory file as a set, each
  geometry with its frame's time and step.
- `pdb::PdbSource`, `mmcif::MmcifBlockSource`, and `sdf::SdfRecordSource` take
  a `StructureSet` or `StructureView`; `kekule_traj::io::write_structure_set(_to)`
  writes a set one frame per geometry.
- `xyz::write` and `xyz::write_to` write a structure as one XYZ frame, or a
  structure set (`xyz::XyzSource`) as one frame per geometry.
- SDF writes a geometry's own properties as data fields, and
  `sdf::structure_set` reads the records' data
  fields back as each geometry's properties, a field whose type differs
  between records as text and text that reads as a number or a boolean as
  one. An empty value is a missing value, and so are `NaN`, `N/A`, and `NA` in
  a field of numbers; a missing value writes no field. TRR writes a frame's
  lambda property. Other writers refuse a geometry with own properties by
  default, naming the first such geometry, or omit them under the
  `properties` policy (`GeometryField::Properties`).
- PDB, mmCIF, SDF, and XYZ refuse a geometry's time and step unless
  `geometry_metadata` omits them (`GeometryField::Time`, `Step`).
- The `kekule::native` binary format stores a `Topology`, `Structure`, or
  `StructureSet` exactly
  (`native::write_to`, `native::read`; format version 3, specified in
  `docs/native-format.md`).
- A native file is a header and tagged chunks, so the format grows without a
  new version: a reader skips unknown ancillary chunks, trailing fields, and
  property values and columns of unknown types, reads an unknown code of an
  annotation enum, such as a molecule or residue class, as its unknown or
  default value, refuses an unknown code of a structural enum, such as a bond
  order (`docs/native-format.md` lists which enums are which), refuses an
  unknown critical chunk as written by a newer Kekule
  (`NativeReadErrorKind::Chunk`). A newer version fails with
  `NativeReadErrorKind::Version { found, oldest, newest }`, and the
  pre-release format with `NativeReadErrorKind::PreRelease`. Fixture files of
  every generation are tested.
- Native decoding validates untrusted input within `NativeReadOptions` and
  fails with a `FormatError` of `Format::Native`, never a panic. It restores
  molecules and topologies with a fixed set of checks, so a file that loads
  keeps loading when publication rules tighten.
- Native files keep a structure's provenance (`SourcedStructure`,
  `SourcedStructureSet`, `NativeSource::sourced_structure`,
  `NativeObject::into_sourced_structure`).
- A native file has the extension `.kekule` (`formats::NATIVE_FILE_EXTENSION`)
  and starts with the magic bytes `formats::NATIVE_MAGIC`.
  `native::inspect` lists a file's header, chunks, and checksum without
  decoding its object, also for files `native::read` refuses
  (`NativeInspection`, `NativeChunkSummary`, `NativeInspectionEnd`); the
  `native_inspect` example prints it.
- The selection language in `kekule::select`: `select::parse` reads text such
  as `within 5 of resname LIG and not water`, and `evaluate` or
  `evaluate_structure` gives an `AtomSelection` (`docs/selection-language.md`).
  From 1.0 the language is append-only: keywords, operators, and results
  keep their meaning. A conformance corpus pins every keyword, operator, distance
  unit, and class name in its role, and tests fail for one without a corpus line.
- `SelectionResolver` resolves host `#...`, `$name`, and keyword terms and adds
  `select::ReferencePoints` from other structures to `within`, which runs
  in parallel with the `parallel` feature.
- `AtomSelection::from_sorted_indices`, `from_mask`, `to_mask`, and `ranges`
  convert selections in linear time, and `from_indices` is faster.
- `FormatError::span` returns the byte range a failure concerns.
- `VanDerWaalsRadiusSource::Bondi`, `BondiMantina`, and `Alvarez` select
  classic van der Waals radius tables; the default stays `FreeAtom`.
- XYZ interpretation in `kekule::xyz`: `xyz::parse_str`, `parse_reader`, or
  `XyzDocument::new` from `XyzAtom`s, then `interpret` infers bonds from
  distances (`XyzInterpretationReport`, `Format::Xyz`). `xyz::frames`
  streams the frames one at a time (`XyzFrames`), so the first frame of a
  long file reads without the rest.
- The PDB writer: `pdb::write` and `write_to` write a structure or set, one
  `MODEL` per geometry, and return a `WriteReport`; what PDB cannot hold fails
  (`PdbWriteErrorKind`) unless `PdbWriteOptions` omits it.
- `MmcifWriteOptions::with_implicit_hydrogens`, like PDB's, omits fixed
  implicit-hydrogen counts, so XYZ interpretations export.
- `MmcifWriteOptions::with_chemistry`, like PDB's, omits represented stereo,
  radicals, atom maps, isotopes mmCIF cannot name, and zero-order bonds. The
  default still fails. Under `Omit`, the `WriteReport` counts each kind, so a
  3D ligand with stereocenters writes, and its coordinates still define its
  stereo.
- `PdbWriteOptions::with_chain_ids(PdbChainIdPolicy::SegmentId)` writes chain
  identifiers of up to four characters as segment identifiers.
- The PDB writer states metal coordination as `LINK` records
  (`PdbSource::with_provenance`, `WriteOmission::Coordination`).
- `diagnostics::Cancellation` (`from_flag`, `check`) cancels mmCIF and PDB
  interpretation (`DiagnosticKind::Cancelled`), and tautomer and resonance
  enumeration, minimization and trajectory indexing through their options.
- `MmcifBlockSource::with_block_name` names a data block; duplicate names fail
  with `MmcifWriteErrorKind::DuplicateBlockName`.
- `XyzWriter::report` and `FileTrajectoryWriter::report` list what XYZ leaves
  out, and `XyzWriteOptions::cell` omits cells; `WriteOmission` gains
  `FormalCharges` and `AtomSites`, `WriteReport` `is_empty` and `FromIterator`.
- `MoleculeImager::image_onto` and `structure::periodic::image_onto` image each
  molecule of a frame nearest a reference structure.
- `structure::periodic::make_structure_whole`, `image_structure`, and
  `image_structure_onto` make one structure's molecules whole and image them,
  through the plan and `PeriodicError` of the set operations.
- `IndexedFileTrajectoryReader::to_frame_index` exports a `TrajectoryFrameIndex`
  (with `times`, `steps`, `to_bytes`), a cache of the scan:
  `open_indexed_trajectory` given the index's bytes by
  `TrajectoryOpenOptions::with_frame_index` opens a file without scanning it, and scans it instead when the index is damaged, of
  another version, or of other content. The open report notes
  `TrajectoryOpenNote::IndexImported` or `IndexVerified`.
- `open_indexed_trajectory` reports and cancels the scan through
  `IndexedOpenOptions` (`TrajectoryIoErrorKind::Cancelled`).
- `TrajectoryFileFingerprint` (`of_path`, `matches_path`, `same_content`,
  `is_prefix_of_path`, `Display`/`FromStr`) identifies a file, and
  `TrajectoryFrameIndex::prefix_fingerprint` its first frames. Its sampling
  and its 56-byte encoding are version 1, frozen from 1.0
  (`docs/trajectory-fingerprint.md`), pinned by a fixture of fixed inputs.
- Files still being written: `TrajectoryOpenOptions::with_growing`,
  `IndexedFileTrajectoryReader::refresh`, `TrajectoryIoErrorKind::Incomplete`;
  indexes open grown files, and `TrajectoryWriter::flush` leaves complete files.
- `kekule_traj::io::append_trajectory` continues a trajectory after a restart, keeping
  the frames `KeepFrames` selects (`TrajectoryAppendReport`), for XTC, TRR,
  DCD, and XYZ.
- Trajectory writers' `geometry_metadata`, `properties`, and `cell` policies
  omit and report state a format cannot carry (`DcdWriter::report`,
  `TrrWriter::report`, `XtcWriter::report`,
  `TrajectoryWriteOptions::with_geometry_metadata`), through the one check
  every writer shares.
- `FrameTimingPolicy::Number` numbers XTC and TRR frames without time or step,
  `frame_interval` apart (`with_frame_timing`, `with_frame_interval`), and puts
  DCD frames on the header's step sequence.
- `math::PeriodicCell::from_parameters` and `to_parameters` convert a cell to
  and from `CellParameters`, its lengths and angles.
- A `PeriodicCell` has an origin, the corner its vectors start from
  (`with_origin`, `origin`, `is_at_coordinate_origin`, `center`,
  `transformed`; `PeriodicCellError::NonFiniteOrigin`), and
  `Lattice::fractional_point` measures a point from it. The native format
  stores it as a trailing `GEOM` field, absent for a cell at the coordinate
  origin, so such files keep their bytes. Writers of other formats omit it
  and report `GeometryField::CellOrigin`.
- `create_trajectory_stream_writer` writes into any `Write + Seek` stream, and
  `TrajectoryStreamWriter::finish` finalizes and returns it.
- `dssp::DsspPlan` prepares DSSP once per topology layout.
- `diagnostics::Progress::items` counts whole items beside an operation's
  unit: indexing a trajectory (`open_indexed_trajectory`,
  `append_trajectory`) counts bytes and reports the frames indexed so far as
  items.
- `RmsfAccumulator::merge`, `ContactOccupancyAccumulator::merge`, and
  `GroupContactOccupancyAccumulator::merge` combine partial accumulators
  (`ObservationError::MergeMismatch`); the accumulators are `Clone`.
- `GroupContactOccupancyAccumulator` gives the contact occupancy of pairs of
  atom groups, such as a pocket's residues against a ligand.
- `AtomCorrespondence::from_labels` pairs atoms of two structures by chain,
  residue, insertion code, and atom name (`LabelScheme`, `LabelCorrespondence`,
  `AlignmentError::AmbiguousLabels`);
  `LabelCorrespondence::paired_residue_count` and `mismatched_residue_count`
  count the paired residues and those whose names differ, so a caller can
  refuse labels shared by different proteins.
- `AtomCorrespondence::from_sequence` pairs atoms of two proteins numbered
  differently: it aligns the sequences of one polymer chain on each side,
  the best-scoring pair, and pairs atom names within aligned residues
  (`SequenceCorrespondence`, `AlignmentError::NoPolymerChain`).
- `alignment::fit_pruned` fits, leaves out the pairs beyond a cutoff (2 Å by
  default), at most a tenth per round, and fits again until none is, as
  ChimeraX's `matchmaker` does (`PruningOptions`, `PrunedAlignment`,
  `AlignmentError::InvalidPruningCutoff`).
- Builder geometry on `build::placement::Placement`, a `TopologyEditor`
  draft with its positions (`placement::start`, `placement::finish`):
  `add_hydrogens`, `remove_hydrogens`, `atom_domains`, `free_directions`,
  `attach_atom`, `place_atom`, and `rename_atom`; and `ideal_bond_length`.
- `build::fragments` has 49 ring and group fragments that
  `Placement::attach_fragment` and `place_fragment` add, naming ring atoms by
  IUPAC locant (`Fragment::locant`).
- `Placement::invert_stereocenter` swaps the two smallest branches of a
  center outside a ring, and `Placement::flip_double_bond` turns the
  smaller side of a double bond, each by a half turn, so the configuration
  inverts without mirroring anything else; stored stereo at the focus is
  inverted too. `PlacementError` gains `NoMovableBranches`, `NotDoubleBond`,
  and `RingBond`.
- `Placement::fuse_fragment` fuses a ring fragment onto a bond through
  its `Fragment::fusion_bond`, so benzene on benzene gives naphthalene; it
  reports the new atoms in a `FusedFragment`.
- Builder valences (`build::placement`): `builder_charges`,
  `builder_valences`, and `builder_hydrogen_count` give the states a builder
  makes per element and charge and the hydrogens they take beside an atom's
  other bonds; `BuilderValenceError` names a state outside them.
- `Placement::settle_atoms` gives edited atoms their builder hydrogen
  count, adding and deleting hydrogens and keeping those that stay, places
  all of an atom's hydrogens at ideal positions, turns the smaller side of
  an atom's two neighbors to its shape's angle, and fits the whole shape of
  an atom with three or more, so a sulfur or phosphorus that grows
  hypervalent becomes a seesaw, trigonal bipyramid, or octahedron; beside
  neighbors a ring holds off the shape, the others and the hydrogens take
  the clearest directions (`SettledAtomsReport`);
  `Placement::settle_bonds` gives bonds their ideal length by moving
  the smaller side (`SettledBondsReport`). Both report ring bonds and angles
  they leave. `PlacementError::BuilderValence` names an atom outside the
  builder's states. `Placement::settle_atoms_in_place` settles only
  the hydrogens, every other neighbor held where it stands, so a host can
  bond two molecules in place.
- `kekule-potentials`: `MinimizeOptions::with_scope` takes a
  `MinimizationScope` that fixes atoms and adds `PositionRestraint`s.
- `kekule_mm::openff`: `OpenffError::atoms` lists the atoms a failure
  concerns, and `NaglModel::elements` and `supports_element` give a charge
  model's elements.
- `kekule::interactions`: `find_interactions_within` and
  `find_interactions_between` find hydrogen bonds, salt bridges, π stacking,
  cation–π, halogen bonds, metal coordination, and hydrophobic contacts.
- `InteractionFeatures` classifies atoms once per layout, `InteractionCriteria`
  holds every threshold, and `HydrogenBondOccupancyAccumulator` gives
  hydrogen-bond occupancies; it fails on weights as the other weighted
  reductions do (`InteractionError::Observation`).
- One-letter codes in `kekule::sequence`: `residue_code`, `component_code`,
  `chain_sequences`, and `ResidueCode` (`CodeOrigin`, `parents`,
  `is_modified`), for monomers of a polymer; `ChainSequence::kind` says
  whether a chain is a peptide or a nucleic acid (`PolymerKind`).
- `sequence::align` aligns two chain sequences with affine gaps and free end
  gaps, by BLOSUM62 for two peptides and by match and mismatch otherwise
  (`SequenceAlignment`, `SequenceScoring`).
- `StructureProvenance::polymer_entities` lists mmCIF polymer
  entities (`PolymerEntity`); `Component::one_letter_code` and `parent_ids`
  read the dictionary.
- Biological assemblies: `StructureProvenance::assemblies` reads
  mmCIF and PDB assemblies (`assembly::Assembly`), and
  `Assembly::to_structure` builds one.
- `diagnostics::ErrorChain` writes an error and its sources as one message;
  `LimitExceeded::describe`, and `Display` for `BondOrder`,
  `ValenceViolation`, and other report and stereo types.
- Benchmarks of large interpretation, edits, clustering, pooled reads,
  weighted reductions, and selections over externally supplied entries.
- `clustering::Clustering` holds an optional cluster per geometry and a
  representative per cluster (`new`, `cluster_of`, `members`,
  `representative`, `sizes`, `select`, `geometries_of`). With log weights, it
  gives each cluster's exact population among the clusters
  (`log_populations`).
- `Perception::warnings` reports perception that succeeded incompletely: `PerceptionWarning::RingBasisFallback`
  when the smallest-ring search stopped and depth-first cycles became the ring
  set, which aromaticity then reads.
- The bundled components include the ions `LI`, `RB`, `CS`, `SR`, `BA`,
  `AL`, and `F`, so PDB and mmCIF ions without a charge column read as
  Li+, Rb+, Cs+, Sr2+, Ba2+, Al3+, and F-.
- `components::ComponentDictionary` opens a file of the complete Chemical
  Component Dictionary and its Protonation Variants Companion Dictionary,
  about 52 MB, and reads single entries when they are asked for
  (`ComponentDictionaryEntry`: the template, `ComponentDetails`, and the
  companion's variants). `ConnectivityOptions`, `MmcifWriteOptions`, and
  `PdbWriteOptions` take one with `with_dictionary`: residues that neither
  the caller's library, the bundle, nor a force field has a template for
  take the dictionary's, with its bond orders and charges. The file is
  not part of the crate: `cargo run --release -p kekule --example
  component_dictionary` builds it from the wwPDB's files,
  `ComponentDictionaryWriter` writes one of any templates, and
  [docs/component-dictionary.md](docs/component-dictionary.md) specifies the
  format and says how to ship it.
- `components::DictionaryCharges` holds the formal charges of the complete
  Chemical Component Dictionary (entries modified up to 2026-11-13): every
  component with a charged atom or one whose charge it states as unknown,
  3,972 of 52,190 (`data/components/charges.tsv`, 462 KB, generated by
  `tools/components/charges.py`). PDB and mmCIF residues of a component
  without a template take these charges where neither the source nor a
  bonded hydrogen states one, and report it: tris without hydrogens is the
  ammonium, Pt is +2. Bonds still come from the file or distances. A residue
  with an atom the entry does not name is reported and takes none; an
  unknown charge is read as 0 and reported, and a charge the atom's bonds
  cannot hold does not apply. Without hydrogens and with stated bond orders,
  the neutral acid hydroxyls of such a residue take their pH 7 state, as in
  a templated one.
- PDB and mmCIF readers report a hydrogen with more than one bond, as when
  its name places it on one atom and a record bonds it to another.
- PDB and mmCIF readers leave out a template bond to a hydrogen that lies
  beyond bonding distance of its other atom and within bonding distance of
  another heavy atom of its residue, and report it. The hydrogen is
  attached as one no bond source names. An isoleucine `HG12` renamed `H2`
  was bonded to the `N` 3.9 Å away, which became +1.
- `UnrepresentableStereoReason` implements `Display` with sentences for
  users. Molfile issues name atoms and bonds by source line, and XYZ issues
  number atoms from 1 in file order. A Molfile issue of separated charges
  names the acceptor's line too.
- `stereo::coordinates::state_coordinate_stereo` restates a molecule's
  stored stereo as coordinates show it, keeping every assertion and enhanced
  stereo group: an ungrouped or absolute element they contradict is
  inverted, a relative group's members invert together, and each focus left
  unasserted that they define gains an ungrouped element.
  `CoordinateStereoStatement` lists the inverted and created elements and the
  relative groups whose relationship the coordinates contradict, which stay
  as stored.
- `Component::interpret` builds a Chemical Component Dictionary entry, such
  as a downloaded `<ID>.cif`, as a structure: one molecule in one residue
  named by the component, with the dictionary's atom names, every atom it
  lists, bond orders, and metal coordination as dative bonds.
  `ComponentInterpretOptions::with_coordinates` chooses its ideal or model
  coordinates (`ComponentCoordinatePreference`), the ideal ones else the
  model ones by default. Stereo comes from those coordinates and is checked
  against the configurations the entry states; the
  `ComponentInterpretationReport` names the coordinates used
  (`ComponentCoordinates`) and its issues list atoms without ideal
  coordinates, unknown charges, charges the entry's own
  hydrogens contradict (heme's propionate oxygens), and each stereo
  mismatch.
- Components read the dictionary's ideal and model coordinates
  (`ComponentAtom::position`, `Component::has_coordinates`, a set flagged
  missing is not read), the model coordinates' source entry
  (`Component::model_coordinates_source`), and stated configurations
  (`ComponentAtom::stereo`, R or S, and `ComponentBond::stereo`, E or Z).
  The hydrogen the acid variants of `ASP` and `GLU` move has no
  coordinates.
  An unknown configuration or an invalid coordinate fails the read.

- `structure::validation::validate` reports what is wrong with a structure,
  or with the atoms of a selection and their surroundings, as a
  `ValidationReport` of typed `ValidationIssue`s: valences and charges outside
  the builder table (atoms of polymers only above every valence), bond lengths
  far from ideal, clashes, and angles far from the perceived shape's, worst
  first within each kind. `ValidationOptions` sets the thresholds (60 % of van
  der Waals radii, 75 % of covalent radii with a metal, 25 % of a bond's
  ideal length, 25°). Crystal structures stay quiet.
  `ValidationOptions::with_open_polymer_valences_reported` holds a polymer's
  atoms to the table's valences like every other atom, for a structure meant
  to be complete, such as the output of a preparation: it reports a chain
  end left open at a break. Implicit hydrogens still count toward a
  valence. It is off by default.
  `ValidationOptions::with_hydrogen_bond_allowance` lets a hydrogen-bond
  donor (a hydrogen on nitrogen, oxygen, or sulfur, or that atom) and an
  acceptor (an oxygen, or a nitrogen without hydrogens, with a lone pair
  that takes a site of its shape) come that much closer before they clash,
  as MolProbity's Probe allows 0.6 Å (Word et al. 1999), so a water's
  1.55 Å hydrogen bond to a carboxylate is not a clash. It is off by
  default; `ValidationOption::HydrogenBondAllowance` names an invalid one.
- `build::placement::atom_domains` perceives a topology atom's
  `AtomDomains` without a draft, reading only the atom and its neighbors;
  `AtomDomains::domain_count` gives the domain count.
- `structure::measure::NeighborSearch` bins a structure's atoms once for
  searches within a cutoff: the atoms near a point and every close pair.
- `Element::is_metal` classifies metals as Kekule reads coordination.
- PDB and mmCIF readers report a linking atom whose neighbour the chain's
  sequence lists but the model lacks, as for an expression tag or a
  disordered loop, apart from a neighbour placed beyond bonding distance.
- A `SourceResidueId` keyed in the label namespace, an mmCIF residue or a
  PDB residue that `SEQRES` places, carries the chain and number its authors
  give it (`SourceResidueId::author_id`, `with_author_id`), and issues
  name the residue by them:
  `author residue "113" of chain "A"` in place of `residue 21`. Equality and
  order ignore the name. Native files keep the names in a trailing field of
  the report.
- `kekule_mm::uff`: Universal Force Field atom typing and parameters
  (`parameterize`, `UffParameters`, `UffAtomType`, `UffBond`, `UffAngle`,
  `UffTorsion`, `UffInversion`), following RDKit Release_2026_03_3 rule for
  rule, with its departures documented. An atom whose label the table lacks,
  such as the zinc of `C[Zn]C`, the sulfur of SF6 or a free metal ion, takes
  a row of its element, and `UffParameters::approximated_atoms` lists those
  with bonds. Transition metals, halogens and noble gases with several
  neighbors, and centers with equatorial lone pairs such as the sulfur of SF4,
  take their angles from their coordination geometry where UFF's type is made
  for another one: PtCl4(2-) is square planar and perchlorate tetrahedral.
  Bismuth's inversion has a gradient at its minimum. Lawrencium types to its
  row, `Lr6+3`. `UffError` names the molecule and every atom a
  failure concerns.
- `perception::hybridization::atom_hybridizations` assigns every atom its
  `Hybridization` (s through sp3d2, or unspecified) by RDKit's
  `setHybridization`, from perceived
  conjugation and implicit or explicit hydrogens, without installing a
  section. `AtomHybridizations` holds the values in dense atom order (`atom`,
  `iter`, `as_slice`, `len`). A dative bond's metal endpoint accepts it.
  Its `PerceptionError` names missing conjugation, an unknown hydrogen count,
  or a dative bond between two metals or two non-metals
  (`UndirectedDativeBond`), whose acceptor the model cannot tell. Radicals
  are read as represented. UFF types with it.
- The `kekule-mm` crate: classical molecular-mechanics systems and their
  energies and gradients. `MmSystem::builder(topology)` takes harmonic bonds
  and angles, cosine-expansion angles (`CosineAngle`, `CosineAngleForm`,
  with RDKit's collapse penalty for the periodic forms), periodic proper and
  improper torsions (`PeriodicTorsion` of `FourierTerm`s), inversions,
  Lennard-Jones parameters with `SigmaMixing` and an optional `VdwCutoff`,
  charges, exclusions, `ScaledPair`s, `DistanceConstraint`s and masses
  (standard atomic weights by default), all in fixed units on dense
  `TopologyAtomIndex`es, and validates them into an immutable system that
  exporters can read. `MmSystem::with_charges` replaces the charges of a
  system with electrostatics. `MmPotential::new(system)` evaluates it as a
  `Potential`, with `evaluate_components`; its components are bonds,
  angles, proper torsions, improper torsions and van der Waals, plus
  electrostatics only for a system with charges, and it ignores constraints
  and masses. `MmSystemError` and `MmParameter` name what is invalid;
  `diagnostics::Countable::Mass` counts masses.
- `UffParameters::to_mm_system` lowers UFF parameters to an `MmSystem`, so
  `MmPotential` evaluates UFF energies, components and exact gradients
  with RDKit's van der Waals cutoff and no electrostatics. Lowering keeps the
  order of the bonds, angles, torsions and inversions, and a parameter that
  is not finite fails it with `MmSystemError::InvalidParameter`.
- `charges` module: a partial-charge contract for any charge model.
  `charges::assign(&model, topology)` runs a `ChargeModel` (`name`, and
  `charge` of one `Molecule<'_>` into `MoleculeCharges`) once per unique
  molecule and returns `PartialCharges`: one charge per atom of a shared
  topology in atom order (`charges`, `atom`, `origins`, `origin`), checked
  to be finite and to sum, per molecule, to its formal charge within
  `CHARGE_SUM_TOLERANCE` (1e-6 e), never rescaled, with one `ChargeOrigin`
  per molecule (its `ChargeModelName`, a `model_id` that tells apart models
  sharing that name, set by `with_model_id`, and an optional `ChargeDetail`
  read back with `detail::<T>()`). `charges::assign_molecule` charges and
  checks one molecule. `ChargeError` names the count, non-finite atom,
  molecule sum, or the molecule a model refused (`Model`, with the model's
  error as source; `ChargeError::model` builds one naming no molecule);
  `PartialCharges::from_values` and `from_molecules`, with one origin per
  molecule, run the same checks on charges from elsewhere. A model that
  transfers charge between molecules fails the per-molecule sum.
  `diagnostics::Countable::ChargeOrigin` counts origins.
- `charges::FormalCharges` (`kekule.formal`) and `charges::Gasteiger`
  (`kekule.gasteiger`): Gasteiger-Marsili charges ported from RDKit
  Release_2026_03_3's `computeGasteigerCharges` and its parameter table,
  with 12 iterations by default (`GasteigerOptions::with_iterations`).
  `gasteiger_charges(&molecule, options)` gives the charges of a perceived
  molecule's atoms and implicit hydrogens (`GasteigerCharges`). An atom with
  no parameters fails with `ChargeModelError::Unparameterized`, where RDKit
  substitutes its all-zero row and so gives bonded atoms non-finite
  charges; a lone ion without parameters keeps its formal charge, as in
  RDKit. The model rejects implicit hydrogens. As in RDKit, an atom that
  formal-charge sharing reaches twice breaks charge conservation, which
  `assign` reports as `ChargeError::Sum`.
  `LICENSE-RDKit` credits the port.
- `charges::EeqGraph` (`kekule.eeq_graph`): electronegativity equilibration
  over the bond graph for hydrogen to lawrencium. It takes the equations and
  the published parameters of the EEQ model of Caldeweyher et al. (2019), with
  shortest-path lengths for distances and the number of neighbours for the
  coordination number, so it needs no coordinates, and resonance forms do not
  matter. `ChargeModelError`, the one error of the Gasteiger and EEQ-graph
  models, names atoms without parameters, atoms with implicit hydrogens,
  and a molecule whose energy has no minimum, as a large metal oxide
  cluster's.
- The `kekule-nagl` crate: native OpenFF NAGL charges, moved out of
  `kekule-openff`. `NaglModel` (`load`, `ash` with the default `ash`
  feature, `identity`, `elements`, `supports_element`, `assign_charges`)
  returns `NaglCharges` (`charges`, `source`, `model`, `origin`), with
  `NaglSource` saying whether the lookup table or inference supplied them,
  and implements `kekule::charges::ChargeModel` as `openff.nagl`, one
  molecule at a time. Every `openff.nagl` origin carries the model's file
  name without `.pt` as its `model_id` and a `NaglOrigin` (the
  `ModelIdentity` and the `NaglSource`) as its detail. `NaglError` and
  `NaglErrorKind` keep the messages of the former `kekule_openff::Error`;
  `ModelIdentity::new` is public. Charges are bit-identical to those of
  `kekule-openff` 0.4. NAGL prepares its molecules with
  `perception::prepare`.
- `kekule_mm::openff`: `ParameterizedTopology::to_partial_charges` returns
  the charges as checked `kekule::charges::PartialCharges`, each molecule's
  origin named `openff.library` with a `LibraryCharges` detail, or the
  origin the charge model gave, such as `openff.nagl` with the
  `kekule_nagl::NaglOrigin` that `kekule-nagl` gives.
- `kekule-mm`: `MmSystem::with_electrostatics(charges)` adds vacuum Coulomb
  electrostatics to a system built without charges, keeping its exclusions
  and scaled pairs; `MmSystemError::ElectrostaticsPresent` refuses a system
  that has charges. UFF with, for example, EEQ-graph or Gasteiger charges is then the
  caller's choice, validated against no reference: RDKit's UFF has no
  electrostatics.
- The `kekule-solvation` crate: the ALPB implicit-water model as a `Potential`
  to add to a force field in a `Sum`. `AlpbPotential::new(&charges,
  &parameters, options)` takes checked `kekule::charges::PartialCharges` and
  types atoms from the molecular graph; `evaluate_components` gives each
  component's gradient. `AlpbParameters::ash()` is fitted for the charges of
  the Ash NAGL model, `eeq_graph()`, less accurate, for those of `EeqGraph`,
  and `from_json` reads a set fitted for another one. Charges of another model
  than the parameters' are a `SolvationErrorKind::ChargeModel`, unless
  `AlpbOptions::with_any_charge_model` accepts them. The check compares the
  parameters' `charge_model` with the origin's `model_id`, or its model name
  without one, so the crate does not depend on `kekule-nagl`. The parameter
  sets are licensed CC BY-SA 4.0; `AlpbParameters::license` gives its notice.
  The crate fails with one error, `SolvationError`, whose `kind()` is a
  `#[non_exhaustive]` `SolvationErrorKind`.
- `kekule-solvation`: `GbsaPotential::new(&charges)`, plain OBC2 GBSA with the
  ACE surface term, as OpenMM evaluates it, for elements and charge models
  that no ALPB set covers. It takes charges of any model and every element up
  to einsteinium but promethium. Elements without an mbondi2 radius have
  Bondi's or Alvarez's, and `approximated_atoms` lists their atoms. It is
  approximate; ALPB stays the better choice for the molecules its sets cover.
- `kekule-potentials`: `ComponentEvaluation` is exported at the crate root.
- `kekule-potentials`: the evaluation contract is open to potentials in
  other crates, such as implicit solvent models.
  - `Sum::builder(topology).with_part(label, potential).build()` adds
    potentials of one topology layout into one `Potential`. An undecomposed
    part becomes one component keyed by its label; a decomposed part keeps
    its keys, or is keyed `<label>.<key>` with
    `SumBuilder::with_prefixed_components`. `Sum::energy` asks each part only
    for its energy, and the first failing part fails the sum. `SumError`
    names an empty sum, a repeated label or component, a part of another
    topology layout, and a part whose prefixed keys are not valid
    (`SumError::Key { part, error }`). `with_part` takes any
    `Potential + 'static` by value; pass an `Arc` to share one.
  - `Potential::evaluate_into(structure, &mut Workspace)` writes the gradient
    into a caller-owned `Workspace`, which keeps its allocations, a
    potential's typed scratch (`Workspace::scratch`), and one child workspace
    per part of a composite (`Workspace::part`) between evaluations.
    `Workspace::begin_split` lends the gradient buffer, the scratch, and the
    child workspaces at once (`WorkspaceParts`, `PartWorkspaces`), so a
    potential reads its scratch or its parts' gradients while it writes its
    own. Results never depend on what a workspace held before. The default
    calls `evaluate` and rejects a gradient of another atom count;
    `kekule_mm::MmPotential` and `Sum` accumulate in place,
    and `minimize` reuses one workspace for every evaluation, with unchanged
    results.
  - `Potential::component_keys` lists the components of every energy the
    potential returns, by default none.
  - `Arc<P>` and `Box<P>` are potentials, forwarding every method.
  - `EnergyComponent::new(key, energy)` and
    `ComponentEvaluation::new(structure, key, energy, gradient)` are public;
    `EvaluationError::UndeclaredComponents` names a sum's part that breaks
    its declared keys.
- The `small.uff` benchmark task compares UFF van der Waals and bond-stretch
  parameters, bonded and van der Waals energies, and gradients with RDKit.
- PDB and mmCIF readers read a residue without alternate locations that
  names several atoms alike, as converters that name atoms by element write
  ligands, with each record an atom of its own, and report it. `CONECT`
  records still bond
  such atoms by serial number. With alternate locations a repeated name still
  fails, now naming the residue as other messages do. A residue named like a
  template that names a repeated atom fits no template, so it still needs
  connection records for every heavy atom. The PDB and mmCIF writers still
  refuse repeated names.
- The mmCIF reader reads an atom site that states no chain in a blank chain,
  as the PDB reader does, and reports it.
- The property units `Hartree` (CODATA 2018), `Electronvolt` and `Debye`.
  The two energies are molecular, as `Joule` is: they convert to each other,
  not to kJ/mol.
  Native files and SDF data fields keep their symbols
  (`hartree`, `eV`, `D`).
- `math::RigidTransform::compose` and `inverse`. `a.compose(b)` applies `b`
  first, as `Matrix3::multiply` does. A composed rotation is orthonormal to
  machine precision, so chains of any length stay rigid; both fail with
  `RigidTransformError::NonFinite` when the translation overflows.
- `AssemblyStructure::correspondence` gives the source atom and the copy of
  every atom of an assembly (`assembly::AssemblyCorrespondence`), and
  each `AssemblyCopy` its generator and `AssemblyOperation`.
  `AssemblyStructure::into_parts` returns the structure, the report, and the
  correspondence.
- `stereo::cip::assign_rankable_cip_descriptors` installs the CIP
  descriptors that can be ranked and reports the other elements, with the
  reason, in `CipAssignmentReport::unranked`. An element whose ranking rests
  on the unknown descriptor of an unranked one is reported too, so every
  descriptor installed is the one a complete assignment gives.
  `assign_cip_descriptors` still installs all or nothing.
  `CipAssignmentFailure::element` gives the element of a failure.
- One convention for the text names of enums that applications show or store:
  `ALL`, `name()`, a `Display` that writes the name, and a `FromStr` that
  reads it and fails with the new `diagnostics::UnknownName`. `BondOrder`,
  `StereoDescriptor`, `Hybridization`, `MoleculeClass`, `ResidueClass`,
  `InteractionKind`, `InteractionRole`, and `TrajectoryFormat` have all
  four; the texts that existed are unchanged, and
  the classes take the words of the selection language.
- `TopologyEditor::normalize_pnictogens` separates the charges of neutral
  nitrogen and phosphorus drawn with five bonds, as RDKit's sanitization
  does. `kekule-nagl` and the force fields of `kekule-mm` share it, and its
  `topology::RepeatedSeparation` states their one difference: whether the
  nitrogen of `O=N#N` is separated twice, as RDKit does, or once.

### Changed

- The rustdoc of every crate is revised: text that described perception as
  part of a topology is corrected, missing `# Errors` sections are added, and
  the long rules of `settle_atoms`, `fuse_fragment`, `atom_hybridizations`,
  `detect_stereo_candidates`, and the PDB and mmCIF writers are in their
  module's documentation.
- **Breaking:** `measure::distance`, `angle` and `dihedral` measure any
  atoms without a connectivity argument: `measure::distance(&structure, a,
  b)`. `distance_with`, `angle_with` and `dihedral_with` take the
  `ConnectivityCheck`.
- **Breaking:** `Molecule::atoms` and `bonds`, `ResidueView::atoms` and
  `UniqueMember::atoms` are `atom_indices` and `bond_indices`, as on
  `Topology`, where `atoms()` yields each index with its atom.
- **Breaking:** `mmcif::write` takes arrays, `Vec`s, slices and mapped
  iterators of blocks, or one block; collect other iterators into a `Vec`.
- The SMARTS dialect notes name the current matching calls.
- `Structure::appended` takes one structure (`&water`, or a view) or a
  list (`[&ligand, &water]`, `&structures`); the slice of views it took
  before still works.
- **Breaking:** Selections by condition are methods of `Topology`, one per
  level: `select_atoms(|index, atom| …)`, `select_residues(|residue| …)`,
  `select_chains(|chain| …)` and `select_molecules(|molecule| …)`. They
  replace `AtomSelection::from_predicate`, `for_elements`, `for_residues`,
  `for_residue_classes`, `for_chains`, `for_chain_label`, `for_molecules`,
  `for_molecule_classes`, `for_label_atom_names` and
  `for_author_atom_names`: write
  `topology.select_residues(|residue| residue.name() == "HIS")` or
  `topology.select_chains(|chain| chain.author_id() == Some("A"))`.
  `AtomSelection::all`, `empty`, `from_atoms`, `from_sorted_indices`,
  `from_mask`, `filter` and the set operations stay.
- **Breaking:** Structure writers (Molfile, SDF, PDB, mmCIF, XYZ) leave
  out occupancies, B factors, times, and MD steps they cannot carry by
  default and report each, so a ligand cut from a PDB entry writes as SDF and
  a trajectory frame writes as PDB. The new `annotations` option of
  `MolfileWriteOptions`, `PdbWriteOptions`, `MmcifWriteOptions` and
  `XyzWriteOptions` (and `StatePolicies::annotations`) refuses them again;
  `geometry_metadata` now covers velocities and forces alone. Trajectory
  writers are unchanged.
- **Breaking:** The properties of a written topology follow the writers'
  `properties` policy instead of being dropped silently: by default Molfile,
  SDF, PDB, mmCIF and XYZ fail on them, and omitting them reports
  `GeometryField::TopologyProperties`.
- Write failures for content a format cannot carry end with "Allow omitting
  it to write the rest." (or "them"), and `Topology::chain_by_author_id`
  explains, when several chains match, that a protein and the ligands and
  waters beside it can share an author ID, and points to the label ID.
- Cloning a `Topology` is cheap: clones share their graph, hierarchy,
  properties, and connected components, and a property edit copies only the
  properties of the clone it changes (cloning 1AKE fell from 1.2 ms to
  under 0.1 µs). `Arc<Topology>` converts from `&Topology`, so every call
  that takes `impl Into<Arc<Topology>>`, such as `Structure::new`,
  `AtomSelection::all` and `SelectionExpr::evaluate`, accepts `&topology`.
- **Breaking:** The selection language refuses text that other tools read
  differently instead of picking one reading. A bare value with a comma
  (`resname ALA, GLY`) is a parse error, since values are separated by
  spaces; quote a value that contains a comma. A range whose start lies
  above its end (`resid 30-10`) is a parse error instead of matching
  nothing; a property range is refused only where it reads backwards both
  as numbers and as text, since a property column of text orders as text. The operand of `within … of`, `byres`, `bychain`, `bymolecule`,
  `same … as` or `bonded to` that is not in parentheses and is followed by
  `and` or `or` is a parse error, since MDAnalysis and VMD let these
  operators reach across it: write `within 5 of (resname LIG) and not water`
  or `within 5 of (resname LIG and not water)`. Canonical printing puts such
  operands in parentheses.
- **Breaking:** In a bare value of `name`, `label_name`, `resname`, `chain`
  or `label_chain`, `*` matches any run of characters and `?` any one
  character, as in MDAnalysis: `name C*` selects atoms whose names start
  with `C`. Quoted values stay literal, so `name "C1*"` matches only the
  atom name `C1*`.
- **Breaking:** `hydrogens::add_hydrogens`, `add_hydrogens_with` and
  `remove_hydrogens` take `&Topology` and return `topology::Rewrite`, the new
  topology with its `EditMap` and the report, instead of changing their input.
  Replace `add_hydrogens(&mut topology, &perception)?` with
  `topology = add_hydrogens(&topology, &perception)?.topology`.
  `RemoveHydrogensReport::edit_map` is `Rewrite::edit_map`;
  `Placement::remove_hydrogens` leaves draft indices as they are, so its report
  has no map.
- **Breaking:** `Potential::energy`, `evaluate` and `evaluate_into` take
  `&dyn AsStructureView`: pass `&structure`, or `&view` for a view.
  `Potential::compute` and `compute_energy`, which implementors write, still
  take a `StructureView`.
- **Breaking:** Author and label identifiers have one name each.
  `residue_by_author`, `residue_by_label`, `chain_by_author` and
  `chain_by_label` of `Topology` and `ChainView` are `residue_by_author_id`,
  `residue_by_label_id`, `chain_by_author_id` and `chain_by_label_id`.
  `author_sequence_id` and `label_sequence_id` of `DsspResidueSource` and of
  the atoms of a structure's provenance are `author_seq_id` and `label_seq_id`,
  as on `ResidueView`. `AtomProvenance` also has `label_comp_id`,
  `author_comp_id`, `chain_label_id` and `chain_author_id` in place of
  `label_component_id`, `auth_component_id`, `label_asym_id` and
  `auth_asym_id`. `PolymerEntityInstance::author_chain_id` is
  `chain_author_id`.
- **Breaking:** `Structure` equality compares the content of the topologies and
  no longer requires a shared layout, so a structure read back from a file
  equals the one written. `Topology::shares_layout` still tells whether
  indices carry over.
- **Breaking:** A property key is any string. `properties::PropertyKey`,
  `MAX_PROPERTY_KEY_LEN`, and `EditErrorKind::InvalidPropertyKey` are gone;
  tables, owner properties, and set columns are keyed by `String` in
  byte-wise order, inserts take `impl Into<String>`, lookups take `&str`,
  and `PropertyTypeMismatch` and `SetPropertyTypeMismatch` hold the key as a
  `String`. A writer whose format cannot carry a key fails when it writes
  it: SDF refuses a key that is no data field name (empty, padded, or with
  an angle bracket or line break), naming the key, unless the `properties`
  policy omits it.
- **Breaking:** SDF has no unit fields. A `<name>.unit` field is a data
  field like any other: `sdf::structure_set` reads it as its own property,
  and SDF writes no unit field for a real property.
- **Breaking:** Native format version 3 drops the unit of real property
  values and columns, and stores any string as a key. Version 3 is the
  oldest the reader reads: a version 2 file is refused as no longer read.
- **Breaking:** In the selection language, a property key that is no bare
  word is quoted (`property "partial charge" < 0`), and the canonical text
  quotes every key that is no identifier. A unit after a property value,
  such as `property q < -0.5 e`, is a parse error: a property number is in
  the property's own unit. `within` keeps its length units.
- The crates use Rust edition 2024. The minimum supported Rust version stays
  1.89.
- **Breaking:** `charges::ChargeModel` and `select::SelectionResolver` are
  `Send + Sync`, so one model or resolver serves several threads.
- `AtomIndex`, `BondIndex`, `ResidueIndex`, `ChainIndex` and the other
  identifiers convert from a position with `TryFrom<usize>`.
- **Breaking:** Helpers that only the workspace's crates share left the
  documented API: the `rdkit_*` functions of `molecule::valence_model`,
  `xyz::frame`, `hydrogens::removable_hydrogen` and `stereo_hydrogen_*`, and
  the stereo recheck of `TopologyEditor`.
- **Breaking:** An operation that rewrites a topology and reports what it did
  returns `topology::Rewrite { topology, edit_map, report }` instead of a
  tuple: `cleanup_stereo`, `materialize_coordinate_stereo`,
  `state_coordinate_stereo`, `assign_bond_orders` and
  `assign_listed_bond_orders`. `Tautomer::edit_map`, an `EditMap`, replaces
  `Tautomer::atom_map`.
- **Breaking:** Coordinate functions take a structure or a view:
  `measure::distance(&structure, a, b, check)`, `alignment::fit(&moving, &reference,
  &atoms)`, `validate(&structure)`, `minimize(&potential, &structure)`. The scope of
  an RMSD between two structures is a tuple, `rmsd((&moving, &reference),
  &atoms)`; `alignment::Pair` is gone.
- `Structure::geometry` borrows a structure's geometry.
- **Breaking:** `StructureView::geometry` was `StructureView::payload`.
- **Breaking:** `TopologyEditor::add_residue`, `add_residue_before` and
  `add_residue_after` take a residue name or `topology::ResidueLabels`
  instead of three optional arguments:
  `ResidueLabels::new("ALA").with_label_seq_id(1)`.
- **Breaking:** Everything the editor takes out is removed, not deleted:
  `remove_atom`, `remove_atoms`, `remove_bond`, `remove_bonds`,
  `remove_residue` and `remove_chain` were `delete_*`.
- **Breaking:** What returns an `AtomIndex` or `BondIndex` is named for it:
  `atom_indices`, `bond_indices`, `RingSet::ring_atom_indices` and
  `ring_bond_indices` were `*_ids`.
- **Breaking:** `AltLocPolicy` is the one choice of an alternate location;
  `AltLocPreference` and `AltLocPolicy::Configured` are gone. The read options'
  `altlocs`, formerly `altloc_policy`, is an `AltLocSelection`, which a policy
  converts into; its `policy` was `default_preference`.
- **Breaking:** `SmilesSource`, `MolfileSource`, `PdbSource`, `XyzSource` and
  `MmcifBlockSource` are set through `with_*` methods, such as
  `SmilesSource::topology(&topology).with_name("ethanol")`, not fields.
- **Breaking:** `AtomSelection::for_chain_label` fails when no chain has the
  label, instead of selecting nothing.
- **Breaking:** Perception is one value and one step. The operations that took
  a `Perceived` take the topology and its perception and check that they
  belong together: `molecular_formula(&topology, &perception)`,
  `average_mass`, `monoisotopic_mass`, `canonical_atom_ranking` (now a
  `Result`), `atom_hybridizations`, `gasteiger_charges` and
  `enumerate_resonance`. `SmilesSource` converts from
  `(&topology, &perception)`, so write
  `smiles::write((&topology, &perception))`. `perception::Perceived` is no
  longer public API.
- **Breaking:** `substructure::PreparedTarget` serves one molecule and whole
  systems: `PreparedTarget::new(&topology, &perception)?`. It searches each
  unique molecule once, as `PreparedTopologyTarget` did, which is gone.
  Matches of a query within one molecule come unique molecule by unique
  molecule, and the search bounds count per unique molecule. `QueryMatch`
  replaces `TopologyQueryMatch` and records the layout it was found in;
  `TaggedQuery::project` replaces `TopologyQueryMatch::tagged_atoms`.
  `selection_of_matches(topology, &matches)` replaces both former functions
  and fails for matches of another topology.
- **Breaking:** Functions with options have a short form. `name(..)` runs
  with the default options and `name_with(.., &options)` takes them, last and
  by reference: `mmcif::parse(text)?.interpret()?`,
  `alignment::fit(moving, reference, &atoms)`, `sdf::write(records)`,
  `smiles::write_with(&topology, &SmilesWriteOptions::isomeric())`. This
  covers the formats, trajectories, selections, alignment, clustering,
  interactions, DSSP, hydrogens, stereo, tautomers, standardization, charges,
  matching and minimization, and constructors such as `XtcReader::new` and
  `new_with`. Drop a `Default::default()` argument; otherwise add `_with` and
  a `&`. Steps of a larger operation, such as
  `perception::rings::perceive_rings`, and stream writers that must be told
  their format keep one form that takes `&options`. `Perception::new` is
  `Perception::perceive_with`. The trajectory codecs take
  `&TrajectoryOpenOptions` and `&TrajectoryWriteOptions`; pass a codec's own
  options as `&options.into()`.
- **Breaking:** `read(text)` returns the topology or structure itself in every
  format. `read_record` and `read_record_with` of `smiles`, `molfile`, `sdf`
  and `xyz` return what `read` did: the name, the issues and the rest of the
  record. `mmcif::read` and `pdb::read` are new and parse and interpret with
  the default options.
- **Breaking:** `parse_str` is `parse` in `mmcif`, `pdb` and `smarts`.
- **Breaking:** `smiles::write` returns the text alone and `smiles::write_to`
  returns nothing; their reports were always empty.
- Every `write_to` takes any `impl Write`, by value or by `&mut`, so
  `write_to(File::create(path)?, ..)` and a `&mut dyn Write` both work.
- **Breaking:** `LengthUnit` and `LabelScheme` take their texts from the
  shared `named_enum!`, so each gains `name`, `ALL` and `FromStr`;
  `LengthUnit::symbol` is now `LengthUnit::name`, with the same texts.
  kekule-traj uses kekule-core's `named_enum!` rather than a copy of its
  own.
- Fifty-two hidden helpers of kekule-core that no other crate calls are
  crate-private, and its hidden-item cap drops from 273 to 221.
- **Breaking:** `smiles::write` writes canonical SMILES by default
  (`SmilesWriteMode::Canonical` is the default mode); ask for the former
  default with `SmilesWriteOptions::ordinary()`. A source without a perception
  is perceived when the output needs it, so `smiles::write(&topology, ..)`
  works for rings, bracketed inferred hydrogens and stereo alike. A supplied
  perception that lacks valence fails for canonical output that needs
  inferred hydrogen counts.
- **Breaking:** `Perception::implicit_hydrogens` and
  `Perception::total_hydrogens` take the atom alone. A perception keeps the
  counts its topology states, so it can no longer answer for another
  topology.
- **Breaking:** `Bond::other_atom` returns `Option<AtomIndex>`, `None` for an
  atom the bond does not join.
- **Breaking:** `alignment::rmsd`, `fitted_rmsd` and `aligned_rmsd` over
  `Geometries` return `Vec<Length>`, as the pairwise forms return `Length`.
- **Breaking:** The library is five crates, each built only on the ones below
  it: `kekule-core` (topologies and their editor, molecules, the hierarchy,
  represented stereo, properties, selections, geometries, structures and
  sets, crystal symmetry), `kekule-chem` (perception, stereo, hydrogens,
  SMILES and SMARTS, tautomers, standardization, descriptors, charges),
  `kekule-io` (the file formats, format detection, components, provenance
  and assembly definitions), `kekule-analysis` (building, alignment,
  sequence alignment, clustering, DSSP, interactions, validation,
  selections) and `kekule-native` (the native format, and reading or writing
  a structure file by its name). In `kekule-io`, `formats` detects a file's
  format and `interpretation` holds the options and reports the mmCIF and
  PDB readers share; `kekule::formats` re-exports both, and
  `kekule_native::files` has `read_structure` and `write_structure`. `kekule`
  re-exports them under the paths it had, with `prelude`, and its `parallel`
  feature turns on theirs. Code that names items through `kekule::` paths
  compiles unchanged. `kekule-traj` depends on `kekule-core` and
  `kekule-io`, `kekule-potentials` on `kekule-core`, and `kekule-mm`,
  `kekule-solvation` and `kekule-nagl` on `kekule-core` and `kekule-chem`,
  instead of on `kekule`; their items name the same types. The hidden
  `kekule::error_type!` macro is `kekule_core::error_type!`.
- **Breaking:** `ValenceViolation` moved from `perception::valence` to
  `molecule::valence_model`, now a public module: the valence model of
  represented chemistry defines it, and every public item has one path.
- **Breaking:** `TopologyEditor::finish`, `validate`, and
  `take_pruned_stereo` no longer prune stereo that chemistry edits left
  non-stereogenic (a center an edit made degenerate, however far away, or a
  focus outside its valences); they prune only what the draft can no longer
  carry and trade a center's implicit hydrogen and lone pair. Call
  `stereo::cleanup::prune_ineligible_stereo(&mut editor)`, which removes and
  reports the rest, before `finish`. The editor's `stereo_recheck` gives
  the pending comparison (`topology::StereoRecheck`) and
  `complete_stereo_recheck` applies it; `trade_stereo_carriers` is public. The library's own edits call the step,
  so its results are unchanged. Operations of the core crate that build a
  topology without handing out an editor (`Topology::subset`,
  `Structure::subset`, `StructureSet::subset`, appends, crystal environments)
  keep the stereo they carry, as before, including a center a cut makes
  degenerate; run `stereo::cleanup::cleanup_stereo` on their results.
- **Breaking:** The structure-set analyses are free functions of their
  domain modules, taking the set first, instead of `StructureSet` methods:
  `StructureSet::rmsf` is `alignment::rmsf(set, selection, log_weights)`;
  `cluster_by_radius`, `cluster_hierarchical`, and `cluster_k_medoids` are
  `clustering::cluster_by_radius(set, ...)`,
  `clustering::cluster_hierarchical(set, ...)`, and
  `clustering::cluster_k_medoids(set, ...)`; and `contact_occupancy` and
  `group_contact_occupancy` are `interactions::contact_occupancy(set, ...)`
  and `interactions::group_contact_occupancy(set, ...)`. The other
  parameters, results, and errors are unchanged. `StructureSet` stays a core
  type, and the analyses that need higher crates move with them.
- **Breaking:** Chemistry operations on core types are free functions of
  their modules: `Topology::add_hydrogens(&perception, options)` and
  `Topology::remove_hydrogens(&perception)` are
  `hydrogens::add_hydrogens(&mut topology, &perception, options)` and
  `hydrogens::remove_hydrogens(&mut topology, &perception)`;
  `AtomSelection::from_query_matches` and `from_topology_query_matches` are
  `substructure::selection_of_matches` and
  `substructure::selection_of_topology_matches`; and
  `Assembly::to_structure(&structure)` is
  `assembly::assemble(&assembly, &structure)`. Parameters, results, and
  errors are unchanged.
- **Breaking:** `sdf::write` and `sdf::write_to` take records as an array, a
  `Vec`, a borrowed slice, array or `Vec`, or a mapped iterator
  (`iter.map(..)`) of anything that converts into an `SdfRecordSource`, or a
  `&StructureSet`. Other iterators are collected into a `Vec` first: once
  `StructureSet` and the SDF writer live in different crates, a blanket
  implementation for every iterator would overlap the one for structure
  sets.
- Kekule-internal plumbing the workspace crates share (error constructors,
  cancellation, the parallel helpers, reader steps, the point grid, editor
  internals) is public but `#[doc(hidden)]` and not part of the API.
- **Breaking:** The line formats read one record with one call,
  `read(text, &options)`, which returns the owner and its issues; reading is
  strict by default and an options field `lenient` allows what lenient
  reading allowed. `smiles::read` returns a `SmilesRead` (topology, line,
  name, CX extension, atom spans, bond offsets, created stereo, omitted CX fields,
  issues) under `SmilesReadOptions`; `xyz::read` reads one frame into an
  `XyzRead` (structure, frame, comment, inferred bonds, bond orders, issues)
  under `XyzReadOptions`; `molfile::read` returns a `MolfileRead`
  (structure, version, header lines, chiral flag, data fields, atom and bond
  lines, created stereo, omitted content, issues) under
  `MolfileReadOptions`; and `sdf::read` reads an input of one record into
  an `SdfRead` (record number, location, its `MolfileRead`, data fields)
  under `SdfReadOptions`. `smiles::records` and `sdf::records` stream
  records already read. `lenient` replaces `UnsupportedContent::Report` in
  `SmilesInterpretOptions` and `MolfileInterpretOptions`,
  `XyzInterpretOptions::extra_columns`, and
  `SdfParseOptions::allow_missing_final_delimiter`; the parse limits are
  fields of the read options. `XyzFrameSelection` stays a field of
  `XyzReadOptions`. `smiles::parse_str`, `parse_reader` and `to_topology`
  (read `smiles::read(text, &Default::default())?.topology`),
  `molfile::parse_str` and `parse_reader`, `sdf::parse_str` and
  `parse_reader`, `SmilesDocument::interpret_base`,
  `XyzDocument::interpret`, `SdfRecordInterpretation::new` (write a record
  with `SdfRecordSource`), and `SmilesDocument`, `SmilesParseOptions`,
  `SmilesInterpretOptions`, `SmilesInterpretation`,
  `SmilesInterpretationReport`, `SmilesAtomMapping`, `SmilesBondMapping`,
  `XyzInterpretOptions`, `XyzInterpretation`, `MolfileDocument`,
  `MolfileParseOptions`, `MolfileInterpretOptions`,
  `MolfileInterpretation`, `MolfileInterpretationReport`,
  `MolfileAtomMapping`, `MolfileBondMapping`, `SdfDocument`, `SdfRecord`,
  `SdfParseOptions`, `SdfRecordInterpretation` and
  `SdfRecordInterpretationReport` are removed. Multi-frame XYZ kept
  `xyz::parse_str`, `xyz::frames` and `XyzDocument::interpret_structure_set`
  until it moved to `kekule-traj` (see Removed). Readings, texts and writers
  are unchanged; `sdf::read` fails on
  an input of no records or of more than one.
- **Breaking:** Parallel work runs on rayon behind an optional `parallel`
  feature (off by default) of `kekule`, forwarded by `kekule-traj`,
  `kekule-potentials`, `kekule-mm`, `kekule-solvation` and `kekule-nagl`.
  With it, independent work (the unique molecules of a perception,
  clustering fits, hierarchical clustering, DSSP, symmetry mates, selection
  distances, MM nonbonded pairs) runs on the current rayon pool, collected in
  item order, so every result and every reported error equals the
  single-threaded one, bit for bit, for every thread count; a host picks the
  threads with its own `rayon::ThreadPool::install`. The `kekule::parallel`
  module is removed (`Executor`, `ScopedThreads`, `Run`, `Progress`), and so
  is every `*_with` twin: each operation has one form. Cancellation and
  progress remain only where a user waits, as option fields
  `cancellation: Option<diagnostics::Cancellation>` and
  `progress: Option<diagnostics::ProgressCallback>`: tautomer enumeration
  (`TautomerOptions`), resonance enumeration (`ResonanceOptions`, newly
  cancellable), minimization (`MinimizeOptions`), and trajectory indexing
  and appending; mmCIF and PDB interpretation keep their `cancellation`
  option. Cancelling fails with the operation's error for
  `diagnostics::Cancelled` and leaves its receiver unchanged.
  `diagnostics::Progress` is plain data (`completed`, `total`, `items`).
  Removed: `tautomers::enumerate_tautomers_with`, `rmsd_with`,
  `fitted_rmsd_with`, `aligned_rmsd_with`,
  `StructureSet::cluster_by_radius_with`, `dssp::assign_with`,
  `DsspPlan::new_with`, `DsspPlan::assign_with`,
  `crystal::symmetry_mates_with`, `Assembly::to_structure_with`,
  `SelectionExpr::evaluate_with`, `SelectionExpr::evaluate_structure_with`,
  `AnalysisErrorKind::Cancelled`, `GeometryErrorKind::Cancelled`;
  `kekule_potentials::minimize_with` and `Potential::evaluate_into_with`
  (`Potential::compute` takes no run, evaluations are not cancellable, and
  `EvaluationErrorKind::Cancelled` is removed); and `kekule_traj`'s
  `open_indexed_trajectory_with` and `append_trajectory_with`. Added:
  `TautomerOptions` (also read by `canonical_tautomer`) and
  `ResonanceOptions` gain `cancellation` and `progress`, and
  `ResonanceOptions` is no longer `Copy`; `MinimizeOptions` gains
  `cancellation`, `progress` and `observer`, a `MinimizationObserver` that
  sees each accepted step and may stop the run with the result so far (it
  is `Fn`, where the `minimize_with` observer was `FnMut`);
  `open_indexed_trajectory` takes `IndexedOpenOptions { open, cancellation,
  progress }` and `append_trajectory` takes `AppendOptions { write,
  cancellation, progress }`, each `From` the plain open or write options.
  Perception, alignment, clustering, DSSP, symmetry mates, assemblies,
  selections and potential evaluation are no longer cancellable and report
  no progress.
- The native format and the component dictionary file compute their
  CRC-32 with `crc32fast` in place of a home-grown table; every checksum is
  unchanged.
- **Breaking:** Each crate has few error types, one per kind of failure a
  caller handles differently. Each has a `kind()` that a caller matches on,
  a `Display` text that is its message, and a typed `source()`; texts are
  unchanged, except that the native reader's failure for a corrupt stored
  topology states the fault in its own message rather than in a source.
  In `kekule::diagnostics`, `EditError` replaces
  `TopologyEditError`, `HierarchyError`, `SelectionError`,
  `PropertyError`, `NamespacedNameError`, `StructureError`,
  `StructureSetError`, `DenseArrayError`, `StereoValidationError`,
  `ElementError`, `SourcedStructureError` and the staged-coordinate error;
  `GeometryError` replaces `CoordinateError`, `PeriodicError`,
  `PeriodicCellError`, `RigidTransformError`, `BondDihedralError`,
  `ObservationError`, `LogWeightError` and `CrystalError`;
  `ChemistryError` replaces `PerceptionError`,
  `AromaticLocalizationError`, `HydrogenTransformError`,
  `PreparationError`, `StereoError`, `BondOrderError`, `ChargeError`,
  `ChargeModelError`, `MolecularDescriptorError`, `StandardizationError`,
  `TautomerError`, `QueryExpressionError`, `QueryGraphError`,
  `SubstructureMatchError`, `TaggedMatchError` and `MarkError`;
  `AnalysisError` replaces `AlignmentError`, `ClusteringError`,
  `DsspError`, `InteractionError`, `ValidationError`,
  `SelectEvaluateError`, `PlacementError`, `BuilderValenceError`,
  `SystemBuildError` and `AssemblyError`; and `FormatError` takes in the
  native restore failures, while `xyz::frame::FrameError` folds into
  `XyzFault` (`FrameSink::reject` takes the fault and its line). Shared
  facts stay typed payloads (`IndexOutOfRange`, `LengthMismatch`,
  `TopologyMismatch`, `LimitExceeded`, `Cancelled`). In the companion
  crates, `kekule_potentials::PotentialError` replaces `KeyError` and
  `SumError`, `kekule_mm::ForceFieldError` replaces `OpenffError` and
  `UffError`, and `EvaluationError`, `MinimizationError`, `MmSystemError`,
  `SolvationError`, `NaglError` and `TrajectoryIoError`
  take the same shape. Conversions between error types are the ones that
  existed before, and a wrapper that shows its cause's text keeps that
  cause's `source()`. `diagnostics::ErrorChain` is removed: an application
  writes the `source()` chain itself.
- **Breaking:** Options and reports are plain data, and no type is
  `#[non_exhaustive]`. Every options struct of every workspace crate has
  public fields, and its `Default` is the documented behaviour: the `with_*`
  setters and the getters that returned a field are removed, and callers
  write struct literals with `..Default::default()` or assign fields. An
  operation checks its options when it runs and fails with the error and
  text the setter gave, for example `smarts::parse_str` with a zero limit,
  `native::read` with `max_items: 0`, `fit_pruned` with a cutoff that is
  not a positive length, DSSP with a polyproline stretch other than 2 or 3,
  or `minimize` with an invalid restraint. Reports and plain results (interpretation reports,
  `WriteReport`, `AddHydrogensReport`, `ValidationReport`,
  `SuperpositionReport`, `DsspReport`, trajectory open and append reports,
  `Minimization`, and their records) have public fields in place of
  accessors, and some fields are typed scalars where an accessor converted
  (`DsspResidue::phi`, `Interaction::distance`,
  `Minimization::restraint_energy`). Perceptions that writers and
  analyses read are fields or arguments: `SmilesSource::perception`,
  `XyzSource::perception`, `MmcifBlockSource::perception`,
  `RotatableBondOptions::perception`,
  `InteractionFeatures::new(topology, Option<&Perception>)` and
  `XyzFrameWriter::new(topology, options, Option<&Perception>)`. A
  perception of another layout fails the write as a `FormatError` whose
  source is the `TopologyMismatch`. `MmcifBlockSource::entities` replaces
  `with_classifications` and `with_provenance`. Values with an invariant of
  their own (owners, selections, perceptions, `PartialCharges`,
  `MmSystem`, prepared potentials, documents, readers and writers) keep
  private fields and checked constructors.
- **Breaking:** Perception is a value beside the topology, never stored on
  it. `Perception::perceive(&topology)` and
  `Perception::perceive_with(&topology, &PerceptionOptions)` compute it, and
  every analysis that reads
  derived chemistry takes it: `perceive_valence`, `perceive_rings`,
  `perceive_aromaticity`, `perceive_conjugation` and `perceive_resonance`
  take `(&Topology, &mut Perception, ...)`; `hydrogens::add_hydrogens` and
  `remove_hydrogens`, `assign_cip_descriptors`, `bond_dihedral` and
  `BondDihedral::new` take `&Perception`; `canonical_atom_ranking`,
  `average_mass`, `monoisotopic_mass` and `atom_hybridizations` take a
  `Perceived` (a topology paired with its perception, `Perceived::new`);
  `PreparedTopologyTarget::new` takes the perception and returns
  `Result<Self, TopologyMismatch>`; selections read it from
  `SelectEvaluateOptions::with_perception`. Removed: `Topology::perceive`,
  `perceive_with`, `perceived`, `perceived_with`, `perception`,
  `perception_warnings`, `clear_perception`, `implicit_hydrogens`,
  `total_hydrogens`, `atom_is_aromatic` and `bond_is_aromatic`, which move to
  `Perception` (or `Perceived`), the same accessors and `clear_perception`
  on `TopologyEditor`, and `perceive` and `perceive_with` on `Structure` and
  `StructureSet`. Analyses that read perception but do not require it
  compute it each call unless the caller passes one:
  `detect_stereo_candidates` takes `StereoDetectionOptions` (`search`, the
  `StereoSearchOptions` it took before, and `perception`),
  `RotatableBondOptions` gains a lifetime and `with_perception` and loses
  `Hash`, and `InteractionFeatures::with_perception` builds features from
  one. A passed perception without valence, aromaticity or a complete ring
  set is not read.
- **Breaking:** A perception records the layout of its topology and no
  model or revision. `Perception::fits` compares layouts, so a topology of
  equal content built again, or one edited and published, does not fit,
  while a clone does. Steps given a perception that does not fit fail with
  `PerceptionErrorKind::TopologyMismatch(TopologyMismatch::Perception)`,
  hydrogen edits with `HydrogenTransformError::TopologyMismatch`, and CIP
  assignment with `StereoError::TopologyMismatch`. Perception equality
  ignores the layout.
- **Breaking:** `perception::PerceptionOptions` (`valence`, `rings`,
  `aromaticity`) selects the models `Perception::new` perceives with,
  instead of positional arguments. `ResonanceModel`, `ConjugationModel` and
  `HybridizationModel`, which had one value each, are removed, as are every
  `revision()`, `CipPerception::REVISION`, the `model()` accessors of the
  perception sections, `ValencePerception::validation`,
  `RingBasisState::new` and `with_depth_first_fallback`, and
  `perceive_aromaticity_with_options_in_place`. `ValenceModel`,
  `AromaticityModel` and `RingBasisModel` implement `Default` and are no
  longer `#[non_exhaustive]`. An analysis reuses a ring basis whatever model
  computed it, and rejects only one from the depth-first fallback.
- **Breaking:** `ValenceOptions` (`model`, `validation`) and
  `AromaticityOptions` (`model`, `ring_options`, `max_total_work`) are plain
  structs with public fields: `ValenceOptions::with_validation` and
  `validation`, and `AromaticityOptions::with_ring_options`, `ring_options`,
  `with_max_total_work` and `max_total_work` are removed.
- **Breaking:** Writers state what their reader cannot derive from a
  perception the caller supplies. `MmcifBlockSource::with_perception` writes
  `_chem_comp_bond.pdbx_aromatic_flag` as `Y` or `N`, which is `?` without
  one; `XyzSource::with_perception` and `XyzFrameWriter::with_perception`
  count only atoms with hydrogens in `WriteOmission::ImplicitHydrogens`,
  which counts every atom with an inferred count without one; and
  `SmilesSource::with_perception` writes from it. Each fails with
  `TopologyMismatch::Perception` for a perception of another layout.
- **Breaking:** Kernels that rewrite represented chemistry take a finished
  topology and return a new one with its `EditMap`, never editing a draft:
  `materialize_coordinate_stereo` and `state_coordinate_stereo` return
  `(Topology, EditMap, report)`, `cleanup_stereo` returns `(Topology,
  EditMap, StereoCleanupReport)`, and `assign_bond_orders` and
  `assign_listed_bond_orders` return `(Topology, EditMap,
  BondOrderAssignment)`. Their reports name the source topology's elements,
  except created elements, which they name in the new topology and list
  only when the new topology keeps them; `StereoError::CouldNotFinish`
  reports a stereo edit whose topology cannot be finished.
- A `TopologyEditor` holds one dense graph and records what it removes
  beside it; `finish` applies the removals once and renumbers. Reads skip
  removed atoms, bonds and stereo, as before, and removing a bond detaches
  it at once.
- **Breaking:** `UnrepresentableStereoReason` moves from `molfile` to
  `stereo::marks`, beside the mark warnings that carry it.

- **Breaking:** Making molecules whole, imaging them and unwrapping them
  through time move from `kekule_traj::periodic` to `structure::periodic`:
  `make_molecules_whole`, `image_molecules`, `image_onto`, `MoleculeImager`,
  and `PeriodicError`, and `unwrap_trajectory` and `TrajectoryUnwrapper` as
  `unwrap_frames` and `FrameUnwrapper`. `kekule_traj::periodic` is removed,
  and `kekule-traj` holds trajectory files alone. Unwrapping fails with
  `GeometryError`, whose kinds `NonSequentialFrame`, `NonMonotonicTime`,
  `PeriodicAxesChanged`, and `AmbiguousDisplacement` are its own.
- **Breaking:** A stereo group may span molecules end to end. The CXSMILES
  and Molfile readers keep such a group as one group, where they split an
  absolute group and rejected the others, and the SMILES writer states it
  as one CX group. Canonical SMILES rejects such an AND, OR, or relative
  group, since it inverts each molecule's share on its own and equal
  molecules would leave it numbered in input order. A draft's stereo
  check judges each molecule on its own, in time proportional to it, so a
  molecule whose valence cannot be perceived no longer keeps the stale
  stereo of another. Removed, as duplicates or options nobody set:
  `TopologyEditor::take_pruned_stereo_elements` (use `take_pruned_stereo`),
  `CoordinateStereoOptions::perception` and `with_perception`,
  `RingMembership::from_flags`, `atom_flags`, and `bond_flags`,
  `HydrogenCountAdjustment::removed_graph_hydrogens`, and the `for_graph`
  constructors of `RingPerceptionOptions` and `AromaticityOptions` (use
  `for_molecule`).
- **Breaking:** Properties have one table type, `PropertyTable<R>`, and one
  scalar map, `OwnerProperties`. A topology has atom, bond, chain, and
  residue tables; a geometry has an atom table only and fits a topology
  when it has one position per atom, so `StructureError::BondCountMismatch`
  is removed. `ChainView::property` and `ResidueView::property` are
  removed; read rows through `Topology::properties`. `PropertyTableMut`
  methods fail with `PropertyError` instead of the row type's own error, and
  `PropertyTableMut::clear_value` is removed; use `set_value` with `None`.
  In a `TopologyEditor`, reading the row of a deleted atom, bond, chain, or
  residue fails with `PropertyError::RemovedRow`, as writing a value to it
  does. `PropertyDomain` names the four topology tables (`Atoms`, `Bonds`,
  `Chains`, `Residues`).
- **Breaking:** The chemistry core is one flat `Topology` whose molecules
  are derived. Atoms, bonds, stereo, and the hierarchy are flat columns
  indexed by `AtomIndex`, `BondIndex`, `ResidueIndex`, and `ChainIndex`;
  atom order is construction order, and readers keep the source's row order.
  - `Topology::molecules()`, `molecule_of`, and `is_connected` derive the
    connected components as `Molecule<'_>` views, and `Molecule::to_topology`
    copies one out with its `EditMap`. `Topology::unique_molecules()` groups
    molecules that are equal in molecule order, and perception, charges,
    force fields, and the mmCIF entity writer work once per unique molecule
    through it. It replaces `MoleculeDefinition`, `MoleculeInstance`,
    `InstanceAtomId`, `AtomSiteId`, and definition sharing.
  - `TopologyEditor` is the one editor: `topology.edit()` or `into_editor()`,
    and `finish()` returns the topology with an `EditMap` (`None` for removed
    entities). `EditMap::inverse_atoms` gives `None` for a target atom
    without a source atom, as the draft atoms of an append map are, and
    `EditMap::is_identity` is false once an edit adds a bond, chain, or
    residue. The owned `Molecule` and `MoleculeEditor` are removed. A
    structure follows an edit through
    `Structure::edited` or `Geometry::remap`, and builder placement is
    `build::placement::Placement` on an editor and its positions.
    `AtomMut` has setters only.
  - The hierarchy holds label and author atom names. Residues and chains are
    never empty: an edit that empties one removes it.
  - `MoleculeClass` and `ResidueClass` are derived on request; class
    overrides and `ClassAssignment` are removed.
  - `PartialEq` on `Topology` compares content, and `shares_layout` is the
    one layout test; `same_layout` is removed. `MoleculeProperties` is
    removed: per-atom and per-bond values live in `TopologyProperties`.
  - SMILES, Molfile, SDF, and XYZ interpretations give one topology per
    record (`into_topology`), and `smiles::to_topology` replaces
    `to_molecules`. `StructureProvenance` keeps one record per atom.
  - The selection language's `molecule N` is the molecule at position `N`
    and `unique_molecule N` the unique-molecule class `N`.
  - Fixed implicit-hydrogen counts settle as edits change bond valence, and
    a later change of an atom's charge, element, or radical settles the
    hydrogens it gained again, so neither the order nor the batching of a
    draft's edits decides the count. A failed `finish` returns the draft
    exactly as it was.
  - The PDB writer writes each residue's atoms as one run, residues in the
    order of their first atom, so residues need not be contiguous in atom
    order.
  - `StereoViolation::SplitCorrelatedStereoGroup` is removed.
  - `Structure::appended` appends copies of other structures with their
    positions, occupancies, B-factors, geometry properties, and, when every
    part has them, velocities and forces, and returns the map of each source.
    Cells must agree unless a part has none
    (`StructureError::IncompatibleAppendCell`), and dynamics must be on every
    part or none (`StructureError::MixedAppendDynamics`). The destination's
    owner properties, time, and step are kept.

- **Breaking:** Physical values have fixed units, and the runtime unit
  system is gone. `Quantity`, `ScaleValue`, `Unit`, `Dimension`,
  `BaseDimension`, `UnitError`, the named and `CANONICAL_*` unit constants
  and `units::constants` are removed, with every `Unit` error variant.
  - Single values are typed scalars in `kekule::units`, each stored in one
    fixed unit with named constructors and readers: `Length` (nm), `Area`
    (nm²), `Angle` (rad), `Time` (ps), `MolarEnergy` (kJ/mol), `Charge` (e)
    and `Temperature` (K), for example `Length::from_angstrom(1.5).as_nm()`.
  - Bulk data are plain arrays in documented fixed units: positions, cell
    vectors and translations in nm, velocities in nm/ps, forces and
    gradients in kJ/(mol nm), times in ps, B factors in nm², charges in e and
    masses in Da. `Positions::from_angstrom` and `from_bohr` read other
    length units; `CellParameters` keep ångströms and degrees.
  - Coordinate files name their length unit with `units::LengthUnit`, and
    the XYZ options that take one no longer fail.
  - Real property values and columns carry no unit:
    `PropertyValue::Real(f64)`, `PropertyValueRef::Real(f64)`, and
    `PropertyColumn::Real(Vec<Option<f64>>)` hold the number alone,
    `PropertyValue::real(value)` checks it is finite, and the documentation
    of each key states its unit: `sdf::ENERGY_FIELD` in kJ/mol, and
    `TRR_LAMBDA_PROPERTY` unitless. A table no longer converts a value
    written to a real column, and a `StructureSet` checks only that a key has
    one type across its geometries.
  - In `kekule-mm`, `kekule-potentials`, `kekule-solvation` and
    `kekule-nagl`, energies are `MolarEnergy`, lengths and angles typed
    scalars, force constants plain values in kJ/(mol nm²) or kJ/(mol rad²),
    and charge, sigma, epsilon and mass arrays plain `f64` slices.
- **Breaking:** `kekule::macromolecular` is gone; its items move to the
  modules that own them. The options and reports of the mmCIF and PDB
  readers (`StructureInterpretOptions`, `StructureSetInterpretOptions`,
  `StructureInterpretation`, `StructureSetInterpretation`,
  `StructureInterpretationReport`, `ConnectivityOptions`, `ModelSelection`,
  `EntityMetadataPolicy`, `UnknownElementPolicy`, `BondProvenance`,
  `BondEvidence`, `SourceResidueId`, `SourceResiduePosition`,
  `ConflictingSelector` and the `AltLoc*` types) join format detection in
  `kekule::formats`: replace `kekule::macromolecular::` with
  `kekule::formats::`. `kekule::assembly` holds `Assembly` and building it
  (`AssemblyStructure`, `AssemblyReport`, `AssemblyCorrespondence` and the
  rest of the `Assembly*` types); `kekule::provenance` holds
  `StructureProvenance`, its atom, instance, coordination, symmetry-link and
  polymer-entity records, `EntityKind`, and `SourcedStructure`,
  `SourcedStructureSet` and `SourcedStructureError`. Reading assemblies and
  entities from mmCIF and PDB records stays with the formats.
- One colour-refinement kernel in `algorithms` refines atom classes for
  canonical atom ranking, canonical SMILES labelling, stereo symmetry and
  alignment symmetry, and canonical labelling moves from the SMILES writer
  into `algorithms`. Ranks, canonical SMILES, stereo candidates and symmetric
  permutations are unchanged.
- `build::fragments` builds its 49 fragments from a Rust table that
  `tools/fragments/build_fragments.py` generates, instead of parsing an
  embedded SDF, so `build` no longer reads any format and sits below the
  format modules. The fragments are identical.
- One Kekulé-matching kernel pairs the atoms that need a double bond, for
  source-aromatic localization in interpretation and standardization,
  canonical Kekulé forms in resonance enumeration and tautomers, and ring
  fusion. Each keeps its order of trying atoms and partners, so the Kekulé
  forms and limits are unchanged.
- Every library crate denies bare `unwrap` outside tests with
  `clippy::unwrap_used`. The 26 that remained are `expect`s naming the
  invariant that makes them infallible, as `SPEC.md` requires.
- `SPEC.md` states what 1.0 promises: the owners, formats, `select`, the
  native format and `TrajectoryFileFingerprint` are stable, and the
  analyses, `build` and its fragment entries may change in a minor release.
  Until then any release may break the API and the native format. The
  `lib.rs` module table lists `bond_orders`, `crystal`,
  `structure::validation` and `topology::polymer`, and names submodules by
  their short names in parentheses after their parent.
- Public module files hold only docs, `mod` declarations and re-exports, as
  `SPEC.md` requires; `units`, `properties`, `topology`, `descriptors` and
  the DCD, TRR, XTC and XYZ trajectory codecs moved their implementation into
  private modules. Public paths are unchanged.
- **Breaking:** perception fails with one error,
  `perception::PerceptionError`. It replaces the aggregate `PerceptionError`
  enum, `ValenceError`, `RingPerceptionError`, `AromaticityError`,
  `ConjugationError`, `ResonanceError`, `topology::TopologyPerceptionError`,
  `PerceptionBuildError` and `PerceptionInstallError`. `step()` returns a
  `PerceptionStep` (valence, rings, aromaticity, conjugation, resonance,
  hybridization, resonance structures, install) and `kind()` a
  `PerceptionErrorKind`, both `#[non_exhaustive]`; the kind carries a single
  atom, bond or limit, and `violations()` and `uncovered_bonds()` return the
  lists that `ValenceError::violations` and
  `RingPerceptionError::IncompleteRingCoverage` held. Perception of a
  topology, structure or structure set names the failing molecule with
  `molecule()` instead of the public `definition` and `source` fields, and
  `is_cancelled()` tells a cancelled run. A missing prerequisite is
  `PerceptionErrorKind::Missing(step)`. Messages keep their facts and put the
  step, and the molecule, in the first sentence: `Cannot perceive valence in
  molecule 3. Atom 4 has valence 5, more than the allowed 3.` replaces three
  chained sentences, and no message has more than two sentences. A message
  names the failed step without a molecule too: `Cannot install perception
  because atom 3 is marked as a ring atom and is in no installed ring.`
  instead of only the second clause. `PerceptionError` is not `Eq`.
- `native::write` returns the bytes and `native::write_to` returns `()`, without
  options or a report: the format holds everything its objects do.
  `NativeWriteOptions`, `native::write_with`, and `native::write_to_with` are
  gone.
- The XYZ structure reader and trajectory codec word the faults of their
  shared frame grammar once. Messages change: both give the same text for
  each fault, coordinate faults quote the value and
  say whether it is not a number or not finite, and the trajectory codec
  counts atom lines from 1 (`Atom line 1 ...` for the first atom line, which
  was `Atom line 0`).
- Builder placement reports hydrogens in the vocabulary of
  `hydrogens::add_hydrogens` and `remove_hydrogens`: `Placement::add_hydrogens`
  and `remove_hydrogens` return `AddHydrogensReport` and
  `RemoveHydrogensReport`, naming atoms by draft index.
  `AddHydrogensReport::hydrogens_of(parent)` lists one parent's new
  hydrogens.
- **Breaking:** RMSD and superposition are one family of free functions in
  `alignment`. `rmsd`, `fitted_rmsd` (new: the post-fit RMSD over the fitted
  pairs) and `aligned_rmsd` take a
  scope: `alignment::Pair` (two views, one value), `alignment::Geometries`
  (listed geometries of a `StructureSet` against a reference, one value
  each) or `clustering::AllPairs` (every pair of listed geometries, a
  `DistanceMatrix`). Every measure works over every scope, so pairwise
  direct and aligned matrices and per-geometry fitted RMSD are new.
  `alignment::superpose` fits a `StructureSet` or a `Structure` in place.
  Removed: the two-view forms of `alignment::rmsd` and
  `alignment::aligned_rmsd`, `clustering::pairwise_fitted_rmsd` and
  `kekule_traj::FrameSuperposer`. A pairwise
  matrix takes the geometries to pair instead of log weights: list the
  weighted ones to match a clustering. `ClusteringError::PairFit` is
  `ClusteringError::PairRmsd`.
- **Breaking:** `TopologyEditor` is the one construction and mutation
  route. `TopologyBuilder`, `HierarchyBuilder` and `Topology::{builder,
  into_builder}` are gone; `TopologyEditor::new()` starts an empty draft and
  `Topology::edit()` or `into_editor()` one from a topology.
  `TopologyEditor::add_molecule`, `add_instance`, `set_molecule_class` and
  `clear_molecule_class` are gone with molecule definitions;
  `TopologyEditor::append` adds a copy of another topology.
- **Breaking:** `TopologyBuilder::set_atom_order` is removed with no
  replacement; format interpretation still keeps file atom-row order.
- **Breaking:** the molecular graph storage is private: `molecule::Graph`
  is no longer public. `PropertyRow::row` is gone; use the index's
  `index()`.
- **Breaking:** A `StructureSet` is a shared topology, its geometries, and
  set properties, always in memory. A geometry carries its own time, step,
  and properties. `structure::StructureKind`,
  `kekule_traj::{FrameBuffer, FrameData, MemoryTrajectoryWriter}`, and streaming
  superposition of a `FrameBuffer` are gone. `kekule_traj::IndexedTrajectory`
  reads the geometries of a file on demand (`into_indexed_trajectory`;
  `read`, `load`, `refresh`, `release`, `reopen`, `frame_index`,
  `fingerprint`). A streaming trajectory reader fills a caller's `Geometry`
  (`read_next`, `read_frame`), a trajectory writer takes a `StructureView`,
  periodic imaging edits a `Geometry`, RMSD scopes take a `&StructureSet` or
  views, and analyses that read many geometries take a `&StructureSet`;
  out-of-core callers loop over frames. `GeometryField::Time` and `Step`
  name a geometry's time and step, and SDF data fields are a geometry's own
  properties.
- **Breaking:** Stereo perception, CIP, and coordinate stereo fail with one
  `stereo::StereoError` in place of `StereoSearchError`,
  `CoordinateStereoError`, `CipAssignmentError`, and `CipRankingError`. A
  failed CIP assignment is `StereoError::CipAssignment`, its failures read
  through `StereoError::cip_failures`; a coordinate-stereo search failure is
  no longer nested (`StereoError::Perception` directly, not
  `Perception(Perception(..))`), and `BondDihedralError::Ranking` carries a
  `StereoError`. `StereoValidationError::violations` is an accessor, not a
  public field.
- **Breaking:** `StereoElement`, `TetrahedralStereo`, `DoubleBondStereo`,
  `AxisStereo`, `AlleneStereo`, and `StereoGroup` are `#[non_exhaustive]`.
  Build them with their new `new` constructors (`DoubleBondStereo::new` and
  `AlleneStereo::new` take the ends and their carriers as pairs); fields stay
  readable, and patterns need `..`.
- **Breaking:** `kekule-openff` is the `openff` module of `kekule-mm`,
  which has no features. `kekule_openff::Error` and `ErrorKind` are
  `kekule_mm::openff::OpenffError` and `OpenffErrorKind`, without the
  `Model` and `Identity` kinds.
- **Breaking:** OpenFF parameterization takes any charge model:
  `ChargeMethod::Model(&dyn ChargeModel)` (or `From<&M>`), supplied
  `PartialCharges` with `ChargeMethod::Supplied`, or `LibraryOnly`. A force
  field's NAGL model
  is checked against charges from `openff.nagl` by model ID; the checkpoint
  digest is no longer compared. Each atom's charge keeps its `ChargeOrigin`
  (`ParameterizedTopology::charge_origins`), library charges with the
  `openff.library` origin and `LibraryCharges` detail.
  `DeclaredChargeModel` replaces the force field's model record.
- **Breaking:** A `Potential` implements one required `compute` into a
  `Workspace` and optionally `compute_energy`; the provided `evaluate`,
  `energy` and `evaluate_into` check the layout and cell
  first, which `check_structure` exposes.
- **Breaking:** Every interpretation report states its findings as one
  `diagnostics::Issue`: a `Severity` (`Note` or `Warning`), a message, the
  source location, and the topology atoms and residues it concerns. `issues()`
  of the mmCIF and PDB, Molfile, XYZ, component and SMILES reports returns
  `&[Issue]`. `StructureInterpretIssue` and its reason types
  (`CellOmissionReason`, `ConnectionResolutionReason`) are gone; match on
  `issue.severity()` and show `issue.message()`, whose wording is the old
  `Display`. SMILES stereo that interpretation omits is a note in
  `issues()` naming the marked atoms, as is a directional mark with no
  partner across a double bond. Reports keep only what changes the meaning
  of the data: ignored connection records, inferred connectivity
  candidates, occupancy ties and omitted unit cells are no longer reported
  (`connectivity_candidates()` still counts candidates). Rows of other
  alternate locations are one issue counting atom sites and residues, and
  other coordinate models are one issue, where there was one per row or
  model.
- **Breaking:** one structure-set route per macromolecular source.
  `StructureSetInterpretOptions::with_conformations` reads each selected
  coordinate model once per alternate-location policy, so
  `interpret_structure_set` replaces `MmcifDocument::interpret_conformations`,
  `MmcifBlock::interpret_conformations` and
  `PdbDocument::interpret_conformations`. Their per-selection
  `StructureInterpretOptions` become `AltLocPolicy` values; the other
  options are the set's.
- **Breaking:** `smiles::write` returns `(String, WriteReport)` and
  `smiles::write_to` returns the `WriteReport`, as every other writer does.
  The report is empty: SMILES writing fails rather than leave content out.
- **Breaking:** `kekule-openff`'s `ForceField::label_molecule` succeeds when
  interactions match no rule and lists them in `MoleculeLabels::unassigned()`,
  beside the labels of all others. It failed as `Unparameterized` and gave no
  labels. Check `labels.unassigned().is_empty()` where the failure mattered;
  `parameterize` fails as before.
- **Breaking:** a link to a symmetry mate in an entry with a crystal is no
  longer an unresolved connection: it is reported as a symmetry link and
  kept in the provenance. A link whose partner cannot be placed is still
  unresolved, and its message names the copy as `2_655` for PDB `LINK`
  records too, which gave `2655`: "The partner is symmetry mate "2_655",
  which cannot be placed.".
- The PDB writer leaves the charge columns of a neutral atom blank, as wwPDB
  files do. It wrote `0`, which stays only where a reader would otherwise
  charge the atom or report its charge as unstated.
- **Breaking:** Seven types have names that say what they are:

  | Before | Now |
  | --- | --- |
  | `alignment::Reference` | `AlignmentReference` |
  | `build::PeriodicBoxOptions` | `BoxSizing` |
  | `clustering::Merge` | `DendrogramMerge` |
- **Breaking:** The fields of `perception::rings::Ring`,
  `perception::resonance::ResonanceGroup`, and
  `substructure::SubstructureMatchWork` are private. Read them with the
  methods of the same names, and build a ring or a group with `new`.
- **Breaking:** `SmilesInterpretation::omitted_cx_field_spans` replaces
  `omitted_cx_fields`: the span of each omitted CXSMILES field in the record.
- **Breaking:** `MolfileDocument::title`, `program`, and `comment` replace
  `header()`.
- **Breaking:** `TopologyEditor::replace_source_instance_stereo` is gone
  with molecule instances; edit stereo in the topology's draft
  (`replace_stereo_element`, `state_coordinate_stereo`, `cleanup_stereo`).
- **Breaking:** The modules of `kekule` form layers without cycles. Items
  that belonged to another layer moved; behaviour is unchanged:
  `properties::{TopologyProperties, TopologyPropertiesMut}` are in
  `topology`.
- **Breaking:** What a source states about a structure is
  `provenance::StructureProvenance`, apart from the
  `StructureInterpretationReport` of how reading it went.
  - The provenance holds the block name, coordinate models, space group,
    `instances`, `coordination`, `polymer_entities`, and `assemblies`:
    `StructureInterpretation::provenance`, and
    `StructureSetInterpretation::provenance` per geometry. The report keeps
    the issues, alternate-location decisions, connection counts, and the
    evidence of each bond, now `StructureInterpretationReport::bonds` instead
    of `InstanceProvenance::bonds`.
  - `into_parts` of both interpretations returns the provenance too, and
    `into_sourced` drops the reports (`SourcedStructure`,
    `SourcedStructureSet`).
  - Writers take provenance: `MmcifBlockSource::with_provenance` replaces
    `with_reports`, and `MmcifWriteErrorKind::ProvenanceCountMismatch`
    `ReportCountMismatch`.
- **Breaking:** Allenes and cumulenes have stereo
  ([stereo support](docs/stereo-support.md)). A cumulene with an odd number
  of double bonds (`C/C=C=C=C/C`) has E/Z, stored as a `DoubleBondStereo`
  on its middle bond whose `left` and `right` are the chain's ends. An allene
  or longer even cumulene (`CC=[C@]=CC`) has an axis, stored as the new
  `StereoElementKind::Allene(AlleneStereo)` at its middle atom, with one
  reference carrier per end and an `AxisOrientation`. Each end needs two
  distinct substituents, and no chain bond may be aromatic. No chain bond
  of an allene may be in a ring smaller than eight atoms, and none of an odd
  cumulene in a ring smaller than its chain's atoms plus ten (14 for a
  butatriene). Matches on `StereoElementKind`,
  `StereoCandidate` (`StereoCandidate::Allene`), `PrunedStereo`
  (`PrunedStereo::Allene`), and `StereoViolation` (`AlleneChainMismatch`,
  `UnsupportedAlleneCarrier`, `AlleneCarrierNotAdjacent`,
  `AlleneEndOvercoordinated`) gain arms.
  - SMILES reads `@`/`@@` and `@AL1`/`@AL2` at an allene's middle atom, as
    OpenSMILES orders the ends' neighbors, and directional marks at both ends
    of an odd cumulene; `@AL` at another atom, `@` or `@@` at another atom
    inside a cumulated chain, and `@TH` at an allene's middle fail the input.
    A mark at a cumulene without stereo is dropped and reported as a note
    naming the allenes. Isomeric and canonical SMILES write both, and
    canonical SMILES is one string whatever the source. CXSMILES groups take
    allenes through their middle atom.
  - Molfiles read a wedge or hash from an allene end to a substituent,
    lifting a flat drawing out of the page as the mark says, and 3D
    coordinates; odd cumulenes read as double bonds do. Writers project
    both, and V3000 groups take allenes through their middle atom.
    `NormalizationWarning::AmbiguousAlleneWedgeMarks` and an issue report
    marks that disagree.
  - Coordinate inference, `state_coordinate_stereo`, CIP assignment
    (M/P and m/p per IUPAC 2013 P-93.5.1.1, also as auxiliary descriptors),
    symmetry cleanup, edits, placement, and topology components handle
    both. A bond order or a deleted atom that breaks a cumulated chain or
    changes its length prunes its stereo.
  - Native files store an allene as stereo element kind `3`
    ([native format](docs/native-format.md)), and restoring checks that its
    center is the middle atom of a chain whose ends are its focus atoms.
- **Breaking:** The stereo check after chemistry edits covers atropisomer
  axes. An axis goes when the edits make its bond stop being a single bond
  between two trigonal ends with two substituents each, give an end two
  identical terminal ligands, or make the symmetry analysis find an end's
  substituents equivalent, as an element edit that leaves a biaryl ring
  with the same group at both ortho positions does. An axis that did not
  qualify before the edits stays.
- **Breaking:** Chemistry edits in a `TopologyEditor` (an atom's element,
  isotope, charge, radical, or hydrogen count, a bond order, a bond, or a
  deleted atom) prune and report the stored stereo that perception's local
  candidate rules or the full symmetry analysis admitted before them and
  refuse after them, however far from it the edit was, once the edits are
  complete: when the draft is checked or published
  (`TopologyEditor::prune_ineligible_stereo`) or the pruned stereo is taken
  (`TopologyEditor::take_pruned_stereo`). A carbinol carbon made a carbonyl
  loses its center, an alkene end made cumulated loses its E/Z, and
  `[2H]C[C@H](C)O` loses its center with its deuterium. So does stereo whose
  focus atom the edits leave in no valence state its element and charge allow,
  as a carbinol carbon whose C–O bond was made double keeping its hydrogen, or
  a quaternary carbon made a neutral nitrogen. Stereo the rules refused before
  the edits stays, and so does stereo while the valence cannot be perceived.
  The edits between two checks are not judged one by one, so a sulfoxide made
  a sulfonium oxide in one draft keeps its center. A center that gains or
  loses its implicit hydrogen trades it with a lone pair carrier. Hydrogen
  transforms recheck nothing.
- **Breaking:** A bond added at an atom whose stereo has a lone pair carrier
  takes the lone pair's place (`TopologyEditor::add_bond`), so an aziridine
  made an N-oxide or a phosphine oxidized keeps its configuration; a
  sulfoxide oxidized to a sulfone loses its center to symmetry.
  `Placement::attach_atom` with a single bond
  places the new atom on the lone pair's side and hands it the lone pair's
  place too.
- **Breaking:** A deleted substituent hands its stereo place to the implicit
  hydrogen its single bond leaves, in a `TopologyEditor`, whatever the
  substituent: `F[C@](C)(Cl)CC`
  without its methyl is `F[C@H](Cl)CC`. The check after the edits prunes
  the element when the atom holds no such hydrogen then, or when the
  hydrogen makes its focus degenerate.
- **Breaking:** Implicit-hydrogen stereo carriers must match the valence
  model's inferred count as well as a fixed one;
  `StereoViolation::ImplicitHydrogenCarrierMismatch` names the count
  `implicit_hydrogens`.
- **Breaking:** A rigid motion moves a cell's origin with the atoms, so a
  processing fit, a superposition, or `apply_rigid_transform` keeps every
  atom's fractional coordinates. Making whole, wrapping, centering, and
  unwrapping measure from the origin. `add_periodic_box` centers every box,
  an explicit cell's too, on the solute, and `solvate` fills the cell where
  it stands.
- `Placement::attach_atom` and `attach_fragment` with a multiple bond in
  place of a hydrogen take as many hydrogens as the order has, so an oxygen
  double-bonded to methane gives formaldehyde; `AttachedAtom` and
  `AttachedFragment` list them in `replaced_hydrogens`. A multiple bond
  with too few hydrogens fails with `NoFreePosition` past the parent's
  largest valence.

- **Breaking:** a trajectory writer of a topology without atoms, and a
  reader of a header that declares none, fail with the new
  `TrajectoryIoErrorKind::Unsupported`, as `kekule`'s structure writers do,
  instead of `LimitExceeded`, which now means only an exceeded bound. The
  XTC writer reports these open-time refusals as `Open`, not `ReadHeader`.
- **Breaking:** `kekule-traj` depends only on the public API of `kekule`.
  For it, `kekule` adds `structure::GeometryBuilder`, the XYZ frame grammar
  in `xyz::frame`, `xyz::XyzFrameWriter`, `diagnostics::{Carries,
  StatePolicies}`, `Length::{from_unit, in_unit}` for a `LengthUnit` chosen
  at run time, `Lattice::periodic_axes`, and `UnknownName::new`. The XYZ
  trajectory writer writes each frame with an `XyzFrameWriter`, under the
  same policies as the structure writer. The trajectory codecs, streaming
  readers and writers, `IndexedTrajectory` and `TrajectoryFileFingerprint`
  keep their names in `kekule-traj` (`kekule_traj::io`); `kekule` has no
  `traj` module.
- **Breaking:** `kekule-traj` has no `analysis` module.
- The default XYZ comment and DCD title name `kekule`, not `kekule-traj`.
- Public modules are thin facades of docs and re-exports over private
  implementation modules; every public path is unchanged.
- `structure` no longer depends on `alignment`.
- `measure::within` searches large selections through a spatial grid instead
  of comparing every pair.
- Selection value lists of integers, names, elements, and residue numbers
  match by binary search over their merged ranges, and `index` lists fill
  whole words; `and` and `or` skip operands that can no longer change the
  result and cannot fail. A pick of 5,000 index runs over a million atoms
  takes about a millisecond instead of tens of seconds.
- **Breaking:** `Model` becomes `Structure`, with `StructureView`,
  `AsStructureView`, and the other `Model*` items.
- **Breaking:** `StructureProperties` and `StructureField` become
  `GeometryProperties` and `GeometryField`;
  `TrajectoryIoErrorKind::InvalidStructure` becomes `InvalidGeometry`.
- **Breaking:** `cleared_model_properties` becomes
  `cleared_geometry_properties`, and `structure_property` is gone.
- **Breaking:** `kekule::geometry` becomes `kekule::math`, and
  `PeriodicGeometry` becomes `Lattice`, whose `PeriodicGeometryError` merges
  into `PeriodicCellError` (`SolvationError::Cell`).
- **Breaking:** A `Structure` is a topology and one `Geometry`. It reads the
  geometry through `Deref` and writes it through `geometry_mut()`
  (`structure.geometry_mut().set_cell(..)`), and `into_parts` and `from_parts`
  move both out and back.
- **Breaking:** Structures keep velocities and forces: `to_structure` and
  `Geometry::from_structure` carry them, and structure writers refuse them
  unless `geometry_metadata` omits them.
- `Velocities` and `Forces` share storage between clones, as `Positions`
  does, and store no runtime unit; their values are in the canonical unit.
- **Breaking:** `StructureError::NonFiniteEnergy` goes with member
  energies.
- **Breaking:** A `StructureSet` replaces `Ensemble`, and optional log
  weights beside it replace member weights. Log weights are natural
  logarithms, so they span hundreds of orders of magnitude without underflow,
  and every population is exact. `assign_boltzmann_weights`,
  `ranked_by_weight`, `covering_weight`, `ranked_by_energy`, and
  `within_energy_window` go; a geometry property holds what member energies
  held. Migration: keep the energies as geometry properties, read them with
  `StructureSet::column`, compute log weights from them, and pass
  `Some(&log_weights)` to the set's methods.
- **Breaking:** Clustering returns a `clustering::Clustering` in place of an
  `EnsemblePartition` and never changes the set. `cluster_by_radius`,
  `cluster_hierarchical`, and `cluster_k_medoids` are `StructureSet`
  methods taking optional log weights: with them, the weighted
  geometries are clustered, radius clustering visits them by descending
  weight, and medoids weigh them exactly; without, every geometry is, equally
  and in index order. Visiting by ascending energy goes, and so does
  `collapse`: `Clustering::representatives` and `log_populations` give what
  it gave. `Dendrogram::clustering` cuts a tree into a
  `Clustering`, each cluster represented by its heaviest member.
- **Breaking:** `StructureEnsembleInterpretOptions` is
  `StructureSetInterpretOptions`, and multi-model PDB and mmCIF give a plain
  `StructureSet`.
- **Breaking:** SDF no longer writes or reads `kekule.weight` and
  `kekule.energy.kJ_per_mol`; such fields are ordinary data, and
  `sdf::WEIGHT_FIELD` is gone. `sdf::ENERGY_FIELD` is `kekule.energy`.
- **Breaking:** `MmcifWriteErrorKind`'s `*EnsembleMember` and `EmptyEnsemble` are
  `IncompatibleGeometry`, `UnrepresentableGeometry`, and `EmptyStructureSet`;
  `MmcifMemberField` is `MmcifSharedCategory`, the `category` of
  `IncompatibleGeometry`, without `Weight` and `Energy`.
- **Breaking:** `MmcifAtomField` and `MmcifCellReason` are
  `diagnostics::AtomField` and `CellReason`, which the PDB writer shares;
  `MemberCellsDiffer` is `GeometryCellsDiffer`.
- **Breaking:** `SdfWriteOptions` holds the `MolfileWriteOptions` of its
  records (`molfile`, `with_molfile`, `From`) in place of its own `version`
  and `cell` settings.
- **Breaking:** `mmcif::write`, `molfile::write`, and `sdf::write` return
  `(String, WriteReport)`, and their `write_to` returns the `WriteReport` of
  omissions `UnrepresentablePolicy::Omit` made. Migration: take `.0`.
- **Breaking:** Molfile, SDF, PDB, and mmCIF writers hold every geometry to
  one `geometry_metadata` policy, which replaces `ensemble_metadata` and
  `frame_metadata`; `GeometryField` loses `Weight` and `Energy`.
- **Breaking:** Structure writers refuse per-atom, per-bond, geometry, and set
  properties unless `with_properties` omits them, and Molfile and SDF refuse
  occupancies and B factors unless `geometry_metadata` omits them.
- **Breaking:** Trajectory writers take a `StructureView`, and a streaming
  reader fills a caller's `Geometry`, its time and step included.
- **Breaking:** XYZ, DCD, TRR, and XTC writers refuse a frame's occupancies and
  B factors (`GeometryField::Occupancies`, `BFactors`) unless
  `geometry_metadata` omits them.
- **Breaking:** `kekule_traj::TrajectoryField` merges into `diagnostics::GeometryField`,
  which gains `Cell`; `TrajectoryIoError::field` returns it.
- **Breaking:** `DcdWriteOptions::with_cell_policy(DcdCellPolicy)` is
  `with_unit_cells(bool)`. Without unit cells, a frame's cell follows the new
  `cell` policy: it fails as `UnsupportedField` by default, and `Omit` omits
  and reports it.
- **Breaking:** `TrajectoryWriter::flush` replaces the codec writers' own
  `flush`; `TrrWriteOptions` is no longer `Eq`.
- **Breaking:** Trajectory limits and source labels are set only in
  `TrajectoryOpenOptions` (`with_limits`, `with_source_label`) and
  `TrajectoryWriteOptions::with_source_label`: the codec read options lose
  `with_limits`, `with_source_label`, `limits`, and `source_label`, codec
  readers take `impl Into<TrajectoryOpenOptions>`, and codec writers' `new`
  loses its label. Path readers and writers name a set label, not the path.
- **Breaking:** `DcdWriteOptions::with_step_sequence`,
  `DcdReadOptions::with_time_policy`, and the XYZ options' `with_length_unit`,
  `with_decimal_places`, and `with_comment` return `Result`, refusing what
  the readers and writers refused when opened.
- **Breaking:** `XyzWriteOptions` moves to `kekule::xyz`, and its setters fail
  with a `FormatError`.
- **Breaking:** `TrajectoryIoError` loses `with_detail` and `detail()`: its
  message comes from a typed reason, and buffer limits are `LimitExceeded`
  (`Resource::BufferBytes`). `TrajectoryOpenReport::notes` returns
  `TrajectoryOpenNote`s.
- **Breaking:** Sequential reads of an indexed reader end after its last
  indexed frame. Frame-index fingerprints compare content and hash DCD
  `NSET` and `NSTEP` as zero.
- **Breaking:** RMSF moves to `kekule::alignment` and contact occupancy to
  `kekule::interactions` as weighted reductions: accumulators observe an
  `AsStructureView` with a weight, and `kekule_traj::analysis::rmsf` is
  `StructureSet::rmsf`.
- **Breaking:** `ReductionError` is `structure::ObservationError` (`NoObservations`,
  `index`, `InvalidWeight`, `WeightOverflow`); results report
  `observation_count`, `total_weight`, and `contact_weights`.
- **Breaking:** Every public error's `Display` text is one or two sentences
  naming atoms, records, lines, files, geometries, and values, and no Rust
  API; applications that match message text must update.
- **Breaking:** `FormatError` writes stage, format, and place first
  (`FormatError::message` holds the rest), and limits name their observed
  value and bound.
- **Breaking:** Wrapper errors keep their causes as typed sources, and
  variants that add nothing, such as `DraftError`, display their cause
  transparently.
- **Breaking:** Default perception installs resonance delocalization
  (`perceive_resonance`); `PerceptionBuilder`
  is gone.
- **Breaking:** `AromaticityModel::RdkitLike` marks fused aromatic systems
  whole, fusion bonds included; `AromaticityModel::Mdl` is unchanged.
- **Breaking:** Metal coordination between residues no longer joins molecules
  by default; `StructureProvenance::coordination` keeps each record's two
  partners. `ConnectivityOptions::with_coordination` with
  `CoordinationReading::DativeBonds` reads it as dative bonds instead, which
  join the metal and its ligands into one molecule and leave no records. A
  pair that several records coordinate is one record, or one bond; read as
  dative bonds, a pair that another record bonds covalently keeps that bond,
  and the report says the coordination is not read.
  Along that reading, chain sequences count monomers only through bonds
  other than dative ones, a dative bond leaves a backbone atom free to link
  and a cysteine free for an assembly's disulfide, structure validation
  checks no dative bond's length, and a metal ion with only the waters it
  coordinates is still an ion.
- The mmCIF writer states provenance's coordination as `metalc` rows, leaving
  out stale records (`WriteOmission::Coordination`, `CoordinationBonds`).
- mmCIF interpretation treats an unstated `pdbx_metal_coordination_flag` as
  coordination when the component template flags the bond.
- **Breaking:** Solvation's ions use their Chemical Component Dictionary names
  (`NA`, `CL`, `IOD`) and leave implicit hydrogens to valence inference, so a
  solvated system writes to PDB and mmCIF and reads back.
- An edit of a large system, and a hierarchy walk, cost what they change or
  return; cloning a structure copies no coordinates.
- **Breaking:** The mmCIF writer writes chains that share a label as copies
  (`A-2`, `A-3`); `MmcifWriteErrorKind::DuplicateAsymId` is removed.
- **Breaking:** The mmCIF writer states as `_struct_conn` rows only bonds its
  reader cannot derive, and selects partners by author sequence and insertion
  code.
- A flat Molfile or SDF drawing gives E/Z only to a double bond that can have
  it, and writing a specified E/Z on another bond fails.
- mmCIF and PDB interpretation of large entries, and DSSP on one thread, are
  several times faster, with unchanged results.
- **Breaking:** `kekule-potentials`' `minimize_with_observer` is removed:
  `MinimizeOptions::observer` takes a `MinimizationObserver`.
- **Breaking:** OpenFF energies move from `kekule-potentials` to `kekule-mm`.
  `kekule_mm::openff::ParameterizedTopology::to_mm_system` lowers a
  parameterization to a `kekule_mm::MmSystem`, keeping the order of the bonds,
  angles, torsions and constraints so that rule identities stay readable by
  index; pair exceptions with both scales zero become exclusions and the
  others scaled pairs. Replace `OpenFfPotential::new(&parameters)?` with
  `MmPotential::new(parameters.to_mm_system()?)`, and
  `.with_charges(charges)?` on the potential with
  `MmPotential::new(parameters.to_mm_system()?.with_charges(charges)?)`.
  `OpenFfPotentialError` is an `OpenffError` of kind
  `OpenffErrorKind::Conversion`, whose detail is the old message and whose
  source is a unit error or a `kekule_mm::MmSystemError`; `OpenFfParameter` is
  `kekule_mm::MmParameter`. A self-pair or duplicate pair exception is
  `MmSystemError::SelfPair` or `DuplicatePair`, naming the atoms. The
  `openff_workflow` and `clean_up` examples are `kekule-mm` examples.
- **Breaking:** NAGL charges move from `kekule-openff` to the new
  `kekule-nagl` crate. Replace `kekule_openff::NaglModel` and
  `ModelIdentity` with `kekule_nagl::NaglModel` and `ModelIdentity`, and add
  `kekule-nagl` to the dependencies. `NaglModel::assign_charges` returns
  `kekule_nagl::NaglCharges` instead of `kekule_openff::ChargeAssignment`,
  which is removed; its `source()` is a `NaglSource` (`Lookup { inchi }` or
  `Inference`) and `model()` names the model. Its errors are
  `kekule_nagl::NaglError`, with the same kinds and messages, except that an
  invalid tag in a bundled normalization rule now reports
  `NaglErrorKind::Model`, not `ErrorKind::ForceField`. `kekule-nagl`'s
  `ash` feature enables the Ash model. `kekule-openff-ash` is unchanged; its
  published 0.3.x documentation still names
  `kekule_openff::NaglModel::ash()`, now `kekule_nagl::NaglModel::ash()`.
- **Breaking:** `EvaluationError::InvalidGeometry`'s `interaction` is
  `term`; `kekule-openff`'s `Interaction` is
  `kekule_mm::openff::ParameterAssignment`.
- **Breaking:** `kekule-potentials`' errors hold the shared payloads:
  `EvaluationError` and `MinimizationError` `IncompatibleTopology` are
  `TopologyMismatch(TopologyMismatch)`,
  `EvaluationError::GradientLengthMismatch` is
  `GradientCountMismatch(LengthMismatch)`, and
  `OpenFfPotentialError::AtomCountMismatch` is
  `kekule_mm::MmSystemError::ParameterCountMismatch(LengthMismatch)`,
  counted by the new `Countable` `Gradient`, `PartialCharge`, and
  `VdwParameter`; `PerAtomArray` is removed.
- **Breaking:** Facts that several errors report are shared payloads in
  `diagnostics`, with one message each: `IndexOutOfRange`, `LengthMismatch`,
  `TopologyMismatch`, `CapacityExceeded`, and `UnknownHydrogenCount`, counted
  by `Countable`. The variants that carried them as fields now hold the
  payload, in `AlignmentError`, `BondDihedralError`, `CoordinateStereoError`,
  `DenseArrayError`, `DsspError`, `HierarchyError`, `PeriodicError`,
  `PropertyError`, `SelectionError`, and `SolvationError`; a mismatch's
  `found` is `actual`.
- **Breaking:** `MoleculeIdKind` and `TopologyIdKind` are removed;
  `IdentifierCapacityExceeded` and `CapacityOverflow` are
  `CapacityExceeded(CapacityExceeded)`.
- **Breaking:** `ConjugationError` and `ResonanceError` `UnknownHydrogens`,
  `CipRankingError` and `CipAssignmentFailure` `UnknownHydrogenCount { atom
  }`, and `MolecularDescriptorError::MissingImplicitHydrogens` are
  `UnknownHydrogenCount(UnknownHydrogenCount)`.
- **Breaking:** `GeometryEditError` and `MeasurementError` merge into
  `structure::CoordinateError`.
- **Breaking:** `PeriodicBoxError` merges into `SolvationError`
  (`InvalidPadding`, `Cell`).
- **Breaking:** `AtomCorrespondenceError` and `SymmetryError` merge into
  `AlignmentError` (`LayoutMismatch`, `InvalidAtom`, `DuplicateAtom`,
  `AmbiguousLabels`, `SymmetryLimitExceeded`, `Perception`,
  `UnknownHydrogenCount`).
- **Breaking:** `DsspCodeError` is `DsspError::InvalidCode`.
- **Breaking:** "Issue" names only non-fatal report entries.
  `CipAssignmentIssue`, `StereoValidationIssue`, `ValenceIssue`, and
  `QueryStereoIssue` are `CipAssignmentFailure`, `StereoViolation`,
  `ValenceViolation`, and `QueryStereoViolation`, in `failures` and
  `violations` fields; `DelocalizationIssue` is gone; `MmcifWriteIssue` is
  `MmcifWriteErrorKind`; `MolfileInterpretationWarning` is gone: read
  `MolfileInterpretationReport::issues`.
- **Breaking:** Errors box a payload only to stay under 128 bytes:
  `SolvationError`'s `Cell`, `Position`, and `Build`, and
  `kekule-potentials`' `MinimizationError`'s `Evaluation` and `Position`
  are boxed.
- **Breaking:** `PropertyTableMut` is the one table guard: a topology draft
  returns `PropertyTableMut` where it returned `EditPropertyTableMut`.
- **Breaking:** `TopologyEditor::finish` returns the `Topology` with its
  `EditMap`, and `finish_with_correspondence` is gone; a no-op publication
  shares the source's layout.
- **Breaking:** `Bond`'s order is read with `Bond::order()`; the field is
  private.
- **Breaking:** `AtomSelection::contains_index` and
  `BondSelection::contains_index` are `contains`, which takes an index.
- **Breaking:** `Assembly::to_structure` returns an `AssemblyStructure`: the
  structure and an `AssemblyReport` of the bonds the build cut
  (`AssemblyCut`), the stereo copies lost to other generators' chains
  (`AssemblyStereoLoss`), and the disulfides it formed between copies
  (`AssemblyBond`).
- **Breaking:** Topology and structure edits keep fixed hydrogen counts
  whole. Deleting an atom or a bond, lowering an order, or cutting a subset
  gives a fixed neighbor a hydrogen per unit of lost valence; adding a bond or
  raising an order takes them back. Valence gained past the last hydrogen
  and the largest allowed valence is owed and fails publication
  (`TopologyEditError::HydrogenDeficit`). A gain takes
  radical electrons before hydrogens. A loss fills an atom only up to the
  smallest allowed valence it reaches, so a sulfoxide that loses its oxygen
  is a sulfide. `delete_atoms` and `delete_bonds` settle once for the whole
  set, as `Topology::subset` caps the survivors. A single bond to a metal
  trades a hydrogen; a dative bond trades none. A metal's count never
  changes. Counts past 255 fail with `HydrogenCountOverflow`.
- Edited drafts publish an added atom placed in a residue that holds earlier
  atoms after the last of them, so residues stay contiguous for the PDB
  writer. The editor's per-atom APIs keep handle order.
- The PDB writer refuses identifiers that are not printable ASCII
  (`PdbWriteErrorKind::InvalidChainId`, `InvalidResidueName`, and
  `InvalidInsertionCode`).
- **Breaking:** The PDB writer states every formal charge, `0` for a neutral
  atom. In a residue with hydrogens, readers take the `0` as evidence
  against a charged template.
- **Breaking:** The PDB and mmCIF writers compare each charge with the one
  their reader derives. A charge a reader would change, such as that of a
  neutral lysine `NZ` without hydrogens, fails under strict chemistry
  (`ChargeNotReadBack`) and is otherwise reported as
  `WriteOmission::FormalCharges`, which names the first such atom.
- **Breaking:** The PDB and mmCIF writers check for atoms the structure
  leaves unbonded that their reader bonds from distance: a standard polymer
  link or a disulfide whose atoms lie within bonding distance, as after an
  edit deletes the bond. Such a pair fails under strict chemistry
  (`InferredBond`) and is otherwise reported as
  `WriteOmission::InferredBonds`.
- **Breaking:** A PDB atom name starting in column 14 reads a one-letter
  element only in an entry that follows the alignment convention, where some
  short name starts in column 13 with a two-letter element. In an entry that
  pads every name, as GROMACS writes, ` CL1` without an element column is
  ambiguous and fails rather than reading as carbon. A name led by `H`, such
  as ` HG1`, reads as hydrogen. Only atoms without element columns count as
  evidence of the convention.
- **Breaking:** `CONECT` records repeated in every model state each model's
  bonds: the interpreted model takes its own, and other models' records no
  longer conflict with them.
- **Breaking:** A `CONECT`, `LINK`, or `_chem_comp_bond` single bond between
  a metal and a non-metal of one residue is dative only when the source or
  the residue's template flags coordination, or, in a residue with explicit
  hydrogens, when the non-metal's valence is allowed without it and not with
  it. Cisplatin reads with covalent chlorides and dative ammines, and a
  phosphonate phosphorus bonds covalently. A non-metal in a ring given as
  aromatic bonds takes the reading under which the ring localizes. Bonds no
  reading decides, such as a carbene's, and those of a residue without
  hydrogens stay covalent and are reported. A stated `_struct_conn`
  bond keeps its type. Between residues such a bond stays coordination. The
  PDB writer lists a metal bond within one residue only when a reader gives
  its order back, and otherwise fails or omits it.
- The mmCIF writer states the bonds of components no template covers as
  `_chem_comp` and `_chem_comp_bond` rows, with aromatic and
  metal-coordination flags, in place of `_struct_conn` rows. Components are
  grouped by upper-case identifier, as readers key them, and a dative bond
  without a metal stays a `_struct_conn` `metalc` row.
- PDB interpretation reports atoms whose element came from a template and
  unsigned charges.
- **Breaking:** `kekule_traj::io::ZeroBoxPolicy` (`Reject`, `NoCell`) replaces
  `xtc::XtcCellPolicy`, and `with_zero_box` replaces `with_cell_policy` on
  `XtcReadOptions` and `XtcWriteOptions`. `TrrReadOptions::with_zero_box`
  reads the box of zeros GROMACS writes without periodic boundaries as a
  frame without a cell.
- `TrrReadOptions::with_frames_without_positions` skips TRR frames that hold
  only velocities or forces under `UnsupportedContent::Report`. An indexed
  reader's open report counts them
  (`TrajectoryOpenNote::TrrFramesWithoutPositions`). They count against
  `TrajectoryIoLimits::max_frames`.
- A frame index records how many TRR frames without positions and XYZ
  frames with extra columns its frames cover. A reader opened from an index
  notes them and counts them against `max_frames`. Options that reject them
  refuse the index.
- **Breaking:** DCD readers read every complete frame in the file, whatever
  frame count `NSET` the header declares, as VMD and MDAnalysis do. An
  indexed reader's open report notes another count
  (`TrajectoryOpenNote::DcdFrameCount`). An imported index of fewer frames
  than `NSET` scans the rest.
- **Breaking:** XYZ trajectory readers read atom lines as `kekule::xyz`
  parses them: element symbols in any letter case, atomic numbers, LF, CRLF
  or CR line ends, and blank lines after the last frame.
  `XyzReadOptions::with_extra_columns` omits extended XYZ columns under
  `UnsupportedContent::Report`, and an indexed reader's open report counts
  those frames (`TrajectoryOpenNote::XyzExtraColumns`).
- **Breaking:** XTC and TRR steps read as unsigned 32-bit numbers, the low 32
  bits GROMACS writes, and the writers take steps up to 2^32 - 1.
- **Breaking:** XTC and TRR writers refuse a cell outside the GROMACS
  orientation, vector a along +x and b in the xy plane, as the DCD writer
  does. GROMACS reads only the lower triangle of the box. All three writers
  take elements above the diagonal within a billionth of the longest
  vector, such as a fit's rounding, as zeros.
- With the `parallel` feature, perception perceives the unique molecules
  in parallel; the result and the error are those of one thread.
- Edits publish faster, with the same result. The fragments of a split
  molecule are built over per-atom arrays. Appended residues and sites share
  their source's labels, or copies of them when the source's tables hold many
  more rows. The sites a chain rename changes get their new rows in one table.
  An atom added to a residue finds its place from the added sites and their
  residues, without a scan of every atom: attaching one atom to a ligand of a
  structure of 100,716 atoms publishes in 5.6 ms instead of 15.7 ms.
- Native files read and write faster, with the same bytes and equal results.
  The reader takes atoms, bonds, and value columns in bulk, and residues and
  sites that store equal labels share one row of them. The writer finds each
  node's labels once, and the checksum takes 16 bytes per step. A structure
  of a million atoms with full site labels reads about 2.8 times faster,
  holding less than half the memory, and writes about 1.4 times faster.
  Input that ends inside a column read in chunks fails at the chunk's start,
  and a `NativeReadOptions::max_input_bytes` limit inside that chunk is
  reported instead of the early end.
- **Breaking:** `kekule::solvation` is `kekule::build`, the module that
  builds simulation systems from a structure: `SolvationError` is
  `SystemBuildError`, `SolvationReport` is `SolventReport`, `SolvationRadii`
  is `SoluteRadii`, and `SolvationChargeBasis` is `SoluteChargeBasis`.
  `add_periodic_box`, `solvate`, their options, and every message are
  unchanged. Replace `kekule::solvation::` with `kekule::build::`. The
  TIP3P converter is `tools/build/convert-tip3p.ps1`.
- **Breaking:** `kekule-potentials`' `ComponentKind` and `InteractionKind` are
  the open, validated `ComponentKey` and `TermKey`. A custom key is
  namespaced, `[a-z][a-z0-9_]*` segments joined by `.` (`alpb.polar`), at most
  `MAX_KEY_LEN` bytes; a bare word is valid only as one of the well-known
  constants (`ComponentKey::BONDS`, `ANGLES`, `PROPER_TORSIONS`,
  `IMPROPER_TORSIONS`, `VAN_DER_WAALS`, `ELECTROSTATICS`, and the new
  `SOLVATION`; `TermKey::HARMONIC_BOND`, `HARMONIC_ANGLE`, `COSINE_ANGLE`,
  `PROPER_TORSION`, `IMPROPER_TORSION`, `INVERSION`, `NONBONDED_PAIR`, and the
  new `SOLVATION`), so `"bond"` fails with `KeyError`, whose message names the
  kind of key and quotes at most 64 characters (`"bond" is not a valid
  component key.`). `ComponentKey::from_static` and `TermKey::from_static`
  build keys in constant contexts, rejecting invalid text at compile time, so
  a potential can list its keys in a `static`. Cloning a key never allocates.
  Keys parse from their text (`FromStr`, `TryFrom<&str>`); built-in keys
  display their former phrases, so messages are unchanged, and custom keys
  display quoted; `ComponentKind::name` is that `Display`, and `as_str` gives
  the key's text. `EnergyComponent::kind` and `ComponentEvaluation::kind` are
  `key`, returning `&ComponentKey`; `Energy::component` takes `&ComponentKey`;
  `EnergyComponent` is no longer `Copy`.
  `EvaluationError::InvalidGeometry::term` is a `TermKey` and
  `EvaluationError::DuplicateComponent` holds a `ComponentKey`.
  `InteractionKind::Restraint` has no constant; name such a term with a key of
  its own, such as `TermKey::new("mylib.wall")`.
  - Migrating an outside potential, such as an implicit solvent crate:
    replace `ComponentKind::X` with `ComponentKey::X` and compare keys with
    `==` instead of matching them; name custom components with namespaced
    keys (`ComponentKey::from_static("alpb.polar")`); build components with
    `EnergyComponent::new`; and combine with another potential through `Sum`
    instead of appending its components by hand. A potential that returns a
    decomposed energy must declare those keys, in order, in
    `Potential::component_keys`; `Sum` rejects a part whose energy has
    undeclared components.
- **Breaking:** `kekule-potentials` names energy components, `Sum` part
  labels, and singular terms with plain `&'static str` names that each
  potential defines, as `SPEC.md` states. `ComponentKey`, `TermKey`,
  `MAX_KEY_LEN`, and `PotentialErrorKind::InvalidKey` are removed, and nothing
  validates a name. The well-known names are constants of the new
  `names::components` (`BONDS`, `ANGLES`, `PROPER_TORSIONS`,
  `IMPROPER_TORSIONS`, `VAN_DER_WAALS`, `ELECTROSTATICS`, `SOLVATION`) and
  `names::terms` (`HARMONIC_BOND`, `HARMONIC_ANGLE`, `COSINE_ANGLE`,
  `PROPER_TORSION`, `IMPROPER_TORSION`, `INVERSION`, `NONBONDED_PAIR`,
  `SOLVATION`) modules, whose values are their former texts (`"bonds"`,
  `"harmonic_bond"`). `Potential::component_keys` is `component_names`,
  returning `&[&'static str]`; `EnergyComponent::key` is `name` and
  `EnergyComponent` is `Copy` again; `ComponentEvaluation::key` is `name`;
  `Energy::component` takes `&str`; `Sum::parts` yields `&'static str`
  labels and `SumBuilder::with_part` takes one. The payloads of
  `EvaluationErrorKind::InvalidGeometry::term`, `DuplicateComponent`,
  `UndeclaredComponents::part`, and `PotentialErrorKind::DuplicateLabel`,
  `PartTopologyMismatch::part`, and `DuplicateComponent` are `&'static str`;
  `PotentialErrorKind::DuplicateComponent::key` is `name`, and the variant
  gains `first`, the label of the earlier part that has the component.
  `SumBuilder::with_prefixed_components` and `PotentialErrorKind::PrefixedKey`
  are removed: a prefixed `<label>.<name>` cannot be a `&'static str`. The
  component names of a sum's parts must stay distinct; a caller who needs
  each part's own energy evaluates the parts of `Sum::parts`. `AlpbPotential`
  and `GbsaPotential` keep their component names (`alpb.shift`,
  `gbsa.surface`), now `&'static str` constants.
  - Messages quote a name instead of showing a phrase: `The harmonic bond of
    atom 0 and atom 1 has coincident atoms.` is `The "harmonic_bond" term of
    atom 0 and atom 1 has coincident atoms.`, and `The solvation term of …`
    is `The "solvation" term of …`; `Two parts of the sum are labeled
    bonds.`, `The solvation part has a different topology layout.`, `The
    energy decomposition repeats the van der Waals component.`, and `The
    solvation part returned energy components other than the ones it
    declares.` quote `"bonds"`, `"solvation"`, and `"van_der_waals"`.
    Messages that named a custom name already quoted it and are otherwise
    unchanged. A repeated component of a sum also names the part that has it
    first: `The "alpb.model" part repeats the van der Waals component.` is
    `The "alpb.model" part repeats the "van_der_waals" component of the
    "test.vdw" part.` The messages `"…" is
    not a valid component key.`, `"…" is not a valid term key.`, and `Cannot
    prefix the components of the … part.` are gone with their errors.
- **Breaking:** `ForceField::rosemary` compiles `openff-3.0.0-rc1.offxml`, not
  `openff_no_water-3.0.0-alpha2b.offxml`. It adds rigid OPC3 water and xenon,
  gives the nine monatomic ions their OPC3 parameters, and keeps every other
  rule. Water gets library charges, three constraints and the generic hydroxyl
  bond and angle terms. Rules of another water model appended to it conflict
  with OPC3's H–H constraint unless they set one of their own.

### Removed

- **Breaking:** Multi-frame XYZ is read only by `kekule-traj`, against a
  caller's topology. `kekule::xyz` keeps the readers of one frame, which
  `XyzReadOptions::frame` selects, `write` and `write_to` of one structure,
  `XyzFrameWriter`, and the frame grammar in `xyz::frame`. `XyzDocument`,
  `XyzFrame`, `XyzAtom`, `XyzFrames`, `XyzParseOptions`, `xyz::parse_str`,
  `xyz::parse_reader`, `xyz::frames`, `XyzDocument::interpret_structure_set`,
  `XyzStructureSetInterpretOptions`, `XyzStructureSetInterpretation`,
  `XyzSource::structure_set`, and `From<&StructureSet>` for `XyzSource` are
  removed. To read the frames of a file, read its first frame with
  `xyz::read_record_with` and `XyzFrameSelection::First` for the topology, then the
  frames against it with `kekule_traj::io::read_structure_set`, `XyzReader`,
  or `IndexedXyzReader`. These check that each frame lists the topology's
  elements but do not infer its bonds again, so frames whose distances give
  other bonds no longer fail. Write the geometries of a set as frames with
  `kekule_traj::io::write_structure_set` or `write_structure_set_to`, or an
  `XyzWriter`: they write each frame once it is checked rather than checking
  the whole set first, and refuse a set's own properties under every policy;
  like `xyz::write`, they leave out and report occupancies and B factors
  under every policy. The parse limits are
  `XyzReadOptions::max_input_bytes` and `max_atom_records`, with defaults
  `XyzReadOptions::DEFAULT_MAX_INPUT_BYTES` and `DEFAULT_MAX_ATOM_RECORDS`;
  reading still parses every frame against them, but keeps only the
  selected one. `kekule_traj::io::xyz::XyzWriter::new_with` takes an optional
  `Perception` after the topology, which its report reads inferred hydrogen
  counts from, as `XyzSource::perception` does, and fails for one of another
  topology; the format-agnostic writers take none. `kekule-traj` depends on
  `kekule-chem` for it.
- **Breaking:** `SmilesRecords::new`, `SdfRecords::new`, and
  `XyzFrames::new` are removed: `smiles::records`, `sdf::records`, and
  `xyz::frames` open a record stream.
- **Breaking:** `XyzFault::MissingField`, `NotNumber`, and `NotFinite` are
  replaced by `XyzFault::AtomLine(AtomLineFault)`, which carries the same
  fault; messages are unchanged.
- **Breaking:** `WaterModel` and `SolventOptions::water_model` and
  `with_water_model` are removed: `solvate` adds TIP3P water, the one model
  it had.
- **Breaking:** The `kekule-openff` crate; see "Changed".

- **Breaking:** The parsed records of the PDB, Molfile, and SMILES documents
  are private: `PdbAtom`, `PdbAtomKind`, `PdbConect`, `PdbCryst1`, `PdbLink`,
  `PdbModel`, `PdbPartner`, `PdbRecord`, `PdbSsbond`, `PdbTer`; `MolfileAtom`,
  `MolfileAtomParity`, `MolfileBond`, `MolfileBondOrder`,
  `MolfileBondStereo`, `MolfileHeader`, `MolfileRadical`,
  `MolfileStereoGroup`, `MolfileStereoGroupKind`; `SmilesCxField`,
  `SmilesCxFieldKind`, `SmilesCxStereoGroupKind`, `SmilesDocumentToken`,
  `SmilesDocumentTokenKind`; and the document methods that returned them,
  with `SmilesDocument::fragment_token_ranges`. Interpret the document and
  read the structure or molecules.
- **Breaking:** The built-in bounds `query::MAX_QUERY_*`,
  `smiles::MAX_CANONICAL_*`, and `smiles::MAX_DIRECTIONAL_*`, which no option
  sets; `LimitExceeded` states the bound that was reached. Also
  `perception::valence::represented_valence`.
- **Breaking:** `Default` of `MoleculeCorrespondence`, `EditCorrespondence`,
  `SubstructureMatchWork`, and the interpretation
  reports of Molfile, SDF, SMILES, and structures: a report comes from the
  operation it describes.
- **Breaking:** `kekule-potentials` has no backends and no features: the
  `openff` module (`OpenFfPotential`, `OpenFfPotentialError`,
  `OpenFfParameter` and the `openff::ComponentEvaluation` re-export) and the
  `openff` feature are removed, and the crate depends only on `kekule`.
  Depend on `kekule-mm` instead; see the OpenFF entry under Changed.
- **Breaking:** `descriptors::HydrogenCountPolicy`. `molecular_formula`,
  `average_mass`, and `monoisotopic_mass` take only the molecule and count
  every hydrogen; an inferred count without valence perception fails with
  `MolecularDescriptorError::UnknownHydrogenCount` instead of being omitted.
  Perceive first, or use a perceived topology.
- **Breaking:** `Ensemble`, `EnsembleMember`, its views, `EnsembleIter`,
  `EnsembleError`, `Ensemble::from_models`, and `from_molecule_positions`;
  build a `StructureSet` (`from_structures`, `from_geometries`) and its log
  weights.
- **Breaking:** `Trajectory`, `TrajectoryFrame`, their views, `TrajectoryIter`,
  `TrajectoryError`, and `MissingTimePolicy`; use a `StructureSet` whose
  geometries carry their times and steps.
- **Breaking:** `Trajectory::into_ensemble`; use `StructureSet::select` and
  `clear_velocities_and_forces`.
- **Breaking:** `read_trajectory`, `write_trajectory`, and `FrameBuffer`'s
  `into_trajectory` and `frame_mut`; use `read_structure_set`,
  `write_structure_set`, and a `Geometry` that a streaming reader fills.
- **Breaking:** `interpret_ensemble`, `StructureEnsembleInterpretation`,
  `sdf::ensemble`, and `MmcifBlockSource::ensemble`; use
  `interpret_structure_set`, `StructureSetInterpretation`, and `structure_set`.
- **Breaking:** `kekule_traj::analysis::AsFrameView`; pass a `StructureView`.
- **Breaking:** `StructureError::InvalidWeight`; log weights are checked by
  `LogWeightError::NonFinite`.
- **Breaking:** `DcdWriter::finalize`; `finish` and `TrajectoryWriter::flush`
  write the frame count.
- **Breaking:** `MmcifWriteErrorKind::MissingAtomProvenance`; the mmCIF
  writer writes atoms without provenance as it does unsourced structures.

### Fixed

- Reading alternate locations, neighbouring polymer residues whose link
  atoms (`C` and `N`, or `O3'` and `P`) carry alternatives of the same
  labels take one label, ranked by their mean occupancy, instead of each
  taking its own most occupied one. Residues whose link atoms carry
  different labels are chosen apart, since one label along the run would
  drop one of the two link atoms. In 7LPM, residues 127, 128 and 129 took
  B, A and C, so the peptide bonds between them were not perceived and
  Leu129 read as a small molecule. Residues that an override or a group of
  `AltLocSelection` names are chosen as before.
- A water written without hydrogens, as `O` in SMILES, is classed as
  `MoleculeClass::Water`, as `[OH2]` and `[H]O[H]` already were, so the
  selection term `water` and removing water by class find it. An oxygen in a
  residue is still classed by the residue's name.
- Molfile and SDF read element symbols in any case, as the wwPDB ligand files
  write `CL` and `FE`, and `D` and `T` as hydrogen with mass number 2 and 3.
  Each such atom is reported by a note. Symbols that name no element in any
  case are still refused.
- Writing a Molfile or SDF no longer fails with "Molfile cannot encode stereo
  element" for a stereocenter whose hydrogen count is inferred, as after
  `materialize_coordinate_stereo` on a structure read from mmCIF or PDB.
- The tautomers guide warns that finding duplicates by canonical tautomer
  merges enantiomers whose centre tautomerizes, and shows how to keep them
  apart.
- Canonical SMILES and canonical tautomers (`tautomers::canonical_tautomer`,
  `enumerate_tautomers`) no longer depend on whether the caller ran
  `stereo::cleanup::cleanup_stereo`. They read stereo without what cleanup
  removes, so a subset that leaves a center with two equal substituents
  writes no configuration there and no tautomer carries it;
  `TautomerSet::cleared_stereo` names it. A topology cleanup does not change
  gives the same output as before. Canonical SMILES of molecules with stereo
  costs more, since it runs the cleanup analysis. CIP descriptors already
  agreed for every element cleanup keeps and are unchanged.
- Canonical SMILES of one molecule no longer depends on whether the caller
  passed a perception: L-alanine was `C[C@H](N)C(O)=O` without one and
  `C[C@H](N)C(=O)O` with one. Both now give the second.
- The PDB writer writes atoms in topology order again and fails with
  `PdbWriteErrorKind::NonContiguousResidue` for a residue whose atoms are
  not consecutive, as an edit that appends atoms to a residue leaves it,
  instead of regrouping its records.
- The PDB writer names the atoms of a water outside the hierarchy, such as
  one built from SMILES, `O`, `H1` and `H2`, as the mmCIF writer does, so it
  reads back; the generated names `H1`, `O2` and `H3` failed against the
  `HOH` template.
- A ring fused onto atoms the same placement draft added takes their fixed
  hydrogen counts down, as it does at the draft's source atoms, so a
  one-draft build no longer leaves them over-valent.
- `AlpbPotential::new` accepts nitrogen drawn with five bonds, such as
  `[H]C([H])([H])N(=O)=O`, typing it as its charge-separated form; it failed
  to perceive its valence.

- NAGL charges and OpenFF parameterization no longer refuse a bare metal
  ion with unpaired electrons, such as `[Cu+2]`, as a radical. NAGL still
  refuses its element; a force field may have parameters for it.
- SMILES reads ring bonds with equal directional marks at both ends, such as
  `C\C=C/1OC(=C(O)C/1=O)C`, which failed. OpenSMILES has both ends repeat one
  symbol, so the marks state one direction, from the opening atom to the
  closing one. This is how the wwPDB Chemical Component Dictionary writes
  them; its InChIs confirm it. RDKit reads the closing mark from the closing
  atom instead, the opposite configuration. `/1` and `\1`, each relative to
  its own atom, still state one direction too.
- SMILES directional marks on both sides of a carbonyl or another double bond
  with a terminal atom, as in `C/C=C/C(=O)\C=C/C`, belong to the double bonds
  next to it and no longer fail as conflicting.
- A SMILES `@` or `@@` at an atom that a multiple bond leaves with fewer than
  four neighbors, such as `CC=[C@@]1CCCCC1`, is dropped and named by
  `SmilesInterpretationReport::omitted_tetrahedral_stereo` instead of failing
  the input. Marks at both atoms of the bond, the cis/trans notation that
  OpenSMILES proposes, still fail, with an error that says so.
- The mmCIF and PDB writers write the metal donors of clusters without a
  template, such as the sulfides of 3U7Q's iron-molybdenum cofactor. Readers
  fix them at no hydrogens, and the writers refused the count.
- The mmCIF writer writes B factors without the noise of their unit
  conversion: `13.77`, not `13.769999999999998`.
- The mmCIF writer lists every component that the chains of one entity have at
  a place of its sequence in `_entity_poly_seq`, not only the first chain's.
- A bond to another residue on an atom whose template leaves it no hydrogen
  to give no longer gives the atom an impossible valence, for templates of
  the caller's library as well: a carbon opens its double or triple bond, so
  a ketone bound to a serine is the hemiketal, and another atom takes a
  charge, so the boron of a boronic acid bound to a serine takes -1. Each
  such residue is reported.
- A residue whose model has one hydrogen more on the nitrogen of an imine or
  amidine than its template, such as benzamidine as benzamidinium, takes +1
  there instead of failing to read.
- Preparation for NAGL counts a nitrogen's or phosphorus' valence as RDKit
  does: fixed hydrogens count, and dative and zero-order bonds count
  nothing. A nitro group on an atom that also has such a bond is
  charge-separated, and a five-bonded nitrogen with an implicit hydrogen is
  reported for that hydrogen; both failed with "Cannot perceive the
  molecule."
- A standalone Molfile keeps SDF data items after `M  END` in
  `MolfileDocument::data_fields` instead of failing interpretation, so the
  molfiles ChEMBL publishes, whose last item ends the input without a blank
  line, read again. Other text after `M  END`, such as a `$$$$` line and a
  second record, is still unsupported content.
- Stereo candidate detection and `cleanup_stereo` skip the per-center
  symmetry refinement for centers whose ligands the constitution already
  tells apart: on a 300-residue alanine peptide with explicit hydrogens they
  take milliseconds, not a minute.
- Adding a hydrogen, attaching an atom or fragment in a hydrogen's place,
  fusing a ring, and settling at a stored stereocenter realize its
  configuration where the placement decides it: the hydrogen of a center
  drawn flat with a wedge stands on the side the wedge says, not on a fixed
  side. `PlacementError::StereoPlacement` names a center no placement can
  realize.
- Changing the C-O bond of an alcohol read with fixed hydrogen counts to
  double is no longer refused at publication; the center goes and is
  reported.
- A Molfile written with 3D coordinates marks each stereocenter with the
  wedge or hash that gives its configuration in the xy projection too, so an
  editor that drops z no longer shows the enantiomer.
- PDB and mmCIF interpretation no longer changes a residue's chemistry
  silently; every case is reported ([protonation](docs/protonation.md)):
  - Residues without hydrogens take an assumed state (`ProtonationAssumed`,
    once per structure, by component). Acid groups take their pH 7 state in
    every residue, ligands included: carboxylates, phosphates, phosphonates,
    sulfonates and sulfates. Polymer residues also take the ammonium of a
    true N terminus and neutral NE2-protonated histidine. Ligand amines and
    bases keep the template. **Breaking:** an X-ray protein's net charge
    changes.
  - An N terminus is an ammonium only at a chain's true start. A linking
    `N`, `C`, `P` or `O3'` whose neighbour the sequence has but the model
    lacks, by `_entity_poly_seq` or `SEQRES`, keeps its bonded hydrogen
    count (`PolymerLinkMissing`): an `N` after a gap is an amide. Only a
    sequence makes a gap, and the model's terminal atoms (`H1`-`H3`, `OXT`,
    `HXT`, `H5T`, `H3T`, `HO5'`) end a chain whatever it says.
  - The mmCIF writer writes `_entity_poly_seq`, and each polymer molecule
    of a chain without a source asym is an asym of its own. The PDB writer
    writes `SEQRES` for a chain whose sequence has residues the model
    lacks or that a chain break opens inside, with the residues' names
    where known and `UNK` elsewhere. PDB
    `SEQRES` chains are polymer entities of the provenance
    (`StructureProvenance::polymer_entities`).
  - The PDB writer writes `TER` after the last polymer residue of each
    hierarchy chain holding amino acids or nucleotides, so polymer chains
    that share a letter stay apart. A ligand bonded to the polymer, such as
    retinal, follows the `TER` and reads as no polymer residue, as does a
    sequenced `HETATM` residue without a polymer template or linking atom,
    which readers cannot place. Another
    chain with the letter continues the chain before it. Sequenced residues
    are `ATOM` records, also one a chain break leaves a molecule of its own.
  - PDB polymer residues take label sequence numbers, their places in the
    `SEQRES` sequence or else their record order.
  - A hydrogen the model lacks deprotonates only a strong acid. On a
    nitrogen, an alcohol, a phenol or a thiol it is missing
    (`HydrogensMissing`), not a negative charge. A stated charge or metal
    coordination deprotonates a phenol or a thiol.
  - A cationic nitrogen with its neutral count of hydrogens is the neutral
    base, as lysine `NZ` with two hydrogens, or one with none where that
    count is zero (`ProtonationFromHydrogens`).
  - A hydrogen that fills an absent template atom's place, as `HO5'` at a
    5' end without phosphate, is no positive charge.
  - A hydrogen and a deuterium within 0.6 Å of each other are alternates
    of one site when their alternate locations differ or their occupancies
    sum to at most one. The selected location holds the site; otherwise
    the larger occupancy stays, the deuterium on a tie. The other is
    reported (`AlternateLocationOmitted`).
  - An acid oxygen the template already charges keeps that charge without
    its hydrogen, as heme's carboxylates. With it, the charge follows the
    hydrogen: a template charge the atom's bonds and hydrogens cannot hold
    takes the nearest allowed charge towards zero
    (`ProtonationFromHydrogens`). Without hydrogens a residue of a
    polymer template, in a chain or alone, takes the variant that charges
    the fewest atoms, so a C-terminal histidine stays neutral, and the one
    that gives the stated charges comes first: histidine with `NE2` +1 is
    the imidazolium. A free amino acid is the zwitterion.
  - Without a sequence, a break between residues next to each other, by
    mmCIF label sequence numbers or in one PDB run between `TER` records
    and chain or segment changes, is a gap unless either side shows a true
    end. In PDB, a polymer residue numbered lower than the one before it,
    or of another linkage, also ends a run unless a link joins the two.
  - PDB `SEQRES` places a chain with substituted residues, at most a tenth,
    and caps it does not list. A sequence that places nothing is reported.
    The PDB writer writes
    no `SEQRES` for a chain letter several chains share.
  - The mmCIF writer names chains without a label, as blank PDB chains,
    `A`, `B`, and so on.
  - Terminal hydrogens `H1`-`H3`, `HT1`-`HT3`, `HN1`-`HN3`, `HO5'`, `H5T`,
    `H3T` and `HO3*` bond by name (`BondEvidence::HydrogenName`).
  - A stated charge holds where the atom holds it at an allowed valence.
    One that another resonance form gives, as `OD1` -1 of an aspartate or
    `NE2` +1 of a histidine, moves the double bond, and a double bond
    between a stated cation and anion becomes single
    (`StatedChargeResonance`). In a residue without hydrogens a stated
    charge sets the hydrogen count (`StatedChargeKept`); in one with
    hydrogens no hydrogen is added for it. Other stated charges are
    replaced (`StatedChargeRejected`). A stated 0 in a residue without
    hydrogens is no evidence.
  - Unknown template charges, such as heme iron, are reported
    (`TemplateChargeUnknown`).
  - Metal coordination to another residue replaces a hydrogen on acids,
    thiols, aromatic ring nitrogens and cationic nitrogens
    (`HydrogenReplacedByCoordination`): zinc-bound cysteine is a thiolate.
    A carboxylate bound through either oxygen keeps its template, and an
    amine with a neutral template keeps its hydrogens.
  - Hydrogens with zero occupancy in observed residues are not read
    (`ZeroOccupancyHydrogens`).
  - Aspartic and glutamic acids protonated on `OD1` or `OE1` read as the
    bundled variants `OD1-protonated` and `OE1-protonated`.
  - Missing template atoms are reported (`AtomsMissing`); a terminal `OXT`
    or `OP3` that nothing replaces leaves its atom without a hydrogen in its
    place (`TerminalAtomMissing`), so a C terminus is no aldehyde. The
    mmCIF and PDB writers write such fixed hydrogen counts, which readers
    fix again, and take the readers' component library
    (`MmcifWriteOptions::components`, `PdbWriteOptions::components`).
    **Breaking:** `PdbWriteOptions` is no longer `Copy`.
  - Residues without a template take the block's `_chem_comp_atom`
    charges; nitro, nitrate, N-oxide and azide oxygens or nitrogens take
    -1 rather than a hydrogen; single atoms and metal residues that nothing
    charges are reported (`TemplateMissing`).
  - Force-field templates name their force field (`Component::force_field`)
    and keep the protonation their residue names state.
- The mmCIF writer keeps a chain without an author ID one author chain. All
  its asyms take the chain's asym ID as `auth_asym_id`, so the ions of a
  simulation's segment `ION1` read back under `ION1`, not each under its own
  name. Where another chain states that name, the chain takes it with a
  serial, `ION1-2`, so two chains never read back as one; so does a molecule
  outside the hierarchy. Asyms of one component are one non-polymer entity,
  and all waters one water entity, instead of an entity per asym. A
  placeholder component that names no one chemistry, such as `LIG` or
  `UNL`, is one entity per chemistry (atoms, charges, hydrogens, and
  bonds). A site without an author ID takes the one the rest of its chain
  states.
- Hydrogens that placement adds (`add_hydrogens`, `attach_atom`,
  `attach_fragment`) take the name the residue's template gives a hydrogen
  on their atom (`HA` on `CA`, `HB2` and `HB3` on `CB`), or a free terminal
  name readers bond to it. No new atom takes a name the template places on
  another atom: a hydrogen on `CA` was `H2`, which readers bond to the
  peptide `N`, so the written hydrogen read back with two bonds and the `N`
  charged. Hydrogens added to rubredoxin, adenylate kinase, and KRas now
  read back from mmCIF with their bonds, charges, and hydrogen counts.
  A name is taken when an atom holds it under an older name, so a
  hydrogen added beside a `1HB` is `HB3`, not a second `HB2`.
  `next_atom_name` and the mmCIF writer's names for unnamed sites skip
  template names too.
- The mmCIF writer gives a residue an edit added to a chain an asym of its
  own, as an instance of its kind: a sodium added to rubredoxin's iron asym
  is no longer written as part of the iron's asym and entity, and a ligand
  added to a protein chain read from mmCIF no longer fails. With the source's
  provenance, an added residue or water of a source entity's component and
  chemistry is an instance of that entity, also outside the hierarchy.
  Only the source's polymer takes the provenance's sequence; a peptide added to
  its chain is numbered by its own residues, not extended by the source's.
- The mmCIF writer writes structures it failed on without their provenance:
  a residue of an amino acid that a chain break leaves alone stays in its
  polymer asym (7LPM), a saccharide of several residues is a branched
  entity (7X9L), and waters whose author numbers repeat in a chain take a
  second asym rather than failing with `DuplicateAtomIdentity`. A free
  residue that states a polymer's asym but no place in its sequence fails
  with `ConflictingAsymEntityClassifications` instead of joining it.
- Without provenance, the mmCIF writer makes only the monomers of a chain's
  sequence polymer residues. A ligand bound to a polymer, as sotorasib to
  KRas (6OIM) or retinal to its opsin (6G7L), was written into the polymer
  asym without a `label_seq_id`; it is a non-polymer instance of its own.
  Glycans bound to a protein are branched entities, one asym each, rather
  than a non-polymer entity per saccharide (7UKO). The pieces of a chain
  that a chain break splits, numbered by one `SEQRES` sequence, are one
  polymer asym. Partly modelled instances of one component, as 6G7L's
  seven monooleins read from PDB, are one entity rather than seven.
- Without provenance, the mmCIF writer no longer loses the links of a chain
  whose monomers no residue class names. Residues that state their places
  and bond each other are polymer residues in a molecule of any class, so
  the D-peptide of 7B3K and the modified DNA strand of 1K1H are polymers.
  They were non-polymer asyms, and their peptide and phosphodiester bonds
  did not read back. Only polymer rows state a `label_seq_id`, and every
  bond between residues of other entities is written.
- With a PDB reader's provenance, the mmCIF writer writes a glycan as a
  branched entity, as it does without it, rather than a
  non-polymer entity per saccharide (7UKO, 7X9L).
- The mmCIF writer writes a structure an edit added atoms to with its
  followed provenance (`follow_edit`, `follow_append`), instead of failing. Atoms
  without provenance, such as added hydrogens, join their residues' rows, and
  a residue or molecule of such atoms alone is written as without provenance.
  The provenance's coordination and entities still apply, so hydrogens added to
  rubredoxin keep its four `metalc` rows.
- A double or triple bond the source states between aromatic atoms is their
  pi bond: `c1=cc=cc=c1`, `c1=ccccc1`, and a Molfile ring of bond types 2
  and 4 read as benzene, not as a ring of six double bonds or a cumulene.
  At an atom with no valence for a further pi bond, such as the charged
  carbon of a phenyl cation or anion or a neutral boron, the stated bond is
  that pi bond and the atom takes no hydrogen.
- A residue whose block's own bond table states ring bonds as `arom`, as
  Maestro writes them, reads as its hydrogens give it when they select a
  protonation variant: an ND1-protonated histidine named `HIS` keeps its
  aromatic ring instead of a ring of single bonds with four implicit
  hydrogens. Localization alone orders the bonds a source states as
  aromatic, whatever order another step gave them.
- An aromatic O, S, Se, or Te with a +1 charge and no hydrogen count takes
  no hydrogen, as pyridine nitrogen does, so V2000 pyrylium,
  thiopyrylium, and 1,3-dithiolium interpret.
- Every SMILES writer brackets an aromatic atom whose hydrogens a reader
  would not infer, as the `[pH]` of 1H-phosphole, instead of only aromatic
  nitrogen.
- A wedge that marks no stereocenter or axis is dropped and reported, and so
  is a directional mark without a partner across a double bond that can have
  E/Z, instead of failing interpretation.
- A wedge that marks stereo kekule cannot represent is dropped and reported
  with the reason (`UnrepresentableStereoReason`): its atom has a zero-order
  or dative bond or more than four neighbors, or ends several candidate axes.
- Molfile wedges, hashes, and wavy marks on aromatic (type 4) bonds are
  read, and an atropisomer wedge on a ring bond means the same whichever
  Kekulé structure localization picks.
- A Molfile flat drawing whose chiral flag is unset keeps its drawn
  configurations absolute and reports them. 3D records,
  whose coordinates specify configurations, never have this issue.
- XYZ interpretation states that bond orders and charges are unknown and
  reports atoms with more single bonds than their largest valence. Two
  non-metal atoms beyond the radii sum plus 0.3 Å bond only within their
  valences, so the bridgeheads of
  bicyclo[1.1.1]pentane stay unbonded, and a metal and a carbon bond only
  within the sum plus 0.2 Å, so a chelating carboxylate's carbon stays
  unbonded to its sodium or potassium. A metal and a carbon up to 0.45 Å
  beyond the sum, as Li and C in methyllithium's tetramer, are reported
  unbonded.
- A neutral atom whose bonds imply a charge, in a Molfile or a residue
  without template charges, takes it instead of hydrogens and reports it.
  An onium centre, with more
  bonded neighbors than its default valence such as the sulfur of
  trimethylsulfonium, takes +1. An atom with more bonds than any neutral
  valence allows, such as a quaternary nitrogen, takes +1 or -1, now in
  Molfiles too. SMILES keeps the OpenSMILES hydrogen of `CS(C)C`.
- A singly bonded chalcogen with no other non-metal neighbor, or a boron or
  aluminium neighbor, of such an atom takes -1 with its +1, so DMSO, a
  phosphine oxide, trimethylamine N-oxide, or a nitro group drawn with a
  single bond, and a phosphine-, amine-, or THF-borane, keep their formula
  and net charge, and both atoms are reported.
- A non-metal atom bonded to metals whose bond valence its element does not
  allow, but would with some of those bonds not counted, takes no hydrogens
  and keeps its charge: a phosphine on palladium, a sulfide bridging three
  iron atoms, or DMSO on ruthenium through sulfur or oxygen, and is
  reported.
- PDB and mmCIF interpretation leaves an onium centre without such a
  neighbor neutral in a residue whose bonds have no stated order, from atom
  distances or from records without orders, and reports the hydrogens it
  took.
- Valence perception infers no hydrogens on alkali, alkaline-earth, and
  p-block metals, polonium included, so a lone Na, Mg, or Al is no longer
  NaH, MgH2, or AlH3 and adding hydrogens adds none. Molfile and PDB or
  mmCIF interpretation report one whose valence its element does not allow,
  unbonded or under-bonded, as tin with three carbons.
- A hydrogen atom joined only by zero-order or dative bonds, as a hydride on
  iron, infers no hydrogen of its own, so it is FeH, not FeH2.
- Molfile writers state the valence of every atom whose inferred count a
  reader would read otherwise: an onium centre's hydrogens, and the none of a
  metal or of a hydride joined by a dative bond. They write a dative bond
  toward its metal end, which readers take as its acceptor, and reject a
  dative bond whose non-metal acceptor has hydrogens, which readers that
  count the bond there would lose.
- The unknown hydrogen count error names permissive validation as the way to
  perceive valence when strict validation fails.
- Placement counts two radical electrons as one domain, so carbenes and
  nitrenes, singlet or triplet, are bent instead of linear.
- `explicit_hydrogens` and `total_hydrogens` no longer count hydrogens joined
  by zero-order or dative bonds, which valence does not count.
- PDB and mmCIF interpretation reads disulfide-bonded cysteines with explicit
  hydrogens as neutral: a covalent link to another residue takes the place of
  as many hydrogens as its order, as a disulfide replaces `HG`, instead of
  making the `SG` a thiolate. `SSBOND`, `CONECT`, and `_struct_conn` disulfides all read so.
- Cysteine `SG` atoms within bonding distance that carry no hydrogen and no
  stated link form a disulfide, with `BondEvidence::Disulfide` and an
  issue; turning distance inference off turns it off.
- A residue whose name neither the caller's nor the bundled templates define
  takes the AMBER, else the CHARMM, template of that name when the template
  names all its heavy atoms, so AMBER `CYX` reads without
  `ComponentLibrary::amber`, and is reported. The PDB and mmCIF writers leave
  out the bonds such a template gives.
- A dictionary residue under CHARMM atom names, such as an isoleucine with
  `CD` or a C-terminal residue with `OT1` and `OT2`, reads without
  `ComponentLibrary::charmm`, with the dictionary template under those
  names and so its hydrogens and charges, and is reported.
- PDB `CONECT` records state bond orders only in a bonded group of atoms that
  lists some bond more than once. A residue without a template that takes its
  bonds from records without orders, such as a ligand in a wwPDB file, is
  reported instead of reading as silently saturated. mmCIF `_struct_conn` rows
  without `pdbx_value_order` state no order either.
- A connection record within a residue no longer turns its template off: a
  `LINK` within a sulfate no longer reads it as neutral S(OH)4. Records are
  checked against the template; a bond it lacks is kept
  (`BondNotInTemplate`) and so is a stated order it does not give
  (`BondOrderDiffersFromTemplate`). Records without an order take the
  template's. Stated orders outrank hydrogens: a residue takes only a
  protonation variant that gives every stated order. When none gives them
  with the residue's hydrogens, its charges follow from both
  (`StatedOrdersDisagreeWithHydrogens`). A residue whose atoms fit no
  template takes
  the bonds records state when they bond each of its heavy atoms
  (`ResidueFitsNoTemplate`).
- Polymer links follow one rule whatever `_entity_poly.nstd_linkage` says:
  a standard link is made unless a connection record bonds one of its atoms
  to another residue (`PolymerLinkSkipped`), so a cyclic peptide keeps its
  peptide bonds. Adjacent residues with linking atoms but without the pair
  a link joins, and no other bond, are reported (`LinkingAtomMissing`)
  instead of silently unlinked. The mmCIF and PDB writers leave out a link
  only when a reader rebuilds it by this same rule, so an N-methylated
  backbone keeps its peptide bonds when written. The PDB writer also lists
  other bonds between adjacent residues, which it used to leave out.
- A PDB `HETATM` residue in a chain without `TER` records takes a polymer
  position only when its template is a polymer one or one of its linking
  atoms (`N`, `C`, `P`, `O3'`) lies within bonding distance of a
  neighbour's. A ligand listed inside such a chain no longer breaks the
  peptide bond around it, and capping groups and 5'-terminal nucleotide
  triphosphates before the `ATOM` records join the chain. In a chain a
  `TER` record ends, a `HETATM` residue with a linking atom stays polymer.
- Solvation moves each placed water by a fixed shift of at most 0.0005 nm
  per axis. Copies of one seed water no longer sit at one distance, such as
  exactly 0.9 nm in a 3.9 nm cube, where hundreds of pairs fell on a common
  cutoff.
- SMILES interpretation omits E/Z that directional marks assert on a bond
  without E/Z, so such molecules write as Molfile or SDF, and report the
  bonds.
- Ring perception of large nucleic acids, such as ribosomes, no longer
  exceeds its work limit.
- A residue without template charges takes the charges its bonds imply, so
  7-methylguanosine passes valence perception.
- A DCD unit-cell or coordinate record whose size marker disagrees with the
  frame layout is corrupt.
- `xyz::write` omits and reports a structure set's own properties when
  `with_properties` omits them, as the PDB and mmCIF writers do, instead of
  always refusing them.
- Deleting an atom's only explicit hydrogen keeps its stereo with an implicit
  hydrogen, and a single bond to an atom with one implicit hydrogen takes the
  hydrogen's place in its stereo, instead of pruning it.
  `TopologyEditor::pruned_stereo` and `take_pruned_stereo` report what edits
  pruned (`PrunedStereo`).
- `perception::valence::open_valences` names fixed-count atoms short of their
  valence (`OpenValence`).
- An assembly keeps bonds between chains of different generators under one
  operation, and forms disulfides between copies.
- Renaming a chain, or moving an atom site to another chain, updates the
  sites' chain identifiers, so writers name the chain as it is.
- Writers state provenance's coordination for the atoms that carry its
  partners' identity, chain and residue occurrence included, instead of the
  atoms that took the recorded IDs after an edit, so segments that share
  residue numbers keep it. `StructureProvenance::follow_edit`
  re-keys provenance through an edit, and `follow_append` through an append.
- Assembly disulfides skip sulfurs within bonding distance of a transition or
  post-transition metal.
- A PDB atom without an element symbol takes its element from the template
  of its residue and name, bundled or force-field, before its name, so
  CHARMM `SOD` is sodium and a heme's `NB` is nitrogen. A left-aligned name
  that reads as two elements, such as `CL1` beside `C1`, fails instead of
  guessing.
- `CONECT` records repeated in every `MODEL` block state each bond once, and
  models that list a bond a different number of times fail.
- PDB charge columns `0`, ` 0`, `0+`, and `0-` are an explicit zero, and an
  unsigned digit is a positive charge.
- VMD's lowercase hexadecimal serial and residue numbers past 99,999 and
  9,999 read in sequence when the numbering proves them.
- `SOL`, `TIP3`, `TIP4`, `TIP5`, `T3P`, `T4P`, `SPC`, `H2O`, and similar water
  names are water, and ion names such as `NA`, `CL`, `SOD`, `POT`, and `CLA`
  are never polymer, even on `ATOM` records.
- mmCIF charges such as `1+` and numbers with standard uncertainties such as
  `12.345(3)` parse.
- The PDB writer lists a polymer link stretched beyond bonding distance in
  any geometry as `CONECT`.
- XTC and TRR frames at steps from 2^31 on read. They failed as negative
  steps.
- A TRR file whose frames GROMACS wrote without positions, or with the box of
  zeros of a run without periodic boundaries, opens under the new options.
  It failed as a whole.
- Stereo perception no longer finds configurations a molecule cannot have
  ([stereo support](docs/stereo-support.md)):
  - The phosphorus of a phosphate, phosphonate or phosphinic acid and the
    sulfur of a sulfinic acid, their anions and metal salts, are no
    stereocenters: their terminal oxygens interchange. Phosphorothioates, sulfoxides and
    sulfinate esters keep theirs. **Breaking:** dictionary components report
    their stated phosphate configurations as `StereoMismatch`.
  - A protonated amine (`R3NH+`) is a stereocenter only where its neutral
    amine is.
  - SMILES `@`, Molfile wedges and V3000 `CFG` parities at an atom that is
    no stereocenter, and SMILES E/Z marks at a double bond that is not
    stereogenic, are dropped and reported, so one molecule has one
    canonical SMILES. A
    `CFG` parity at an amine nitrogen no longer fails the record.
  - A nitrogen at the bridgehead of a small cage is a stereocenter whatever
    its neighbors, so the nitrogens of Tröger's base keep their
    configurations from 3D. A conjugated bridgehead nitrogen whose rings
    are larger, such as a lactam nitrogen of a ring fused into a macrocycle,
    inverts.
  - Bridgeheads of achiral cages, such as quinuclidine, DABCO, norbornane,
    adamantane and cubane, are no stereocenters.
  - A center with four atom neighbors takes the configuration of their
    arrangement from 3D, so inverted bridgeheads read. An explicit protium
    counts as a hydrogen wherever three other neighbors place the center, so
    hydrogens added to a flat drawing decide nothing and a center reads
    alike with and without explicit hydrogens. Coordinates give no
    configuration that the others fix, as interpretation drops it, and none
    to an arrangement spanning less than a quarter of a regular tetrahedron
    or closer to square planar than tetrahedral, to a
    center with three atom neighbors within 5° of their plane, to a double
    bond twisted within 5° of 90°, or to an axis within 5° of planar, and
    every substituent pair must agree, in Molfile drawings too. An asserted
    configuration then stands.
  - Opt-in axis inference finds no axis at an end with two equivalent
    substituents, so biphenyl has none.
- CIP ranking of ligands in mancude rings follows IUPAC P-92.1.4.4 for
  every ring: a duplicate atom takes the averaged atomic number even when
  the average is a whole number (pyrylium C2: 7), thiopyrylium and its Se
  and Te analogues and tropylium are delocalized rings, and the charged atom
  of a ring ion has one duplicate like its neighbours. A label no longer
  depends on the drawn Kekulé structure or charge position. An exocyclic
  double bond, such as a lactam or ring ketone C=O, no longer makes its ring
  atom mancude: its duplicate is the real oxygen, which reverses wrong
  labels next to rings such as 2H-azepin-2-one. `CipPerception::REVISION`
  rises to 2.
- The PDB and mmCIF writers ask the readers' own rules what a reader infers,
  instead of repeating them, which corrects these cases:
  - The PDB writer lists a bond between standard residues next to each other
    in the model but not in the sequence, such as residues 3 and 5, as
    `CONECT`. It left the bond out, and it was lost.
  - Both writers refuse a polymer link of another order than the single one a
    reader makes (`UnsupportedBondOrder`), or report it as omitted. The PDB
    writer made it single without a word, and the mmCIF writer wrote a
    record its reader rejects.
  - Both writers count a dative bond between residues as the coordination a
    reader makes of it, so a charge it changes, as a zinc-bound thiol's,
    fails with `ChargeNotReadBack` instead of changing silently. So does a
    charge that rests on a hydrogen of zero occupancy, which readers drop.
  - Both writers state a bond to a hydrogen that lies beside another atom of
    its residue, where a reader would bond it otherwise.
  - The mmCIF writer checks the charges and fixed hydrogens of residues with
    hydrogens their template does not name, such as `H1` to `H3`. It refused
    such a residue beside a chain break.
  - The PDB writer writes `SEQRES` for a chain with a gap between residue
    numbers above 9,999.

## [0.4.0] - 2026-10-17

This release curates the public API of every crate before it settles: one
error policy, physical values as `Quantity`, consistent names, and topology
views as the only hierarchy read path. It adds ensemble energies,
symmetry-corrected RMSD and ensemble clustering, and fixes the correctness
defects found by the 2026-10-15 release audit. It contains breaking API changes throughout
the workspace. `kekule-openff-ash` is unchanged and stays at 0.3.0.

### Added

- Ensemble members carry an optional typed energy (#246).
  `EnsembleMember::with_energy`, `energy` and `set_energy` hold a finite
  `Quantity` in the canonical energy unit, kept by selection, subsetting and
  superposition like the weight and dropped when materializing a model.
  Energies never change weights implicitly:
  `Ensemble::assign_boltzmann_weights` derives them explicitly as
  exp(-(E - E_min) / RT) and fails transactionally on a missing energy or an
  underflowing factor.
- Weight- and energy-aware ensemble selection (#246):
  `Ensemble::ranked_by_weight`, `covering_weight` (the fewest members holding
  a weight fraction), `ranked_by_energy`, `within_energy_window`,
  `probabilities`, and Kish's `effective_sample_size`. Index results compose
  with `select`, so the ten most populated members are
  `select(ranked_by_weight().into_iter().take(10))`.
- Symmetry-corrected fitting and RMSD through `alignment::SymmetricSelection`
  and the new `FitAtoms::Symmetric` (#247). A symmetric selection prepares,
  once per selection and topology layout, every permutation of the selected
  atoms that extends to a graph automorphism fixing the selection setwise, so
  methyl hydrogens, a flipped phenyl ring or carboxylate oxygens are compared
  with their closest counterparts. Equivalence uses element, isotope,
  hydrogen count and connectivity, never exchanges molecule instances, and
  ignores bond orders and charges so localized resonance forms stay
  equivalent. `alignment::fit`, `rmsd`, and the ensemble and trajectory
  `superpose`, `rmsd` and `aligned_rmsd` methods take the smallest RMSD over
  permutations, keeping the earliest on ties. The search is exact and
  bounded; exceeding its permutation or step limit is an error rather than a
  truncated result.
- Ensemble clustering in the new `kekule::clustering` module (#248). Every
  method returns an `EnsemblePartition`, a separate result assigning each
  member to one cluster with one representative member per cluster;
  clustering never changes the ensemble.
  - `Ensemble::cluster_by_radius` is leader clustering on fitted RMSD over any
    `FitAtoms`: members are visited by descending weight or ascending energy,
    and each joins the nearest representative within the radius or founds a
    new cluster.
  - `Ensemble::collapse` keeps each representative's own state with its
    cluster's summed weight, so collapsing Boltzmann-weighted rotamers gives
    each conformer its degeneracy-weighted population.
- Pairwise distance matrices and hierarchical clustering (#249).
  `DistanceMatrix` stores each unordered pair once in SciPy's condensed
  order; `Ensemble::pairwise_fitted_rmsd` fills it with fitted RMSDs and
  `DistanceMatrix::from_condensed` accepts caller-supplied distances.
  `DistanceMatrix::dendrogram` builds a single-, complete- or average-linkage
  `Dendrogram` with the nearest-neighbor chain algorithm in O(n²) time, with
  deterministic tie-breaking and SciPy-style cluster numbering, and
  `Dendrogram::cut` cuts it by inclusive height or by cluster count.
  `Ensemble::cluster_hierarchical` cuts it into a partition represented by
  weighted medoids, so the tree depends on distances alone and weights only
  choose representatives. Average-linkage merge distances are computed as a
  weighted mean that never exceeds the larger input, so they stay finite as
  distances approach `f64::MAX`. Member distances and radius clustering
  accept only selections and symmetric selections, whose fits are the same in
  either direction, and reject an `AtomCorrespondence` with
  `ClusteringError::DirectedCorrespondence`.
- Weighted k-medoids clustering (#250). `Ensemble::cluster_k_medoids`
  partitions members around medoids that minimize the weight-summed distance
  from every member to its nearest medoid, so highly populated conformers pull
  cluster centers toward themselves. It is Partitioning Around Medoids: a
  greedy BUILD, then best-improvement SWAP evaluated as in FastPAM1, in O(n²)
  per iteration. Ties break by lowest member index, clusters are numbered by
  lowest member, and the swap loop always terminates. Here and for
  hierarchical representatives, weighted distance sums that exceed `f64::MAX`
  are compared on distances rescaled by a power of two, so the member with the
  least sum is chosen rather than the lowest index among infinite sums.
- The `kekule-traj` readers, writers, and stream adapters (`XyzReader`,
  `IndexedDcdReader`, `FileTrajectoryWriter`, `MoleculeImager`,
  `TrajectoryUnwrapper`, and the others) and `kekule::core::AtomMut` and
  `BondMut` implement `Debug`. Readers and writers show their options,
  progress, and atom count, never their stream or decode buffers.
- `XtcWriteOptions::with_cell_policy` mirrors the reader's `XtcCellPolicy`:
  `ZeroMatrixAsAbsent` writes the all-zero box GROMACS uses for
  non-periodic systems, so XTC files without a cell round-trip. The default
  still requires a periodic cell.
- `smiles::write_to` writes one SMILES record to a sink as a line ending in
  a newline, completing the `write` and `write_to` pair every writer offers.
- `ComponentLibrary::amber` and `ComponentLibrary::charmm` define the residue
  and atom names of structures that AMBER and CHARMM tools write, as
  interpretation context for `ConnectivityOptions::components`. Their
  templates derive from the bundled dictionary entries as the AMBER ff14SB,
  OL15, and OL3 and the CHARMM36 libraries define each residue: protonation
  states such as `HIE`, `HID`, `ASH`, `CYX`, `HSD`, `HSE`, and `LSN`,
  charged `ASP` and `GLU`, AMBER terminal residues such as `NALA` and `CALA`
  and nucleotides such as `DA5`, the `ACE` cap, water (`WAT`, `TIP3`), and
  ions (`Na+`, `SOD`, `CLA`). CHARMM templates carry CHARMM atom names such as
  `HN`, `HB1`, `CD`, `OT1`, and `OT2`. The libraries are opt-in, since
  force-field names collide with dictionary identifiers.
- `kekule::pdb` reads PDB-format entries. `pdb::parse_str` and `parse_reader`
  type the coordinate (`ATOM`, `HETATM`), `TER`, `MODEL`, `CONECT`, `LINK`,
  and `SSBOND` records, decoding hybrid-36 numbers, and keep every other
  record verbatim. `PdbDocument` interprets one coordinate model, an ensemble
  of models, or explicit conformations through the mmCIF pipeline and reports.
  A chain's polymer ends at its `TER` record. `LINK` and `SSBOND` records are
  covalent bonds, and a `LINK` to a metal is dative. `CONECT` records
  supplement residue templates, stand in for distance inference, and state a
  double or triple bond by listing a partner repeatedly. Atoms without an
  element symbol take the element their name's alignment implies, reported as
  `ElementsInferredFromAtomNames`, and a residue number that recurs after
  other residues names a new residue, `SourceResiduePosition::RepeatedAuthor`.
- mmCIF interpretation resolves bonds the file does not state from component
  templates, as described in ARCHITECTURE.md. `ConnectivityOptions`
  (field `connectivity` of `StructureInterpretOptions` and
  `StructureEnsembleInterpretOptions`) adds caller templates ahead of the bundled
  ones and switches distance inference for residues without templates, which
  is on by default. Every published bond records its evidence in
  `InstanceProvenance::bonds` (`BondEvidence`), and the report adds
  `ResidueBondsInferred`, `HydrogenAttachedByDistance`, `ChainBreak`,
  `ProtonationFromHydrogens`, and `ResidueFragmented` issues.
- `kekule::components` holds chemical component templates in the model of the
  wwPDB Chemical Component Dictionary: named atoms with elements, formal
  charges, aromatic and leaving-atom flags, and bonds with orders and
  metal-coordination flags. `ComponentLibrary::bundled` embeds 82 unmodified
  dictionary entries (standard amino acids and nucleotides, water, common
  ions, cofactors, and crystallization additives) plus the two neutral
  histidine tautomers, and `ComponentLibrary::from_mmcif` reads further
  definitions, up to the complete dictionary. Structural interpretation will
  use these templates to resolve connectivity.
- `kekule::diagnostics` provides the shared parse and interpretation
  vocabulary: `SourceLocation` (line and optional column in the original
  input), `DiagnosticKind` (I/O, limit, syntax, invalid value, invalid
  reference, unsupported, inconsistent, chemistry), and `UnsupportedContent`.
- `mmcif::parse_reader` and `parse_reader_with_options` read from any
  `std::io::Read`, enforcing the byte limit while reading.
- Molfile documents are typed. `MolfileDocument` exposes the decoded
  connection table: `atoms()`, `bonds()`, `stereo_groups()`, `chiral_flag()`,
  and `unsupported()`, as `MolfileAtom`, `MolfileBond`, `MolfileStereoGroup`,
  and `MolfileUnsupported` values with source locations.
- `sdf::records` and `records_with_options` stream SDF records one at a time.
  Records are split at `$$$$` lines, so a malformed, oversized, or non-UTF-8
  record yields one error and reading resumes at the next record; memory is
  bounded by one record.
- `molfile::parse_reader` and `sdf::parse_reader` (with `_with_options`
  variants) read from any `std::io::Read`, enforcing the byte limit while
  reading.
- `MmcifDocument` gains `to_molecules`, `to_topology`, and `to_model`, with
  `_with_options` variants, for documents with exactly one atom-site block,
  like the existing `MmcifBlock` conveniences.
- `smiles::records` and `records_with_options` stream multi-record SMILES
  input such as `.smi` files, one record per line. Blank lines are skipped,
  a malformed, oversized, or non-UTF-8 line yields one error located at its
  input line, and reading continues with the next line.
- SMILES documents type their CXSMILES extension: `SmilesDocument::cx_fields()`
  lists `SmilesCxField` values (radicals, enhanced stereo groups, the
  relative flag, and unsupported fields as written) with their spans.
  `SmilesInterpretOptions` with `UnsupportedContent::Report` omits
  unsupported fields and lists them in
  `SmilesInterpretation::omitted_cx_fields()`; `smiles::interpret_with_options`
  and `SmilesDocument::interpret_with_options` accept it.
- `MolfileInterpretOptions` selects the unsupported-content policy for
  `molfile::interpret_with_options`, `MolfileDocument::interpret_with_options`,
  and `SdfRecord::interpret_with_options`. With
  `UnsupportedContent::Report`, omitted content is listed in
  `MolfileInterpretation::omitted()` and
  `SdfRecordInterpretationReport::omitted()`.
- Published topology annotations can be edited without changing the layout.
  `Topology::properties_mut` edits in place, and
  `Model`, `Ensemble`, and `Trajectory` gain `topology_properties_mut`, which
  replaces a topology shared with other owners by an edited snapshot. As with
  perception, the result shares the source's layout, so selections, frame
  buffers, and prepared potentials stay usable. `Topology` implements `Clone`;
  a clone shares its source's layout.

### Changed

- **Breaking:** `smiles::SmilesSource` and `molfile::MolfileSource` are
  structs with private fields, like `sdf::SdfRecordSource`. Build them with
  `SmilesSource::molecule`/`topology` and `MolfileSource::molecule`/`model`
  (or the existing `From` conversions) instead of the enum variants.
  `SmilesSource::with_name` writes a `.smi` record name after the SMILES and
  `MolfileSource::with_title` writes the Molfile title line, so both now
  round-trip; before, Molfile titles were always empty and SMILES names could
  not be written. Names that would not read back (empty, padded, or
  multi-line) and multi-line titles fail with `FormatErrorDetail::Title`.
- **Breaking:** Represented stereo has one validator (ARCHITECTURE.md,
  "Represented and derived chemistry"), used by explicit stereo edits,
  publication and `MoleculeEditor::validate`. The public
  `stereo::validate_stereo`, a second validator that always passed on a
  published molecule, is removed; `StereoValidationError` remains as the
  payload of `CoordinateStereoError` and `StereoSearchError`, now listing the
  first issue of each failing element or group.
- **Breaking:** `Perception` exposes only its sections (ARCHITECTURE.md,
  "Represented and derived chemistry"): `valence()`, `rings()`,
  `aromaticity()`, `conjugation()`, `resonance()` and `cip()`.
  - Its 26 flat methods are removed: `has_valence`, `has_rings`,
    `has_aromaticity`, `has_stereo`, `has_conjugation`, `has_resonance`,
    `has_cip_descriptors`, `valence_state`, `ring_state`,
    `aromaticity_state`, `stereo_state`, `conjugation_state`,
    `resonance_state`, `valence_model`, `inferred_hydrogens`,
    `ring_membership`, `ring_set`, `ring_basis_model`, `aromaticity_model`,
    `atom_is_aromatic`, `bond_is_aromatic`, `atom_is_conjugated`,
    `bond_is_conjugated`, `cip_descriptor` and `cip_descriptors`. So are the
    duplicate reads on `Molecule` and `MoleculeEditor` (`atom_is_aromatic`,
    `bond_is_aromatic`, `atom_is_conjugated`, `bond_is_conjugated`,
    `cip_descriptor`, `ring_membership`, `ring_set`); the section queries
    report membership, so an ID outside the molecule is `false` rather than
    `None`.
  - Sections own their queries: `ValencePerception::inferred_hydrogen_count`,
    `AromaticityPerception::atom_is_aromatic`/`bond_is_aromatic` and
    `ConjugationPerception::atom_is_conjugated`/`bond_is_conjugated` are
    new.
  - Provenance is mandatory. `ValencePerception::model` returns a
    `ValenceModel`, and the new `validation()` records `ValenceValidation`
    (which moves to `perception::valence`); `PerceptionBuilder::with_valence`
    takes both, so model-neutral valence can no longer be built.
    `RingBasisModel::DepthFirstFallback` is removed: `RingBasisState::model`
    is the requested model and `used_depth_first_fallback()` records the
    outcome (`RingBasisState::new` for a complete search,
    `with_depth_first_fallback` otherwise).
  - `descriptors::rotatable_bonds` reuses installed perception when its
    provenance records RDKit-like models, an SSSR-like basis and strict
    validation, instead of revalidating valence on every call; permissive
    valence is reperceived on a copy as before.
- **Breaking:** Editor properties go through guards (ARCHITECTURE.md,
  "Properties and units").
  - `TopologyEditor`'s flat property API (`owner_properties`,
    `insert_property`, `remove_property`, `clear_properties`,
    `atom_property`, `set_atom_property`, `set_atom_properties`,
    `atom_property_column`, `insert_atom_property_column`,
    `remove_atom_property_column`, their bond, chain, residue and atom-site
    forms, and `set_definition_atom_property`/`set_definition_bond_property`)
    is replaced by `properties()` and `properties_mut()`. The new
    `topology::edit::EditPropertiesMut` has `owner_mut` and
    `atoms_mut`/`bonds_mut`/`chains_mut`/`residues_mut`/`atom_sites_mut`,
    each an `EditPropertyTableMut` keyed by `Edit*Id` with the method set of
    `PropertyTableMut` (`insert`, `remove`, `clear`, `set_value`,
    `clear_value`, `set_values`) plus reads (`get`, `value`, `keys`), and
    `set_definition_atom_value`/`set_definition_bond_value`. Arguments follow
    the table order: `set_value(key, handle, value)`. A deleted handle fails
    with `TopologyEditError::InvalidAtom` (and the bond, chain, residue and
    atom-site forms).
  - `ModelEditor` no longer implements `Deref<Target = TopologyEditor>`.
    Read the draft through `topology()` (formerly `topology_editor()`);
    `topology_mut()` returns `ModelEditorTopologyMut` with `properties_mut`,
    `set_molecule_class`, `set_residue_class` and `clear_residue_class`.
    Structure-scoped values move to `ModelEditor::properties()` and
    `properties_mut()` (`ModelEditorProperties`, `ModelEditorPropertiesMut`).
    The forwarding wrappers `insert_topology_property`,
    `set_topology_atom_property`, `set_topology_bond_property`,
    `remove_topology_property`, `clear_topology_properties`,
    `set_chain_property`, `set_residue_property`, `set_atom_site_property`,
    `set_definition_atom_property`, `set_definition_bond_property`,
    `set_molecule_class` and `set_residue_class` are removed, as are the
    structure-scoped `owner_properties`, `owner_properties_mut`,
    `atom_property`, `set_atom_property`, ... methods. Structure property
    failures are now `TopologyEditError`s.
- **Breaking:** The topology views are the only read path for hierarchy
  data (ARCHITECTURE.md, "Topology, hierarchy, and classification").
  - `Hierarchy`, `Chain`, `Residue` and `AtomSite` are crate-private, and
    `Topology::hierarchy` is gone. Read through `Topology::chains`,
    `residues`, `atom_sites`, `chain`, `residue`, `atom_site` and
    `AtomView::atom_site`; these iterators, and `InstanceView::chains`,
    `residues` and `atom_sites`, are `ExactSizeIterator`s.
  - Staging goes through the new `topology::HierarchyBuilder`, returned by
    `TopologyBuilder::hierarchy`/`hierarchy_mut` and
    `ModelBuilder::hierarchy`/`hierarchy_mut`. `ModelTopologyMut::hierarchy_mut`
    is removed, so `ModelBuilder` has one hierarchy path.
  - `TopologyBuilder::set_residue_class` and `ModelBuilder::set_residue_class`
    move to `HierarchyBuilder::set_residue_class`. The explicit class is
    stored on the staged residue, so replacing the staged hierarchy
    (`*builder.hierarchy_mut() = HierarchyBuilder::new()`) now discards it
    instead of applying it to whichever new residue reuses the identifier.
  - The new `ClassAssignment::{Explicit, Inferred}`, from
    `ResidueView::class_assignment` and `InstanceView::class_assignment`,
    says whether a class was assigned or inferred. `HierarchyBuilder::clear_residue_class`,
    `TopologyBuilder::clear_molecule_class`, `ModelBuilder::clear_molecule_class`
    and `TopologyEditor::clear_residue_class` return a class to inference.
- **Breaking:** `Model::apply_transform` is renamed `Model::transform_atoms`:
  it moves a selection's atoms and keeps the cell. The new
  `Model::apply_rigid_transform(&RigidTransform)` moves the whole model and
  rotates its cell, as `EnsembleMemberMut` and `TrajectoryFrameMut` already
  did, so a fitted transform applied to a periodic model keeps its lattice in
  the same frame as its coordinates.
- **Breaking:** `kekule-traj` reductions accept only trajectory frames
  (ARCHITECTURE.md, "Trajectories and streaming").
  `RmsfAccumulator::observe` and `ContactOccupancyAccumulator::observe` take
  the new sealed `analysis::AsFrameView`, implemented by
  `TrajectoryFrameView` and `FrameBuffer`, instead of any `AsModelView`, so
  passing an ensemble member or a `ModelView` no longer compiles. Pass
  `&buffer` where `&buffer.as_model_view()` was passed.
- **Breaking:** `Atom` has private fields. Build one with `Atom::new` and
  `with_element`, `with_isotope`, `with_formal_charge`, `with_radical`,
  `with_hydrogens` and `with_atom_map`; read it with the same-named getters;
  change an atom in a molecule through the `AtomMut` setters (`set_element`,
  `set_isotope`, …).
  - The isotope is `Option<NonZeroU16>` and the atom map
    `Option<NonZeroU32>`, so mass number 0 and atom map 0 are not
    representable. SMILES `[0C]` and `[CH4:0]` and Molfile atom map 0 read
    as no isotope and no atom map, as isotope 0 already did, so `[CH4:0]`
    now writes `[CH4]`; Molfile writers no longer have an atom-map-0 error.
- **Breaking:** Stereo carriers have a fixed count:
  `TetrahedralStereo::carriers` is `[StereoCarrier; 4]` and
  `AxisStereo::carriers` is `[StereoCarrier; 2]`, so
  `StereoValidationIssue::InvalidAxisCarrierCount` is gone.
  `InvalidTetrahedralCarrierCount` remains for source readers that resolve
  the wrong number of neighbours. `StereoElement::group` is private behind
  `group()`; set it through the editor's stereo-group operations.
- **Breaking:** `AtomRadical::new(1, None)` records a doublet: one radical
  electron always has spin multiplicity 2, so it equals
  `AtomRadical::new(1, Some(2))`, and Molfile writers encode it as radical
  code 2 instead of rejecting it.
- **Breaking:** `Element` has a constant per element (`Element::H` …
  `Element::OG`), implements `FromStr` and `TryFrom<u8>`, and the new
  `ElementError` reports an unknown symbol or atomic number.
- **Breaking:** Topology handles follow one convention (ARCHITECTURE.md,
  "Units, topology handles, and traits"): `topology()` returns `&Topology`
  and `shared_topology()` returns `Arc<Topology>`.
  - `TopologyQueryMatch`, `ParameterizedTopology` and potentials
    `Evaluation` return `&Topology` from `topology()` and gain
    `shared_topology()`; `Potential::topology` returns `&Topology`, and
    `OpenFfPotential::shared_topology` returns the handle.
    `ModelEditor::topology()` is `topology_editor()`.
  - Constructors that store the topology take `impl Into<Arc<Topology>>`
    instead of `&Arc<Topology>`: every `AtomSelection` and `BondSelection`
    constructor, `AtomCorrespondence::{from_pairs, from_same_layout}`,
    `BondDihedral::new`, `{Distance,Angle,Dihedral}Edit::{new,
    with_moving_atoms}`, `SolvationRadii::new`, `FrameBuffer::new`,
    `MemoryTrajectoryWriter::new` and the `kekule-traj` writers; pass
    `Arc::clone(&topology)` or an owned topology. `ensure_compatible` and
    `semantic_ids` take `&Topology`.
  - `Topology::subset(self: &Arc<Self>, ..)` is the associated function
    `Topology::subset(source, selection)`, and `Topology::to_editor` takes
    `&self` and copies the topology; edit a shared snapshot without copying
    through `TopologyEditor::from_topology(Arc::clone(&topology))`.
  - `Model` and `Evaluation` equality compare topologies with
    `shares_layout` instead of `Arc` pointer identity.
- **Breaking:** `AsModelView` and `ScaleValue` are sealed. `FrameBuffer` no
  longer implements `AsModelView`; pass `buffer.as_model_view()`. The
  extension traits `TrajectoryReader`, `SeekableTrajectoryReader`,
  `TrajectoryWriter` and `Potential` document the contract implementors
  keep.
- **Breaking:** Frame indices and counts are `usize`:
  `SeekableTrajectoryReader::{frame_count, read_frame}`,
  `TrajectoryIoError::{frame, with_frame, frame_index_out_of_range}`,
  `FileTrajectoryMetadata::{declared_frame_count, indexed_frame_count}` and
  `TrajectoryIoLimits::max_frames`; `u64` remains for byte offsets.
- **Breaking:** Identifiers display in one style, `<kind> <number>`:
  `atom 5`, `bond 5`, `stereo element 5`, `stereo group 5`, `query atom 5`,
  `query bond 5`, `chain 5`, `residue 5`, `atom site 5`, `definition 5`,
  `instance 5`, `atom index 5`, `bond index 5`, `instance 2:atom 5`, and
  `edit atom 5` and so on for editor handles (were `a5`, `molecule2:a5`,
  `atom-index5`, `edit-atom5`, …).
- **Breaking:** Names follow the instance and definition vocabulary, and
  counts are `*_count()`: `Topology::{molecule, molecules}` are
  `Topology::{instance, instances}`, `AtomView::molecule` and
  `BondView::molecule` are `instance` (they return an `InstanceView`), and
  `InstanceAtomId::molecule`, `InstanceBondId::molecule` and
  `InstanceProvenance::molecule` are `instance`. `FitAtoms::len` is
  `pair_count` and `DistanceMatrix::len` is `member_count`.
- **Breaking:** Every public value with a physical dimension is a `Quantity`,
  and no public name carries a unit (ARCHITECTURE.md, "Units, topology
  handles, and traits").
  - `Element::{covalent_radius_angstrom, van_der_waals_radius_bohr,
    van_der_waals_radius_angstrom, dipole_polarizability_bohr3}` become
    `covalent_radius()`, `van_der_waals_radius(source)` and
    `dipole_polarizability()`, each `Option<Quantity<f64>>` in the tabulated
    unit (ångström, bohr, cubic bohr). `ElementReferenceData` and
    `Element::reference_data` are removed; the citations moved to the
    accessors.
  - `DsspResidue::{phi, psi, omega, alpha, kappa}` (were `*_degrees`) return
    `Option<Quantity<f64>>` in degrees, and `DsspHydrogenBond::energy()`
    (was `energy_kcal_per_mol`) returns kJ/mol.
  - `RigidTransform::new` takes the translation as a `Quantity<Vector3>` and
    `translation()` returns one; `RigidTransformError` gains `Unit` and is
    no longer `Copy` or `Eq`.
  - `PeriodicGeometry::{fractional, minimum_image, nearest_image}` take and
    `cartesian`, `minimum_image`, `nearest_image` and `shortest_translation`
    return length quantities; `PeriodicGeometryError` gains `Unit` and is no
    longer `Copy` or `Eq`. `PeriodicCell::signed_volume` returns a volume quantity.
  - `Quantity::is_close` takes its absolute tolerance as a quantity.
  - `kekule-traj`: `XtcWriteOptions::with_precision` takes and `precision()`
    returns an inverse length (`units::PER_NANOMETER`);
    `DcdWriteOptions::with_header_delta` takes `DELTA` as a time quantity,
    stored in the time policy's unit (the canonical time unit for
    `DcdTimePolicy::Absent`), and returns `Result`; `delta()` returns a
    quantity; `CoordinateEncoding::Lossy` carries `resolution` as a length
    quantity and loses `unit`.
  - `Quantity` no longer implements `Deref` or `DerefMut` and has no
    `value_mut`; read the stored value with `value()` or `into_value()`.
  - The panicking `Mul` and `Div` between units, between scalar quantities,
    and `Unit::powi` are removed; `try_mul`, `try_div` and `try_powi`
    remain, so unit composition never panics.
  - `Dimension::new([i32; 7])` is replaced by `Dimension::with_exponent`,
    which does not depend on the number of base dimensions.
  - `CANONICAL_MASS_UNIT` is `CANONICAL_MOLAR_MASS_UNIT`. New:
    `CANONICAL_AREA_UNIT`, `CUBIC_BOHR`, `CUBIC_NANOMETER`, `PER_NANOMETER`
    and `units::constants::{AVOGADRO, MOLAR_GAS_CONSTANT}`.
- **Breaking:** Every public enum is `#[non_exhaustive]` (ARCHITECTURE.md,
  "Options, results, and enums"), so matches outside the crate need a
  wildcard arm. This now includes `BondOrder`, `StereoElementKind`,
  `StereoCarrier`, `StereoDescriptor`, `StereoGroupKind`,
  `ImplicitHydrogens`, the perception model enums, `MoleculeClass`,
  `ResidueClass`, `EntityKind`, `ModelSelection`, `AltLocPolicy`,
  `FitAtoms`, `Weighting`, `Reference`, `ConnectivityCheck`,
  `MatchCompletion`, `QueryPerception`, the property value enums, the
  solvation enums, the Molfile, PDB and SMILES document enums,
  `ChargeSource`, `VdwMethod`, `ElectrostaticsMethod` and
  `MinimizationStatus`. Six enums are closed, and their documentation says
  why: `TetrahedralOrientation`, `DoubleBondOrientation`, `AxisOrientation`,
  `CorrespondenceSide`, `BaseDimension` and `DcdEndian` (the last two lose
  `#[non_exhaustive]`).
- **Breaking:** `bool` parameters and fields that select a mode are enums:
  `AddHydrogensOptions::with_fixed_only(bool)` is
  `with_scope(AddHydrogensScope::{All, FixedOnly})`,
  `ValenceOptions::with_strict(bool)` is
  `with_validation(ValenceValidation::{Strict, Permissive})`,
  `StructureInterpretOptions` and `StructureEnsembleInterpretOptions`
  `with_strict_entity_metadata(bool)` is
  `with_entity_metadata(EntityMetadataPolicy::{InferMissing, RequireDeclared})`,
  `Trajectory::validate_monotonic_time(bool)` takes
  `MissingTimePolicy::{Skip, Reject}`, and `DsspBetaPartner::parallel()` is
  `direction()` (`DsspBridgeDirection::{Parallel, Antiparallel}`). Feature
  switches such as `RotatableBondOptions::with_include_ring_bonds` stay
  `bool`.
- **Breaking:** Results, reports and their records have private fields with
  accessors and no `Default` (ARCHITECTURE.md, "Options, results, and
  enums"); a field `report.added` is now `report.added()`, and collections
  are returned as slices. This covers `AddHydrogensReport`,
  `AddedHydrogen`, `RemoveHydrogensReport`, `RemovedHydrogen`,
  `RetainedHydrogen`, `HydrogenCountAdjustment`, `CipAssignmentReport`,
  `CipAssignment`, `CipSkipped`, `CoordinateStereoResult`,
  `CoordinateStereoMaterializationReport`, `StereoCleanupReport`,
  `ModelAppendReport`, `SolvationReport`, `DsspResidueSource`,
  `DsspHydrogenBond`, `DsspBetaPartner`, `DsspSkippedResidue`,
  `SourceResidueId`, `AltLocResidue`, `AltLocDecision`, the `kekule-openff`
  parameter types (`ParameterIdentity`, `BondParameter`, `AngleParameter`,
  `TorsionTerm`, `TorsionParameter`, `VdwParameter`, `ConstraintParameter`,
  `Interaction`, `PairException`, `NonbondedSettings`, `MoleculeLabels`,
  `ChargeAssignment`), `kekule-potentials` `EnergyComponent`,
  `MinimizationStep` and `ComponentEvaluation`, and `kekule-traj`
  `TrajectoryFieldAvailability`.
  - `SourceResidueId::from_parts` builds a residue identity, for example to
    name an override.
  - `AltLocSelection` and `AtomSiteMetadata` are inputs and follow the
    options style: getters and `with_*` setters, keeping `Default`.
    `AltLocSelection::default` is `default_preference()` /
    `with_default_preference`, and `with_override(residue, label)` adds one
    override.
- **Breaking:** Options structs have private fields, `Default`, getters and
  `#[must_use]` chainable `with_*` setters (ARCHITECTURE.md, "Options,
  results, and enums"); struct literals such as
  `SubstructureMatchOptions { max_matches: 5, ..Default::default() }` become
  `SubstructureMatchOptions::default().with_max_matches(5)?`. Presets stay:
  `RotatableBondOptions::{STRICT, GENERAL}`, `SmilesWriteOptions::{ordinary,
  isomeric, canonical}`, `RingPerceptionOptions::{membership_only, for_graph,
  for_molecule}` and `AromaticityOptions::{for_graph, for_molecule}`. This
  covers every `kekule` options and limits struct, `MinimizeOptions` in
  `kekule-potentials` and `TrajectoryIoLimits` in `kekule-traj`.
  - Setters that can receive an invalid value return `Result` with the error
    the operation used to report, so an invalid options value cannot be
    built: `StereoSearchOptions::{with_max_atoms, with_max_search_states}`
    (`StereoSearchError::InvalidLimit`), `SubstructureMatchOptions::{with_max_matches,
    with_max_search_states, with_max_query_atoms, with_max_candidate_pairs}`
    (`SubstructureMatchError::InvalidLimit`),
    `DsspOptions::with_min_polyproline_stretch`
    (`DsspError::InvalidPolyprolineStretch`),
    `MmcifWriteOptions::{with_block_name, with_coordinate_precision}`,
    `SmilesParseOptions::{with_max_atoms, with_max_bonds}`, every
    `SmartsParseOptions` bound, and
    `StructureEnsembleInterpretOptions::with_model_ids` (all `FormatError`
    with the former kind and detail), and
    `MinimizeOptions::{with_gradient_tolerance, with_max_step, with_memory,
    with_max_line_search_evaluations}` (`MinimizationError`).
  - The `kekule-traj` options gain getters for every setting, and
    `DcdWriteOptions::with_cells(bool)` becomes
    `with_cell_policy(DcdCellPolicy::{Omit, Write})`.
- **Breaking:** Identity lookups return `Option` (ARCHITECTURE.md, "Lookups,
  errors, and panics"); `None` means the ID names nothing in the owner.
  Searches by label or name keep `Result`.
  - `Graph::{atom, bond, neighbors, incident_bonds, bond_between,
    stereo_element, stereo_group}` and the same `QueryGraph` lookups.
    `bond_between` returns `Option<BondId>`, `None` also when either atom is
    missing.
  - `Hierarchy::{chain, residue, atom_site}`, `TopologyBuilder::definition`,
    `TopologyEditor::{atom, bond, atom_handle, bond_handle, chain, residue,
    atom_site, chain_handle, residue_handle}`, `ModelAppend::{atom, bond,
    chain, residue, atom_site}` and `MoleculeEditor::{atom_mut, bond_mut}`.
  - `Model::position`, `ModelView::position`, `ModelBuilder::position` and
    `ModelEditor::position` return `Option<Quantity<Point3>>`.
    `Positions::position_at` is now `Positions::get`, and
    `Positions::set_position_at` is `Positions::set`.
  - Per-atom reads no longer return `Result<Option<_>>`:
    `Molecule`/`MoleculeEditor::{explicit_hydrogens, implicit_hydrogens,
    total_hydrogens, atom_is_aromatic, bond_is_aromatic, atom_is_conjugated,
    bond_is_conjugated, cip_descriptor}` return `Option`, as do
    `occupancy` and `b_factor` on models, views, members and
    `ModelEditor`. `None` covers both an unset value and an ID or index that
    names nothing.
- **Breaking:** Errors follow one policy (ARCHITECTURE.md, "Lookups, errors,
  and panics"). Which inputs fail is unchanged; callers update the error
  types they name and match.
  - Every format failure, SMARTS included, is one
    `diagnostics::FormatError` with `format()` (`diagnostics::Format`),
    `stage()` (`FormatStage::{Parse, Interpret, Write}`), `kind()`
    (`DiagnosticKind`), `location()`, `record()`, `message()`, typed
    `detail()` (`FormatErrorDetail`) and `source()`. It replaces
    `SmilesParseError`, `SmilesInterpretError`, `smiles::SmilesReadError`,
    `SmilesComponentCountError` (now `FormatErrorDetail::ComponentCount`),
    `MolfileParseError`, `MolfileInterpretError`, `MoleculeWriteError` and
    `MoleculeWriteErrorKind`, `SdfParseError`, `SdfInterpretError`,
    `SdfWriteError`, `SdfEnsembleError`, `MmcifParseError`,
    `MmcifWriteError`, `PdbParseError`, `StructureInterpretError`,
    `StructureEnsembleInterpretError` (its variants are `FormatErrorDetail`
    variants), `components::ComponentError`, and `SmartsParseError` and
    `SmartsParseErrorKind`.
  - `location()` is an `Option` for every stage. SMILES and SMARTS errors
    locate the byte column within their line; `SmilesParseError::offset()`
    and `SmartsParseError::span()` are gone (the column is `offset + 1`).
    `record()` is an `Option` and counts SDF records from 1, including the
    ensemble assembly error, which used to count from 0.
  - Writer kinds follow the writer failure taxonomy:
    `MoleculeWriteErrorKind::UnsupportedRepresentation` is
    `DiagnosticKind::Unsupported`, `MissingPerception` is the new
    `DiagnosticKind::MissingPerception`, `ResourceLimit` is
    `DiagnosticKind::Limit`, `InvalidModel` is `DiagnosticKind::Inconsistent`,
    and `Io(kind)` is `DiagnosticKind::Io` with the `std::io::Error` as
    `source()`. SMARTS `Empty` and `InvalidSyntax` are
    `DiagnosticKind::Syntax`, `ResourceLimit` is `DiagnosticKind::Limit`.
  - The mmCIF writer's typed failures are `mmcif::MmcifWriteIssue`, carried
    as `FormatErrorDetail::MmcifWrite`. Its `&'static str` fields are typed:
    `MmcifAtomField`, `MmcifMemberField` and `MmcifCellReason`;
    `UnsupportedTextValue { item }` names the mmCIF item. `InvalidModel`,
    `InvalidHierarchy` and `Io` are plain `Inconsistent` and `Io` errors with
    their cause as `source()`. The never-constructed
    `ClassificationCountMismatch` and `InvalidGroupPdb` are removed.
  - An ensemble failure inside one coordinate model is that model's error
    with `FormatErrorDetail::Model { model_id }` or
    `Conformation { selection }`, not a wrapper; the `"<model inventory>"`
    sentinel model ID is gone.
  - `Display` is `"<format> <stage> error[ in record N][ at LOCATION]:
    message"` and never repeats the source; causes that used to be formatted
    into messages, such as I/O and graph-construction errors, are `source()`.
  - Resource exhaustion is one shape: `diagnostics::LimitExceeded`, with
    `resource()` (`diagnostics::Resource`), `limit()` and `observed()`.
    It replaces `AromaticityError::ResourceLimit { limit }`,
    `RingPerceptionError::ResourceLimit { resource, observed, limit }`,
    `StereoSearchError::ResourceLimit`,
    `SubstructureMatchError::ResourceLimit` (now `LimitExceeded { limit,
    work }`), `QueryExpressionError::ResourceLimit`,
    `QueryGraphError::ResourceLimit`, `HydrogenTransformError::ResourceLimit`,
    `ResonanceError::ResourceLimit`, `CipRankingError::DepthLimitExceeded`
    and `ResourceLimitExceeded`, `CipAssignmentIssue::DepthLimitExceeded` and
    `ResourceLimitExceeded` (now `LimitExceeded { element, limit }`),
    `SymmetryError::PermutationLimit` and `SearchLimit`,
    `NormalizationError::AromaticLocalizationLimit { examined_states, .. }`,
    `DsspError::ResourceLimitExceeded` with `dssp::DsspResource`,
    `PeriodicGeometryError::ImageSearchLimit`, `SolvationError::CandidateLimit`
    and `kekule_traj::PeriodicError::ImageSearchLimit`, each now a
    `LimitExceeded` variant carrying it. A format failure of kind
    `DiagnosticKind::Limit` carries it as `FormatErrorDetail::LimitExceeded`
    and `FormatError::limit_exceeded()`.
  - Two payloads were wrong: a query graph over its 4,096-atom bound
    reported the 65,536 expression-node bound, and a SMARTS bond expression
    over its depth bound reported its node count against the node bound.
  - Default limits are constants: `DEFAULT_*` associated constants on
    `AromaticityOptions`, `RingPerceptionOptions`, `StereoSearchOptions`,
    `SubstructureMatchOptions`, `CipAssignmentOptions`, `AddHydrogensOptions`,
    `ResonanceOptions` (with `MAX_STRUCTURES`), `SymmetryLimits`,
    `DsspLimits`, `SolventOptions`, and the SMILES, SMARTS, Molfile, SDF,
    mmCIF and PDB parse options; built-in bounds are
    `query::{MAX_QUERY_RECURSION_DEPTH, MAX_QUERY_TOTAL_ATOMS,
    MAX_QUERY_TOTAL_EXPRESSION_NODES}`, `geometry::MAX_LATTICE_IMAGES`, and
    the canonical and isomeric SMILES writer bounds
    `smiles::MAX_CANONICAL_*` and `smiles::MAX_DIRECTIONAL_*`.
  - A failed `try_build` or `try_finish` returns `kekule::DraftError<D, E>`
    with `error()`, `draft()`, `into_draft()` and `into_parts()`. It replaces
    `MoleculeFinishError` (`DraftError<MoleculeEditor,
    MoleculePublicationError>`), `TopologyBuilderError`
    (`DraftError<TopologyBuilder, TopologyBuildError>`),
    `TopologyFinishError` (`DraftError<TopologyEditor, TopologyEditError>`),
    `ModelBuilderError` (`DraftError<ModelBuilder, ModelBuildError>`) and
    `ModelFinishError` (`DraftError<ModelEditor, ModelEditError>`);
    `editor()`/`builder()` are `draft()` and `into_editor()`/`into_builder()`
    are `into_draft()`. Its `Display` no longer repeats the error, which is
    its `source()`.
  - `MoleculeError::InvalidStereoReference` carries a
    `stereo::StereoValidationIssue` instead of one of 24 `&'static str`
    reasons; elements and groups being added are named by the ID they would
    receive. `StereoValidationIssue` gains the group and membership issues
    (`GroupMembershipOutsideGroupEdit`, `MissingStereoGroup`,
    `EmptyStereoGroup`, `DuplicateStereoGroupMember`,
    `MissingStereoGroupMember`, `InconsistentStereoGroupMembership`,
    `StereoElementAlreadyGrouped`, `SplitCorrelatedStereoGroup`), `Display`,
    and `#[non_exhaustive]`. `MoleculeError::UnsupportedFeature`, which was
    never constructed, and `impl Eq for MoleculeError`, unsound because the
    error can hold an `f64` property value, are removed; types that wrap it
    (`HydrogenTransformError`, `CoordinateStereoError`, `NormalizationError`
    and `SourceStereoNormalizationError`) are no longer `Eq` either.
  - `MoleculePublicationError` is the one publication error.
    `MoleculeConnectivityError` becomes `Disconnected { components }`, and
    `StereoPublicationError` becomes `InvalidStereo(StereoValidationIssue)`,
    which now names the specific issue instead of
    `InvalidElementReference`. `GraphValidationError` and the
    `InvalidGraph` variant are removed: the public API cannot corrupt graph
    storage, so publication checks it only as a debug assertion.
  - `PerceptionInstallError::InvalidDelocalization` carries a
    `perception::DelocalizationIssue` instead of a `&'static str`.
  - Other `&'static str` and stringified payloads are typed:
    `StereoSearchError::InvalidOptions` and
    `SubstructureMatchError::InvalidOptions` are `InvalidLimit { resource,
    limit }`; `QueryGraphError::InvalidStereo` carries a
    `query::QueryStereoIssue`; `ResonanceError::Materialization(String)` is
    `ContributorOutOfRange { index, count }`, `Molecule(MoleculeError)` or
    `Publication(MoleculePublicationError)`; the `AppendProperty { domain }`
    of `TopologyEditError` and `ModelEditError` is a
    `properties::PropertyDomain`; DSSP backbone atoms are
    `dssp::DsspBackboneAtom` (`AmbiguousBackboneAtom { atom }`,
    `DsspSkipReason::MissingBackboneAtoms { missing }`), and the
    single-valued `quantity` fields of `DegenerateBackboneGeometry`,
    `NonFiniteGeometry` and `CoordinateOutOfRange` are removed;
    `ConnectionResolutionReason::ConflictingSelectorValues` carries a
    `macromolecular::ConflictingSelector`.
  - Removed variants that could never be constructed:
    `AromaticityError::UnsupportedElement`,
    `ValenceIssue::UnsupportedElement` (the valence rules cover every
    element) and `DsspError::InvalidHierarchy`.
  - Wrapping errors report their cause only through `source()`: `Display`
    gives the context alone. This covers `PerceptionError`,
    `AromaticityError`, `StereoSearchError`, `CoordinateStereoError`,
    `HydrogenTransformError`, `TaggedMatchError` (now `#[non_exhaustive]`),
    `ResonanceError`, `SymmetryError`, `AlignmentError`, `ClusteringError`,
    `SolvationError`, `PeriodicBoxError`, `PeriodicCellError`,
    `PropertyError`, `PositionError`, `StructureError`, `ModelError`,
    `ModelBuildError`, `ModelEditError`, `EnsembleError`, `TrajectoryError`,
    `MeasurementError`, `BondDihedralError`, `GeometryEditError`,
    `TopologyBuildError`, `TopologyEditError` and `TopologySubsetError`.
    `HydrogenTransformError`, `TaggedMatchError` and `ResonanceError` gain
    a `source()`.
  - One error per functional area. `HierarchyLookupError` folds into
    `topology::HierarchyError` (`NotFound`, `Ambiguous`).
    `TopologyHierarchyError` and `TopologyBuildError::InvalidHierarchy` are
    removed: the one case the public API can reach, an atom site on an atom
    the topology lacks, is `TopologyBuildError::MissingHierarchyAtom { site,
    atom }`, and the other ten storage inconsistencies are debug assertions.
    `PositionError` becomes `structure::DenseArrayError`
    (`IndexOutOfRange { index, len }`, `CountMismatch`, `NonFinite { index }`,
    `Unit`), which positions, velocities, forces and per-atom scalars share;
    every `index` is the dense row. `Velocities` and `Forces` constructors
    return it instead of `StructureError`, and `StructureError`'s
    `AtomCountMismatch`, `InvalidAtomIndex`, `NonFiniteValue`,
    `NonFiniteVector` and `Position` become `StructureError::Array`. A
    non-finite position given to the model editor is
    `ModelEditError::NonFinitePosition { atom }` instead of a fabricated
    row 0, and `Model::set_atom_positions` reports the dense row instead of
    the input position. `ModelError::InvalidBondId`, never constructed, is
    removed. `CipAssignmentIssue` and `ValenceIssue` are
    `#[non_exhaustive]`.
  - `kekule_traj::TrajectoryIoError` is one struct with `kind()`
    (`TrajectoryIoErrorKind`), `operation()`, `format()`, `source_label()`,
    `frame()`, `byte_offset()`, `expected()`, `actual()`, `limit_exceeded()`,
    `field()`, `detail()`, `io_error_kind()` and `source()` (the
    `std::io::Error` or Kekule error), and public constructors for
    `TrajectoryReader` and `TrajectoryWriter` implementors. It replaces the
    `TrajectoryIoError` enum, `TrajectoryIoErrorContext`,
    `TrajectoryCodecErrorContext` and `TrajectoryCodecErrorKind`
    (`ResourceLimitExceeded` is `LimitExceeded`); `Io(_)`, `Codec(_)`,
    `Structure(_)`, `Trajectory(_)`, `TopologyMismatch` and
    `FrameIndexOutOfRange(n)` are kinds `Io`, the codec kinds,
    `InvalidStructure`, `InvalidTrajectory`, `TopologyMismatch` and
    `FrameIndexOutOfRange` with `frame()`. `UnsupportedField(&'static str)`
    is kind `UnsupportedField` with `field()` (`kekule_traj::TrajectoryField`),
    which writers now also set; the XTC and TRR property messages say
    "frame properties". The XYZ frame-byte limit carries its
    `LimitExceeded`. The never-constructed `AtomOrderMismatch`,
    `UnsupportedRandomAccess`, `MissingRequiredTopology` and
    `TrajectoryIoOperation::WriteHeader` are removed.
  - `kekule_openff::Error` returns the wrapped Kekule, I/O, JSON or OFFXML
    error from `source()` (it used to skip to that error's own source) and
    its `Display` gives `ErrorKind`'s description instead of repeating the
    wrapped message; `ErrorKind` gains `Display`. `Error::limit_exceeded()`
    gives the exceeded bound of `ErrorKind::ResourceLimit` failures.
  - `kekule_potentials`: `EvaluationError::Backend { backend, message }` is
    `Backend(Arc<dyn Error + Send + Sync>)`, built with
    `EvaluationError::backend`, with the cause as `source()`;
    `InvalidGeometry::interaction` is an `InteractionKind`;
    `MinimizationError::InvalidOptions` carries a `MinimizeOption` and
    `NumericalFailure` a `NumericalFailure`;
    `OpenFfPotentialError::UnsupportedNonbondedMethod { handler, method }` is
    `UnsupportedVdwMethod(VdwMethod)` or
    `UnsupportedElectrostaticsMethod(ElectrostaticsMethod)`;
    `InvalidParameter { parameter, message }` is `InvalidParameter {
    parameter: openff::OpenFfParameter, value }`, `ZeroTorsionDivisor`,
    `SelfPairException` or `DuplicatePairException`; and
    `AtomCountMismatch::parameter` is `array: openff::PerAtomArray`.
    `MinimizationError`, `EvaluationError` and `OpenFfPotentialError` no
    longer repeat their source in `Display`.
- **Breaking:** Public items live in the module of the domain that owns them,
  and every operation has one home. Behaviour is unchanged; callers update
  paths, names, and signatures as listed.
  - `kekule::core` is renamed `kekule::molecule`.
  - Represented stereo moves from `kekule::core` to `kekule::stereo`:
    `StereoElement`, `StereoElementId`, `StereoElementKind`,
    `TetrahedralStereo`, `DoubleBondStereo`, `AxisStereo`, `StereoCarrier`,
    `StereoGroup`, `StereoGroupId`, `StereoGroupKind`, `StereoDescriptor`,
    `TetrahedralOrientation`, `DoubleBondOrientation`, and
    `AxisOrientation`. `validate_stereo`, `StereoValidationError`, and
    `StereoValidationIssue` stay in `kekule::stereo`.
  - `kekule::stereo` splits its algorithms into submodules.
    `stereo::cip` holds `assign_cip_descriptors`, `CipAssignment`,
    `CipAssignmentError`, `CipAssignmentIssue`, `CipAssignmentOptions`,
    `CipAssignmentReport`, `CipRankingError`, `CipSkipped`, and
    `CipSkippedReason`. `stereo::coordinates` holds
    `infer_coordinate_stereo`, `materialize_coordinate_stereo`,
    `CoordinateStereoError`, `CoordinateStereoMaterializationReport`,
    `CoordinateStereoOptions`, and `CoordinateStereoResult`.
    `stereo::cleanup` holds `detect_stereo_candidates`, `cleanup_stereo`,
    `StereoCandidate`, and `StereoCleanupReport`.
  - `kekule::core::StereoPerception`, the installed CIP state, is
    `kekule::stereo::cip::CipPerception`. `stereo::StereoPerceptionOptions`
    and `stereo::StereoPerceptionError` are `stereo::StereoSearchOptions` and
    `stereo::StereoSearchError`.
  - `Perception`, `PerceptionBuilder`, `PerceptionBuildError`,
    `PerceptionComponent`, and `PerceptionInstallError` move from
    `kekule::core` to `kekule::perception`, and `MalformedRingReason` to
    `kekule::perception::rings`.
  - SMARTS is a format module: `smarts::parse_str(input, options)` replaces
    `query::parse_smarts` and `query::parse_smarts_with_options` and returns
    a `query::QueryGraph`. `SmartsParseOptions`, `SmartsParseError`, and
    `SmartsParseErrorKind` move from `kekule::query` to `kekule::smarts`.
  - Solvation is a module of its own. `kekule::solvation` holds
    `SolventOptions`, `SolvationReport`, `SolvationRadii`,
    `SolvationChargeBasis`, `SolvationError`, `WaterModel`, `PositiveIon`,
    `NegativeIon`, `BoxShape`, `PeriodicBoxOptions`, and `PeriodicBoxError`,
    formerly in `kekule::structure`. `Model::add_solvent(&options)` is
    `solvation::solvate(&mut model, &options)` and
    `Model::add_periodic_box(&options)` is
    `solvation::add_periodic_box(&mut model, &options)`; both still edit the
    model in place and are atomic.
  - The topology editor moves to `kekule::topology::edit`: `TopologyEditor`,
    `EditAtomId`, `EditBondId`, `EditChainId`, `EditResidueId`,
    `EditAtomSiteId`, `EditBond`, `EditMolecule`, `EditChain`,
    `EditResidue`, `EditAtomSite`, `EditCorrespondence`, `TopologyEditError`,
    and `TopologyFinishError`.
  - `kekule::topology::transform` is no longer a module. `TopologySubset`,
    `TopologySubsetCorrespondence`, and `TopologySubsetError` are in
    `kekule::topology`. `transform::retain_instances`,
    `transform::remove_instances`, and `TopologyTransformError` are removed;
    `Topology::subset` with `AtomSelection::for_instances` (and its
    `complement()`) selects whole instances.
  - `topology::MoleculeInstanceView` is `topology::InstanceView`.
    `topology::MoleculeInstance` is no longer public:
    `InstanceView::instance()` is removed (use `id()` and
    `definition_id()`), and `TopologyBuilder::instances()` yields
    `(MoleculeInstanceId, MoleculeDefinitionId)` pairs.
  - `kekule::canon` and `kekule::rotatable_bonds` are removed.
    `canon::atom_ranking` is `descriptors::canonical_atom_ranking`, and
    `rotatable_bonds::detect` is `descriptors::rotatable_bonds`.
    `CanonicalAtomRanking`, `RotatableBondOptions`, and `RotatableBondSet`
    move to `kekule::descriptors`.
  - `Molecule::edit`, `Model::edit`, and `Topology::edit`, which copy the
    owner into a draft, are `to_editor`; `into_editor` is unchanged.
  - Every operation takes its options as a parameter, and the
    `*_with_options` twins are removed; pass `Default::default()` for the
    former plain behaviour. This applies to `perception::valence::perceive_valence`,
    `perception::aromaticity::perceive_aromaticity`,
    `stereo::cip::assign_cip_descriptors`, `stereo::cleanup::detect_stereo_candidates`,
    `stereo::coordinates::infer_coordinate_stereo` and
    `materialize_coordinate_stereo`, `Molecule::add_hydrogens`,
    `alignment::rmsd`, `Ensemble` and `Trajectory` `superpose`, `rmsd`, and
    `aligned_rmsd`, and `Ensemble::cluster_by_radius`.
    `structure::measure::BondDihedral::new(topology, bond, options)` replaces
    `BondDihedral::new` and `with_options`.
  - `perception::rings::perceive_rings(mol, options)` replaces
    `perceive_ring_membership`, `perceive_ring_set`, and
    `perceive_ring_set_with_options`. It installs ring perception and returns
    `()`, like the other perception steps; read the result through
    `Molecule::ring_membership` and `Molecule::ring_set`. The new
    `RingPerceptionOptions::scope` field (`RingPerceptionScope::Basis` by
    default) selects membership-only perception with
    `RingPerceptionScope::Membership`, or `RingPerceptionOptions::membership_only()`,
    which ignores the bounds and cannot fail.
    `perceive_aromaticity_with_ring_options(mol, model, ring_options)` is
    `perceive_aromaticity(mol, model, AromaticityOptions { ring_options, .. })`.
  - `RingPerceptionOptions::default()` and `AromaticityOptions::default()`
    keep their fixed bounds. The bounds the former plain `perceive_ring_set`
    and `perceive_aromaticity` used, which grow with the molecule, come from
    the now public `RingPerceptionOptions::for_molecule` and
    `AromaticityOptions::for_molecule`; the two differ only for molecules
    above about 5,000 atom and bond slots.
  - Substructure search runs only on prepared targets. The free functions
    `substructure::find_match`, `find_matches`, `find_matches_with_options`,
    `visit_matches`, `visit_matches_with_options`, `find_topology_matches`,
    and `find_topology_matches_with_options` are removed.
    `PreparedTarget` and `PreparedTopologyTarget` provide
    `first(query, options)`, `all(query, options)`, and
    `visit(query, options, visitor)`, replacing `find_match`, `find_matches`,
    `find_matches_with_options`, `visit_matches`, and
    `visit_matches_with_options`; `PreparedTopologyTarget::first` is new.
    `TaggedQuery::find_matches` takes `substructure::TupleMode::All` or
    `TupleMode::Distinct` instead of a `bool`.
  - `alignment::kabsch` and `kabsch_with_options` are `alignment::fit`. The
    new free `alignment::aligned_rmsd` fits one view on one set of pairs and
    measures another, as the collection method does per item.
    `Ensemble::pairwise_rmsd` and `pairwise_rmsd_with_options` are
    `Ensemble::pairwise_fitted_rmsd(atoms, options)`.
  - `dssp::assign(model, options)` takes any `&impl AsModelView`, replacing
    `dssp::assign(view, options)` and `dssp::assign_model(&model, options)`.
  - `structure::measure::distance`, `angle`, and `dihedral` take a
    `ConnectivityCheck`, replacing their `*_with_connectivity` variants;
    `ConnectivityCheck::Unrestricted` is the former plain behaviour.
  - Format parsing takes options: `parse_str(input, options)` and
    `parse_reader(reader, options)` in `smiles`, `molfile`, `sdf`, `mmcif`,
    and `pdb`, and `records(reader, options)` in `smiles` and `sdf`. The new
    `smiles::parse_reader` reads one record within the byte limit.
  - Interpretation is a document method taking options:
    `doc.interpret(options)` and `doc.interpret_ensemble(options)` on
    `SmilesDocument`, `MolfileDocument`, `SdfRecord`, `MmcifDocument`,
    `MmcifBlock`, and `PdbDocument`, replacing the plain and
    `*_with_options` methods. The free functions `smiles::interpret`,
    `interpret_with_options`, and `interpret_base`, `molfile::interpret` and
    `interpret_with_options`, and `mmcif::` and `pdb::interpret`,
    `interpret_with_options`, `interpret_ensemble`,
    `interpret_ensemble_with_options`, and `interpret_conformations` are
    removed; call the document method instead.
  - The document shortcuts `to_molecules`, `to_topology`, and `to_model`, and
    their `*_with_options` variants, are removed from every format document;
    use `doc.interpret(options)?.into_molecules()` (or `into_topology`,
    `into_model`). `smiles::to_molecules` and `smiles::to_topology` remain
    the one-call SMILES shortcuts.
  - `kekule-traj`: `io::read_trajectory`, `open_trajectory`,
    `open_indexed_trajectory`, and `write_trajectory` take their options, and
    their `*_with_options` twins are removed. `TrajectoryWriteOptions`
    implements `Default`, which takes the format from the destination
    extension as plain `write_trajectory` did; `create_trajectory_writer`
    accepts it too. `analysis::FrameSuperposer::new(reference, atoms, options)`
    replaces `new` and `with_options`. `periodic::unwrap` is
    `periodic::unwrap_trajectory`, and `FrameBufferData` is `FrameData`.
  - `kekule-traj`: the test helpers `CoordinateFrameReader` and
    `validate_atom_order` are removed, and `MemoryTrajectoryReader` is no
    longer public; fill a `FrameBuffer` from an in-memory frame with
    `FrameBuffer::copy_from`.
  - `kekule-openff`: the `diagnostics` module is removed from the public API.
    The tests that compared lookup keys, input features, and network charges
    with reference data run inside the crate.
- **Breaking:** Every public module is an explicit list of re-exports, and
  every public item has exactly one public path; only `prelude` repeats items.
  No item is renamed and no behaviour changes, so callers only update imports.
  Items that no public path reached are now crate-private, which removes no
  public path.
  - The perception state types are exported only from their
    `kekule::perception` module, no longer from `kekule::core`:
    `valence::{ValenceModel, ValencePerception}`,
    `rings::{Ring, RingSet, RingMembership, RingBasisModel, RingBasisState,
    RingPerception}`, `aromaticity::{AromaticityModel,
    AromaticityPerception}`, `conjugation::{ConjugationModel,
    ConjugationPerception}`, and `resonance::{ResonanceGroup,
    ResonancePerception}`. `ValencePerception`, `RingPerception`, and
    `AromaticityPerception` were reachable only through `kekule::core`.
  - `kekule::rotatable_bonds::PerceptionError` is removed; use
    `kekule::perception::PerceptionError`.
  - `kekule::core::Result`, an alias of `Result<T, MoleculeError>`, is no
    longer public.
  - `kekule::prelude` holds `Molecule`, `MoleculeEditor`, `Atom`, `Bond`,
    `BondOrder`, `Element`, `ImplicitHydrogens`, `Topology`, `Model`,
    `Positions`, and `Quantity`. `AtomId`, `BondId`, and `Hierarchy` left it;
    import them from `kekule::core` and `kekule::topology`.
  - The 25 interpretation types shared by mmCIF and PDB are exported only
    from `kekule::macromolecular`, no longer from `kekule::mmcif` and
    `kekule::pdb`: `AltLocDecision`, `AltLocPolicy`, `AltLocPreference`,
    `AltLocResidue`, `AltLocSelection`, `AltLocSelectionReason`,
    `AtomProvenance`, `BondEvidence`, `BondProvenance`, `CellOmissionReason`,
    `ConnectionResolutionReason`, `ConnectivityOptions`, `EntityKind`,
    `InstanceProvenance`, `ModelSelection`, `SourceResidueId`,
    `SourceResiduePosition`, `StructureInterpretOptions`,
    `StructureInterpretation`, `StructureInterpretationReport`,
    `StructureInterpretIssue`, `StructureInterpretError`,
    `StructureEnsembleInterpretOptions`, `StructureEnsembleInterpretation`,
    and `StructureEnsembleInterpretError`.
  - `UnrepresentablePolicy` is exported only from `kekule::diagnostics`, no
    longer from `kekule::mmcif`, `kekule::molfile`, and `kekule::sdf`.
  - `MoleculeWriteError` and `MoleculeWriteErrorKind` are exported only from
    `kekule::molfile`, no longer from `kekule::smiles`, and
    `MoleculeWriteError`, `MolfileInterpretOptions`, and `MolfileWriteVersion`
    no longer from `kekule::sdf`.
  - `kekule-traj` and `kekule-openff` list their exports explicitly; none of
    their public paths changes.
- **Breaking:** `kekule-traj` indexed readers are opened directly with
  `IndexedXyzReader::new`, `IndexedDcdReader::new`, `IndexedTrrReader::new`,
  and `IndexedXtcReader::new`, which take the same arguments as the
  sequential constructors. The sequential readers' `into_indexed` is removed:
  after a sequential read it indexed the wrong frames. TRR and XTC started
  the index at the current frame, so three frames read once indexed as two
  and `read_frame(0)` returned frame 1. DCD failed on its declared frame
  count, and XYZ indexed from byte 0 of the stream instead of the position
  the reader was opened at. Each indexed reader now takes its opening
  position as frame 0.
- `kekule-traj` no longer depends on `molly`. The XTC `variant` in
  trajectory metadata no longer names the writer and reads, for example,
  `Xtc1995; first payload 92 bytes`.
- **Breaking:** `CoordinateStereoResult` and
  `CoordinateStereoMaterializationReport` gain `disagreements`, the asserted
  stereo elements whose configuration the coordinates contradict. Inference
  still fills only foci without an element and leaves asserted ones, including
  explicitly unknown configurations, unchanged; that contract is now documented.
  Unknown configurations and flat or degenerate geometry never disagree.
- **Breaking:** `MolfileInterpretationWarning` is `#[non_exhaustive]` and gains
  `AtomParityContradictsCoordinates`.
- **Breaking:** `MoleculeWriteErrorKind` says why a SMILES or Molfile writer
  failed. The new `MissingPerception` kind marks a source that must be
  perceived before writing, which used to be reported as
  `UnsupportedRepresentation`. Canonical SMILES classifies a failed hydrogen
  normalization by its cause instead of always blaming missing perception.
  `UnsupportedRepresentation` now means only that the format cannot encode the
  content. `InvalidMetadata` is removed: SDF titles and data fields have always
  been rejected as `SdfWriteError::InvalidTitle` and `InvalidDataField`.
- **Breaking:** The interpretation types shared by macromolecular formats have
  format-neutral names and a namespace of their own, `kekule::macromolecular`,
  which is their only public path. `MmcifInterpretOptions`,
  `MmcifInterpretation`, `MmcifInterpretationReport`, `MmcifInterpretIssue`,
  and `MmcifInterpretError` are now `StructureInterpretOptions`,
  `StructureInterpretation`, `StructureInterpretationReport`,
  `StructureInterpretIssue`, and `StructureInterpretError`, and the ensemble
  types `MmcifEnsembleInterpret{Options,ation,Error}` are now
  `StructureEnsembleInterpret{Options,ation,Error}`. The `Mmcif` prefix is
  dropped from `AltLocPolicy`, `AltLocPreference`, `AltLocSelection`,
  `AltLocSelectionReason`, `AltLocDecision`, `AltLocResidue`, `ModelSelection`,
  `ConnectivityOptions`, `AtomProvenance`, `InstanceProvenance`,
  `BondEvidence`, `BondProvenance`, `ConnectionResolutionReason`, and
  `EntityKind`, and `MmcifResidueId` and `MmcifResiduePosition` are now
  `SourceResidueId` and `SourceResiduePosition`. Types specific to mmCIF
  documents and writing keep their prefix.
- **Breaking:** mmCIF files without `_chem_comp_bond` rows, such as wwPDB
  archive entries, no longer fall apart into one molecule per unbonded atom:
  residue bonds come from the bundled or caller templates, and residues no
  template covers have their bonds inferred from covalent radii. A heavy atom
  whose name its residue template lacks is an error. Formal charges not stated
  by `_atom_site.pdbx_formal_charge` come from the template, so lysine,
  arginine, and histidine are cations in hydrogen-free models; model hydrogens
  adjust heteroatom charges and select histidine tautomers.
- **Breaking:** Metal coordination (`_struct_conn` type `metalc`, and template
  bonds flagged `pdbx_metal_coordination_flag`) becomes `Dative` bonds, so a
  metal site and its ligands form one molecule. The mmCIF writer emits dative
  bonds as `metalc` connections instead of rejecting them, and names water
  atoms `O`, `H1`, `H2`.
- Polymer links between residues adjacent in sequence require their linking
  atoms to lie within bonding distance; longer gaps are reported as chain
  breaks. Without `_entity_poly`, the residues' templates decide the polymer
  type: a residue without a polymer template takes its neighbour's linkage,
  and two such residues link by atom names.
- **Breaking:** `SourceResiduePosition` gains `RepeatedAuthor` for residue
  numbers that recur within a chain, and interpretation errors no longer name
  mmCIF in their messages.
- **Breaking:** mmCIF documents keep one line-normalized copy of the source
  and store every tag and value as a compact span into it, instead of one
  owned string per value. `MmcifEntry`, `MmcifItem`, `MmcifLoopTable`, and
  `MmcifValue` are now borrowed views with a lifetime: `MmcifBlock::entries()`
  and `MmcifLoopTable::row()` return iterators, values are returned by value,
  and `MmcifLoopTable::value_at` reads a cell by a column resolved once with
  `column_index`. Parsing a 400,000-row atom-site table is about four times
  faster.
- **Breaking:** `MmcifParseError` and `StructureInterpretError` report `kind()` and
  `location()` instead of `line()`. `StructureEnsembleInterpretError` gains
  `kind()`, `location()`, and an error `source()`.
- **Breaking:** Molfile and SDF record interpretation rejects unsupported
  content by default instead of ignoring it: V2000 property records other
  than `M  CHG`, `M  ISO`, and `M  RAD` (such as S-groups), atom aliases,
  values, and group abbreviations; V3000 atom options other than `CFG`,
  `CHG`, `MASS`, `RAD`, `HCOUNT`, and `VAL`, bond options other than `CFG`,
  collections other than enhanced stereo groups, blocks such as `SGROUP`, and
  other CTAB records; and text after `M  END`. Previously only V3000 atom and
  bond options failed, and the rest was listed by line in
  `MolfileInterpretationReport::ignored_record_lines`, which is removed.
  V3000 option values in parentheses or quotes are one field, so list-valued
  options such as `RGROUPS=(1 1)` are unsupported content rather than syntax
  errors.
- **Breaking:** Molfile codes are decoded while parsing. Unknown bond types,
  stereo codes that do not fit the bond order, and out-of-range mass numbers,
  `HCOUNT`, or `VAL` now fail parsing instead of interpretation, and negative
  mass numbers are rejected instead of ignored. `MolfileDocument` no longer
  keeps a copy of its source: `source()`, `atom_records()`, `bond_records()`,
  `property_records()`, `unsupported_records()`, and `MolfileLine` are
  removed.
- **Breaking:** `MolfileParseError`, `MolfileInterpretError`,
  `SdfParseError`, and `SdfInterpretError` report `kind()` and `location()`
  instead of `line()`. Interpretation failures that concern no source line
  have no location instead of a placeholder line. `SdfInterpretErrorKind` is
  removed; the Molfile failure is the error `source()`.
- **Breaking:** Locations inside SDF records are lines of the SDF input,
  where Molfile-level lines used to count from the record start. Atom and
  bond mappings report `location()` instead of `source_line()`, and Molfile
  interpretation warnings carry a `location`. `SdfRecord` reports `number()`
  and `location()` instead of `source_record_number()` and
  `source_start_line()`, `SdfDataField::line()` is now `location()`, and
  `SdfRecordInterpretationReport::source_start_line()` is now `location()`.
- **Breaking:** SDF records are interpreted individually, so one failing
  record no longer fails its siblings: `sdf::interpret`,
  `SdfDocument::interpret`, and `SdfInterpretation` are removed in favor of
  `SdfRecord::interpret`. Records are parsed from the input lines instead of
  re-joining each record's Molfile text. `MolfileInterpretation::into_parts`
  also returns the omitted content.
- **Breaking:** Every format namespace pairs `interpret(document)` with
  `interpret_with_options(document, options)`. `mmcif::interpret` and
  `mmcif::interpret_ensemble` now take only the document; pass options to
  the new `mmcif::interpret_with_options` and
  `mmcif::interpret_ensemble_with_options`. `mmcif::interpret_block`,
  `interpret_ensemble_block`, and `interpret_conformations_block` are removed;
  call the same-named methods on `MmcifBlock` instead.
- **Breaking:** `MolWriteError` and `MolWriteErrorKind`, returned by the
  Molfile and SMILES writers, are renamed `MoleculeWriteError` and
  `MoleculeWriteErrorKind`.
- **Breaking:** SMILES records are parsed in one pass that produces both the
  document tokens and the parsed program, and CXSMILES fields are read while
  parsing instead of during interpretation. A malformed extension field, an
  invalid radical code, or an out-of-range group number now fails parsing,
  so `interpret_base` no longer projects records whose extension is
  malformed. Unknown and unsupported fields still parse and fail
  interpretation by default. `SmilesDocumentTokenKind::Unsupported`, which
  no parsed document contained, is removed.
- **Breaking:** `SmilesParseError` and `SmilesInterpretError` report `kind()`
  and `location()` (the record's input line and the byte column) besides the
  record-relative `offset()`, and display the location instead of the offset.
- The default `MmcifParseOptions` limits are consistent with each other: the
  token budget admits the default 5,000,000 atom-site rows of a typical
  21-column table, and the input limit is 1 GiB. Previously the default token
  budget rejected atom-site tables above about 476,000 rows.
- `Topology` is one flat owner. Instances, dense orders, hierarchy, and
  properties sit beside the definitions instead of in a shared allocation,
  and layout identity is an explicit token minted at publication. Perception
  snapshots still share static storage, including properties until one
  snapshot edits them.
- **Breaking:** `Conformation` and `ConformationMut` are removed. `Model`,
  `EnsembleMember`, and `TrajectoryFrame` own their structure fields
  directly, and each holds only the fields meaningful for it: all three have
  positions, an optional cell, and structure properties; models and members
  also have occupancies and B-factors; frames also have velocities, forces,
  time, and step.
  - `Model::new`, `EnsembleMember::new`, and `TrajectoryFrame::new` take
    `Positions`; each type has `with_cell`.
  - Read structure state from the owner (`positions()`, `cell()`,
    `properties()`, `occupancies()`, ...) and change it with the owner's
    dimension-preserving setters (`set_positions`, `set_position_at`,
    `set_cell`, `set_properties`, `properties_mut`, `set_occupancy`, ...).
    The same setters are on the member and frame editors returned by
    `get_mut`, and on `ModelBuilder`. The index-based `set_position` of the
    former `ConformationMut` is now `set_position_at`, beside the existing
    ID-based `Model::set_position`.
  - `conformation()`, `conformation_mut()`, `into_conformation()`,
    `Model::replace_conformation`, `Model::into_parts`, and `ModelView::new`
    are removed. `ModelView` no longer dereferences to a conformation; it has
    its own accessors, and a view of a trajectory frame reports no
    occupancies or B-factors. `Realization` no longer requires `Deref`.
  - Trajectory frames cannot hold occupancies or B-factors, so trajectory
    writers no longer reject them, and `FrameBufferData` borrows only
    structure properties from a source frame.
- **Breaking:** `Ensemble` and `Trajectory` each own their topology,
  collection properties, and items and implement their own operations, so
  the two can diverge. The generic `Realization` trait and the
  `RealizationView`, `RealizationMut`, and `RealizationIter` types are
  removed. `EnsembleMemberView`, `EnsembleMemberMut`, `TrajectoryFrameView`,
  and `TrajectoryFrameMut` are now concrete types with the same methods, and
  `iter()` returns `EnsembleIter` or `TrajectoryIter`. Use
  `EnsembleMemberView::new` or `TrajectoryFrameView::new` in place of
  `RealizationView::new`.
- **Breaking:** "Structure" is the common term for a model, ensemble member,
  or trajectory frame, replacing "realization" and "conformation":
  `RealizationProperties` and `RealizationPropertiesMut` are now
  `StructureProperties` and `StructurePropertiesMut`,
  `ModelAtomView::realization_property` is `structure_property`, and
  `ConformationError` is `StructureError`. Error variants that wrapped it are
  renamed from `Conformation` to `Structure`.
- **Breaking:** `RealizationError` is split into `EnsembleError` and
  `TrajectoryError`, each with only the variants its collection can produce;
  `ItemCountMismatch` becomes `MemberCountMismatch` or `FrameCountMismatch`.
  The `kekule-traj` error formerly named `TrajectoryError` is now
  `TrajectoryIoError`, and its `Realization` variant is `Trajectory`.

### Fixed

- Represented stereo is checked against the hydrogen declaration it relies
  on. A tetrahedral center needs exactly one implicit-hydrogen carrier per
  fixed implicit hydrogen, and a double-bond endpoint may name an implicit
  hydrogen only when its fixed count is not zero. Before, `[C@H](F)(Cl)Br`
  with its center's count changed to `Fixed(0)` published a center whose
  fourth ligand did not exist. The failure is the new
  `StereoValidationIssue::ImplicitHydrogenCarrierMismatch`; inferred counts,
  unknown before perception, are not checked.
- Structure writers no longer silently drop what an item is. `ModelView`
  gains `kind()`, a `StructureKind` of `Model`, `Member { weight, energy }`
  or `Frame { time, step, velocities, forces }`. Before, `sdf::write(&trajectory, …)`
  dropped each frame's time and step, and `SdfRecordSource::model(&member)`
  dropped the weight and energy that `SdfRecordSource::from(member)` wrote.
  - SDF writes a member's weight and energy as data fields however its view
    is passed, and fails on a frame's time, step, velocities or forces
    unless the new `SdfWriteOptions::with_frame_metadata(UnrepresentablePolicy::Omit)`.
  - Molfile fails on an ensemble member (its weight is relative to members
    the record does not hold, and it may have an energy) and on frame state,
    unless `MolfileWriteOptions::with_ensemble_metadata` or
    `with_frame_metadata` omits it.
  - An mmCIF model block of an ensemble member fails unless
    `MmcifWriteOptions::with_ensemble_metadata` omits its weight and energy,
    as ensemble blocks with unequal weights already did; a frame's state
    fails unless the new `with_frame_metadata` omits it.
  - The failure is `DiagnosticKind::Unsupported` with the new
    `FormatErrorDetail::UnrepresentableState(StructureField)`.
- CIP assignment no longer ranks an unperceived inferred hydrogen count as
  zero hydrogens. Unperceived `C[C@@H](O)[CH3]` was labelled R, although the
  centre carries two methyls. `assign_cip_descriptors` now fails with the new
  `CipAssignmentIssue::UnknownHydrogenCount { atom }` for every atom whose
  implicit count is inferred but not perceived, and leaves perception
  unchanged; run valence perception first. An unknown count found while
  ranking is reported the same way instead of as `UnresolvedPriority`.
- Canonical SMILES of a molecule with a ring now requires installed
  aromaticity perception and otherwise fails with
  `MoleculeWriteErrorKind::MissingPerception`. Unperceived, the two Kekule
  forms of o-xylene were written as two different "canonical" strings,
  `CC1=C(C)C=CC=C1` and `CC1=CC=CC=C1C`; perceived, both are `Cc1ccccc1C`,
  as RDKit writes them. Acyclic molecules need no aromaticity. A molecule
  with a stereo center or E/Z endpoint on an aromatic atom is still written
  in its stored Kekule form, now documented on `SmilesWriteMode::Canonical`.
- Molfile query hydrogen counts are no longer read as fixed hydrogen counts.
  The V2000 hydrogen-count field and V3000 `HCOUNT` are CTfile query
  constraints ("at least n hydrogens"), yet a V2000 code of 3 became
  `ImplicitHydrogens::Fixed(2)` without any report. A nonzero value is now
  unsupported content (`MolfileUnsupportedContent::AtomField` with field
  `hydrogen count`, or `AtomOption` with key `HCOUNT`): rejected by default,
  or reported and omitted with `UnsupportedContent::Report`, leaving the
  atom's count to its declared valence or to inference. A declared valence
  is the only Molfile hydrogen declaration. `MolfileAtom::hydrogen_count` is
  removed.
- PDB and mmCIF read deuterium and tritium. The element symbols `D` and `T`
  failed as unknown elements, so neutron structures and heavy water (`DOD`)
  could not be read; they now read as hydrogen with mass number 2 and 3, as
  component dictionary entries already did, through one symbol reader shared
  by the three formats. The mmCIF writer writes these isotopes as `D` and `T`
  instead of rejecting them, and still rejects isotopes it cannot name.
- Structure interpretation no longer drops a stated unit cell silently. PDB
  `CRYST1` records are typed (`PdbDocument::cryst1`, `PdbCryst1`) and give
  the model its periodic cell by the rule mmCIF `_cell` follows: space group
  P 1 or none, and not the 1 Å placeholder. Before, PDB entries never had a
  cell. Cell parameters in either format that are not the model's cell, being
  incomplete, under another space group, or the placeholder, are reported as
  the new `StructureInterpretIssue::CellOmitted` with a
  `CellOmissionReason` and the source location.
- mmCIF glycan links (`_pdbx_entity_branch_link`) bond the residues of every
  copy of a branched entity. Each end of a link resolved to the first matching
  residue of any copy, so when copies shared a molecule only the first got its
  glycosidic bonds, and a copy missing a residue was bonded to another copy's.
  Links now apply within each asym that `_pdbx_branch_scheme` lists, only
  within bonding distance; a longer gap is reported as
  `StructureInterpretIssue::ChainBreak`, as for polymer links.
- `MoleculeEditor` keeps represented stereo valid symmetrically and locally.
  `add_bond` never pruned, so a bond to a stereo center left an invalid
  assertion that failed `finish` with `InvalidStereo`, while every
  `delete_bond` pruned all invalid stereo in the draft, so adding the same
  bond and deleting any unrelated bond published with the center's assertion
  silently gone. `add_bond` and `delete_bond` now prune exactly the elements
  that the edited bond invalidates, among those whose focus, axis endpoints
  or carriers include its endpoints. The new
  `MoleculeEditor::pruned_stereo_elements` and `take_pruned_stereo_elements`
  report every element that structural edits pruned: adding, deleting or
  rewiring bonds, changing bond orders, deleting atoms, and oxohalogen
  normalization.
- Models read from PDB can be written as mmCIF. A PDB author chain holds its
  protein, ligands, and water, but the writer planned one entity per chain,
  so `mmcif::write` failed with `ConflictingAsymEntityClassifications` on any
  such chain (1AKE among them), and polymer residues without a
  `label_seq_id` made bonds between them ambiguous. The writer now gives each
  entity instance of a chain without a source `label_asym_id` its own label
  asym: the chain's polymer keeps its label, each ligand residue and the
  chain's water get labels of their own such as `A_2`, and every one keeps
  the chain's `auth_asym_id`. A source asym is still never split. Polymer
  residues without a `label_seq_id` are numbered from 1 in chain order. Under
  canonical classification, a metal, saccharide, or water residue bonded to a
  polymer is no longer written as a polymer residue; explicit classifications
  hold as given.
- The XTC writer encodes compressed coordinates itself, following GROMACS
  `xdr3dfcoord`, instead of through molly 0.6.1. molly packed integers wider
  than 64 bits with their axes reversed, so frames with wide spans at high
  precision could not be read back, such as a 660 nm span at 2^14 per nm or
  a 400 nm box at 10^4 per nm. Ordinary frames are written byte for byte as
  before.
- The XTC writer no longer writes a corrupt frame when the coordinates on one
  axis span more than the selected precision can encode, which it did
  silently in release builds. It now rejects such a frame with
  `TrajectoryCodecErrorKind::InvalidFrame` before writing anything, as
  GROMACS does, bounding the scaled coordinates and each axis's span by
  `i32::MAX - 2`. At a precision of 10^6 per nm, a frame from -1500 to
  1500 nm is rejected.
- Isomeric and canonical SMILES write explicitly unknown stereo unmarked,
  as RDKit does, instead of refusing the molecule. SMILES has no notation for
  an unknown configuration, so an amidine C=N read with a Molfile "either"
  mark is written `CNC(C)=N`; it reads back as unspecified.
- Canonical SMILES no longer panics on an E/Z bond whose only carrier at one
  endpoint is an explicit hydrogen, such as the N-H of `[H]/N=C/C` read from
  an RDKit-embedded SDF record. Hydrogen normalization collapsed that
  hydrogen, leaving no atom to carry the direction mark; it now stays
  explicit, and the output matches RDKit's (`[H]/N=C/C`).
- Structure writers no longer drop a model's periodic cell silently. mmCIF
  writes a cell periodic along all three axes in the standard
  crystallographic frame as `_cell` in space group P 1, and mmCIF reading now
  takes `_cell` as the model's cell when the space group is P 1 or absent
  (not for PDB's 1 Å placeholder). A cell mmCIF cannot hold (partially
  periodic, rotated, or differing between ensemble members) fails with
  `MmcifWriteError::UnrepresentableCell`. Molfile and SDF cannot hold any
  cell and fail with `UnsupportedRepresentation`. The new
  `MmcifWriteOptions::cell`, `MolfileWriteOptions::cell` and
  `SdfWriteOptions::cell` set to `UnrepresentablePolicy::Omit` write the
  structure without it.
- Writing an ensemble no longer drops its members' weights and energies
  silently. SDF writes them to each member's `kekule.weight` and
  `kekule.energy.kJ_per_mol` data fields (`sdf::WEIGHT_FIELD`,
  `sdf::ENERGY_FIELD`), and the new `sdf::ensemble` assembles interpreted
  records back into a weighted ensemble. mmCIF cannot carry them, so writing
  unequal weights or any energy fails with
  `MmcifWriteError::UnrepresentableEnsembleMember` unless
  `MmcifWriteOptions::ensemble_metadata` is `UnrepresentablePolicy::Omit`.
- V2000 atom fields are read from their CTfile columns, so a three-digit atom
  map that touches the field before it, as Kekule itself writes maps 100 to
  999, is no longer lost on reading.
- A present but nonnumeric V2000 hydrogen-count, valence, charge, atom-map,
  mass-difference or bond stereo field is a syntax error instead of reading
  as absent.
- Nonzero V2000 stereo care, H0 designator, inversion/retention and
  exact-change atom fields and ring/chain topology and reacting-center bond
  fields are reported as unsupported content, like their V3000 options,
  instead of being dropped silently.
- A V2000 atom-block mass difference sets the isotope when no `M  ISO`
  record replaces it (`MolfileAtom::mass_difference`). Like RDKit, it counts
  from the element's most abundant isotope; an element without a naturally
  abundant isotope fails interpretation instead.
- Molfile writing fails with `UnsupportedRepresentation` for an atom map of
  0, which both versions write and read as no atom map, instead of silently
  dropping it.
- Proper and improper torsions whose amplitudes are all zero contribute zero
  energy and gradient at any geometry. They used to be rejected as a
  `DegenerateDihedral` when their atoms were collinear, so `OpenFfPotential`
  could not evaluate linear groups such as acetylene, whose torsions Rosemary
  zeroes. Torsions with a nonzero amplitude still need a defined dihedral.
- A PDB `TER` record ends the residue it follows as well as the chain's
  polymer. A segment that restarted with the same chain, residue number, and
  insertion code used to join that residue, and its repeated atom names failed
  as duplicate alternate-location records; it is now a new residue, reported
  with its occurrence like a number that recurs after other residues.
- `MmcifParseOptions::max_atom_site_rows` stops parsing at the first excess
  `_atom_site` loop row instead of after buffering the whole loop, so memory
  stays bounded by the limit. The error now names the line of that row rather
  than the `loop_` keyword, and takes precedence over syntax errors later in
  the loop.
- mmCIF parsing no longer takes time quadratic in the values on one line.
  Each value searched for the end of its line from the line's start, so a
  loop written on one long line was tokenized in O(length × values).
- The XYZ reader's `max_scratch_bytes` covers its reusable line buffer as well
  as its positions, as the limit's combined-scratch contract states. The
  buffer grows only within the budget the positions leave, so a line longer
  than that fails with `ResourceLimitExceeded` before it is buffered, instead
  of growing the buffer up to the line limits regardless of the scratch limit.
- The XYZ reader's `max_frame_bytes` check counts the bytes each line takes in
  the source, terminator included. A CRLF line was counted one byte short, and
  a final line without a terminator one byte long, so the limit depended on
  line endings.
- A 3D Molfile or SDF record no longer gives E/Z to a double bond whose
  endpoint carries two identical terminal ligands, such as a vinyl `=CH2`
  drawn with its hydrogens. The configuration was arbitrary, and canonical
  SMILES depended on atom order. Flat drawings still assert E/Z at every
  drawn double bond. Writing a conformation with such an assertion now fails
  as unsupported instead of emitting it.
- Molfile and SDF wedges, `CFG` parities, and the writer accept a nitrogen
  whose lone pair is a stereo carrier: a nitrogen in a three-membered ring or
  at a bridgehead, as in quinine. Writing a 3D model with such a center,
  including one Kekule had just read, failed with an unencodable stereo
  element, and a drawing wedged at the nitrogen failed to interpret.
- A V3000 atom `CFG` parity that contradicts its atom's 3D coordinates no
  longer overrides them silently. The coordinates decide the configuration, as
  they already did for wedges, and interpretation reports
  `AtomParityContradictsCoordinates`. Flat drawings still take configurations
  from parities.
- The Molfile writer's error for asserted stereo its coordinates contradict
  names the center or bond and the contradiction instead of reporting an
  unencodable stereo element.
- `OverwritePolicy::Forbid` path writers check that the destination's
  filesystem supports hard links, which publication needs to never replace a
  file, when the writer is created. On FAT, exFAT, and some network shares they
  now fail before any frame is written, with an error naming
  `OverwritePolicy::Replace`, instead of after writing every frame.
- `OverwritePolicy::Replace` replaces an existing destination on Windows too,
  where it used to be refused.
- On Unix, finishing a path writer synchronizes the destination directory, so
  a trajectory reported as published survives a crash.
- DCD writing with `DcdTimePolicy::HeaderDelta` accepts frame times that
  match step × `DELTA` to f32 precision, the precision `DELTA` has in the file.
  A 0.002 ps timestep used to be rejected from 2 ps on, because rounding it to
  f32 alone exceeded the old 1e-9 relative tolerance.
- XYZ, DCD, TRR, and XTC writers refuse further frames and finishing after a
  write fails partway through a frame or DCD header update, instead of
  appending to, and reporting as complete, a stream that may hold a partial
  frame. A rejected frame still writes nothing and leaves the writer usable.
- Cell-validation errors from the DCD, TRR, and XTC writers state only the
  cause, no longer the reused reader's "while attempting to read frame"
  context.
- V3000 records longer than the CTfile's 80 columns, such as atoms with
  round-trip coordinates and several properties or large stereo collections,
  continue on following lines ending in `-` instead of running past the limit.
- Molfiles set the chiral flag when they assert absolute stereo: a specified
  tetrahedral or axis center that is ungrouped or in an `ABS` group. An unset
  flag made BIOVIA-convention readers, and RDKit's
  `TranslateChiralFlagToStereoGroups`, read those centers as a racemic `AND`
  group.
- mmCIF values starting with `$`, `[`, or `]`, which CIF 1.1 reserves, are
  quoted.
- Automatic Molfile version choice promotes to V3000 only when V2000 cannot
  represent the content, and skips the V2000 attempt when the atom and bond
  counts or enhanced stereo groups already rule it out. Other failures are
  reported as they occur instead of being retried as V3000.
- Molfile and SDF output states its dimensional code in the header's program
  line, so readers such as RDKit treat a written conformation as 3D instead of
  as a 2D drawing. The code is `2D` exactly when every written z is zero,
  including a coordinate-free molecule, since RDKit takes any nonzero z as 3D
  and then ignores wedges. A flat drawing whose wedge or crossed bond carries
  stereo is therefore written on the z = 0 plane; other coordinates are written
  as given. The program name moves to the CTfile program columns 3-10, leaving
  the user-initials field blank.
- mmCIF residues whose bonds come from the block's own `_chem_comp_bond` table
  attach the hydrogens the table omits, such as N-terminal `H3` or a
  5'-terminal `HO5'`, to their nearest heavy atom, as residues bonded from
  templates do, instead of leaving each as a one-atom molecule. Charges then
  follow the attached hydrogens.
- A ring nitrogen with one hydrogen more or fewer than its template, such as
  the N3-protonated cytosine of i-motif DNA or an imidazolate histidine, has
  its charge changed by one instead of failing interpretation, whatever its
  template bond orders.
- Publishing a topology no longer takes time quadratic in the residues of one
  chain or the atom sites of one residue. A 200,000-residue chain now validates
  in about 0.1 s instead of 14 s, which also dominated mmCIF interpretation of
  large structures.
- V3000 Molfiles may omit the BOND section when their COUNTS line declares no
  bonds, as RDKit writes molecules without bonds. Declared bonds still
  require the section.
- `TopologyEditor` and `ModelEditor` can bond fragments of two occurrences
  that were both edited in the same draft, for example after deleting a bond
  in each. Merging copied the second occurrence's atom and bond annotations
  as if its draft molecule were compact, so rows kept for deleted atoms or
  bonds made `add_bond` fail with a property `LengthMismatch`. Only live rows
  are copied now, each to its new slot.

## [0.3.0] - 2026-10-10

This release adds the `kekule-openff` and `kekule-openff-ash` crates for OpenFF
parameterization, rebuilds `kekule-potentials` around OpenFF energies and L-BFGS
minimization, and moves trajectories and alignment into `kekule`. It contains
breaking API changes throughout the workspace.

### Added

- The `kekule-openff` crate: pure-Rust SMIRNOFF parameter assignment with
  native NAGL partial charges. It bundles the OpenFF Rosemary force field
  (`ForceField::rosemary`) and, through the default `ash` feature, the Ash
  charge model from the new `kekule-openff-ash` data crate (`NaglModel::ash`),
  so a complete parameterization needs no Python, C toolchain, external files,
  or network access. `ForceField::parameterize` assigns a shared topology once
  per molecule definition and `parameterize_molecule` takes one molecule; both
  take a `ChargeMethod` (a NAGL model, or `ChargeMethod::LibraryOnly`). Failures
  are `Error` values with a stable `ErrorKind`. Custom OFFXML within the
  supported SMIRNOFF subset and other schema-2 NAGL bundles are accepted, and
  `kekule_openff::diagnostics` exposes NAGL features, raw inference, and lookup
  keys. There is no molecule size limit. The crate's `CONTRACT.md` records the
  supported subset, assignment semantics, error kinds, and validation. Both
  crates are licensed `(MIT OR Apache-2.0) AND CC-BY-4.0` because they embed
  CC BY 4.0 OpenFF data.
- NAGL lookup selects a stored entry only when the input is exactly that
  entry's molecule (isotopes ignored). Other bond-order or charge-placement
  forms that upstream's fixed-H InChI lookup also merges use inference instead;
  for Ash these are exotic, mostly with formal charges of magnitude 2-6.
- Add `kekule_potentials::openff::OpenFfPotential`, which evaluates OpenFF
  energies, gradients, and per-component gradients from a `ParameterizedTopology`
  in vacuum without cutoffs, with optional replacement charges.
- Add L-BFGS `minimize` and `minimize_with_observer` with a strong-Wolfe line
  search, per-step displacement bound, singular-trial backtracking, and
  `Minimization::to_model`.
- Add `kekule_traj::periodic::make_molecules_whole`, `image_molecules`, and
  temporal `unwrap`, which act in place on a `Trajectory`. They support
  triclinic, rotated, and partially periodic cells, validate bonded ring
  closure, and reject ambiguous temporal crossings. Imaging uses explicitly
  selected anchor molecules. Unwrapping rejects decreasing available times,
  including across frames without timestamps; equal times are allowed.
- Add streaming `periodic::MoleculeImager`, `periodic::TrajectoryUnwrapper`, and
  `analysis::FrameSuperposer`, which apply the same transformations to a
  `FrameBuffer` and take the caller's frame index for diagnostics. Unwrapping
  retains state across chunks, checks consecutive source indices, supports
  explicit reset, and rolls back on failure.
- Add `rmsf` and `contact_occupancy` over a `Trajectory`, where every frame
  counts once; they reject ensembles, whose statistics must be weighted.
- Add `kekule_traj::io::read_trajectory` and `read_trajectory_with_options` to
  load complete trajectories through the existing streaming codecs, preserving
  decoded frame state, topology sharing, and validation.
- Add `io::write_trajectory` and `write_trajectory_with_options` for atomic saving
  through the strict codecs, with extension inference, explicit format/precision
  options, metadata preservation checks, and overwrite protection.
- Add a trajectory workflow example that loads an mmCIF topology, prints frame
  information, and aligns to the first frame. Streaming readers remain public
  for processing files without loading every frame into memory.
- Add infallible `AtomSelection::all(&topology)` with authoritative dense order
  and exact topology sharing.
- Add an optional comparison of the periodic transformations against references
  generated with pinned MDTraj and MDAnalysis versions
  (`trajectory_periodic_reference` example), and an informational
  frame-access/superposition benchmark.

### Changed

- **Breaking:** An atom's implicit hydrogen count is either fixed or wholly
  inferred. `HydrogenDeclaration { Infer { explicit }, Fixed }` becomes
  `ImplicitHydrogens { Inferred, Fixed }`, and the mixed "stored count plus
  inference" state is removed. `Molecule`, `MoleculeEditor`, and topology atom
  views report `explicit_hydrogens`, `implicit_hydrogens`, and
  `total_hydrogens`; `implicit_hydrogens` is now the complete non-graph count
  instead of the perceived part, which `Perception::inferred_hydrogens` reports.
  `AddHydrogensOptions::explicit_only` becomes `fixed_only`,
  `AddedHydrogenOrigin::ExplicitCount` and `Implicit` become `Fixed` and
  `Inferred`, `HydrogenCountAdjustment` reports the resulting `hydrogens`
  declaration, and `HydrogenTransformError::HydrogenCountNotPreserved` is
  removed. Installing perception that infers hydrogens on a fixed count fails
  with `PerceptionInstallError::InferredHydrogensOnFixedAtom`. V2000 and V3000
  writers no longer have an unencodable hydrogen state. See
  [hydrogen semantics](docs/hydrogen-semantics.md) for migration.
- **Breaking:** `Trajectory`, `TrajectoryFrame`, `Velocities`, and `Forces` move
  from `kekule-traj` into `kekule::structure`, next to `Ensemble`. The two
  collections stay distinct types over one private store and share `new`,
  `from_items`, `get`/`get_mut`/`iter`, `push`, `replace`, `remove`,
  `replace_positions`, `select`, `subset`, `perceive`, `into_parts`, and
  `into_items`; item views are `EnsembleMemberView`/`EnsembleMemberMut` and
  `TrajectoryFrameView`/`TrajectoryFrameMut`. `subset` replaces
  `Trajectory::slice` for atom selections, and the new `select` copies items in
  any order, including ranges, strides, and repeated indices.
  `Ensemble::from_models` consumes models.
  `Trajectory::into_ensemble` projects frames onto equally weighted members
  without copying conformations. `TrajectoryError` wraps core
  `ConformationError` and `RealizationError`.
- **Breaking:** every `EnsembleMember` carries a finite, strictly positive
  relative weight: `EnsembleMember::new(conformation, weight)` is fallible,
  `weight()` returns `f64`, and `set_weight` takes `f64`. Models, mmCIF
  coordinate models, and trajectory frames become equally weighted members
  (weight `1.0`). `Ensemble::normalize_weights` keeps weight ratios and cannot
  overflow; `RealizationError::MissingWeight` and `ZeroTotalWeight` are removed.
- **Breaking:** realization payloads hold a `Conformation`: dense positions,
  optional cell, typed occupancies and B factors, and `RealizationProperties`,
  addressed by `TopologyAtomIndex`. `Model` is a topology plus one conformation;
  `EnsembleMember` adds a weight and `TrajectoryFrame` adds velocities, forces,
  time, and step. Conformation state is edited through the `ConformationMut`
  guard from `conformation_mut()` on models, payloads, and collection items.
  Kernels accept any `AsModelView` source (models, collection items, frame
  buffers).
- **Breaking:** typed, scoped properties. `Properties` is replaced by
  `MoleculeProperties`, `TopologyProperties`, `RealizationProperties`, and
  collection `OwnerProperties`, built from `PropertyTable<R>` columns whose row
  type names the domain (`AtomId`, `TopologyAtomIndex`, `ChainId`, ...). Writes go
  through `properties_mut()` guards with whole-column, single-cell, and
  transactional batch updates. Keys are no longer reserved: occupancy and B
  factors are typed conformation fields, and a generic `occupancy` property is
  independent of them. A draft editor rejects values on deleted slots with
  `PropertyError::RemovedRow`. Detached payloads have atom rows only and gain
  bond rows when bound to a collection.
- **Breaking:** superposition and RMSD move from `kekule-traj` to every
  collection in `kekule::alignment`. `Trajectory::superpose_to_frame`,
  `rmsd_to_frame`, and `aligned_rmsd_to_frame` become `superpose`, `rmsd`, and
  `aligned_rmsd` (each still with `_with_options`), which take a `Reference`
  (an item index or any borrowed view) and `FitAtoms` (a selection or an
  `AtomCorrespondence`). Superposition stays in place and transactional and
  returns a `SuperpositionReport`. One `AlignmentOptions` (`Weighting`,
  `PeriodicPolicy`) serves fitting and RMSD. Collection-wide failures are
  reported once instead of per item.
- **Breaking:** fitting and RMSD use stored Cartesian coordinates by default,
  including for periodic frames, which were previously rejected.
  `PeriodicPolicy::RejectPeriodic` restores rejection. Molecular
  reconstruction, imaging, and temporal unwrapping are separate preprocessing
  operations in `kekule_traj::periodic`.
- **Breaking:** topology reads return views. `Topology::atom`, `bond`,
  `molecule`, `chain`, `residue`, and `atom_site` return `Option` views
  (`AtomView`, `BondView`, ...) with neighbors, hydrogens, aromaticity,
  hierarchy, and static properties; `Model::atom` adds the atom's position,
  occupancy, B factor, and realization properties. Selection predicates take one
  view. Topology-level hydrogen counters and lookup forwarders on `Model` are
  removed. `Molecule` and `MoleculeEditor` share their read API through `Deref`
  to `Graph`.
- **Breaking:** one writer pair per format: `write(source, options)` and
  `write_to(writer, source, options)` for SMILES (`SmilesWriteOptions::ordinary`,
  `isomeric`, `canonical`), Molfile (`MolfileSource`), SDF (records from models,
  collection items, or interpreted records), and mmCIF (`MmcifBlockSource` with
  optional classifications or reports; multiple blocks are suffixed `_1`, `_2`,
  ...). Version- and source-specific writer functions are removed.
- **Breaking:** constructors that take chemistry take ownership:
  `add_molecule_definition`, `add_molecule`, `Topology::from_molecule`,
  `Topology::from_molecules`, and `Model::from_molecule` take `Molecule` values
  instead of references. Substructure search uses `find_match`, `find_matches`,
  `visit_matches`, and `find_topology_matches` (with `_with_options`) in place
  of `find_substructure_match` and `find_substructure_matches`; a match limit is
  a resource error, never a truncation.
- **Breaking:** editor publication no longer rewrites oxohalogens silently.
  Call `MoleculeEditor::normalize_oxohalogens` first; `finish` rejects
  unnormalized ones with `UnnormalizedOxohalogen`. Format interpretation still
  produces normalized molecules.
- **Breaking:** perception keeps a topology's layout identity. `Topology::perceived`
  and model, ensemble, and trajectory `perceive` share the published layout
  instead of copying it. Selections, frame buffers, readers and writers,
  alignment, measurements, geometry edits, reductions, periodic tools, subsets,
  and potentials accept any snapshot sharing their layout, checked with the new
  `Topology::shares_layout`, so perception no longer detaches them. Independently
  published equal topologies stay incompatible, and prepared substructure
  targets still bind their exact snapshot. Selection equality uses layout
  identity. `Topology` hierarchy and property accessors are no longer `const fn`.
- **Breaking:** `Topology` stores its dense atom order instead of deriving it
  from instance order, and instances need not be contiguous. Format
  interpretation keeps source atom-row order (mmCIF `_atom_site` rows,
  Molfile/SDF atom blocks, SMILES atom order). `TopologyBuilder::set_atom_order`
  and `ModelBuilder::set_atom_order` accept explicit permutations. Editors,
  subsets, and instance filters keep surviving atoms in source order and append
  new atoms. Qualified-ID and dense-index lookups are constant time, and
  `TopologyBuilder`/`ModelBuilder` `atom_ids` and `bond_ids` return slices.
- **Breaking:** mmCIF writers emit `_atom_site` rows in dense atom order instead
  of hierarchy order, so written structures stay aligned with trajectories
  written in the same order.
- **Breaking:** published molecules have dense IDs. `MoleculeEditor::finish`
  renumbers atoms, bonds, stereo elements, and stereo groups after deletions;
  `finish_with_correspondence` returns the draft-to-published
  `MoleculeCorrespondence`, and `RemoveHydrogensReport::correspondence` maps
  input IDs to the result. Remove `Molecule::stereo_group_slots`,
  `stereo_group_slot_count`, and `MoleculeEditor::append_stereo_group_tombstone`;
  rename `RingMembership` slot-flag accessors to `from_flags`, `atom_flags`, and
  `bond_flags`.
- **Breaking:** rebuild `kekule-potentials` around a backend-independent
  `Potential` trait over `ModelView`, with validated `Energy` decompositions and
  `Evaluation` gradients. Potentials evaluate through `&self` and are `Send + Sync`.
- **Breaking:** move potential evaluation and minimization out of `kekule`; the
  `kekule::modeling` module, `HarmonicBondPotential`, and steepest-descent
  `minimize` are removed.
- **Breaking:** remove the DREIDING potential and its `dreid-forge`/`dreid-kernel`
  dependencies, which also removes the unmaintained `paste` advisory.
- Default perception has no molecule size limit. `Molecule::perceive`,
  `perceive_ring_set`, and `perceive_aromaticity` scale their ring and
  aromaticity work bounds with the molecule (`RingPerceptionOptions::for_graph`,
  `AromaticityOptions::for_graph`); explicitly supplied options stay absolute.
  Smallest-ring searches traverse only ring bonds with workspace proportional to
  what they visit, so ring perception no longer costs rings times molecule size:
  a 70,000-atom polymer with 10,000 rings perceives in well under a second. Ring
  sets are unchanged.
- Borrow validated stored frames without rescanning dense properties on every
  access.

### Removed

- The unpublished `kekule-bench` benchmark layer under `benchmarks/`: stored
  goldens, contract hashes, dashboard, run history, reference adapters and the
  OpenFF/OpenMM numerical validation. Inputs used by crate tests moved to
  `crates/kekule/tests/fixtures/corpus`, and the exporters and provenance of
  shipped OpenFF data moved to `tools/openff`. It is replaced by a scientific
  benchmark on two curated, hash-locked datasets (small molecules and wwPDB
  entries) that compares chemistry-level observations with RDKit, gemmi,
  Biotite and mkdssp nightly and triages every difference against a
  checked-in list of known differences.

### Fixed

- `remove_hydrogens` preserves counts that valence inference cannot reproduce,
  such as `[H]S([H])([H])[H]` and `PH5`, by fixing them instead of failing with
  a count-preservation error. Aromatic `[nH]` and stereo parents collapse to
  fixed counts.
- Canonical SMILES of a perceived molecule with explicit hydrogen atoms matches
  its hydrogen-suppressed form. Collapsing those atoms used to discard the
  perceived hydrogen counts, so an aromatic NH such as pteridine-2,4-dione's
  failed with a request to perceive the molecule, and other parents were ranked
  as if they carried no hydrogens.
- Trajectories read with an interpreted structure topology assign coordinates
  to the right atoms when the source interleaves molecules, for example a
  covalently linked ligand listed after water. Dense order used to follow
  molecule instances, so such files silently swapped coordinates.
- Fix compressed XTC decoding when a frame reuses a preceding nonzero coordinate
  run length. Valid trajectories from external GROMACS tooling no longer fail
  mixed-radix bounds checks; existing corruption checks remain intact.
- Retain underlying frame, property, position, unit, and model errors through
  `std::error::Error::source`; model failures are no longer flattened into topology
  mismatch strings.
- `Molecule::remove_hydrogens` keeps a double-bond reference hydrogen as a graph
  atom, reported as `UnsupportedStereoRole`, when its endpoint has another
  hydrogen, as on a terminal `=CH2`. Collapsing it left an implicit reference
  that named neither hydrogen: CIP assignment then failed with
  `UnresolvedPriority` instead of skipping the bond as nonstereogenic, and
  `add_hydrogens` rejected the molecule. This affected 3D structures such as
  acrylamide atropisomers read with explicit hydrogens.

## [0.2.1] - 2026-09-01

This compatible workspace release adds canonical molecule and residue
classification and uses it for ordinary mmCIF entity planning.

### Added

- Add topology-owned `MoleculeClass` and `ResidueClass` values with automatic,
  conservative inference during topology publication.
- Add definition-, instance-, residue-, builder-override-, and typed-selection
  APIs for canonical classification.
- Preserve classification through definition reuse and append-only topology
  transformations while re-inferring it for structural subsets.

### Changed

- Derive ordinary mmCIF polymer, water, and non-polymer entity kinds from
  canonical topology classification; explicit expert classifications and
  source interpretation reports remain authoritative overrides.
- Keep carbohydrate projection conservative: a single carbohydrate residue is
  written as a non-polymer, while multi-residue carbohydrates require explicit
  or source-preserved mmCIF entity semantics.
- Simplify the combined SDF and mmCIF README workflow so generic models no
  longer need a manually assembled entity-classification sidecar.

## [0.2.0] - 2026-08-30

This release establishes the canonical object model described in
`ARCHITECTURE.md`. It contains breaking API changes throughout the workspace.

Migration notes:

- Use format namespaces such as `kekule::smiles`, `kekule::molfile`,
  `kekule::sdf`, and `kekule::mmcif` for parsing, interpretation, and writing.
- Use `to_molecules()` for source scopes that can contain disconnected
  components; no conversion silently chooses a main component.
- Build systems with `Topology::from_molecule`,
  `Topology::from_molecules`, or `TopologyBuilder`, then combine a shared
  topology with `Positions` through `Model::new`.
- Access hierarchy through `Topology` or topology-bound molecule/model views.
- Store extensible annotations at the narrowest valid owner scope through the
  unified property APIs.

### Added

- Canonical SMILES, Molfile, SDF, and mmCIF writing APIs, including streaming
  writers and explicit format-loss/error reporting.
- Public molecule build/edit transactions that enforce graph publication
  invariants.
- Topology construction, hierarchy navigation, selection, slicing, and
  operation-specific source-to-target correspondence.
- Configurable rotatable-bond detection.
- Richer trajectory streaming, indexing, slicing, RMSD, superposition, and
  DCD, TRR, XTC, and XYZ codec workflows in `kekule-traj`.
- Shared structural-view integration for `kekule-potentials`.

### Changed

- **Breaking:** Make every published `Molecule` one non-empty connected chemical graph.
  Disconnected salts, complexes, and systems are represented by multiple
  molecule instances in a `Topology`.
- **Breaking:** Move chain, residue, and atom-site hierarchy ownership to `Topology`, with
  topology-qualified atom and bond identities and deterministic dense ordering.
- **Breaking:** Replace parallel annotation containers with the unified `Properties`,
  `PropertyTable`, `PropertyColumn`, `PropertyKey`, and `PropertyValue` APIs.
- **Breaking:** Separate format parsing from canonical chemical interpretation. SMILES,
  Molfile, SDF, and mmCIF now expose format-specific documents and
  interpretation/projection APIs.
- **Breaking:** Replace subsystem-specific model units with one library-wide canonical unit
  system based on nanometers, daltons, picoseconds, kilojoules per mole,
  elementary charge, kelvin, and radians.
- **Breaking:** Refactor geometry-bearing objects around shared immutable `Topology` values,
  topology-free dense storage, and explicit `Model`, `Ensemble`, and
  `Trajectory` realization views.

- Aromatic source notation is localized before molecule publication;
  aromaticity remains derived perception state.
- Source stereochemistry is normalized into canonical graph stereo, and CIP,
  valence, ring, and aromaticity perception updates are transactional.
- Hydrogen declarations, mmCIF connectivity and hierarchy reconstruction, and
  Molfile/SDF component handling are stricter and more explicit.
- Crate documentation, examples, package metadata, and public API regression
  coverage now describe the canonical workflows.

## [0.1.0] - 2026-08-05

### Added

- Initial release of `kekule`, `kekule-traj`, and `kekule-potentials`.

[Unreleased]: https://github.com/choutkaj/kekule/compare/v0.4.0...HEAD
[0.4.0]: https://github.com/choutkaj/kekule/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/choutkaj/kekule/compare/v0.2.1...v0.3.0
[0.2.1]: https://github.com/choutkaj/kekule/compare/v0.2.0...v0.2.1
[0.2.0]: https://github.com/choutkaj/kekule/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/choutkaj/kekule/releases/tag/v0.1.0
