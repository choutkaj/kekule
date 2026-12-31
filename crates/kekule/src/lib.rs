//! Pure-Rust foundations for molecular graphs, chemical perception, structure
//! I/O, structural bioinformatics, and molecular modelling.
//!
//! # Object model
//!
//! Kekule keeps represented chemistry and geometry separate:
//!
//! - [`topology::Topology`] is the represented chemistry of a system: atoms,
//!   bonds, represented stereo, an optional residue and chain hierarchy,
//!   topology properties, and installed [`perception::Perception`]. A SMILES
//!   string, a salt, and a solvated protein are each one topology. Atoms and
//!   bonds are addressed by dense index.
//! - [`topology::Molecule`] is a borrowed view of one connected component of
//!   a topology. Molecules are derived, never stored:
//!   [`topology::Topology::molecules`] computes them, and
//!   [`topology::Topology::unique_molecules`] groups equal ones so that work
//!   is done once per unique molecule.
//! - [`structure::Structure`] is a topology plus one geometry of it: positions,
//!   an optional periodic cell, and geometry properties.
//! - [`structure::StructureSet`] stores [`structure::Geometry`]s of one shared
//!   topology, each with positions and optional cell, velocities, forces,
//!   time, and step, and its own properties, such as the energy of an
//!   optimization step or the coordinate of a scan point. Trajectory codecs,
//!   streaming, and indexed trajectories live in the `kekule-traj` crate.
//! - A [`clustering::Clustering`] groups the geometries of a set into
//!   clusters, a value beside the set, indexed by geometry.
//!
//! Geometry and numeric arrays address atoms by the same dense topology
//! index.
//!
//! # Modules
//!
//! | Domain | Modules |
//! | --- | --- |
//! | Foundations | [`units`], [`math`], [`properties`], [`diagnostics`] |
//! | Chemistry | [`molecule`], [`stereo`] ([`cip`](stereo::cip), [`coordinates`](stereo::coordinates), [`cleanup`](stereo::cleanup)), [`perception`] ([`valence`](perception::valence), [`rings`](perception::rings), [`aromaticity`](perception::aromaticity), [`conjugation`](perception::conjugation), [`resonance`](perception::resonance), [`hybridization`](perception::hybridization)), [`hydrogens`], [`descriptors`], [`sequence`] |
//! | Queries | [`query`], [`smarts`], [`substructure`], [`select`] |
//! | Standard forms | [`tautomers`], [`standardization`] |
//! | Systems and structures | [`topology`] ([`polymer`](topology::polymer)), [`structure`] ([`measure`](structure::measure), [`validation`](structure::validation)), [`build`] ([`placement`](build::placement)), [`charges`], [`bond_orders`], [`crystal`], [`assembly`], [`provenance`] |
//! | Analysis | [`alignment`], [`clustering`], [`dssp`], [`interactions`] |
//! | Formats | [`formats`], [`smiles`], [`molfile`], [`sdf`], [`mmcif`], [`pdb`], [`xyz`], [`components`], [`native`] |
//!
//! Names in parentheses are submodules of the module before them:
//! `stereo` (`cip`) is `kekule::stereo::cip`.
//!
//! [`prelude`] re-exports the most used items.
//!
//! Before 1.0, any minor release may break the API; the CHANGELOG marks each
//! such change **Breaking:**.
//!
//! # Typical workflow
//!
//! Format APIs deliberately separate parsing from chemical interpretation.
//! Interpretation publishes represented chemistry but does not run perception
//! implicitly. Geometry is supplied only when constructing a structure.
//!
//! ```
//! use kekule::{
//!     math::Point3,
//!     smiles,
//!     structure::{Positions, Structure},
//! };
//!
//! let ethanol = smiles::read("CCO", &Default::default())?.topology;
//!
//! let positions = Positions::from_angstrom(vec![
//!         Point3::new(0.0, 0.0, 0.0),
//!         Point3::new(1.5, 0.0, 0.0),
//!         Point3::new(2.8, 0.0, 0.0),
//!     ])?;
//! let structure = Structure::new(ethanol, positions)?;
//!
//! assert_eq!(structure.topology().molecule_count(), 1);
//! assert_eq!(structure.topology().atom_count(), 3);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Explicit operations
//!
//! Kekule avoids hidden chemistry changes. Parsing, interpretation,
//! perception, hydrogen transforms, coordinate stereo materialization, and
//! force-field preparation are separate operations. Structural mutation uses
//! transactional editors so published values retain their invariants.
//!
//! [`topology::TopologyEditor`] is the one way to build or change a
//! topology. `TopologyEditor::new()` starts an empty one and
//! [`topology::Topology::edit`] starts one from a topology; `finish()`
//! validates the draft and publishes a new topology with the
//! [`topology::EditMap`] from old indices to new ones. A structure is edited
//! by editing its topology and remapping its geometry through that map.
//!
//! Coordinate-dependent algorithms consume [`structure::StructureView`]. A
//! structure, a geometry of a structure set, or a streamed trajectory frame can
//! therefore share kernels without copying coordinates. APIs that address atoms
//! by index accept any topology snapshot sharing their layout
//! ([`topology::Topology::shares_layout`]), so perception never detaches
//! selections, buffers, or prepared potentials.
//!
//! # Features
//!
//! `parallel` (off by default) runs independent work, such as the unique
//! molecules of a perception, clustering fits, DSSP, symmetry mates and
//! selection distances, on [rayon](https://docs.rs/rayon)'s current thread
//! pool. Every result equals the single-threaded one, bit for bit, for every
//! thread count; a host picks the threads by running the call inside its own
//! `rayon::ThreadPool`.
//!
//! An operation a user waits for (enumerating tautomers or resonance forms,
//! reading a large file) takes a [`diagnostics::Cancellation`] and a
//! [`diagnostics::ProgressCallback`] in its options; nothing else does.
#![forbid(unsafe_code)]
#![warn(rustdoc::broken_intra_doc_links)]

// The library lives in kekule-core, kekule-chem, kekule-io, kekule-analysis
// and kekule-native; this crate gives each of their modules the path it has
// always had here. A module that several crates share re-exports each name
// from the crate that defines it.

pub use kekule_analysis::alignment;
#[doc(hidden)]
pub use kekule_core::fixed_u32_id;

pub mod assembly {
    //! Biological assemblies and the structures they make.
    //!
    //! An assembly is copies of chains, each placed by an operation: one stated
    //! operator, or the product of several (`(1-60)(61-88)`), such as a virus
    //! capsid from 60 point-symmetry operators or a dimer from a crystal's
    //! two-fold axis. Operations apply to the coordinates as they were read.
    //! mmCIF `_pdbx_struct_assembly` and PDB `REMARK 350` state assemblies;
    //! [`StructureProvenance::assemblies`](crate::provenance::StructureProvenance::assemblies)
    //! lists those of a structure read from them, and [`assemble`] builds one.

    pub use kekule_analysis::assembly::{
        assemble, AssemblyBond, AssemblyCopy, AssemblyCorrespondence, AssemblyCut, AssemblyReport,
        AssemblyStereoLoss, AssemblyStructure,
    };
    pub use kekule_io::assembly::{Assembly, AssemblyGenerator, AssemblyOperation};
}
pub use kekule_analysis::build;
pub use kekule_analysis::clustering;
pub use kekule_chem::bond_orders;
pub use kekule_chem::charges;
pub use kekule_chem::descriptors;
pub use kekule_core::crystal;
pub use kekule_io::components;

pub mod diagnostics {
    //! Shared diagnostics of format parsing, interpretation and writing, and the
    //! payloads errors of several areas share.
    //!
    //! Every format reports failures as one [`FormatError`]: its [`FormatStage`],
    //! a [`DiagnosticKind`] that callers match on, and a [`SourceLocation`] in
    //! the original input. Readers share [`UnsupportedContent`] for valid content
    //! Kekule does not support, and report what they left out, guessed or decided
    //! as [`Issue`]s of a [`Severity`]. Writers share [`UnrepresentablePolicy`]
    //! for state a format cannot represent, check geometry state with
    //! [`StatePolicies`] and the format's [`Carries`], and return a
    //! [`WriteReport`] of what they left out.
    //!
    //! Shared payloads each have one message: an [`IndexOutOfRange`], a
    //! [`LengthMismatch`] or a [`CapacityExceeded`] of a [`Countable`] item, a
    //! [`TopologyMismatch`], an [`UnknownHydrogenCount`], an [`UnknownName`], and
    //! a [`LimitExceeded`] naming the counted [`Resource`].
    //!
    //! An operation a user waits for (enumerating tautomers or resonance forms,
    //! reading a large file, minimizing, indexing a trajectory) takes a
    //! [`Cancellation`] and a [`ProgressCallback`] in its options. It stops when
    //! the cancellation's check turns true, fails with its error for
    //! [`Cancelled`] (in a [`FormatError`], of kind [`DiagnosticKind::Cancelled`]),
    //! returns no partial result and leaves its receiver unchanged; it reports
    //! its [`Progress`] to the callback as it works.
    //!
    //! # Example
    //!
    //! ```
    //! use kekule::diagnostics::{DiagnosticKind, Format, FormatStage};
    //!
    //! let error = kekule::smiles::read("C1CC", &Default::default()).unwrap_err();
    //! assert_eq!(error.format(), Format::Smiles);
    //! assert_eq!(error.stage(), FormatStage::Parse);
    //! assert_eq!(error.kind(), DiagnosticKind::Syntax);
    //! ```

    pub use kekule_analysis::diagnostics::{AnalysisError, AnalysisErrorKind};
    pub use kekule_chem::diagnostics::{ChemistryError, ChemistryErrorKind};
    #[doc(hidden)]
    pub use kekule_core::diagnostics::{
        bond_order_name, error_type, frame_fields, normalize_line_endings, property_fields,
        read_bounded, read_line, structure_omission, unrepresentable_state, Count, ErrorData,
        Omissions, Signed, WriteErrors,
    };
    pub use kekule_core::diagnostics::{
        AtomField, Cancellation, Cancelled, CapacityExceeded, Carries, CellReason, Countable,
        DiagnosticKind, EditError, EditErrorKind, Format, FormatError, FormatErrorDetail,
        FormatStage, GeometryError, GeometryErrorKind, GeometryField, IndexOutOfRange, Issue,
        LengthMismatch, LimitExceeded, Progress, ProgressCallback, Resource, Severity,
        SourceLocation, StatePolicies, TopologyMismatch, UnknownHydrogenCount, UnknownName,
        UnrepresentablePolicy, UnsupportedContent, WriteOmission, WriteReport,
    };
}
pub use kekule_analysis::dssp;

pub mod formats {
    //! What structure readers share: which format a file holds, and the options
    //! and reports of the readers that interpret macromolecular sources.
    //!
    //! # Format detection
    //!
    //! [`detect_structure_format`] names the [`StructureFormat`] of a file or
    //! of pasted text from its name and its first bytes, so a host picks the
    //! format module that reads it. The `kekule-traj` crate tells trajectory
    //! files apart.
    //!
    //! ```
    //! use kekule::formats::{detect_structure_format, StructureFormat};
    //!
    //! let text = "HEADER    HYDROLASE\nATOM      1  N   GLY A   1      0.000   0.000   0.000  1.00  0.00           N\n";
    //! assert_eq!(detect_structure_format("", text.as_bytes()), Some(StructureFormat::Pdb));
    //! assert_eq!(StructureFormat::Pdb.name(), "PDB");
    //! ```
    //!
    //! # Interpretation options and reports
    //!
    //! The [`mmcif`](crate::mmcif) and [`pdb`](crate::pdb) readers interpret atom
    //! sites, alternate locations, coordinate models, and connectivity through
    //! one pipeline, so they take the same options and return the same reports:
    //!
    //! - [`StructureInterpretOptions`] and [`StructureSetInterpretOptions`] select
    //!   a coordinate model ([`ModelSelection`]) or a set of them, and say how
    //!   alternate locations ([`AltLocPolicy`], [`AltLocSelection`], which names
    //!   residues by their [`SourceResidueId`]), connectivity
    //!   ([`ConnectivityOptions`]), unknown elements ([`UnknownElementPolicy`]),
    //!   and missing entity records ([`EntityMetadataPolicy`]) are read.
    //! - [`StructureInterpretation`] and [`StructureSetInterpretation`] hold what
    //!   was read and a [`StructureInterpretationReport`]: the alternate location
    //!   chosen for each residue ([`AltLocDecision`]) and where each bond came
    //!   from ([`BondProvenance`], [`BondEvidence`]).
    //!
    //! What the source states beyond the structure, such as its crystal and
    //! assemblies, is its [`provenance`](crate::provenance).

    pub use kekule_io::formats::{
        AltLocDecision, AltLocPolicy, AltLocPreference, AltLocResidue, AltLocSelection,
        AltLocSelectionReason, BondEvidence, BondProvenance, ConflictingSelector,
        ConnectivityOptions, CoordinationReading, EntityMetadataPolicy, ModelSelection,
        SourceResidueId, SourceResiduePosition, StructureInterpretOptions, StructureInterpretation,
        StructureInterpretationReport, StructureSetInterpretOptions, StructureSetInterpretation,
        UnknownElementPolicy,
    };
    pub use kekule_native::formats::{detect_structure_format, StructureFormat};
}

pub mod hydrogens {
    //! Converting implicit hydrogens to explicit atoms and back.
    //!
    //! Explicit hydrogens are atoms; an atom's implicit hydrogens are a fixed
    //! count or inferred by valence perception. Adding needs current inference
    //! for inferred counts, unless [`AddHydrogensScope::FixedOnly`] is chosen.
    //! Removing keeps a parent's count inferred only when inference reproduces
    //! it, and fixes it otherwise. Neither changes protonation. Both read
    //! inferred counts from a perception of the topology before the edit, which
    //! the edit leaves stale.
    //!
    //! ```
    //! use kekule::hydrogens::{add_hydrogens, remove_hydrogens};
    //! use kekule::{perception::Perception, smiles};
    //!
    //! let mut ethanol = smiles::read("CCO", &Default::default())?.topology;
    //! let perception = Perception::of(&ethanol)?;
    //! let added = add_hydrogens(&mut ethanol, &perception, Default::default())?;
    //! assert_eq!(added.added.len(), 6);
    //! assert_eq!(ethanol.atom_count(), 9);
    //!
    //! let perception = Perception::of(&ethanol)?;
    //! let removed = remove_hydrogens(&mut ethanol, &perception)?;
    //! assert_eq!(removed.removed.len(), 6);
    //! assert_eq!(ethanol.atom_count(), 3);
    //! # Ok::<(), Box<dyn std::error::Error>>(())
    //! ```

    pub use kekule_chem::hydrogens::{
        add_hydrogens, remove_hydrogens, AddHydrogensOptions, AddHydrogensReport,
        AddHydrogensScope, AddedHydrogen,
    };
    pub use kekule_core::hydrogens::{
        removable_hydrogen, stereo_hydrogen_is_collapsible, stereo_hydrogen_parents,
        AddedHydrogenOrigin, HydrogenCountAdjustment, RemoveHydrogensReport, RemovedHydrogen,
        RetainedHydrogen, RetainedHydrogenReason,
    };
}
pub use kekule_analysis::interactions;
pub use kekule_analysis::select;
#[doc(hidden)]
pub use kekule_chem::normalization;
pub use kekule_chem::perception;
pub use kekule_chem::query;
pub use kekule_core::math;
pub use kekule_core::molecule;
#[doc(hidden)]
pub use kekule_core::par;
pub use kekule_core::properties;
pub use kekule_io::mmcif;
pub use kekule_io::molfile;
pub use kekule_io::pdb;
pub use kekule_io::provenance;
pub use kekule_io::sdf;
pub use kekule_native::native;

pub mod sequence {
    //! One-letter codes of residues and the sequences of polymer chains.
    //!
    //! A residue's code comes from its chemical component, the component its
    //! hierarchy names (`label_comp_id`, else `auth_comp_id`, else its name):
    //!
    //! 1. the code a component library states for it
    //!    ([`SequenceOptions::components`], then the bundled templates), else the
    //!    Chemical Component Dictionary's, which Kekule bundles for every
    //!    component that links into a polypeptide or a polynucleotide;
    //! 2. without one, the codes of the components it derives from
    //!    (`mon_nstd_parent_comp_id`), so a modified residue takes its parent's
    //!    code;
    //! 3. without either, the explicit unknown: `X` for a peptide-linking
    //!    component or an amino acid, `N` for a nucleotide.
    //!
    //! Only monomers of a polymer have codes. A monomer is a residue whose
    //! component links into a polypeptide or a polynucleotide, or an amino-acid or
    //! nucleotide residue, that is part of a polymer:
    //!
    //! - its molecule holds another such residue, as when a peptide or
    //!   phosphodiester bond links it to its neighbour;
    //! - or the file numbers it in a polymer sequence (`label_seq_id`), as mmCIF
    //!   does for a residue that chain breaks leave alone and for a one-residue
    //!   polymer;
    //! - or its atoms have no bonds at all, as in a Cα or phosphorus trace.
    //!
    //! Other residues have no code: water, ions, ligands, and free monomers such
    //! as a lone `GDP` or an amino acid bound as a ligand, although the dictionary
    //! states codes for their components. A PDB file numbers no residue in a
    //! sequence, so a residue it leaves unbonded to its neighbours, such as a
    //! terminal residue beyond bonding distance, has no code. Most codes are one
    //! letter; a few components that stand for several monomers, such as the
    //! chromophore of green fluorescent protein (`CRO`, `TYG`), have several.
    //!
    //! A code also names the components a modified monomer derives from, its
    //! parents, such as `MET` for selenomethionine (`MSE`), so that a sequence
    //! view can mark it ([`ResidueCode::parents`], [`ResidueCode::is_modified`]).
    //!
    //! A chain's sequence lists its monomers in chain order and joins their
    //! codes. It is the sequence of the residues the topology holds;
    //! the sequence a file states for a polymer entity, with the residues it does
    //! not observe, comes with the mmCIF interpretation
    //! ([`StructureProvenance::polymer_entities`](crate::provenance::StructureProvenance::polymer_entities)).
    //!
    //! [`align`] lines two chain sequences up monomer by monomer
    //! ([`SequenceAlignment`]), scored by the chains'
    //! [`PolymerKind`](crate::topology::polymer::PolymerKind).
    //!
    //! ```
    //! use kekule::sequence::{self, CodeOrigin, SequenceOptions};
    //!
    //! let options = SequenceOptions::default();
    //! let threonine = sequence::component_code("TPO", &options).expect("phosphothreonine");
    //! assert_eq!(threonine.as_str(), "T");
    //! assert_eq!(threonine.origin(), CodeOrigin::Component);
    //! assert!(threonine.is_modified());
    //! assert_eq!(threonine.parents().collect::<Vec<_>>(), ["THR"]);
    //! assert!(sequence::component_code("HOH", &options).is_none());
    //! ```

    pub use kekule_analysis::sequence::{align, SequenceAlignment, SequenceScoring};
    pub use kekule_io::sequence::{
        chain_sequences, component_code, residue_code, ChainMonomer, ChainSequence, CodeOrigin,
        ResidueCode, SequenceOptions,
    };
}
pub use kekule_chem::smarts;
pub use kekule_chem::smiles;
pub use kekule_chem::standardization;

pub mod stereo {
    //! Represented stereochemistry, its validation, and stereo algorithms.
    //!
    //! The root holds the stereo elements and groups a
    //! [`Topology`](crate::topology::Topology) represents and the issues their
    //! one validator reports. [`cip`] assigns CIP descriptors, [`coordinates`]
    //! infers stereo from coordinates and materializes it, and [`cleanup`]
    //! detects stereogenic candidates and removes ineligible assertions.
    //!
    //! ```
    //! use kekule::smiles;
    //! use kekule::stereo::{cip, StereoDescriptor};
    //!
    //! // L-alanine.
    //! let alanine = smiles::read("C[C@H](N)C(=O)O", &Default::default())?.topology;
    //! assert_eq!(alanine.stereo_elements().count(), 1);
    //!
    //! let mut perception = kekule::perception::Perception::of(&alanine)?;
    //! cip::assign_cip_descriptors(&alanine, &mut perception, Default::default())?;
    //! let (center, _) = alanine.stereo_elements().next().unwrap();
    //! let cip_state = perception.cip().expect("assigned");
    //! assert_eq!(cip_state.cip_descriptor(center), Some(StereoDescriptor::S));
    //! # Ok::<(), Box<dyn std::error::Error>>(())
    //! ```
    pub use kekule_chem::stereo::cip;
    pub use kekule_chem::stereo::cleanup;
    pub use kekule_chem::stereo::coordinates;
    pub use kekule_chem::stereo::marks;

    pub use kekule_chem::stereo::StereoSearchOptions;
    pub use kekule_core::stereo::{
        has_allene_stereo, has_axis_stereo, has_double_bond_stereo, has_tetrahedral_stereo,
        AlleneStereo, AxisOrientation, AxisStereo, CumulatedChain, CumulatedChainCenter,
        DoubleBondOrientation, DoubleBondStereo, StereoCarrier, StereoDescriptor, StereoElement,
        StereoElementId, StereoElementKind, StereoFocus, StereoGroup, StereoGroupId,
        StereoGroupKind, StereoViolation, TetrahedralOrientation, TetrahedralStereo,
    };
}

pub mod structure {
    //! Geometry-bearing structures of coordinate-free topologies.
    //!
    //! - Dense per-atom arrays: [`Positions`] (nm),
    //!   [`Velocities`] (nm/ps) and [`Forces`] (kJ/(mol·nm)). They carry no atom
    //!   identity and are validated against a topology by their owner.
    //! - [`Geometry`]: the one owned coordinate payload, one arrangement of a
    //!   topology's atoms: positions, an optional periodic cell, optional
    //!   occupancies, B-factors, velocities, and forces, and geometry properties,
    //!   shared and copied on write. Owners that keep a geometry at its
    //!   topology's atom count lend a [`GeometryMut`] to edit it.
    //! - [`Structure`]: one shared, immutable [`Topology`](crate::topology::Topology)
    //!   plus one geometry of it, read through `Deref` and edited through
    //!   [`Structure::geometry_mut`].
    //! - Editing: a structure is edited by editing its topology
    //!   ([`TopologyEditor`](crate::topology::TopologyEditor)) and carrying its
    //!   geometry through the [`EditMap`](crate::topology::EditMap) of the edit
    //!   ([`Geometry::remap`], [`Structure::edited`]); [`Structure::subset`]
    //!   keeps the atoms of a selection. [`crate::build`] places the atoms an
    //!   edit adds.
    //! - [`StructureSet`]: many geometries of one shared topology in a stable
    //!   order, with set properties; its operations fail with an
    //!   [`EditError`](crate::diagnostics::EditError). A trajectory, a scan, and
    //!   the conformers of a search are structure sets. Times, steps, and per-geometry scalars are
    //!   each geometry's own, and [`StructureSet::column`] reads one scalar
    //!   across the set. A [`GeometryBuilder`] validates a
    //!   decoded frame and refills a geometry in place. Trajectory codecs,
    //!   streaming, and out-of-core access live in the `kekule-traj` crate.
    //! - Weighted reductions: a set's RMSF
    //!   ([`crate::alignment::RmsfAccumulator`]), contact occupancy
    //!   ([`crate::interactions::ContactOccupancyAccumulator`]), and clustering
    //!   ([`crate::clustering`]) take one optional natural-log weight per
    //!   geometry; accumulators, and weights that do not fit the set, fail with
    //!   a [`GeometryError`](crate::diagnostics::GeometryError).
    //! - Borrowed access: [`StructureView`] is the common input of
    //!   coordinate-dependent kernels. Structures, the geometries of a set, and
    //!   trajectory frames all borrow as one without copying
    //!   ([`AsStructureView`]).
    //! - [`measure`]: checked distances, angles, dihedrals, bond dihedrals,
    //!   distance-based selections, and neighbor searches within a cutoff.
    //! - [`validation`]: valences, charges, bond lengths, clashes, and angles a
    //!   structure's atoms hold against what the builder would make.
    //! - [`periodic`]: molecules made whole, imaged around anchors, or imaged
    //!   onto a reference, on a set, a structure, or one geometry at a time.
    //! - Geometry edits: [`DistanceEdit`], [`AngleEdit`] and [`DihedralEdit`] (see
    //!   below), rigid motions with [`GeometryMut::apply_rigid_transform`] and
    //!   [`Structure::transform_atoms`].
    //!
    //! Owners address atoms by [`AtomIndex`](crate::topology::AtomIndex) and
    //! check every array's length. An
    //! [`EditError`](crate::diagnostics::EditError) reports invalid geometry
    //! state and failed set operations, and a
    //! [`GeometryError`](crate::diagnostics::GeometryError) failed measurements
    //! and geometry edits.
    //!
    //! ```
    //! use kekule::{math::Point3, smiles};
    //! use kekule::structure::{Structure, Positions};
    //!
    //! let positions = Positions::from_nm([Point3::origin(), Point3::new(0.125, 0.0, 0.0)])?;
    //! let structure = Structure::new(smiles::read("CO", &Default::default())?.topology, positions)?;
    //! assert_eq!(structure.atom_count(), 2);
    //! let oxygen = structure.topology().atom_ids().nth(1).unwrap();
    //! let position = structure.position(oxygen).unwrap();
    //! assert_eq!(position, Point3::new(0.125, 0.0, 0.0));
    //! # Ok::<(), Box<dyn std::error::Error>>(())
    //! ```
    //!
    //! # Geometry editing and scans
    //!
    //! [`Structure::set_distance`], [`Structure::set_angle`], and [`Structure::set_dihedral`]
    //! move connected fragments. Prepare a [`DihedralEdit`] (or [`DistanceEdit`] /
    //! [`AngleEdit`]) once for repeated absolute targets on the same topology:
    //! ```
    //! use kekule::{smiles, math::Point3, structure::{Structure, Positions, DihedralEdit},
    //!     units::{Angle, Length}};
    //! let topology = smiles::read("CCCC", &Default::default())?.topology;
    //! let positions = Positions::from_angstrom([
    //!     Point3::new(0.0, 1.0, 0.0), Point3::origin(),
    //!     Point3::new(1.5, 0.0, 0.0), Point3::new(1.5, 1.0, 1.0),
    //! ])?;
    //! let mut structure = Structure::new(topology, positions)?;
    //! let [a, b, c, d] = structure.topology().atom_ids().collect::<Vec<_>>().try_into().unwrap();
    //! structure.set_distance(b, c, Length::from_angstrom(1.6))?;
    //! let edit = DihedralEdit::new(structure.shared_topology(), [a, b, c, d])?;
    //! for degrees in [-180.0, -60.0, 60.0, 180.0] {
    //!     let mut scanned = structure.clone();
    //!     edit.apply(&mut scanned, Angle::from_degrees(degrees))?;
    //!     // Evaluate or collect scanned; structure remains the scan baseline.
    //! }
    //! # Ok::<(), Box<dyn std::error::Error>>(())
    //! ```
    //!
    //! Explicit selections can intentionally deform rings or boundary bonds:
    //! ```
    //! use kekule::{structure::{AngleEdit, Structure}, topology::AtomSelection,
    //!     units::Angle};
    //! # fn example(structure: &mut Structure) -> Result<(), Box<dyn std::error::Error>> {
    //! let atoms = structure.topology().atom_ids().collect::<Vec<_>>();
    //! let [a, b, c] = atoms[..3].try_into().unwrap();
    //! let topology = structure.shared_topology();
    //! let moving = AtomSelection::from_atoms(topology.clone(), [c])?;
    //! let edit = AngleEdit::with_moving_atoms(topology.clone(), [a, b, c], &moving)?;
    //! edit.apply(structure, Angle::from_degrees(120.0))?;
    //! // Only C moves; bonds to other unselected neighbors can deform.
    //! # Ok(())
    //! # }
    //! ```
    //!
    //! Geometry edits are atomic, use stored Cartesian coordinates, and preserve
    //! topology, properties, and cell. Apply periodic preprocessing explicitly:
    //! [`periodic`] rejoins molecules split across the periodic boundary, in a set,
    //! a structure, or one geometry.
    //! [`Structure::translate`], [`Structure::rotate`], and [`Structure::transform_atoms`] also
    //! support rigid selection manipulation and keep the cell;
    //! [`GeometryMut::apply_rigid_transform`] moves the whole structure, its cell included.
    //! No relaxation is performed.

    pub mod measure {
        //! Checked measurements of stored Cartesian coordinates through
        //! [`StructureView`](super::StructureView).
        //!
        //! Cells are ignored: these operations never wrap, image, unwrap, or align
        //! coordinates. Apply the desired preprocessing before measuring. Angles use
        //! radians and distances are in nm, as typed [`Angle`](crate::units::Angle)
        //! and [`Length`](crate::units::Length) scalars. No structural ownership is
        //! materialized.
        //!
        //! [`distance`], [`angle`], and [`dihedral`] take a [`ConnectivityCheck`]:
        //! [`ConnectivityCheck::Unrestricted`] accepts arbitrary atoms, including atoms
        //! in different molecule instances, and
        //! [`ConnectivityCheck::ConsecutiveBonds`] requires direct bonds between
        //! consecutive atoms. Connectivity comes from the topology,
        //! never from coordinate proximity; geometric validity is checked separately.
        //! [`bond_dihedral`] selects a deterministic quartet for one bond; prepare a
        //! [`BondDihedral`] once to reuse its topology-bound references across frames.
        //! [`within`] selects atoms near others, and a [`NeighborSearch`] bins atoms
        //! once for many searches within a cutoff: the atoms near a point, or every
        //! close pair.
        //!
        //! ```
        //! use kekule::{math::Point3, smiles};
        //! use kekule::structure::{measure::{self, ConnectivityCheck}, Structure, Positions};
        //!
        //! let positions = Positions::from_nm([Point3::origin(), Point3::new(0.125, 0.0, 0.0)])?;
        //! let structure = Structure::new(smiles::read("CO", &Default::default())?.topology, positions)?;
        //! let [c, o] = <[_; 2]>::try_from(structure.topology().atom_ids().collect::<Vec<_>>()).unwrap();
        //! let length = measure::distance(
        //!     structure.as_structure_view(), c, o, ConnectivityCheck::ConsecutiveBonds,
        //! )?;
        //! assert_eq!(length.as_nm(), 0.125);
        //! # Ok::<(), Box<dyn std::error::Error>>(())
        //! ```
        //!
        //! A whole-residue pocket around one source-identified ligand:
        //! ```
        //! use kekule::{
        //!     molecule::Element,
        //!     structure::{measure, Structure},
        //!     topology::AtomSelection,
        //!     units::Length,
        //! };
        //! # fn pocket(structure: &Structure) -> Result<Structure, Box<dyn std::error::Error>> {
        //! let topology = structure.shared_topology();
        //! let ligand = topology.residue_by_author("A", "215", None)?;
        //! let reference = AtomSelection::for_residues(topology.clone(), [ligand.index()])?;
        //! let hydrogen = AtomSelection::for_elements(
        //!     topology.clone(), [Element::from_symbol("H").unwrap()],
        //! );
        //! let candidates = AtomSelection::all(topology.clone()).difference(&hydrogen)?;
        //! let atoms = measure::within(
        //!     structure.as_structure_view(), &candidates, &reference, Length::from_angstrom(5.0),
        //! )?.expand_to_residues();
        //! let pocket = structure.subset(&atoms)?;
        //! # Ok(pocket)
        //! # }
        //! ```

        pub use kekule_chem::structure::measure::{bond_dihedral, bond_dihedrals, BondDihedral};
        pub use kekule_core::structure::measure::{
            angle, dihedral, distance, within, ConnectivityCheck, NeighborSearch,
        };
    }
    pub use kekule_analysis::structure::validation;
    #[doc(hidden)]
    pub use kekule_core::structure::observation;
    pub use kekule_core::structure::periodic;

    pub use kekule_core::structure::{
        AngleEdit, AsStructureView, DihedralEdit, DistanceEdit, Forces, Geometry, GeometryBuilder,
        GeometryIter, GeometryMut, GeometryProperties, GeometryPropertiesMut, MergeMismatch,
        OwnerPropertiesMut, Positions, Structure, StructureSet, StructureView, Velocities,
    };
}
pub use kekule_chem::substructure;
pub use kekule_chem::tautomers;
pub use kekule_core::topology;
pub use kekule_core::units;
pub use kekule_io::xyz;

pub use kekule_core::DraftError;

pub mod prelude;

// Compile and run the README examples so they cannot drift from the API. The
// README is the workspace root's in the repository and the package root's once
// packaged; `CARGO_PKG_README` names it relative to the manifest in both.
#[cfg(doctest)]
#[doc = include_str!(concat!(env!("CARGO_MANIFEST_DIR"), "/", env!("CARGO_PKG_README")))]
struct ReadmeExamples;
