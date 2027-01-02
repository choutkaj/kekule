//! Pure-Rust foundations for molecular graphs, chemical perception, structure
//! I/O, structural bioinformatics, and molecular modeling.
//!
//! # Object model
//!
//! A system is a topology, which holds its chemistry, and a structure adds
//! coordinates:
//!
//! - [`topology::Topology`] holds atoms, bonds, stereo, an optional hierarchy
//!   of residues and chains, and properties. A SMILES string, a salt, and a
//!   solvated protein are each one topology. Atoms and bonds are addressed by
//!   index, and an array with one value per atom uses the same index. Cloning a
//!   topology is cheap.
//! - [`topology::Molecule`] is a borrowed view of one connected component of
//!   a topology. Molecules are derived, never stored:
//!   [`topology::Topology::molecules`] computes them, and
//!   [`topology::Topology::unique_molecules`] groups equal ones so that work
//!   is done once per unique molecule.
//! - [`structure::Structure`] is a topology plus one geometry of it: positions,
//!   an optional periodic cell, and geometry properties.
//! - [`perception::Perception`] is the chemistry derived from a topology, such
//!   as rings and aromaticity. It is a separate value, valid for that topology
//!   until an edit.
//! - [`structure::StructureSet`] stores [`structure::Geometry`]s of one shared
//!   topology, such as conformers or the frames of a trajectory. Each has
//!   positions, an optional cell, velocities, forces, time and step, and its
//!   own properties. Trajectory codecs, streaming, and indexed trajectories
//!   live in the `kekule-traj` crate.
//! - [`structure::MultiTopologySet`] stores geometries of the same atoms under
//!   several topologies, such as the path of a reaction.
//! - A [`clustering::Clustering`] groups the geometries of a set into
//!   clusters, a value beside the set, indexed by geometry.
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
//! Reading gives what the file states, without perception. Perceive the
//! topology when you need derived chemistry, and add positions to make a
//! structure.
//!
//! ```
//! use kekule::{
//!     math::Point3,
//!     smiles,
//!     structure::{Positions, Structure},
//! };
//!
//! let ethanol = smiles::read("CCO")?;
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
//! Kekule never changes chemistry implicitly. Reading, perception, adding
//! hydrogens, stereo from coordinates, and force-field preparation are separate
//! operations.
//!
//! [`topology::TopologyEditor`] is the one way to build or change a topology.
//! `TopologyEditor::new()` starts an empty one and [`topology::Topology::edit`]
//! starts one from a topology; `finish()` validates the draft and returns a new
//! topology with the [`topology::EditMap`] from old indices to new ones.
//! [`structure::Structure::edited`] carries the positions of a structure
//! through that map. [`topology::Topology::appended`] and
//! [`structure::Structure::appended`] combine two systems in one call.
//!
//! Functions that read coordinates take a [`structure::StructureView`], which a
//! structure, a geometry of a set, and a trajectory frame all convert to
//! without copying. Selections, perceptions and prepared potentials belong to
//! the layout of a topology ([`topology::Topology::shares_layout`]): they fit
//! its clones and copies with other properties, and not an edited topology.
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
    //! Biological assemblies: the copies of chains that make the molecule at work,
    //! such as a dimer or a virus capsid.
    //!
    //! An mmCIF or PDB file states its [`Assembly`] definitions, which
    //! [`StructureProvenance::assemblies`](crate::provenance::StructureProvenance::assemblies)
    //! lists. [`assemble`] builds one from the structure they were read with.
    //!
    //! ```no_run
    //! use kekule::{assembly::assemble, mmcif};
    //!
    //! let read = mmcif::parse(&std::fs::read_to_string("entry.cif")?)?.interpret()?;
    //! for assembly in read.provenance().assemblies() {
    //!     let built = assemble(assembly, read.structure())?;
    //!     println!("{}: {} atoms", assembly.id(), built.structure().atom_count());
    //! }
    //! # Ok::<(), Box<dyn std::error::Error>>(())
    //! ```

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
    //! Errors, reports, cancellation and progress.
    //!
    //! Each area has one error type with a `kind()` to match on: [`FormatError`]
    //! for reading and writing, [`ChemistryError`] for perception and chemistry,
    //! [`EditError`] for edits of a topology or structure, [`GeometryError`] for
    //! coordinates, and [`AnalysisError`] for alignment, building and analysis. The
    //! `Display` text is the message, and `source()` is the cause. Reports, such as
    //! [`WriteReport`], list what an operation that succeeded left out.
    //!
    //! ```
    //! use kekule::diagnostics::{DiagnosticKind, FormatStage};
    //!
    //! let error = kekule::smiles::read("C1CC").unwrap_err();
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
    //! What the mmCIF and PDB readers share, detection of a file's format, and
    //! reading or writing a structure file in one call.
    //!
    //! [`detect_structure_format`] names the format of a file from its name and
    //! content, and [`read_structure`] and [`write_structure`] use it to read
    //! or write a structure file by its name. A native file ends in
    //! [`NATIVE_FILE_EXTENSION`]. [`StructureInterpretOptions`]
    //! choose the coordinate model, the alternate locations and the source of
    //! bonds, and a [`StructureInterpretation`] holds the structure with its
    //! provenance and a report of what was decided.
    //!
    //! ```
    //! use kekule::formats::{detect_structure_format, StructureFormat};
    //!
    //! let text = "HEADER    HYDROLASE\nATOM      1  N   GLY A   1      0.000   0.000   0.000  1.00  0.00           N\n";
    //! assert_eq!(detect_structure_format("", text.as_bytes()), Some(StructureFormat::Pdb));
    //! ```

    pub use kekule_io::formats::{
        detect_structure_format, StructureFormat, NATIVE_FILE_EXTENSION, NATIVE_MAGIC,
    };
    pub use kekule_io::interpretation::{
        AltLocDecision, AltLocPolicy, AltLocResidue, AltLocSelection, AltLocSelectionReason,
        BondEvidence, BondProvenance, ConflictingSelector, ConnectivityOptions,
        CoordinationReading, EntityMetadataPolicy, ModelSelection, SourceResidueId,
        SourceResiduePosition, StructureInterpretOptions, StructureInterpretation,
        StructureInterpretationReport, StructureSetInterpretOptions, StructureSetInterpretation,
        UnknownElementPolicy,
    };
    pub use kekule_native::files::{
        read_structure, write_structure, StructureFileError, StructureFileErrorKind,
    };
}

pub mod hydrogens {
    //! Turning implicit hydrogens into atoms and back.
    //!
    //! [`add_hydrogens`] makes every implicit hydrogen an atom, and
    //! [`remove_hydrogens`] folds hydrogen atoms into their parents' counts. Both
    //! return a new topology, read hydrogen counts from the perception of the one
    //! they are given, and keep the protonation. That perception does not describe
    //! the new topology, so compute another one for it.
    //!
    //! ```
    //! use kekule::{hydrogens::add_hydrogens, perception::Perception, smiles};
    //!
    //! let ethanol = smiles::read("CCO")?;
    //! let perception = Perception::perceive(&ethanol)?;
    //! let explicit = add_hydrogens(&ethanol, &perception)?.topology;
    //! assert_eq!(explicit.atom_count(), 9);
    //! # Ok::<(), Box<dyn std::error::Error>>(())
    //! ```

    pub use kekule_chem::hydrogens::{
        add_hydrogens, add_hydrogens_with, remove_hydrogens, AddHydrogensOptions,
        AddHydrogensReport, AddHydrogensScope, AddedHydrogen,
    };
    pub use kekule_core::hydrogens::{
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
    //! One-letter codes of residues, sequences of chains, and their alignment.
    //!
    //! [`chain_sequences`] gives the sequence of each polymer chain of a topology,
    //! [`component_code`] the letter of one chemical component, and [`align`] pairs
    //! the residues of two chains.
    //!
    //! ```
    //! use kekule::sequence::component_code;
    //!
    //! // Phosphothreonine reads as the threonine it was made from.
    //! let code = component_code("TPO").expect("a peptide component");
    //! assert_eq!(code.as_str(), "T");
    //! assert!(code.is_modified());
    //! ```

    pub use kekule_analysis::sequence::{align, SequenceAlignment, SequenceScoring};
    pub use kekule_io::sequence::{
        chain_sequences, chain_sequences_with, component_code, component_code_with, residue_code,
        residue_code_with, ChainMonomer, ChainSequence, CodeOrigin, ResidueCode, SequenceOptions,
    };
}
pub use kekule_chem::smarts;
pub use kekule_chem::smiles;
pub use kekule_chem::standardization;

pub mod stereo {
    //! Stereochemistry: the elements a topology represents, and the algorithms on
    //! them.
    //!
    //! A [`StereoElement`] is a tetrahedral center, a double bond, an allene or an
    //! axis with a configuration; a [`StereoGroup`] relates several, as enhanced
    //! stereo does. [`cip`] assigns R, S, E and Z, [`coordinates`] reads stereo from
    //! a 3D structure, and [`cleanup`] finds stereocenters and removes stereo from
    //! atoms and bonds that cannot carry it. [`stereocenters`] lists every
    //! tetrahedral center, stated or not, with its descriptor.
    //!
    //! ```
    //! use kekule::stereo::{cip, StereoDescriptor};
    //! use kekule::{perception::Perception, smiles};
    //!
    //! let alanine = smiles::read("C[C@H](N)C(=O)O")?;
    //! let mut perception = Perception::perceive(&alanine)?;
    //! let report = cip::assign_cip_descriptors(&alanine, &mut perception)?;
    //! assert_eq!(report.assigned[0].descriptor, StereoDescriptor::S);
    //! # Ok::<(), Box<dyn std::error::Error>>(())
    //! ```

    pub use kekule_chem::stereo::cip;
    pub use kekule_chem::stereo::cleanup;
    pub use kekule_chem::stereo::coordinates;
    pub use kekule_chem::stereo::marks;

    pub use kekule_chem::stereo::StereoSearchOptions;
    pub use kekule_chem::stereo::{stereocenters, Stereocenter};
    pub use kekule_core::stereo::{
        has_allene_stereo, has_axis_stereo, has_double_bond_stereo, has_tetrahedral_stereo,
        AlleneStereo, AxisOrientation, AxisStereo, CumulatedChain, CumulatedChainCenter,
        DoubleBondOrientation, DoubleBondStereo, StereoCarrier, StereoDescriptor, StereoElement,
        StereoElementId, StereoElementKind, StereoFocus, StereoGroup, StereoGroupId,
        StereoGroupKind, StereoViolation, TetrahedralOrientation, TetrahedralStereo,
    };
}

pub mod structure {
    //! Topologies with coordinates.
    //!
    //! A [`Structure`] is a topology with one [`Geometry`]: positions, and an
    //! optional periodic cell, velocities and more. A [`StructureSet`] holds
    //! many geometries of one topology, such as conformers, and a
    //! [`MultiTopologySet`] geometries whose bonds differ. A [`StructureView`]
    //! borrows any of them, and functions on coordinates take `&structure` or a
    //! view. [`measure`] reads distances and angles, [`periodic`] makes
    //! molecules whole, and [`validation`] checks bond lengths and clashes.
    //!
    //! ```
    //! use kekule::structure::{Positions, Structure};
    //! use kekule::{math::Point3, smiles};
    //!
    //! let positions = Positions::from_angstrom([Point3::origin(), Point3::new(1.43, 0.0, 0.0)])?;
    //! let methanol = Structure::new(smiles::read("CO")?, positions)?;
    //! assert_eq!(methanol.atom_count(), 2);
    //! # Ok::<(), Box<dyn std::error::Error>>(())
    //! ```

    pub mod measure {
        //! Distances, angles, dihedrals, mass-weighted geometry and neighbor
        //! searches.
        //!
        //! Values are typed: a [`Length`](crate::units::Length) or an
        //! [`Angle`](crate::units::Angle). Cells are ignored, so image a periodic
        //! structure first with [`periodic`](super::periodic).
        //!
        //! ```
        //! use kekule::structure::{measure, Positions, Structure};
        //! use kekule::{math::Point3, smiles, topology::AtomIndex};
        //!
        //! let positions = Positions::from_angstrom([Point3::origin(), Point3::new(1.43, 0.0, 0.0)])?;
        //! let methanol = Structure::new(smiles::read("CO")?, positions)?;
        //! let (carbon, oxygen) = (AtomIndex::new(0), AtomIndex::new(1));
        //! let length = measure::distance(&methanol, carbon, oxygen)?;
        //! assert!((length.as_angstrom() - 1.43).abs() < 1.0e-12);
        //! # Ok::<(), Box<dyn std::error::Error>>(())
        //! ```

        pub use kekule_chem::structure::measure::{bond_dihedral, bond_dihedrals, BondDihedral};
        pub use kekule_chem::structure::measure::{
            center_of_mass, center_of_mass_of, radius_of_gyration, radius_of_gyration_of,
        };
        pub use kekule_core::structure::measure::{
            angle, angle_with, dihedral, dihedral_with, distance, distance_with, within,
            ConnectivityCheck, NeighborSearch,
        };
    }
    pub use kekule_analysis::structure::validation;
    #[doc(hidden)]
    pub use kekule_core::structure::observation;
    pub use kekule_core::structure::periodic;

    pub use kekule_core::structure::{
        AngleEdit, AsStructureView, DihedralEdit, DistanceEdit, Forces, Geometry, GeometryBuilder,
        GeometryIter, GeometryMut, GeometryProperties, GeometryPropertiesMut, MergeMismatch,
        MultiTopologyIter, MultiTopologySet, OwnerPropertiesMut, Positions, Structure,
        StructureSet, StructureView, Velocities,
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
