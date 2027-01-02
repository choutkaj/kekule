//! Coordinate-free chemical systems: the [`Topology`], its molecules, and its
//! residue and chain hierarchy.
//!
//! A [`Topology`] stores atoms, bonds, and represented stereo in flat
//! columns. An atom's identity is its position: [`AtomIndex`],
//! [`BondIndex`], [`ResidueIndex`], and [`ChainIndex`] are dense indices,
//! and there is no second identifier space. A topology may be empty or
//! disconnected; its [`Molecule`]s are the connected components of its
//! bonds, derived on request, and [`Topology::unique_molecules`] groups the
//! molecules that are equal up to atom order.
//!
//! The hierarchy organizes atoms into chains and residues, read through
//! [`ChainView`] and [`ResidueView`]. It is independent of covalent
//! connectedness: one chain may span several molecules, and one molecule may
//! contribute to several chains. [`MoleculeClass`] and [`ResidueClass`] are
//! derived on request.
//!
//! [`TopologyEditor`] builds and changes topologies, and
//! [`TopologyEditor::finish`] returns the new topology with the [`EditMap`]
//! from old indices to new ones. [`Topology::subset`] keeps the atoms of an
//! [`AtomSelection`] with their induced bonds. [`Topology::properties_mut`]
//! edits annotations and keeps the layout. Derived chemistry, such as rings and
//! aromaticity, is no part of a topology:
//! `kekule::perception::Perception::perceive` computes it as a value beside
//! one.
//!
//! ```
//! use kekule::{smiles, topology::MoleculeClass};
//!
//! let topology = smiles::read("CCO.[OH2]")?;
//! assert_eq!(topology.molecule_count(), 2);
//! assert_eq!(topology.atom_count(), 4);
//! let water = topology.molecules().nth(1).unwrap();
//! assert_eq!(water.class(), MoleculeClass::Water);
//! assert_eq!(water.atom_indices()[0].index(), 3);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod append;
mod classes;
mod classification;
pub use classification::is_ion;
pub use classification::is_water;
pub(crate) mod editor;
#[doc(hidden)]
pub use editor::{DraftHydrogenError, FusionEndPlan, FusionPlan, StoredCenter};
pub(crate) mod graph;
pub(crate) mod hierarchy;
mod hierarchy_views;
mod ids;
mod lookup;
mod molecules;
pub mod polymer;
mod properties;
pub(crate) mod reads;
mod selection;
mod subset;
mod system;

pub use append::{TopologyPart, TopologySources};
pub use classes::{MoleculeClass, ResidueClass};
#[doc(hidden)]
pub use editor::oxohalogen_oxo_bonds;
pub use editor::validate_represented_stereo;
#[cfg(test)]
pub(crate) use editor::validate_represented_stereo_in;
pub use editor::{
    AtomMut, EditMap, PrunedStereo, RepeatedSeparation, Rewrite, StereoRecheck, TopologyEditor,
};
pub(crate) use hierarchy::Hierarchy;
pub use hierarchy::HierarchyIdKind;
pub use hierarchy::ResidueLabels;
pub use hierarchy_views::{ChainView, ResidueView};
pub use ids::{AtomIndex, BondIndex, ChainIndex, ResidueIndex};
#[doc(hidden)]
pub use molecules::ExactKey;
pub use molecules::{Molecule, UniqueMember, UniqueMolecule, UniqueMolecules};
pub use properties::{TopologyProperties, TopologyPropertiesMut};
#[doc(hidden)]
pub use selection::expand_mask;
#[doc(hidden)]
pub use selection::Expansion;
pub use selection::{AtomSelection, BondSelection, BondSelectionMode};
#[doc(hidden)]
pub use system::LayoutId;
pub use system::Topology;
