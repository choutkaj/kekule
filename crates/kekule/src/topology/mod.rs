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
//! [`AtomSelection`] with their induced bonds. [`Topology::perceived`]
//! derives chemistry in a new snapshot with the same layout, and
//! [`Topology::properties_mut`] edits annotations without changing it.
//!
//! ```
//! use kekule::{smiles, topology::MoleculeClass};
//!
//! let topology = smiles::to_topology("CCO.[OH2]")?;
//! assert_eq!(topology.molecule_count(), 2);
//! assert_eq!(topology.atom_count(), 4);
//! let water = topology.molecules().nth(1).unwrap();
//! assert_eq!(water.class(), MoleculeClass::Water);
//! assert_eq!(water.atoms()[0].index(), 3);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod classes;
mod classification;
pub(crate) use classification::{is_ion, is_water};
pub(crate) mod editor;
pub(crate) mod graph;
pub(crate) mod hierarchy;
mod hierarchy_views;
mod ids;
mod lookup;
mod molecules;
mod perception;
pub mod polymer;
mod properties;
pub(crate) mod reads;
mod selection;
mod subset;
mod system;

pub use classes::{MoleculeClass, ResidueClass};
pub(crate) use editor::{canonicalize_represented_chemistry, DraftHierarchy, Source};
pub(crate) use editor::{stereo_violations, validate_represented_stereo};
pub use editor::{
    AtomMut, EditMap, PrunedStereo, RepeatedSeparation, TopologyEditError, TopologyEditor,
};
pub use hierarchy::{HierarchyError, HierarchyIdKind};
pub(crate) use hierarchy::{ChainLabels, Hierarchy, ResidueLabels, ResidueRecord};
pub use hierarchy_views::{ChainView, ResidueView};
pub use ids::{AtomIndex, BondIndex, ChainIndex, ResidueIndex};
pub use molecules::{Molecule, UniqueMember, UniqueMolecule, UniqueMolecules};
pub use properties::{TopologyProperties, TopologyPropertiesMut};
pub(crate) use selection::{expand_mask, Expansion};
pub use selection::{AtomSelection, BondSelection, BondSelectionMode, SelectionError};
pub(crate) use system::LayoutId;
pub use system::Topology;
pub(crate) use system::{explicit_hydrogen_count, implicit_hydrogen_count};

