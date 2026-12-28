//! Coordinate-free molecular systems and biological hierarchy.
//!
//! A [`Topology`] turns connected molecular definitions
//! ([`MoleculeDefinition`]) into explicit instances in one system. Repeated
//! definitions can be reused—for example, a solvent box can contain many
//! instances of one water definition—while each instance still receives
//! distinct [`InstanceAtomId`] and [`InstanceBondId`] identities.
//!
//! Two kinds of number address a topology's atoms and bonds. Semantic IDs
//! ([`MoleculeDefinitionId`], [`MoleculeInstanceId`], [`InstanceAtomId`],
//! [`InstanceBondId`], [`ChainId`], [`ResidueId`], [`AtomSiteId`]) name
//! entities. Dense indices ([`TopologyAtomIndex`], [`TopologyBondIndex`]) are
//! the coordinate and property row order shared with structures. The topology
//! translates between them in constant time; they are never interchangeable.
//!
//! The system-wide hierarchy organizes those atoms into chains, residues,
//! and atom sites, read through [`ChainView`], [`ResidueView`], and
//! [`AtomSiteView`] and edited through [`TopologyEditor`](edit::TopologyEditor). Hierarchy is
//! independent of covalent connectedness: one chain may span several molecule
//! instances, and one connected molecule may contribute to several chains.
//! Each definition has one [`MoleculeClass`] and each residue one
//! [`ResidueClass`], inferred at publication or assigned explicitly
//! ([`ClassAssignment`]).
//!
//! Read access is through borrowed views: [`InstanceView`], [`AtomView`],
//! [`BondView`], [`ChainView`], [`ResidueView`], and [`AtomSiteView`].
//!
//! Topology structure is immutable after publication. The [`edit`] module's
//! [`TopologyEditor`](edit::TopologyEditor) assembles a new topology and edits
//! a published one, [`Topology::from_molecules`] publishes complete molecules
//! in one call, and [`Topology::subset`] with an [`AtomSelection`] or
//! [`BondSelection`] for checked structural subsets. Explicit
//! [`Topology::perceived`] derives chemistry in a new snapshot with the same
//! layout, and [`Topology::properties_mut`] edits annotations without changing
//! it.
//!
//! ```
//! use kekule::{smiles, topology::{MoleculeClass, Topology}};
//!
//! // Two separate components become two instances of two definitions.
//! let topology = Topology::from_molecules(smiles::to_molecules("CCO.[OH2]")?)?;
//! assert_eq!(topology.instance_count(), 2);
//! assert_eq!(topology.atom_count(), 4);
//! let water = topology.instances().nth(1).unwrap();
//! assert_eq!(water.class(), MoleculeClass::Water);
//! let atom = topology.atom_ids()[3];
//! assert_eq!(atom.instance(), water.id());
//! assert_eq!(topology.atom_index(atom).map(|index| index.index()), Some(3));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod builder;
mod classes;
mod classification;
pub(crate) use classification::{is_ion, is_water};
mod components;
mod dense_map;
mod dense_order;
pub(crate) mod editor;
mod entity_views;
mod hierarchy;
mod hierarchy_index;
mod hierarchy_views;
mod ids;
mod lookup;
mod molecules;
mod perception;
pub mod polymer;
mod properties;
mod reconstruct;
mod selection;
mod shared_rows;
mod system;
mod transform;

pub use builder::TopologyBuildError;
pub(crate) use builder::TopologyBuilder;
pub use classes::{ClassAssignment, MoleculeClass, ResidueClass};
pub(crate) use editor::{
    AppendMapping, AttachedInInstance, CenterCarrier, ChainIds, DraftHydrogenError, FusionEndPlan,
    FusionPlan, StoredCenter,
};
pub use entity_views::{AtomView, BondView};
pub use hierarchy::{
    AtomSiteId, AtomSiteMetadata, ChainId, HierarchyError, HierarchyIdKind, ResidueId,
};
pub(crate) use hierarchy::{
    Hierarchy, HierarchyBuilder, RawAtomSites, RawChain, RawHierarchyError, RawResidues,
    ResidueLabels,
};
pub use hierarchy_views::{AtomSiteView, ChainView, ResidueView};
pub use ids::{
    InstanceAtomId, InstanceBondId, MoleculeDefinitionId, MoleculeInstanceId, TopologyAtomIndex,
    TopologyBondIndex,
};
pub(crate) use molecules::MoleculeInstance;
pub use molecules::{InstanceView, MoleculeDefinition};
pub use properties::{TopologyProperties, TopologyPropertiesMut};
pub(crate) use selection::{expand_mask, Expansion};
pub use selection::{AtomSelection, BondSelection, BondSelectionMode, SelectionError};
use system::LayoutId;
pub use system::Topology;
pub(crate) use system::TOPOLOGY_CAPACITY;
pub use transform::{TopologySubset, TopologySubsetCorrespondence, TopologySubsetError};

/// Transactional structural editing of a published topology.
///
/// A [`TopologyEditor`](edit::TopologyEditor) resolves source identifiers to
/// stable draft-only handles ([`EditAtomId`](edit::EditAtomId),
/// [`EditBondId`](edit::EditBondId), [`EditChainId`](edit::EditChainId),
/// [`EditResidueId`](edit::EditResidueId), and
/// [`EditAtomSiteId`](edit::EditAtomSiteId)), applies atom, bond, molecule,
/// hierarchy, class, and property edits, and publishes a new topology through
/// [`finish`](edit::TopologyEditor::finish), or through
/// [`finish_with_correspondence`](edit::TopologyEditor::finish_with_correspondence)
/// together with an [`EditCorrespondence`](edit::EditCorrespondence) from
/// handles to published identities. Failures are
/// [`TopologyEditError`](edit::TopologyEditError) values.
///
/// ```
/// use kekule::{molecule::BondOrder, smiles, topology::{Topology, edit::TopologyEditor}};
///
/// // Bonding two separate instances merges them into one molecule.
/// let topology = Topology::from_molecules(smiles::to_molecules("C.O")?)?;
/// let [carbon, oxygen] = [topology.atom_ids()[0], topology.atom_ids()[1]];
/// let mut editor = TopologyEditor::from_topology(topology);
/// let a = editor.atom_handle(carbon).expect("source carbon");
/// let b = editor.atom_handle(oxygen).expect("source oxygen");
/// let bond = editor.add_bond(a, b, BondOrder::Single)?;
/// let (edited, correspondence) = editor.finish_with_correspondence()?;
/// assert_eq!(edited.instance_count(), 1);
/// assert_eq!(edited.bond_count(), 1);
/// let (_, index) = correspondence.bond(bond).expect("published bond");
/// assert_eq!(index.index(), 0);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub mod edit {
    pub use super::editor::{
        DenseCorrespondence, EditAtomId, EditAtomSite, EditAtomSiteId, EditBond, EditBondId,
        EditChain, EditChainId, EditCorrespondence, EditMolecule, EditProperties,
        EditPropertiesMut, EditPropertyTable, EditResidue, EditResidueId, PrunedStereo,
        TopologyEditError, TopologyEditor,
    };
}

#[cfg(test)]
mod tests;
