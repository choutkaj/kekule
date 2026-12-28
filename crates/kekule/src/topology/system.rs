//! The published topology.

use super::builder::TopologyBuildError;
use super::builder::TopologyBuilder;
use super::dense_order::DenseOrder;
use super::entity_views::{AtomView, BondView};
use super::hierarchy::Hierarchy;
use super::hierarchy::{AtomSiteId, ChainId, ResidueId};
use super::hierarchy_index::HierarchyIndex;
use super::hierarchy_index::SiteNames;
use super::properties::{TopologyProperties, TopologyPropertiesMut};
use super::{
    AtomSiteView, ChainView, InstanceAtomId, InstanceBondId, InstanceView, MoleculeClass,
    MoleculeDefinition, MoleculeDefinitionId, MoleculeInstance, MoleculeInstanceId, ResidueView,
    TopologyAtomIndex, TopologyBondIndex,
};
use crate::fixed_u32_id::FixedId;
use crate::molecule::Molecule;
use std::collections::BTreeMap;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;

/// The most atoms, and the most bonds, one topology holds.
pub(crate) const TOPOLOGY_CAPACITY: usize = super::dense_order::ABSENT as usize;

/// A coordinate-free molecular system with immutable structure.
///
/// `Topology` owns reusable molecule definitions, explicit instances of those
/// definitions, topology-global dense atom and bond order, one system
/// hierarchy of chains, residues, and atom sites, and topology-scoped
/// properties. It does not own coordinates.
/// Attach positions through [`crate::structure::Structure`] or another structure
/// type.
///
/// Local [`crate::molecule::AtomId`] and [`crate::molecule::BondId`] values identify
/// entities inside one definition. At system scope they are qualified with a
/// [`MoleculeInstanceId`] as [`InstanceAtomId`] and [`InstanceBondId`]. This
/// distinction matters whenever a definition is reused.
///
/// Dense atom order is stored explicitly and chosen at publication; it need not
/// keep an instance's atoms contiguous. Format interpretations keep source
/// atom-row order, so coordinate-file index `i` is dense atom `i`. Editors
/// and subsets keep surviving atoms in their source order and append added
/// atoms in the order they were added. Dense bond
/// order is instance order, then local bond ID. Both orders map to and from
/// qualified IDs in constant time.
///
/// Shared ownership conventionally uses [`std::sync::Arc<Topology>`].
///
/// Every publication mints a new layout identity. [`Self::perceived`] (and
/// structure, ensemble, or trajectory perception) installs new chemistry in a
/// new snapshot that keeps the same layout identity, because perception never
/// changes atoms, bonds, IDs, dense order, or hierarchy. Clones and annotation
/// edits through [`Self::properties_mut`] keep it as well. Consumers that only
/// address atoms and bonds by index, such as selections, structures, frame
/// buffers, readers, alignment, and potentials, accept any snapshot sharing
/// their layout ([`Self::shares_layout`]). Consumers that read perception, such
/// as prepared substructure targets, bind the exact snapshot. Independently
/// published topologies never share a layout, even when [`Self::same_layout`]
/// reports equal contents. Structure-changing operations return new values.
#[derive(Debug, Clone)]
pub struct Topology {
    pub(super) definitions: Vec<MoleculeDefinition>,
    pub(super) instances: Vec<MoleculeInstance>,
    // Static state a perception snapshot shares instead of copying.
    pub(super) atom_order: Arc<DenseOrder<InstanceAtomId>>,
    pub(super) bond_order: Arc<DenseOrder<InstanceBondId>>,
    // Residue nodes record their own explicit classes.
    pub(super) hierarchy: Arc<Hierarchy>,
    // Derived from `hierarchy` and `atom_order` at publication.
    pub(super) hierarchy_index: Arc<HierarchyIndex>,
    // Retain explicit assignment intent separately from inferred class values.
    // It affects future editing policy, not current topology layout equality.
    pub(super) molecule_class_overrides: BTreeMap<MoleculeDefinitionId, MoleculeClass>,
    // Shared with perception snapshots until edited.
    pub(super) properties: Arc<TopologyProperties>,
    pub(super) layout: LayoutId,
}

/// The identity of one published topology layout.
///
/// Minted once per publication and kept by every snapshot that preserves
/// atoms, bonds, IDs, dense order, and hierarchy.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct LayoutId(u64);

impl LayoutId {
    pub(super) fn mint() -> Self {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        Self(NEXT.fetch_add(1, Ordering::Relaxed))
    }
}

impl Topology {
    /// Builds a topology containing one explicit instance of `molecule`.
    ///
    /// The molecule is installed as its own definition and instance. No
    /// hierarchy is fabricated and no chemical perception is run.
    ///
    /// # Errors
    ///
    /// A [`TopologyBuildError`] when publication fails, as for
    /// [`Self::from_molecules`].
    pub fn from_molecule(molecule: Molecule) -> Result<Self, TopologyBuildError> {
        Self::from_molecules([molecule])
    }

    /// Builds a topology containing one explicit instance per input molecule.
    ///
    /// Input order becomes authoritative instance order. Inputs that are one
    /// shared [`Arc`] become instances of one definition; every other input
    /// is a definition of its own. No hierarchy is fabricated and no chemical
    /// perception is run.
    ///
    /// ```
    /// use std::sync::Arc;
    /// use kekule::topology::Topology;
    ///
    /// let water = Arc::new(kekule::smiles::to_molecules("O").unwrap().remove(0));
    /// let topology = Topology::from_molecules(vec![Arc::clone(&water); 3]).unwrap();
    /// assert_eq!((topology.definition_count(), topology.instance_count()), (1, 3));
    /// ```
    ///
    /// # Errors
    ///
    /// [`TopologyBuildError::NoMoleculeInstances`] for empty input,
    /// [`TopologyBuildError::CapacityExceeded`] when an ID space
    /// overflows, or another [`TopologyBuildError`] when publication fails.
    pub fn from_molecules<M: Into<Arc<Molecule>>>(
        molecules: impl IntoIterator<Item = M>,
    ) -> Result<Self, TopologyBuildError> {
        let molecules = molecules.into_iter();
        let mut builder = TopologyBuilder::new();
        builder.reserve_instances(molecules.size_hint().0)?;
        let mut definitions = std::collections::HashMap::new();
        for molecule in molecules {
            let molecule = molecule.into();
            let definition = match definitions.entry(Arc::as_ptr(&molecule)) {
                std::collections::hash_map::Entry::Occupied(entry) => *entry.get(),
                std::collections::hash_map::Entry::Vacant(entry) => {
                    *entry.insert(builder.add_shared_definition(molecule, false)?)
                }
            };
            builder.add_instance(definition)?;
        }
        builder.build()
    }

    /// Returns whether two topologies have the same complete static layout.
    ///
    /// Layout equality includes chemical and hierarchy content, definition and
    /// instance partitioning, semantic identifiers, and authoritative dense
    /// atom and bond order. Layout identity is deliberately excluded, as are
    /// installed perception and generic properties: independently published
    /// equal topologies have the same layout without sharing it.
    ///
    /// This is stricter than order-independent structural equivalence. It does
    /// not perform graph isomorphism, reorder definitions or instances, or
    /// resolve repeated indistinguishable content.
    pub fn same_layout(&self, other: &Self) -> bool {
        self.shares_layout(other)
            || (self.definitions == other.definitions
                && self.instances == other.instances
                && self.atom_order == other.atom_order
                && self.bond_order == other.bond_order
                && self.hierarchy.same_layout(&other.hierarchy))
    }

    /// Returns whether both values are snapshots of one published layout.
    ///
    /// This holds for one topology, its clones, and snapshots derived from it
    /// by perception or property edits, which preserve every atom, bond, ID,
    /// dense index, and the hierarchy. Index-based consumers accept any
    /// snapshot sharing their layout. Independently published topologies never
    /// share a layout, even with equal contents; compare those with
    /// [`Self::same_layout`].
    ///
    /// ```
    /// use std::sync::Arc;
    /// use kekule::{smiles, topology::{AtomSelection, Topology}};
    ///
    /// let source = smiles::to_topology("c1ccccc1")?;
    /// let selection = AtomSelection::all(source.clone());
    /// let perceived = Arc::new(source.perceived()?);
    /// assert!(perceived.shares_layout(&source));
    /// // Selections stay usable with the perceived snapshot.
    /// assert!(selection.ensure_compatible(&perceived).is_ok());
    ///
    /// let rebuilt = smiles::to_topology("c1ccccc1")?;
    /// assert!(rebuilt.same_layout(&source) && !rebuilt.shares_layout(&source));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn shares_layout(&self, other: &Self) -> bool {
        self.layout == other.layout
    }

    /// One reusable definition, or `None` when `id` names no definition here.
    pub fn definition(&self, id: MoleculeDefinitionId) -> Option<&MoleculeDefinition> {
        self.definitions.get(id.index())
    }

    /// Reusable definitions in definition-ID order.
    pub fn definitions(&self) -> impl ExactSizeIterator<Item = &MoleculeDefinition> {
        self.definitions.iter()
    }

    /// The number of reusable definitions.
    pub fn definition_count(&self) -> usize {
        self.definitions.len()
    }

    /// Expands values given per atom of each definition to one value per
    /// topology atom, in dense order: each atom takes the value of its atom
    /// ID in its instance's definition.
    ///
    /// `per_definition` holds one list per definition, in definition order,
    /// each with one value per atom of the definition in atom ID order, as a
    /// model that types or charges each definition once returns them.
    /// Instances need not be contiguous in dense order.
    ///
    /// ```
    /// let topology = kekule::smiles::to_topology("[H]O[H].[Na+]")?;
    /// let symbols: Vec<Vec<&str>> = topology
    ///     .definitions()
    ///     .map(|d| d.molecule().atoms().map(|(_, a)| a.element().symbol()).collect())
    ///     .collect();
    /// assert_eq!(topology.expand_definition_values(&symbols)?, ["H", "O", "H", "Na"]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// [`LengthMismatch`](crate::diagnostics::LengthMismatch) of molecule
    /// definitions, or of values when a list does not have one value per atom
    /// of its definition.
    pub fn expand_definition_values<T: Clone>(
        &self,
        per_definition: &[impl AsRef<[T]>],
    ) -> Result<Vec<T>, crate::failure::LengthMismatch> {
        use crate::failure::{Countable, LengthMismatch};
        if per_definition.len() != self.definitions.len() {
            return Err(LengthMismatch::new(
                Countable::MoleculeDefinition,
                self.definitions.len(),
                per_definition.len(),
            ));
        }
        for (definition, values) in self.definitions.iter().zip(per_definition) {
            let atoms = definition.molecule().atom_count();
            if values.as_ref().len() != atoms {
                return Err(LengthMismatch::new(
                    Countable::Value,
                    atoms,
                    values.as_ref().len(),
                ));
            }
        }
        Ok(self
            .atom_ids()
            .iter()
            .map(|atom| {
                let definition = self.instances[atom.instance().index()].definition();
                per_definition[definition.index()].as_ref()[atom.atom().index()].clone()
            })
            .collect())
    }

    /// The number of molecule instances.
    pub fn instance_count(&self) -> usize {
        self.instances.len()
    }

    /// One molecule instance, or `None` when `id` names no
    /// instance here.
    pub fn instance(&self, id: MoleculeInstanceId) -> Option<InstanceView<'_>> {
        (id.index() < self.instances.len()).then(|| InstanceView::new(self, id))
    }

    /// Molecule instances in authoritative instance order.
    pub fn instances(
        &self,
    ) -> impl ExactSizeIterator<Item = InstanceView<'_>> + DoubleEndedIterator {
        self.instances
            .iter()
            .map(|instance| InstanceView::new(self, instance.id))
    }

    /// Instances of one definition in instance order.
    pub fn instances_of(
        &self,
        definition: MoleculeDefinitionId,
    ) -> impl Iterator<Item = InstanceView<'_>> {
        self.instances()
            .filter(move |molecule| molecule.definition_id() == definition)
    }

    /// The one authoritative system-level hierarchy storage.
    pub(crate) fn hierarchy(&self) -> &Hierarchy {
        &self.hierarchy
    }

    /// The site placing a qualified atom, or `None` when it has none or is
    /// not in this topology. Constant time.
    pub(crate) fn atom_site_of(&self, atom: InstanceAtomId) -> Option<AtomSiteView<'_>> {
        let site = self.hierarchy_index.atom_site(self.atom_index(atom)?)?;
        Some(AtomSiteView::new(self, site))
    }

    /// The dense atom of every hierarchy atom site, by site ID.
    pub(crate) fn site_atoms(&self) -> &[TopologyAtomIndex] {
        self.hierarchy_index.site_atoms()
    }

    /// The atom names of the hierarchy's sites, numbered on first use and
    /// shared by every snapshot of this layout.
    pub(crate) fn site_names(&self) -> &SiteNames {
        self.hierarchy_index.names(&self.hierarchy)
    }

    /// Whether `definition`'s class was assigned explicitly.
    pub(crate) fn definition_class_is_explicit(&self, definition: MoleculeDefinitionId) -> bool {
        self.molecule_class_overrides.contains_key(&definition)
    }

    /// Static annotations: owner values plus dense rows for molecule
    /// instances, atoms, bonds, chains, residues, and atom sites.
    pub fn properties(&self) -> &TopologyProperties {
        &self.properties
    }

    /// Length-preserving mutable access to static annotations.
    ///
    /// Annotations do not define atoms, bonds, IDs, dense order, or hierarchy,
    /// so editing them keeps this topology's layout identity, as perception
    /// does. Shared topologies are edited through [`std::sync::Arc::make_mut`]
    /// or the owning structure or collection, which replace a shared value with
    /// an edited snapshot.
    ///
    /// ```
    /// use std::sync::Arc;
    /// use kekule::{properties::{PropertyKey, PropertyValue}, smiles, topology::AtomSelection};
    ///
    /// let mut topology = smiles::to_topology("CCO")?;
    /// let selection = AtomSelection::all(topology.clone());
    /// let key = PropertyKey::new("source")?;
    /// Arc::make_mut(&mut topology)
    ///     .properties_mut()
    ///     .owner_mut()
    ///     .insert(key.clone(), PropertyValue::String("example".into()))?;
    ///
    /// // The selection keeps its unedited snapshot of the same layout.
    /// assert_eq!(selection.topology().properties().owner().get(&key), None);
    /// assert_eq!(
    ///     topology.properties().owner().get(&key),
    ///     Some(&PropertyValue::String("example".into()))
    /// );
    /// assert!(selection.ensure_compatible(&topology).is_ok());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn properties_mut(&mut self) -> TopologyPropertiesMut<'_> {
        TopologyPropertiesMut::new(Arc::make_mut(&mut self.properties))
    }

    /// Every hierarchy chain in hierarchy order.
    pub fn chains(&self) -> impl ExactSizeIterator<Item = ChainView<'_>> {
        self.hierarchy
            .chain_ids()
            .map(move |id| ChainView::new(self, id))
    }

    /// Every hierarchy residue in hierarchy order.
    pub fn residues(&self) -> impl ExactSizeIterator<Item = ResidueView<'_>> {
        self.hierarchy
            .residue_ids()
            .map(move |id| ResidueView::new(self, id))
    }

    /// Every hierarchy atom site in hierarchy order.
    pub fn atom_sites(&self) -> impl ExactSizeIterator<Item = AtomSiteView<'_>> {
        self.hierarchy
            .atom_site_ids()
            .map(move |id| AtomSiteView::new(self, id))
    }

    /// One hierarchy chain, or `None` when `id` names no chain here.
    pub fn chain(&self, id: ChainId) -> Option<ChainView<'_>> {
        self.hierarchy
            .has_chain(id)
            .then(|| ChainView::new(self, id))
    }

    /// One hierarchy residue, or `None` when `id` names no residue here.
    pub fn residue(&self, id: ResidueId) -> Option<ResidueView<'_>> {
        self.hierarchy
            .has_residue(id)
            .then(|| ResidueView::new(self, id))
    }

    /// One hierarchy atom site, or `None` when `id` names no site here.
    pub fn atom_site(&self, id: AtomSiteId) -> Option<AtomSiteView<'_>> {
        self.hierarchy
            .has_atom_site(id)
            .then(|| AtomSiteView::new(self, id))
    }

    /// The atom site placing the atom at a dense index, or `None` when the
    /// atom has no site or `index` is not below [`Self::atom_count`]. Constant
    /// time; `atom_at(index)?.atom_site()` also reads the atom.
    pub fn atom_site_at(&self, index: TopologyAtomIndex) -> Option<AtomSiteView<'_>> {
        (index.index() < self.atom_count())
            .then(|| self.hierarchy_index.atom_site(index))
            .flatten()
            .map(|site| AtomSiteView::new(self, site))
    }

    /// One atom by qualified ID, or `None` when the atom is not in this topology.
    pub fn atom(&self, id: InstanceAtomId) -> Option<AtomView<'_>> {
        self.atom_index(id).map(|index| AtomView::new(self, index))
    }

    /// One atom by dense index, or `None` when `index` is not below
    /// [`Self::atom_count`].
    pub fn atom_at(&self, index: TopologyAtomIndex) -> Option<AtomView<'_>> {
        (index.index() < self.atom_count()).then(|| AtomView::new(self, index))
    }

    /// One bond by qualified ID, or `None` when the bond is not in this topology.
    pub fn bond(&self, id: InstanceBondId) -> Option<BondView<'_>> {
        self.bond_index(id).map(|index| BondView::new(self, index))
    }

    /// One bond by dense index, or `None` when `index` is not below
    /// [`Self::bond_count`].
    pub fn bond_at(&self, index: TopologyBondIndex) -> Option<BondView<'_>> {
        (index.index() < self.bond_count()).then(|| BondView::new(self, index))
    }

    /// Atoms in authoritative dense order.
    pub fn atoms(&self) -> impl ExactSizeIterator<Item = AtomView<'_>> + DoubleEndedIterator {
        (0..self.atom_count())
            .map(|index| AtomView::new(self, TopologyAtomIndex::from_index(index)))
    }

    /// Bonds in authoritative dense order.
    pub fn bonds(&self) -> impl ExactSizeIterator<Item = BondView<'_>> + DoubleEndedIterator {
        (0..self.bond_count())
            .map(|index| BondView::new(self, TopologyBondIndex::from_index(index)))
    }

    /// The number of atoms across all instances.
    pub fn atom_count(&self) -> usize {
        self.atom_order.len()
    }

    /// The number of bonds across all instances.
    pub fn bond_count(&self) -> usize {
        self.bond_order.len()
    }

    /// Qualified atom IDs in authoritative dense order.
    pub fn atom_ids(&self) -> &[InstanceAtomId] {
        self.atom_order.order()
    }

    /// Qualified bond IDs in authoritative dense order.
    pub fn bond_ids(&self) -> &[InstanceBondId] {
        self.bond_order.order()
    }

    /// The dense index of a qualified atom, or `None` when it is not in this
    /// topology. Constant time.
    pub fn atom_index(&self, atom: InstanceAtomId) -> Option<TopologyAtomIndex> {
        self.atom_order
            .index(atom)
            .map(TopologyAtomIndex::from_index)
    }

    /// The qualified atom at a dense index, or `None` when `index` is not below
    /// [`Self::atom_count`].
    pub fn atom_id(&self, index: TopologyAtomIndex) -> Option<InstanceAtomId> {
        self.atom_order.id(index.index())
    }

    /// The dense index of a qualified bond, or `None` when it is not in this
    /// topology. Constant time.
    pub fn bond_index(&self, bond: InstanceBondId) -> Option<TopologyBondIndex> {
        self.bond_order
            .index(bond)
            .map(TopologyBondIndex::from_index)
    }

    /// The qualified bond at a dense index, or `None` when `index` is not below
    /// [`Self::bond_count`].
    pub fn bond_id(&self, index: TopologyBondIndex) -> Option<InstanceBondId> {
        self.bond_order.id(index.index())
    }

    /// Stored instance records in instance order.
    pub(crate) fn instance_records(
        &self,
    ) -> impl ExactSizeIterator<Item = (MoleculeInstanceId, &MoleculeInstance)> {
        self.instances
            .iter()
            .map(|instance| (instance.id, instance))
    }

    pub(crate) fn instance_record(&self, id: MoleculeInstanceId) -> Option<&MoleculeInstance> {
        self.instances.get(id.index())
    }

    /// The definition molecule of one valid instance.
    pub(crate) fn definition_molecule(&self, instance: MoleculeInstanceId) -> &Molecule {
        let definition = self.instances[instance.index()].definition;
        self.definitions[definition.index()].molecule()
    }
}
