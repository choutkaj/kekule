//! The [`Topology`] owner and its non-structural state: perception,
//! properties, and the layout token.
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, OnceLock};

use super::graph::Graph;
use super::hierarchy::Hierarchy;
use super::molecules::Components;
use super::properties::{TopologyProperties, TopologyPropertiesMut};
use super::{AtomIndex, TopologyEditor};
use crate::molecule::BondOrder;

/// The represented chemistry of a system: atoms, bonds, represented stereo,
/// and an optional residue and chain hierarchy.
///
/// Atoms and bonds are flat columns addressed by their dense [`AtomIndex`] and
/// [`BondIndex`](crate::topology::BondIndex). A topology may be empty or
/// disconnected; its molecules, the connected components of its bonds, are
/// derived on request ([`Self::molecules`]). [`TopologyProperties`] annotations
/// live beside the represented chemistry and never change it. Perception is a
/// separate value computed from a topology
/// (`kekule::perception::Perception::perceive`).
///
/// [`TopologyEditor`] builds and changes topologies ([`Self::edit`]). Each
/// build or chemical edit gives a new layout; property edits and clones keep
/// the one they have ([`Self::shares_layout`]). Indices, selections,
/// geometries, and perceptions of one topology fit every topology of its
/// layout. Cloning is cheap: clones share their atoms, bonds, hierarchy, and
/// properties, and a property edit copies only the properties of the clone it
/// changes, so `&topology` works wherever a shared topology is taken. Equality
/// compares atoms, bonds, stereo, and hierarchy in order, and ignores
/// properties.
///
/// ```
/// let topology = kekule::smiles::read("CCO.[OH2]")?;
/// assert_eq!(topology.atom_count(), 4);
/// assert_eq!(topology.molecule_count(), 2);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone)]
pub struct Topology {
    pub(crate) graph: Arc<Graph>,
    pub(crate) hierarchy: Arc<Hierarchy>,
    pub(crate) properties: Arc<TopologyProperties>,
    pub(crate) layout: LayoutId,
    /// The connected components, computed on first use.
    pub(crate) components: Arc<OnceLock<Arc<Components>>>,
}

/// The components cache is derived on first use, so it is left out: a
/// topology reads the same before and after a query fills it.
impl std::fmt::Debug for Topology {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter
            .debug_struct("Topology")
            .field("graph", &self.graph)
            .field("hierarchy", &self.hierarchy)
            .field("properties", &self.properties)
            .field("layout", &self.layout)
            .finish_non_exhaustive()
    }
}

impl PartialEq for Topology {
    fn eq(&self, other: &Self) -> bool {
        // Clones share their parts, so most comparisons end at the pointers.
        (Arc::ptr_eq(&self.graph, &other.graph) || self.graph == other.graph)
            && (Arc::ptr_eq(&self.hierarchy, &other.hierarchy) || self.hierarchy == other.hierarchy)
    }
}

/// A shared topology from a borrowed one, so that `&topology` works where a
/// shared topology is taken. Cloning a topology shares its parts, so this
/// copies no atoms or bonds.
impl From<&Topology> for Arc<Topology> {
    fn from(topology: &Topology) -> Self {
        Arc::new(topology.clone())
    }
}

impl Default for Topology {
    fn default() -> Self {
        Self::from_parts(
            Graph::default(),
            Hierarchy::default(),
            TopologyProperties::default(),
        )
    }
}

/// The identity of one topology layout: minted by each build or chemical
/// edit and kept by property edits and clones; a perception records it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[doc(hidden)]
pub struct LayoutId(u64);

impl Topology {
    #[doc(hidden)]
    pub fn layout_id(&self) -> LayoutId {
        self.layout
    }
}

impl LayoutId {
    pub(crate) fn mint() -> Self {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        Self(NEXT.fetch_add(1, Ordering::Relaxed))
    }
}

impl Topology {
    /// A topology of a new layout from checked parts, without perception.
    pub(crate) fn from_parts(
        graph: Graph,
        hierarchy: Hierarchy,
        properties: TopologyProperties,
    ) -> Self {
        Self {
            graph: Arc::new(graph),
            hierarchy: Arc::new(hierarchy),
            properties: Arc::new(properties),
            layout: LayoutId::mint(),
            components: Arc::new(OnceLock::new()),
        }
    }

    /// Starts an editor whose draft is this topology: atom `i` of the draft
    /// is atom `i` here, and so for bonds, residues, and chains.
    pub fn edit(&self) -> TopologyEditor {
        TopologyEditor::from_topology(self.clone())
    }

    /// [`Self::edit`] without copying this topology.
    pub fn into_editor(self) -> TopologyEditor {
        TopologyEditor::from_topology(self)
    }

    /// The represented chemistry.
    pub(crate) fn graph(&self) -> &Graph {
        &self.graph
    }

    /// Whether both values carry one layout token: one topology, its clones,
    /// and the topologies property edits derive from it. Values that address
    /// atoms by index accept any topology sharing their layout.
    ///
    /// ```
    /// use kekule::smiles;
    ///
    /// let source = smiles::read("c1ccccc1")?;
    /// let copy = source.clone();
    /// assert!(copy.shares_layout(&source));
    /// let rebuilt = smiles::read("c1ccccc1")?;
    /// assert!(rebuilt == source && !rebuilt.shares_layout(&source));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn shares_layout(&self, other: &Self) -> bool {
        self.layout == other.layout
    }

    /// Annotations: owner values plus one row per atom, bond, residue, and
    /// chain.
    pub fn properties(&self) -> &TopologyProperties {
        &self.properties
    }

    /// Length-preserving mutable access to the annotations. Property edits
    /// keep perception and the layout.
    pub fn properties_mut(&mut self) -> TopologyPropertiesMut<'_> {
        TopologyPropertiesMut::new(Arc::make_mut(&mut self.properties))
    }

    /// Counts explicit hydrogen atoms among this atom's neighbors, without
    /// perception. A hydrogen joined by a zero-order or dative bond, which
    /// valence does not count, is not counted. `None` when `atom` names no
    /// atom.
    pub fn explicit_hydrogens(&self, atom: AtomIndex) -> Option<usize> {
        explicit_hydrogen_count(&self.graph, atom)
    }

    /// Whether `atom` is a polar hydrogen: a hydrogen bonded to nitrogen,
    /// oxygen, or sulfur, as the selection language's `polar_hydrogen`
    /// counts it.
    pub fn is_polar_hydrogen(&self, atom: AtomIndex) -> bool {
        self.atom(atom)
            .is_some_and(|value| value.element.atomic_number() == 1)
            && self.neighbors(atom).into_iter().flatten().any(|neighbor| {
                self.atom(neighbor)
                    .is_some_and(|other| matches!(other.element.atomic_number(), 7 | 8 | 16))
            })
    }
}

crate::topology::reads::graph_reads!(Topology);

/// [`Topology::explicit_hydrogens`] for a published or draft graph.
pub(crate) fn explicit_hydrogen_count(graph: &Graph, atom: AtomIndex) -> Option<usize> {
    Some(
        graph
            .incident_bonds(atom)?
            .filter(|(_, bond)| {
                // Valence counts neither bond, so neither does the count.
                !matches!(bond.order, BondOrder::Zero | BondOrder::Dative)
                    && graph
                        .atom(bond.other_atom(atom).expect("the bond joins the atom"))
                        .expect("bonds join live atoms")
                        .element
                        .atomic_number()
                        == 1
            })
            .count(),
    )
}
