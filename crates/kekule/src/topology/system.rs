//! The [`Topology`] owner and its non-structural state: perception,
//! properties, and the layout token.
use std::collections::{BTreeMap, BTreeSet};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, OnceLock};

use super::graph::{Graph, SlotLiveness};
use super::hierarchy::Hierarchy;
use super::molecules::Components;
use super::properties::{TopologyProperties, TopologyPropertiesMut};
use super::{AtomIndex, BondIndex, TopologyEditor};
use crate::molecule::{
    AromaticityModel, AromaticityPerception, BondOrder, CipPerception, Perception, RingBasisState,
    RingMembership, RingPerception, StereoDescriptor, StereoElementId, ValenceModel,
    ValencePerception, ValenceValidation,
};

/// The represented chemistry of a system: atoms, bonds, represented stereo,
/// and an optional residue and chain hierarchy.
///
/// Atoms and bonds are flat columns addressed by their dense [`AtomIndex`]
/// and [`BondIndex`]. A topology may be empty or disconnected; its molecules,
/// the connected components of its bonds, are derived on request
/// ([`Self::molecules`]). Perception installed by [`Self::perceive`] and
/// [`TopologyProperties`] annotations live beside the represented chemistry
/// and never change it.
///
/// [`TopologyEditor`] builds and changes topologies ([`Self::edit`]). Each
/// build or chemical edit mints a new layout token; perception, property
/// edits, and clones keep it ([`Self::shares_layout`]). Equality compares
/// atoms, bonds, stereo, and hierarchy in order, without perception or
/// properties.
///
/// ```
/// let topology = kekule::smiles::to_topology("CCO.[OH2]")?;
/// assert_eq!(topology.atom_count(), 4);
/// assert_eq!(topology.molecule_count(), 2);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone)]
pub struct Topology {
    pub(crate) graph: Graph,
    pub(crate) hierarchy: Hierarchy,
    pub(crate) perception: Perception,
    pub(crate) properties: TopologyProperties,
    pub(crate) layout: LayoutId,
    /// The connected components, computed on first use.
    pub(crate) components: OnceLock<Arc<Components>>,
}

/// The components cache is derived on first use, so it is left out: a
/// topology reads the same before and after a query fills it.
impl std::fmt::Debug for Topology {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter
            .debug_struct("Topology")
            .field("graph", &self.graph)
            .field("hierarchy", &self.hierarchy)
            .field("perception", &self.perception)
            .field("properties", &self.properties)
            .field("layout", &self.layout)
            .finish_non_exhaustive()
    }
}

impl PartialEq for Topology {
    fn eq(&self, other: &Self) -> bool {
        self.graph == other.graph && self.hierarchy == other.hierarchy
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
/// edit and kept by perception, property edits, and clones.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct LayoutId(u64);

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
            graph,
            hierarchy,
            perception: Perception::default(),
            properties,
            layout: LayoutId::mint(),
            components: OnceLock::new(),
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
    /// and the snapshots perception and property edits derive from it.
    /// Values that address atoms by index accept any topology sharing their
    /// layout.
    ///
    /// ```
    /// use kekule::smiles;
    ///
    /// let source = smiles::to_topology("c1ccccc1")?;
    /// let perceived = source.perceived()?;
    /// assert!(perceived.shares_layout(&source));
    /// let rebuilt = smiles::to_topology("c1ccccc1")?;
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
        TopologyPropertiesMut::new(&mut self.properties)
    }

    /// The installed perception; sections not yet perceived are absent.
    pub fn perception(&self) -> &Perception {
        &self.perception
    }

    /// Removes all installed perception without changing represented
    /// chemistry or the layout.
    pub fn clear_perception(&mut self) {
        self.perception = Perception::default();
    }

    /// Counts explicit hydrogen atoms among this atom's neighbors, without
    /// perception. A hydrogen joined by a zero-order or dative bond, which
    /// valence does not count, is not counted. `None` when `atom` names no
    /// atom.
    pub fn explicit_hydrogens(&self, atom: AtomIndex) -> Option<usize> {
        explicit_hydrogen_count(&self.graph, atom)
    }

    /// Counts implicit hydrogens. Fixed counts need no perception; for
    /// inferred counts, `None` means valence is not perceived. `None` also
    /// when `atom` names no atom. Never runs perception.
    pub fn implicit_hydrogens(&self, atom: AtomIndex) -> Option<usize> {
        implicit_hydrogen_count(&self.graph, &self.perception, atom)
    }

    /// Explicit plus implicit hydrogens; `None` when the implicit count is
    /// unresolved or `atom` names no atom.
    pub fn total_hydrogens(&self, atom: AtomIndex) -> Option<usize> {
        Some(self.explicit_hydrogens(atom)? + self.implicit_hydrogens(atom)?)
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

    /// Whether perception found `atom` aromatic; `None` without installed
    /// aromaticity.
    pub fn atom_is_aromatic(&self, atom: AtomIndex) -> Option<bool> {
        self.perception
            .aromaticity()
            .map(|aromaticity| aromaticity.atom_is_aromatic(atom))
    }

    /// Whether perception found `bond` aromatic; `None` without installed
    /// aromaticity.
    pub fn bond_is_aromatic(&self, bond: BondIndex) -> Option<bool> {
        self.perception
            .aromaticity()
            .map(|aromaticity| aromaticity.bond_is_aromatic(bond))
    }

    pub(crate) fn invalidate_cip(&mut self) {
        self.perception.cip = None;
    }

    fn invalidate_aromaticity(&mut self) {
        self.perception.aromaticity = None;
        self.perception.conjugation = None;
        self.perception.resonance = None;
        self.invalidate_cip();
    }

    pub(crate) fn install_valence(
        &mut self,
        model: ValenceModel,
        validation: ValenceValidation,
        inferred_hydrogens: BTreeMap<AtomIndex, u8>,
    ) {
        self.perception.valence = Some(ValencePerception {
            model,
            revision: model.revision(),
            validation,
            inferred_hydrogens,
        });
        self.invalidate_aromaticity();
    }

    /// Overrides one inferred count of a private projection copy, keeping the
    /// installed provenance. A copy without valence takes the permissive
    /// RDKit-like provenance under which projected counts are written.
    pub(crate) fn set_inferred_hydrogens(&mut self, atom: AtomIndex, count: u8) {
        self.perception
            .valence
            .get_or_insert_with(|| ValencePerception {
                model: ValenceModel::RdkitLike,
                revision: ValenceModel::RdkitLike.revision(),
                validation: ValenceValidation::Permissive,
                inferred_hydrogens: BTreeMap::new(),
            })
            .inferred_hydrogens
            .insert(atom, count);
        self.invalidate_aromaticity();
    }

    pub(crate) fn install_ring_membership(&mut self, membership: RingMembership) {
        self.perception.rings = Some(RingPerception {
            membership,
            basis: None,
        });
        self.invalidate_aromaticity();
    }

    pub(crate) fn install_ring_basis(&mut self, membership: RingMembership, basis: RingBasisState) {
        self.perception.rings = Some(RingPerception {
            membership,
            basis: Some(basis),
        });
        self.invalidate_aromaticity();
    }

    pub(crate) fn begin_aromaticity(&mut self, model: AromaticityModel) {
        self.perception.conjugation = None;
        self.perception.resonance = None;
        self.perception.aromaticity = Some(AromaticityPerception {
            model,
            revision: model.revision(),
            atoms: BTreeSet::new(),
            bonds: BTreeSet::new(),
        });
        self.perception.cip = None;
    }

    pub(crate) fn set_atom_aromatic(&mut self, atom: AtomIndex, aromatic: bool) {
        let Some(state) = self.perception.aromaticity.as_mut() else {
            return;
        };
        if aromatic {
            state.atoms.insert(atom);
        } else {
            state.atoms.remove(&atom);
        }
    }

    pub(crate) fn set_bond_aromatic(&mut self, bond: BondIndex, aromatic: bool) {
        let Some(state) = self.perception.aromaticity.as_mut() else {
            return;
        };
        if aromatic {
            state.bonds.insert(bond);
        } else {
            state.bonds.remove(&bond);
        }
    }

    pub(crate) fn install_cip_descriptor(
        &mut self,
        element: StereoElementId,
        descriptor: StereoDescriptor,
    ) {
        self.perception
            .cip
            .get_or_insert_default()
            .cip_descriptors
            .insert(element, descriptor);
    }

    pub(crate) fn replace_cip_perception(
        &mut self,
        state: Option<CipPerception>,
    ) -> Option<CipPerception> {
        std::mem::replace(&mut self.perception.cip, state)
    }

    /// Replaces the whole installed perception, for perception algorithms
    /// that restore it after a failure.
    pub(crate) fn replace_perception(&mut self, perception: Perception) -> Perception {
        std::mem::replace(&mut self.perception, perception)
    }
}

crate::topology::reads::graph_reads!(Topology);

/// [`Topology::explicit_hydrogens`] for a published or draft graph.
pub(crate) fn explicit_hydrogen_count<L: SlotLiveness>(
    graph: &Graph<L>,
    atom: AtomIndex,
) -> Option<usize> {
    Some(
        graph
            .incident_bonds(atom)?
            .filter(|(_, bond)| {
                // Valence counts neither bond, so neither does the count.
                !matches!(bond.order, BondOrder::Zero | BondOrder::Dative)
                    && graph
                        .atom(bond.other_atom(atom))
                        .expect("bonds join live atoms")
                        .element
                        .atomic_number()
                        == 1
            })
            .count(),
    )
}

/// [`Topology::implicit_hydrogens`] for a published or draft graph and its
/// perception.
pub(crate) fn implicit_hydrogen_count<L: SlotLiveness>(
    graph: &Graph<L>,
    perception: &Perception,
    atom: AtomIndex,
) -> Option<usize> {
    graph.atom(atom)?.hydrogens.resolve(
        perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(atom)),
    )
}
