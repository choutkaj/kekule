//! The section installers perception steps call, and the reads of perceived
//! state that need the topology it describes.
use std::collections::{BTreeMap, BTreeSet};

use super::{
    AromaticityModel, AromaticityPerception, CipPerception, Perception, RingBasisState,
    RingMembership, RingPerception, ValenceModel, ValencePerception, ValenceValidation,
};
use crate::failure::TopologyMismatch;
use crate::molecule::{StereoDescriptor, StereoElementId};
use crate::topology::{implicit_hydrogen_count, AtomIndex, BondIndex, Topology};

impl Perception {
    /// A perception of `topology` with no section installed, for running
    /// perception steps one at a time.
    pub fn empty(topology: &Topology) -> Self {
        Self {
            atom_count: topology.atom_count(),
            bond_count: topology.bond_count(),
            ..Self::default()
        }
    }

    /// Whether this perception was computed for a topology of `topology`'s
    /// atom and bond counts.
    pub fn fits(&self, topology: &Topology) -> bool {
        self.atom_count == topology.atom_count() && self.bond_count == topology.bond_count()
    }

    /// Counts implicit hydrogens of `topology`'s `atom`. Fixed counts need
    /// no perception; for inferred counts, `None` means valence is not
    /// perceived. `None` also when `atom` names no atom.
    pub fn implicit_hydrogens(&self, topology: &Topology, atom: AtomIndex) -> Option<usize> {
        implicit_hydrogen_count(topology.graph(), self, atom)
    }

    /// Explicit plus implicit hydrogens; `None` when the implicit count is
    /// unresolved or `atom` names no atom.
    pub fn total_hydrogens(&self, topology: &Topology, atom: AtomIndex) -> Option<usize> {
        Some(topology.explicit_hydrogens(atom)? + self.implicit_hydrogens(topology, atom)?)
    }

    /// Whether perception found `atom` aromatic; `None` without installed
    /// aromaticity.
    pub fn atom_is_aromatic(&self, atom: AtomIndex) -> Option<bool> {
        self.aromaticity()
            .map(|aromaticity| aromaticity.atom_is_aromatic(atom))
    }

    /// Whether perception found `bond` aromatic; `None` without installed
    /// aromaticity.
    pub fn bond_is_aromatic(&self, bond: BondIndex) -> Option<bool> {
        self.aromaticity()
            .map(|aromaticity| aromaticity.bond_is_aromatic(bond))
    }

    pub(crate) fn invalidate_cip(&mut self) {
        self.cip = None;
    }

    fn invalidate_aromaticity(&mut self) {
        self.aromaticity = None;
        self.conjugation = None;
        self.resonance = None;
        self.invalidate_cip();
    }

    pub(crate) fn install_valence(
        &mut self,
        model: ValenceModel,
        validation: ValenceValidation,
        inferred_hydrogens: BTreeMap<AtomIndex, u8>,
    ) {
        self.valence = Some(ValencePerception {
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
        self.valence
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
        self.rings = Some(RingPerception {
            membership,
            basis: None,
        });
        self.invalidate_aromaticity();
    }

    pub(crate) fn install_ring_basis(&mut self, membership: RingMembership, basis: RingBasisState) {
        self.rings = Some(RingPerception {
            membership,
            basis: Some(basis),
        });
        self.invalidate_aromaticity();
    }

    pub(crate) fn begin_aromaticity(&mut self, model: AromaticityModel) {
        self.conjugation = None;
        self.resonance = None;
        self.aromaticity = Some(AromaticityPerception {
            model,
            revision: model.revision(),
            atoms: BTreeSet::new(),
            bonds: BTreeSet::new(),
        });
        self.cip = None;
    }

    pub(crate) fn set_atom_aromatic(&mut self, atom: AtomIndex, aromatic: bool) {
        let Some(state) = self.aromaticity.as_mut() else {
            return;
        };
        if aromatic {
            state.atoms.insert(atom);
        } else {
            state.atoms.remove(&atom);
        }
    }

    pub(crate) fn set_bond_aromatic(&mut self, bond: BondIndex, aromatic: bool) {
        let Some(state) = self.aromaticity.as_mut() else {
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
        self.cip
            .get_or_insert_default()
            .cip_descriptors
            .insert(element, descriptor);
    }

    pub(crate) fn replace_cip_perception(
        &mut self,
        state: Option<CipPerception>,
    ) -> Option<CipPerception> {
        std::mem::replace(&mut self.cip, state)
    }

    /// The valence and aromaticity of this perception carried to `target`,
    /// a copy of part of the perceived topology whose atoms and bonds `atom`
    /// and `bond` name; derived state that cannot be translated is dropped.
    pub(crate) fn projected(
        &self,
        target: &Topology,
        atom: impl Fn(AtomIndex) -> Option<AtomIndex>,
        bond: impl Fn(BondIndex) -> Option<BondIndex>,
    ) -> Perception {
        let mut projected = Perception::empty(target);
        if let Some(valence) = self.valence() {
            let inferred = valence
                .inferred_hydrogens()
                .filter_map(|(old, count)| Some((atom(old)?, count)))
                .collect();
            projected.install_valence(valence.model(), valence.validation(), inferred);
        }
        projected.project_aromaticity(self, target, atom, bond);
        projected
    }

    /// Installs `original`'s aromatic system on this perception of
    /// `target`, translating atoms and bonds by `atom` and `bond`.
    pub(crate) fn project_aromaticity(
        &mut self,
        original: &Perception,
        target: &Topology,
        atom: impl Fn(AtomIndex) -> Option<AtomIndex>,
        bond: impl Fn(BondIndex) -> Option<BondIndex>,
    ) {
        let Some(aromaticity) = original.aromaticity() else {
            return;
        };
        self.begin_aromaticity(aromaticity.model());
        for kept in aromaticity.atoms().filter_map(&atom) {
            if target.atom(kept).is_some() {
                self.set_atom_aromatic(kept, true);
            }
        }
        for kept in aromaticity.bonds().filter_map(&bond) {
            if target.bond(kept).is_some() {
                self.set_bond_aromatic(kept, true);
            }
        }
    }
}

/// A topology together with a perception of it: what algorithms that read
/// derived chemistry, such as aromaticity, rings, or inferred hydrogens,
/// take. It dereferences to the topology.
///
/// ```
/// use kekule::perception::{Perceived, Perception};
/// use kekule::topology::AtomIndex;
///
/// let phenol = kekule::smiles::to_topology("Oc1ccccc1")?;
/// let perception = Perception::of(&phenol)?;
/// let perceived = Perceived::new(&phenol, &perception)?;
/// assert_eq!(perceived.atom_is_aromatic(AtomIndex::new(1)), Some(true));
/// assert_eq!(perceived.implicit_hydrogens(AtomIndex::new(0)), Some(1));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, Copy)]
pub struct Perceived<'a> {
    topology: &'a Topology,
    perception: &'a Perception,
}

impl<'a> Perceived<'a> {
    /// Pairs `topology` with `perception`.
    ///
    /// # Errors
    ///
    /// [`TopologyMismatch::Perception`] when `perception` was computed for
    /// a topology of other atom or bond counts.
    pub fn new(
        topology: &'a Topology,
        perception: &'a Perception,
    ) -> Result<Self, TopologyMismatch> {
        if perception.fits(topology) {
            Ok(Self {
                topology,
                perception,
            })
        } else {
            Err(TopologyMismatch::Perception)
        }
    }

    /// [`Self::new`] for callers that computed `perception` from `topology`.
    pub(crate) fn unchecked(topology: &'a Topology, perception: &'a Perception) -> Self {
        debug_assert!(perception.fits(topology));
        Self {
            topology,
            perception,
        }
    }

    /// The topology.
    pub const fn topology(self) -> &'a Topology {
        self.topology
    }

    /// The perception.
    pub const fn perception(self) -> &'a Perception {
        self.perception
    }

    /// See [`Perception::implicit_hydrogens`].
    pub fn implicit_hydrogens(self, atom: AtomIndex) -> Option<usize> {
        self.perception.implicit_hydrogens(self.topology, atom)
    }

    /// See [`Perception::total_hydrogens`].
    pub fn total_hydrogens(self, atom: AtomIndex) -> Option<usize> {
        self.perception.total_hydrogens(self.topology, atom)
    }

    /// See [`Perception::atom_is_aromatic`].
    pub fn atom_is_aromatic(self, atom: AtomIndex) -> Option<bool> {
        self.perception.atom_is_aromatic(atom)
    }

    /// See [`Perception::bond_is_aromatic`].
    pub fn bond_is_aromatic(self, bond: BondIndex) -> Option<bool> {
        self.perception.bond_is_aromatic(bond)
    }
}

impl std::ops::Deref for Perceived<'_> {
    type Target = Topology;

    fn deref(&self) -> &Topology {
        self.topology
    }
}
