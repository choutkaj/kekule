//! The section installers perception steps call, and the reads of perceived
//! state that need the topology it describes.
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use super::{
    AromaticityPerception, CipPerception, Perception, PerceptionStep, RingBasisState,
    RingMembership, RingPerception, ValencePerception,
};
use crate::diagnostics::ChemistryError;
use kekule_core::diagnostics::TopologyMismatch;
use kekule_core::molecule::ImplicitHydrogens;
use kekule_core::stereo::{StereoDescriptor, StereoElementId};
use kekule_core::topology::{AtomIndex, BondIndex, Topology};

impl Perception {
    /// A perception of `topology` with no section installed, for running
    /// perception steps one at a time.
    pub fn empty(topology: &Topology) -> Self {
        Self {
            layout: topology.layout_id(),
            atom_count: topology.atom_count(),
            bond_count: topology.bond_count(),
            stated_hydrogens: StatedHydrogens::of(topology),
            valence: None,
            rings: None,
            aromaticity: None,
            conjugation: None,
            resonance: None,
            cip: None,
            default_profile: false,
        }
    }

    /// Whether this perception was computed for `topology`'s layout: for
    /// `topology`, a clone of it, or a snapshot of it that only property
    /// edits changed ([`Topology::shares_layout`]). A topology of equal
    /// content built separately has another layout and does not fit.
    pub fn fits(&self, topology: &Topology) -> bool {
        let fits = self.layout == topology.layout_id();
        debug_assert!(
            !fits
                || (self.atom_count == topology.atom_count()
                    && self.bond_count == topology.bond_count()),
            "a layout has one atom and bond count"
        );
        fits
    }

    /// Fails `step` unless this perception [`fits`](Self::fits) `topology`.
    pub(crate) fn check_fits(
        &self,
        topology: &Topology,
        step: PerceptionStep,
    ) -> Result<(), ChemistryError> {
        if self.fits(topology) {
            Ok(())
        } else {
            Err(step.topology_mismatch(TopologyMismatch::Perception))
        }
    }

    /// The implicit hydrogens of `atom`: its fixed count, which needs no
    /// valence, or the inferred one. `None` when the count is inferred and
    /// valence is not perceived, or when `atom` names no atom.
    pub fn implicit_hydrogens(&self, atom: AtomIndex) -> Option<usize> {
        let stated = self.stated_hydrogens.atom(atom)?;
        stated.implicit.resolve(self.inferred_hydrogens(atom))
    }

    /// Explicit plus implicit hydrogens of `atom`; `None` as
    /// [`Self::implicit_hydrogens`] is.
    pub fn total_hydrogens(&self, atom: AtomIndex) -> Option<usize> {
        let stated = self.stated_hydrogens.atom(atom)?;
        Some(stated.explicit + self.implicit_hydrogens(atom)?)
    }

    fn inferred_hydrogens(&self, atom: AtomIndex) -> Option<u8> {
        self.valence()
            .and_then(|valence| valence.inferred_hydrogen_count(atom))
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

    /// This perception for `copy`, a copy of its topology with the same atoms
    /// and bonds whose stereo alone changed. Every section but CIP, which
    /// reads stereo, still holds.
    pub(crate) fn rebound_to(&self, copy: &Topology) -> Self {
        debug_assert!(
            self.atom_count == copy.atom_count() && self.bond_count == copy.bond_count(),
            "a rebound perception keeps its atoms and bonds"
        );
        let mut rebound = self.clone();
        rebound.layout = copy.layout_id();
        rebound.stated_hydrogens = StatedHydrogens::of(copy);
        rebound.invalidate_cip();
        rebound
    }

    fn invalidate_aromaticity(&mut self) {
        self.default_profile = false;
        self.aromaticity = None;
        self.conjugation = None;
        self.resonance = None;
        self.invalidate_cip();
    }

    pub(crate) fn install_valence(&mut self, inferred_hydrogens: BTreeMap<AtomIndex, u8>) {
        self.default_profile = false;
        self.valence = Some(ValencePerception { inferred_hydrogens });
        self.invalidate_aromaticity();
    }

    /// Overrides one inferred count of a private projection copy, installing
    /// valence when the copy has none.
    pub(crate) fn set_inferred_hydrogens(&mut self, atom: AtomIndex, count: u8) {
        self.default_profile = false;
        self.valence
            .get_or_insert_with(|| ValencePerception {
                inferred_hydrogens: BTreeMap::new(),
            })
            .inferred_hydrogens
            .insert(atom, count);
        self.invalidate_aromaticity();
    }

    pub(crate) fn install_ring_membership(&mut self, membership: RingMembership) {
        self.default_profile = false;
        self.rings = Some(RingPerception {
            membership,
            basis: None,
        });
        self.invalidate_aromaticity();
    }

    pub(crate) fn install_ring_basis(&mut self, membership: RingMembership, basis: RingBasisState) {
        self.default_profile = false;
        self.rings = Some(RingPerception {
            membership,
            basis: Some(basis),
        });
        self.invalidate_aromaticity();
    }

    pub(crate) fn begin_aromaticity(&mut self) {
        self.default_profile = false;
        self.conjugation = None;
        self.resonance = None;
        self.aromaticity = Some(AromaticityPerception {
            atoms: BTreeSet::new(),
            bonds: BTreeSet::new(),
        });
        self.cip = None;
    }

    pub(crate) fn set_atom_aromatic(&mut self, atom: AtomIndex, aromatic: bool) {
        self.default_profile = false;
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
        self.default_profile = false;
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
            projected.install_valence(inferred);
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
        self.begin_aromaticity();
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
/// let phenol = kekule::smiles::read("Oc1ccccc1", &Default::default())?.topology;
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
    /// a topology of another layout ([`Perception::fits`]), even one of equal
    /// content.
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

    /// [`Self::new`] for callers that computed `perception` from `topology`,
    /// or from a copy of it with the same atoms and bonds whose stereo or
    /// hierarchy alone differs, such as one without its unknown stereo.
    #[doc(hidden)]
    pub fn unchecked(topology: &'a Topology, perception: &'a Perception) -> Self {
        debug_assert!(
            perception.atom_count == topology.atom_count()
                && perception.bond_count == topology.bond_count(),
            "the perception describes the topology's atoms and bonds"
        );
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
        implicit_hydrogen_count(self.topology, self.perception, atom)
    }

    /// See [`Perception::total_hydrogens`].
    pub fn total_hydrogens(self, atom: AtomIndex) -> Option<usize> {
        Some(self.topology.explicit_hydrogens(atom)? + self.implicit_hydrogens(atom)?)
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

/// The hydrogens a topology itself states for its atoms, which with the
/// inferred counts of a perception give every hydrogen count without the
/// topology at hand.
#[derive(Debug, Clone)]
pub(crate) struct StatedHydrogens(Arc<[AtomHydrogens]>);

#[derive(Debug, Clone, Copy)]
struct AtomHydrogens {
    explicit: usize,
    implicit: ImplicitHydrogens,
}

impl StatedHydrogens {
    fn of(topology: &Topology) -> Self {
        let atoms = topology.atoms().map(|(id, atom)| AtomHydrogens {
            explicit: topology.explicit_hydrogens(id).unwrap_or(0),
            implicit: atom.hydrogens(),
        });
        Self(atoms.collect())
    }

    fn atom(&self, atom: AtomIndex) -> Option<AtomHydrogens> {
        self.0.get(atom.index()).copied()
    }
}

/// [`Perceived::implicit_hydrogens`], reading fixed counts from `topology`
/// as it is now, so it also serves a draft lent as a topology.
fn implicit_hydrogen_count(
    topology: &Topology,
    perception: &Perception,
    atom: AtomIndex,
) -> Option<usize> {
    topology.atom(atom)?.hydrogens().resolve(
        perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(atom)),
    )
}
