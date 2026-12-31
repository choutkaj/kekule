//! The represented side of hydrogen removal: what a removal reports, which
//! explicit hydrogens can collapse into their parents' implicit counts, and
//! which parents' stereo binds them. These need no perception.
use std::collections::{BTreeMap, BTreeSet};

use crate::diagnostics::EditError;
use crate::molecule::{Atom, BondOrder, ImplicitHydrogens};
use crate::stereo::{
    AlleneStereo, DoubleBondStereo, StereoCarrier, StereoElementId, StereoElementKind,
};
use crate::topology::graph::Graph;
use crate::topology::{AtomIndex, BondIndex, EditMap, Topology, TopologyProperties};

/// Identifies the count representation consumed for an added hydrogen.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AddedHydrogenOrigin {
    /// The implicit hydrogen came from a fixed count.
    Fixed,
    /// The implicit hydrogen came from valence inference.
    Inferred,
}

/// One collapsed hydrogen and its parent, both named as before the removal.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RemovedHydrogen {
    /// The removed hydrogen atom, which no longer exists.
    pub hydrogen: AtomIndex,
    /// The atom whose implicit count absorbed it.
    pub parent: AtomIndex,
}

/// Explains why a graph hydrogen could not be collapsed losslessly.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RetainedHydrogenReason {
    /// The hydrogen carries an isotope label.
    Isotopic,
    /// The hydrogen carries an atom map number.
    Mapped,
    /// The hydrogen carries a formal charge.
    Charged,
    /// The hydrogen carries radical electrons.
    Radical,
    /// The hydrogen itself declares a nonzero implicit hydrogen count.
    EncodedHydrogenCount,
    /// The hydrogen carries atom property data.
    AtomProperties,
    /// The hydrogen has no bonded neighbor.
    NoHeavyAtomNeighbor,
    /// The hydrogen has more than one bonded neighbor.
    MultipleNeighbors,
    /// The hydrogen's only neighbor is another hydrogen.
    HydrogenNeighbor,
    /// The hydrogen's bond is not single.
    NonSingleBond,
    /// The hydrogen's bond carries bond property data.
    BondProperties,
    /// The hydrogen is a stereo carrier that cannot become implicit, or the
    /// caller asked to keep it.
    UnsupportedStereoRole,
}

/// A hydrogen deliberately retained by conservative removal.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RetainedHydrogen {
    /// The retained hydrogen atom, named as before the removal.
    pub hydrogen: AtomIndex,
    /// Why it could not be removed losslessly.
    pub reason: RetainedHydrogenReason,
}

/// Implicit hydrogens chosen for a parent after graph-hydrogen collapse.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct HydrogenCountAdjustment {
    /// The parent atom, named as before the removal.
    pub parent: AtomIndex,
    /// Explicit graph hydrogen neighbors retained on the parent.
    pub explicit_hydrogens: usize,
    /// Complete implicit count after suppression.
    pub implicit_hydrogens: usize,
    /// The parent's resulting declaration. Inference is kept only when it
    /// reproduces the complete implicit count; otherwise the count is fixed.
    pub hydrogens: ImplicitHydrogens,
}

/// What a hydrogen removal did.
///
/// Indices in `removed`, `retained`, and `adjustments` name atoms as they
/// were before the removal. The result has dense indices, so surviving atoms
/// after a removed hydrogen are renumbered, and [`Self::edit_map`] maps every
/// surviving input atom to its index in the transformed topology.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RemoveHydrogensReport {
    /// Every removed hydrogen.
    pub removed: Vec<RemovedHydrogen>,
    /// Every graph hydrogen that was kept, with its reason.
    pub retained: Vec<RetainedHydrogen>,
    /// The new implicit hydrogen declaration of every parent that lost a
    /// graph hydrogen.
    pub adjustments: Vec<HydrogenCountAdjustment>,
    /// Maps every input atom, bond, residue, and chain to its index in the
    /// transformed topology; removed hydrogens and their bonds map to
    /// `None`.
    pub edit_map: EditMap,
}

/// Whether the explicit hydrogen `hydrogen` of `topology` can collapse into
/// its parent's implicit count without losing what it represents: its parent
/// and the bond to it, or the reason it stays.
///
/// # Errors
///
/// [`EditErrorKind::MissingAtom`](crate::diagnostics::EditErrorKind::MissingAtom)
/// when `hydrogen` names no atom of `topology`.
pub fn removable_hydrogen(
    topology: &Topology,
    hydrogen: AtomIndex,
) -> Result<Result<(AtomIndex, BondIndex), RetainedHydrogenReason>, EditError> {
    let atom = topology
        .atom(hydrogen)
        .ok_or_else(|| EditError::missing_atom(hydrogen))?;
    removable_hydrogen_in(topology.graph(), topology.properties(), hydrogen, atom)
}

/// Whether the stereo that names `hydrogen`, bonded to `parent`, still holds
/// once the hydrogens of `candidates` collapse: each element keeps an implicit
/// hydrogen in its place. `implicit` gives an atom's implicit hydrogens
/// before the collapse.
pub fn stereo_hydrogen_is_collapsible(
    topology: &Topology,
    implicit: &dyn Fn(AtomIndex) -> Option<usize>,
    hydrogen: AtomIndex,
    parent: AtomIndex,
    candidates: &BTreeSet<AtomIndex>,
) -> bool {
    stereo_hydrogen_is_collapsible_in(topology.graph(), implicit, hydrogen, parent, candidates)
}

/// The atoms whose stored stereo names one of the hydrogens of `removable`
/// as a carrier.
pub fn stereo_hydrogen_parents(
    topology: &Topology,
    removable: &BTreeSet<AtomIndex>,
) -> BTreeSet<AtomIndex> {
    stereo_hydrogen_parents_in(topology.graph(), removable)
}

pub(crate) fn removable_hydrogen_in(
    molecule: &Graph,
    properties: &TopologyProperties,
    hydrogen: AtomIndex,
    atom: &Atom,
) -> Result<Result<(AtomIndex, BondIndex), RetainedHydrogenReason>, EditError> {
    if atom.isotope.is_some() {
        return Ok(Err(RetainedHydrogenReason::Isotopic));
    }
    if atom.atom_map.is_some() {
        return Ok(Err(RetainedHydrogenReason::Mapped));
    }
    if atom.formal_charge != 0 {
        return Ok(Err(RetainedHydrogenReason::Charged));
    }
    if atom.radical.is_some() {
        return Ok(Err(RetainedHydrogenReason::Radical));
    }
    if atom.hydrogens.represented_count() != 0 {
        return Ok(Err(RetainedHydrogenReason::EncodedHydrogenCount));
    }
    if properties
        .atoms()
        .row_has_data(hydrogen)
        .expect("live atom has a property-table row")
    {
        return Ok(Err(RetainedHydrogenReason::AtomProperties));
    }
    let incident = molecule
        .require_incident_bonds(hydrogen)?
        .collect::<Vec<_>>();
    if incident.is_empty() {
        return Ok(Err(RetainedHydrogenReason::NoHeavyAtomNeighbor));
    }
    if incident.len() != 1 {
        return Ok(Err(RetainedHydrogenReason::MultipleNeighbors));
    }
    let (bond_id, bond) = incident[0];
    let parent = bond.other_atom(hydrogen).expect("the bond joins the atom");
    if molecule.require_atom(parent)?.element.atomic_number() == 1 {
        return Ok(Err(RetainedHydrogenReason::HydrogenNeighbor));
    }
    if bond.order != BondOrder::Single {
        return Ok(Err(RetainedHydrogenReason::NonSingleBond));
    }
    if properties
        .bonds()
        .row_has_data(bond_id)
        .expect("live bond has a property-table row")
    {
        return Ok(Err(RetainedHydrogenReason::BondProperties));
    }
    Ok(Ok((parent, bond_id)))
}

pub(crate) fn stereo_hydrogen_is_collapsible_in(
    molecule: &Graph,
    implicit: &dyn Fn(AtomIndex) -> Option<usize>,
    hydrogen: AtomIndex,
    parent: AtomIndex,
    candidates: &BTreeSet<AtomIndex>,
) -> bool {
    molecule.stereo_elements().all(|(_, element)| match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => {
            if stereo.center == hydrogen {
                return false;
            }
            let referenced = stereo
                .carriers
                .iter()
                .filter(|carrier| matches!(carrier, StereoCarrier::Atom(atom) if *atom == hydrogen))
                .count();
            referenced == 0
                || (referenced == 1
                    && stereo.center == parent
                    && !stereo
                        .carriers
                        .iter()
                        .any(|carrier| matches!(carrier, StereoCarrier::ImplicitHydrogen))
                    && stereo
                        .carriers
                        .iter()
                        .filter(|carrier| {
                            matches!(carrier, StereoCarrier::Atom(atom) if candidates.contains(atom))
                        })
                        .count()
                        == 1)
        }
        StereoElementKind::DoubleBond(DoubleBondStereo {
            left: left_end,
            right: right_end,
            left_carrier,
            right_carrier,
            ..
        })
        | StereoElementKind::Allene(AlleneStereo {
            left: left_end,
            right: right_end,
            left_carrier,
            right_carrier,
            ..
        }) => {
            if *left_end == hydrogen || *right_end == hydrogen {
                return false;
            }
            let left = matches!(left_carrier, StereoCarrier::Atom(atom) if *atom == hydrogen);
            let right = matches!(right_carrier, StereoCarrier::Atom(atom) if *atom == hydrogen);
            match (left, right) {
                (false, false) => true,
                (true, false) => {
                    *left_end == parent
                        && collapses_to_sole_implicit_hydrogen(
                            molecule, implicit, hydrogen, parent, candidates,
                        )
                }
                (false, true) => {
                    *right_end == parent
                        && collapses_to_sole_implicit_hydrogen(
                            molecule, implicit, hydrogen, parent, candidates,
                        )
                }
                (true, true) => false,
            }
        }
        StereoElementKind::Axis(stereo) => !stereo
            .carriers
            .iter()
            .any(|carrier| matches!(carrier, StereoCarrier::Atom(atom) if *atom == hydrogen)),
    })
}

/// An implicit double-bond reference names one hydrogen only while it is the
/// endpoint's sole implicit hydrogen. Collapsing a reference beside another
/// implicit or collapsible hydrogen, as on a terminal `=CH2`, would lose which
/// ligand the assertion names, so that reference stays a graph atom. An
/// unknown count is rejected afterwards as missing valence perception.
fn collapses_to_sole_implicit_hydrogen(
    molecule: &Graph,
    implicit: &dyn Fn(AtomIndex) -> Option<usize>,
    hydrogen: AtomIndex,
    parent: AtomIndex,
    candidates: &BTreeSet<AtomIndex>,
) -> bool {
    matches!(implicit(parent), None | Some(0))
        && molecule.neighbors(parent).is_some_and(|mut neighbors| {
            neighbors.all(|neighbor| neighbor == hydrogen || !candidates.contains(&neighbor))
        })
}

pub(crate) fn stereo_hydrogen_bindings(
    molecule: &Graph,
    removable: &BTreeSet<AtomIndex>,
) -> BTreeMap<AtomIndex, Vec<StereoElementId>> {
    let mut bindings = BTreeMap::<AtomIndex, Vec<StereoElementId>>::new();
    for (id, element) in molecule.stereo_elements() {
        let mut bind = |carrier| {
            if let StereoCarrier::Atom(atom) = carrier {
                if removable.contains(&atom) {
                    bindings.entry(atom).or_default().push(id);
                }
            }
        };
        match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => {
                stereo.carriers.iter().copied().for_each(bind)
            }
            StereoElementKind::DoubleBond(DoubleBondStereo {
                left_carrier,
                right_carrier,
                ..
            })
            | StereoElementKind::Allene(AlleneStereo {
                left_carrier,
                right_carrier,
                ..
            }) => {
                bind(*left_carrier);
                bind(*right_carrier);
            }
            StereoElementKind::Axis(_) => {}
        }
    }
    bindings
}

pub(crate) fn stereo_hydrogen_parents_in(
    molecule: &Graph,
    removable: &BTreeSet<AtomIndex>,
) -> BTreeSet<AtomIndex> {
    let mut parents = BTreeSet::new();
    for (_, element) in molecule.stereo_elements() {
        match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => {
                if stereo.carriers.iter().any(
                    |carrier| matches!(carrier, StereoCarrier::Atom(atom) if removable.contains(atom)),
                ) {
                    parents.insert(stereo.center);
                }
            }
            StereoElementKind::DoubleBond(DoubleBondStereo {
                left,
                right,
                left_carrier,
                right_carrier,
                ..
            })
            | StereoElementKind::Allene(AlleneStereo {
                left,
                right,
                left_carrier,
                right_carrier,
                ..
            }) => {
                for (end, carrier) in [(*left, *left_carrier), (*right, *right_carrier)] {
                    if matches!(carrier, StereoCarrier::Atom(atom) if removable.contains(&atom)) {
                        parents.insert(end);
                    }
                }
            }
            StereoElementKind::Axis(_) => {}
        }
    }
    parents
}
