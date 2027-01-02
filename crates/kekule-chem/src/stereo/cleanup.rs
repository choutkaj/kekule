//! Stereogenic candidate detection and chemical cleanup of represented
//! stereo assertions.
//!
//! # Which sites are candidates
//!
//! These rules decide what [`detect_stereo_candidates`] lists and what
//! [`cleanup_stereo`] keeps.
//!
//! Neutral, closed-shell three-coordinate nitrogen requires three single-bond,
//! non-aromatic ligand directions and either a bridgehead of a small cage
//! (described below), whatever its neighbors (Tröger's base, 2-quinuclidone),
//! or, without a conjugated attachment, the RDKit-like bridgehead criterion on
//! the selected ring set or a three-membered ring. This models inversion
//! eligibility, not kinetic stability. A protonated nitrogen with a hydrogen
//! ligand (`R3NH+`) exchanges it and inverts, so it is a candidate only where
//! its neutral amine would be. A hydrogen ligand is treated identically whether
//! declared, inferred, or represented as an atom. Three-coordinate
//! charged/radical nitrogen remains outside the lone-pair model.
//!
//! Terminal O, S, Se or Te ligands of a P, As, Sb, S, Se or Te center that
//! differ only by a single or double bond, charge 0 or -1, and at most one
//! hydrogen or metal are one ligand, as proton transfer, resonance and ionic
//! metal bonds interchange them: phosphates, phosphonates, phosphinic and
//! sulfinic acids and their anions have no stereocenter there, while
//! phosphorothioates, isotope labels, sulfoxides and sulfinate esters keep
//! theirs.
//!
//! A site is excluded only after proving an orientation-reversing automorphism
//! that preserves other stereo constraints. Unspecified sites are held fixed,
//! including their local orientation, so dependent ring stereo is retained.
//! Bridgeheads of a small cage are the exception: two bridgeheads joined by
//! three bridges, every two of which close a ring of at most eight atoms, or by
//! a bond and two paths closing rings of at most four atoms, invert only
//! together, so testing one leaves the other free, and a proof removes the
//! whole cage. The bridgeheads of quinuclidine, DABCO, norbornane,
//! bicyclo[2.2.2]octane, adamantane and cubane are therefore no candidates;
//! bridgeheads that only a symmetry exchanging them relates (tropane) keep
//! their candidates. Removed sites cease to constrain subsequent rounds.
//! Specified absolute centers can be exchanged only with matching
//! configuration; this distinguishes homomorphic and enantiomorphic ligands.
//! Enhanced groups may be exchanged only as whole groups of the same kind, with
//! a consistent joint inversion. The group containing the tested site remains
//! fixed while testing that site's redundancy. Axial assertions and groups
//! containing unclassified members are conservatively held fixed; these cannot
//! provide a proof based on only part of a relationship. Exhaustion is an
//! error, never evidence of equivalence or stereogenicity.
use crate::diagnostics::ChemistryError;
use crate::perception::Perceived;
use kekule_core::molecule::Bond;
use kekule_core::molecule::BondOrder;
use kekule_core::stereo::has_axis_stereo;
use kekule_core::stereo::CumulatedChain;
use kekule_core::stereo::CumulatedChainCenter;
use kekule_core::stereo::StereoCarrier;
use kekule_core::stereo::StereoElement;
use kekule_core::stereo::StereoElementId;
use kekule_core::stereo::StereoFocus;
use kekule_core::topology::AtomIndex;
use kekule_core::topology::BondIndex;
use kekule_core::topology::{EditMap, Topology};

mod axis_geometry;
mod chemical;
pub(crate) use axis_geometry::atom_is_atropisomeric_sp2_endpoint;
pub(crate) use chemical::{chemical_stereo, ChemicalStereo};
mod edits;
mod eligibility;
pub(crate) mod error;
mod geometry;
mod nitrogen;
pub(super) mod perception;
pub(crate) use perception::StereoSearchOptions;
mod recheck;
pub use recheck::prune_ineligible_stereo;
pub(crate) use recheck::stereo_is_stale;
mod symmetry;
use eligibility::{
    has_repeated_terminal_ligands, tetrahedral_carriers, unclassified_tetrahedral_geometry,
};
#[doc(hidden)]
pub use geometry::tetrahedral_orientation_from_points;
pub(crate) use geometry::{
    allene_orientation_at, axis_orientation_in, coordinates_are_planar, double_bond_orientation_at,
};
#[doc(hidden)]
pub use geometry::{coordinates_contradict, tetrahedral_orientation_at};
#[cfg(feature = "test-support")]
#[doc(hidden)]
pub use perception::identity_plan;
pub(crate) use perception::prepared as perceived_for_stereo;
use perception::prepared;
pub use perception::{
    cleanup_stereo, cleanup_stereo_with, detect_stereo_candidates, detect_stereo_candidates_with,
    plan_stereo_cleanup, StereoCleanupReport, StereoDetectionOptions,
};

/// A stereogenic site found by [`detect_stereo_candidates`], with the
/// carriers a stereo element at that site would use.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum StereoCandidate {
    /// A tetrahedral stereocenter.
    Tetrahedral {
        /// The center atom.
        center: AtomIndex,
        /// The center's ligand carriers, including implicit hydrogens and
        /// lone pairs.
        carriers: Vec<StereoCarrier>,
    },
    /// A stereogenic double bond, or an odd cumulene with cis/trans
    /// stereo, named by its middle bond.
    DoubleBond {
        /// The double bond, or the cumulene's middle bond.
        bond: BondIndex,
        /// The bond's first endpoint, or the cumulene's first end.
        left: AtomIndex,
        /// The bond's second endpoint, or the cumulene's second end.
        right: AtomIndex,
        /// One or two carriers on `left`, outside the double bond or chain.
        left_carriers: Vec<StereoCarrier>,
        /// One or two carriers on `right`, outside the double bond or chain.
        right_carriers: Vec<StereoCarrier>,
    },
    /// A stereogenic allene or longer even cumulene, an axis named by the
    /// middle atom of its chain.
    Allene {
        /// The middle atom of the cumulated chain.
        center: AtomIndex,
        /// The chain's first end.
        left: AtomIndex,
        /// The chain's second end.
        right: AtomIndex,
        /// The two carriers on `left`, outside the chain.
        left_carriers: Vec<StereoCarrier>,
        /// The two carriers on `right`, outside the chain.
        right_carriers: Vec<StereoCarrier>,
    },
}

fn tetrahedral_candidates(mol: Perceived<'_>) -> Vec<StereoCandidate> {
    (mol.atom_indices())
        .filter_map(|center| tetrahedral_candidate(mol, center))
        .collect()
}

/// The tetrahedral candidate at `center` before symmetry analysis, as
/// [`tetrahedral_candidates`] lists it.
fn tetrahedral_candidate(mol: Perceived<'_>, center: AtomIndex) -> Option<StereoCandidate> {
    let atom_carriers = tetrahedral_carriers(mol, center)?;
    if has_repeated_terminal_ligands(mol, center, &atom_carriers)
        || nitrogen::exchanges_hydrogen(mol, center, &atom_carriers)
    {
        return None;
    }
    Some(StereoCandidate::Tetrahedral {
        center,
        carriers: atom_carriers,
    })
}

/// The cumulenes with stereo before symmetry analysis: odd ones as
/// double-bond candidates in the order of their middle bonds, then
/// allenes in the order of their chains' lowest bonds. See [`cumulene_candidate`].
fn cumulene_candidates(mol: Perceived<'_>) -> Vec<StereoCandidate> {
    let mut odd = Vec::new();
    let mut even = Vec::new();
    for (bond_id, bond) in mol.bonds() {
        if bond.order() != BondOrder::Double
            || !(mol.is_cumulated_interior(bond.a()) || mol.is_cumulated_interior(bond.b()))
        {
            continue;
        }
        let Some(chain) = mol.cumulated_chain(bond_id) else {
            continue;
        };
        // Each chain once: at its lowest bond.
        if chain.bonds().iter().min() != Some(&bond_id) {
            continue;
        }
        match cumulene_candidate(mol, &chain) {
            Some(candidate @ StereoCandidate::DoubleBond { .. }) => odd.push(candidate),
            Some(candidate) => even.push(candidate),
            None => {}
        }
    }
    odd.sort_by_key(|candidate| match candidate {
        StereoCandidate::DoubleBond { bond, .. } => *bond,
        _ => unreachable!("odd cumulenes are double-bond candidates"),
    });
    odd.extend(even);
    odd
}

/// How many atoms a ring through an odd cumulene needs beyond the chain's
/// own for the cumulene to have E/Z: 14 for a butatriene.
const ODD_CUMULENE_RING_MARGIN: usize = 10;

/// The candidate a cumulated chain of at least two double bonds gives before
/// symmetry analysis: carbon chain atoms without hydrogens, charge or radical
/// electrons, no chain bond aromatic or in a ring smaller than eight atoms (an
/// allene) or than the chain's atoms plus [`ODD_CUMULENE_RING_MARGIN`] (an odd
/// cumulene), and exactly two substituents at each end (an implicit hydrogen
/// counts), neither end bearing two identical terminal ligands. An odd cumulene
/// is a double-bond candidate named by its middle bond, an even one an allene
/// named by its middle atom.
pub(crate) fn cumulene_candidate(
    mol: Perceived<'_>,
    chain: &CumulatedChain,
) -> Option<StereoCandidate> {
    let (atoms, bonds) = (chain.atoms(), chain.bonds());
    if bonds.len() < 2 {
        return None;
    }
    let interior_supported = atoms[1..bonds.len()].iter().all(|&atom| {
        mol.atom(atom).is_some_and(|value| {
            value.element().atomic_number() == 6
                && value.formal_charge() == 0
                && value.radical().is_none()
                && atom_hydrogen_count(mol, atom) == 0
        })
    });
    if !interior_supported {
        return None;
    }
    let aromaticity = mol.perception().aromaticity();
    // A ring holds an allene's ends at right angles from eight atoms on, as
    // cycloocta-1,2-diene shows. An odd cumulene's E form must bridge the
    // opposite sides of its straight chain; below the chain's atoms plus
    // ten, rings are taken to hold only the Z form.
    let smallest_ring = match chain.center() {
        CumulatedChainCenter::Bond(_) => atoms.len() + ODD_CUMULENE_RING_MARGIN,
        CumulatedChainCenter::Atom(_) => 8,
    };
    for &bond in bonds {
        if aromaticity.is_some_and(|aromaticity| aromaticity.bond_is_aromatic(bond))
            || crate::perception::rings::bond_in_ring_smaller_than(&mol, bond, smallest_ring)
        {
            return None;
        }
    }
    let first_bond = bonds[0];
    let [(left, _), (right, _)] = chain.ends();
    let carriers = |end: AtomIndex, other: AtomIndex| {
        let carriers = double_bond_endpoint_carriers(mol, end, other, first_bond);
        let neighbors = mol
            .neighbors(end)
            .map_or(usize::MAX, |neighbors| neighbors.count());
        (carriers.len() == 2
            && neighbors <= 3
            && !has_repeated_terminal_ligands(mol, end, &carriers))
        .then_some(carriers)
    };
    let left_carriers = carriers(left, right)?;
    let right_carriers = carriers(right, left)?;
    Some(match chain.center() {
        CumulatedChainCenter::Bond(bond) => StereoCandidate::DoubleBond {
            bond,
            left,
            right,
            left_carriers,
            right_carriers,
        },
        CumulatedChainCenter::Atom(center) => StereoCandidate::Allene {
            center,
            left,
            right,
            left_carriers,
            right_carriers,
        },
    })
}

fn double_bond_candidates(mol: Perceived<'_>) -> Vec<StereoCandidate> {
    let mut candidates = Vec::new();
    for (bond_id, bond) in mol.bonds() {
        if !double_bond_geometry_is_supported(&mol, bond_id, bond)
            || mol
                .perception()
                .aromaticity()
                .map(|aromaticity| aromaticity.bond_is_aromatic(bond_id))
                == Some(true)
        {
            continue;
        }
        let left = bond.a();
        let right = bond.b();
        let left_carriers = double_bond_endpoint_carriers(mol, left, right, bond_id);
        let right_carriers = double_bond_endpoint_carriers(mol, right, left, bond_id);
        if (1..=2).contains(&left_carriers.len())
            && (1..=2).contains(&right_carriers.len())
            && !has_repeated_terminal_ligands(mol, left, &left_carriers)
            && !has_repeated_terminal_ligands(mol, right, &right_carriers)
        {
            candidates.push(StereoCandidate::DoubleBond {
                bond: bond_id,
                left,
                right,
                left_carriers,
                right_carriers,
            });
        }
    }
    candidates
}

/// Double bonds that are stereo candidates before graph-symmetry analysis:
/// supported geometry, not aromatic, and one or two carriers at each endpoint,
/// neither endpoint bearing two identical terminal ligands. Unlike the full
/// candidate set, this does not depend on the molecule's stereo elements.
#[doc(hidden)]
pub fn locally_eligible_double_bonds(
    mol: &Topology,
) -> Result<std::collections::BTreeSet<BondIndex>, ChemistryError> {
    let perception = prepared(mol)?;
    let perceived = Perceived::unchecked(mol, &perception);
    Ok(double_bond_candidates(perceived)
        .into_iter()
        .chain(cumulene_candidates(perceived))
        .filter_map(|candidate| match candidate {
            StereoCandidate::DoubleBond { bond, .. } => Some(bond),
            StereoCandidate::Tetrahedral { .. } | StereoCandidate::Allene { .. } => None,
        })
        .collect())
}

/// Shared represented-graph geometry bounds for source decoding and perception.
/// Ring size is graph-theoretic and independent of the selected ring basis.
/// A heteroatom endpoint does not by itself exclude cis/trans stereochemistry.
pub(crate) fn double_bond_geometry_is_supported(
    mol: &Topology,
    bond_id: BondIndex,
    bond: &Bond,
) -> bool {
    bond.order() == BondOrder::Double
        && [bond.a(), bond.b()].into_iter().all(|endpoint| {
            mol.neighbors(endpoint)
                .map(|neighbors| neighbors.count() <= 3)
                .unwrap_or(false)
        })
        && !crate::perception::rings::bond_in_ring_smaller_than(mol, bond_id, 8)
}

pub(crate) fn double_bond_endpoint_carriers(
    mol: Perceived<'_>,
    endpoint: AtomIndex,
    other_endpoint: AtomIndex,
    focus_bond: BondIndex,
) -> Vec<StereoCarrier> {
    let mut carriers = Vec::new();
    if let Some(incident) = mol.incident_bonds(endpoint) {
        for (bond_id, bond) in incident {
            if bond_id == focus_bond || bond.order() != BondOrder::Single {
                continue;
            }
            let other = bond.other_atom(endpoint).expect("the bond joins the atom");
            if other != other_endpoint {
                carriers.push(StereoCarrier::Atom(other));
            }
        }
    }
    carriers.sort_by_key(|carrier| carrier.canonical_order_key());
    if atom_hydrogen_count(mol, endpoint) == 1 {
        carriers.push(StereoCarrier::ImplicitHydrogen);
    }
    carriers
}

pub(crate) fn atom_axis_carriers(
    mol: &Topology,
    endpoint: AtomIndex,
    axis: BondIndex,
) -> Option<Vec<AtomIndex>> {
    let mut carriers = Vec::new();
    for (bond_id, bond) in mol.incident_bonds(endpoint)? {
        if bond_id != axis {
            carriers.push(bond.other_atom(endpoint).expect("the bond joins the atom"));
        }
    }
    carriers.sort();
    Some(carriers)
}

/// The unasserted single bonds between two atropisomeric sp2 endpoints with
/// two substituents each whose axis is stereogenic, in bond order, shaped as
/// double-bond candidates. An end whose two substituents are equivalent, as
/// the ortho carbons of an unsubstituted phenyl are, makes no axis: the
/// symmetry analysis of the other candidates decides it.
pub(crate) fn stereogenic_axes(
    mol: Perceived<'_>,
    options: StereoSearchOptions,
) -> Result<Vec<StereoCandidate>, ChemistryError> {
    let axes = mol
        .bonds()
        .filter(|&(axis, _)| !has_axis_stereo(&mol, axis))
        .filter_map(|(axis, _)| axis_candidate(mol, axis))
        .collect();
    stereogenic_axis_candidates(mol, axes, options)
}

/// The axis `axis` as a candidate before symmetry analysis, written as a
/// double-bond candidate on the single bond: both ends trigonal
/// ([`atom_is_atropisomeric_sp2_endpoint`]) with two atom substituents
/// besides the axis.
pub(crate) fn axis_candidate(mol: Perceived<'_>, axis: BondIndex) -> Option<StereoCandidate> {
    let bond = mol.bond(axis)?;
    if bond.order() != BondOrder::Single {
        return None;
    }
    let (left, right) = bond.endpoints();
    if !atom_is_atropisomeric_sp2_endpoint(&mol, left, atom_hydrogen_count(mol, left))
        || !atom_is_atropisomeric_sp2_endpoint(&mol, right, atom_hydrogen_count(mol, right))
    {
        return None;
    }
    let left_carriers = atom_axis_carriers(&mol, left, axis)?;
    let right_carriers = atom_axis_carriers(&mol, right, axis)?;
    if left_carriers.len() != 2 || right_carriers.len() != 2 {
        return None;
    }
    Some(StereoCandidate::DoubleBond {
        bond: axis,
        left,
        right,
        left_carriers: left_carriers.into_iter().map(StereoCarrier::Atom).collect(),
        right_carriers: right_carriers
            .into_iter()
            .map(StereoCarrier::Atom)
            .collect(),
    })
}

/// The axis candidates `axes` ([`axis_candidate`]) the full symmetry
/// analysis keeps, analyzed with every other candidate of `mol`.
pub(crate) fn stereogenic_axis_candidates(
    mol: Perceived<'_>,
    axes: Vec<StereoCandidate>,
    options: StereoSearchOptions,
) -> Result<Vec<StereoCandidate>, ChemistryError> {
    if axes.is_empty() {
        return Ok(axes);
    }
    let mut sites = tetrahedral_candidates(mol);
    sites.extend(double_bond_candidates(mol));
    sites.extend(cumulene_candidates(mol));
    sites.extend(axes);
    Ok(symmetry::filter(mol, sites, options)?
        .into_iter()
        .filter(|candidate| {
            matches!(candidate, StereoCandidate::DoubleBond { bond, .. }
                if mol.bond(*bond).is_some_and(|bond| bond.order() == BondOrder::Single))
        })
        .collect())
}

/// Whether a nitrogen's lone pair is a tetrahedral stereo carrier under the
/// shared eligibility model (a three-membered ring or a bridgehead), so source
/// annotations decode the same nitrogen centers that coordinate inference
/// finds. It is read from a perceived copy of the graph; a graph outside the
/// valence model has no such nitrogen.
pub(crate) fn nitrogen_lone_pair_is_stereogenic(mol: &Topology, center: AtomIndex) -> bool {
    if mol
        .atom(center)
        .is_none_or(|atom| atom.element().symbol() != "N")
    {
        return false;
    }
    prepared(mol).is_ok_and(|perception| {
        nitrogen::lone_pair_is_stereogenic(Perceived::unchecked(mol, &perception), center)
    })
}

/// Whether a tetrahedral nitrogen center loses its configuration by
/// hydrogen exchange: a protonated amine (`R3NH+`) whose neutral amine
/// inverts, under the model of [`nitrogen_lone_pair_is_stereogenic`]. Source
/// annotations then assert no configuration there, as coordinate inference
/// finds none. A graph that cannot be perceived keeps its assertion.
pub(crate) fn nitrogen_exchanges_hydrogen(
    mol: &Topology,
    center: AtomIndex,
    carriers: &[StereoCarrier],
) -> bool {
    if mol
        .atom(center)
        .is_none_or(|atom| atom.element().symbol() != "N" || atom.formal_charge() != 1)
    {
        return false;
    }
    prepared(mol).is_ok_and(|perception| {
        nitrogen::exchanges_hydrogen(Perceived::unchecked(mol, &perception), center, carriers)
    })
}

/// Each stereo element of `source` that survives an edit with `map` into
/// `published`, with the element of `published` on its focus, in source
/// order.
pub(crate) fn mapped_stereo_elements<'a>(
    source: impl Iterator<Item = (StereoElementId, &'a StereoElement)>,
    map: &EditMap,
    published: &Topology,
) -> Vec<(StereoElementId, StereoElementId)> {
    let by_focus = published
        .stereo_elements()
        .map(|(id, element)| (element.kind.focus(), id))
        .collect::<std::collections::BTreeMap<_, _>>();
    source
        .filter_map(|(id, element)| {
            let focus = match element.kind.focus() {
                StereoFocus::Atom(atom) => StereoFocus::Atom(map.atom(atom)?),
                StereoFocus::Bond(bond) => StereoFocus::Bond(map.bond(bond)?),
            };
            Some((id, *by_focus.get(&focus)?))
        })
        .collect()
}

pub(crate) fn atom_hydrogen_count(mol: Perceived<'_>, atom: AtomIndex) -> u8 {
    let count = mol.implicit_hydrogens(atom).unwrap_or(0);
    // Stereo eligibility only needs small ligand counts. Preserve the existing
    // saturation for oversized expert-supplied perception assignments.
    u8::try_from(count).unwrap_or(u8::MAX)
}
