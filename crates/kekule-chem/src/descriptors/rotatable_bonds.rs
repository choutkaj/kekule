use super::input::{DescriptorInput, Scope};
use crate::diagnostics::ChemistryError;
use crate::perception::Perceived;
use crate::perception::Perception;
use std::collections::{BTreeMap, BTreeSet};

use crate::perception::PerceptionStep;
use kekule_core::molecule::{Bond, BondOrder, Element, ImplicitHydrogens};
use kekule_core::topology::Topology;
use kekule_core::topology::{AtomIndex, BondIndex};

use crate::perception::rings::compute_ring_membership;

const HYDROGEN: u8 = 1;
const CARBON: u8 = 6;
const NITROGEN: u8 = 7;
const OXYGEN: u8 = 8;
const FLUORINE: u8 = 9;
const SULFUR: u8 = 16;
const CHLORINE: u8 = 17;
const BROMINE: u8 = 35;

/// Options controlling which represented single bonds are returned, and the
/// perception resonance exclusions read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RotatableBondOptions<'a> {
    /// Includes bonds whose endpoint has no other covalently connected
    /// non-hydrogen neighbor.
    pub include_terminal_bonds: bool,
    /// Includes resonance-restricted linkages such as amides and esters.
    pub include_resonance_restricted_bonds: bool,
    /// Includes axes involving symmetric groups such as trihalomethyl and
    /// tert-butyl-like centers.
    pub include_symmetric_bonds: bool,
    /// Includes represented single bonds that are members of graph cycles.
    pub include_ring_bonds: bool,
    /// The perception resonance exclusions read, which a caller that already
    /// perceived the topology passes to skip perceiving it again. It is read
    /// as given, so its models and valence validation decide the exclusions.
    /// One without valence, aromaticity or a complete ring set is not read:
    /// the topology is perceived as without one.
    pub perception: Option<&'a Perception>,
}

impl RotatableBondOptions<'_> {
    const fn without_perception(self) -> RotatableBondOptions<'static> {
        RotatableBondOptions {
            include_terminal_bonds: self.include_terminal_bonds,
            include_resonance_restricted_bonds: self.include_resonance_restricted_bonds,
            include_symmetric_bonds: self.include_symmetric_bonds,
            include_ring_bonds: self.include_ring_bonds,
            perception: None,
        }
    }
}

impl RotatableBondOptions<'_> {
    /// RDKit's strict rotatable-bond descriptor version 3.2.0, adapted to
    /// ignore graph hydrogens when evaluating terminal and symmetric groups.
    /// Resonance exclusions use the default RDKit-like aromaticity perception.
    pub const STRICT: Self = Self {
        include_terminal_bonds: false,
        include_resonance_restricted_bonds: false,
        include_symmetric_bonds: false,
        include_ring_bonds: false,
        perception: None,
    };

    /// A permissive selection of all supported represented single-bond axes.
    ///
    /// This enables every optional category, including ring and terminal
    /// bonds. Unsupported bond orders, hydrogen axes, and axes adjacent to a
    /// triple bond remain excluded.
    pub const GENERAL: Self = Self {
        include_terminal_bonds: true,
        include_resonance_restricted_bonds: true,
        include_symmetric_bonds: true,
        include_ring_bonds: true,
        perception: None,
    };
}

impl Default for RotatableBondOptions<'_> {
    fn default() -> Self {
        Self::STRICT
    }
}

/// A detached snapshot of the rotatable bonds detected in one molecule.
///
/// Bond identifiers remain in ascending stable-ID order. The snapshot is not
/// updated when its source molecule changes and should be recomputed after any
/// chemistry or topology mutation.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RotatableBondSet {
    options: RotatableBondOptions<'static>,
    bonds: Vec<BondIndex>,
}

impl RotatableBondSet {
    /// Returns the options used to produce this snapshot, without their
    /// perception.
    pub const fn options(&self) -> RotatableBondOptions<'static> {
        self.options
    }

    /// Returns detected bonds in ascending stable-ID order.
    pub fn bond_indices(&self) -> &[BondIndex] {
        &self.bonds
    }

    /// Returns whether the snapshot contains a bond identifier.
    pub fn contains(&self, bond: BondIndex) -> bool {
        self.bonds.binary_search(&bond).is_ok()
    }

    /// Returns the number of detected rotatable bonds.
    pub const fn len(&self) -> usize {
        self.bonds.len()
    }

    /// Returns whether no rotatable bonds were detected.
    pub const fn is_empty(&self) -> bool {
        self.bonds.is_empty()
    }
}

/// Detects the rotatable bonds of a topology or one of its molecules
/// ([`DescriptorInput`]), the configurable represented single-bond axes of
/// canonical chemistry, without mutating the molecule or installing perception.
///
/// Resonance exclusions read [`RotatableBondOptions::perception`], or compute
/// the default perception profile, with strict valence validation.
/// Disabling them requires only graph ring membership and runs no chemical
/// perception.
///
/// ```
/// use kekule::descriptors::{rotatable_bonds, rotatable_bonds_with, RotatableBondOptions};
/// use kekule::perception::Perception;
///
/// // Ethyl acetate: the ester C-O bond is resonance restricted.
/// let topology = kekule::smiles::read("CC(=O)OCC")?;
/// let perception = Perception::perceive(&topology)?;
/// let options = RotatableBondOptions {
///     perception: Some(&perception),
///     ..RotatableBondOptions::default()
/// };
/// assert_eq!(
///     rotatable_bonds_with(&topology, &options)?,
///     rotatable_bonds(&topology)?,
/// );
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// [`ChemistryErrorKind::TopologyMismatch`](crate::diagnostics::ChemistryErrorKind::TopologyMismatch)
/// when the options' perception was computed for another topology layout,
/// and, when resonance exclusions apply without a complete perception, the
/// [`ChemistryError`](crate::diagnostics::ChemistryError) of strict valence validation or of the default
/// perception profile.
pub fn rotatable_bonds<'a>(
    input: impl DescriptorInput<'a>,
) -> Result<RotatableBondSet, ChemistryError> {
    rotatable_bonds_with(input, &Default::default())
}

/// [`rotatable_bonds()`] under `options`.
///
/// # Errors
///
/// As [`rotatable_bonds()`].
pub fn rotatable_bonds_with<'a>(
    input: impl DescriptorInput<'a>,
    options: &RotatableBondOptions<'_>,
) -> Result<RotatableBondSet, ChemistryError> {
    let scope = Scope::of(input);
    let topology = scope.topology;
    let options = *options;
    if let Some(perception) = options.perception {
        perception.check_fits(topology, PerceptionStep::Valence)?;
    }
    // Resonance exclusions read the default profile; without them only ring
    // membership is needed.
    let complete = options.perception.filter(|perception| {
        perception.valence().is_some()
            && perception.aromaticity().is_some()
            && crate::perception::complete_ring_set(perception).is_some()
    });
    let computed;
    let perception = match complete {
        _ if options.include_resonance_restricted_bonds => {
            computed = Perception::empty(topology);
            &computed
        }
        Some(perception) => perception,
        None => {
            computed = Perception::perceive(topology)?;
            &computed
        }
    };
    let molecule = Perceived::unchecked(topology, perception);
    let computed_membership;
    let ring_membership = match molecule
        .perception()
        .rings()
        .map(|rings| rings.membership())
    {
        Some(membership) => membership,
        None => {
            computed_membership = compute_ring_membership(&molecule);
            &computed_membership
        }
    };
    let profiles = atom_profiles(molecule, ring_membership, options);
    let bonds = molecule
        .bonds()
        .filter(|&(bond_id, _)| scope.contains_bond(bond_id))
        .filter_map(|(bond_id, bond)| {
            let rotatable = rotatable_bond(bond_id, bond, ring_membership, &profiles, options);
            rotatable.then_some(bond_id)
        })
        .collect();

    Ok(RotatableBondSet {
        options: options.without_perception(),
        bonds,
    })
}

#[derive(Debug, Clone, Copy, Default)]
struct AtomProfile {
    is_hydrogen: bool,
    heavy_degree: usize,
    incident_triple: bool,
    trihalomethyl_center: bool,
    tert_butyl_like_center: bool,
    resonance_restricted: bool,
}

fn rotatable_bond(
    bond_id: BondIndex,
    bond: &Bond,
    ring_membership: &crate::perception::RingMembership,
    profiles: &BTreeMap<AtomIndex, AtomProfile>,
    options: RotatableBondOptions<'_>,
) -> bool {
    if bond.order() != BondOrder::Single
        || (!options.include_ring_bonds && ring_membership.bond_in_ring(bond_id))
    {
        return false;
    }
    let (left, right) = bond.endpoints();
    endpoint_is_eligible(left, profiles, options)
        && endpoint_is_eligible(right, profiles, options)
        // RDKit 3.2.0 puts the recursive resonance exclusions on only one
        // side of its query. A match can orient either endpoint to that side,
        // so the bond disappears only when both endpoints are excluded.
        && (options.include_resonance_restricted_bonds
            || !(endpoint_is_resonance_restricted(left, profiles)
                && endpoint_is_resonance_restricted(right, profiles)))
}

fn endpoint_is_eligible(
    atom: AtomIndex,
    profiles: &BTreeMap<AtomIndex, AtomProfile>,
    options: RotatableBondOptions<'_>,
) -> bool {
    profiles.get(&atom).is_some_and(|profile| {
        !profile.is_hydrogen
            && (options.include_terminal_bonds || profile.heavy_degree > 1)
            && !profile.incident_triple
            && (options.include_symmetric_bonds
                || (!profile.trihalomethyl_center && !profile.tert_butyl_like_center))
    })
}

fn endpoint_is_resonance_restricted(
    atom: AtomIndex,
    profiles: &BTreeMap<AtomIndex, AtomProfile>,
) -> bool {
    profiles
        .get(&atom)
        .is_some_and(|profile| profile.resonance_restricted)
}

fn atom_profiles(
    molecule: Perceived<'_>,
    ring_membership: &crate::perception::RingMembership,
    options: RotatableBondOptions<'_>,
) -> BTreeMap<AtomIndex, AtomProfile> {
    let mut profiles = molecule
        .atom_indices()
        .map(|atom| {
            let mut profile = AtomProfile {
                is_hydrogen: molecule
                    .atom(atom)
                    .is_some_and(|atom| atom.element().atomic_number() == HYDROGEN),
                ..AtomProfile::default()
            };
            for (_, bond) in molecule
                .incident_bonds(atom)
                .expect("live atoms have valid adjacency")
            {
                if !is_ordinary_covalent(bond.order()) {
                    continue;
                }
                let neighbor = bond.other_atom(atom).expect("the bond joins the atom");
                if molecule
                    .atom(neighbor)
                    .is_some_and(|neighbor| neighbor.element().atomic_number() != HYDROGEN)
                {
                    profile.heavy_degree += 1;
                }
                profile.incident_triple |= bond.order() == BondOrder::Triple;
            }
            (atom, profile)
        })
        .collect::<BTreeMap<_, _>>();

    for atom in molecule.atom_indices() {
        let Some(value) = molecule.atom(atom) else {
            continue;
        };
        if value.element().atomic_number() != CARBON {
            continue;
        }
        let trihalomethyl_center = is_trihalomethyl_center(&molecule, atom);
        let tert_butyl_like_center = molecule
            .incident_bonds(atom)
            .expect("live atoms have valid adjacency")
            .filter(|(_, bond)| bond.order() == BondOrder::Single)
            .map(|(_, bond)| bond.other_atom(atom).expect("the bond joins the atom"))
            .filter(|neighbor| is_methyl_like(&molecule, *neighbor, &profiles))
            .take(3)
            .count()
            == 3;
        if let Some(profile) = profiles.get_mut(&atom) {
            profile.trihalomethyl_center = trihalomethyl_center;
            profile.tert_butyl_like_center = tert_butyl_like_center;
        }
    }
    if !options.include_resonance_restricted_bonds {
        for atom in resonance_restricted_atoms(
            molecule,
            ring_membership,
            &profiles,
            options.include_ring_bonds,
        ) {
            if let Some(profile) = profiles.get_mut(&atom) {
                profile.resonance_restricted = true;
            }
        }
    }
    profiles
}

fn is_trihalomethyl_center(molecule: &Topology, atom: AtomIndex) -> bool {
    let mut fluorine = 0usize;
    let mut chlorine = 0usize;
    let mut bromine = 0usize;
    for (_, bond) in molecule
        .incident_bonds(atom)
        .expect("live atoms have valid adjacency")
    {
        if bond.order() != BondOrder::Single {
            continue;
        }
        let Some(neighbor) = molecule.atom(bond.other_atom(atom).expect("the bond joins the atom"))
        else {
            continue;
        };
        match neighbor.element().atomic_number() {
            FLUORINE => fluorine += 1,
            CHLORINE => chlorine += 1,
            BROMINE => bromine += 1,
            _ => {}
        }
    }
    fluorine >= 3 || chlorine >= 3 || bromine >= 3
}

fn is_methyl_like(
    molecule: &Topology,
    atom_id: AtomIndex,
    profiles: &BTreeMap<AtomIndex, AtomProfile>,
) -> bool {
    let Some(atom) = molecule.atom(atom_id) else {
        return false;
    };
    if atom.element().atomic_number() != CARBON
        || atom.formal_charge() != 0
        || atom.radical().is_some()
        || profiles
            .get(&atom_id)
            .is_none_or(|profile| profile.heavy_degree != 1 || profile.incident_triple)
    {
        return false;
    }

    let mut heavy_single_bonds = 0usize;
    let mut graph_hydrogens = 0usize;
    for (_, bond) in molecule
        .incident_bonds(atom_id)
        .expect("live atoms have valid adjacency")
    {
        if !is_ordinary_covalent(bond.order()) {
            continue;
        }
        let Some(neighbor) =
            molecule.atom(bond.other_atom(atom_id).expect("the bond joins the atom"))
        else {
            continue;
        };
        if neighbor.element().atomic_number() == HYDROGEN {
            if bond.order() != BondOrder::Single {
                return false;
            }
            graph_hydrogens += 1;
        } else if bond.order() == BondOrder::Single {
            heavy_single_bonds += 1;
        } else {
            return false;
        }
    }
    if heavy_single_bonds != 1 {
        return false;
    }

    match atom.hydrogens() {
        ImplicitHydrogens::Inferred => graph_hydrogens <= 3,
        ImplicitHydrogens::Fixed(count) => graph_hydrogens.saturating_add(usize::from(count)) == 3,
    }
}

fn resonance_restricted_atoms(
    molecule: Perceived<'_>,
    ring_membership: &crate::perception::RingMembership,
    profiles: &BTreeMap<AtomIndex, AtomProfile>,
    include_ring_bonds: bool,
) -> BTreeSet<AtomIndex> {
    let mut restricted = BTreeSet::new();
    for center in molecule.atom_indices() {
        let Some(center_atom) = molecule.atom(center) else {
            continue;
        };
        if center_atom.element().atomic_number() != CARBON
            || molecule
                .perception()
                .aromaticity()
                .map(|aromaticity| aromaticity.atom_is_aromatic(center))
                == Some(true)
            || profiles
                .get(&center)
                .is_none_or(|profile| profile.heavy_degree != 3)
        {
            continue;
        }

        let mut has_heteroatom_double_bond = false;
        let mut attachments = Vec::new();
        for (bond_id, bond) in molecule
            .incident_bonds(center)
            .expect("live atoms have valid adjacency")
        {
            let neighbor_id = bond.other_atom(center).expect("the bond joins the atom");
            let Some(neighbor) = molecule.atom(neighbor_id) else {
                continue;
            };
            if bond.order() == BondOrder::Double
                && is_nitrogen_oxygen_or_sulfur(neighbor.element())
                && molecule
                    .perception()
                    .aromaticity()
                    .map(|aromaticity| aromaticity.atom_is_aromatic(neighbor_id))
                    == Some(false)
            {
                // The strict query's [N,O,S] tests element and aliphaticity,
                // not charge. Charged imidates and amidines still have the
                // same resonance-restricted linkage.
                has_heteroatom_double_bond = true;
            }
            if bond.order() != BondOrder::Single
                || (!include_ring_bonds && ring_membership.bond_in_ring(bond_id))
            {
                continue;
            }
            let atomic_number = neighbor.element().atomic_number();
            let heavy_degree = profiles
                .get(&neighbor_id)
                .map_or(0, |profile| profile.heavy_degree);
            if atomic_number == NITROGEN
                || (molecule
                    .perception()
                    .aromaticity()
                    .map(|aromaticity| aromaticity.atom_is_aromatic(neighbor_id))
                    == Some(false)
                    && (atomic_number == OXYGEN || (atomic_number == SULFUR && heavy_degree != 1)))
            {
                attachments.push(neighbor_id);
            }
        }

        if has_heteroatom_double_bond && !attachments.is_empty() {
            restricted.insert(center);
            restricted.extend(attachments);
        }
    }
    restricted
}

fn is_nitrogen_oxygen_or_sulfur(element: Element) -> bool {
    matches!(element.atomic_number(), NITROGEN | OXYGEN | SULFUR)
}

fn is_ordinary_covalent(order: BondOrder) -> bool {
    !matches!(order, BondOrder::Zero | BondOrder::Dative)
}
