//! Coordination geometries that UFF's table and RDKit's rules do not describe.
//!
//! UFF names a natural angle per atom type. The type fits a center only if it
//! was made for the center's coordination. It was not for
//!
//! - halogens and noble gases with several neighbors: a halogen's 180 degrees
//!   come from its hydride, which has no angle;
//! - transition metals whose coordination number is not their type's, such as
//!   the tetrahedral osmium of OsO4, typed by the octahedral `Os6+6`;
//! - main-group centers with more than four electron pairs, some of them
//!   lone, such as the sulfur of SF4.
//!
//! These centers take their angles from their coordination geometry instead.
//! Each pair of neighbors gets one natural angle. UFF's fourfold cosine for
//! square and octahedral centers has two, 90 and 180 degrees, and with them
//! false minima: four neighbors on an octahedron with two adjacent vertices
//! empty, or two neighbors on one vertex.
//!
//! Every other center follows RDKit; [`geometry`] returns `None` for it.

use kekule_core::molecule::BondOrder;
use kekule_chem::perception::hybridization::Hybridization;
use kekule_chem::perception::Perceived;
use kekule_core::topology::AtomIndex;
use kekule_core::topology::Topology;

use crate::uff::atom_types::{lookup, AtomicParameters};

/// How the neighbors of a center are arranged.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Geometry {
    /// One natural angle, in degrees, between any two neighbors.
    Uniform(f64),
    /// This many disjoint pairs of opposite neighbors, each perpendicular to
    /// all others, and 120 degrees between neighbors in no pair. One pair of
    /// two to four neighbors is a trigonal bipyramid with equatorial lone
    /// pairs, two of four a square, two of five a square pyramid, and three
    /// of six an octahedron.
    Opposite(usize),
}

const LINEAR: Geometry = Geometry::Uniform(180.0);
const TRIGONAL_PLANAR: Geometry = Geometry::Uniform(120.0);
const TETRAHEDRAL: Geometry = Geometry::Uniform(109.47);
const BIPYRAMID: Geometry = Geometry::Opposite(1);
const SQUARE: Geometry = Geometry::Opposite(2);
const OCTAHEDRON: Geometry = Geometry::Opposite(3);

/// The geometry of `center`, or `None` where RDKit's rules apply.
pub(crate) fn geometry(
    molecule: Perceived<'_>,
    center: AtomIndex,
    hybridization: Hybridization,
    row: &AtomicParameters,
) -> Option<Geometry> {
    let number = atomic_number(&molecule, center);
    let neighbors = molecule
        .neighbors(center)
        .expect("atom indices come from this topology")
        .count();
    // RDKit's fourfold angles, right for six neighbors and for the plane that
    // a macrocycle enforces.
    let octahedral = hybridization == Hybridization::Sp3d2;
    if is_transition_metal(number) {
        return match neighbors {
            2 => Some(LINEAR),
            3 => Some(TRIGONAL_PLANAR),
            4 if is_square_planar(&molecule, center, row) => Some(SQUARE),
            4 | 5 if is_in_macrocycle(molecule, center) => (!octahedral).then_some(SQUARE),
            4 => Some(TETRAHEDRAL),
            5 if !octahedral && hybridization != Hybridization::Sp3d => Some(SQUARE),
            6 if !octahedral => Some(OCTAHEDRON),
            _ => None,
        };
    }
    match (hybridization, neighbors) {
        (Hybridization::Sp3d, 2..=4) => Some(BIPYRAMID),
        (Hybridization::Sp3d2, 4) => Some(SQUARE),
        (Hybridization::Sp3d2, 5) if has_no_natural_angle(number) => Some(SQUARE),
        (Hybridization::Sp3d2, 6) if has_no_natural_angle(number) => Some(OCTAHEDRON),
        // Beside a pi system the four pairs are perceived as sp2.
        (Hybridization::Sp2 | Hybridization::Sp3, 2..) if has_no_natural_angle(number) => {
            Some(match neighbors {
                2 => Geometry::Uniform(halonium_angle(number)),
                // One lone pair, as in a sulfoxide.
                3 => Geometry::Uniform(tabulated("S_3+4")),
                _ => TETRAHEDRAL,
            })
        }
        _ => None,
    }
}

fn atomic_number(molecule: &Topology, atom: AtomIndex) -> u8 {
    molecule
        .atom(atom)
        .expect("atom indices come from this topology")
        .element()
        .atomic_number()
}

fn tabulated(label: &str) -> f64 {
    lookup(label).expect("the label is in the table").theta0
}

/// Groups 3 to 12 with the lanthanides and actinides. Their d and f electrons
/// are no lone pairs that take a vertex, so the coordination number sets the
/// geometry, not the count of electron pairs.
fn is_transition_metal(number: u8) -> bool {
    matches!(number, 21..=30 | 39..=48 | 57..=80 | 89..=103)
}

/// Halogens and noble gases, whose tabulated angle is of no center with two
/// neighbors.
fn has_no_natural_angle(number: u8) -> bool {
    matches!(number, 9 | 17 | 35 | 53 | 85 | 2 | 10 | 18 | 36 | 54 | 86)
}

/// UFF takes the natural angles of groups 15 and 16 from their hydrides. The
/// hydride of a halogen with two neighbors is H2X+, isoelectronic with the
/// chalcogen hydride of its period.
fn halonium_angle(number: u8) -> f64 {
    tabulated(match number {
        2..=10 => "O_3",
        11..=18 => "S_3+2",
        19..=36 => "Se3+2",
        37..=54 => "Te3+2",
        _ => "Po3+2",
    })
}

/// Whether four neighbors of a metal are donors of one macrocycle around it,
/// as in a porphyrin: small chelate rings join each to two others. The
/// macrocycle, not the metal, then keeps them in a plane with it.
fn is_in_macrocycle(molecule: Perceived<'_>, center: AtomIndex) -> bool {
    let Some(rings) = molecule
        .perception()
        .rings()
        .and_then(|rings| rings.ring_set())
    else {
        return false;
    };
    let neighbors: Vec<AtomIndex> = molecule
        .neighbors(center)
        .expect("atom indices come from this topology")
        .collect();
    let joined = |donor: AtomIndex| {
        rings
            .rings()
            .iter()
            .filter(|ring| {
                let atoms = ring.atoms();
                atoms.len() <= 7 && atoms.contains(&center) && atoms.contains(&donor)
            })
            .flat_map(|ring| ring.atoms())
            .filter(|&&atom| atom != donor && neighbors.contains(&atom))
            .collect::<std::collections::BTreeSet<_>>()
            .len()
            >= 2
    };
    neighbors.iter().filter(|&&donor| joined(donor)).count() == 4
}

/// Whether a four-coordinate metal is square planar rather than tetrahedral:
/// if it has eight d electrons, or if UFF's only type of the element is square
/// planar (nickel, palladium, platinum, gold), unless the d shell is full.
fn is_square_planar(molecule: &Topology, center: AtomIndex, row: &AtomicParameters) -> bool {
    match d_electrons(molecule, center) {
        Some(8) => true,
        Some(10..) => false,
        _ => row.label.as_bytes().get(2) == Some(&b'4'),
    }
}

/// The d electrons left by the formal oxidation state: the group number less
/// the charge and one per covalent bond to a nonmetal. A dative bond's
/// electrons are the donor's. `None` for lanthanides and actinides.
fn d_electrons(molecule: &Topology, center: AtomIndex) -> Option<i32> {
    let atom = molecule
        .atom(center)
        .expect("atom indices come from this topology");
    let group = match i32::from(atom.element().atomic_number()) {
        number @ 21..=30 => number - 18,
        number @ 39..=48 => number - 36,
        number @ 72..=80 => number - 68,
        _ => return None,
    };
    let covalent: i32 = molecule
        .incident_bonds(center)
        .expect("atom indices come from this topology")
        .filter(|(_, bond)| {
            let (a, b) = bond.endpoints();
            let other = if a == center { b } else { a };
            !molecule
                .atom(other)
                .expect("bonds join atoms of the molecule")
                .element()
                .is_metal()
        })
        .map(|(_, bond)| match bond.order() {
            BondOrder::Zero | BondOrder::Dative => 0,
            order => i32::from(order.valence()),
        })
        .sum();
    Some(group - i32::from(atom.formal_charge()) - covalent)
}
