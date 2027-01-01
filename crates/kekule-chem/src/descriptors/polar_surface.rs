//! Topological polar surface area, by Ertl, Rohde and Selzer.

use kekule_core::molecule::{BondOrder, Element};
use kekule_core::topology::AtomIndex;
use kekule_core::units::Area;

use super::input::{DescriptorInput, Scope};
use crate::diagnostics::ChemistryError;
use crate::perception::{Perceived, Perception};

/// Which atoms contribute to [`polar_surface_area_with`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct PolarSurfaceOptions {
    /// Count sulfur and phosphorus, as the paper's table allows and RDKit's
    /// `includeSandP` does. Off by default, as in the published TPSA and in
    /// RDKit, so that only nitrogen and oxygen count.
    pub include_sulfur_and_phosphorus: bool,
}

/// The topological polar surface area of a topology or one of its molecules
/// ([`DescriptorInput`]): the nitrogen and oxygen contributions of Ertl,
/// Rohde and Selzer (*J. Med. Chem.* 2000, **43**, 3714), summed over the
/// atoms.
///
/// Each atom contributes by its element, charge, hydrogen count, and the
/// orders of its bonds, with nitrogen and oxygen in a three-membered ring
/// taking their own values. An environment the table does not list takes the
/// paper's reference implementation's fallback, `30.5 − 8.2n + 1.5h` for
/// nitrogen and `28.5 − 8.6n + 1.5h` over `n` heavy neighbours and `h`
/// hydrogens, never below zero.
///
/// Implicit hydrogens count, so the topology's hydrogen counts must be known:
/// fixed, or inferred by valence perception.
/// [`polar_surface_area_with`] counts sulfur and phosphorus too.
///
/// ```
/// use kekule::descriptors::polar_surface_area;
/// use kekule::perception::Perception;
///
/// let aspirin = kekule::smiles::read("CC(=O)Oc1ccccc1C(=O)O")?;
/// let perception = Perception::perceive(&aspirin)?;
/// let area = polar_surface_area(&aspirin, &perception)?;
/// assert!((area.as_angstrom2() - 63.60).abs() < 0.005, "{area:?}");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// [`TopologyMismatch`](crate::diagnostics::ChemistryErrorKind::TopologyMismatch)
/// when `perception` was computed for another topology than the input's, and
/// [`UnknownHydrogenCount`](crate::diagnostics::ChemistryErrorKind::UnknownHydrogenCount)
/// for an inferred count whose valence the perception lacks.
pub fn polar_surface_area<'a>(
    input: impl DescriptorInput<'a>,
    perception: &Perception,
) -> Result<Area, ChemistryError> {
    polar_surface_area_with(input, perception, &PolarSurfaceOptions::default())
}

/// [`polar_surface_area`] under `options`.
///
/// # Errors
///
/// As [`polar_surface_area`].
pub fn polar_surface_area_with<'a>(
    input: impl DescriptorInput<'a>,
    perception: &Perception,
    options: &PolarSurfaceOptions,
) -> Result<Area, ChemistryError> {
    let scope = Scope::of(input);
    let molecule = Perceived::paired(scope.topology, perception)?;
    let mut total = 0.0;
    for (index, atom) in scope.topology.atoms() {
        if !scope.contains_atom(index) {
            continue;
        }
        let element = atom.element();
        let counted = element == Element::N
            || element == Element::O
            || (options.include_sulfur_and_phosphorus
                && (element == Element::S || element == Element::P));
        if !counted {
            continue;
        }
        let environment = Environment::of(molecule, index)?;
        total += contribution(element, environment);
    }
    Ok(Area::from_angstrom2(total))
}

/// What the table keys an atom by.
#[derive(Debug, Clone, Copy)]
struct Environment {
    /// Heavy neighbours.
    neighbors: usize,
    /// Hydrogens, graph and implicit alike.
    hydrogens: usize,
    charge: i8,
    /// Non-aromatic single, double, and triple bonds to heavy atoms.
    single: usize,
    double: usize,
    triple: usize,
    /// Aromatic bonds.
    aromatic: usize,
    /// Whether the atom lies in a three-membered ring.
    in_three_ring: bool,
}

impl Environment {
    fn of(molecule: Perceived<'_>, atom: AtomIndex) -> Result<Self, ChemistryError> {
        let topology = molecule.topology();
        let mut environment = Self {
            neighbors: 0,
            hydrogens: molecule.total_hydrogens(atom).ok_or_else(|| {
                ChemistryError::unknown_hydrogen_count(
                    kekule_core::diagnostics::UnknownHydrogenCount::new(atom),
                )
            })?,
            charge: topology
                .atom(atom)
                .expect("the atom is live")
                .formal_charge(),
            single: 0,
            double: 0,
            triple: 0,
            aromatic: 0,
            in_three_ring: in_three_ring(molecule, atom),
        };
        for (bond, payload) in topology.incident_bonds(atom).expect("the atom is live") {
            let other = payload.other_atom(atom).expect("an incident bond");
            let element = topology.atom(other).expect("a live neighbour").element();
            if element == Element::H {
                // Graph hydrogens are counted by `total_hydrogens`.
                continue;
            }
            environment.neighbors += 1;
            if molecule.bond_is_aromatic(bond).unwrap_or(false) {
                environment.aromatic += 1;
                continue;
            }
            match payload.order() {
                BondOrder::Double => environment.double += 1,
                BondOrder::Triple => environment.triple += 1,
                BondOrder::Single => environment.single += 1,
                // Quadruple, dative and zero-order bonds key nothing, so the
                // atom falls to the element's fallback.
                _ => environment.single += 1,
            }
        }
        Ok(environment)
    }

    /// The bond orders as `(single, double, triple, aromatic)`.
    fn bonds(self) -> (usize, usize, usize, usize) {
        (self.single, self.double, self.triple, self.aromatic)
    }
}

/// Whether `atom` lies in a perceived three-membered ring.
fn in_three_ring(molecule: Perceived<'_>, atom: AtomIndex) -> bool {
    molecule.perception().ring_set().is_some_and(|rings| {
        rings
            .rings()
            .iter()
            .any(|ring| ring.atoms().len() == 3 && ring.atoms().contains(&atom))
    })
}

/// The atom's contribution in Å².
fn contribution(element: Element, environment: Environment) -> f64 {
    let Environment {
        neighbors: n,
        hydrogens: h,
        charge: c,
        in_three_ring: ring,
        ..
    } = environment;
    let bonds = environment.bonds();
    let listed = match element {
        Element::N => nitrogen(n, h, c, bonds, ring),
        Element::O => oxygen(n, h, c, bonds, ring),
        Element::S => sulfur(n, h, c, bonds),
        Element::P => phosphorus(n, h, c, bonds),
        _ => None,
    };
    match (listed, element) {
        (Some(area), _) => area,
        // The reference implementation's fallbacks, for nitrogen and oxygen
        // alone; an unlisted sulfur or phosphorus contributes nothing.
        (None, Element::N) => fallback(30.5, 8.2, n, h),
        (None, Element::O) => fallback(28.5, 8.6, n, h),
        (None, _) => 0.0,
    }
}

/// `base − slope·n + 1.5·h`, never below zero.
fn fallback(base: f64, slope: f64, neighbors: usize, hydrogens: usize) -> f64 {
    let area = base - slope * neighbors as f64 + 1.5 * hydrogens as f64;
    area.max(0.0)
}

fn nitrogen(
    n: usize,
    h: usize,
    c: i8,
    bonds: (usize, usize, usize, usize),
    ring: bool,
) -> Option<f64> {
    Some(match (n, h, c, bonds) {
        (1, 0, 0, (0, 0, 1, 0)) => 23.79,
        (1, 1, 0, (0, 1, 0, 0)) => 23.85,
        (1, 2, 0, (1, 0, 0, 0)) => 26.02,
        (1, 2, 1, (0, 1, 0, 0)) => 25.59,
        (1, 3, 1, (1, 0, 0, 0)) => 27.64,
        (2, 0, 0, (1, 1, 0, 0)) => 12.36,
        (2, 0, 0, (0, 1, 1, 0)) => 13.60,
        (2, 1, 0, (2, 0, 0, 0)) if ring => 21.94,
        (2, 1, 0, (2, 0, 0, 0)) => 12.03,
        (2, 0, 1, (1, 0, 1, 0)) => 4.36,
        (2, 1, 1, (1, 1, 0, 0)) => 13.97,
        (2, 2, 1, (2, 0, 0, 0)) => 16.61,
        (2, 0, 0, (0, 0, 0, 2)) => 12.89,
        (2, 1, 0, (0, 0, 0, 2)) => 15.79,
        (2, 1, 1, (0, 0, 0, 2)) => 14.14,
        (3, 0, 0, (3, 0, 0, 0)) if ring => 3.01,
        (3, 0, 0, (3, 0, 0, 0)) => 3.24,
        (3, 0, 0, (1, 2, 0, 0)) => 11.68,
        (3, 0, 1, (2, 1, 0, 0)) => 3.01,
        (3, 1, 1, (3, 0, 0, 0)) => 4.44,
        (3, 0, 0, (0, 0, 0, 3)) => 4.41,
        (3, 0, 0, (1, 0, 0, 2)) => 4.93,
        (3, 0, 0, (0, 1, 0, 2)) => 8.39,
        (3, 0, 1, (0, 0, 0, 3)) => 4.10,
        (3, 0, 1, (1, 0, 0, 2)) => 3.88,
        (4, 0, 1, (4, 0, 0, 0)) => 0.00,
        _ => return None,
    })
}

fn oxygen(
    n: usize,
    h: usize,
    c: i8,
    bonds: (usize, usize, usize, usize),
    ring: bool,
) -> Option<f64> {
    Some(match (n, h, c, bonds) {
        (1, 0, 0, (0, 1, 0, 0)) => 17.07,
        (1, 1, 0, (1, 0, 0, 0)) => 20.23,
        (1, 0, -1, (1, 0, 0, 0)) => 23.06,
        (2, 0, 0, (2, 0, 0, 0)) if ring => 12.53,
        (2, 0, 0, (2, 0, 0, 0)) => 9.23,
        (2, 0, 0, (0, 0, 0, 2)) => 13.14,
        _ => return None,
    })
}

fn sulfur(n: usize, h: usize, c: i8, bonds: (usize, usize, usize, usize)) -> Option<f64> {
    Some(match (n, h, c, bonds) {
        (1, 0, 0, (0, 1, 0, 0)) => 32.09,
        (1, 1, 0, (1, 0, 0, 0)) => 38.80,
        (2, 0, 0, (2, 0, 0, 0)) => 25.30,
        (2, 0, 0, (0, 0, 0, 2)) => 28.24,
        (3, 0, 0, (0, 1, 0, 2)) => 21.70,
        (3, 0, 0, (2, 1, 0, 0)) => 19.21,
        (4, 0, 0, (2, 2, 0, 0)) => 8.38,
        _ => return None,
    })
}

fn phosphorus(n: usize, h: usize, c: i8, bonds: (usize, usize, usize, usize)) -> Option<f64> {
    Some(match (n, h, c, bonds) {
        (2, 0, 0, (1, 1, 0, 0)) => 34.14,
        (3, 0, 0, (3, 0, 0, 0)) => 13.59,
        (3, 1, 0, (2, 1, 0, 0)) => 23.47,
        (4, 0, 0, (3, 1, 0, 0)) => 9.81,
        _ => return None,
    })
}
