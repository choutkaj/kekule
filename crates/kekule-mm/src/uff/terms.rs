//! UFF interactions of one unique molecule, in its local atom indices
//! and Kekule's fixed units (nm, kJ/mol, rad).
//!
//! Term selection follows `Code/GraphMol/ForceFieldHelpers/UFF/Builder.cpp`
//! and the parameter formulas `Code/ForceField/UFF` of RDKit
//! Release_2026_03_3; see THIRD_PARTY.md.
use kekule_chem::perception::{Perceived, Perception};
use std::collections::BTreeSet;

use kekule_chem::perception::hybridization::Hybridization;
use kekule_core::molecule::BondOrder;
use kekule_core::topology::{AtomIndex, BondIndex, Topology};

use crate::uff::atom_types::{lookup, nearest, AtomicParameters, KCAL, NM_PER_ANGSTROM};
use crate::uff::coordination::{geometry, Geometry};
use crate::uff::typing::{digit, AtomChemistry, Prepared};
use crate::{ForceFieldError, ForceFieldErrorKind};

/// Bond-order correction scale `lambda`.
const LAMBDA: f64 = 0.1332;
/// Force-constant prefactor `G`, in kcal Å / mol.
const G: f64 = 332.06;

/// The angle form RDKit calls its `order`: `None` for the general three-term
/// cosine expansion, or the periodicity of a small-`n` form.
pub(crate) type AnglePeriodicity = Option<u8>;

#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Bond {
    pub(crate) atoms: [AtomIndex; 2],
    pub(crate) order: f64,
    /// nm.
    pub(crate) length: f64,
    /// kJ/(mol nm^2).
    pub(crate) k: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Angle {
    pub(crate) atoms: [AtomIndex; 3],
    /// kJ/mol.
    pub(crate) k: f64,
    /// rad.
    pub(crate) angle: f64,
    pub(crate) periodicity: AnglePeriodicity,
}

#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Torsion {
    pub(crate) atoms: [AtomIndex; 4],
    /// kJ/mol, already divided among the torsions about the central bond.
    pub(crate) k: f64,
    pub(crate) periodicity: u8,
    /// rad: zero or pi.
    pub(crate) phase: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Inversion {
    /// The central atom is second; the fourth leaves the plane of the others.
    pub(crate) atoms: [AtomIndex; 4],
    /// kJ/mol.
    pub(crate) k: f64,
    pub(crate) coefficients: [f64; 3],
}

/// Everything about one unique molecule that does not depend on
/// coordinates, in the molecule's local atom indices. Angles at centers with
/// opposite neighbors do; they are built per member from
/// [`Self::bipyramids`] and [`Self::oriented`].
#[derive(Debug)]
pub(crate) struct MoleculeTerms {
    pub(crate) types: Vec<&'static AtomicParameters>,
    /// Bonded atoms whose label has no row, typed by a row of their element,
    /// in index order.
    pub(crate) approximated: Vec<AtomIndex>,
    pub(crate) bonds: Vec<Bond>,
    pub(crate) angles: Vec<Angle>,
    /// Five-coordinate trigonal bipyramids, as RDKit treats them.
    pub(crate) bipyramids: Vec<AtomIndex>,
    /// Centers of [`Geometry::Opposite`], with their number of opposite pairs.
    pub(crate) oriented: Vec<(AtomIndex, usize)>,
    pub(crate) torsions: Vec<Torsion>,
    pub(crate) inversions: Vec<Inversion>,
    pub(crate) excluded: Vec<[AtomIndex; 2]>,
    /// Bond orders as UFF reads them, by bond index.
    orders: Vec<f64>,
    molecule: Topology,
    perception: Perception,
}

impl MoleculeTerms {
    fn perceived(&self) -> Perceived<'_> {
        Perceived::new(&self.molecule, &self.perception).expect("the perception is of this copy")
    }

    pub(crate) fn new(prepared: Prepared) -> Result<Self, ForceFieldError> {
        let chemistry = AtomChemistry::new(&prepared);
        let Prepared {
            molecule,
            perception,
            atoms: names,
            index,
            ..
        } = prepared;
        let mut types = Vec::with_capacity(molecule.atom_count());
        let mut approximated = Vec::new();
        let mut untyped = Vec::new();
        for atom in molecule.atom_indices() {
            let label = &chemistry.labels[atom.index()];
            if let Some(row) = lookup(label) {
                types.push(row);
            } else if let Some(row) = nearest(
                label,
                digit(chemistry.hybridization.as_slice()[atom.index()]),
            ) {
                types.push(row);
                // An atom bonded to nothing reads only van der Waals
                // parameters, which every row of an element shares.
                let bonded = molecule
                    .neighbors(atom)
                    .expect("atom indices come from this topology")
                    .next()
                    .is_some();
                if bonded {
                    approximated.push(atom);
                }
            } else {
                untyped.push((names[atom.index()], label.as_str()));
            }
        }
        if !untyped.is_empty() {
            return Err(untyped_atoms(index, &untyped));
        }
        let orders = molecule
            .bonds()
            .map(|(id, bond)| {
                let aromatic = perception
                    .bond_is_aromatic(id)
                    .expect("prepared molecules have perceived aromaticity");
                if aromatic {
                    1.5
                } else {
                    match bond.order() {
                        BondOrder::Zero => 0.0,
                        BondOrder::Single | BondOrder::Dative => 1.0,
                        BondOrder::Double => 2.0,
                        BondOrder::Triple => 3.0,
                        BondOrder::Quadruple => 4.0,
                    }
                }
            })
            .collect();
        let mut terms = Self {
            types,
            approximated,
            bonds: Vec::new(),
            angles: Vec::new(),
            bipyramids: Vec::new(),
            oriented: Vec::new(),
            torsions: Vec::new(),
            inversions: Vec::new(),
            excluded: Vec::new(),
            orders,
            molecule,
            perception,
        };
        terms.add_bonds();
        terms.add_angles(chemistry.hybridization.as_slice());
        terms.add_torsions(chemistry.hybridization.as_slice());
        terms.add_inversions(chemistry.hybridization.as_slice());
        terms.add_exclusions();
        Ok(terms)
    }

    /// The molecule's local atom indices, in the order of [`Self::types`].
    pub(crate) fn atom_indices(&self) -> impl Iterator<Item = AtomIndex> + '_ {
        self.molecule.atom_indices()
    }

    fn order(&self, a: AtomIndex, b: AtomIndex) -> f64 {
        let bond = self
            .molecule
            .bond_between(a, b)
            .expect("term atoms are bonded");
        self.orders[bond.index()]
    }

    fn neighbors(&self, atom: AtomIndex) -> Vec<AtomIndex> {
        self.molecule
            .neighbors(atom)
            .expect("atom indices come from this topology")
            .collect()
    }

    fn atomic_number(&self, atom: AtomIndex) -> u8 {
        self.molecule
            .atom(atom)
            .expect("atom indices come from this topology")
            .element()
            .atomic_number()
    }

    fn add_bonds(&mut self) {
        for (id, bond) in self.molecule.bonds() {
            let (a, b) = bond.endpoints();
            let order = self.orders[id.index()];
            let (i, j) = (self.types[a.index()], self.types[b.index()]);
            let length = rest_length(order, i, j);
            self.bonds.push(Bond {
                atoms: [a, b],
                order,
                length: length * NM_PER_ANGSTROM,
                k: bond_force_constant(length, i, j) * KCAL / (NM_PER_ANGSTROM * NM_PER_ANGSTROM),
            });
        }
    }

    fn add_angles(&mut self, hybridization: &[Hybridization]) {
        let rings = self
            .perception
            .rings()
            .and_then(|rings| rings.ring_set())
            .map(|set| set.rings().to_vec())
            .unwrap_or_default();
        let in_ring_of = |atom: AtomIndex, size: usize| {
            rings
                .iter()
                .any(|ring| ring.atoms().len() == size && ring.atoms().contains(&atom))
        };
        for j in self.molecule.atom_indices() {
            let neighbors = self.neighbors(j);
            if neighbors.len() == 1 {
                continue;
            }
            let center = hybridization[j.index()];
            match geometry(self.perceived(), j, center, self.types[j.index()]) {
                Some(Geometry::Uniform(theta0)) => {
                    for (n, &i) in neighbors.iter().enumerate() {
                        for &k in &neighbors[n + 1..] {
                            let angle = self.natural_angle([i, j, k], theta0);
                            self.angles.push(angle);
                        }
                    }
                    continue;
                }
                Some(Geometry::Opposite(pairs)) => {
                    self.oriented.push((j, pairs));
                    continue;
                }
                None => {}
            }
            if center == Hybridization::Sp3d && neighbors.len() == 5 {
                self.bipyramids.push(j);
                continue;
            }
            for (n, &i) in neighbors.iter().enumerate() {
                for &k in &neighbors[n + 1..] {
                    let mut theta0 = None;
                    let periodicity = match center {
                        Hybridization::Sp => Some(1),
                        Hybridization::Sp2 => {
                            // RDKit's correction for sp2 centers in three- and
                            // four-membered rings: a substituent-edge angle or
                            // a ring angle of the ring's own size.
                            for (size, outside, inside) in [(3, 150.0, 60.0), (4, 135.0, 90.0)] {
                                if in_ring_of(j, size) {
                                    let (a, b) = (in_ring_of(i, size), in_ring_of(k, size));
                                    if a != b {
                                        theta0 = Some(outside);
                                    } else if a && b {
                                        theta0 = Some(inside);
                                    }
                                    break;
                                }
                            }
                            if theta0.is_some() {
                                None
                            } else {
                                Some(3)
                            }
                        }
                        Hybridization::Sp3d2 => Some(4),
                        _ => None,
                    };
                    let theta0 = theta0.map(radians);
                    self.angles.push(self.angle([i, j, k], periodicity, theta0));
                }
            }
        }
    }

    /// One angle term; `theta0` overrides the central atom's natural angle.
    fn angle(
        &self,
        [i, j, k]: [AtomIndex; 3],
        periodicity: AnglePeriodicity,
        theta0: Option<f64>,
    ) -> Angle {
        let (a, b, c) = (
            self.types[i.index()],
            self.types[j.index()],
            self.types[k.index()],
        );
        let theta0 = theta0.unwrap_or_else(|| b.theta0_radians());
        Angle {
            atoms: [i, j, k],
            k: angle_force_constant(theta0, self.order(i, j), self.order(j, k), a, b, c) * KCAL,
            angle: theta0,
            periodicity,
        }
    }

    /// The angles of a five-coordinate trigonal-bipyramidal center, with the
    /// axial pair chosen as the bonds whose directions are most nearly
    /// opposite in `positions` (one point per atom ID).
    pub(crate) fn bipyramid_angles(
        &self,
        center: AtomIndex,
        direction: impl Fn(AtomIndex) -> [f64; 3],
    ) -> Vec<Angle> {
        let bonds: Vec<(BondIndex, AtomIndex)> = self
            .molecule
            .incident_bonds(center)
            .expect("atom indices come from this topology")
            .map(|(id, bond)| {
                let (a, b) = bond.endpoints();
                (id, if a == center { b } else { a })
            })
            .collect();
        let directions: Vec<[f64; 3]> = bonds.iter().map(|&(_, atom)| direction(atom)).collect();
        let mut most_negative = 100.0;
        let mut axial = None;
        for (p, &(first, _)) in bonds.iter().enumerate() {
            for (q, &(second, _)) in bonds.iter().enumerate() {
                if second.index() > first.index() {
                    let [x, y, z] = directions[p];
                    let [u, v, w] = directions[q];
                    let dot = x * u + y * v + z * w;
                    if dot < most_negative {
                        most_negative = dot;
                        axial = Some((p, q));
                    }
                }
            }
        }
        let (p, q) = axial.expect("a five-coordinate center has bond pairs");
        let ax = [bonds[p].1, bonds[q].1];
        let eq: Vec<AtomIndex> = bonds
            .iter()
            .enumerate()
            .filter(|&(n, _)| n != p && n != q)
            .map(|(_, &(_, atom))| atom)
            .collect();
        let mut angles = vec![self.angle([ax[0], center, ax[1]], Some(2), None)];
        for (a, b) in [(0, 1), (0, 2), (1, 2)] {
            angles.push(self.angle([eq[a], center, eq[b]], Some(3), None));
        }
        for axial in ax {
            for &equatorial in &eq {
                angles.push(self.angle([axial, center, equatorial], None, None));
            }
        }
        angles
    }

    /// An angle term whose only minimum is `theta0` degrees.
    fn natural_angle(&self, atoms: [AtomIndex; 3], theta0: f64) -> Angle {
        let periodicity = (theta0 == 180.0).then_some(1);
        self.angle(atoms, periodicity, Some(radians(theta0)))
    }

    /// The angles of a center of [`Geometry::Opposite`], for bonds along
    /// `direction`.
    ///
    /// Opposite neighbors are the pairs most nearly opposite in the
    /// coordinates, in sum. Where these do not decide, as when all atoms
    /// coincide, the more electronegative neighbors are opposite, and
    /// otherwise the first choice stands.
    pub(crate) fn oriented_angles(
        &self,
        center: AtomIndex,
        pairs: usize,
        direction: impl Fn(AtomIndex) -> [f64; 3],
    ) -> Vec<Angle> {
        let neighbors = self.neighbors(center);
        let directions: Vec<[f64; 3]> = neighbors.iter().map(|&atom| direction(atom)).collect();
        let cosine = |[p, q]: [usize; 2]| -> f64 {
            let [x, y, z] = directions[p];
            let [u, v, w] = directions[q];
            x * u + y * v + z * w
        };
        let score = |choice: &[[usize; 2]]| {
            let cosines: f64 = choice.iter().map(|&pair| cosine(pair)).sum();
            let electronegativity: f64 = choice
                .iter()
                .flatten()
                .map(|&n| self.types[neighbors[n].index()].xi)
                .sum();
            (cosines, -electronegativity)
        };
        let opposite = disjoint_pairs(neighbors.len(), pairs)
            .into_iter()
            .reduce(|best, next| {
                if score(&next) < score(&best) {
                    next
                } else {
                    best
                }
            })
            .expect("the geometry has no more pairs than neighbors allow");
        let paired = |n: usize| opposite.iter().any(|pair| pair.contains(&n));
        let mut angles = Vec::new();
        for (p, &i) in neighbors.iter().enumerate() {
            for (q, &k) in neighbors.iter().enumerate().skip(p + 1) {
                let theta0 = if opposite.contains(&[p, q]) {
                    180.0
                } else if paired(p) || paired(q) {
                    90.0
                } else {
                    120.0
                };
                angles.push(self.natural_angle([i, center, k], theta0));
            }
        }
        angles
    }

    fn add_torsions(&mut self, hybridization: &[Hybridization]) {
        let in_triple_bond = |atom: AtomIndex| {
            self.molecule
                .incident_bonds(atom)
                .expect("atom indices come from this topology")
                .any(|(_, bond)| bond.order() == BondOrder::Triple)
        };
        let planar_or_tetrahedral = |atom: AtomIndex| {
            matches!(
                hybridization[atom.index()],
                Hybridization::Sp2 | Hybridization::Sp3
            )
        };
        let mut torsions = Vec::new();
        for (id, bond) in self.molecule.bonds() {
            let (j, k) = bond.endpoints();
            let (left, right) = (self.neighbors(j), self.neighbors(k));
            if left.len() < 2
                || right.len() < 2
                || in_triple_bond(j)
                || in_triple_bond(k)
                || !planar_or_tetrahedral(j)
                || !planar_or_tetrahedral(k)
            {
                continue;
            }
            let order = self.orders[id.index()];
            let first = torsions.len();
            for &i in left.iter().filter(|&&i| i != k) {
                for &l in right.iter().filter(|&&l| l != j && l != i) {
                    let end_sp2 = hybridization[i.index()] == Hybridization::Sp2
                        || hybridization[l.index()] == Hybridization::Sp2;
                    let (barrier, periodicity, phase) = torsion_parameters(
                        order,
                        [self.atomic_number(j), self.atomic_number(k)],
                        [hybridization[j.index()], hybridization[k.index()]],
                        [self.types[j.index()], self.types[k.index()]],
                        end_sp2,
                    );
                    torsions.push(Torsion {
                        atoms: [i, j, k, l],
                        k: barrier / 2.0 * KCAL,
                        periodicity,
                        phase,
                    });
                }
            }
            // RDKit divides each barrier by the number of torsions about the bond.
            let count = (torsions.len() - first) as f64;
            for torsion in &mut torsions[first..] {
                torsion.k /= count;
            }
        }
        self.torsions = torsions;
    }

    fn add_inversions(&mut self, hybridization: &[Hybridization]) {
        for center in self.molecule.atom_indices() {
            let number = self.atomic_number(center);
            if !matches!(number, 6 | 7 | 8 | 15 | 33 | 51 | 83) {
                continue;
            }
            let neighbors = self.neighbors(center);
            if neighbors.len() != 3
                || matches!(number, 6..=8) && hybridization[center.index()] != Hybridization::Sp2
            {
                continue;
            }
            let bound_to_sp2_oxygen = number == 6
                && neighbors.iter().any(|&atom| {
                    self.atomic_number(atom) == 8
                        && hybridization[atom.index()] == Hybridization::Sp2
                });
            let (k, coefficients) = inversion_parameters(number, bound_to_sp2_oxygen);
            let [a, b, c] = [neighbors[0], neighbors[1], neighbors[2]];
            for atoms in [[a, center, b, c], [a, center, c, b], [b, center, c, a]] {
                self.inversions.push(Inversion {
                    atoms,
                    k: k * KCAL,
                    coefficients,
                });
            }
        }
    }

    /// Bonded pairs and pairs sharing a neighbor: UFF evaluates no van der
    /// Waals interaction between them.
    fn add_exclusions(&mut self) {
        let mut pairs = BTreeSet::new();
        let ordered = |a: AtomIndex, b: AtomIndex| if a < b { [a, b] } else { [b, a] };
        for (_, bond) in self.molecule.bonds() {
            let (a, b) = bond.endpoints();
            pairs.insert(ordered(a, b));
        }
        for center in self.molecule.atom_indices() {
            let neighbors = self.neighbors(center);
            for (n, &a) in neighbors.iter().enumerate() {
                for &b in &neighbors[n + 1..] {
                    pairs.insert(ordered(a, b));
                }
            }
        }
        self.excluded = pairs.into_iter().collect();
    }
}

/// Every way to choose `count` disjoint pairs among the numbers below `end`,
/// in lexicographic order.
fn disjoint_pairs(end: usize, count: usize) -> Vec<Vec<[usize; 2]>> {
    fn extend(
        first: usize,
        end: usize,
        count: usize,
        chosen: &mut Vec<[usize; 2]>,
        all: &mut Vec<Vec<[usize; 2]>>,
    ) {
        if chosen.len() == count {
            all.push(chosen.clone());
            return;
        }
        for p in first..end {
            for q in p + 1..end {
                if !chosen
                    .iter()
                    .any(|pair| pair.contains(&p) || pair.contains(&q))
                {
                    chosen.push([p, q]);
                    extend(p + 1, end, count, chosen, all);
                    chosen.pop();
                }
            }
        }
    }
    let mut all = Vec::new();
    extend(0, end, count, &mut Vec::new(), &mut all);
    all
}

fn radians(degrees: f64) -> f64 {
    degrees / 180.0 * std::f64::consts::PI
}

/// RDKit's `calcBondRestLength`, in Å.
pub(crate) fn rest_length(order: f64, i: &AtomicParameters, j: &AtomicParameters) -> f64 {
    let (ri, rj) = (i.r1, j.r1);
    let bond_order = -LAMBDA * (ri + rj) * order.ln();
    let (xi, xj) = (i.xi, j.xi);
    let electronegativity =
        ri * rj * (xi.sqrt() - xj.sqrt()) * (xi.sqrt() - xj.sqrt()) / (xi * ri + xj * rj);
    ri + rj + bond_order - electronegativity
}

/// RDKit's `calcBondForceConstant`, in kcal/(mol Å^2).
pub(crate) fn bond_force_constant(length: f64, i: &AtomicParameters, j: &AtomicParameters) -> f64 {
    2.0 * G * i.z1 * j.z1 / (length * length * length)
}

/// RDKit's `calcAngleForceConstant`, in kcal/mol.
pub(crate) fn angle_force_constant(
    theta0: f64,
    order_ij: f64,
    order_jk: f64,
    i: &AtomicParameters,
    j: &AtomicParameters,
    k: &AtomicParameters,
) -> f64 {
    let cos_theta0 = theta0.cos();
    let r12 = rest_length(order_ij, i, j);
    let r23 = rest_length(order_jk, j, k);
    let r13 = (r12 * r12 + r23 * r23 - 2.0 * r12 * r23 * cos_theta0).sqrt();
    let beta = 2.0 * G / (r12 * r23);
    let prefactor = beta * i.z1 * k.z1 / (r13 * r13 * r13 * r13 * r13);
    let r_term = r12 * r23;
    let inner = 3.0 * r_term * (1.0 - cos_theta0 * cos_theta0) - r13 * r13 * cos_theta0;
    prefactor * r_term * inner
}

fn in_group_6(number: u8) -> bool {
    matches!(number, 8 | 16 | 34 | 52 | 84)
}

/// UFF's equation 17, the sp2 torsional barrier in kcal/mol.
fn equation_17(order: f64, j: &AtomicParameters, k: &AtomicParameters) -> f64 {
    5.0 * (j.u1 * k.u1).sqrt() * (1.0 + 4.18 * order.ln())
}

/// RDKit's `calcTorsionParams`: the barrier `V` in kcal/mol, the periodicity
/// and the phase of `V / 2 * (1 + cos(n * phi - phase))`.
fn torsion_parameters(
    order: f64,
    [nj, nk]: [u8; 2],
    [hj, hk]: [Hybridization; 2],
    [pj, pk]: [&AtomicParameters; 2],
    end_sp2: bool,
) -> (f64, u8, f64) {
    use std::f64::consts::PI;
    let sp3 = Hybridization::Sp3;
    let sp2 = Hybridization::Sp2;
    if hj == sp3 && hk == sp3 {
        if order == 1.0 && in_group_6(nj) && in_group_6(nk) {
            let barrier = |number| if number == 8 { 2.0_f64 } else { 6.8 };
            ((barrier(nj) * barrier(nk)).sqrt(), 2, 0.0)
        } else {
            ((pj.v1 * pk.v1).sqrt(), 3, 0.0)
        }
    } else if hj == sp2 && hk == sp2 {
        (equation_17(order, pj, pk), 2, PI)
    } else if order == 1.0
        && (hj == sp3 && in_group_6(nj) && !in_group_6(nk)
            || hk == sp3 && in_group_6(nk) && !in_group_6(nj))
    {
        (equation_17(order, pj, pk), 2, 0.0)
    } else if order == 1.0 && end_sp2 {
        (2.0, 3, 0.0)
    } else {
        (1.0, 6, PI)
    }
}

/// RDKit's `calcInversionCoefficientsAndForceConstant`: the force constant in
/// kcal/mol, already divided among a center's three terms, and `C0`, `C1`,
/// `C2`.
pub(crate) fn inversion_parameters(number: u8, bound_to_sp2_oxygen: bool) -> (f64, [f64; 3]) {
    let (k, coefficients) = if matches!(number, 6..=8) {
        (
            if bound_to_sp2_oxygen { 50.0 } else { 6.0 },
            [1.0, -1.0, 0.0],
        )
    } else {
        let w0 = std::f64::consts::PI / 180.0;
        let cos_w0 = match number {
            15 => (w0 * 84.4339).cos(),
            33 => (w0 * 86.9735).cos(),
            51 => (w0 * 87.7047).cos(),
            // Bismuth's 90 degrees. The rounded cosine would leave a residue
            // in C1, which puts a cone point at the minimum.
            _ => 0.0,
        };
        let c2 = 1.0;
        let c1 = -4.0 * cos_w0;
        let c0 = -(c1 * cos_w0 + c2 * (2.0 * cos_w0 * cos_w0 - 1.0));
        (22.0 / (c0 + c1 + c2), [c0, c1, c2])
    };
    (k / 3.0, coefficients)
}

/// The failure for `untyped` atoms of `molecule`, each with the label typing
/// built for it, such as `Rf6`, in index order.
fn untyped_atoms(molecule: usize, untyped: &[(AtomIndex, &str)]) -> ForceFieldError {
    let ids: Vec<String> = untyped
        .iter()
        .map(|(atom, _)| atom.index().to_string())
        .collect();
    let atoms = match ids.as_slice() {
        [one] => format!("Atom {one}"),
        [rest @ .., last] => format!("Atoms {} and {last}", rest.join(", ")),
        [] => "No atoms".to_owned(),
    };
    let labels: Vec<String> = untyped
        .iter()
        .map(|(_, label)| format!("\"{label}\""))
        .collect();
    let labels = match labels.as_slice() {
        [rest @ .., last] if !rest.is_empty() => format!("{} and {last}", rest.join(", ")),
        _ => labels.concat(),
    };
    let verb = if untyped.len() == 1 { "has" } else { "have" };
    ForceFieldError::new(
        ForceFieldErrorKind::Unparameterized,
        format!("{atoms} of molecule {molecule} {verb} no UFF atom type for {labels}."),
    )
    .of_molecule(molecule)
    .with_atoms(untyped.iter().map(|&(atom, _)| atom))
}
