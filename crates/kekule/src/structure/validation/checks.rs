//! The checks of structure validation.

use crate::diagnostics::TopologyMismatch;
use crate::fixed_u32_id::FixedId;
use crate::math::{bounding_box, Point3, PointGrid};
use crate::molecule::{BondOrder, Element, VanDerWaalsRadiusSource};
use crate::structure::placement::{
    atom_domains, builder_charges, builder_valences, ideal_bond_length, implicit_hydrogen_count,
    models_lone_pairs, AtomShape,
};
use crate::structure::StructureView;
use crate::topology::{AtomSelection, AtomView, MoleculeClass, Topology, TopologyAtomIndex};
use crate::units::{Quantity, CANONICAL_ANGLE_UNIT, CANONICAL_LENGTH_UNIT, NANOMETER};

use super::{ValidationError, ValidationIssue, ValidationOptions, ValidationReport};

/// Validates the chemistry and geometry of the structure `view` shows around
/// `atoms`, or of every atom when `None`, against `options`. An issue is
/// reported when one of its atoms is among `atoms`; the
/// [module](super) describes each check.
///
/// # Errors
///
/// [`ValidationError::TopologyMismatch`] when `atoms` belongs to another
/// topology layout.
pub fn validate(
    view: StructureView<'_>,
    atoms: Option<&AtomSelection>,
    options: &ValidationOptions,
) -> Result<ValidationReport, ValidationError> {
    let topology = view.topology();
    let count = topology.atom_count();
    let targets: Vec<usize> = match atoms {
        Some(selection) => {
            selection
                .ensure_compatible(topology)
                .map_err(|_| ValidationError::TopologyMismatch(TopologyMismatch::Selection))?;
            selection
                .indices()
                .iter()
                .map(|atom| atom.index())
                .collect()
        }
        None => (0..count).collect(),
    };
    let mut targeted = vec![false; count];
    for &target in &targets {
        targeted[target] = true;
    }
    let scope = Scope {
        topology,
        positions: view.positions().values().into_value(),
        targets: &targets,
        targeted: &targeted,
        options,
    };
    let mut issues = Vec::new();
    scope.valences(&mut issues);
    scope.bonds(&mut issues);
    scope.clashes(&mut issues);
    scope.angles(&mut issues);
    issues.sort_by(|a, b| {
        a.kind()
            .cmp(&b.kind())
            .then(b.severity().total_cmp(&a.severity()))
            .then_with(|| a.atoms().cmp(b.atoms()))
    });
    Ok(ValidationReport {
        atom_count: targets.len(),
        issues,
    })
}

/// What one validation reads.
struct Scope<'a> {
    topology: &'a Topology,
    /// In the canonical length unit.
    positions: &'a [Point3],
    /// The target atoms, ascending.
    targets: &'a [usize],
    /// Whether each atom is a target.
    targeted: &'a [bool],
    options: &'a ValidationOptions,
}

/// How an atom's valence fits the builder's table.
enum State {
    /// The element is outside the table, or the atom's valence is one the
    /// table gives its element and charge.
    Fits,
    /// A charge the table does not give the element: the ones it does.
    Charge(&'static [i8]),
    /// A valence the table does not give the element and charge: the
    /// valence and the ones it does.
    Valence(usize, &'static [u8]),
}

/// How `atom`'s bond orders, implicit hydrogens, and radical electrons fit
/// the builder's table.
fn state(atom: AtomView<'_>) -> State {
    let Some(charges) = builder_charges(atom.element()) else {
        return State::Fits;
    };
    let Some(valences) = builder_valences(atom.element(), atom.formal_charge()) else {
        return State::Charge(charges);
    };
    let bonded: usize = atom
        .bonds()
        .map(|bond| usize::from(bond.bond().order().valence()))
        .sum();
    let radical = atom
        .radical()
        .map_or(0, |radical| usize::from(radical.electron_count()));
    let valence = bonded + radical + implicit_hydrogen_count(atom);
    if valences
        .iter()
        .any(|allowed| usize::from(*allowed) == valence)
    {
        State::Fits
    } else {
        State::Valence(valence, valences)
    }
}

/// Whether `atom` belongs to a polymer, whose chain ends and breaks leave
/// atoms short of valence where a residue or atom is missing.
fn in_polymer(atom: AtomView<'_>) -> bool {
    matches!(
        atom.instance().class(),
        MoleculeClass::Protein
            | MoleculeClass::Dna
            | MoleculeClass::Rna
            | MoleculeClass::Carbohydrate
    )
}

fn index(atom: usize) -> TopologyAtomIndex {
    TopologyAtomIndex::from_index(atom)
}

fn length(value: f64) -> Quantity<f64> {
    Quantity::new(value, CANONICAL_LENGTH_UNIT)
}

/// The radii of an element, in the canonical length unit, that its least
/// distances take.
#[derive(Debug, Clone, Copy)]
struct Radii {
    metal: bool,
    /// Bondi's van der Waals radius as Mantina completes it, else Bondi's,
    /// else Alvarez's, as molecular graphics draws atoms.
    van_der_waals: Option<f64>,
    /// Cordero's covalent radius.
    covalent: Option<f64>,
}

impl Radii {
    fn of(element: Element) -> Self {
        let nanometers = |radius: Quantity<f64>| radius.value_in(NANOMETER).ok();
        Self {
            metal: element.is_metal(),
            van_der_waals: [
                VanDerWaalsRadiusSource::BondiMantina,
                VanDerWaalsRadiusSource::Bondi,
                VanDerWaalsRadiusSource::Alvarez,
            ]
            .into_iter()
            .find_map(|source| element.van_der_waals_radius(source).and_then(nanometers)),
            covalent: element.covalent_radius().and_then(nanometers),
        }
    }

    /// The least distance between atoms of radii `self` and `other`: a
    /// fraction of their van der Waals radii, or of their covalent radii
    /// where one is a metal or lacks a van der Waals radius.
    fn least(self, other: Self, options: &ValidationOptions) -> Option<f64> {
        match (self.van_der_waals, other.van_der_waals) {
            (Some(a), Some(b)) if !(self.metal || other.metal) => {
                Some(options.clash_fraction() * (a + b))
            }
            _ => Some(options.metal_clash_fraction() * (self.covalent? + other.covalent?)),
        }
    }

    /// No least distance exceeds the sum of its two atoms' reaches.
    fn reach(self, options: &ValidationOptions) -> f64 {
        let van_der_waals = self
            .van_der_waals
            .map_or(0.0, |radius| options.clash_fraction() * radius);
        let covalent = self
            .covalent
            .map_or(0.0, |radius| options.metal_clash_fraction() * radius);
        van_der_waals.max(covalent)
    }
}

impl Scope<'_> {
    fn atom(&self, atom: usize) -> AtomView<'_> {
        self.topology
            .atom_at(index(atom))
            .expect("validated atoms are atoms of the topology")
    }

    /// Whether atoms `a` and `b` are bonded or bonded to a common atom.
    fn related(&self, a: usize, b: usize) -> bool {
        let (a, b) = (self.atom(a), self.atom(b));
        if a.id().instance() != b.id().instance() {
            return false;
        }
        let b = b.index();
        a.neighbors().any(|neighbor| {
            neighbor.index() == b || neighbor.neighbors().any(|next| next.index() == b)
        })
    }

    /// Whether a hydrogen bond may join atoms `a` and `b`: one donates and
    /// the other accepts.
    fn hydrogen_bondable(&self, a: usize, b: usize) -> bool {
        let (a, b) = (self.atom(a), self.atom(b));
        (donates(a) && accepts(b)) || (donates(b) && accepts(a))
    }

    /// Valences and charges outside the builder's table; a polymer's atoms
    /// count only above every valence, unless the options report its open
    /// valences.
    fn valences(&self, issues: &mut Vec<ValidationIssue>) {
        for &target in self.targets {
            let atom = self.atom(target);
            match state(atom) {
                State::Fits => {}
                State::Charge(allowed) => issues.push(ValidationIssue::Charge {
                    atom: index(target),
                    charge: atom.formal_charge(),
                    allowed,
                }),
                State::Valence(valence, allowed) => {
                    let over = allowed.iter().all(|value| usize::from(*value) < valence);
                    if over || self.options.open_polymer_valences_reported() || !in_polymer(atom) {
                        issues.push(ValidationIssue::Valence {
                            atom: index(target),
                            valence,
                            allowed,
                        });
                    }
                }
            }
        }
    }

    /// Bonds far from their ideal length.
    fn bonds(&self, issues: &mut Vec<ValidationIssue>) {
        let tolerance = self.options.bond_tolerance();
        for &target in self.targets {
            let atom = self.atom(target);
            for bond in atom.bonds() {
                let [a, b] = bond.atoms();
                let other = if a.index().index() == target { b } else { a };
                let other_index = other.index().index();
                // Each bond once: a bond of two targets from its lower atom.
                if self.targeted[other_index] && other_index < target {
                    continue;
                }
                let ideal = ideal_bond_length(atom.element(), other.element(), bond.bond().order())
                    .and_then(|ideal| ideal.value_in(CANONICAL_LENGTH_UNIT).ok())
                    .filter(|ideal| *ideal > 0.0);
                let Some(ideal) = ideal else {
                    continue;
                };
                let measured = (self.positions[other_index] - self.positions[target]).norm();
                if (measured / ideal - 1.0).abs() > tolerance {
                    let (low, high) = (target.min(other_index), target.max(other_index));
                    issues.push(ValidationIssue::BondLength {
                        atoms: [index(low), index(high)],
                        length: length(measured),
                        ideal: length(ideal),
                    });
                }
            }
        }
    }

    /// Pairs of atoms far too close, neither bonded nor bonded to a common
    /// atom, found through a grid as wide as the largest least distance.
    fn clashes(&self, issues: &mut Vec<ValidationIssue>) {
        if self.targets.is_empty() {
            return;
        }
        let mut by_element: [Option<Radii>; 119] = [None; 119];
        let radii: Vec<Radii> = self
            .topology
            .atoms()
            .map(|atom| {
                let element = atom.element();
                *by_element[usize::from(element.atomic_number())]
                    .get_or_insert_with(|| Radii::of(element))
            })
            .collect();
        let cutoff = 2.0
            * radii
                .iter()
                .map(|radii| radii.reach(self.options))
                .fold(0.0, f64::max);
        if cutoff <= 0.0 {
            return;
        }
        let mut grid = PointGrid::default();
        grid.build(
            self.positions.iter().enumerate().map(|(atom, &point)| {
                (
                    point,
                    u32::try_from(atom).expect("topology atom counts fit in u32"),
                )
            }),
            bounding_box(self.positions.iter().copied()),
            cutoff,
            self.targets.len(),
        );
        for &target in self.targets {
            let point = self.positions[target];
            grid.for_each_near(&point, |other_point, other| {
                let other = other as usize;
                // Each pair once: a pair of two targets from its lower atom.
                if other == target || (self.targeted[other] && other < target) {
                    return;
                }
                let Some(least) = radii[target].least(radii[other], self.options) else {
                    return;
                };
                let distance = (*other_point - point).norm();
                if distance >= least || self.related(target, other) {
                    return;
                }
                // A donor and an acceptor may overlap further: their roles
                // are read only for pairs that would clash.
                let least = match self.options.hydrogen_bond_allowance_nanometers() {
                    Some(allowance) if self.hydrogen_bondable(target, other) => {
                        let least = (least - allowance).max(0.0);
                        if distance >= least {
                            return;
                        }
                        least
                    }
                    _ => least,
                };
                let (low, high) = (target.min(other), target.max(other));
                issues.push(ValidationIssue::Clash {
                    atoms: [index(low), index(high)],
                    distance: length(distance),
                    minimum: length(least),
                });
            });
        }
    }

    /// Angles far from their centre's shape, at centres that are targets or
    /// bonded to one.
    fn angles(&self, issues: &mut Vec<ValidationIssue>) {
        let tolerance = self.options.angle_tolerance_radians();
        let mut centers: Vec<usize> = self
            .targets
            .iter()
            .flat_map(|&target| {
                std::iter::once(target).chain(
                    self.atom(target)
                        .neighbors()
                        .map(|neighbor| neighbor.index().index()),
                )
            })
            .collect();
        centers.sort_unstable();
        centers.dedup();
        for center in centers {
            let atom = self.atom(center);
            let arms: Vec<usize> = atom
                .bonds()
                .filter(|bond| !matches!(bond.bond().order(), BondOrder::Zero | BondOrder::Dative))
                .map(|bond| {
                    let [a, b] = bond.atoms();
                    if a.index().index() == center { b } else { a }
                        .index()
                        .index()
                })
                .collect();
            if arms.len() < 2 {
                continue;
            }
            // A metal's shape does not follow its domains, and an atom off
            // the builder's valences, as at a chain break, has no shape to
            // hold its angles to.
            let element = atom.element();
            if element.is_metal()
                || !models_lone_pairs(element)
                || !matches!(state(atom), State::Fits)
            {
                continue;
            }
            let ideals = match atom_domains(atom).shape() {
                Some(AtomShape::Linear) => &[180.0][..],
                Some(AtomShape::TrigonalPlanar) => &[120.0],
                Some(AtomShape::Tetrahedral) => &[TETRAHEDRAL],
                Some(AtomShape::TrigonalBipyramidal) => &[90.0, 120.0, 180.0],
                Some(AtomShape::Octahedral) => &[90.0, 180.0],
                _ => continue,
            };
            let center_point = self.positions[center];
            for (k, &a) in arms.iter().enumerate() {
                for &b in &arms[k + 1..] {
                    if !(self.targeted[center] || self.targeted[a] || self.targeted[b]) {
                        continue;
                    }
                    // Angles within three- and four-membered rings.
                    if self.atom(a).neighbors().any(|neighbor| {
                        let neighbor = neighbor.index().index();
                        neighbor == b
                            || (neighbor != center
                                && self
                                    .atom(neighbor)
                                    .neighbors()
                                    .any(|next| next.index().index() == b))
                    }) {
                        continue;
                    }
                    let u = self.positions[a] - center_point;
                    let v = self.positions[b] - center_point;
                    if u.norm() == 0.0 || v.norm() == 0.0 {
                        continue;
                    }
                    let measured = u.cross(v).norm().atan2(u.dot(v));
                    let (ideal, off) = ideals
                        .iter()
                        .map(|ideal: &f64| {
                            let ideal = ideal.to_radians();
                            (ideal, (measured - ideal).abs())
                        })
                        .min_by(|x, y| x.1.total_cmp(&y.1))
                        .expect("shapes have angles");
                    if off > tolerance {
                        let (first, last) = (a.min(b), a.max(b));
                        issues.push(ValidationIssue::Angle {
                            atoms: [index(first), index(center), index(last)],
                            angle: Quantity::new(measured, CANONICAL_ANGLE_UNIT),
                            ideal: Quantity::new(ideal, CANONICAL_ANGLE_UNIT),
                        });
                    }
                }
            }
        }
    }
}

/// Whether `element` donates hydrogen bonds through its hydrogens:
/// nitrogen, oxygen, or sulfur.
fn donor_element(element: Element) -> bool {
    matches!(element, Element::N | Element::O | Element::S)
}

/// Whether `atom` carries a hydrogen: a hydrogen atom bonded to it, or an
/// implicit one.
fn bears_hydrogen(atom: AtomView<'_>) -> bool {
    atom.neighbors()
        .any(|neighbor| neighbor.element() == Element::H)
        || implicit_hydrogen_count(atom) > 0
}

/// Whether `atom` is a hydrogen-bond donor: a hydrogen bonded to nitrogen,
/// oxygen, or sulfur, or such an atom bearing a hydrogen.
fn donates(atom: AtomView<'_>) -> bool {
    let element = atom.element();
    if element == Element::H {
        atom.neighbors()
            .any(|neighbor| donor_element(neighbor.element()))
    } else {
        donor_element(element) && bears_hydrogen(atom)
    }
}

/// Whether `atom` is a hydrogen-bond acceptor: an oxygen, or a nitrogen
/// without hydrogens, of no positive charge with a lone pair that takes a
/// site of its shape. A conjugated nitrogen's lone pair, as an amide's,
/// takes none.
fn accepts(atom: AtomView<'_>) -> bool {
    let lone_pair = || atom.formal_charge() <= 0 && atom_domains(atom).lone_pairs() > 0;
    match atom.element() {
        Element::O => lone_pair(),
        Element::N => !bears_hydrogen(atom) && lone_pair(),
        _ => false,
    }
}

/// The tetrahedral angle, `acos(-1/3)`, in degrees.
const TETRAHEDRAL: f64 = 109.471_220_634_490_7;
