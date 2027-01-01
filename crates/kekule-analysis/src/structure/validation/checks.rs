//! The checks of structure validation.

use crate::build::placement::{
    atom_domains, builder_charges, builder_valences, ideal_bond_length, implicit_hydrogen_count,
    models_lone_pairs, AtomShape,
};
use kekule_core::diagnostics::TopologyMismatch;
use kekule_core::fixed_u32_id::FixedId;
use kekule_core::math::{self, bounding_box, Point3, PointGrid};
use kekule_core::molecule::Atom;
use kekule_core::molecule::{BondOrder, Element};
use kekule_core::structure::StructureView;
use kekule_core::topology::{AtomIndex, AtomSelection, MoleculeClass, Topology};
use kekule_core::units::{Angle, Length};

use super::{ValidationIssue, ValidationOptions, ValidationReport};
use crate::diagnostics::AnalysisError;

#[cfg(doc)]
use crate::diagnostics::AnalysisErrorKind;

/// Validates the chemistry and geometry of the structure `view` shows around
/// `atoms`, or of every atom when `None`, against the options. An issue is
/// reported when one of its atoms is among `atoms`; the
/// [module](super) describes each check.
///
/// Uses the default options; [`validate_with()`] takes others.
///
/// # Errors
///
/// [`AnalysisErrorKind::InvalidValidationOption`] when a threshold of the options is
/// outside its range, and [`AnalysisErrorKind::TopologyMismatch`] when `atoms`
/// belongs to another topology layout.
pub fn validate<'v>(
    view: impl Into<StructureView<'v>>,
    atoms: Option<&AtomSelection>,
) -> Result<ValidationReport, AnalysisError> {
    let view = view.into();
    validate_with(view, atoms, &Default::default())
}

/// [`validate()`] under `options`.
///
/// # Errors
///
/// As [`validate()`].
pub fn validate_with<'v>(
    view: impl Into<StructureView<'v>>,
    atoms: Option<&AtomSelection>,
    options: &ValidationOptions,
) -> Result<ValidationReport, AnalysisError> {
    let view = view.into();
    options.check()?;
    let topology = view.topology();
    let count = topology.atom_count();
    let targets: Vec<usize> = match atoms {
        Some(selection) => {
            selection
                .ensure_compatible(topology)
                .map_err(|_| AnalysisError::topology_mismatch(TopologyMismatch::Selection))?;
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
        positions: view.positions().values(),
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
    /// In nm.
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
fn state(topology: &Topology, atom: AtomIndex) -> State {
    let value = atom_of(topology, atom);
    let Some(charges) = builder_charges(value.element()) else {
        return State::Fits;
    };
    let Some(valences) = builder_valences(value.element(), value.formal_charge()) else {
        return State::Charge(charges);
    };
    let bonded: usize = bonds_of(topology, atom)
        .map(|(_, bond)| usize::from(bond.order().valence()))
        .sum();
    let radical = value
        .radical()
        .map_or(0, |radical| usize::from(radical.electron_count()));
    let valence = bonded + radical + hydrogens_of(topology, atom);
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
fn in_polymer(topology: &Topology, atom: AtomIndex) -> bool {
    matches!(
        topology.molecule_of(atom).map(|molecule| molecule.class()),
        Some(
            MoleculeClass::Protein
                | MoleculeClass::Dna
                | MoleculeClass::Rna
                | MoleculeClass::Carbohydrate
        )
    )
}

fn index(atom: usize) -> AtomIndex {
    AtomIndex::from_index(atom)
}

/// The atom at `atom`, which validation has checked.
fn atom_of(topology: &Topology, atom: AtomIndex) -> &Atom {
    topology
        .atom(atom)
        .expect("validated atoms are atoms of the topology")
}

/// The bonds of `atom`, which validation has checked.
fn bonds_of(
    topology: &Topology,
    atom: AtomIndex,
) -> impl Iterator<
    Item = (
        kekule_core::topology::BondIndex,
        &kekule_core::molecule::Bond,
    ),
> + '_ {
    topology.incident_bonds(atom).into_iter().flatten()
}

/// The neighbors of `atom`, which validation has checked.
fn neighbors_of(topology: &Topology, atom: AtomIndex) -> impl Iterator<Item = AtomIndex> + '_ {
    topology.neighbors(atom).into_iter().flatten()
}

/// The implicit hydrogens of `atom`, which validation has checked.
fn hydrogens_of(topology: &Topology, atom: AtomIndex) -> usize {
    implicit_hydrogen_count(topology, atom).unwrap_or(0)
}

fn element_of(topology: &Topology, atom: AtomIndex) -> Element {
    atom_of(topology, atom).element()
}

/// The radii of an element, in nm, that its least
/// distances take.
#[derive(Debug, Clone, Copy)]
struct Radii {
    metal: bool,
    /// The element's display radius ([`Element::display_radius`]).
    van_der_waals: Option<f64>,
    /// Cordero's covalent radius.
    covalent: Option<f64>,
}

impl Radii {
    fn of(element: Element) -> Self {
        Self {
            metal: element.is_metal(),
            van_der_waals: element.display_radius().map(Length::as_nm),
            covalent: element.covalent_radius().map(Length::as_nm),
        }
    }

    /// The least distance between atoms of radii `self` and `other`: a
    /// fraction of their van der Waals radii, or of their covalent radii
    /// where one is a metal or lacks a van der Waals radius.
    fn least(self, other: Self, options: &ValidationOptions) -> Option<f64> {
        match (self.van_der_waals, other.van_der_waals) {
            (Some(a), Some(b)) if !(self.metal || other.metal) => {
                Some(options.clash_fraction * (a + b))
            }
            _ => Some(options.metal_clash_fraction * (self.covalent? + other.covalent?)),
        }
    }

    /// No least distance exceeds the sum of its two atoms' reaches.
    fn reach(self, options: &ValidationOptions) -> f64 {
        let van_der_waals = self
            .van_der_waals
            .map_or(0.0, |radius| options.clash_fraction * radius);
        let covalent = self
            .covalent
            .map_or(0.0, |radius| options.metal_clash_fraction * radius);
        van_der_waals.max(covalent)
    }
}

impl Scope<'_> {
    /// Whether atoms `a` and `b` are bonded or bonded to a common atom.
    fn related(&self, a: usize, b: usize) -> bool {
        let b = index(b);
        neighbors_of(self.topology, index(a)).any(|neighbor| {
            neighbor == b || neighbors_of(self.topology, neighbor).any(|next| next == b)
        })
    }

    /// Whether a hydrogen bond may join atoms `a` and `b`: one donates and
    /// the other accepts.
    fn hydrogen_bondable(&self, a: usize, b: usize) -> bool {
        let (topology, a, b) = (self.topology, index(a), index(b));
        (donates(topology, a) && accepts(topology, b))
            || (donates(topology, b) && accepts(topology, a))
    }

    /// Valences and charges outside the builder's table; a polymer's atoms
    /// count only above every valence, unless the options report its open
    /// valences.
    fn valences(&self, issues: &mut Vec<ValidationIssue>) {
        for &target in self.targets {
            let atom = index(target);
            match state(self.topology, atom) {
                State::Fits => {}
                State::Charge(allowed) => issues.push(ValidationIssue::Charge {
                    atom,
                    charge: atom_of(self.topology, atom).formal_charge(),
                    allowed,
                }),
                State::Valence(valence, allowed) => {
                    let over = allowed.iter().all(|value| usize::from(*value) < valence);
                    if over
                        || self.options.open_polymer_valences_reported
                        || !in_polymer(self.topology, atom)
                    {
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
        let tolerance = self.options.bond_tolerance;
        for &target in self.targets {
            let atom = index(target);
            for (_, bond) in bonds_of(self.topology, atom) {
                let other = bond.other_atom(atom).expect("the bond joins the atom");
                let other_index = other.index();
                // Each bond once: a bond of two targets from its lower atom.
                // Coordination's length depends on the metal's environment.
                if (self.targeted[other_index] && other_index < target)
                    || bond.order() == BondOrder::Dative
                {
                    continue;
                }
                let ideal = ideal_bond_length(
                    element_of(self.topology, atom),
                    element_of(self.topology, other),
                    bond.order(),
                )
                .map(Length::as_nm)
                .filter(|ideal| *ideal > 0.0);
                let Some(ideal) = ideal else {
                    continue;
                };
                let measured = (self.positions[other_index] - self.positions[target]).norm();
                if (measured / ideal - 1.0).abs() > tolerance {
                    let (low, high) = (target.min(other_index), target.max(other_index));
                    issues.push(ValidationIssue::BondLength {
                        atoms: [index(low), index(high)],
                        length: Length::from_nm(measured),
                        ideal: Length::from_nm(ideal),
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
            .map(|(_, atom)| {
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
                let least = match self.options.hydrogen_bond_allowance {
                    Some(allowance) if self.hydrogen_bondable(target, other) => {
                        let least = (least - allowance.as_nm()).max(0.0);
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
                    distance: Length::from_nm(distance),
                    minimum: Length::from_nm(least),
                });
            });
        }
    }

    /// Angles far from their centre's shape, at centres that are targets or
    /// bonded to one.
    fn angles(&self, issues: &mut Vec<ValidationIssue>) {
        let tolerance = self.options.angle_tolerance.as_radians();
        let mut centers: Vec<usize> = self
            .targets
            .iter()
            .flat_map(|&target| {
                std::iter::once(target).chain(
                    neighbors_of(self.topology, index(target)).map(|neighbor| neighbor.index()),
                )
            })
            .collect();
        centers.sort_unstable();
        centers.dedup();
        for center in centers {
            let atom = index(center);
            let arms: Vec<usize> = bonds_of(self.topology, atom)
                .filter(|(_, bond)| !matches!(bond.order(), BondOrder::Zero | BondOrder::Dative))
                .map(|(_, bond)| {
                    bond.other_atom(atom)
                        .expect("the bond joins the atom")
                        .index()
                })
                .collect();
            if arms.len() < 2 {
                continue;
            }
            // A metal's shape does not follow its domains, and an atom off
            // the builder's valences, as at a chain break, has no shape to
            // hold its angles to.
            let element = element_of(self.topology, atom);
            if element.is_metal()
                || !models_lone_pairs(element)
                || !matches!(state(self.topology, atom), State::Fits)
            {
                continue;
            }
            let ideals = match atom_domains(self.topology, atom).and_then(|d| d.shape) {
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
                    if neighbors_of(self.topology, index(a)).any(|neighbor| {
                        neighbor.index() == b
                            || (neighbor.index() != center
                                && neighbors_of(self.topology, neighbor)
                                    .any(|next| next.index() == b))
                    }) {
                        continue;
                    }
                    let Some(measured) =
                        math::angle(self.positions[a], center_point, self.positions[b])
                    else {
                        continue;
                    };
                    let measured = measured.as_radians();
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
                            angle: Angle::from_radians(measured),
                            ideal: Angle::from_radians(ideal),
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
fn bears_hydrogen(topology: &Topology, atom: AtomIndex) -> bool {
    neighbors_of(topology, atom).any(|neighbor| element_of(topology, neighbor) == Element::H)
        || hydrogens_of(topology, atom) > 0
}

/// Whether `atom` is a hydrogen-bond donor: a hydrogen bonded to nitrogen,
/// oxygen, or sulfur, or such an atom bearing a hydrogen.
fn donates(topology: &Topology, atom: AtomIndex) -> bool {
    let element = element_of(topology, atom);
    if element == Element::H {
        neighbors_of(topology, atom).any(|neighbor| donor_element(element_of(topology, neighbor)))
    } else {
        donor_element(element) && bears_hydrogen(topology, atom)
    }
}

/// Whether `atom` is a hydrogen-bond acceptor: an oxygen, or a nitrogen
/// without hydrogens, of no positive charge with a lone pair that takes a
/// site of its shape. A conjugated nitrogen's lone pair, as an amide's,
/// takes none.
fn accepts(topology: &Topology, atom: AtomIndex) -> bool {
    let lone_pair = || {
        atom_of(topology, atom).formal_charge() <= 0
            && atom_domains(topology, atom).is_some_and(|domains| domains.lone_pairs > 0)
    };
    match element_of(topology, atom) {
        Element::O => lone_pair(),
        Element::N => !bears_hydrogen(topology, atom) && lone_pair(),
        _ => false,
    }
}

/// The tetrahedral angle, `acos(-1/3)`, in degrees.
const TETRAHEDRAL: f64 = 109.471_220_634_490_7;
