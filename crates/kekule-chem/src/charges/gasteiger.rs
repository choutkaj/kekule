//! Gasteiger-Marsili partial charges, following `computeGasteigerCharges` in
//! RDKit 2026.03.3 GasteigerCharges.cpp and the parameter tables of
//! GasteigerParams.cpp.
// Copyright Greg Landrum, Rational Discovery LLC and other RDKit contributors.
// BSD 3-Clause; see LICENSE-RDKit in the crate root.

use super::error::{implicit_hydrogens, unparameterized};
use super::{ChargeDetail, ChargeModel, ChargeModelName, ChargeOrigin, MoleculeCharges};
use crate::diagnostics::ChemistryError;
use crate::perception::hybridization::{atom_hybridizations, Hybridization};
use crate::perception::ConjugationPerception;
use crate::perception::Perceived;
use crate::perception::Perception;
use kekule_core::topology::{AtomIndex, Molecule, Topology};
use kekule_core::units::Charge;

/// The damping of the first iteration's charge transfer (RDKit's `DAMP`).
const DAMP: f64 = 0.5;
/// The factor by which each iteration shrinks the damping (`DAMP_SCALE`).
const DAMP_SCALE: f64 = 0.5;
/// The ionization term of hydrogen, used in place of the sum of its
/// parameters (`IONXH`).
const IONXH: f64 = 20.02;

/// The row of the parameter table an atom reads.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Mode {
    /// Hydrogen, `*`.
    Any,
    Sp3,
    Sp2,
    Sp,
    /// A sulfur with one oxygen neighbor and no sp hybridization, `so`.
    SulfurOxide,
    /// A sulfur with two oxygen neighbors and no sp hybridization, `so2`.
    SulfurDioxide,
}

/// The rows of RDKit's `defaultParamData` and `additionalParamData`, in their
/// order: atomic number, mode, and the coefficients `a`, `b` and `c` of the
/// orbital electronegativity `a + b q + c q²` in volts. RDKit's catch-all row
/// `X *` of zeros has no counterpart: an atom it would match has no
/// parameters.
pub(super) const PARAMETERS: [(u8, Mode, [f64; 3]); 31] = [
    (1, Mode::Any, HYDROGEN),
    (6, Mode::Sp3, [7.98, 9.18, 1.88]),
    (6, Mode::Sp2, [8.79, 9.32, 1.51]),
    (6, Mode::Sp, [10.39, 9.45, 0.73]),
    (7, Mode::Sp3, [11.54, 10.82, 1.36]),
    (7, Mode::Sp2, [12.87, 11.15, 0.85]),
    (7, Mode::Sp, [15.68, 11.7, -0.27]),
    (8, Mode::Sp3, [14.18, 12.92, 1.39]),
    (8, Mode::Sp2, [17.07, 13.79, 0.47]),
    (9, Mode::Sp3, [14.66, 13.85, 2.31]),
    (17, Mode::Sp3, [11.00, 9.69, 1.35]),
    (35, Mode::Sp3, [10.08, 8.47, 1.16]),
    (53, Mode::Sp3, [9.9, 7.96, 0.96]),
    (16, Mode::Sp3, [10.14, 9.13, 1.38]),
    (16, Mode::SulfurOxide, [10.14, 9.13, 1.38]),
    (16, Mode::SulfurDioxide, [12.00, 10.81, 1.20]),
    (16, Mode::Sp2, [10.88, 9.49, 1.33]),
    (15, Mode::Sp3, [8.90, 8.24, 0.96]),
    // additionalParamData
    (15, Mode::Sp2, [9.665, 8.530, 0.735]),
    (14, Mode::Sp3, [7.300, 6.567, 0.657]),
    (14, Mode::Sp2, [7.905, 6.748, 0.443]),
    (14, Mode::Sp, [9.065, 7.027, -0.002]),
    (5, Mode::Sp3, [5.980, 6.820, 1.605]),
    (5, Mode::Sp2, [6.420, 6.807, 1.322]),
    (4, Mode::Sp3, [3.845, 6.755, 3.165]),
    (4, Mode::Sp2, [4.005, 6.725, 3.035]),
    (12, Mode::Sp2, [3.565, 5.572, 2.197]),
    (12, Mode::Sp3, [3.300, 5.587, 2.447]),
    (12, Mode::Sp, [4.040, 5.472, 1.823]),
    (13, Mode::Sp3, [5.375, 4.953, 0.867]),
    (13, Mode::Sp2, [5.795, 5.020, 0.695]),
];

/// The parameters of hydrogen, the table's first row, which implicit
/// hydrogens read.
const HYDROGEN: [f64; 3] = [7.17, 6.24, -0.56];

/// The parameters of `element` in `mode`, or `None` without a row.
pub(super) fn parameters(element: u8, mode: Mode) -> Option<[f64; 3]> {
    PARAMETERS
        .iter()
        .find(|&&(number, row, _)| number == element && row == mode)
        .map(|&(_, _, parameters)| parameters)
}

/// Options of the Gasteiger model.
///
/// The default runs RDKit's 12 iterations (its default `nIter`). Each
/// iteration halves the charge transferred, so later ones change the charges
/// less and less.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct GasteigerOptions {
    /// The number of iterations. Zero iterations leave each atom its
    /// initial charge: its formal charge, shared over the conjugated atoms
    /// of its element that rule 4 of [`gasteiger_charges`] collects.
    pub iterations: u32,
}

impl Default for GasteigerOptions {
    fn default() -> Self {
        Self { iterations: 12 }
    }
}

/// A [`ChargeOrigin`] of the Gasteiger model records its options.
impl ChargeDetail for GasteigerOptions {}

/// The Gasteiger charges of a topology's atoms, as [`gasteiger_charges`]
/// computed them.
///
/// The result owns its values and is not tied to the topology.
#[derive(Debug, Clone, PartialEq)]
pub struct GasteigerCharges {
    /// The charge of every atom in e, in atom order (RDKit's
    /// `_GasteigerCharge`).
    pub atom_charges: Vec<f64>,
    /// The total charge of every atom's implicit hydrogens in e, in atom
    /// order, zero for an atom without any (RDKit's `_GasteigerHCharge`).
    /// Each of an atom's implicit hydrogens carries an equal share.
    pub implicit_hydrogen_charges: Vec<f64>,
}

impl GasteigerCharges {
    /// The charge of one atom, or `None` when the topology has no such atom.
    pub fn atom(&self, atom: AtomIndex) -> Option<Charge> {
        self.atom_charges
            .get(atom.index())
            .copied()
            .map(Charge::from_e)
    }
}

/// Computes the Gasteiger-Marsili charges of the atoms and implicit
/// hydrogens of every molecule of `topology`, as RDKit's
/// `computeGasteigerCharges` of Release_2026_03_3 does.
///
/// It reads the molecule's perception and changes nothing. Like
/// [`atom_hybridizations`], it needs perceived conjugation and a known implicit
/// hydrogen count at every atom, which
/// [`Perception::perceive`](crate::perception::Perception::perceive) computes.
/// Implicit and explicit hydrogens are both charged; an atom's implicit
/// hydrogens share one total, which
/// [`GasteigerCharges::implicit_hydrogen_charges`] gives.
///
/// # Rules
///
/// 1. Each atom reads one row of the parameter table, chosen by its element
///    and its RDKit-like hybridization ([`atom_hybridizations`]):
///    sp3, sp2 or sp; otherwise the hydrogen row for a hydrogen; otherwise,
///    for a sulfur, `so2` with exactly two oxygen neighbors, `so` with one,
///    and `sp3` with none or more; otherwise no row.
/// 2. The table holds RDKit's rows verbatim: H; C, N and Si sp3, sp2 and
///    sp; O, B, Be and Al sp3 and sp2; P sp3 and sp2; F, Cl, Br and I sp3;
///    S sp3, sp2, `so` and `so2`; Mg sp3, sp2 and sp.
/// 3. An atom's ionization term is the sum of its three parameters, or
///    20.02 V for any hydrogen.
/// 4. Initial charges are zero, except that each atom with a nonzero formal
///    charge and a still-zero initial charge, in atom order, collects itself
///    and every atom of its element two conjugated bonds away, along two
///    different bonds; an atom reached along two paths is collected twice.
///    Each collected atom's initial charge is the sum of their formal
///    charges, counting repeats, divided by the number collected.
/// 5. Each iteration first takes every atom's electronegativity
///    `χ = a + q (b + c q)` at its current charge. Then, in atom order, an
///    atom's charge changes by the damping times the sum, over its bonded
///    neighbors, of `Δχ / I`, where `Δχ` is the neighbor's
///    electronegativity less the atom's and `I` is the neighbor's
///    ionization term when `Δχ` is negative and the atom's otherwise, plus
///    as many times the same transfer to one implicit hydrogen as the atom
///    has, each hydrogen at the hydrogen row and its share of the total.
///    The implicit hydrogens' total changes by the opposite of their
///    transfer, damped. The damping starts at 0.5 and halves after each
///    iteration.
///
/// The charges of a molecule's atoms and implicit hydrogens sum to its
/// formal charge, unless rule 4 collected an atom twice.
///
/// # Departures from RDKit
///
/// - RDKit gives an atom without a row the zero parameters of its row `X *`,
///   which make the charges of every bonded atom infinite or NaN. Here such
///   atoms fail with
///   [`Unparameterized`](crate::diagnostics::ChemistryErrorKind::Unparameterized),
///   which names them all, unless they have no bonds and no implicit hydrogens,
///   like a sodium cation, which keeps its initial charge as in RDKit. A
///   hydrogen whose hybridization is not that of one bond, such as a bridging
///   hydrogen, has no row here either.
/// - The molecule is read as drawn, without RDKit's sanitization, and the
///   caveats of [`atom_hybridizations`] carry over, including the
///   failure of a dative bond without exactly one metal endpoint.
/// - Conjugation comes from Kekule's perception, so its
///   differences from RDKit's carry over into rule 4 and the hybridizations.
/// - When rule 4 collects an atom twice, as for two opposite atoms of a
///   four-membered conjugated ring, the charges need not sum to the formal
///   charge. This function returns RDKit's charges unchanged; the
///   [`Gasteiger`] model then fails with
///   [`ChargeSum`](crate::diagnostics::ChemistryErrorKind::ChargeSum).
/// - Neighbors are summed in Kekule's bond order rather than RDKit's, which
///   can change a charge in its last bits.
///
/// ```
/// use kekule::charges::{gasteiger_charges_with, GasteigerOptions};
///
/// // One iteration of methane by hand: carbon's 7.98 V against hydrogen's
/// // 7.17 V, over hydrogen's ionization term of 20.02 V, damped by half.
/// let methane = kekule::smiles::read("C")?;
/// let perception = kekule::perception::Perception::perceive(&methane)?;
/// let charges = gasteiger_charges_with(&methane, &perception, &GasteigerOptions { iterations: 1 })?;
/// let carbon = -4.0 * 0.81 / 20.02 * 0.5;
/// assert!((charges.atom_charges[0] - carbon).abs() < 1e-12);
/// assert!((charges.implicit_hydrogen_charges[0] + carbon).abs() < 1e-12);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// [`TopologyMismatch`](crate::diagnostics::ChemistryErrorKind::TopologyMismatch)
/// when `perception` was computed for another topology. Otherwise:
///
/// A [`ChemistryError`]:
/// - the failure of [`atom_hybridizations`] when conjugation or an implicit
///   hydrogen count is not perceived, or for a dative bond without exactly
///   one metal endpoint.
/// - [`Unparameterized`](crate::diagnostics::ChemistryErrorKind::Unparameterized)
///   for atoms without a row, as above.
pub fn gasteiger_charges(
    topology: &Topology,
    perception: &Perception,
) -> Result<GasteigerCharges, ChemistryError> {
    gasteiger_charges_with(topology, perception, &Default::default())
}

/// [`gasteiger_charges()`] under `options`.
///
/// # Errors
///
/// As [`gasteiger_charges()`].
pub fn gasteiger_charges_with(
    topology: &Topology,
    perception: &Perception,
    options: &GasteigerOptions,
) -> Result<GasteigerCharges, ChemistryError> {
    let molecule = Perceived::paired(topology, perception)?;
    let hybridizations = atom_hybridizations(topology, perception)?;
    let conjugation = molecule
        .perception()
        .conjugation()
        .expect("hybridization requires installed conjugation");
    let atom_count = molecule.atom_count();
    let mut hydrogens = Vec::with_capacity(atom_count);
    let mut rows = Vec::with_capacity(atom_count);
    let mut unparameterized_atoms = Vec::new();
    for (atom, data) in molecule.atoms() {
        let count = molecule
            .implicit_hydrogens(atom)
            .expect("hybridization requires known implicit hydrogen counts");
        let hybridization = hybridizations
            .atom(atom)
            .expect("hybridizations cover every atom");
        let number = data.element().atomic_number();
        let row = mode(&molecule, atom, number, hybridization).and_then(|m| parameters(number, m));
        if row.is_none() && (count > 0 || bonded(&molecule, atom)) {
            unparameterized_atoms.push(atom);
        }
        hydrogens.push(count);
        rows.push(row.map(|row| {
            let ionization = if number == 1 {
                IONXH
            } else {
                row[0] + row[1] + row[2]
            };
            (row, ionization)
        }));
    }
    if !unparameterized_atoms.is_empty() {
        return Err(unparameterized(
            Gasteiger::NAME,
            unparameterized_atoms.into_boxed_slice(),
        ));
    }

    let mut charges = initial_charges(&molecule, conjugation);
    let mut hydrogen_charges = vec![0.0; atom_count];
    // An atom without a row has no bonds and no hydrogens, so nothing reads
    // its electronegativity or ionization term, which RDKit's zero row sets.
    let parameters = |index: usize| rows[index].unwrap_or(([0.0; 3], 0.0));
    let mut electronegativity = vec![0.0; atom_count];
    let mut damp = DAMP;
    for _ in 0..options.iterations {
        for (index, chi) in electronegativity.iter_mut().enumerate() {
            let ([a, b, c], _) = parameters(index);
            let q = charges[index];
            *chi = a + q * (b + c * q);
        }
        for atom in molecule.atom_indices() {
            let index = atom.index();
            let (_, ionization) = parameters(index);
            let mut dq = 0.0;
            for (_, bond) in molecule
                .incident_bonds(atom)
                .expect("atom indices come from this topology")
            {
                let neighbour = bond
                    .other_atom(atom)
                    .expect("the bond joins the atom")
                    .index();
                let dx = electronegativity[neighbour] - electronegativity[index];
                let sign = if dx < 0.0 { 0.0 } else { 1.0 };
                let (_, other) = parameters(neighbour);
                dq += dx / ((sign * (ionization - other)) + other);
            }
            let count = hydrogens[index];
            if count > 0 {
                let count = count as f64;
                let q = hydrogen_charges[index] / count;
                let [a, b, c] = HYDROGEN;
                let dx = (a + q * (b + c * q)) - electronegativity[index];
                let sign = if dx < 0.0 { 0.0 } else { 1.0 };
                let transfer = dx / ((sign * (ionization - IONXH)) + IONXH);
                dq += count * transfer;
                hydrogen_charges[index] -= count * transfer * damp;
            }
            charges[index] += damp * dq;
        }
        damp *= DAMP_SCALE;
    }
    Ok(GasteigerCharges {
        atom_charges: charges,
        implicit_hydrogen_charges: hydrogen_charges,
    })
}

/// Rule 1: the row `atom` reads, by its element and hybridization.
fn mode(
    molecule: &Topology,
    atom: AtomIndex,
    number: u8,
    hybridization: Hybridization,
) -> Option<Mode> {
    match hybridization {
        Hybridization::Sp3 => Some(Mode::Sp3),
        Hybridization::Sp2 => Some(Mode::Sp2),
        Hybridization::Sp => Some(Mode::Sp),
        _ if number == 1 => Some(Mode::Any),
        _ if number == 16 => {
            let oxygens = molecule
                .neighbors(atom)
                .expect("atom indices come from this topology")
                .filter(|&neighbour| {
                    molecule
                        .atom(neighbour)
                        .expect("bonds join atoms of the topology")
                        .element()
                        .atomic_number()
                        == 8
                })
                .count();
            Some(match oxygens {
                2 => Mode::SulfurDioxide,
                1 => Mode::SulfurOxide,
                _ => Mode::Sp3,
            })
        }
        _ => None,
    }
}

fn bonded(molecule: &Topology, atom: AtomIndex) -> bool {
    molecule
        .incident_bonds(atom)
        .expect("atom indices come from this topology")
        .len()
        > 0
}

/// Rule 4, RDKit's `splitChargeConjugated`.
fn initial_charges(molecule: &Topology, conjugation: &ConjugationPerception) -> Vec<f64> {
    let mut charges = vec![0.0_f64; molecule.atom_count()];
    for (atom, data) in molecule.atoms() {
        let mut formal = f64::from(data.formal_charge());
        if formal.abs() <= f64::EPSILON || charges[atom.index()].abs() >= f64::EPSILON {
            continue;
        }
        let element = data.element().atomic_number();
        let mut collected = vec![atom];
        for (first, bond) in molecule
            .incident_bonds(atom)
            .expect("atom indices come from this topology")
        {
            if !conjugation.bond_is_conjugated(first) {
                continue;
            }
            let middle = bond.other_atom(atom).expect("the bond joins the atom");
            for (second, bond) in molecule
                .incident_bonds(middle)
                .expect("bonds join atoms of the topology")
            {
                if second == first || !conjugation.bond_is_conjugated(second) {
                    continue;
                }
                let end = bond.other_atom(middle).expect("the bond joins the atom");
                let end_data = molecule
                    .atom(end)
                    .expect("bonds join atoms of the topology");
                if end_data.element().atomic_number() == element {
                    formal += f64::from(end_data.formal_charge());
                    collected.push(end);
                }
            }
        }
        let share = formal / collected.len() as f64;
        for atom in collected {
            charges[atom.index()] = share;
        }
    }
    charges
}

/// The charge model `kekule.gasteiger`: [`gasteiger_charges`] of a private,
/// perceived copy of each molecule, whose hydrogens must all be atoms.
///
/// Each molecule is copied out ([`Molecule::to_topology`]) and perceived with
/// [`Perception::perceive`](crate::perception::Perception::perceive), so the
/// input needs no perception and is not changed. A molecule with implicit
/// hydrogens fails, so every molecule's charges sum over its own atoms. Origins
/// record the [`GasteigerOptions`] as detail.
///
/// The charges are RDKit's, with the departures [`gasteiger_charges`] lists;
/// one of them fails here with
/// [`ChargeSum`](crate::diagnostics::ChemistryErrorKind::ChargeSum).
///
/// # Errors
///
/// [`assign`](super::assign) fails with a [`ChemistryError`] of kind
/// [`ChargeModel`](crate::diagnostics::ChemistryErrorKind::ChargeModel) naming
/// the molecule, with a [`ChemistryError`] source naming atoms by topology
/// index: perception failed, atoms have implicit hydrogens, or an error of
/// [`gasteiger_charges`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Gasteiger {
    /// The model's options.
    pub options: GasteigerOptions,
}

impl Gasteiger {
    const NAME: ChargeModelName = ChargeModelName::from_static("kekule.gasteiger");

    /// The model with `options`.
    pub const fn new(options: GasteigerOptions) -> Self {
        Self { options }
    }

    fn molecule_charges(&self, molecule: Molecule<'_>) -> Result<Vec<f64>, ChemistryError> {
        let atoms = molecule.atom_indices();
        let (copy, _) = molecule.to_topology();
        let perception = Perception::perceive(&copy)
            .map_err(|error| error.mapped(atoms, molecule.bond_indices()))?;
        let implicit: Vec<_> = copy
            .atom_indices()
            .filter(|&atom| perception.implicit_hydrogens(atom) != Some(0))
            .map(|atom| atoms[atom.index()])
            .collect();
        if !implicit.is_empty() {
            return Err(implicit_hydrogens(implicit.into_boxed_slice()));
        }
        gasteiger_charges_with(&copy, &perception, &self.options)
            .map(|charges| charges.atom_charges)
            .map_err(|error| error.mapped(atoms, molecule.bond_indices()))
    }
}

impl ChargeModel for Gasteiger {
    fn name(&self) -> ChargeModelName {
        Self::NAME
    }

    fn charge(&self, molecule: Molecule<'_>) -> Result<MoleculeCharges, ChemistryError> {
        let charges = self
            .molecule_charges(molecule)
            .map_err(ChemistryError::charge_model)?;
        Ok(MoleculeCharges::new(
            charges,
            ChargeOrigin::new(Self::NAME).with_detail(self.options),
        ))
    }
}
