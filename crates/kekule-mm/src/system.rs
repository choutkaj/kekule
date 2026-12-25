//! The validated description of a molecular-mechanics system.

use std::num::NonZeroU16;
use std::sync::Arc;

use kekule::descriptors::atomic_mass;
use kekule::diagnostics::{Countable, IndexOutOfRange, LengthMismatch};
use kekule::topology::{Topology, TopologyAtomIndex};
use kekule::units::{
    Quantity, CANONICAL_CHARGE_UNIT, CANONICAL_ENERGY_UNIT, CANONICAL_LENGTH_UNIT,
    CANONICAL_MOLAR_MASS_UNIT,
};

use crate::error::{finite, non_negative, positive, MmParameter, MmSystemError};
use crate::{
    CosineAngle, CoulombCutoff, Dielectric, DistanceConstraint, HarmonicAngle, HarmonicBond,
    Inversion, PeriodicTorsion, ScaledPair, SigmaMixing, VdwCutoff,
};

/// For each atom `i`, its listed pairs `(j, vdw scale, electrostatics scale)`
/// with `j > i`, sorted by `j`; an exclusion has both scales zero.
///
/// [`MmSystemBuilder::build`] computes it once from the exclusions and scaled
/// pairs; [`MmSystem::clone`](Clone::clone), [`MmSystem::with_charges`] and
/// [`MmSystem::with_electrostatics`] carry it unchanged, since they change
/// neither list.
pub(crate) type PairTable = Vec<Vec<(usize, f64, f64)>>;

/// Sigma, epsilon and mixing as given to the builder.
type LennardJonesInput = (Quantity<Vec<f64>>, Quantity<Vec<f64>>, SigmaMixing);

#[derive(Debug, Clone, PartialEq)]
struct LennardJones {
    sigma: Vec<f64>,
    epsilon: Vec<f64>,
    mixing: SigmaMixing,
}

/// A validated molecular-mechanics system: the terms, nonbonded parameters,
/// constraints and masses of one topology snapshot.
///
/// A system is what a force field's parameters lower to and what exporters
/// read; [`MmPotential`](crate::MmPotential) evaluates it. Atoms are dense
/// [`TopologyAtomIndex`]es of [`Self::topology`], and per-atom arrays are in
/// dense atom order. Terms keep the order they were given in.
///
/// Every atom pair that is neither [excluded](Self::exclusions) nor
/// [scaled](Self::scaled_pairs) interacts at full strength, including pairs
/// in different molecule instances: Lennard-Jones 12-6 when the system has
/// [Lennard-Jones parameters](Self::sigma), and Coulomb when it has
/// [charges](Self::charges). By default no cutoff ends either and the
/// charges interact as in vacuum; [`Self::with_vdw_cutoff`],
/// [`Self::with_coulomb_cutoff`] and [`Self::with_dielectric`] change that.
/// A pair appears at most once, in one of the two lists.
#[derive(Debug, Clone)]
pub struct MmSystem {
    topology: Arc<Topology>,
    bonds: Vec<HarmonicBond>,
    harmonic_angles: Vec<HarmonicAngle>,
    cosine_angles: Vec<CosineAngle>,
    proper_torsions: Vec<PeriodicTorsion>,
    improper_torsions: Vec<PeriodicTorsion>,
    inversions: Vec<Inversion>,
    lennard_jones: Option<LennardJones>,
    vdw_cutoff: VdwCutoff,
    charges: Option<Vec<f64>>,
    coulomb_cutoff: CoulombCutoff,
    dielectric: Dielectric,
    exclusions: Vec<[TopologyAtomIndex; 2]>,
    scaled_pairs: Vec<ScaledPair>,
    constraints: Vec<DistanceConstraint>,
    masses: Option<Vec<f64>>,
    pairs: PairTable,
}

impl MmSystem {
    /// Starts an empty system of `topology`'s atoms.
    pub fn builder(topology: impl Into<Arc<Topology>>) -> MmSystemBuilder {
        MmSystemBuilder {
            topology: topology.into(),
            bonds: Vec::new(),
            harmonic_angles: Vec::new(),
            cosine_angles: Vec::new(),
            proper_torsions: Vec::new(),
            improper_torsions: Vec::new(),
            inversions: Vec::new(),
            lennard_jones: None,
            vdw_cutoff: VdwCutoff::None,
            charges: None,
            coulomb_cutoff: CoulombCutoff::None,
            dielectric: Dielectric::default(),
            exclusions: Vec::new(),
            scaled_pairs: Vec::new(),
            constraints: Vec::new(),
            masses: None,
        }
    }

    /// The topology snapshot whose atoms the system describes.
    pub fn topology(&self) -> &Topology {
        &self.topology
    }

    /// Clones the handle to the bound snapshot, without copying topology data.
    pub fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(&self.topology)
    }

    /// The harmonic bond stretches.
    pub fn bonds(&self) -> &[HarmonicBond] {
        &self.bonds
    }

    /// The harmonic angle bends.
    pub fn harmonic_angles(&self) -> &[HarmonicAngle] {
        &self.harmonic_angles
    }

    /// The cosine-expansion angle bends.
    pub fn cosine_angles(&self) -> &[CosineAngle] {
        &self.cosine_angles
    }

    /// The proper torsions.
    pub fn proper_torsions(&self) -> &[PeriodicTorsion] {
        &self.proper_torsions
    }

    /// The periodic improper torsions.
    pub fn improper_torsions(&self) -> &[PeriodicTorsion] {
        &self.improper_torsions
    }

    /// The inversions.
    pub fn inversions(&self) -> &[Inversion] {
        &self.inversions
    }

    /// The Lennard-Jones sigma of each atom in nm, or `None` without
    /// Lennard-Jones interactions.
    pub fn sigma(&self) -> Option<Quantity<&[f64]>> {
        self.lennard_jones
            .as_ref()
            .map(|lj| Quantity::new(lj.sigma.as_slice(), CANONICAL_LENGTH_UNIT))
    }

    /// The Lennard-Jones epsilon of each atom in kJ/mol, or `None` without
    /// Lennard-Jones interactions.
    pub fn epsilon(&self) -> Option<Quantity<&[f64]>> {
        self.lennard_jones
            .as_ref()
            .map(|lj| Quantity::new(lj.epsilon.as_slice(), CANONICAL_ENERGY_UNIT))
    }

    /// How sigma combines, or `None` without Lennard-Jones interactions.
    pub fn sigma_mixing(&self) -> Option<SigmaMixing> {
        self.lennard_jones.as_ref().map(|lj| lj.mixing)
    }

    /// Which Lennard-Jones pairs are evaluated, and how their energy ends.
    pub const fn vdw_cutoff(&self) -> VdwCutoff {
        self.vdw_cutoff
    }

    /// The partial charge of each atom in e, or `None` for a system without
    /// electrostatics.
    pub fn charges(&self) -> Option<Quantity<&[f64]>> {
        self.charges
            .as_ref()
            .map(|charges| Quantity::new(charges.as_slice(), CANONICAL_CHARGE_UNIT))
    }

    /// Which Coulomb pairs are evaluated, and how their energy ends. It
    /// has no effect on a system without charges.
    pub const fn coulomb_cutoff(&self) -> CoulombCutoff {
        self.coulomb_cutoff
    }

    /// The dielectric that divides the Coulomb energies. It has no effect on
    /// a system without charges.
    pub const fn dielectric(&self) -> Dielectric {
        self.dielectric
    }

    /// The atom pairs without nonbonded interactions.
    pub fn exclusions(&self) -> &[[TopologyAtomIndex; 2]] {
        &self.exclusions
    }

    /// The atom pairs whose nonbonded interactions are scaled.
    pub fn scaled_pairs(&self) -> &[ScaledPair] {
        &self.scaled_pairs
    }

    /// The distance constraints.
    pub fn constraints(&self) -> &[DistanceConstraint] {
        &self.constraints
    }

    /// The mass of each atom in Da, or `None` when they were not given and
    /// an atom's element has no standard atomic weight.
    pub fn masses(&self) -> Option<Quantity<&[f64]>> {
        self.masses
            .as_ref()
            .map(|masses| Quantity::new(masses.as_slice(), CANONICAL_MOLAR_MASS_UNIT))
    }

    /// Replaces the partial charges, in dense topology atom order.
    ///
    /// Use this to evaluate the same valence and van der Waals parameters
    /// with charges from another source. Charges are not checked against
    /// formal charges.
    ///
    /// # Errors
    ///
    /// - [`MmSystemError::NoElectrostatics`] if the system has no charges.
    /// - [`MmSystemError::Unit`] if `charges` are not charges.
    /// - [`MmSystemError::ParameterCountMismatch`] unless there is one per
    ///   atom.
    /// - [`MmSystemError::InvalidParameter`] for a charge that is not finite.
    pub fn with_charges(mut self, charges: Quantity<Vec<f64>>) -> Result<Self, MmSystemError> {
        if self.charges.is_none() {
            return Err(MmSystemError::NoElectrostatics);
        }
        self.charges = Some(checked_charges(self.topology.atom_count(), charges)?);
        Ok(self)
    }

    /// Sets which Lennard-Jones pairs are evaluated and how their energy
    /// ends, for a system a force field was lowered to.
    ///
    /// ```
    /// use kekule::smiles;
    /// use kekule::units::{Quantity, NANOMETER};
    /// use kekule_mm::{CoulombCutoff, Dielectric, MmSystem, VdwCutoff};
    ///
    /// let system = MmSystem::builder(smiles::to_topology("[Na+].[Cl-]")?).build()?;
    /// let system = system
    ///     .with_vdw_cutoff(VdwCutoff::Switched {
    ///         start: Quantity::new(1.0, NANOMETER),
    ///         end: Quantity::new(1.2, NANOMETER),
    ///     })?
    ///     .with_coulomb_cutoff(CoulombCutoff::ShiftedForce(Quantity::new(1.2, NANOMETER)))?
    ///     .with_dielectric(Dielectric::Constant(4.0))?;
    /// assert_eq!(system.dielectric(), Dielectric::Constant(4.0));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// - [`MmSystemError::Unit`] for a distance that is not a length.
    /// - [`MmSystemError::InvalidParameter`] for a distance or multiple that
    ///   is not finite and positive.
    /// - [`MmSystemError::SwitchBeyondCutoff`] for a switch that does not
    ///   start before it ends.
    pub fn with_vdw_cutoff(mut self, cutoff: VdwCutoff) -> Result<Self, MmSystemError> {
        cutoff.range()?;
        self.vdw_cutoff = cutoff;
        Ok(self)
    }

    /// Sets which Coulomb pairs are evaluated and how their energy ends.
    ///
    /// # Errors
    ///
    /// As [`Self::with_vdw_cutoff`].
    pub fn with_coulomb_cutoff(mut self, cutoff: CoulombCutoff) -> Result<Self, MmSystemError> {
        cutoff.range()?;
        self.coulomb_cutoff = cutoff;
        Ok(self)
    }

    /// Sets the dielectric that divides the Coulomb energies.
    ///
    /// # Errors
    ///
    /// - [`MmSystemError::Unit`] for a dielectric per distance that is not an
    ///   inverse length.
    /// - [`MmSystemError::InvalidParameter`] for a dielectric that is not
    ///   finite and positive.
    pub fn with_dielectric(mut self, dielectric: Dielectric) -> Result<Self, MmSystemError> {
        dielectric.value()?;
        self.dielectric = dielectric;
        Ok(self)
    }

    /// Adds Coulomb electrostatics with these partial charges, in dense
    /// topology atom order, to a system built without charges.
    ///
    /// The pair lists stay as they are: an
    /// [exclusion](Self::exclusions) has no Coulomb interaction, a
    /// [scaled pair](Self::scaled_pairs) keeps its electrostatics scale, and
    /// every other pair interacts with scale 1, under the system's
    /// [cutoff](Self::coulomb_cutoff) and [dielectric](Self::dielectric), by
    /// default none and vacuum. [`MmPotential`](crate::MmPotential) then reports the
    /// electrostatics component. A scaled pair whose electrostatics scale is
    /// 0 stays without Coulomb interaction: to change any pair's scale, or to
    /// scale 1-4 pairs, rebuild the system with [`MmSystemBuilder`] and list
    /// them as [`ScaledPair`]s.
    ///
    /// The charges may come from any `kekule::charges::ChargeModel`, as
    /// [`PartialCharges::to_quantity`](kekule::charges::PartialCharges::to_quantity)
    /// returns them. Charges are not checked against formal charges.
    ///
    /// A force field that defines no electrostatics, such as UFF, is not
    /// validated with any charge model: pairing it with one, for example
    /// Gasteiger charges, is the caller's choice. RDKit's UFF has no
    /// electrostatics, and the UFF paper pairs the force field with QEq
    /// charges, not Gasteiger's.
    ///
    /// ```
    /// use kekule::math::Point3;
    /// use kekule::smiles;
    /// use kekule::structure::{Positions, Structure};
    /// use kekule::topology::TopologyAtomIndex;
    /// use kekule::units::{Quantity, ELEMENTARY_CHARGE, NANOMETER};
    /// use kekule_mm::{MmPotential, MmSystem};
    /// use kekule_potentials::{ComponentKey, Potential};
    ///
    /// // Two ions 1 nm apart, with no terms of their own.
    /// let topology = smiles::to_topology("[Na+].[Cl-]")?;
    /// let points = vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)];
    /// let structure = Structure::new(topology, Positions::new(Quantity::new(points, NANOMETER))?)?;
    /// let system = MmSystem::builder(structure.shared_topology())
    ///     .build()?
    ///     .with_electrostatics(Quantity::new(vec![1.0, -1.0], ELEMENTARY_CHARGE))?;
    /// let potential = MmPotential::new(system);
    /// let energy = potential.energy(structure.as_structure_view())?;
    /// let coulomb = energy.component(&ComponentKey::ELECTROSTATICS).unwrap();
    /// // -k_e e^2 / (1 nm), with k_e = 138.935... kJ nm / (mol e^2).
    /// assert!((coulomb.into_value() + 138.935).abs() < 1e-3);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// - [`MmSystemError::ElectrostaticsPresent`] if the system already has
    ///   charges; replace them with [`Self::with_charges`].
    /// - [`MmSystemError::Unit`] if `charges` are not charges.
    /// - [`MmSystemError::ParameterCountMismatch`] unless there is one per
    ///   atom.
    /// - [`MmSystemError::InvalidParameter`] for a charge that is not finite.
    pub fn with_electrostatics(
        mut self,
        charges: Quantity<Vec<f64>>,
    ) -> Result<Self, MmSystemError> {
        if self.charges.is_some() {
            return Err(MmSystemError::ElectrostaticsPresent);
        }
        self.charges = Some(checked_charges(self.topology.atom_count(), charges)?);
        Ok(self)
    }

    /// The listed pairs in the form the nonbonded kernel reads.
    pub(crate) fn pair_table(&self) -> &PairTable {
        &self.pairs
    }
}

/// Collects the parts of an [`MmSystem`]; [`Self::build`] validates them.
///
/// Each setter replaces its whole list or array.
#[derive(Debug, Clone)]
#[must_use]
pub struct MmSystemBuilder {
    topology: Arc<Topology>,
    bonds: Vec<HarmonicBond>,
    harmonic_angles: Vec<HarmonicAngle>,
    cosine_angles: Vec<CosineAngle>,
    proper_torsions: Vec<PeriodicTorsion>,
    improper_torsions: Vec<PeriodicTorsion>,
    inversions: Vec<Inversion>,
    lennard_jones: Option<LennardJonesInput>,
    vdw_cutoff: VdwCutoff,
    charges: Option<Quantity<Vec<f64>>>,
    coulomb_cutoff: CoulombCutoff,
    dielectric: Dielectric,
    exclusions: Vec<[TopologyAtomIndex; 2]>,
    scaled_pairs: Vec<ScaledPair>,
    constraints: Vec<DistanceConstraint>,
    masses: Option<Quantity<Vec<f64>>>,
}

impl MmSystemBuilder {
    /// Sets the bond stretches.
    pub fn with_bonds(mut self, bonds: Vec<HarmonicBond>) -> Self {
        self.bonds = bonds;
        self
    }

    /// Sets the harmonic angle bends.
    pub fn with_harmonic_angles(mut self, angles: Vec<HarmonicAngle>) -> Self {
        self.harmonic_angles = angles;
        self
    }

    /// Sets the cosine-expansion angle bends.
    pub fn with_cosine_angles(mut self, angles: Vec<CosineAngle>) -> Self {
        self.cosine_angles = angles;
        self
    }

    /// Sets the proper torsions.
    pub fn with_proper_torsions(mut self, torsions: Vec<PeriodicTorsion>) -> Self {
        self.proper_torsions = torsions;
        self
    }

    /// Sets the periodic improper torsions.
    pub fn with_improper_torsions(mut self, torsions: Vec<PeriodicTorsion>) -> Self {
        self.improper_torsions = torsions;
        self
    }

    /// Sets the inversions.
    pub fn with_inversions(mut self, inversions: Vec<Inversion>) -> Self {
        self.inversions = inversions;
        self
    }

    /// Gives every atom a Lennard-Jones sigma and epsilon, in dense atom
    /// order, combined by `mixing`.
    pub fn with_lennard_jones(
        mut self,
        sigma: Quantity<Vec<f64>>,
        epsilon: Quantity<Vec<f64>>,
        mixing: SigmaMixing,
    ) -> Self {
        self.lennard_jones = Some((sigma, epsilon, mixing));
        self
    }

    /// Sets which Lennard-Jones pairs are evaluated and how their energy
    /// ends; the default is every pair.
    pub fn with_vdw_cutoff(mut self, cutoff: VdwCutoff) -> Self {
        self.vdw_cutoff = cutoff;
        self
    }

    /// Gives every atom a partial charge, in dense atom order, which adds
    /// Coulomb electrostatics.
    pub fn with_charges(mut self, charges: Quantity<Vec<f64>>) -> Self {
        self.charges = Some(charges);
        self
    }

    /// Sets which Coulomb pairs are evaluated and how their energy ends; the
    /// default is every pair.
    pub fn with_coulomb_cutoff(mut self, cutoff: CoulombCutoff) -> Self {
        self.coulomb_cutoff = cutoff;
        self
    }

    /// Sets the dielectric that divides the Coulomb energies; the default is
    /// vacuum.
    pub fn with_dielectric(mut self, dielectric: Dielectric) -> Self {
        self.dielectric = dielectric;
        self
    }

    /// Sets the atom pairs without nonbonded interactions.
    pub fn with_exclusions(mut self, exclusions: Vec<[TopologyAtomIndex; 2]>) -> Self {
        self.exclusions = exclusions;
        self
    }

    /// Sets the atom pairs whose nonbonded interactions are scaled.
    pub fn with_scaled_pairs(mut self, pairs: Vec<ScaledPair>) -> Self {
        self.scaled_pairs = pairs;
        self
    }

    /// Sets the distance constraints.
    pub fn with_constraints(mut self, constraints: Vec<DistanceConstraint>) -> Self {
        self.constraints = constraints;
        self
    }

    /// Sets every atom's mass, in dense atom order, in place of the standard
    /// atomic weights or isotope masses of the topology's atoms.
    pub fn with_masses(mut self, masses: Quantity<Vec<f64>>) -> Self {
        self.masses = Some(masses);
        self
    }

    /// Validates the parts and builds the system.
    ///
    /// # Errors
    ///
    /// - [`MmSystemError::Unit`] for a per-atom array, cutoff distance or
    ///   dielectric in the wrong unit.
    /// - [`MmSystemError::ParameterCountMismatch`] for a per-atom array
    ///   without one entry per topology atom.
    /// - [`MmSystemError::InvalidParameter`] for a charge that is not
    ///   finite, a negative or nonfinite sigma or epsilon, or a cutoff
    ///   distance or multiple, dielectric or mass that is not finite and
    ///   positive.
    /// - [`MmSystemError::SwitchBeyondCutoff`] for a switched cutoff that
    ///   does not start before it ends.
    /// - [`MmSystemError::InvalidAtom`] for an atom index the topology does
    ///   not have, and [`MmSystemError::RepeatedAtom`] for a term that names
    ///   an atom twice.
    /// - [`MmSystemError::SelfPair`] or [`MmSystemError::DuplicatePair`] for
    ///   an exclusion or scaled pair that names one atom twice or a pair
    ///   listed more than once.
    pub fn build(self) -> Result<MmSystem, MmSystemError> {
        let n = self.topology.atom_count();
        let lennard_jones =
            match self.lennard_jones {
                Some((sigma, epsilon, mixing)) => {
                    let sigma = sigma.into_unit(CANONICAL_LENGTH_UNIT)?.into_value();
                    let epsilon = epsilon.into_unit(CANONICAL_ENERGY_UNIT)?.into_value();
                    for values in [&sigma, &epsilon] {
                        if values.len() != n {
                            return Err(MmSystemError::ParameterCountMismatch(
                                LengthMismatch::new(Countable::VdwParameter, n, values.len()),
                            ));
                        }
                    }
                    for (&s, &e) in sigma.iter().zip(&epsilon) {
                        non_negative(MmParameter::Sigma, s)?;
                        non_negative(MmParameter::Epsilon, e)?;
                    }
                    Some(LennardJones {
                        sigma,
                        epsilon,
                        mixing,
                    })
                }
                None => None,
            };
        self.vdw_cutoff.range()?;
        self.coulomb_cutoff.range()?;
        self.dielectric.value()?;
        let charges = self
            .charges
            .map(|charges| checked_charges(n, charges))
            .transpose()?;
        let masses = match self.masses {
            Some(masses) => {
                let masses = masses.into_unit(CANONICAL_MOLAR_MASS_UNIT)?.into_value();
                if masses.len() != n {
                    return Err(MmSystemError::ParameterCountMismatch(LengthMismatch::new(
                        Countable::Mass,
                        n,
                        masses.len(),
                    )));
                }
                for &mass in &masses {
                    positive(MmParameter::Mass, mass)?;
                }
                Some(masses)
            }
            None => topology_masses(&self.topology),
        };

        for term in &self.bonds {
            check_atoms(term.atoms(), n)?;
        }
        for term in &self.harmonic_angles {
            check_atoms(term.atoms(), n)?;
        }
        for term in &self.cosine_angles {
            check_atoms(term.atoms(), n)?;
        }
        for term in self.proper_torsions.iter().chain(&self.improper_torsions) {
            check_atoms(term.atoms(), n)?;
        }
        for term in &self.inversions {
            check_atoms(term.atoms(), n)?;
        }
        for term in &self.constraints {
            check_atoms(term.atoms(), n)?;
        }

        let pairs = pair_table(n, &self.exclusions, &self.scaled_pairs)?;

        Ok(MmSystem {
            topology: self.topology,
            bonds: self.bonds,
            harmonic_angles: self.harmonic_angles,
            cosine_angles: self.cosine_angles,
            proper_torsions: self.proper_torsions,
            improper_torsions: self.improper_torsions,
            inversions: self.inversions,
            lennard_jones,
            vdw_cutoff: self.vdw_cutoff,
            charges,
            coulomb_cutoff: self.coulomb_cutoff,
            dielectric: self.dielectric,
            exclusions: self.exclusions,
            scaled_pairs: self.scaled_pairs,
            constraints: self.constraints,
            masses,
            pairs,
        })
    }
}

/// The pair table of `n` atoms' exclusions and scaled pairs, after checking
/// that each names two distinct atoms of the topology and that no pair is
/// listed twice.
fn pair_table(
    n: usize,
    exclusions: &[[TopologyAtomIndex; 2]],
    scaled_pairs: &[ScaledPair],
) -> Result<PairTable, MmSystemError> {
    let mut pairs = vec![Vec::new(); n];
    let listed = exclusions.iter().map(|&atoms| (atoms, 0.0, 0.0)).chain(
        scaled_pairs
            .iter()
            .map(|pair| (pair.atoms(), pair.vdw_scale(), pair.electrostatics_scale())),
    );
    for (atoms, vdw, electrostatics) in listed {
        for atom in atoms {
            check_index(atom, n)?;
        }
        let [i, j] = sorted(atoms);
        if i == j {
            return Err(MmSystemError::SelfPair(i));
        }
        pairs[i.index()].push((j.index(), vdw, electrostatics));
    }
    for (i, list) in pairs.iter_mut().enumerate() {
        list.sort_unstable_by_key(|&(j, _, _)| j);
        if let Some(w) = list.windows(2).find(|w| w[0].0 == w[1].0) {
            return Err(MmSystemError::DuplicatePair([index(i), index(w[0].0)]));
        }
    }
    Ok(pairs)
}

/// Charges in e after checking their count and values.
fn checked_charges(n: usize, charges: Quantity<Vec<f64>>) -> Result<Vec<f64>, MmSystemError> {
    let charges = charges.into_unit(CANONICAL_CHARGE_UNIT)?.into_value();
    if charges.len() != n {
        return Err(MmSystemError::ParameterCountMismatch(LengthMismatch::new(
            Countable::PartialCharge,
            n,
            charges.len(),
        )));
    }
    for &charge in &charges {
        finite(MmParameter::Charge, charge)?;
    }
    Ok(charges)
}

/// Standard atomic weights, or isotope masses for labeled atoms, in Da.
fn topology_masses(topology: &Topology) -> Option<Vec<f64>> {
    topology
        .atoms()
        .map(|atom| {
            atomic_mass(atom.element(), atom.isotope().map(NonZeroU16::get))
                .and_then(|mass| mass.value_in(CANONICAL_MOLAR_MASS_UNIT).ok())
        })
        .collect()
}

fn index(i: usize) -> TopologyAtomIndex {
    TopologyAtomIndex::new(u32::try_from(i).expect("topology atom indices fit in u32"))
}

fn check_index(atom: TopologyAtomIndex, n: usize) -> Result<(), MmSystemError> {
    if atom.index() < n {
        Ok(())
    } else {
        Err(MmSystemError::InvalidAtom(IndexOutOfRange::new(
            Countable::Atom,
            atom.index(),
            n,
        )))
    }
}

fn check_atoms<const N: usize>(
    atoms: [TopologyAtomIndex; N],
    n: usize,
) -> Result<(), MmSystemError> {
    for (k, &atom) in atoms.iter().enumerate() {
        check_index(atom, n)?;
        if atoms[..k].contains(&atom) {
            return Err(MmSystemError::RepeatedAtom(atom));
        }
    }
    Ok(())
}

fn sorted([a, b]: [TopologyAtomIndex; 2]) -> [TopologyAtomIndex; 2] {
    if a <= b {
        [a, b]
    } else {
        [b, a]
    }
}
