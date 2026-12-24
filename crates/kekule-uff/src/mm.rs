//! Lowering of UFF parameters to a `kekule-mm` system.

use kekule::topology::{InstanceAtomId, Topology, TopologyAtomIndex};
use kekule::units::{Quantity, CANONICAL_ENERGY_UNIT, CANONICAL_LENGTH_UNIT};
use kekule_mm::{
    CosineAngle, CosineAngleForm, FourierTerm, HarmonicBond, Inversion, MmSystem, MmSystemError,
    PeriodicTorsion, SigmaMixing, VdwCutoff,
};

use crate::UffParameters;

/// RDKit evaluates a van der Waals pair only within this multiple of its
/// minimum-energy distance.
const VDW_CUTOFF: f64 = 10.0;

/// `2^(-1/6)`: a Lennard-Jones sigma per unit of UFF's minimum distance.
const SIGMA_PER_MINIMUM: f64 = 0.890_898_718_140_339_3;

#[cfg_attr(docsrs, doc(cfg(feature = "mm")))]
impl UffParameters {
    /// Lowers the parameters to a molecular-mechanics system of the same
    /// topology, which [`kekule_mm::MmPotential`] evaluates.
    ///
    /// Bonds become harmonic bonds, angles cosine angles (the general form
    /// with its coefficients computed from the natural angle, or the periodic
    /// form with RDKit's collapse penalty), torsions single-term periodic
    /// torsions, and inversions inversions, each list in the order of this
    /// result: `system.bonds()[i]` is [`Self::bonds`]`()[i]`, and likewise for
    /// angles, torsions (the system's proper torsions) and inversions. The
    /// van der Waals interaction is Lennard-Jones with sigma
    /// `2^(-1/6)` times the [minimum distance](crate::UffAtomType::vdw_distance),
    /// combined geometrically, and a cutoff at ten minimum distances. The
    /// system's exclusions are the [excluded pairs](Self::excluded_pairs),
    /// each as dense indices in ascending order, sorted by dense index, with
    /// duplicates removed.
    /// The system has no charges, so it has no electrostatics, and its masses
    /// are the topology's standard atomic weights.
    ///
    /// UFF defines no electrostatics. To add vacuum Coulomb interactions with
    /// charges from any `kekule::charges` model, pass them to
    /// [`MmSystem::with_electrostatics`]: excluded 1-2 and 1-3 pairs then
    /// have none, and every other pair, 1-4 pairs included, interacts at full
    /// strength, as UFF's 1-4 van der Waals pairs do. This pairing is the
    /// caller's choice and is validated against no reference: RDKit's UFF
    /// has no electrostatics, and the UFF paper pairs the force field with
    /// QEq charges, which kekule does not provide.
    /// `kekule::charges::EeqGraph` covers every element that UFF does;
    /// Gasteiger covers 15.
    ///
    /// ```
    /// use kekule::charges::{self, Gasteiger};
    /// use kekule::{math::Point3, smiles, structure::{Positions, Structure}};
    /// use kekule::units::{Quantity, NANOMETER};
    /// use kekule_mm::MmPotential;
    /// use kekule_potentials::{ComponentKey, Potential};
    ///
    /// // Hydrogen fluoride, H0 F1, at 0.092 nm.
    /// let topology = smiles::to_topology("[H]F")?;
    /// let points = vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.092, 0.0, 0.0)];
    /// let structure = Structure::new(topology, Positions::new(Quantity::new(points, NANOMETER))?)?;
    ///
    /// let parameters = kekule_uff::parameterize(structure.as_structure_view())?;
    /// let q = charges::assign(&Gasteiger::default(), structure.shared_topology())?;
    /// let system = parameters.to_mm_system()?.with_electrostatics(q.to_quantity())?;
    /// let potential = MmPotential::new(system);
    /// assert_eq!(potential.component_keys().len(), 6);
    /// // The one pair is bonded, so excluded: no Coulomb energy.
    /// let energy = potential.energy(structure.as_structure_view())?;
    /// assert_eq!(energy.component(&ComponentKey::ELECTROSTATICS).unwrap().into_value(), 0.0);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// [`MmSystemError::InvalidParameter`] for a parameter that is not
    /// finite.
    ///
    /// # Example
    ///
    /// A stretched hydrogen molecule has only a bond-stretch energy.
    ///
    /// ```
    /// use kekule::{math::Point3, smiles, structure::{Positions, Structure}};
    /// use kekule::units::{Quantity, NANOMETER};
    /// use kekule_mm::MmPotential;
    /// use kekule_potentials::{ComponentKey, Potential};
    ///
    /// let topology = smiles::to_topology("[H][H]")?;
    /// let points = vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.1, 0.0, 0.0)];
    /// let structure = Structure::new(topology, Positions::new(Quantity::new(points, NANOMETER))?)?;
    ///
    /// let parameters = kekule_uff::parameterize(structure.as_structure_view())?;
    /// let potential = MmPotential::new(parameters.to_mm_system()?);
    /// let energy = potential.energy(structure.as_structure_view())?;
    ///
    /// let bond = &parameters.bonds()[0];
    /// let stretch = 0.1 - bond.length().into_value();
    /// let expected = bond.k().into_value() / 2.0 * stretch * stretch;
    /// assert!((energy.total().into_value() - expected).abs() < 1e-9);
    /// assert_eq!(energy.component(&ComponentKey::VAN_DER_WAALS).unwrap().into_value(), 0.0);
    /// assert_eq!(potential.component_keys().len(), 5);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn to_mm_system(&self) -> Result<MmSystem, MmSystemError> {
        let topology = self.topology();
        let bonds = self
            .bonds()
            .iter()
            .map(|bond| HarmonicBond::new(dense(topology, bond.atoms()), bond.k(), bond.length()))
            .collect::<Result<_, _>>()?;
        let angles = self
            .angles()
            .iter()
            .map(|angle| {
                let form = match angle.periodicity() {
                    Some(n) => CosineAngleForm::Periodic {
                        n,
                        theta0: angle.angle(),
                    },
                    None => {
                        let theta0 = angle.angle().into_value();
                        let (sin, cos) = theta0.sin_cos();
                        let c2 = 1.0 / (4.0 * (sin * sin).max(1e-8));
                        let c1 = -4.0 * c2 * cos;
                        let c0 = c2 * (2.0 * cos * cos + 1.0);
                        CosineAngleForm::General {
                            coefficients: [c0, c1, c2],
                        }
                    }
                };
                CosineAngle::new(dense(topology, angle.atoms()), angle.k(), form)
            })
            .collect::<Result<_, _>>()?;
        let torsions = self
            .torsions()
            .iter()
            .map(|torsion| {
                let term = FourierTerm::new(
                    torsion.k(),
                    u32::from(torsion.periodicity()),
                    torsion.phase(),
                )?;
                Ok(PeriodicTorsion::new(
                    dense(topology, torsion.atoms()),
                    vec![term],
                ))
            })
            .collect::<Result<_, MmSystemError>>()?;
        let inversions = self
            .inversions()
            .iter()
            .map(|inversion| {
                Inversion::new(
                    dense(topology, inversion.atoms()),
                    inversion.k(),
                    inversion.coefficients(),
                )
            })
            .collect::<Result<_, _>>()?;
        // Each pair and the list sorted by dense index, duplicates removed.
        let mut exclusions = self
            .excluded_pairs()
            .iter()
            .map(|&pair| {
                let mut pair = dense(topology, pair);
                pair.sort_unstable();
                pair
            })
            .collect::<Vec<_>>();
        exclusions.sort_unstable();
        exclusions.dedup();
        let types = self.atom_types();
        let sigma = types
            .iter()
            .map(|t| t.vdw_distance().into_value() * SIGMA_PER_MINIMUM)
            .collect();
        let epsilon = types.iter().map(|t| t.vdw_depth().into_value()).collect();
        MmSystem::builder(self.shared_topology())
            .with_bonds(bonds)
            .with_cosine_angles(angles)
            .with_proper_torsions(torsions)
            .with_inversions(inversions)
            .with_lennard_jones(
                Quantity::new(sigma, CANONICAL_LENGTH_UNIT),
                Quantity::new(epsilon, CANONICAL_ENERGY_UNIT),
                SigmaMixing::Geometric,
            )
            .with_vdw_cutoff(VdwCutoff::SigmaMultiple(VDW_CUTOFF / SIGMA_PER_MINIMUM))
            .with_exclusions(exclusions)
            .build()
    }
}

/// Dense topology indices of parameterized atoms.
fn dense<const N: usize>(
    topology: &Topology,
    atoms: [InstanceAtomId; N],
) -> [TopologyAtomIndex; N] {
    atoms.map(|atom| {
        topology
            .atom_index(atom)
            .expect("parameterized atoms belong to the parameterized topology")
    })
}
