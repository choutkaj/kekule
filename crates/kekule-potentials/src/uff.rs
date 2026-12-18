//! UFF energies and gradients from a [`UffParameters`].
//!
//! [`UffPotential::new`] lowers a parameterization produced by `kekule-uff`
//! into dense terms once. The potential then evaluates any [`StructureView`]
//! sharing that topology layout through [`Potential`].
//!
//! # Hamiltonian and capabilities
//!
//! - Vacuum, nonperiodic evaluation. Every pair of atoms that is neither bonded
//!   nor bonded to a common atom has a Lennard-Jones interaction while it is
//!   within ten times its minimum-energy distance, as in RDKit. Finding those
//!   pairs costs `O(N^2)` per call. Views with a periodic cell are rejected
//!   with [`EvaluationError::UnsupportedPeriodicCell`].
//! - The energy decomposes into [`ComponentKey::BONDS`],
//!   [`ComponentKey::ANGLES`], [`ComponentKey::PROPER_TORSIONS`],
//!   [`ComponentKey::IMPROPER_TORSIONS`] (UFF's inversions) and
//!   [`ComponentKey::VAN_DER_WAALS`]. There are no electrostatics.
//! - Angle bends follow RDKit, including the penalty that it adds when an
//!   angle of a linear, trigonal, square-planar or octahedral center closes
//!   below 30 degrees. The penalty and the van der Waals cutoff make the
//!   energy discontinuous at that angle and distance; elsewhere gradients are
//!   exact.
//!
//! The functional forms are documented on the `kekule_uff` term types. See
//! the crate-level singular-geometry policy for coordinates at which an energy
//! or gradient is undefined; in addition, an inversion is undefined when its
//! first three atoms are collinear or its out-of-plane bond has zero length,
//! and its gradient when that bond is exactly perpendicular to their plane.
//!
//! # Example
//!
//! A stretched hydrogen molecule has only a bond-stretch energy.
//!
//! ```
//! use kekule::{math::Point3, smiles, structure::{Positions, Structure}};
//! use kekule::units::{Quantity, NANOMETER};
//! use kekule_potentials::{uff::UffPotential, ComponentKey, Potential};
//!
//! let topology = smiles::to_topology("[H][H]")?;
//! let points = vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.1, 0.0, 0.0)];
//! let structure = Structure::new(topology, Positions::new(Quantity::new(points, NANOMETER))?)?;
//!
//! let parameters = kekule_uff::parameterize(structure.as_structure_view())?;
//! let potential = UffPotential::new(&parameters);
//! let energy = potential.energy(structure.as_structure_view())?;
//!
//! let bond = &parameters.bonds()[0];
//! let stretch = 0.1 - bond.length().into_value();
//! let expected = bond.k().into_value() / 2.0 * stretch * stretch;
//! assert!((energy.total().into_value() - expected).abs() < 1e-9);
//! assert_eq!(energy.component(&ComponentKey::VAN_DER_WAALS).unwrap().into_value(), 0.0);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use std::sync::Arc;

use kekule::diagnostics::TopologyMismatch;
use kekule::math::Vector3;
use kekule::structure::StructureView;
use kekule::topology::{InstanceAtomId, Topology};
use kekule::units::{Quantity, CANONICAL_ENERGY_UNIT, CANONICAL_GRADIENT_UNIT};
use kekule_uff::UffParameters;

use crate::mm::{
    self, CosineAngle, CosineAngleForm, FourierTerm, Gradients, HarmonicBond, Inversion, Nonbonded,
    PeriodicTorsion, SigmaMixing, Singular,
};
use crate::{
    Capabilities, ComponentEvaluation, ComponentKey, Energy, EnergyComponent, Evaluation,
    EvaluationError, Potential, TermKey, Workspace,
};

/// The components UFF reports, in [`Energy::components`] order.
static KEYS: [ComponentKey; 5] = [
    ComponentKey::BONDS,
    ComponentKey::ANGLES,
    ComponentKey::PROPER_TORSIONS,
    ComponentKey::IMPROPER_TORSIONS,
    ComponentKey::VAN_DER_WAALS,
];

/// The kernel index of each of [`KEYS`].
const INDICES: [usize; 5] = [
    mm::BONDS,
    mm::ANGLES,
    mm::PROPER_TORSIONS,
    mm::IMPROPER_TORSIONS,
    mm::VAN_DER_WAALS,
];

/// RDKit evaluates a van der Waals pair only within this multiple of its
/// minimum-energy distance.
const VDW_CUTOFF: f64 = 10.0;

/// `2^(-1/6)`: a Lennard-Jones sigma per unit of UFF's minimum distance.
const SIGMA_PER_MINIMUM: f64 = 0.890_898_718_140_339_3;

/// Prepared UFF potential bound to one topology layout.
#[derive(Debug, Clone)]
pub struct UffPotential {
    topology: Arc<Topology>,
    bonds: Vec<HarmonicBond>,
    angles: Vec<CosineAngle>,
    torsions: Vec<PeriodicTorsion>,
    inversions: Vec<Inversion>,
    nonbonded: Nonbonded,
}

impl UffPotential {
    /// Lowers every assigned interaction into dense evaluation terms.
    ///
    /// The potential binds `parameters.topology()`.
    pub fn new(parameters: &UffParameters) -> Self {
        let topology = parameters.shared_topology();
        let dense = |atoms: &[InstanceAtomId]| -> Vec<usize> {
            atoms
                .iter()
                .map(|&atom| {
                    topology
                        .atom_index(atom)
                        .expect("parameterized atoms belong to the parameterized topology")
                        .index()
                })
                .collect()
        };
        let bonds = parameters
            .bonds()
            .iter()
            .map(|bond| {
                let atoms = dense(&bond.atoms());
                HarmonicBond {
                    atoms: [atoms[0], atoms[1]],
                    k: bond.k().into_value(),
                    length: bond.length().into_value(),
                }
            })
            .collect();
        let angles = parameters
            .angles()
            .iter()
            .map(|angle| {
                let atoms = dense(&angle.atoms());
                let theta0 = angle.angle().into_value();
                let form = match angle.periodicity() {
                    Some(n) => CosineAngleForm::Periodic { n, theta0 },
                    None => {
                        let (sin, cos) = theta0.sin_cos();
                        let c2 = 1.0 / (4.0 * (sin * sin).max(1e-8));
                        let c1 = -4.0 * c2 * cos;
                        let c0 = c2 * (2.0 * cos * cos + 1.0);
                        CosineAngleForm::General([c0, c1, c2])
                    }
                };
                CosineAngle {
                    atoms: [atoms[0], atoms[1], atoms[2]],
                    k: angle.k().into_value(),
                    form,
                }
            })
            .collect();
        let torsions = parameters
            .torsions()
            .iter()
            .map(|torsion| {
                let atoms = dense(&torsion.atoms());
                PeriodicTorsion {
                    atoms: [atoms[0], atoms[1], atoms[2], atoms[3]],
                    terms: Box::new([FourierTerm {
                        k: torsion.k().into_value(),
                        periodicity: f64::from(torsion.periodicity()),
                        phase: torsion.phase().into_value(),
                    }]),
                }
            })
            .collect();
        let inversions = parameters
            .inversions()
            .iter()
            .map(|inversion| {
                let atoms = dense(&inversion.atoms());
                Inversion {
                    atoms: [atoms[0], atoms[1], atoms[2], atoms[3]],
                    k: inversion.k().into_value(),
                    coefficients: inversion.coefficients(),
                }
            })
            .collect();
        let n = topology.atom_count();
        let mut exceptions = vec![Vec::new(); n];
        for pair in parameters.excluded_pairs() {
            let mut pair = dense(pair);
            pair.sort_unstable();
            exceptions[pair[0]].push((pair[1], 0.0, 0.0));
        }
        for list in &mut exceptions {
            list.sort_unstable_by_key(|&(j, _, _)| j);
            list.dedup_by_key(|&mut (j, _, _)| j);
        }
        let types = parameters.atom_types();
        let nonbonded = Nonbonded {
            mixing: SigmaMixing::Geometric,
            cutoff: Some(VDW_CUTOFF / SIGMA_PER_MINIMUM),
            sigma: types
                .iter()
                .map(|t| t.vdw_distance().into_value() * SIGMA_PER_MINIMUM)
                .collect(),
            epsilon: types.iter().map(|t| t.vdw_depth().into_value()).collect(),
            charge: vec![0.0; n],
            exceptions,
        };
        Self {
            topology,
            bonds,
            angles,
            torsions,
            inversions,
            nonbonded,
        }
    }

    /// Clones the handle to the bound snapshot, without copying topology data.
    pub fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(&self.topology)
    }

    /// Evaluates every component's energy and gradient separately.
    ///
    /// Components are returned in [`Energy::components`] order. This is a
    /// diagnostic path: it stores one gradient array per component.
    ///
    /// # Errors
    ///
    /// As [`Potential::evaluate`]: [`EvaluationError::TopologyMismatch`],
    /// [`EvaluationError::UnsupportedPeriodicCell`],
    /// [`EvaluationError::InvalidGeometry`], or a nonfinite energy or gradient.
    pub fn evaluate_components(
        &self,
        structure: StructureView<'_>,
    ) -> Result<Vec<ComponentEvaluation>, EvaluationError> {
        let mut gradients = Gradients::components(structure.atom_count());
        let energies = self.run(structure, &mut gradients)?;
        let Gradients::Components(mut gradients) = gradients else {
            unreachable!("component gradients were requested");
        };
        KEYS.iter()
            .zip(INDICES)
            .map(|(key, index)| {
                ComponentEvaluation::new(
                    structure,
                    key.clone(),
                    Quantity::new(energies[index], CANONICAL_ENERGY_UNIT),
                    Quantity::new(
                        std::mem::take(&mut gradients[index]),
                        CANONICAL_GRADIENT_UNIT,
                    ),
                )
            })
            .collect()
    }

    fn energy_from(energies: [f64; mm::COMPONENTS]) -> Result<Energy, EvaluationError> {
        Energy::from_components(KEYS.iter().zip(INDICES).map(|(key, index)| {
            EnergyComponent::new(
                key.clone(),
                Quantity::new(energies[index], CANONICAL_ENERGY_UNIT),
            )
        }))
    }

    fn run(
        &self,
        structure: StructureView<'_>,
        gradients: &mut Gradients<'_>,
    ) -> Result<[f64; mm::COMPONENTS], EvaluationError> {
        if !self.topology.shares_layout(structure.topology()) {
            return Err(EvaluationError::TopologyMismatch(
                TopologyMismatch::Structure,
            ));
        }
        if structure.cell().is_some() {
            return Err(EvaluationError::UnsupportedPeriodicCell);
        }
        let x = structure.positions().values().into_value();
        let located = |error: Singular| EvaluationError::InvalidGeometry {
            term: error.interaction,
            atoms: error
                .atoms
                .iter()
                .map(|&i| self.topology.atom_ids()[i])
                .collect(),
            kind: error.kind,
        };
        let mut energies = [0.0; mm::COMPONENTS];
        energies[mm::BONDS] = mm::bonds(&self.bonds, x, gradients).map_err(located)?;
        energies[mm::ANGLES] = mm::cosine_angles(&self.angles, x, gradients).map_err(located)?;
        energies[mm::PROPER_TORSIONS] = mm::torsions(
            mm::PROPER_TORSIONS,
            &TermKey::PROPER_TORSION,
            &self.torsions,
            x,
            gradients,
        )
        .map_err(located)?;
        energies[mm::IMPROPER_TORSIONS] =
            mm::inversions(&self.inversions, x, gradients).map_err(located)?;
        let (vdw, _) = self.nonbonded.evaluate(x, gradients).map_err(located)?;
        energies[mm::VAN_DER_WAALS] = vdw;
        Ok(energies)
    }
}

impl Potential for UffPotential {
    fn topology(&self) -> &Topology {
        &self.topology
    }

    fn evaluate(&self, structure: StructureView<'_>) -> Result<Evaluation, EvaluationError> {
        let mut gradient = vec![Vector3::zero(); structure.atom_count()];
        let energies = self.run(structure, &mut Gradients::Total(&mut gradient))?;
        Evaluation::new(
            structure,
            Self::energy_from(energies)?,
            Quantity::new(gradient, CANONICAL_GRADIENT_UNIT),
        )
    }

    /// Evaluates without a gradient. Bonds of zero length and the other
    /// coordinates whose energy is defined but whose gradient is not are
    /// accepted here.
    fn energy(&self, structure: StructureView<'_>) -> Result<Energy, EvaluationError> {
        Self::energy_from(self.run(structure, &mut Gradients::None)?)
    }

    /// Energy-only evaluation skips every gradient; periodic cells are not
    /// supported.
    fn capabilities(&self) -> Capabilities {
        Capabilities::new().with_cheap_energy(true)
    }

    /// Bonds, angles, proper torsions, improper torsions (inversions) and van
    /// der Waals.
    fn component_keys(&self) -> &[ComponentKey] {
        &KEYS
    }

    /// Accumulates the gradient in the workspace's buffer.
    fn evaluate_into(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
    ) -> Result<Energy, EvaluationError> {
        let gradient = workspace.begin(structure.atom_count());
        let energies = self.run(structure, &mut Gradients::Total(gradient))?;
        workspace.finish(structure, Self::energy_from(energies)?)
    }
}
