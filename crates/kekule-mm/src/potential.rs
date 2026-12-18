//! The prepared evaluator of a molecular-mechanics system.

use std::sync::Arc;

use kekule::diagnostics::TopologyMismatch;
use kekule::math::Vector3;
use kekule::structure::StructureView;
use kekule::topology::{Topology, TopologyAtomIndex};
use kekule::units::{Quantity, CANONICAL_ENERGY_UNIT, CANONICAL_GRADIENT_UNIT};
use kekule_potentials::{
    Capabilities, ComponentEvaluation, ComponentKey, Energy, EnergyComponent, Evaluation,
    EvaluationError, Potential, TermKey, Workspace,
};

use crate::kernels::{self, Gradients, Nonbonded, Singular};
use crate::{CosineAngleForm, MmSystem, VdwCutoff};

/// Every component an [`MmPotential`] can report, in [`Energy::components`]
/// order and in kernel index order. A system without charges reports the
/// first five.
static KEYS: [ComponentKey; kernels::COMPONENTS] = [
    ComponentKey::BONDS,
    ComponentKey::ANGLES,
    ComponentKey::PROPER_TORSIONS,
    ComponentKey::IMPROPER_TORSIONS,
    ComponentKey::VAN_DER_WAALS,
    ComponentKey::ELECTROSTATICS,
];

/// An [`MmSystem`] prepared for evaluation as a [`Potential`].
///
/// The potential binds the system's topology layout and evaluates any
/// [`StructureView`] sharing it. See the crate documentation for the
/// Hamiltonian, the components and the coordinates at which an energy or
/// gradient is undefined.
#[derive(Debug, Clone)]
pub struct MmPotential {
    system: Arc<MmSystem>,
    keys: &'static [ComponentKey],
    bonds: Vec<kernels::HarmonicBond>,
    harmonic_angles: Vec<kernels::HarmonicAngle>,
    cosine_angles: Vec<kernels::CosineAngle>,
    proper_torsions: Vec<kernels::PeriodicTorsion>,
    improper_torsions: Vec<kernels::PeriodicTorsion>,
    inversions: Vec<kernels::Inversion>,
    nonbonded: Nonbonded,
}

impl MmPotential {
    /// Prepares `system` for evaluation.
    pub fn new(system: impl Into<Arc<MmSystem>>) -> Self {
        let system = system.into();
        let n = system.topology().atom_count();
        let bonds = system
            .bonds()
            .iter()
            .map(|term| {
                let (k, length) = term.values();
                kernels::HarmonicBond {
                    atoms: dense(term.atoms()),
                    k,
                    length,
                }
            })
            .collect();
        let harmonic_angles = system
            .harmonic_angles()
            .iter()
            .map(|term| {
                let (k, angle) = term.values();
                kernels::HarmonicAngle {
                    atoms: dense(term.atoms()),
                    k,
                    angle,
                }
            })
            .collect();
        let cosine_angles = system
            .cosine_angles()
            .iter()
            .map(|term| kernels::CosineAngle {
                atoms: dense(term.atoms()),
                k: term.k_value(),
                form: match term.form() {
                    CosineAngleForm::General { coefficients } => {
                        kernels::CosineAngleForm::General(coefficients)
                    }
                    CosineAngleForm::Periodic { n, theta0 } => kernels::CosineAngleForm::Periodic {
                        n,
                        theta0: theta0.into_value(),
                    },
                },
            })
            .collect();
        let torsions = |terms: &[crate::PeriodicTorsion]| {
            terms
                .iter()
                .map(|term| kernels::PeriodicTorsion {
                    atoms: dense(term.atoms()),
                    terms: term
                        .terms()
                        .iter()
                        .map(|t| {
                            let (k, periodicity, phase) = t.values();
                            kernels::FourierTerm {
                                k,
                                periodicity: f64::from(periodicity),
                                phase,
                            }
                        })
                        .collect(),
                })
                .collect()
        };
        let proper_torsions = torsions(system.proper_torsions());
        let improper_torsions = torsions(system.improper_torsions());
        let inversions = system
            .inversions()
            .iter()
            .map(|term| kernels::Inversion {
                atoms: dense(term.atoms()),
                k: term.k_value(),
                coefficients: term.coefficients(),
            })
            .collect();
        let values = |quantity: Option<Quantity<&[f64]>>| match quantity {
            Some(quantity) => quantity.into_value().to_vec(),
            None => vec![0.0; n],
        };
        let nonbonded = Nonbonded {
            mixing: system
                .sigma_mixing()
                .unwrap_or(crate::SigmaMixing::Arithmetic),
            cutoff: match system.vdw_cutoff() {
                VdwCutoff::None => None,
                VdwCutoff::SigmaMultiple(multiple) => Some(multiple),
            },
            sigma: values(system.sigma()),
            epsilon: values(system.epsilon()),
            charge: values(system.charges()),
            exceptions: system.pair_table().clone(),
        };
        let keys = if system.charges().is_some() {
            &KEYS[..]
        } else {
            &KEYS[..kernels::ELECTROSTATICS]
        };
        Self {
            system,
            keys,
            bonds,
            harmonic_angles,
            cosine_angles,
            proper_torsions,
            improper_torsions,
            inversions,
            nonbonded,
        }
    }

    /// The evaluated system.
    pub fn system(&self) -> &MmSystem {
        &self.system
    }

    /// Clones the handle to the bound snapshot, without copying topology data.
    pub fn shared_topology(&self) -> Arc<Topology> {
        self.system.shared_topology()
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
        let Gradients::Components(gradients) = gradients else {
            unreachable!("component gradients were requested");
        };
        self.keys
            .iter()
            .zip(energies)
            .zip(gradients)
            .map(|((key, energy), gradient)| {
                ComponentEvaluation::new(
                    structure,
                    key.clone(),
                    Quantity::new(energy, CANONICAL_ENERGY_UNIT),
                    Quantity::new(gradient, CANONICAL_GRADIENT_UNIT),
                )
            })
            .collect()
    }

    fn run(
        &self,
        structure: StructureView<'_>,
        gradients: &mut Gradients<'_>,
    ) -> Result<[f64; kernels::COMPONENTS], EvaluationError> {
        let topology = self.system.topology();
        if !topology.shares_layout(structure.topology()) {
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
                .map(|&i| topology.atom_ids()[i])
                .collect(),
            kind: error.kind,
        };
        let mut energies = [0.0; kernels::COMPONENTS];
        energies[kernels::BONDS] = kernels::bonds(&self.bonds, x, gradients).map_err(located)?;
        let harmonic = kernels::angles(&self.harmonic_angles, x, gradients).map_err(located)?;
        let cosine = kernels::cosine_angles(&self.cosine_angles, x, gradients).map_err(located)?;
        energies[kernels::ANGLES] = harmonic + cosine;
        energies[kernels::PROPER_TORSIONS] = kernels::torsions(
            kernels::PROPER_TORSIONS,
            &TermKey::PROPER_TORSION,
            &self.proper_torsions,
            x,
            gradients,
        )
        .map_err(located)?;
        let impropers = kernels::torsions(
            kernels::IMPROPER_TORSIONS,
            &TermKey::IMPROPER_TORSION,
            &self.improper_torsions,
            x,
            gradients,
        )
        .map_err(located)?;
        let inversions = kernels::inversions(&self.inversions, x, gradients).map_err(located)?;
        energies[kernels::IMPROPER_TORSIONS] = impropers + inversions;
        let (vdw, electrostatics) = self.nonbonded.evaluate(x, gradients).map_err(located)?;
        energies[kernels::VAN_DER_WAALS] = vdw;
        energies[kernels::ELECTROSTATICS] = electrostatics;
        Ok(energies)
    }

    fn energy_from(&self, energies: [f64; kernels::COMPONENTS]) -> Result<Energy, EvaluationError> {
        Energy::from_components(self.keys.iter().zip(energies).map(|(key, energy)| {
            EnergyComponent::new(key.clone(), Quantity::new(energy, CANONICAL_ENERGY_UNIT))
        }))
    }
}

impl Potential for MmPotential {
    fn topology(&self) -> &Topology {
        self.system.topology()
    }

    fn evaluate(&self, structure: StructureView<'_>) -> Result<Evaluation, EvaluationError> {
        let mut gradient = vec![Vector3::zero(); structure.atom_count()];
        let energies = self.run(structure, &mut Gradients::Total(&mut gradient))?;
        Evaluation::new(
            structure,
            self.energy_from(energies)?,
            Quantity::new(gradient, CANONICAL_GRADIENT_UNIT),
        )
    }

    /// Evaluates without a gradient. Bonds of zero length and the other
    /// coordinates whose energy is defined but whose gradient is not are
    /// accepted here.
    fn energy(&self, structure: StructureView<'_>) -> Result<Energy, EvaluationError> {
        self.energy_from(self.run(structure, &mut Gradients::None)?)
    }

    /// Energy-only evaluation skips every gradient; periodic cells are not
    /// supported.
    fn capabilities(&self) -> Capabilities {
        Capabilities::new().with_cheap_energy(true)
    }

    /// Bonds, angles, proper torsions, improper torsions, van der Waals and,
    /// for a system with charges, electrostatics.
    fn component_keys(&self) -> &[ComponentKey] {
        self.keys
    }

    /// Accumulates the gradient in the workspace's buffer.
    fn evaluate_into(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
    ) -> Result<Energy, EvaluationError> {
        let gradient = workspace.begin(structure.atom_count());
        let energies = self.run(structure, &mut Gradients::Total(gradient))?;
        workspace.finish(structure, self.energy_from(energies)?)
    }
}

/// Kernel indices of validated atoms.
fn dense<const N: usize>(atoms: [TopologyAtomIndex; N]) -> [usize; N] {
    atoms.map(TopologyAtomIndex::index)
}
