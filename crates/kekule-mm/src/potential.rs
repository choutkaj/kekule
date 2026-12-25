//! The prepared evaluator of a molecular-mechanics system.

use std::sync::Arc;

use kekule::diagnostics::TopologyMismatch;
use kekule::math::Vector3;
use kekule::parallel::Run;
use kekule::structure::StructureView;
use kekule::topology::{AtomSelection, Topology, TopologyAtomIndex};
use kekule::units::{
    Quantity, CANONICAL_ENERGY_UNIT, CANONICAL_GRADIENT_UNIT, CANONICAL_LENGTH_UNIT,
};
use kekule_potentials::{
    Capabilities, ComponentEvaluation, ComponentKey, Energy, EnergyComponent, Evaluation,
    EvaluationError, Potential, TermKey, Workspace,
};

use crate::error::{non_negative, MmParameter, MmSystemError};
use crate::kernels::{self, Failure, Gradients, NeighborList, Nonbonded, PairScales, Singular};
use crate::{CosineAngleForm, Dielectric, MmSystem};

/// How far a neighbor list reaches beyond the cutoff by default, in nm.
const LIST_SKIN: f64 = 0.15;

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
///
/// # Cost
///
/// Without cutoffs, or with only one of the two, every pair of atoms is
/// visited at each evaluation. When both the
/// [van der Waals](crate::VdwCutoff) and the
/// [Coulomb](crate::CoulombCutoff) interactions end at some distance, or the
/// only one the system has does, the pairs come from a neighbor list, and the
/// time grows with the number of atoms. [`Potential::evaluate_into`] and
/// [`Potential::evaluate_into_with`] keep the list in the workspace until an
/// atom has moved half of [its skin](Self::with_list_skin), as over most
/// steps of a minimization; the other methods build one for each call. A
/// list takes four bytes a pair, or eight when several threads evaluate. One
/// that would exceed 1 GiB is not kept, and every pair is visited.
///
/// [`Potential::evaluate_into_with`] spreads the nonbonded pairs over the
/// executor of its [`Run`], which [`kekule_potentials::minimize_with`] and
/// its scoped twin pass on. Two threads take about as long as one, because
/// each then computes the pairs of its own atoms in full; more are faster.
///
/// None of this changes a result: for one system and structure, energies
/// and gradients have the same bits on any number of threads, with a new, a
/// kept or no neighbor list, and with any skin.
///
/// ```
/// use std::ops::ControlFlow;
/// use kekule::parallel::{Run, ScopedThreads};
/// use kekule::units::{Quantity, ELEMENTARY_CHARGE, KILOJOULE_PER_MOLE, NANOMETER};
/// use kekule::{math::Point3, smiles, structure::{Positions, Structure}};
/// use kekule_mm::{CoulombCutoff, MmPotential, MmSystem, SigmaMixing, VdwCutoff};
/// use kekule_potentials::{minimize_with, MinimizationStatus, MinimizeOptions};
///
/// let nm = |value| Quantity::new(value, NANOMETER);
/// # let topology = smiles::to_topology("[Na+].[Cl-]")?;
/// # let points = vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.4, 0.0, 0.0)];
/// # let structure = Structure::new(topology, Positions::new(Quantity::new(points, NANOMETER))?)?;
/// # let system = MmSystem::builder(structure.shared_topology())
/// #     .with_lennard_jones(
/// #         Quantity::new(vec![0.26, 0.41], NANOMETER),
/// #         Quantity::new(vec![0.13, 2.7], KILOJOULE_PER_MOLE),
/// #         SigmaMixing::Arithmetic,
/// #     )
/// #     .with_charges(Quantity::new(vec![1.0, -1.0], ELEMENTARY_CHARGE))
/// #     .build()?;
/// // `structure`, and its `system` from a force field's `to_mm_system`.
/// let system = system
///     .with_vdw_cutoff(VdwCutoff::Switched { start: nm(1.0), end: nm(1.2) })?
///     .with_coulomb_cutoff(CoulombCutoff::ShiftedForce(nm(1.2)))?;
/// let potential = MmPotential::new(system);
/// let threads = ScopedThreads::new(std::thread::available_parallelism()?);
/// let result = minimize_with(
///     &potential,
///     structure.as_structure_view(),
///     &MinimizeOptions::default(),
///     |_| ControlFlow::Continue(()),
///     Run::new().with_executor(&threads),
/// )?;
/// assert_eq!(result.status(), MinimizationStatus::Converged);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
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
    nonbonded: Arc<Nonbonded>,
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
        let mut exceptions = vec![Vec::new(); n];
        for (i, pairs) in system.pair_table().iter().enumerate() {
            for &(j, vdw, electrostatics) in pairs {
                for (atom, other) in [(i, j), (j, i)] {
                    exceptions[atom].push(PairScales {
                        // Topology atom indices are `u32`.
                        atom: other as u32,
                        vdw,
                        electrostatics,
                    });
                }
            }
        }
        for pairs in &mut exceptions {
            pairs.sort_unstable_by_key(|pair| pair.atom);
        }
        let checked = "the system's cutoffs and dielectric were checked";
        let dielectric = system.dielectric().value().expect(checked);
        let nonbonded = Arc::new(Nonbonded {
            mixing: system
                .sigma_mixing()
                .unwrap_or(crate::SigmaMixing::Arithmetic),
            vdw: system.vdw_cutoff().range().expect(checked),
            coulomb: system.coulomb_cutoff().range().expect(checked),
            inverse_square: matches!(system.dielectric(), Dielectric::ProportionalToDistance(_)),
            coulomb_constant: kernels::COULOMB / dielectric,
            sigma: values(system.sigma()),
            epsilon: values(system.epsilon()),
            charge: values(system.charges()),
            exceptions,
            fixed: Vec::new(),
            skin: LIST_SKIN,
        });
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

    /// Leaves out the nonbonded pairs of two atoms of `atoms`, for a
    /// minimization that keeps those atoms where they are; an empty selection
    /// leaves out none.
    ///
    /// The energy is then lower or higher by those pairs' energy, a constant
    /// while the atoms do not move. The gradient on every other atom is
    /// unchanged; on the atoms themselves it lacks the pairs left out, as
    /// that of the energy returned. Bonds, angles and torsions are always
    /// evaluated.
    ///
    /// # Errors
    ///
    /// [`MmSystemError::TopologyMismatch`] if `atoms` does not share the
    /// system's topology layout.
    pub fn with_fixed_atoms(mut self, atoms: &AtomSelection) -> Result<Self, MmSystemError> {
        if !self.system.topology().shares_layout(atoms.topology()) {
            return Err(MmSystemError::TopologyMismatch(TopologyMismatch::Selection));
        }
        let mut fixed = Vec::new();
        if !atoms.is_empty() {
            fixed.resize(self.system.topology().atom_count(), false);
            for index in atoms.indices() {
                fixed[index.index()] = true;
            }
        }
        Arc::make_mut(&mut self.nonbonded).fixed = fixed;
        Ok(self)
    }

    /// Sets how far a neighbor list reaches beyond the cutoff, by default
    /// 0.15 nm. A wider skin makes the list longer and serves more steps. It
    /// has no effect on any result; see [the cost](Self#cost).
    ///
    /// # Errors
    ///
    /// [`MmSystemError::Unit`] for a skin that is not a length, and
    /// [`MmSystemError::InvalidParameter`] for one that is negative or not
    /// finite.
    pub fn with_list_skin(mut self, skin: Quantity<f64>) -> Result<Self, MmSystemError> {
        let skin = non_negative(MmParameter::ListSkin, skin.value_in(CANONICAL_LENGTH_UNIT)?)?;
        Arc::make_mut(&mut self.nonbonded).skin = skin;
        Ok(self)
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
        let energies = self.run(structure, &mut gradients, None, Run::new())?;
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
        list: Option<&mut NeighborList>,
        run: Run<'_>,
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
        let nonbonded = self.nonbonded.evaluate(x, gradients, list, run);
        let (vdw, electrostatics) = nonbonded.map_err(|failure| match failure {
            Failure::Singular(error) => located(error),
            Failure::Cancelled(cancelled) => EvaluationError::Cancelled(cancelled),
        })?;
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
        let energies = self.run(
            structure,
            &mut Gradients::Total(&mut gradient),
            None,
            Run::new(),
        )?;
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
        self.energy_from(self.run(structure, &mut Gradients::None, None, Run::new())?)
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

    /// Accumulates the gradient in the workspace's buffer, and keeps the
    /// neighbor list in its scratch.
    fn evaluate_into(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
    ) -> Result<Energy, EvaluationError> {
        self.evaluate_into_with(structure, workspace, Run::new())
    }

    /// Spreads the nonbonded pairs and the building of the neighbor list over
    /// the run's executor.
    fn evaluate_into_with(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
        run: Run<'_>,
    ) -> Result<Energy, EvaluationError> {
        let parts = workspace.begin_split::<NeighborList>(structure.atom_count());
        let energies = self.run(
            structure,
            &mut Gradients::Total(parts.gradient),
            Some(parts.scratch),
            run,
        )?;
        workspace.finish(structure, self.energy_from(energies)?)
    }
}

/// Kernel indices of validated atoms.
fn dense<const N: usize>(atoms: [TopologyAtomIndex; N]) -> [usize; N] {
    atoms.map(TopologyAtomIndex::index)
}
