//! The prepared evaluator of a molecular-mechanics system.

use std::sync::Arc;

use kekule_core::diagnostics::TopologyMismatch;
use kekule_core::structure::StructureView;
use kekule_core::topology::{AtomIndex, AtomSelection, Topology};
use kekule_core::units::{Length, MolarEnergy};
use kekule_potentials::names::{components, terms};
use kekule_potentials::{
    check_structure, ComponentEvaluation, Energy, EnergyComponent, EvaluationError, Potential,
    Workspace,
};

use crate::error::{non_negative, MmParameter, MmSystemError, MmSystemErrorKind};
use crate::kernels::{self, Gradients, NeighborList, Nonbonded, PairScales, Singular};
use crate::{CosineAngleForm, Dielectric, MmSystem};

/// How far a neighbor list reaches beyond the cutoff by default, in nm.
const LIST_SKIN: f64 = 0.15;

/// Every component an [`MmPotential`] can report, in [`Energy::components`]
/// order and in kernel index order. A system without charges reports the
/// first five.
static NAMES: [&str; kernels::COMPONENTS] = [
    components::BONDS,
    components::ANGLES,
    components::PROPER_TORSIONS,
    components::IMPROPER_TORSIONS,
    components::VAN_DER_WAALS,
    components::ELECTROSTATICS,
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
/// time grows with the number of atoms. [`Potential::evaluate_into`] keeps
/// the list in the workspace until an atom has moved half of
/// [its skin](Self::with_list_skin), as over most steps of a minimization;
/// the other methods build one for each call. A list takes four bytes a
/// pair, or eight when several threads evaluate. One that would exceed
/// 1 GiB is not kept, and every pair is visited.
///
/// With the `parallel` feature, an evaluation with a gradient spreads many
/// nonbonded pairs, and the building of their list, over the threads of
/// rayon's current pool. Two threads gain little over one, because each
/// then computes the pairs of its own atoms in full; more gain more.
///
/// None of this changes a result: for one system and structure, energies
/// and gradients have the same bits on any number of threads, with a new, a
/// kept or no neighbor list, and with any skin.
///
/// ```
/// use kekule::units::Length;
/// use kekule::{math::Point3, smiles, structure::{Positions, Structure}};
/// use kekule_mm::{CoulombCutoff, MmPotential, MmSystem, SigmaMixing, VdwCutoff};
/// use kekule_potentials::{minimize, MinimizationStatus, MinimizeOptions};
///
/// let nm = Length::from_nm;
/// # let topology = smiles::read("[Na+].[Cl-]", &Default::default())?.topology;
/// # let points = vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.4, 0.0, 0.0)];
/// # let structure = Structure::new(topology, Positions::from_nm(points)?)?;
/// # let system = MmSystem::builder(structure.shared_topology())
/// #     .with_lennard_jones(
/// #         vec![0.26, 0.41],
/// #         vec![0.13, 2.7],
/// #         SigmaMixing::Arithmetic,
/// #     )
/// #     .with_charges(vec![1.0, -1.0])
/// #     .build()?;
/// // `structure`, and its `system` from a force field's `to_mm_system`.
/// let system = system
///     .with_vdw_cutoff(VdwCutoff::Switched { start: nm(1.0), end: nm(1.2) })?
///     .with_coulomb_cutoff(CoulombCutoff::ShiftedForce(nm(1.2)))?;
/// let potential = MmPotential::new(system);
/// let result = minimize(&potential, structure.as_structure_view(), &MinimizeOptions::default())?;
/// assert_eq!(result.status, MinimizationStatus::Converged);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone)]
pub struct MmPotential {
    system: Arc<MmSystem>,
    names: &'static [&'static str],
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
                        theta0: theta0.as_radians(),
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
        let values = |values: Option<&[f64]>| match values {
            Some(values) => values.to_vec(),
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
        let names = if system.charges().is_some() {
            &NAMES[..]
        } else {
            &NAMES[..kernels::ELECTROSTATICS]
        };
        Self {
            system,
            names,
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
    /// [`MmSystemErrorKind::TopologyMismatch`] if `atoms` does not share the
    /// system's topology layout.
    pub fn with_fixed_atoms(mut self, atoms: &AtomSelection) -> Result<Self, MmSystemError> {
        if !self.system.topology().shares_layout(atoms.topology()) {
            return Err(MmSystemError::of(MmSystemErrorKind::TopologyMismatch(
                TopologyMismatch::Selection,
            )));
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
    /// [`MmSystemErrorKind::InvalidParameter`] for a skin that is negative or
    /// not finite.
    pub fn with_list_skin(mut self, skin: Length) -> Result<Self, MmSystemError> {
        let skin = non_negative(MmParameter::ListSkin, skin.as_nm())?;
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
    /// As [`Potential::evaluate`]: [`EvaluationErrorKind::TopologyMismatch`](kekule_potentials::EvaluationErrorKind::TopologyMismatch),
    /// [`EvaluationErrorKind::UnsupportedPeriodicCell`](kekule_potentials::EvaluationErrorKind::UnsupportedPeriodicCell),
    /// [`EvaluationErrorKind::InvalidGeometry`](kekule_potentials::EvaluationErrorKind::InvalidGeometry), or a nonfinite energy or gradient.
    pub fn evaluate_components(
        &self,
        structure: StructureView<'_>,
    ) -> Result<Vec<ComponentEvaluation>, EvaluationError> {
        check_structure(self.system.topology(), structure)?;
        let mut gradients = Gradients::components(structure.atom_count());
        let energies = self.run(structure, &mut gradients, None)?;
        let Gradients::Components(gradients) = gradients else {
            unreachable!("component gradients were requested");
        };
        self.names
            .iter()
            .zip(energies)
            .zip(gradients)
            .map(|((&name, energy), gradient)| {
                ComponentEvaluation::new(
                    structure,
                    name,
                    MolarEnergy::from_kj_per_mol(energy),
                    gradient,
                )
            })
            .collect()
    }

    fn run(
        &self,
        structure: StructureView<'_>,
        gradients: &mut Gradients<'_>,
        list: Option<&mut NeighborList>,
    ) -> Result<[f64; kernels::COMPONENTS], EvaluationError> {
        let x = structure.positions().values();
        let located = |error: Singular| {
            EvaluationError::invalid_geometry(
                error.interaction,
                error
                    .atoms
                    .iter()
                    .map(|&i| {
                        AtomIndex::new(
                            u32::try_from(i).expect("atom positions fit the atom index width"),
                        )
                    })
                    .collect(),
                error.kind,
            )
        };
        let mut energies = [0.0; kernels::COMPONENTS];
        energies[kernels::BONDS] = kernels::bonds(&self.bonds, x, gradients).map_err(located)?;
        let harmonic = kernels::angles(&self.harmonic_angles, x, gradients).map_err(located)?;
        let cosine = kernels::cosine_angles(&self.cosine_angles, x, gradients).map_err(located)?;
        energies[kernels::ANGLES] = harmonic + cosine;
        energies[kernels::PROPER_TORSIONS] = kernels::torsions(
            kernels::PROPER_TORSIONS,
            terms::PROPER_TORSION,
            &self.proper_torsions,
            x,
            gradients,
        )
        .map_err(located)?;
        let impropers = kernels::torsions(
            kernels::IMPROPER_TORSIONS,
            terms::IMPROPER_TORSION,
            &self.improper_torsions,
            x,
            gradients,
        )
        .map_err(located)?;
        let inversions = kernels::inversions(&self.inversions, x, gradients).map_err(located)?;
        energies[kernels::IMPROPER_TORSIONS] = impropers + inversions;
        let (vdw, electrostatics) = self
            .nonbonded
            .evaluate(x, gradients, list)
            .map_err(located)?;
        energies[kernels::VAN_DER_WAALS] = vdw;
        energies[kernels::ELECTROSTATICS] = electrostatics;
        Ok(energies)
    }

    fn energy_from(&self, energies: [f64; kernels::COMPONENTS]) -> Result<Energy, EvaluationError> {
        Energy::from_components(self.names.iter().zip(energies).map(|(&name, energy)| {
            EnergyComponent::new(name, MolarEnergy::from_kj_per_mol(energy))
        }))
    }
}

impl Potential for MmPotential {
    fn topology(&self) -> &Topology {
        self.system.topology()
    }

    /// Evaluates without a gradient. Bonds of zero length and the other
    /// coordinates whose energy is defined but whose gradient is not are
    /// accepted here.
    fn compute_energy(&self, structure: StructureView<'_>) -> Result<Energy, EvaluationError> {
        self.energy_from(self.run(structure, &mut Gradients::None, None)?)
    }

    /// Bonds, angles, proper torsions, improper torsions, van der Waals and,
    /// for a system with charges, electrostatics.
    fn component_names(&self) -> &[&'static str] {
        self.names
    }

    /// Accumulates the gradient in the workspace's buffer, keeps the
    /// neighbor list in its scratch, and with the `parallel` feature spreads
    /// the nonbonded pairs and the building of the list over rayon's threads.
    fn compute(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
    ) -> Result<Energy, EvaluationError> {
        let parts = workspace.begin_split::<NeighborList>(structure.atom_count());
        let energies = self.run(
            structure,
            &mut Gradients::Total(parts.gradient),
            Some(parts.scratch),
        )?;
        self.energy_from(energies)
    }
}

/// Kernel indices of validated atoms.
fn dense<const N: usize>(atoms: [AtomIndex; N]) -> [usize; N] {
    atoms.map(AtomIndex::index)
}
