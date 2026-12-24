//! The unfitted GBSA model as a potential.

use std::sync::Arc;

use kekule::charges::PartialCharges;
use kekule::math::{Point3, Vector3};
use kekule::molecule::{AtomId, Molecule};
use kekule::perception::valence::{
    perceive_valence, ValenceModel, ValenceOptions, ValenceValidation,
};
use kekule::structure::StructureView;
use kekule::topology::{InstanceAtomId, Topology, TopologyAtomIndex};
use kekule::units::{Quantity, CANONICAL_ENERGY_UNIT, CANONICAL_GRADIENT_UNIT, NANOMETER};
use kekule_potentials::{
    Capabilities, ComponentEvaluation, ComponentKey, Energy, EnergyComponent, Evaluation,
    EvaluationError, Potential, Workspace,
};

use crate::kernels::born::{self, BornParameters, BornState};
use crate::kernels::generalized_born::Adjoints;
use crate::kernels::still;
use crate::model::COULOMB;
use crate::potential::{coincident, positions};
use crate::GbsaError;

mod atoms;

/// The number of terms: the generalized Born energy, then the surface.
const TERMS: usize = 2;

static KEYS: [ComponentKey; TERMS] = [GbsaPotential::GENERALIZED_BORN, GbsaPotential::SURFACE];

/// The relative permittivity of water.
const DIELECTRIC: f64 = 78.5;
/// What an intrinsic radius loses to become a reduced radius, nm.
const OFFSET: f64 = 0.009;
/// The rescaling coefficients of the Born radii in the OBC-II model.
const OBC2: [f64; 3] = [1.0, 0.8, 4.85];
/// The probe radius of the surface term, nm.
const PROBE: f64 = 0.14;
/// The surface tension, 5.4 cal/(mol Å^2) in kJ/(mol nm^2).
const SURFACE_TENSION: f64 = 2.259_36;

/// An approximate free energy of solvation in water for any partial charges
/// and almost any element: plain OBC2 GBSA, with nothing fitted to them.
///
/// Prefer [`AlpbPotential`](crate::AlpbPotential) for molecules of H, C, N, O,
/// F, P, S, Cl, Br and I with Ash or EEQ-graph charges. It is fitted for
/// these and has smaller errors. This model is a fallback for other elements
/// and other charges.
///
/// # The model
///
/// The energy is the sum of the generalized Born energy
/// ([`Self::GENERALIZED_BORN`]), with the Born radii of Onufriev, Bashford and
/// Case (OBC-II, Amber's `igb=5`) and Still's kernel, and of the ACE surface
/// term ([`Self::SURFACE`]) with 5.4 cal/(mol Å²). The permittivity is 78.5.
/// These are the defaults of OpenMM's OBC2 model.
///
/// H, C, N, O, F, Si, P, S and Cl have the mbondi2 radii the model is
/// commonly used with. Every other element has its van der Waals radius of
/// [Bondi](kekule::molecule::VanDerWaalsRadiusSource::Bondi), or of
/// [Alvarez](kekule::molecule::VanDerWaalsRadiusSource::Alvarez) if Bondi's
/// table lacks it, where Amber and OpenMM use 1.5 Å.
/// [`Self::approximated_atoms`] lists the atoms with such a radius. Promethium
/// and the elements from fermium on have none.
///
/// # Accuracy
///
/// It depends mostly on the charges. Errors on the test molecules of the ALPB
/// sets, which hold only their ten elements:
///
/// | Charges | Atomic forces, relative | Torsional forces, relative | FreeSolv, kJ/mol | Ions, kJ/mol |
/// |---|---|---|---|---|
/// | Ash | 0.56 | 0.84 | 6.6 | 27 |
/// | EEQ-graph | 0.78 | 0.91 | 11.3 | 44 |
/// | Gasteiger | 0.88 | 0.89 | 18.0 | 41 |
///
/// A relative error of 1 is that of a model without solvent forces. An
/// estimate of the FreeSolv energies from the numbers of atoms has an error of
/// 9.2 kJ/mol, so energies with EEQ-graph and Gasteiger charges are a rough
/// guide at best.
///
/// Of the other elements, only silicon could be tested, with seven siloxanes
/// and silanols of FlexiSol. The mean absolute error is 21 kJ/mol with
/// EEQ-graph charges, which make six of them 15 to 34 kJ/mol too soluble, and
/// 9 kJ/mol with Gasteiger charges.
///
/// # Limits
///
/// - Do not trust the numbers for metal ions and metal complexes. The energy
///   of an ion is inversely proportional to a radius that is not known well:
///   0.1 Å shifts that of a doubly charged ion by 50 to 150 kJ/mol. Bondi's
///   and Alvarez's radii also belong to different scales, 1.39 Å for zinc and
///   2.44 Å for iron. Water molecules bound to a metal are not described.
/// - Every hydrogen must be an atom.
/// - All molecules of a topology form one solute. Periodic cells are not
///   supported. No pair is cut off, so the cost grows with the square of the
///   number of atoms.
///
/// ```
/// use kekule::charges::{assign, EeqGraph};
/// use kekule::{math::Point3, smiles, structure::{Positions, Structure}};
/// use kekule::units::{Quantity, NANOMETER};
/// use kekule_alpb::GbsaPotential;
/// use kekule_potentials::Potential;
///
/// let topology = smiles::to_topology("[H][Se][H]")?;
/// let points = vec![
///     Point3::new(0.1033, 0.1032, 0.0),
///     Point3::new(0.0, 0.0, 0.0),
///     Point3::new(-0.1033, 0.1032, 0.0),
/// ];
/// let positions = Positions::new(Quantity::new(points, NANOMETER))?;
/// let structure = Structure::new(topology.clone(), positions)?;
///
/// let water = GbsaPotential::new(&assign(&EeqGraph, topology)?)?;
/// assert_eq!(water.approximated_atoms().len(), 1); // selenium
/// let energy = water.energy(structure.as_structure_view())?;
/// assert!(energy.total().into_value().abs() < 20.0); // kJ/mol
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone)]
pub struct GbsaPotential {
    topology: Arc<Topology>,
    charge: Vec<f64>,
    born: BornParameters,
    approximated: Vec<InstanceAtomId>,
}

impl GbsaPotential {
    /// The generalized Born energy of the charges, `gbsa.generalized_born`.
    pub const GENERALIZED_BORN: ComponentKey = ComponentKey::from_static("gbsa.generalized_born");
    /// The energy of the solvent-accessible surface, `gbsa.surface`.
    pub const SURFACE: ComponentKey = ComponentKey::from_static("gbsa.surface");

    /// Prepares the solvation model of the topology that `charges` belong to.
    /// The charges can come from any model.
    ///
    /// # Errors
    ///
    /// - [`GbsaError::ImplicitHydrogens`] if a definition has implicit
    ///   hydrogens.
    /// - [`GbsaError::MissingRadius`] if an element has no radius.
    pub fn new(charges: &PartialCharges) -> Result<Self, GbsaError> {
        let topology = charges.shared_topology();
        let mut definitions = Vec::new();
        for definition in topology.definitions() {
            let implicit = atoms_with_implicit_hydrogens(definition.molecule());
            if !implicit.is_empty() {
                return Err(GbsaError::ImplicitHydrogens {
                    definition: definition.id(),
                    atoms: implicit.into_boxed_slice(),
                });
            }
            definitions.push(atoms::values(definition.molecule()));
        }
        let mut born = BornParameters {
            radius: Vec::with_capacity(topology.atom_count()),
            reduced: Vec::with_capacity(topology.atom_count()),
            screening: Vec::with_capacity(topology.atom_count()),
            obc: OBC2,
            scale: 1.0,
        };
        let mut approximated = Vec::new();
        for &atom in topology.atom_ids() {
            let definition = topology
                .instance(atom.instance())
                .expect("a topology's atoms belong to its instances")
                .definition();
            let index = atom.atom().index();
            let values = definitions[definition.id().index()][index].ok_or_else(|| {
                let data = definition.molecule().atom(atom.atom());
                GbsaError::MissingRadius {
                    atom,
                    element: data.expect("the atom is one of the definition").element(),
                }
            })?;
            let reduced = values.radius - OFFSET;
            born.radius.push(values.radius);
            born.reduced.push(reduced);
            born.screening.push(values.screening * reduced);
            if values.approximated {
                approximated.push(atom);
            }
        }
        Ok(Self {
            charge: charges.to_quantity().into_value(),
            topology,
            born,
            approximated,
        })
    }

    /// Clones the handle to the bound snapshot, without copying topology data.
    pub fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(&self.topology)
    }

    /// The atoms with a tabulated van der Waals radius instead of one the
    /// model is commonly used with, in dense order: those of every element but
    /// H, C, N, O, F, Si, P, S and Cl.
    pub fn approximated_atoms(&self) -> &[InstanceAtomId] {
        &self.approximated
    }

    /// The intrinsic radius of the atom at a dense index, or `None` past the
    /// last atom.
    pub fn radius_at(&self, index: TopologyAtomIndex) -> Option<Quantity<f64>> {
        let radius = self.born.radius.get(index.index())?;
        Some(Quantity::new(*radius, NANOMETER))
    }

    /// Evaluates every component's energy and gradient separately.
    ///
    /// Components are returned in [`Energy::components`] order. This is a
    /// diagnostic path: it stores one gradient array per component.
    ///
    /// # Errors
    ///
    /// As [`Potential::evaluate`].
    pub fn evaluate_components(
        &self,
        structure: StructureView<'_>,
    ) -> Result<Vec<ComponentEvaluation>, EvaluationError> {
        let mut gradients: [Vec<Vector3>; TERMS] =
            std::array::from_fn(|_| vec![Vector3::zero(); structure.atom_count()]);
        let [polar, surface] = &mut gradients;
        let energies = self.run(
            structure,
            &mut Scratch::default(),
            Gradients::Terms([polar, surface]),
        )?;
        KEYS.iter()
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

    /// The energies in kJ/mol, the same, bit for bit, whatever `gradients`
    /// asks for.
    fn run(
        &self,
        structure: StructureView<'_>,
        scratch: &mut Scratch,
        gradients: Gradients<'_>,
    ) -> Result<[f64; TERMS], EvaluationError> {
        let x = positions(&self.topology, &structure)?;
        let Scratch { state, adjoint } = scratch;
        let keep_pairs = !matches!(gradients, Gradients::None);
        born::radii(x, &self.born, keep_pairs, state)
            .map_err(|atoms| coincident(&self.topology, atoms))?;
        adjoint.clear();
        adjoint.resize(x.len(), 0.0);
        Ok(match gradients {
            Gradients::None => [
                self.polar(x, &state.radii, None),
                self.surface(&state.radii, None),
            ],
            Gradients::Total(total) => {
                let polar = Adjoints {
                    gradient: &mut *total,
                    born: &mut *adjoint,
                };
                let energies = [
                    self.polar(x, &state.radii, Some(polar)),
                    self.surface(&state.radii, Some(&mut *adjoint)),
                ];
                born::chain(x, &self.born, adjoint, state, total);
                energies
            }
            Gradients::Terms([polar_gradient, surface_gradient]) => {
                let polar = Adjoints {
                    gradient: &mut *polar_gradient,
                    born: &mut *adjoint,
                };
                let polar = self.polar(x, &state.radii, Some(polar));
                born::chain(x, &self.born, adjoint, state, polar_gradient);
                adjoint.fill(0.0);
                let surface = self.surface(&state.radii, Some(&mut *adjoint));
                born::chain(x, &self.born, adjoint, state, surface_gradient);
                [polar, surface]
            }
        })
    }

    fn polar(&self, x: &[Point3], born: &[f64], adjoints: Option<Adjoints<'_>>) -> f64 {
        const PREFACTOR: f64 = -0.5 * COULOMB * (1.0 - 1.0 / DIELECTRIC);
        still::energy(x, &self.charge, born, PREFACTOR, adjoints)
    }

    /// The ACE surface term, `4 pi gamma (R + p)^2 (R/B)^6` of every atom, in
    /// kJ/mol. Its `dE/dB` is added to `adjoint`.
    fn surface(&self, born: &[f64], mut adjoint: Option<&mut [f64]>) -> f64 {
        const FACTOR: f64 = 4.0 * std::f64::consts::PI * SURFACE_TENSION;
        let mut sum = 0.0;
        for (i, (&radius, &born)) in self.born.radius.iter().zip(born).enumerate() {
            let energy = FACTOR * (radius + PROBE).powi(2) * (radius / born).powi(6);
            sum += energy;
            if let Some(adjoint) = &mut adjoint {
                adjoint[i] -= 6.0 * energy / born;
            }
        }
        sum
    }
}

/// Where an evaluation adds its gradient, in kJ/(mol nm).
enum Gradients<'a> {
    /// Nowhere: only energies are computed.
    None,
    /// The sum of the terms.
    Total(&'a mut [Vector3]),
    /// One gradient per term.
    Terms([&'a mut [Vector3]; TERMS]),
}

/// Buffers that repeated evaluations reuse; results never depend on them.
#[derive(Debug, Default)]
struct Scratch {
    state: BornState,
    adjoint: Vec<f64>,
}

fn energy_from(energies: [f64; TERMS]) -> Result<Energy, EvaluationError> {
    Energy::from_components(KEYS.iter().zip(energies).map(|(key, energy)| {
        EnergyComponent::new(key.clone(), Quantity::new(energy, CANONICAL_ENERGY_UNIT))
    }))
}

impl Potential for GbsaPotential {
    fn topology(&self) -> &Topology {
        &self.topology
    }

    fn evaluate(&self, structure: StructureView<'_>) -> Result<Evaluation, EvaluationError> {
        let mut gradient = vec![Vector3::zero(); structure.atom_count()];
        let energies = self.run(
            structure,
            &mut Scratch::default(),
            Gradients::Total(&mut gradient),
        )?;
        Evaluation::new(
            structure,
            energy_from(energies)?,
            Quantity::new(gradient, CANONICAL_GRADIENT_UNIT),
        )
    }

    fn energy(&self, structure: StructureView<'_>) -> Result<Energy, EvaluationError> {
        energy_from(self.run(structure, &mut Scratch::default(), Gradients::None)?)
    }

    /// Energy-only evaluation skips every gradient; periodic cells are not
    /// supported.
    fn capabilities(&self) -> Capabilities {
        Capabilities::new().with_cheap_energy(true)
    }

    /// The two components named by this type's constants, in their order.
    fn component_keys(&self) -> &[ComponentKey] {
        &KEYS
    }

    /// Accumulates the gradient in the workspace's buffer, and keeps the
    /// model's own buffers in its scratch.
    fn evaluate_into(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
    ) -> Result<Energy, EvaluationError> {
        let parts = workspace.begin_split::<Scratch>(structure.atom_count());
        let energies = self.run(structure, parts.scratch, Gradients::Total(parts.gradient))?;
        workspace.finish(structure, energy_from(energies)?)
    }
}

/// Counts are perceived on a copy, without rejecting the valences the valence
/// model has no opinion on, such as those of metal complexes.
fn atoms_with_implicit_hydrogens(molecule: &Molecule) -> Vec<AtomId> {
    let mut copy = molecule.clone();
    let unknown = |atom| molecule.implicit_hydrogens(atom).is_none();
    if molecule.atom_ids().any(unknown) {
        perceive_valence(
            &mut copy,
            ValenceModel::RdkitLike,
            ValenceOptions::default().with_validation(ValenceValidation::Permissive),
        )
        .expect("permissive valence perception does not fail");
    }
    let has_hydrogens = |&atom: &AtomId| copy.implicit_hydrogens(atom) != Some(0);
    copy.atom_ids().filter(has_hydrogens).collect()
}
