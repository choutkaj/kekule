//! The solvation model as a potential.

use std::sync::Arc;

use kekule_chem::charges::PartialCharges;
use kekule_chem::diagnostics::ChemistryError;
use kekule_chem::perception::aromaticity::{
    perceive_aromaticity, AromaticityModel, AromaticityOptions,
};
use kekule_chem::perception::{prepare, Perceived, PreparationPolicy};
use kekule_core::math::Vector3;
use kekule_core::structure::StructureView;
use kekule_core::topology::{AtomIndex, Molecule, Topology};
use kekule_core::units::MolarEnergy;
use kekule_potentials::{
    check_structure, ComponentEvaluation, ComponentKey, Energy, EnergyComponent, EvaluationError,
    Potential, SingularGeometry, TermKey, Workspace,
};

use crate::model::{Gradients, Model, Scratch, TERMS};
use crate::{parameters, typing, AlpbParameters, SolvationError, SolvationErrorKind};

/// The components in the order of the model's terms.
static KEYS: [ComponentKey; TERMS] = [
    AlpbPotential::GENERALIZED_BORN,
    AlpbPotential::SHAPE,
    AlpbPotential::SURFACE_TENSION,
    AlpbPotential::CHARGE_SURFACE,
    AlpbPotential::SHIFT,
];

/// How an [`AlpbPotential`] is prepared.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub struct AlpbOptions {
    /// Whether charges of any model are accepted, instead of only those of
    /// the model the parameters were fitted for. Off by default.
    ///
    /// With other charges, energies and gradients are those of a model nobody
    /// fitted, and can be wrong several times over. Use it for charges known
    /// to be close to the parameters' own, such as AM1-BCC charges of another
    /// source with [`AlpbParameters::ash`].
    pub any_charge_model: bool,
}

/// The free energy of solvation in implicit water of one charged topology, as
/// a [`Potential`].
///
/// The potential binds the topology of its charges and evaluates any
/// [`StructureView`] sharing it. The energy is the work of moving the solute
/// at fixed coordinates from vacuum into water; add it to the potential of
/// the solute in vacuum with [`kekule_potentials::Sum`]. All molecules of the
/// topology form one solute.
///
/// See the crate documentation for the terms and limits of the model.
#[derive(Debug, Clone)]
pub struct AlpbPotential {
    topology: Arc<Topology>,
    parameters: AlpbParameters,
    atom_types: Vec<Arc<str>>,
    model: Model,
}

impl AlpbPotential {
    /// The generalized Born energy of the charges, `alpb.generalized_born`.
    pub const GENERALIZED_BORN: ComponentKey = ComponentKey::from_static("alpb.generalized_born");
    /// The correction for the solute's shape, `alpb.shape`; 0 for a solute
    /// without net charge.
    pub const SHAPE: ComponentKey = ComponentKey::from_static("alpb.shape");
    /// The surface tension of the accessible surface, `alpb.surface_tension`.
    pub const SURFACE_TENSION: ComponentKey = ComponentKey::from_static("alpb.surface_tension");
    /// The correction for exposed charges, `alpb.charge_surface`: each atom's
    /// squared charge times the exposed fraction of its surface.
    pub const CHARGE_SURFACE: ComponentKey = ComponentKey::from_static("alpb.charge_surface");
    /// The constant shift of the parameter set, `alpb.shift`.
    pub const SHIFT: ComponentKey = ComponentKey::from_static("alpb.shift");

    /// Prepares the solvation model of the topology that `charges` belong to.
    ///
    /// Uses the default options; [`Self::new_with`] takes others.
    ///
    /// Atom types come from a private copy of each unique molecule,
    /// prepared with [`kekule::perception::prepare`](kekule_chem::perception::prepare) and perceived with MDL
    /// aromaticity, so the topology needs no installed perception and is not
    /// changed. Nitrogen and phosphorus drawn with five bonds, as in
    /// `[H]C([H])([H])N(=O)=O`, take the types of their charge-separated
    /// form.
    ///
    /// # Errors
    ///
    /// - [`SolvationErrorKind::ChargeModel`] if the charges of a molecule come from
    ///   another model than the one `parameters` are for, unless the options
    ///   accept any. The check compares [`AlpbParameters::charge_model`] with
    ///   what the origin of the charges states, not the model's weights. A
    ///   lone atom is accepted from every model, since its charge is its
    ///   formal charge.
    /// - [`SolvationErrorKind::Preparation`] if a molecule cannot be prepared, as
    ///   when it has implicit hydrogens.
    /// - [`SolvationErrorKind::MissingParameter`] if `parameters` do not cover an atom,
    ///   such as one of an element they were not fitted for.
    pub fn new(
        charges: &PartialCharges,
        parameters: &AlpbParameters,
    ) -> Result<Self, SolvationError> {
        Self::new_with(charges, parameters, &Default::default())
    }

    /// [`Self::new`] under `options`.
    ///
    /// # Errors
    ///
    /// As [`Self::new`].
    pub fn new_with(
        charges: &PartialCharges,
        parameters: &AlpbParameters,
        options: &AlpbOptions,
    ) -> Result<Self, SolvationError> {
        if !options.any_charge_model {
            check_charge_model(charges, parameters)?;
        }
        let topology = charges.shared_topology();
        let unique = topology.unique_molecules();
        let classes = unique
            .classes()
            .iter()
            .map(|class| {
                atom_types(
                    topology
                        .molecule(class.representative())
                        .expect("a class names a molecule"),
                )
            })
            .collect::<Result<Vec<_>, _>>()?;
        let types = unique
            .expand_atom_values(&topology, &classes)
            .expect("every unique molecule has one type per atom");
        let values = types
            .iter()
            .zip(topology.atom_ids())
            .map(|(atom_type, atom)| {
                parameters.resolve(atom_type).ok_or_else(|| {
                    SolvationError::from(SolvationErrorKind::MissingParameter {
                        atom,
                        atom_type: atom_type.as_ref().into(),
                    })
                })
            })
            .collect::<Result<Vec<_>, _>>()?;
        let model = Model::new(charges.charges().to_vec(), &values, parameters.globals());
        Ok(Self {
            topology,
            parameters: parameters.clone(),
            atom_types: types,
            model,
        })
    }

    /// The parameters of the potential.
    pub fn parameters(&self) -> &AlpbParameters {
        &self.parameters
    }

    /// Clones the handle to the bound snapshot, without copying topology data.
    pub fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(&self.topology)
    }

    /// The atom type given to the atom at a dense index, such as `N.plus`, or
    /// `None` past the last atom.
    ///
    /// The crate's `MODEL.md` lists the types. The parameters may lack a type
    /// and supply the values of one it falls back to.
    pub fn atom_type_at(&self, index: AtomIndex) -> Option<&str> {
        self.atom_types.get(index.index()).map(AsRef::as_ref)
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
        check_structure(&self.topology, structure)?;
        let mut gradients: [Vec<Vector3>; TERMS] =
            std::array::from_fn(|_| vec![Vector3::zero(); structure.atom_count()]);
        let energies = self.run(
            structure,
            &mut Scratch::default(),
            &mut Gradients::Terms(&mut gradients),
        )?;
        KEYS.iter()
            .zip(energies)
            .zip(gradients)
            .map(|((key, energy), gradient)| {
                ComponentEvaluation::new(
                    structure,
                    key.clone(),
                    MolarEnergy::from_kj_per_mol(energy),
                    gradient,
                )
            })
            .collect()
    }

    fn run(
        &self,
        structure: StructureView<'_>,
        scratch: &mut Scratch,
        gradients: &mut Gradients<'_>,
    ) -> Result<[f64; TERMS], EvaluationError> {
        let x = structure.positions().values();
        self.model
            .evaluate(x, scratch, gradients)
            .map_err(coincident)
    }
}

/// The failure for two atoms, by index, at the same place.
pub(crate) fn coincident(atoms: [usize; 2]) -> EvaluationError {
    EvaluationError::invalid_geometry(
        TermKey::SOLVATION,
        atoms
            .map(|i| {
                AtomIndex::new(u32::try_from(i).expect("atom positions fit the atom index width"))
            })
            .to_vec(),
        SingularGeometry::CoincidentAtoms,
    )
}

fn energy_from(energies: [f64; TERMS]) -> Result<Energy, EvaluationError> {
    Energy::from_components(KEYS.iter().zip(energies).map(|(key, energy)| {
        EnergyComponent::new(key.clone(), MolarEnergy::from_kj_per_mol(energy))
    }))
}

impl Potential for AlpbPotential {
    fn topology(&self) -> &Topology {
        &self.topology
    }

    /// Skips every gradient.
    fn compute_energy(&self, structure: StructureView<'_>) -> Result<Energy, EvaluationError> {
        energy_from(self.run(structure, &mut Scratch::default(), &mut Gradients::None)?)
    }

    /// The five components named by this type's constants, in their order.
    fn component_keys(&self) -> &[ComponentKey] {
        &KEYS
    }

    /// Accumulates the gradient in the workspace's buffer, and keeps the
    /// model's own buffers in its scratch.
    fn compute(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
    ) -> Result<Energy, EvaluationError> {
        let parts = workspace.begin_split::<Scratch>(structure.atom_count());
        let energies = self.run(
            structure,
            parts.scratch,
            &mut Gradients::Total(parts.gradient),
        )?;
        energy_from(energies)
    }
}

fn check_charge_model(
    charges: &PartialCharges,
    parameters: &AlpbParameters,
) -> Result<(), SolvationError> {
    for molecule in charges.topology().molecules() {
        if molecule.atom_count() <= 1 {
            continue;
        }
        let model = parameters::charge_model(&charges.origins()[molecule.index()]);
        if model != parameters.charge_model() {
            return Err(SolvationErrorKind::ChargeModel {
                molecule: molecule.index(),
                charges: model.into(),
                parameters: parameters.charge_model().into(),
            }
            .into());
        }
    }
    Ok(())
}

/// The type of every atom of a molecule, in its atom order.
fn atom_types(molecule: Molecule<'_>) -> Result<Vec<Arc<str>>, SolvationError> {
    let preparation = |error: ChemistryError| SolvationError::preparation(molecule.index(), error);
    let (prepared, mut perception) =
        prepare(molecule, PreparationPolicy::default()).map_err(preparation)?;
    let options = AromaticityOptions::for_molecule(&prepared);
    // The copy's atoms and bonds follow the molecule's; failures name the
    // topology's.
    perceive_aromaticity(
        &prepared,
        &mut perception,
        &AromaticityOptions {
            model: AromaticityModel::Mdl,
            ..options
        },
    )
    .map_err(|error| preparation(error.mapped(molecule.atoms(), molecule.bonds())))?;
    let prepared = Perceived::new(&prepared, &perception).expect("the perception is of this copy");
    Ok(typing::atom_types(prepared))
}
