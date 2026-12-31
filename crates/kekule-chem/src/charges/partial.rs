//! Checked partial charges of one topology, and the function that assigns
//! them.

use std::sync::Arc;

use super::error::{model_failure, non_finite, sum_mismatch};
use super::{ChargeModel, ChargeOrigin};
use crate::diagnostics::ChemistryError;
use kekule_core::diagnostics::{Countable, LengthMismatch};
use kekule_core::fixed_u32_id::FixedId;
use kekule_core::topology::{AtomIndex, Molecule, Topology};
use kekule_core::units::Charge;

/// How far a molecule's charges may sum from its formal charge: 1e-6 e.
///
/// It holds for every model, so a [`PartialCharges`] means the same
/// whatever charged it.
pub const CHARGE_SUM_TOLERANCE: Charge = Charge::from_e(1e-6);

/// One partial charge per atom of one shared topology, with where each
/// molecule's charges came from.
///
/// [`assign`], [`Self::from_values`] and [`Self::from_molecules`] check
/// every value: one finite charge per
/// atom, in elementary charges and atom order, one [`ChargeOrigin`] per
/// molecule ([`Topology::molecules`]), and each molecule's charges summing
/// to its formal charge within [`CHARGE_SUM_TOLERANCE`]. Charges are never
/// rescaled.
///
/// It holds no geometry or force-field parameters, and keeps the topology
/// snapshot it was made for.
#[derive(Debug, Clone)]
pub struct PartialCharges {
    topology: Arc<Topology>,
    charges: Vec<f64>,
    origins: Vec<ChargeOrigin>,
}

impl PartialCharges {
    /// Checks charges in atom order that all come from `origin`.
    ///
    /// # Errors
    ///
    /// - [`LengthMismatch`](crate::diagnostics::ChemistryErrorKind::LengthMismatch) unless there is one charge per atom.
    /// - [`NonFiniteCharge`](crate::diagnostics::ChemistryErrorKind::NonFiniteCharge) for the first charge that is not finite.
    /// - [`ChargeSum`](crate::diagnostics::ChemistryErrorKind::ChargeSum) for the first molecule whose charges miss its
    ///   formal charge.
    pub fn from_values(
        topology: impl Into<Arc<Topology>>,
        charges: Vec<f64>,
        origin: ChargeOrigin,
    ) -> Result<Self, ChemistryError> {
        let topology = topology.into();
        let origins = vec![origin; topology.molecule_count()];
        Self::from_molecules(topology, charges, origins)
    }

    /// Checks charges in atom order with one origin per molecule, in
    /// molecule order, for charges assigned molecule by molecule from
    /// several sources. [`assign`] runs these checks on a model's result.
    ///
    /// ```
    /// use kekule::charges::{ChargeModelName, ChargeOrigin, PartialCharges};
    ///
    /// let ions = kekule::smiles::read("[Na+].[Cl-]", &Default::default())?.topology;
    /// let origins = vec![
    ///     ChargeOrigin::new(ChargeModelName::from_static("example.library")),
    ///     ChargeOrigin::new(ChargeModelName::from_static("example.model")),
    /// ];
    /// let values = vec![1.0, -1.0];
    /// let charges = PartialCharges::from_molecules(ions, values, origins)?;
    /// assert_eq!(charges.origins()[1].model().as_str(), "example.model");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// - [`LengthMismatch`](crate::diagnostics::ChemistryErrorKind::LengthMismatch) unless there is one charge per atom and one
    ///   origin per molecule.
    /// - [`NonFiniteCharge`](crate::diagnostics::ChemistryErrorKind::NonFiniteCharge) for the first charge that is not finite.
    /// - [`ChargeSum`](crate::diagnostics::ChemistryErrorKind::ChargeSum) for the first molecule whose charges miss its
    ///   formal charge.
    pub fn from_molecules(
        topology: impl Into<Arc<Topology>>,
        charges: Vec<f64>,
        origins: Vec<ChargeOrigin>,
    ) -> Result<Self, ChemistryError> {
        let topology = topology.into();
        let atoms = topology.atom_count();
        if charges.len() != atoms {
            return Err(ChemistryError::length_mismatch(LengthMismatch::new(
                Countable::PartialCharge,
                atoms,
                charges.len(),
            )));
        }
        if let Some(index) = charges.iter().position(|q| !q.is_finite()) {
            return Err(non_finite(AtomIndex::from_index(index)));
        }
        let molecules = topology.molecule_count();
        if origins.len() != molecules {
            return Err(ChemistryError::length_mismatch(LengthMismatch::new(
                Countable::ChargeOrigin,
                molecules,
                origins.len(),
            )));
        }
        for molecule in topology.molecules() {
            let sum: f64 = molecule
                .atoms()
                .iter()
                .map(|atom| charges[atom.index()])
                .sum();
            let formal = molecule.formal_charge();
            let deviation = (sum - formal as f64).abs();
            if deviation.is_nan() || deviation > CHARGE_SUM_TOLERANCE.as_e() {
                return Err(sum_mismatch(molecule.index(), Charge::from_e(sum), formal));
            }
        }
        Ok(Self {
            topology,
            charges,
            origins,
        })
    }

    /// The topology snapshot whose atoms are charged.
    pub fn topology(&self) -> &Topology {
        &self.topology
    }

    /// Clones the handle to the charged snapshot, without copying topology
    /// data.
    pub fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(&self.topology)
    }

    /// The charges in e, in atom order.
    pub fn charges(&self) -> &[f64] {
        self.charges.as_slice()
    }

    /// The charge of one atom, or `None` when the topology has no such atom.
    pub fn atom(&self, atom: AtomIndex) -> Option<Charge> {
        self.charges.get(atom.index()).copied().map(Charge::from_e)
    }

    /// Where each molecule's charges came from, in molecule order: entry `i`
    /// is that of [`Topology::molecule`]`(i)`.
    pub fn origins(&self) -> &[ChargeOrigin] {
        &self.origins
    }

    /// Where the charge of `atom` came from, or `None` when the topology has
    /// no such atom.
    pub fn origin(&self, atom: AtomIndex) -> Option<&ChargeOrigin> {
        let molecule = self.topology.molecule_of(atom)?;
        self.origins.get(molecule.index())
    }
}

/// Charges one molecule with `model` and checks the charges as
/// [`PartialCharges`] does: one finite charge per atom, summing to the
/// molecule's formal charge within [`CHARGE_SUM_TOLERANCE`]. For callers
/// that charge some molecules themselves; [`assign`] charges a whole
/// topology.
///
/// ```
/// use kekule::charges::{self, FormalCharges};
///
/// let topology = kekule::smiles::read("O.[Na+]", &Default::default())?.topology;
/// let sodium = topology.molecule(1).unwrap();
/// let charged = charges::assign_molecule(&FormalCharges, sodium)?;
/// assert_eq!(charged.charges(), &[1.0]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// - [`ChargeModel`](crate::diagnostics::ChemistryErrorKind::ChargeModel) naming the molecule when the model fails on it,
///   or with a [`LengthMismatch`] as the source when it does not return one
///   charge per atom.
/// - [`NonFiniteCharge`](crate::diagnostics::ChemistryErrorKind::NonFiniteCharge) naming the topology atom of a non-finite
///   charge, and [`ChargeSum`](crate::diagnostics::ChemistryErrorKind::ChargeSum) when the charges do not sum to the
///   formal charge.
pub fn assign_molecule(
    model: &dyn ChargeModel,
    molecule: Molecule<'_>,
) -> Result<super::MoleculeCharges, ChemistryError> {
    let index = molecule.index();
    let charged = model
        .charge(molecule)
        .map_err(|error| error.of_molecule(index))?;
    if charged.charges.len() != molecule.atom_count() {
        let mismatch = LengthMismatch::new(
            Countable::PartialCharge,
            molecule.atom_count(),
            charged.charges.len(),
        );
        return Err(model_failure(index, mismatch));
    }
    if let Some(local) = charged.charges.iter().position(|q| !q.is_finite()) {
        return Err(non_finite(molecule.atoms()[local]));
    }
    let sum: f64 = charged.charges.iter().sum();
    let formal = molecule.formal_charge();
    let deviation = (sum - formal as f64).abs();
    if deviation.is_nan() || deviation > CHARGE_SUM_TOLERANCE.as_e() {
        return Err(sum_mismatch(index, Charge::from_e(sum), formal));
    }
    Ok(charged)
}

/// Assigns charges to `topology`'s atoms with `model`, and checks them.
///
/// The model charges the representative of each unique molecule
/// ([`Topology::unique_molecules`]) once, and every member takes its
/// representative's charges and origin atom for atom.
///
/// ```
/// use kekule::charges::{self, FormalCharges};
///
/// let topology = kekule::smiles::read("[Na+].O.[Cl-].O", &Default::default())?.topology;
/// let charges = charges::assign(&FormalCharges, topology)?;
/// assert_eq!(charges.charges(), &[1.0, 0.0, -1.0, 0.0]);
/// assert_eq!(charges.origins().len(), 4);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// - [`ChargeModel`](crate::diagnostics::ChemistryErrorKind::ChargeModel) naming the representative molecule when the
///   model fails on it, or with a [`LengthMismatch`] as the source when it
///   does not return one charge per atom of the molecule.
/// - [`NonFiniteCharge`](crate::diagnostics::ChemistryErrorKind::NonFiniteCharge) and [`ChargeSum`](crate::diagnostics::ChemistryErrorKind::ChargeSum) as
///   [`assign_molecule`] returns them for a representative.
pub fn assign(
    model: &dyn ChargeModel,
    topology: impl Into<Arc<Topology>>,
) -> Result<PartialCharges, ChemistryError> {
    let topology = topology.into();
    let unique = topology.unique_molecules();
    let mut values = Vec::with_capacity(unique.len());
    let mut class_origins = Vec::with_capacity(unique.len());
    for class in unique.classes() {
        let index = class.representative();
        let molecule = topology.molecule(index).expect("a class names a molecule");
        let charged = assign_molecule(model, molecule)?;
        values.push(charged.charges);
        class_origins.push(charged.origin);
    }
    let charges = unique
        .expand_atom_values(&topology, &values)
        .expect("every class has one charge per atom of its representative");
    let origins = (0..topology.molecule_count())
        .map(|molecule| {
            let class = unique
                .class_of(molecule)
                .expect("every molecule has a class");
            class_origins[class].clone()
        })
        .collect();
    // Members hold their representative's checked charges atom for atom.
    Ok(PartialCharges {
        topology,
        charges,
        origins,
    })
}
