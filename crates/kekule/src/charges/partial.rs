//! Checked partial charges of one topology, and the functions that assign them.

use std::sync::Arc;

use super::{ChargeError, ChargeModel, ChargeOrigin, ChargeSystem};
use crate::diagnostics::{Countable, LengthMismatch};
use crate::structure::StructureView;
use crate::topology::{InstanceAtomId, Topology, TopologyAtomIndex};
use crate::units::{Quantity, CANONICAL_CHARGE_UNIT, ELEMENTARY_CHARGE};

/// How far a molecule instance's charges may sum from its formal charge:
/// 1e-6 e.
///
/// One tolerance holds for every model, so a [`PartialCharges`] means the
/// same whatever charged it.
pub const CHARGE_SUM_TOLERANCE: Quantity<f64> = Quantity::new(1e-6, ELEMENTARY_CHARGE);

/// One partial charge per atom of one shared topology, with where each
/// molecule instance's charges came from.
///
/// Every value is checked when it is made, by [`assign`],
/// [`assign_for_structure`], [`Self::from_values`] or
/// [`Self::from_instances`]: one finite charge per
/// atom, in elementary charges and dense atom order, one [`ChargeOrigin`]
/// per instance, and each instance's charges summing to its formal charge
/// within [`CHARGE_SUM_TOLERANCE`]. Charges are never rescaled.
///
/// The value owns no geometry and no force-field parameters; it keeps the
/// exact topology snapshot it was made for.
#[derive(Debug, Clone)]
pub struct PartialCharges {
    topology: Arc<Topology>,
    charges: Vec<f64>,
    origins: Vec<ChargeOrigin>,
}

impl PartialCharges {
    /// Checks charges in dense atom order that all come from `origin`.
    ///
    /// # Errors
    ///
    /// - [`ChargeError::Unit`] if `charges` are not charges.
    /// - [`ChargeError::Count`] unless there is one charge per atom.
    /// - [`ChargeError::NonFinite`] for the first charge that is not finite.
    /// - [`ChargeError::Sum`] for the first instance whose charges miss its
    ///   formal charge.
    pub fn from_values(
        topology: impl Into<Arc<Topology>>,
        charges: Quantity<Vec<f64>>,
        origin: ChargeOrigin,
    ) -> Result<Self, ChargeError> {
        let topology = topology.into();
        let origins = vec![origin; topology.instance_count()];
        Self::from_instances(topology, charges, origins)
    }

    /// Checks charges in dense atom order with one origin per molecule
    /// instance, in instance order, as charges assigned instance by instance
    /// from several sources come.
    ///
    /// These are the checks [`assign`] runs on a model's result.
    ///
    /// ```
    /// use kekule::charges::{ChargeModelName, ChargeOrigin, PartialCharges};
    /// use kekule::topology::TopologyBuilder;
    /// use kekule::units::{Quantity, ELEMENTARY_CHARGE};
    ///
    /// let mut ions = kekule::smiles::to_molecules("[Na+].[Cl-]")?;
    /// let mut builder = TopologyBuilder::new();
    /// let chloride = builder.add_molecule_definition(ions.remove(1))?;
    /// let sodium = builder.add_molecule_definition(ions.remove(0))?;
    /// builder.add_instance(sodium)?;
    /// builder.add_instance(chloride)?;
    /// let origins = vec![
    ///     ChargeOrigin::new(ChargeModelName::from_static("example.library")),
    ///     ChargeOrigin::new(ChargeModelName::from_static("example.model")),
    /// ];
    /// let values = Quantity::new(vec![1.0, -1.0], ELEMENTARY_CHARGE);
    /// let charges = PartialCharges::from_instances(builder.build()?, values, origins)?;
    /// assert_eq!(charges.origins()[1].model().as_str(), "example.model");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// - [`ChargeError::Unit`] if `charges` are not charges.
    /// - [`ChargeError::Count`] unless there is one charge per atom and one
    ///   origin per instance.
    /// - [`ChargeError::NonFinite`] for the first charge that is not finite.
    /// - [`ChargeError::Sum`] for the first instance whose charges miss its
    ///   formal charge.
    pub fn from_instances(
        topology: impl Into<Arc<Topology>>,
        charges: Quantity<Vec<f64>>,
        origins: Vec<ChargeOrigin>,
    ) -> Result<Self, ChargeError> {
        let topology = topology.into();
        let charges = charges.into_unit(CANONICAL_CHARGE_UNIT)?.into_value();
        let atoms = topology.atom_count();
        if charges.len() != atoms {
            return Err(ChargeError::Count(LengthMismatch::new(
                Countable::PartialCharge,
                atoms,
                charges.len(),
            )));
        }
        if let Some(index) = charges.iter().position(|q| !q.is_finite()) {
            return Err(ChargeError::NonFinite(dense(index)));
        }
        let instances = topology.instance_count();
        if origins.len() != instances {
            return Err(ChargeError::Count(LengthMismatch::new(
                Countable::ChargeOrigin,
                instances,
                origins.len(),
            )));
        }
        let mut sums = vec![0.0; instances];
        for (atom, charge) in topology.atom_ids().iter().zip(&charges) {
            sums[atom.instance().index()] += charge;
        }
        for (instance, sum) in topology.instances().zip(sums) {
            let formal = instance.molecule().formal_charge();
            let deviation = (sum - formal as f64).abs();
            if deviation.is_nan() || deviation > CHARGE_SUM_TOLERANCE.into_value() {
                return Err(ChargeError::Sum {
                    instance: instance.id(),
                    sum: Quantity::new(sum, ELEMENTARY_CHARGE),
                    formal,
                });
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

    /// The charges in e, in dense atom order.
    pub fn charges(&self) -> Quantity<&[f64]> {
        Quantity::new(self.charges.as_slice(), CANONICAL_CHARGE_UNIT)
    }

    /// A copy of the charges in e, in dense atom order, as a system builder
    /// takes them.
    pub fn to_quantity(&self) -> Quantity<Vec<f64>> {
        Quantity::new(self.charges.clone(), CANONICAL_CHARGE_UNIT)
    }

    /// The charge of one atom, or `None` when the topology has no such atom.
    pub fn atom(&self, atom: InstanceAtomId) -> Option<Quantity<f64>> {
        self.atom_at(self.topology.atom_index(atom)?)
    }

    /// The charge of the atom at a dense index, or `None` past the last atom.
    pub fn atom_at(&self, index: TopologyAtomIndex) -> Option<Quantity<f64>> {
        self.charges
            .get(index.index())
            .map(|&charge| Quantity::new(charge, CANONICAL_CHARGE_UNIT))
    }

    /// Where each instance's charges came from, in instance order: entry `i`
    /// is instance `i`'s.
    pub fn origins(&self) -> &[ChargeOrigin] {
        &self.origins
    }
}

/// Assigns charges to `topology`'s atoms with `model`, and checks them.
///
/// # Errors
///
/// - [`ChargeError::GeometryRequired`] for a model that reads coordinates;
///   use [`assign_for_structure`].
/// - [`ChargeError::Model`] when the model fails.
/// - Any error of [`PartialCharges::from_instances`] for the model's
///   charges and origins.
pub fn assign(
    model: &dyn ChargeModel,
    topology: impl Into<Arc<Topology>>,
) -> Result<PartialCharges, ChargeError> {
    let topology = topology.into();
    if model.requires_geometry() {
        return Err(ChargeError::GeometryRequired(model.name()));
    }
    let computed = model.compute(ChargeSystem::new(&topology, None))?;
    PartialCharges::from_instances(topology, computed.charges, computed.origins)
}

/// Assigns charges to the atoms of `structure`'s topology with `model`, which
/// may read its coordinates, and checks them.
///
/// # Errors
///
/// As [`assign`], without [`ChargeError::GeometryRequired`].
pub fn assign_for_structure(
    model: &dyn ChargeModel,
    structure: StructureView<'_>,
) -> Result<PartialCharges, ChargeError> {
    let topology = structure.topology_arc();
    let computed = model.compute(ChargeSystem::new(topology, Some(structure)))?;
    PartialCharges::from_instances(Arc::clone(topology), computed.charges, computed.origins)
}

fn dense(index: usize) -> TopologyAtomIndex {
    TopologyAtomIndex::new(u32::try_from(index).expect("topology atom indices fit in u32"))
}
