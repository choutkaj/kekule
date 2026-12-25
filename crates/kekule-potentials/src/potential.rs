//! The evaluation contract shared by every potential and optimizer.
//!
//! [`Potential`] makes no assumption about how an energy is built, so pairwise
//! force fields, machine-learned models, and quantum-chemical backends can all
//! implement it. A prepared potential binds one topology layout and evaluates
//! any [`StructureView`] sharing it, including perceived snapshots: a
//! [`kekule::structure::Structure`], a geometry, or a trajectory frame.
//! Results are validated at this boundary and stored in Kekule's canonical
//! units (kJ/mol and kJ/mol/nm).

use std::fmt;
use std::sync::Arc;

use kekule::diagnostics::{Cancelled, LengthMismatch, TopologyMismatch};
use kekule::math::Vector3;
use kekule::parallel::Run;
use kekule::structure::StructureView;
use kekule::topology::{InstanceAtomId, Topology};
use kekule::units::{Quantity, UnitError, CANONICAL_ENERGY_UNIT, CANONICAL_GRADIENT_UNIT};

use crate::key::{ComponentKey, TermKey};
use crate::workspace::{check_gradient, count_mismatch, Workspace};

/// Energy-and-gradient evaluator bound to one topology layout.
///
/// A prepared potential is immutable: evaluation never changes it, and it can
/// be shared between threads, for example to evaluate trajectory frames in
/// parallel. Buffers and coordinate-dependent caches that repeated
/// evaluations reuse live in a caller-owned [`Workspace`], passed to
/// [`Self::evaluate_into`], not in the potential.
///
/// Accepting a [`StructureView`] does not imply support for every structure
/// field. [`Self::capabilities`] states what a potential supports, such as
/// periodic cells, and unsupported state is rejected with a structured
/// [`EvaluationError`].
///
/// Potentials compose: [`Sum`](crate::Sum) adds the energies and gradients of
/// several potentials of one topology, and `Arc<P>` and `Box<P>` are
/// potentials whenever `P` is.
///
/// # Implementing this trait
///
/// This trait is the extension point for energy backends. Only
/// [`Self::topology`] and [`Self::evaluate`] are required; override the other
/// methods when the potential can do better than their defaults. An
/// implementation must keep this contract:
///
/// - [`Self::topology`] returns the snapshot the potential was prepared for,
///   unchanged for the potential's whole life. [`Self::capabilities`] and
///   [`Self::component_keys`] are fixed for its life as well.
/// - Every evaluation method accepts every view whose topology shares that
///   layout, including perceived snapshots, and returns
///   [`EvaluationError::TopologyMismatch`] for any other view, including
///   one of an independently equal topology.
/// - State the potential cannot evaluate, such as an unsupported periodic
///   cell, is rejected with an error rather than ignored.
/// - Results are built with [`Evaluation::new`], [`Energy`] and
///   [`Workspace::finish`], so they are finite and in canonical units;
///   gradients are exact derivatives.
/// - Every returned [`Energy`] has exactly the components of
///   [`Self::component_keys`], in that order, or none when that list is
///   empty.
/// - [`Self::evaluate`], [`Self::energy`], [`Self::evaluate_into`] and
///   [`Self::evaluate_into_with`] agree: the same structure gives the same
///   energy and gradient through each, on any executor.
/// - Evaluation does not mutate the potential, which is `Send + Sync`.
///
/// [`Self::evaluate_into`] and [`Self::evaluate_into_with`] add these rules:
///
/// 1. On success, [`Workspace::gradient`] is exactly the gradient
///    [`Self::evaluate`] would return, and the method returns the value of
///    [`Workspace::finish`].
/// 2. On failure, the workspace's contents are unspecified.
/// 3. Results never depend on what the workspace held before: it may be
///    fresh, or have served another structure or another potential, even
///    one of the same type. Scratch such as a neighbor list checks itself
///    against the potential and the coordinates, or is rebuilt.
/// 4. A composite potential gives each part its own child workspace,
///    [`Workspace::part`], never its own scratch, and passes its run on to
///    each.
///
/// ```
/// use std::sync::Arc;
///
/// use kekule::diagnostics::TopologyMismatch;
/// use kekule::structure::StructureView;
/// use kekule::topology::Topology;
/// use kekule::units::{Quantity, CANONICAL_ENERGY_UNIT, CANONICAL_GRADIENT_UNIT};
/// use kekule_potentials::{Energy, Evaluation, EvaluationError, Potential};
///
/// /// `k |x|^2` summed over atoms.
/// struct Well {
///     topology: Arc<Topology>,
///     k: f64,
/// }
///
/// impl Potential for Well {
///     fn topology(&self) -> &Topology {
///         &self.topology
///     }
///
///     fn evaluate(&self, structure: StructureView<'_>) -> Result<Evaluation, EvaluationError> {
///         if !self.topology.shares_layout(structure.topology()) {
///             return Err(EvaluationError::TopologyMismatch(TopologyMismatch::Structure));
///         }
///         let points = structure.positions().values().into_value();
///         let mut energy = 0.0;
///         let mut gradient = Vec::with_capacity(points.len());
///         for p in points {
///             let r = *p - kekule::math::Point3::new(0.0, 0.0, 0.0);
///             energy += self.k * r.norm_squared();
///             gradient.push(r * (2.0 * self.k));
///         }
///         Evaluation::new(
///             structure,
///             Energy::new(Quantity::new(energy, CANONICAL_ENERGY_UNIT))?,
///             Quantity::new(gradient, CANONICAL_GRADIENT_UNIT),
///         )
///     }
/// }
/// ```
pub trait Potential: Send + Sync {
    /// The topology snapshot this potential was prepared for. Evaluation
    /// accepts any snapshot sharing its layout.
    fn topology(&self) -> &Topology;

    /// Evaluates the energy and its Cartesian gradient.
    fn evaluate(&self, structure: StructureView<'_>) -> Result<Evaluation, EvaluationError>;

    /// Evaluates only the energy.
    ///
    /// Implementations should override this when an energy-only path is
    /// cheaper, and then report [`Capabilities::cheap_energy`]. The default
    /// evaluates and discards the gradient. Some coordinates, such as an
    /// exactly linear strained angle, have a defined energy but no defined
    /// gradient; an energy-only override may accept them.
    fn energy(&self, structure: StructureView<'_>) -> Result<Energy, EvaluationError> {
        self.evaluate(structure).map(Evaluation::into_energy)
    }

    /// What this potential supports. The default supports nothing beyond the
    /// required methods: [`Capabilities::new`].
    fn capabilities(&self) -> Capabilities {
        Capabilities::new()
    }

    /// The keys of the components of every [`Energy`] this potential
    /// returns, in order. The default, an empty list, means the energy is
    /// not decomposed.
    fn component_keys(&self) -> &[ComponentKey] {
        &[]
    }

    /// Evaluates the energy and writes the gradient into `workspace`, where
    /// [`Workspace::gradient`] reads it.
    ///
    /// Repeated calls with one workspace reuse its allocations. The default
    /// calls [`Self::evaluate`] and copies its gradient; a potential with its
    /// own buffers or scratch overrides it, keeping the rules of the trait
    /// documentation.
    fn evaluate_into(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
    ) -> Result<Energy, EvaluationError> {
        let evaluation = self.evaluate(structure)?;
        if evaluation.gradient.len() != structure.atom_count() {
            return Err(count_mismatch(structure, evaluation.gradient.len()));
        }
        workspace
            .begin(structure.atom_count())
            .copy_from_slice(&evaluation.gradient);
        workspace.finish(structure, evaluation.into_energy())
    }

    /// [`Self::evaluate_into`] under a [`Run`], which an optimizer passes on
    /// from its own.
    ///
    /// The result does not depend on the run: not on its executor, nor on how
    /// many threads that has. An evaluation reports no progress. The default
    /// polls the run's cancellation once and calls [`Self::evaluate_into`] on
    /// the calling thread; a potential that can spread its work overrides it.
    ///
    /// # Errors
    ///
    /// As [`Self::evaluate_into`], and [`EvaluationError::Cancelled`] once
    /// the run's cancellation is requested.
    fn evaluate_into_with(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
        run: Run<'_>,
    ) -> Result<Energy, EvaluationError> {
        run.check()?;
        self.evaluate_into(structure, workspace)
    }
}

macro_rules! forward_potential {
    ($pointer:ident) => {
        /// Forwards every method to the pointee.
        impl<P: Potential + ?Sized> Potential for $pointer<P> {
            fn topology(&self) -> &Topology {
                (**self).topology()
            }

            fn evaluate(
                &self,
                structure: StructureView<'_>,
            ) -> Result<Evaluation, EvaluationError> {
                (**self).evaluate(structure)
            }

            fn energy(&self, structure: StructureView<'_>) -> Result<Energy, EvaluationError> {
                (**self).energy(structure)
            }

            fn capabilities(&self) -> Capabilities {
                (**self).capabilities()
            }

            fn component_keys(&self) -> &[ComponentKey] {
                (**self).component_keys()
            }

            fn evaluate_into(
                &self,
                structure: StructureView<'_>,
                workspace: &mut Workspace,
            ) -> Result<Energy, EvaluationError> {
                (**self).evaluate_into(structure, workspace)
            }

            fn evaluate_into_with(
                &self,
                structure: StructureView<'_>,
                workspace: &mut Workspace,
                run: Run<'_>,
            ) -> Result<Energy, EvaluationError> {
                (**self).evaluate_into_with(structure, workspace, run)
            }
        }
    };
}

forward_potential!(Arc);
forward_potential!(Box);

/// What a [`Potential`] supports, beyond the evaluation every potential
/// provides.
///
/// [`Capabilities::new`] supports nothing; each `with_*` setter adds one
/// capability. More capabilities may be added; each starts unsupported.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Capabilities {
    periodic_cells: bool,
    cheap_energy: bool,
}

impl Capabilities {
    /// No capabilities.
    pub const fn new() -> Self {
        Self {
            periodic_cells: false,
            cheap_energy: false,
        }
    }

    /// Sets whether the potential evaluates views with a periodic cell.
    #[must_use]
    pub const fn with_periodic_cells(mut self, periodic_cells: bool) -> Self {
        self.periodic_cells = periodic_cells;
        self
    }

    /// Sets whether [`Potential::energy`] is cheaper than
    /// [`Potential::evaluate`].
    #[must_use]
    pub const fn with_cheap_energy(mut self, cheap_energy: bool) -> Self {
        self.cheap_energy = cheap_energy;
        self
    }

    /// Whether the potential evaluates views with a periodic cell. Without
    /// this capability, such a view fails with
    /// [`EvaluationError::UnsupportedPeriodicCell`].
    pub const fn periodic_cells(&self) -> bool {
        self.periodic_cells
    }

    /// Whether [`Potential::energy`] is cheaper than [`Potential::evaluate`],
    /// so that an optimizer can probe energies alone.
    pub const fn cheap_energy(&self) -> bool {
        self.cheap_energy
    }
}

impl Default for Capabilities {
    /// No capabilities, as [`Capabilities::new`].
    fn default() -> Self {
        Self::new()
    }
}

/// One component of an [`Energy`]: a key and its energy.
#[derive(Debug, Clone, PartialEq)]
pub struct EnergyComponent {
    key: ComponentKey,
    energy: Quantity<f64>,
}

impl EnergyComponent {
    /// A component of `energy` named `key`, for [`Energy::from_components`],
    /// which checks it.
    pub fn new(key: ComponentKey, energy: Quantity<f64>) -> Self {
        Self { key, energy }
    }

    /// Which contribution this is.
    pub fn key(&self) -> &ComponentKey {
        &self.key
    }

    /// The contribution's energy, finite and in kJ/mol when part of an
    /// [`Energy`].
    pub const fn energy(&self) -> Quantity<f64> {
        self.energy
    }
}

/// A validated finite energy, optionally decomposed into components.
///
/// When components are present, the total is their sum in the order given.
/// Potentials without a meaningful decomposition report no components.
#[derive(Debug, Clone, PartialEq)]
pub struct Energy {
    total: Quantity<f64>,
    components: Vec<EnergyComponent>,
}

impl Energy {
    /// An energy without a decomposition.
    ///
    /// # Errors
    ///
    /// [`EvaluationError::Unit`] if `total` is not an energy, and
    /// [`EvaluationError::NonFiniteEnergy`] if it is not finite.
    pub fn new(total: Quantity<f64>) -> Result<Self, EvaluationError> {
        let total = total.into_unit(CANONICAL_ENERGY_UNIT)?;
        if !total.value().is_finite() {
            return Err(EvaluationError::NonFiniteEnergy);
        }
        Ok(Self {
            total,
            components: Vec::new(),
        })
    }

    /// An energy whose total is the ordered sum of distinct components.
    ///
    /// # Errors
    ///
    /// [`EvaluationError::Unit`] if a component is not an energy,
    /// [`EvaluationError::NonFiniteEnergy`] if a component or the total is not
    /// finite, and [`EvaluationError::DuplicateComponent`] if a key repeats.
    pub fn from_components(
        components: impl IntoIterator<Item = EnergyComponent>,
    ) -> Result<Self, EvaluationError> {
        let components = components.into_iter();
        let mut total = 0.0;
        let mut checked: Vec<EnergyComponent> = Vec::with_capacity(components.size_hint().0);
        for EnergyComponent { key, energy } in components {
            let energy = energy.into_unit(CANONICAL_ENERGY_UNIT)?;
            if !energy.value().is_finite() {
                return Err(EvaluationError::NonFiniteEnergy);
            }
            if checked.iter().any(|c| c.key == key) {
                return Err(EvaluationError::DuplicateComponent(key));
            }
            total += energy.value();
            checked.push(EnergyComponent { key, energy });
        }
        if !total.is_finite() {
            return Err(EvaluationError::NonFiniteEnergy);
        }
        Ok(Self {
            total: Quantity::new(total, CANONICAL_ENERGY_UNIT),
            components: checked,
        })
    }

    /// The finite total energy in kJ/mol.
    pub fn total(&self) -> Quantity<f64> {
        self.total
    }

    /// The decomposition in the order given, each in kJ/mol; empty when the
    /// potential reports none.
    pub fn components(&self) -> &[EnergyComponent] {
        &self.components
    }

    /// The energy of one component in kJ/mol, or `None` if the decomposition
    /// does not contain `key`.
    pub fn component(&self, key: &ComponentKey) -> Option<Quantity<f64>> {
        self.components
            .iter()
            .find(|c| c.key == *key)
            .map(|c| c.energy)
    }
}

/// A validated energy and Cartesian gradient `dE/dx` for one structure.
///
/// The gradient has one finite vector per topology atom in dense order. It is
/// the derivative of the potential energy; forces are its negation.
#[derive(Debug, Clone)]
pub struct Evaluation {
    topology: Arc<Topology>,
    energy: Energy,
    gradient: Vec<Vector3>,
}

impl PartialEq for Evaluation {
    fn eq(&self, other: &Self) -> bool {
        self.topology.shares_layout(&other.topology)
            && self.energy == other.energy
            && self.gradient == other.gradient
    }
}

impl Evaluation {
    /// Validates a backend's result for `structure`, which it binds by snapshot.
    ///
    /// `gradient` holds one vector per topology atom in dense order.
    ///
    /// # Errors
    ///
    /// - [`EvaluationError::Unit`] if `gradient` is not an energy per length.
    /// - [`EvaluationError::GradientCountMismatch`] if it does not have one
    ///   vector per atom of `structure`.
    /// - [`EvaluationError::NonFiniteGradient`] naming the first atom whose
    ///   gradient is not finite.
    pub fn new(
        structure: StructureView<'_>,
        energy: Energy,
        gradient: Quantity<Vec<Vector3>>,
    ) -> Result<Self, EvaluationError> {
        let gradient = gradient.into_unit(CANONICAL_GRADIENT_UNIT)?.into_value();
        check_gradient(structure, &gradient)?;
        Ok(Self {
            topology: structure.shared_topology(),
            energy,
            gradient,
        })
    }

    /// The exact topology snapshot of the evaluated structure.
    pub fn topology(&self) -> &Topology {
        &self.topology
    }

    /// Clones the handle to the evaluated snapshot, without copying topology
    /// data.
    pub fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(&self.topology)
    }

    /// The validated energy.
    pub fn energy(&self) -> &Energy {
        &self.energy
    }

    /// The energy, discarding the gradient.
    pub fn into_energy(self) -> Energy {
        self.energy
    }

    /// The finite gradient `dE/dx` in kJ/(mol nm), one vector per topology atom
    /// in dense order.
    pub fn gradient(&self) -> Quantity<&[Vector3]> {
        Quantity::new(self.gradient.as_slice(), CANONICAL_GRADIENT_UNIT)
    }

    /// The gradient of one atom in kJ/(mol nm), or `None` if `structure` does not
    /// share this evaluation's topology layout or has no atom `atom`.
    pub fn gradient_for(
        &self,
        structure: StructureView<'_>,
        atom: InstanceAtomId,
    ) -> Option<Quantity<Vector3>> {
        if !self.topology.shares_layout(structure.topology()) {
            return None;
        }
        let index = structure.topology().atom_index(atom)?;
        self.gradient
            .get(index.index())
            .map(|g| Quantity::new(*g, CANONICAL_GRADIENT_UNIT))
    }

    /// The largest per-atom gradient norm, the usual convergence measure.
    pub fn max_gradient_norm(&self) -> Quantity<f64> {
        Quantity::new(max_norm(&self.gradient), CANONICAL_GRADIENT_UNIT)
    }
}

pub(crate) fn max_norm(vectors: &[Vector3]) -> f64 {
    vectors.iter().map(|v| v.norm()).fold(0.0, f64::max)
}

/// Coordinates at which a required interaction is mathematically undefined.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SingularGeometry {
    /// Two interacting atoms share a position.
    CoincidentAtoms,
    /// An angle arm has zero (or underflowing) length.
    DegenerateAngle,
    /// A strained angle is exactly linear, so its gradient direction is undefined.
    LinearAngle,
    /// A torsion axis has zero length or an outer atom lies on the axis.
    DegenerateDihedral,
    /// An inversion's plane is undefined because its first three atoms are
    /// collinear, its out-of-plane bond has zero length, or, when a gradient is
    /// requested, that bond is exactly perpendicular to the plane.
    DegenerateOutOfPlane,
}

impl fmt::Display for SingularGeometry {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::CoincidentAtoms => "coincident atoms",
            Self::DegenerateAngle => "a degenerate angle",
            Self::LinearAngle => "a strained linear angle",
            Self::DegenerateDihedral => "a degenerate dihedral",
            Self::DegenerateOutOfPlane => "a degenerate out-of-plane angle",
        })
    }
}

/// A failed energy or gradient evaluation.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum EvaluationError {
    /// The evaluated view ([`TopologyMismatch::Structure`]) does not share the
    /// potential's topology layout.
    TopologyMismatch(TopologyMismatch),
    /// The potential has no evaluation policy for periodic cells.
    UnsupportedPeriodicCell,
    /// The coordinates are singular for a required term.
    InvalidGeometry {
        /// The term that is undefined.
        term: TermKey,
        /// The atoms of the term.
        atoms: Vec<InstanceAtomId>,
        /// Why the term is undefined.
        kind: SingularGeometry,
    },
    /// The potential produced a non-finite energy.
    NonFiniteEnergy,
    /// An energy decomposition named one component twice.
    DuplicateComponent(ComponentKey),
    /// A part of a [`Sum`](crate::Sum) returned energy components other
    /// than the ones its [`Potential::component_keys`] declares, which
    /// breaks the trait contract.
    UndeclaredComponents {
        /// The part's label in the sum.
        part: ComponentKey,
    },
    /// The potential produced a number of
    /// [`Countable::Gradient`](kekule::diagnostics::Countable::Gradient)s other than
    /// the structure's atom count.
    GradientCountMismatch(LengthMismatch),
    /// The potential produced a non-finite gradient.
    NonFiniteGradient {
        /// The atom whose gradient is not finite.
        atom: InstanceAtomId,
    },
    /// A quantity could not be converted to the canonical unit; see the
    /// source.
    Unit(UnitError),
    /// The cancellation of the run given to
    /// [`Potential::evaluate_into_with`] stopped the evaluation.
    Cancelled(Cancelled),
    /// A backend reported a non-geometric failure; see the source.
    Backend(Arc<dyn std::error::Error + Send + Sync>),
}

impl PartialEq for EvaluationError {
    /// Backend failures compare equal when their messages are equal.
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::UnsupportedPeriodicCell, Self::UnsupportedPeriodicCell)
            | (Self::Cancelled(_), Self::Cancelled(_))
            | (Self::NonFiniteEnergy, Self::NonFiniteEnergy) => true,
            (Self::TopologyMismatch(subject), Self::TopologyMismatch(other)) => subject == other,
            (
                Self::InvalidGeometry { term, atoms, kind },
                Self::InvalidGeometry {
                    term: other_term,
                    atoms: other_atoms,
                    kind: other_kind,
                },
            ) => term == other_term && atoms == other_atoms && kind == other_kind,
            (Self::DuplicateComponent(key), Self::DuplicateComponent(other)) => key == other,
            (Self::UndeclaredComponents { part }, Self::UndeclaredComponents { part: other }) => {
                part == other
            }
            (Self::GradientCountMismatch(mismatch), Self::GradientCountMismatch(other)) => {
                mismatch == other
            }
            (Self::NonFiniteGradient { atom }, Self::NonFiniteGradient { atom: other }) => {
                atom == other
            }
            (Self::Unit(error), Self::Unit(other)) => error == other,
            (Self::Backend(error), Self::Backend(other)) => {
                Arc::ptr_eq(error, other) || error.to_string() == other.to_string()
            }
            _ => false,
        }
    }
}

impl EvaluationError {
    /// A backend failure caused by `error`.
    pub fn backend(error: impl std::error::Error + Send + Sync + 'static) -> Self {
        Self::Backend(Arc::new(error))
    }

    /// Whether the failure is caused only by the evaluated coordinates.
    pub const fn is_invalid_geometry(&self) -> bool {
        matches!(self, Self::InvalidGeometry { .. })
    }
}

impl fmt::Display for EvaluationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TopologyMismatch(mismatch) => mismatch.fmt(f),
            Self::UnsupportedPeriodicCell => {
                f.write_str("The potential does not support periodic cells.")
            }
            Self::InvalidGeometry { term, atoms, kind } => {
                write!(f, "The {term} of ")?;
                for (index, atom) in atoms.iter().enumerate() {
                    if index + 1 == atoms.len() && index != 0 {
                        f.write_str(" and ")?;
                    } else if index != 0 {
                        f.write_str(", ")?;
                    }
                    write!(f, "{atom}")?;
                }
                write!(f, " has {kind}.")
            }
            Self::NonFiniteEnergy => f.write_str("The potential energy is not finite."),
            Self::DuplicateComponent(key) => {
                write!(f, "The energy decomposition repeats the {key} component.")
            }
            Self::UndeclaredComponents { part } => write!(
                f,
                "The {part} part returned energy components other than the ones it declares."
            ),
            Self::GradientCountMismatch(mismatch) => mismatch.fmt(f),
            Self::NonFiniteGradient { atom } => {
                write!(f, "The gradient on {atom} is not finite.")
            }
            Self::Unit(_) => f.write_str("Cannot convert a quantity to its canonical unit."),
            Self::Cancelled(_) => f.write_str("The evaluation stopped."),
            Self::Backend(_) => f.write_str("The potential backend failed."),
        }
    }
}

impl std::error::Error for EvaluationError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Unit(error) => Some(error),
            Self::Cancelled(cancelled) => Some(cancelled),
            Self::Backend(error) => Some(error.as_ref()),
            _ => None,
        }
    }
}

impl From<Cancelled> for EvaluationError {
    fn from(cancelled: Cancelled) -> Self {
        Self::Cancelled(cancelled)
    }
}

impl From<UnitError> for EvaluationError {
    fn from(error: UnitError) -> Self {
        Self::Unit(error)
    }
}

/// The energy and gradient of one component of a decomposed potential.
#[derive(Debug, Clone, PartialEq)]
pub struct ComponentEvaluation {
    key: ComponentKey,
    energy: Quantity<f64>,
    gradient: Quantity<Vec<Vector3>>,
}

impl ComponentEvaluation {
    /// Validates one component's energy and gradient for `structure`.
    ///
    /// `gradient` holds one vector per topology atom in dense order.
    ///
    /// # Errors
    ///
    /// - [`EvaluationError::Unit`] if `energy` is not an energy or
    ///   `gradient` is not an energy per length.
    /// - [`EvaluationError::NonFiniteEnergy`] if `energy` is not finite.
    /// - [`EvaluationError::GradientCountMismatch`] if `gradient` does not
    ///   have one vector per atom of `structure`.
    /// - [`EvaluationError::NonFiniteGradient`] naming the first atom whose
    ///   gradient is not finite.
    pub fn new(
        structure: StructureView<'_>,
        key: ComponentKey,
        energy: Quantity<f64>,
        gradient: Quantity<Vec<Vector3>>,
    ) -> Result<Self, EvaluationError> {
        let energy = energy.into_unit(CANONICAL_ENERGY_UNIT)?;
        if !energy.value().is_finite() {
            return Err(EvaluationError::NonFiniteEnergy);
        }
        let gradient = gradient.into_unit(CANONICAL_GRADIENT_UNIT)?;
        check_gradient(structure, gradient.value())?;
        Ok(Self {
            key,
            energy,
            gradient,
        })
    }

    /// Which component this is.
    pub fn key(&self) -> &ComponentKey {
        &self.key
    }

    /// The component's finite energy in kJ/mol.
    pub const fn energy(&self) -> Quantity<f64> {
        self.energy
    }

    /// The component's finite gradient in kJ/(mol nm), one vector per topology
    /// atom in dense order.
    pub fn gradient(&self) -> &Quantity<Vec<Vector3>> {
        &self.gradient
    }
}

#[cfg(test)]
mod tests;
