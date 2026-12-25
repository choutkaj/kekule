//! Sums of potentials over one topology.

use std::fmt;
use std::sync::Arc;

use kekule::diagnostics::{Countable, LengthMismatch, TopologyMismatch};
use kekule::parallel::Run;
use kekule::structure::StructureView;
use kekule::topology::Topology;
use kekule::units::{Quantity, CANONICAL_GRADIENT_UNIT};

use crate::key::{ComponentKey, KeyError};
use crate::potential::{
    Capabilities, Energy, EnergyComponent, Evaluation, EvaluationError, Potential,
};
use crate::workspace::Workspace;

/// The sum of several potentials of one topology layout, itself a
/// [`Potential`].
///
/// Each part has a label, a [`ComponentKey`]. The sum's energy decomposes
/// into its parts' components in part order:
///
/// - A part whose energy is not decomposed (its
///   [`Potential::component_keys`] is empty) contributes one component, its
///   total, keyed by its label.
/// - A decomposed part contributes its own components, keyed as it keys
///   them, or `<label>.<key>` when the sum is built
///   [with prefixed components](SumBuilder::with_prefixed_components).
///
/// Every component key of the sum is distinct, and its total is the sum of
/// its components. The gradient is the sum of the parts' gradients.
/// [`Potential::energy`] asks each part for its energy alone, and
/// [`Potential::evaluate_into`] gives each part its own child
/// [`Workspace::part`], so the parts keep their buffers between calls.
/// [`Potential::evaluate_into_with`] passes its run on to each part. The
/// first part that fails fails the sum with its error.
///
/// The sum supports periodic cells only when every part does, and reports a
/// cheap energy when any part does.
///
/// Every part covers the whole topology. A model of only some of its atoms,
/// such as an embedded region, is a part once it is wrapped as a potential
/// of the whole topology.
///
/// # Example
///
/// A harmonic tether of every atom to the origin plus a constant offset:
///
/// ```
/// use std::sync::Arc;
///
/// use kekule::{math::{Point3, Vector3}, smiles, structure::{Positions, Structure, StructureView}};
/// use kekule::topology::Topology;
/// use kekule::units::{Quantity, CANONICAL_ENERGY_UNIT, CANONICAL_GRADIENT_UNIT, NANOMETER};
/// use kekule_potentials::{ComponentKey, Energy, Evaluation, EvaluationError, Potential, Sum};
///
/// /// `1/2 |x|^2` kJ/mol per atom, with `x` in nm.
/// struct Tether(Arc<Topology>);
///
/// impl Potential for Tether {
///     fn topology(&self) -> &Topology {
///         &self.0
///     }
///
///     fn evaluate(&self, structure: StructureView<'_>) -> Result<Evaluation, EvaluationError> {
///         let points = structure.positions().values().into_value();
///         let energy = points.iter().map(|p| 0.5 * (p.x * p.x + p.y * p.y + p.z * p.z)).sum();
///         let gradient = points.iter().map(|p| Vector3::new(p.x, p.y, p.z)).collect();
///         Evaluation::new(
///             structure,
///             Energy::new(Quantity::new(energy, CANONICAL_ENERGY_UNIT))?,
///             Quantity::new(gradient, CANONICAL_GRADIENT_UNIT),
///         )
///     }
/// }
///
/// /// A constant energy of 1 kJ/mol.
/// struct Offset(Arc<Topology>);
///
/// impl Potential for Offset {
///     fn topology(&self) -> &Topology {
///         &self.0
///     }
///
///     fn evaluate(&self, structure: StructureView<'_>) -> Result<Evaluation, EvaluationError> {
///         let gradient = vec![Vector3::zero(); structure.atom_count()];
///         Evaluation::new(
///             structure,
///             Energy::new(Quantity::new(1.0, CANONICAL_ENERGY_UNIT))?,
///             Quantity::new(gradient, CANONICAL_GRADIENT_UNIT),
///         )
///     }
/// }
///
/// let topology = smiles::to_topology("[H][H]")?;
/// let points = vec![Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)];
/// let structure = Structure::new(topology, Positions::new(Quantity::new(points, NANOMETER))?)?;
///
/// let tether = ComponentKey::new("example.tether")?;
/// let offset = ComponentKey::new("example.offset")?;
/// let sum = Sum::builder(structure.shared_topology())
///     .with_part(tether.clone(), Tether(structure.shared_topology()))
///     .with_part(offset.clone(), Offset(structure.shared_topology()))
///     .build()?;
/// assert!(sum.component_keys() == [tether.clone(), offset.clone()]);
///
/// let energy = sum.energy(structure.as_structure_view())?;
/// assert_eq!(energy.component(&tether).unwrap().into_value(), 2.0);
/// assert_eq!(energy.component(&offset).unwrap().into_value(), 1.0);
/// assert_eq!(energy.total().into_value(), 3.0);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone)]
pub struct Sum {
    topology: Arc<Topology>,
    parts: Vec<Part>,
    keys: Vec<ComponentKey>,
    capabilities: Capabilities,
}

#[derive(Clone)]
struct Part {
    label: ComponentKey,
    potential: Arc<dyn Potential>,
    /// The part's own keys, as built; empty when undecomposed.
    declared: Box<[ComponentKey]>,
    /// The index of the part's first component in `Sum::keys`.
    start: usize,
}

impl Sum {
    /// Starts a sum of potentials bound to `topology`.
    pub fn builder(topology: impl Into<Arc<Topology>>) -> SumBuilder {
        SumBuilder {
            topology: topology.into(),
            parts: Vec::new(),
            prefixed: false,
        }
    }

    /// Clones the handle to the bound snapshot, without copying topology data.
    pub fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(&self.topology)
    }

    /// The parts with their labels, in order.
    pub fn parts(&self) -> impl ExactSizeIterator<Item = (&ComponentKey, &dyn Potential)> {
        self.parts
            .iter()
            .map(|part| (&part.label, &*part.potential as &dyn Potential))
    }

    fn check_topology(&self, structure: StructureView<'_>) -> Result<(), EvaluationError> {
        if self.topology.shares_layout(structure.topology()) {
            Ok(())
        } else {
            Err(EvaluationError::TopologyMismatch(
                TopologyMismatch::Structure,
            ))
        }
    }

    /// Appends the components of `part`'s `energy` under the sum's keys.
    fn collect(
        &self,
        part: &Part,
        energy: &Energy,
        components: &mut Vec<EnergyComponent>,
    ) -> Result<(), EvaluationError> {
        let reported = energy.components();
        let undeclared = || EvaluationError::UndeclaredComponents {
            part: part.label.clone(),
        };
        if part.declared.is_empty() {
            if !reported.is_empty() {
                return Err(undeclared());
            }
            components.push(EnergyComponent::new(
                self.keys[part.start].clone(),
                energy.total(),
            ));
            return Ok(());
        }
        if reported.len() != part.declared.len()
            || reported
                .iter()
                .zip(part.declared.iter())
                .any(|(component, key)| component.key() != key)
        {
            return Err(undeclared());
        }
        let keys = &self.keys[part.start..part.start + reported.len()];
        components.extend(
            reported
                .iter()
                .zip(keys)
                .map(|(component, key)| EnergyComponent::new(key.clone(), component.energy())),
        );
        Ok(())
    }
}

impl fmt::Debug for Sum {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Sum")
            .field(
                "parts",
                &self
                    .parts
                    .iter()
                    .map(|part| &part.label)
                    .collect::<Vec<_>>(),
            )
            .field("component_keys", &self.keys)
            .field("capabilities", &self.capabilities)
            .finish_non_exhaustive()
    }
}

impl Potential for Sum {
    fn topology(&self) -> &Topology {
        &self.topology
    }

    fn evaluate(&self, structure: StructureView<'_>) -> Result<Evaluation, EvaluationError> {
        let mut workspace = Workspace::new();
        let energy = self.evaluate_into(structure, &mut workspace)?;
        Evaluation::new(
            structure,
            energy,
            Quantity::new(workspace.take_gradient(), CANONICAL_GRADIENT_UNIT),
        )
    }

    /// Asks each part for its energy alone, with [`Potential::energy`].
    fn energy(&self, structure: StructureView<'_>) -> Result<Energy, EvaluationError> {
        self.check_topology(structure)?;
        let mut components = Vec::with_capacity(self.keys.len());
        for part in &self.parts {
            let energy = part.potential.energy(structure)?;
            self.collect(part, &energy, &mut components)?;
        }
        Energy::from_components(components)
    }

    fn capabilities(&self) -> Capabilities {
        self.capabilities
    }

    fn component_keys(&self) -> &[ComponentKey] {
        &self.keys
    }

    fn evaluate_into(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
    ) -> Result<Energy, EvaluationError> {
        self.evaluate_into_with(structure, workspace, Run::new())
    }

    /// Evaluates the parts one after another, each under `run`.
    fn evaluate_into_with(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
        run: Run<'_>,
    ) -> Result<Energy, EvaluationError> {
        self.check_topology(structure)?;
        let atom_count = structure.atom_count();
        let mut components = Vec::with_capacity(self.keys.len());
        let mut split = workspace.begin_split::<()>(atom_count);
        for (index, part) in self.parts.iter().enumerate() {
            let child = split.parts.part(index);
            let energy = part.potential.evaluate_into_with(structure, child, run)?;
            self.collect(part, &energy, &mut components)?;
            let gradient = child.gradient().into_value();
            if gradient.len() != atom_count {
                return Err(EvaluationError::GradientCountMismatch(LengthMismatch::new(
                    Countable::Gradient,
                    atom_count,
                    gradient.len(),
                )));
            }
            for (total, g) in split.gradient.iter_mut().zip(gradient) {
                *total += *g;
            }
        }
        let energy = Energy::from_components(components)?;
        workspace.finish(structure, energy)
    }
}

/// Builds a [`Sum`]; see [`Sum::builder`].
pub struct SumBuilder {
    topology: Arc<Topology>,
    parts: Vec<(ComponentKey, Arc<dyn Potential>)>,
    prefixed: bool,
}

impl fmt::Debug for SumBuilder {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("SumBuilder")
            .field(
                "parts",
                &self
                    .parts
                    .iter()
                    .map(|(label, _)| label)
                    .collect::<Vec<_>>(),
            )
            .field("prefixed", &self.prefixed)
            .finish_non_exhaustive()
    }
}

impl SumBuilder {
    /// Adds `potential` as the next part, labeled `label`.
    ///
    /// Pass an `Arc<P>` or an `Arc<dyn Potential>` to share a potential
    /// with other owners.
    #[must_use]
    pub fn with_part<P: Potential + 'static>(mut self, label: ComponentKey, potential: P) -> Self {
        self.parts.push((label, Arc::new(potential)));
        self
    }

    /// Sets whether the components of a decomposed part are keyed
    /// `<label>.<key>` rather than by the part's own keys. Off by default.
    #[must_use]
    pub fn with_prefixed_components(mut self, prefixed: bool) -> Self {
        self.prefixed = prefixed;
        self
    }

    /// Checks the parts and builds the sum.
    ///
    /// # Errors
    ///
    /// - [`SumError::Empty`] without parts.
    /// - [`SumError::DuplicateLabel`] if two parts share a label.
    /// - [`SumError::TopologyMismatch`] for a part whose topology does not
    ///   share the sum's layout.
    /// - [`SumError::DuplicateComponent`] if two components of the sum
    ///   would share a key.
    /// - [`SumError::Key`] if a prefixed key is not a valid key, such as
    ///   one longer than [`MAX_KEY_LEN`](crate::MAX_KEY_LEN), naming the part.
    pub fn build(self) -> Result<Sum, SumError> {
        if self.parts.is_empty() {
            return Err(SumError::Empty);
        }
        let mut parts: Vec<Part> = Vec::with_capacity(self.parts.len());
        let mut keys: Vec<ComponentKey> = Vec::new();
        let mut capabilities = Capabilities::new()
            .with_periodic_cells(true)
            .with_cheap_energy(false);
        for (label, potential) in self.parts {
            if parts.iter().any(|part| part.label == label) {
                return Err(SumError::DuplicateLabel(label));
            }
            if !self.topology.shares_layout(potential.topology()) {
                return Err(SumError::TopologyMismatch { part: label });
            }
            let declared: Box<[ComponentKey]> = potential.component_keys().into();
            let start = keys.len();
            if declared.is_empty() {
                keys.push(label.clone());
            } else {
                for key in declared.iter() {
                    keys.push(if self.prefixed {
                        match ComponentKey::new(format!("{}.{}", label.as_str(), key.as_str())) {
                            Ok(key) => key,
                            Err(error) => return Err(SumError::Key { part: label, error }),
                        }
                    } else {
                        key.clone()
                    });
                }
            }
            if let Some(key) = keys[start..]
                .iter()
                .enumerate()
                .find(|&(offset, key)| keys[..start + offset].contains(key))
                .map(|(_, key)| key.clone())
            {
                return Err(SumError::DuplicateComponent { key, part: label });
            }
            let own = potential.capabilities();
            capabilities = capabilities
                .with_periodic_cells(capabilities.periodic_cells() && own.periodic_cells())
                .with_cheap_energy(capabilities.cheap_energy() || own.cheap_energy());
            parts.push(Part {
                label,
                potential,
                declared,
                start,
            });
        }
        Ok(Sum {
            topology: self.topology,
            parts,
            keys,
            capabilities,
        })
    }
}

/// A [`Sum`] that cannot be built from its parts.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum SumError {
    /// The builder has no parts.
    Empty,
    /// Two parts share this label.
    DuplicateLabel(ComponentKey),
    /// The topology of the labeled part does not share the sum's layout; an
    /// independently equal topology does not either.
    TopologyMismatch {
        /// The part's label.
        part: ComponentKey,
    },
    /// Two components of the sum would share a key. Label the parts so that
    /// their components differ, or build the sum with
    /// [`SumBuilder::with_prefixed_components`].
    DuplicateComponent {
        /// The repeated key.
        key: ComponentKey,
        /// The label of the part that repeats it.
        part: ComponentKey,
    },
    /// Prefixing a component of the labeled part with its label gives text
    /// that is not a valid key, such as one longer than
    /// [`MAX_KEY_LEN`](crate::MAX_KEY_LEN). Shorten the label, or build the
    /// sum without prefixed components.
    Key {
        /// The part's label.
        part: ComponentKey,
        /// Why the prefixed key is not valid.
        error: KeyError,
    },
}

impl fmt::Display for SumError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => f.write_str("The sum has no parts."),
            Self::DuplicateLabel(label) => write!(f, "Two parts of the sum are labeled {label}."),
            Self::TopologyMismatch { part } => {
                write!(f, "The {part} part has a different topology layout.")
            }
            Self::DuplicateComponent { key, part } => {
                write!(f, "The {part} part repeats the {key} component.")
            }
            Self::Key { part, .. } => {
                write!(f, "Cannot prefix the components of the {part} part.")
            }
        }
    }
}

impl std::error::Error for SumError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Key { error, .. } => Some(error),
            _ => None,
        }
    }
}
