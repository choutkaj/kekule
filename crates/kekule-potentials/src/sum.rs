//! Sums of potentials over one topology.

use std::fmt;
use std::sync::Arc;

use kekule::parallel::Run;
use kekule::structure::StructureView;
use kekule::topology::Topology;

use crate::error::{PotentialError, PotentialErrorKind};
use crate::key::ComponentKey;
use crate::potential::{Energy, EnergyComponent, EvaluationError, EvaluationErrorKind, Potential};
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
/// use kekule::parallel::Run;
/// use kekule::topology::Topology;
/// use kekule::units::MolarEnergy;
/// use kekule_potentials::{ComponentKey, Energy, EvaluationError, Potential, Sum, Workspace};
///
/// /// `1/2 |x|^2` kJ/mol per atom, with `x` in nm.
/// struct Tether(Arc<Topology>);
///
/// impl Potential for Tether {
///     fn topology(&self) -> &Topology {
///         &self.0
///     }
///
///     fn compute(
///         &self,
///         structure: StructureView<'_>,
///         workspace: &mut Workspace,
///         _run: Run<'_>,
///     ) -> Result<Energy, EvaluationError> {
///         let points = structure.positions().values();
///         let energy = points.iter().map(|p| 0.5 * (p.x * p.x + p.y * p.y + p.z * p.z)).sum();
///         for (g, p) in workspace.begin(points.len()).iter_mut().zip(points) {
///             *g = Vector3::new(p.x, p.y, p.z);
///         }
///         Energy::new(MolarEnergy::from_kj_per_mol(energy))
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
///     fn compute(
///         &self,
///         structure: StructureView<'_>,
///         workspace: &mut Workspace,
///         _run: Run<'_>,
///     ) -> Result<Energy, EvaluationError> {
///         workspace.begin(structure.atom_count());
///         Energy::new(MolarEnergy::from_kj_per_mol(1.0))
///     }
/// }
///
/// let topology = smiles::read("[H][H]", &Default::default())?.topology;
/// let points = vec![Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 0.0, 0.0)];
/// let structure = Structure::new(topology, Positions::from_nm(points)?)?;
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
/// assert_eq!(energy.component(&tether).unwrap().as_kj_per_mol(), 2.0);
/// assert_eq!(energy.component(&offset).unwrap().as_kj_per_mol(), 1.0);
/// assert_eq!(energy.total().as_kj_per_mol(), 3.0);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone)]
pub struct Sum {
    topology: Arc<Topology>,
    parts: Vec<Part>,
    keys: Vec<ComponentKey>,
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

    /// Appends the components of `part`'s `energy` under the sum's keys.
    fn collect(
        &self,
        part: &Part,
        energy: &Energy,
        components: &mut Vec<EnergyComponent>,
    ) -> Result<(), EvaluationError> {
        let reported = energy.components();
        let undeclared = || {
            EvaluationError::new(
                EvaluationErrorKind::UndeclaredComponents {
                    part: part.label.clone(),
                },
                format!(
                    "The {} part returned energy components other than the ones it declares.",
                    part.label
                ),
            )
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
                .any(|(component, key)| component.key != *key)
        {
            return Err(undeclared());
        }
        let keys = &self.keys[part.start..part.start + reported.len()];
        components.extend(
            reported
                .iter()
                .zip(keys)
                .map(|(component, key)| EnergyComponent::new(key.clone(), component.energy)),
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
            .finish_non_exhaustive()
    }
}

impl Potential for Sum {
    fn topology(&self) -> &Topology {
        &self.topology
    }

    fn component_keys(&self) -> &[ComponentKey] {
        &self.keys
    }

    /// Evaluates the parts one after another, each under `run`, through
    /// [`Potential::evaluate_into_with`].
    fn compute(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
        run: Run<'_>,
    ) -> Result<Energy, EvaluationError> {
        let mut components = Vec::with_capacity(self.keys.len());
        let split = workspace.begin_split::<()>(structure.atom_count());
        let mut parts = split.parts;
        for (index, part) in self.parts.iter().enumerate() {
            let child = parts.part(index);
            let energy = part.potential.evaluate_into_with(structure, child, run)?;
            self.collect(part, &energy, &mut components)?;
            for (total, g) in split.gradient.iter_mut().zip(child.gradient()) {
                *total += *g;
            }
        }
        Energy::from_components(components)
    }

    /// Asks each part for its energy alone, with [`Potential::energy`].
    fn compute_energy(&self, structure: StructureView<'_>) -> Result<Energy, EvaluationError> {
        let mut components = Vec::with_capacity(self.keys.len());
        for part in &self.parts {
            let energy = part.potential.energy(structure)?;
            self.collect(part, &energy, &mut components)?;
        }
        Energy::from_components(components)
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
    /// - [`PotentialErrorKind::Empty`] without parts.
    /// - [`PotentialErrorKind::DuplicateLabel`] if two parts share a label.
    /// - [`PotentialErrorKind::PartTopologyMismatch`] for a part whose topology does not
    ///   share the sum's layout.
    /// - [`PotentialErrorKind::DuplicateComponent`] if two components of the sum
    ///   would share a key.
    /// - [`PotentialErrorKind::PrefixedKey`] if a prefixed key is not a valid key, such as
    ///   one longer than [`MAX_KEY_LEN`](crate::MAX_KEY_LEN), naming the part.
    pub fn build(self) -> Result<Sum, PotentialError> {
        if self.parts.is_empty() {
            return Err(PotentialError::new(
                PotentialErrorKind::Empty,
                "The sum has no parts.",
            ));
        }
        let mut parts: Vec<Part> = Vec::with_capacity(self.parts.len());
        let mut keys: Vec<ComponentKey> = Vec::new();
        for (label, potential) in self.parts {
            if parts.iter().any(|part| part.label == label) {
                let message = format!("Two parts of the sum are labeled {label}.");
                return Err(PotentialError::new(
                    PotentialErrorKind::DuplicateLabel(label),
                    message,
                ));
            }
            if !self.topology.shares_layout(potential.topology()) {
                let message = format!("The {label} part has a different topology layout.");
                return Err(PotentialError::new(
                    PotentialErrorKind::PartTopologyMismatch { part: label },
                    message,
                ));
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
                            Err(error) => {
                                let message =
                                    format!("Cannot prefix the components of the {label} part.");
                                return Err(PotentialError::new(
                                    PotentialErrorKind::PrefixedKey { part: label },
                                    message,
                                )
                                .with_source(error));
                            }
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
                let message = format!("The {label} part repeats the {key} component.");
                return Err(PotentialError::new(
                    PotentialErrorKind::DuplicateComponent { key, part: label },
                    message,
                ));
            }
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
        })
    }
}
