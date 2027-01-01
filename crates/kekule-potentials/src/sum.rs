//! Sums of potentials over one topology.

use std::fmt;
use std::sync::Arc;

use kekule_core::structure::StructureView;
use kekule_core::topology::Topology;

use crate::error::{PotentialError, PotentialErrorKind};
use crate::potential::{Energy, EnergyComponent, EvaluationError, EvaluationErrorKind, Potential};
use crate::workspace::Workspace;

/// The sum of several potentials of one topology layout, itself a
/// [`Potential`].
///
/// Each part has a label, a `&'static str`. The sum's energy decomposes into
/// its parts' components in part order:
///
/// - A part whose energy is not decomposed (its
///   [`Potential::component_names`] is empty) contributes one component, its
///   total, named by its label.
/// - A decomposed part contributes its own components, named as it names
///   them.
///
/// Every component name of the sum is distinct, and its total is the sum of
/// its components. A caller who needs each part's own energy, such as two
/// parts whose components share names, evaluates the parts of
/// [`Sum::parts`] one by one. The gradient is the sum of the parts' gradients.
/// [`Potential::energy`] asks each part for its energy alone, and
/// [`Potential::evaluate_into`] gives each part its own child
/// [`Workspace::part`], so the parts keep their buffers between calls. The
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
/// use kekule::topology::Topology;
/// use kekule::units::MolarEnergy;
/// use kekule_potentials::{Energy, EvaluationError, Potential, Sum, Workspace};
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
/// let sum = Sum::builder(structure.shared_topology())
///     .with_part("example.tether", Tether(structure.shared_topology()))
///     .with_part("example.offset", Offset(structure.shared_topology()))
///     .build()?;
/// assert_eq!(sum.component_names(), ["example.tether", "example.offset"]);
///
/// let energy = sum.energy(structure.as_structure_view())?;
/// assert_eq!(energy.component("example.tether").unwrap().as_kj_per_mol(), 2.0);
/// assert_eq!(energy.component("example.offset").unwrap().as_kj_per_mol(), 1.0);
/// assert_eq!(energy.total().as_kj_per_mol(), 3.0);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone)]
pub struct Sum {
    topology: Arc<Topology>,
    parts: Vec<Part>,
    names: Vec<&'static str>,
}

#[derive(Clone)]
struct Part {
    label: &'static str,
    potential: Arc<dyn Potential>,
    /// The part's own names, as built; empty when undecomposed.
    declared: Box<[&'static str]>,
}

impl Sum {
    /// Starts a sum of potentials bound to `topology`.
    pub fn builder(topology: impl Into<Arc<Topology>>) -> SumBuilder {
        SumBuilder {
            topology: topology.into(),
            parts: Vec::new(),
        }
    }

    /// Clones the handle to the bound snapshot, without copying topology data.
    pub fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(&self.topology)
    }

    /// The parts with their labels, in order.
    pub fn parts(&self) -> impl ExactSizeIterator<Item = (&'static str, &dyn Potential)> {
        self.parts
            .iter()
            .map(|part| (part.label, &*part.potential as &dyn Potential))
    }
}

impl Part {
    /// Appends the components of the part's `energy`, after checking them
    /// against the part's declared names.
    fn collect(
        &self,
        energy: &Energy,
        components: &mut Vec<EnergyComponent>,
    ) -> Result<(), EvaluationError> {
        let reported = energy.components();
        let undeclared = || {
            EvaluationError::new(
                EvaluationErrorKind::UndeclaredComponents { part: self.label },
                format!(
                    "The \"{}\" part returned energy components other than the ones it declares.",
                    self.label
                ),
            )
        };
        if self.declared.is_empty() {
            if !reported.is_empty() {
                return Err(undeclared());
            }
            components.push(EnergyComponent::new(self.label, energy.total()));
            return Ok(());
        }
        if reported.len() != self.declared.len()
            || reported
                .iter()
                .zip(self.declared.iter())
                .any(|(component, name)| component.name != *name)
        {
            return Err(undeclared());
        }
        components.extend_from_slice(reported);
        Ok(())
    }
}

impl fmt::Debug for Sum {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Sum")
            .field(
                "parts",
                &self.parts.iter().map(|part| part.label).collect::<Vec<_>>(),
            )
            .field("component_names", &self.names)
            .finish_non_exhaustive()
    }
}

impl Potential for Sum {
    fn topology(&self) -> &Topology {
        &self.topology
    }

    fn component_names(&self) -> &[&'static str] {
        &self.names
    }

    /// Evaluates the parts one after another, through
    /// [`Potential::evaluate_into`].
    fn compute(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
    ) -> Result<Energy, EvaluationError> {
        let mut components = Vec::with_capacity(self.names.len());
        let split = workspace.begin_split::<()>(structure.atom_count());
        let mut parts = split.parts;
        for (index, part) in self.parts.iter().enumerate() {
            let child = parts.part(index);
            let energy = part.potential.evaluate_into(structure, child)?;
            part.collect(&energy, &mut components)?;
            for (total, g) in split.gradient.iter_mut().zip(child.gradient()) {
                *total += *g;
            }
        }
        Energy::from_components(components)
    }

    /// Asks each part for its energy alone, with [`Potential::energy`].
    fn compute_energy(&self, structure: StructureView<'_>) -> Result<Energy, EvaluationError> {
        let mut components = Vec::with_capacity(self.names.len());
        for part in &self.parts {
            let energy = part.potential.energy(structure)?;
            part.collect(&energy, &mut components)?;
        }
        Energy::from_components(components)
    }
}

/// Builds a [`Sum`]; see [`Sum::builder`].
pub struct SumBuilder {
    topology: Arc<Topology>,
    parts: Vec<(&'static str, Arc<dyn Potential>)>,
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
            .finish_non_exhaustive()
    }
}

impl SumBuilder {
    /// Adds `potential` as the next part, labeled `label`.
    ///
    /// Pass an `Arc<P>` or an `Arc<dyn Potential>` to share a potential
    /// with other owners.
    #[must_use]
    pub fn with_part<P: Potential + 'static>(mut self, label: &'static str, potential: P) -> Self {
        self.parts.push((label, Arc::new(potential)));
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
    ///   would share a name.
    pub fn build(self) -> Result<Sum, PotentialError> {
        if self.parts.is_empty() {
            return Err(PotentialError::new(
                PotentialErrorKind::Empty,
                "The sum has no parts.",
            ));
        }
        let mut parts: Vec<Part> = Vec::with_capacity(self.parts.len());
        let mut names: Vec<&'static str> = Vec::new();
        // The label of the part that contributes each name.
        let mut owners: Vec<&'static str> = Vec::new();
        for (label, potential) in self.parts {
            if parts.iter().any(|part| part.label == label) {
                let message = format!("Two parts of the sum are labeled \"{label}\".");
                return Err(PotentialError::new(
                    PotentialErrorKind::DuplicateLabel(label),
                    message,
                ));
            }
            if !self.topology.shares_layout(potential.topology()) {
                let message = format!("The \"{label}\" part has a different topology layout.");
                return Err(PotentialError::new(
                    PotentialErrorKind::PartTopologyMismatch { part: label },
                    message,
                ));
            }
            let declared: Box<[&'static str]> = potential.component_names().into();
            let start = names.len();
            if declared.is_empty() {
                names.push(label);
            } else {
                names.extend_from_slice(&declared);
            }
            owners.resize(names.len(), label);
            let repeated = (start..names.len()).find_map(|index| {
                let name = names[index];
                names[..index]
                    .iter()
                    .position(|&earlier| earlier == name)
                    .map(|earlier| (name, owners[earlier]))
            });
            if let Some((name, first)) = repeated {
                let message = format!(
                    "The \"{label}\" part repeats the \"{name}\" component of the \"{first}\" part."
                );
                return Err(PotentialError::new(
                    PotentialErrorKind::DuplicateComponent {
                        name,
                        first,
                        part: label,
                    },
                    message,
                ));
            }
            parts.push(Part {
                label,
                potential,
                declared,
            });
        }
        Ok(Sum {
            topology: self.topology,
            parts,
            names,
        })
    }
}
