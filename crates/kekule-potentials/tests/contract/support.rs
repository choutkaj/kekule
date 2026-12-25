//! Small potentials that exercise the contract.

use std::num::NonZeroUsize;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

use kekule::diagnostics::TopologyMismatch;
use kekule::math::{Point3, Vector3};
use kekule::parallel::{Executor, Run};
use kekule::structure::{Positions, Structure, StructureView};
use kekule::topology::Topology;
use kekule::units::{Quantity, CANONICAL_ENERGY_UNIT, CANONICAL_GRADIENT_UNIT, NANOMETER};
use kekule_potentials::{
    Capabilities, ComponentKey, Energy, EnergyComponent, Evaluation, EvaluationError, Potential,
    Workspace,
};

/// Ethanol's heavy atoms at `points`.
pub(crate) fn structure(points: &[[f64; 3]]) -> Structure {
    structure_of(kekule::smiles::to_topology("CCO").unwrap(), points)
}

pub(crate) fn structure_of(topology: Arc<Topology>, points: &[[f64; 3]]) -> Structure {
    let points = points
        .iter()
        .map(|&[x, y, z]| Point3::new(x, y, z))
        .collect::<Vec<_>>();
    Structure::new(
        topology,
        Positions::new(Quantity::new(points, NANOMETER)).unwrap(),
    )
    .unwrap()
}

pub(crate) fn start() -> Structure {
    structure(&[[0.3, -0.2, 0.1], [-0.1, 0.4, 0.05], [0.2, 0.2, -0.3]])
}

/// The same topology at other coordinates.
pub(crate) fn moved(structure: &Structure, shift: f64) -> Structure {
    let mut moved = structure.clone();
    let points = structure
        .positions()
        .values()
        .into_value()
        .iter()
        .map(|p| Point3::new(p.x + shift, p.y - 0.5 * shift, p.z + 0.25 * shift))
        .collect::<Vec<_>>();
    moved
        .geometry_mut()
        .set_positions(Quantity::new(points.as_slice(), NANOMETER))
        .unwrap();
    moved
}

fn check(topology: &Topology, structure: StructureView<'_>) -> Result<(), EvaluationError> {
    if topology.shares_layout(structure.topology()) {
        Ok(())
    } else {
        Err(EvaluationError::TopologyMismatch(
            TopologyMismatch::Structure,
        ))
    }
}

fn joules(value: f64) -> Quantity<f64> {
    Quantity::new(value, CANONICAL_ENERGY_UNIT)
}

/// `k sum_i |x_i - c|^2`, undecomposed; only `evaluate` is implemented.
pub(crate) struct Quadratic {
    pub(crate) topology: Arc<Topology>,
    pub(crate) k: f64,
    pub(crate) center: Point3,
}

impl Quadratic {
    pub(crate) fn new(structure: &Structure, k: f64) -> Self {
        Self {
            topology: structure.shared_topology(),
            k,
            center: Point3::new(0.1, -0.05, 0.02),
        }
    }

    fn terms(&self, structure: StructureView<'_>) -> (f64, Vec<Vector3>) {
        let mut energy = 0.0;
        let mut gradient = Vec::new();
        for p in structure.positions().values().into_value() {
            let r = *p - self.center;
            energy += self.k * r.norm_squared();
            gradient.push(r * (2.0 * self.k));
        }
        (energy, gradient)
    }
}

impl Potential for Quadratic {
    fn topology(&self) -> &Topology {
        &self.topology
    }

    fn evaluate(&self, structure: StructureView<'_>) -> Result<Evaluation, EvaluationError> {
        check(&self.topology, structure)?;
        let (energy, gradient) = self.terms(structure);
        Evaluation::new(
            structure,
            Energy::new(joules(energy))?,
            Quantity::new(gradient, CANONICAL_GRADIENT_UNIT),
        )
    }
}

/// Inputs and results of the last evaluation, kept in the scratch.
#[derive(Default)]
struct Memo {
    k: f64,
    center: Option<Point3>,
    points: Vec<Point3>,
    energy: f64,
    gradient: Vec<Vector3>,
}

/// A [`Quadratic`] that caches its last result in the workspace scratch and
/// reuses it only for identical parameters and coordinates: another
/// `Cached` may have filled the scratch.
pub(crate) struct Cached(pub(crate) Quadratic);

impl Potential for Cached {
    fn topology(&self) -> &Topology {
        &self.0.topology
    }

    fn evaluate(&self, structure: StructureView<'_>) -> Result<Evaluation, EvaluationError> {
        self.0.evaluate(structure)
    }

    fn capabilities(&self) -> Capabilities {
        Capabilities::new().with_periodic_cells(true)
    }

    fn evaluate_into(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
    ) -> Result<Energy, EvaluationError> {
        check(&self.0.topology, structure)?;
        let points = structure.positions().values().into_value();
        // The scratch is read while the gradient is written.
        let split = workspace.begin_split::<Memo>(structure.atom_count());
        let memo = split.scratch;
        if memo.k != self.0.k || memo.center != Some(self.0.center) || memo.points != points {
            let (energy, gradient) = self.0.terms(structure);
            *memo = Memo {
                k: self.0.k,
                center: Some(self.0.center),
                points: points.to_vec(),
                energy,
                gradient,
            };
        }
        split.gradient.copy_from_slice(&memo.gradient);
        let energy = memo.energy;
        workspace.finish(structure, Energy::new(joules(energy))?)
    }
}

/// Two components, `test.a` and `test.b`, of `k |x|^2` split by axis: x for
/// the first, y and z for the second. `reported` overrides the keys it
/// returns, to break the contract.
pub(crate) struct Split {
    pub(crate) topology: Arc<Topology>,
    pub(crate) keys: Vec<ComponentKey>,
    pub(crate) reported: Option<Vec<ComponentKey>>,
}

impl Split {
    pub(crate) fn new(structure: &Structure) -> Self {
        Self {
            topology: structure.shared_topology(),
            keys: vec![key("test.a"), key("test.b")],
            reported: None,
        }
    }
}

impl Potential for Split {
    fn topology(&self) -> &Topology {
        &self.topology
    }

    fn evaluate(&self, structure: StructureView<'_>) -> Result<Evaluation, EvaluationError> {
        check(&self.topology, structure)?;
        let (mut a, mut b) = (0.0, 0.0);
        let mut gradient = Vec::new();
        for p in structure.positions().values().into_value() {
            a += p.x * p.x;
            b += 3.0 * (p.y * p.y + p.z * p.z);
            gradient.push(Vector3::new(2.0 * p.x, 6.0 * p.y, 6.0 * p.z));
        }
        let keys = self.reported.as_ref().unwrap_or(&self.keys);
        let energy = Energy::from_components(
            keys.iter()
                .zip([a, b])
                .map(|(key, energy)| EnergyComponent::new(key.clone(), joules(energy))),
        )?;
        Evaluation::new(
            structure,
            energy,
            Quantity::new(gradient, CANONICAL_GRADIENT_UNIT),
        )
    }

    fn component_keys(&self) -> &[ComponentKey] {
        &self.keys
    }
}

/// A constant energy whose `evaluate` panics: only `energy` may be called.
pub(crate) struct EnergyOnly {
    pub(crate) topology: Arc<Topology>,
    pub(crate) energy: f64,
}

impl Potential for EnergyOnly {
    fn topology(&self) -> &Topology {
        &self.topology
    }

    fn evaluate(&self, _: StructureView<'_>) -> Result<Evaluation, EvaluationError> {
        panic!("evaluate was called on an energy-only potential")
    }

    fn energy(&self, structure: StructureView<'_>) -> Result<Energy, EvaluationError> {
        check(&self.topology, structure)?;
        Energy::new(joules(self.energy))
    }

    fn capabilities(&self) -> Capabilities {
        Capabilities::new().with_cheap_energy(true)
    }
}

/// Fails every evaluation with `error`.
pub(crate) struct Failing {
    pub(crate) topology: Arc<Topology>,
    pub(crate) error: EvaluationError,
}

impl Potential for Failing {
    fn topology(&self) -> &Topology {
        &self.topology
    }

    fn evaluate(&self, _: StructureView<'_>) -> Result<Evaluation, EvaluationError> {
        Err(self.error.clone())
    }

    fn energy(&self, _: StructureView<'_>) -> Result<Energy, EvaluationError> {
        Err(self.error.clone())
    }
}

/// Reports fixed capabilities.
pub(crate) struct Capable {
    pub(crate) inner: Quadratic,
    pub(crate) capabilities: Capabilities,
}

impl Potential for Capable {
    fn topology(&self) -> &Topology {
        &self.inner.topology
    }

    fn evaluate(&self, structure: StructureView<'_>) -> Result<Evaluation, EvaluationError> {
        self.inner.evaluate(structure)
    }

    fn capabilities(&self) -> Capabilities {
        self.capabilities
    }
}

/// Counts which methods are called; `energy` and `evaluate_into` are its own.
#[derive(Default)]
pub(crate) struct Calls {
    pub(crate) evaluate: AtomicUsize,
    pub(crate) energy: AtomicUsize,
    pub(crate) evaluate_into: AtomicUsize,
    /// The threads each `evaluate_into_with` was given.
    pub(crate) threads: Mutex<Vec<usize>>,
}

pub(crate) struct Probe {
    pub(crate) inner: Split,
    pub(crate) calls: Arc<Calls>,
}

impl Potential for Probe {
    fn topology(&self) -> &Topology {
        self.inner.topology()
    }

    fn evaluate(&self, structure: StructureView<'_>) -> Result<Evaluation, EvaluationError> {
        self.calls.evaluate.fetch_add(1, Ordering::Relaxed);
        self.inner.evaluate(structure)
    }

    fn energy(&self, structure: StructureView<'_>) -> Result<Energy, EvaluationError> {
        self.calls.energy.fetch_add(1, Ordering::Relaxed);
        self.inner.evaluate(structure).map(Evaluation::into_energy)
    }

    fn capabilities(&self) -> Capabilities {
        Capabilities::new().with_cheap_energy(true)
    }

    fn component_keys(&self) -> &[ComponentKey] {
        self.inner.component_keys()
    }

    fn evaluate_into(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
    ) -> Result<Energy, EvaluationError> {
        self.calls.evaluate_into.fetch_add(1, Ordering::Relaxed);
        let evaluation = self.inner.evaluate(structure)?;
        workspace
            .begin(structure.atom_count())
            .copy_from_slice(evaluation.gradient().into_value());
        workspace.finish(structure, evaluation.into_energy())
    }

    fn evaluate_into_with(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
        run: Run<'_>,
    ) -> Result<Energy, EvaluationError> {
        run.check()?;
        let threads = run.executor().parallelism().get();
        self.calls.threads.lock().unwrap().push(threads);
        self.evaluate_into(structure, workspace)
    }
}

/// An executor that claims `0` threads and works on the calling one.
pub(crate) struct Claimed(pub(crate) usize);

impl Executor for Claimed {
    fn parallelism(&self) -> NonZeroUsize {
        NonZeroUsize::new(self.0).unwrap()
    }

    fn run(&self, count: usize, body: &(dyn Fn(usize) + Sync)) {
        (0..count).for_each(body);
    }
}

pub(crate) fn key(text: &'static str) -> ComponentKey {
    ComponentKey::new(text).unwrap()
}

/// Asserts that `evaluate_into` with `workspace` reproduces `evaluate`
/// exactly.
pub(crate) fn assert_into_matches(
    potential: &dyn Potential,
    structure: StructureView<'_>,
    workspace: &mut Workspace,
) {
    let evaluation = potential.evaluate(structure).unwrap();
    let energy = potential.evaluate_into(structure, workspace).unwrap();
    assert_eq!(&energy, evaluation.energy());
    assert_eq!(workspace.gradient(), evaluation.gradient());
    assert_eq!(
        workspace.max_gradient_norm(),
        evaluation.max_gradient_norm()
    );
}
