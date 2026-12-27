//! Small potentials that exercise the contract.

use std::num::NonZeroUsize;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

use kekule::math::{Point3, Vector3};
use kekule::parallel::{Executor, Run};
use kekule::structure::{Positions, Structure, StructureView};
use kekule::topology::Topology;
use kekule::units::{Quantity, CANONICAL_ENERGY_UNIT, NANOMETER};
use kekule_potentials::{
    ComponentKey, Energy, EnergyComponent, EvaluationError, Potential, Workspace,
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

fn joules(value: f64) -> Quantity<f64> {
    Quantity::new(value, CANONICAL_ENERGY_UNIT)
}

/// `k sum_i |x_i - c|^2`, undecomposed; only `compute` is implemented.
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

    fn compute(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
        _: Run<'_>,
    ) -> Result<Energy, EvaluationError> {
        let (energy, gradient) = self.terms(structure);
        workspace
            .begin(structure.atom_count())
            .copy_from_slice(&gradient);
        Energy::new(joules(energy))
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

    fn compute(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
        _: Run<'_>,
    ) -> Result<Energy, EvaluationError> {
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
        Energy::new(joules(memo.energy))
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

    fn compute(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
        _: Run<'_>,
    ) -> Result<Energy, EvaluationError> {
        let (mut a, mut b) = (0.0, 0.0);
        let points = structure.positions().values().into_value();
        let gradient = workspace.begin(points.len());
        for (p, g) in points.iter().zip(gradient) {
            a += p.x * p.x;
            b += 3.0 * (p.y * p.y + p.z * p.z);
            *g = Vector3::new(2.0 * p.x, 6.0 * p.y, 6.0 * p.z);
        }
        let keys = self.reported.as_ref().unwrap_or(&self.keys);
        Energy::from_components(
            keys.iter()
                .zip([a, b])
                .map(|(key, energy)| EnergyComponent::new(key.clone(), joules(energy))),
        )
    }

    fn component_keys(&self) -> &[ComponentKey] {
        &self.keys
    }
}

/// A constant energy whose `compute` panics: only `compute_energy` may be
/// called.
pub(crate) struct EnergyOnly {
    pub(crate) topology: Arc<Topology>,
    pub(crate) energy: f64,
}

impl Potential for EnergyOnly {
    fn topology(&self) -> &Topology {
        &self.topology
    }

    fn compute(
        &self,
        _: StructureView<'_>,
        _: &mut Workspace,
        _: Run<'_>,
    ) -> Result<Energy, EvaluationError> {
        panic!("compute was called on an energy-only potential")
    }

    fn compute_energy(&self, _: StructureView<'_>) -> Result<Energy, EvaluationError> {
        Energy::new(joules(self.energy))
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

    fn compute(
        &self,
        _: StructureView<'_>,
        _: &mut Workspace,
        _: Run<'_>,
    ) -> Result<Energy, EvaluationError> {
        Err(self.error.clone())
    }
}

/// Counts which methods are called.
#[derive(Default)]
pub(crate) struct Calls {
    pub(crate) compute: AtomicUsize,
    pub(crate) compute_energy: AtomicUsize,
    /// The threads each `compute` was given.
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

    fn component_keys(&self) -> &[ComponentKey] {
        self.inner.component_keys()
    }

    fn compute(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
        run: Run<'_>,
    ) -> Result<Energy, EvaluationError> {
        self.calls.compute.fetch_add(1, Ordering::Relaxed);
        let threads = run.executor().parallelism().get();
        self.calls.threads.lock().unwrap().push(threads);
        self.inner.compute(structure, workspace, run)
    }

    fn compute_energy(&self, structure: StructureView<'_>) -> Result<Energy, EvaluationError> {
        self.calls.compute_energy.fetch_add(1, Ordering::Relaxed);
        self.inner.compute_energy(structure)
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
