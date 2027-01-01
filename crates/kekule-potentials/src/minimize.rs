//! Local geometry optimization over any [`Potential`].
//!
//! [`minimize`] runs limited-memory BFGS (L-BFGS) with a strong-Wolfe line
//! search on all Cartesian coordinates. It reads a borrowed [`StructureView`], so
//! structures, geometries, and trajectory frames are minimized the same way,
//! and returns new [`Positions`] without changing its input. Periodic cells are
//! passed through to the potential unchanged.
//!
//! A [`MinimizationScope`] in the options moves only its atoms. The
//! other atoms keep their input coordinates bit for bit but still enter every
//! potential evaluation, so they shape the energy and the forces on the moving
//! atoms. A scope may add harmonic position restraints,
//! `k/2 |r - r_ref|^2` per restrained atom, to the minimized energy; restraints
//! use absolute Cartesian coordinates without periodic imaging. Convergence and
//! the step bound consider moving atoms only.
//!
//! Each line search caps the largest atom displacement at
//! [`MinimizeOptions::max_step`]. A trial whose coordinates are singular for the
//! potential
//! ([`InvalidGeometry`](crate::EvaluationErrorKind::InvalidGeometry)) is
//! treated as an energy increase and the step is shortened; every other
//! evaluation failure aborts.
//! If a line search cannot reduce the energy, the curvature history is discarded
//! and a steepest-descent step is tried before reporting
//! [`MinimizationStatus::LineSearchFailed`].
//!
//! The options may also hold a [`Cancellation`], which stops the
//! minimization with no result, a [`ProgressCallback`] that counts accepted
//! steps, and a [`MinimizationObserver`] called after every accepted step,
//! which may stop it with the result so far.

use std::collections::VecDeque;
use std::fmt;
use std::ops::ControlFlow;
use std::sync::Arc;

use kekule_core::diagnostics::{
    Cancellation, Cancelled, Progress, ProgressCallback, TopologyMismatch,
};
use kekule_core::math::{Point3, Vector3};
use kekule_core::structure::{Positions, Structure, StructureView};
use kekule_core::topology::{AtomIndex, AtomSelection, Topology};
use kekule_core::units::{Length, MolarEnergy};

use crate::{Energy, Evaluation, EvaluationError, Potential, Workspace};
use kekule_core::error_type;

const ARMIJO: f64 = 1e-4;
const CURVATURE: f64 = 0.9;

/// Controls [`minimize`]: the atoms it moves, the restraints it adds, when
/// it stops, and how a host follows it.
///
/// [`minimize`] checks the options when it runs.
#[derive(Debug, Clone)]
pub struct MinimizeOptions {
    /// The atoms that move and the position restraints, or `None` when
    /// every atom moves without restraints, the default. The scope must share
    /// the layout of the minimized structure.
    pub scope: Option<MinimizationScope>,
    /// Maximum number of accepted coordinate updates; 1000 by default.
    pub max_iterations: usize,
    /// Convergence threshold for the largest per-atom gradient norm, in
    /// kJ/(mol nm); finite and positive, 1 by default.
    pub gradient_tolerance: f64,
    /// Largest displacement of any atom in one line search; finite and
    /// positive, 0.03 nm by default.
    pub max_step: Length,
    /// Number of curvature pairs retained by L-BFGS; nonzero, 10 by default.
    pub memory: usize,
    /// Potential evaluations allowed in one line search; nonzero, 20 by
    /// default.
    pub max_line_search_evaluations: usize,
    /// Polled before every potential evaluation; once requested, the
    /// minimization fails with [`MinimizationErrorKind::Cancelled`] and no
    /// result. `None` by default.
    pub cancellation: Option<Cancellation>,
    /// Follows the accepted steps, of [`Self::max_iterations`], which a
    /// converged minimization ends below. `None` by default.
    pub progress: Option<ProgressCallback>,
    /// Called after every accepted step; it may stop the minimization with
    /// the result so far. `None` by default.
    pub observer: Option<MinimizationObserver>,
}

impl Default for MinimizeOptions {
    fn default() -> Self {
        Self {
            scope: None,
            max_iterations: 1_000,
            gradient_tolerance: 1.0,
            max_step: Length::from_nm(0.03),
            memory: 10,
            max_line_search_evaluations: 20,
            cancellation: None,
            progress: None,
            observer: None,
        }
    }
}

/// A host's callback that sees each accepted step of a minimization, set in
/// [`MinimizeOptions::observer`].
///
/// Returning [`ControlFlow::Break`] stops the minimization with
/// [`MinimizationStatus::Stopped`] and the result at the step just
/// observed. Recording the observed positions, for example into a
/// trajectory, is the caller's choice.
///
/// Clones share one callback. Equality is identity: clones are equal, while
/// two separately constructed observers are not, whatever they do.
///
/// ```
/// use std::ops::ControlFlow;
/// use kekule_potentials::{MinimizationObserver, MinimizeOptions};
///
/// // Stop after five accepted steps.
/// let observer = MinimizationObserver::new(|step| {
///     if step.iteration < 5 {
///         ControlFlow::Continue(())
///     } else {
///         ControlFlow::Break(())
///     }
/// });
/// let options = MinimizeOptions { observer: Some(observer.clone()), ..MinimizeOptions::default() };
/// assert_eq!(options.observer, Some(observer));
/// ```
#[derive(Clone)]
pub struct MinimizationObserver {
    callback: Arc<ObserverFn>,
}

/// The callback of a [`MinimizationObserver`].
type ObserverFn = dyn Fn(&MinimizationStep<'_>) -> ControlFlow<()> + Send + Sync;

impl MinimizationObserver {
    /// An observer that passes each accepted step to `callback`.
    pub fn new(
        callback: impl Fn(&MinimizationStep<'_>) -> ControlFlow<()> + Send + Sync + 'static,
    ) -> Self {
        Self {
            callback: Arc::new(callback),
        }
    }

    /// Passes `step` to the callback and returns its answer.
    pub fn observe(&self, step: &MinimizationStep<'_>) -> ControlFlow<()> {
        (self.callback)(step)
    }
}

impl fmt::Debug for MinimizationObserver {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str("MinimizationObserver")
    }
}

impl PartialEq for MinimizationObserver {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.callback, &other.callback)
    }
}

impl Eq for MinimizationObserver {}

// The minimizer only calls the observer, so a panic inside it cannot leave
// minimizer state broken, and options holding one stay unwind safe as they
// were without one.
impl std::panic::UnwindSafe for MinimizationObserver {}
impl std::panic::RefUnwindSafe for MinimizationObserver {}

/// The atoms a minimization moves and the position restraints it adds, set
/// in [`MinimizeOptions::scope`].
///
/// Atoms outside [`Self::moving`] are fixed: they keep their input
/// coordinates exactly and still contribute to the energy and to the forces on
/// the moving atoms. A scope binds the topology snapshot of its selection and
/// applies to any view sharing that layout. [`minimize`] checks the
/// restraints when it runs.
///
/// ```
/// use kekule::math::Point3;
/// use kekule::smiles;
/// use kekule::topology::{AtomIndex, AtomSelection};
/// use kekule_potentials::{MinimizationScope, PositionRestraint};
///
/// let topology = smiles::read("CCO")?;
/// let oxygen = AtomIndex::new(2);
/// let scope = MinimizationScope {
///     moving: AtomSelection::from_atoms(topology, [oxygen])?,
///     restraints: vec![PositionRestraint {
///         atom: oxygen,
///         reference: Point3::new(0.1, 0.0, 0.0),
///         force_constant: 1_000.0,
///     }],
/// };
/// assert_eq!(scope.moving.len(), 1);
/// assert_eq!(scope.restraints.len(), 1);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone)]
pub struct MinimizationScope {
    /// The atoms that move; every other atom is fixed. An empty selection
    /// fixes every atom, so the minimization converges without a step.
    pub moving: AtomSelection,
    /// The position restraints. Restraints on the same atom add up; a
    /// restraint on a fixed atom adds a constant energy and no force.
    pub restraints: Vec<PositionRestraint>,
}

impl MinimizationScope {
    /// Moves every atom of `topology`, without restraints, as [`minimize`]
    /// does without a scope.
    pub fn all(topology: impl Into<Arc<Topology>>) -> Self {
        Self::moving(AtomSelection::all(topology))
    }

    /// Moves the selected atoms, without restraints, and fixes every other
    /// atom.
    pub fn moving(selection: AtomSelection) -> Self {
        Self {
            moving: selection,
            restraints: Vec::new(),
        }
    }

    /// Checks each restraint against the scope's topology.
    fn check(&self) -> Result<(), MinimizationError> {
        for &PositionRestraint {
            atom,
            reference,
            force_constant,
        } in &self.restraints
        {
            let invalid = |problem| {
                MinimizationError::new(
                    MinimizationErrorKind::InvalidRestraint { atom, problem },
                    format!("The position restraint on {atom} is unusable. {problem}"),
                )
            };
            if atom.index() >= self.moving.topology().atom_count() {
                return Err(invalid(RestraintProblem::UnknownAtom));
            }
            if ![reference.x, reference.y, reference.z]
                .iter()
                .all(|v| v.is_finite())
            {
                return Err(invalid(RestraintProblem::NonFiniteReference));
            }
            if !(force_constant.is_finite() && force_constant >= 0.0) {
                return Err(invalid(RestraintProblem::ForceConstant));
            }
        }
        Ok(())
    }
}

/// A harmonic restraint `k/2 |r - reference|^2` holding one atom near a point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PositionRestraint {
    /// The restrained atom, which must be in the scope's topology.
    pub atom: AtomIndex,
    /// The point the atom is held near, in nm; finite.
    pub reference: Point3,
    /// The force constant `k`, in kJ/(mol nm^2); finite and non-negative.
    pub force_constant: f64,
}

/// Terminal state of a minimization that did not fail.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MinimizationStatus {
    /// The largest per-atom gradient norm over the moving atoms reached the
    /// tolerance.
    Converged,
    /// [`MinimizeOptions::max_iterations`] steps were accepted without
    /// convergence.
    MaxIterations,
    /// No step along a steepest-descent direction reduced the energy.
    LineSearchFailed,
    /// The [`MinimizeOptions::observer`] requested an early stop.
    Stopped,
}

/// State after one accepted step, passed to a [`MinimizationObserver`].
#[derive(Debug, Clone, Copy)]
pub struct MinimizationStep<'a> {
    /// Number of accepted steps so far, starting at one.
    pub iteration: usize,
    /// Potential energy at the accepted coordinates, without restraints.
    pub energy: &'a Energy,
    /// Position-restraint energy at the accepted coordinates; zero without
    /// restraints. The minimized energy is the potential energy plus this.
    pub restraint_energy: MolarEnergy,
    /// Largest per-atom norm, over the moving atoms, of the minimized energy's
    /// gradient at the accepted coordinates, in kJ/(mol nm).
    pub max_gradient: f64,
    /// The accepted coordinates in dense topology atom order.
    pub positions: &'a Positions,
}

/// Minimized coordinates and convergence diagnostics.
#[derive(Debug, Clone, PartialEq)]
pub struct Minimization {
    /// Final coordinates in dense topology atom order.
    pub positions: Positions,
    /// Potential energy at the input coordinates.
    pub initial_energy: Energy,
    /// Potential energy and gradient at the final coordinates, for every atom
    /// and without restraints.
    pub final_evaluation: Evaluation,
    /// Position-restraint energy at the final coordinates; zero without
    /// restraints.
    pub restraint_energy: MolarEnergy,
    /// Largest per-atom norm, over the moving atoms, of the minimized energy's
    /// gradient at the final coordinates, in kJ/(mol nm): the convergence
    /// measure. Without fixed atoms or restraints it equals
    /// [`Evaluation::max_gradient_norm`] of [`Self::final_evaluation`].
    pub max_gradient: f64,
    /// Number of accepted steps.
    pub iterations: usize,
    /// Potential evaluations performed, including rejected line-search trials.
    pub evaluations: usize,
    /// Why the minimization stopped.
    pub status: MinimizationStatus,
}

impl Minimization {
    /// Copies `source` with the minimized coordinates.
    ///
    /// `source` must share the minimized topology snapshot. Its cell, site
    /// values, and geometry properties are retained unchanged; its velocities
    /// and forces, which belong to the source coordinates, are dropped.
    ///
    /// # Errors
    ///
    /// [`MinimizationErrorKind::TopologyMismatch`] if `source` does not share
    /// the minimized topology layout, and [`MinimizationErrorKind::Geometry`] if
    /// the coordinates cannot be stored.
    pub fn to_structure<'v>(
        &self,
        source: impl Into<StructureView<'v>>,
    ) -> Result<Structure, MinimizationError> {
        let source = source.into();
        if !self
            .final_evaluation
            .topology()
            .shares_layout(source.topology())
        {
            return Err(MinimizationError::topology_mismatch(
                TopologyMismatch::Structure,
            ));
        }
        let mut structure = source.to_structure();
        let mut geometry = structure.geometry_mut();
        geometry
            .set_positions(self.positions.values())
            .map_err(MinimizationError::geometry)?;
        geometry.take_velocities();
        geometry.take_forces();
        Ok(structure)
    }
}

/// Minimizes the energy of `structure` under `potential`, plus the position
/// restraints of the options' scope, moving only the scope's atoms.
///
/// Uses the default options; [`minimize_with()`] takes others.
///
/// Fixed atoms keep their input coordinates bit for bit and still contribute
/// to every evaluation. A run that stops without converging is still `Ok`;
/// check [`Minimization::status`]. The steps are taken on the calling
/// thread; a potential may spread each evaluation over threads, which
/// changes no result.
///
/// The options' cancellation is polled before every potential evaluation,
/// their progress counts accepted steps, and their observer sees each
/// accepted step and may stop the minimization; see [`MinimizeOptions`].
///
/// # Errors
///
/// - [`MinimizationErrorKind::InvalidOption`] if the options are unusable: a
///   gradient tolerance or maximum step that is not finite and positive, or a
///   zero memory or line-search evaluation limit.
/// - [`MinimizationErrorKind::TopologyMismatch`] if their scope does not share
///   the layout of `structure`.
/// - [`MinimizationErrorKind::InvalidRestraint`] if a restraint of the scope
///   names an atom outside its topology, has a reference that is not finite,
///   or a force constant that is not finite and non-negative.
/// - [`MinimizationErrorKind::Evaluation`] if the initial evaluation fails, or a
///   trial fails for a reason other than singular geometry.
/// - [`MinimizationErrorKind::NumericalFailure`] if finite evaluations cannot
///   produce a representable descent step.
/// - [`MinimizationErrorKind::Position`] or [`MinimizationErrorKind::Geometry`] if
///   trial coordinates cannot be stored.
/// - [`MinimizationErrorKind::Cancelled`] once the options' cancellation is
///   requested.
pub fn minimize<'v, P: Potential + ?Sized>(
    potential: &P,
    structure: impl Into<StructureView<'v>>,
) -> Result<Minimization, MinimizationError> {
    let structure = structure.into();
    minimize_with(potential, structure, &Default::default())
}

/// [`minimize()`] under `options`.
///
/// # Errors
///
/// As [`minimize()`].
pub fn minimize_with<'v, P: Potential + ?Sized>(
    potential: &P,
    structure: impl Into<StructureView<'v>>,
    options: &MinimizeOptions,
) -> Result<Minimization, MinimizationError> {
    let structure = structure.into();
    let limits = validate(options)?;
    let all;
    let scope = match &options.scope {
        Some(scope) => scope,
        None => {
            all = MinimizationScope::all(structure.shared_topology());
            &all
        }
    };
    if !scope.moving.topology().shares_layout(structure.topology()) {
        return Err(MinimizationError::topology_mismatch(
            TopologyMismatch::Selection,
        ));
    }
    scope.check()?;
    let objective = Objective::new(scope, structure.positions().values());
    let cancellation = options.cancellation.as_ref();
    report(options, 0);
    poll(cancellation)?;
    let mut workspace = Workspace::new();
    let initial = potential.evaluate_into(structure, &mut workspace)?;
    let mut current = objective.point(structure.positions().clone(), initial, &workspace)?;
    let mut search = Search {
        potential,
        objective: &objective,
        trial: structure.to_structure(),
        workspace,
        evaluations: 1,
        cancellation,
    };
    let initial_energy = current.energy.clone();
    let mut history: VecDeque<Pair> = VecDeque::with_capacity(options.memory);
    let mut iterations = 0;

    let status = loop {
        let max_gradient = max_atom_norm(&current.gradient);
        if !max_gradient.is_finite() {
            return Err(MinimizationError::numerical_failure(
                NumericalFailure::MaxGradientNorm,
            ));
        }
        if max_gradient <= limits.gradient_tolerance {
            break MinimizationStatus::Converged;
        }
        if iterations >= options.max_iterations {
            break MinimizationStatus::MaxIterations;
        }

        let mut direction = two_loop(&history, &current.gradient);
        let mut slope = dot(&current.gradient, &direction);
        if !(slope.is_finite() && slope < 0.0) {
            history.clear();
            direction = current.gradient.iter().map(|g| -g).collect();
            slope = dot(&current.gradient, &direction);
            if !(slope.is_finite() && slope < 0.0) {
                return Err(MinimizationError::numerical_failure(
                    NumericalFailure::SteepestDescentSlope,
                ));
            }
        }
        let alpha_max = limits.max_step / max_atom_norm(&direction);
        if !(alpha_max.is_finite() && alpha_max > 0.0) {
            return Err(MinimizationError::numerical_failure(
                NumericalFailure::StepLengthBound,
            ));
        }
        // Without curvature information the direction has no natural scale, so
        // the first trial uses the full displacement bound.
        let alpha = if history.is_empty() {
            alpha_max
        } else {
            alpha_max.min(1.0)
        };
        let Some(next) = search.line_search(
            &current,
            &direction,
            slope,
            alpha,
            alpha_max,
            options.max_line_search_evaluations,
        )?
        else {
            if history.is_empty() {
                break MinimizationStatus::LineSearchFailed;
            }
            history.clear();
            continue;
        };

        let s: Vec<f64> = next.x.iter().zip(&current.x).map(|(a, b)| a - b).collect();
        let y: Vec<f64> = next
            .gradient
            .iter()
            .zip(&current.gradient)
            .map(|(a, b)| a - b)
            .collect();
        let sy = dot(&s, &y);
        // Skip pairs without positive curvature to keep the inverse Hessian
        // approximation positive definite.
        if sy.is_finite() && sy > f64::EPSILON * norm(&s) * norm(&y) {
            if history.len() == options.memory {
                history.pop_front();
            }
            history.push_back(Pair {
                rho: 1.0 / sy,
                s,
                y,
            });
        }
        current = next;
        iterations += 1;
        report(options, iterations);
        let step = MinimizationStep {
            iteration: iterations,
            energy: &current.energy,
            restraint_energy: MolarEnergy::from_kj_per_mol(current.restraint_energy),
            max_gradient: max_atom_norm(&current.gradient),
            positions: &current.positions,
        };
        if let Some(observer) = &options.observer {
            if observer.observe(&step).is_break() {
                break MinimizationStatus::Stopped;
            }
        }
    };

    let evaluation = Evaluation::new(structure, current.energy, current.full_gradient)?;
    Ok(Minimization {
        max_gradient: max_atom_norm(&current.gradient),
        restraint_energy: MolarEnergy::from_kj_per_mol(current.restraint_energy),
        positions: current.positions,
        initial_energy,
        final_evaluation: evaluation,
        iterations,
        evaluations: search.evaluations,
        status,
    })
}

/// Reports `iterations` accepted steps of the options' maximum to their
/// progress callback, if any.
fn report(options: &MinimizeOptions, iterations: usize) {
    if let Some(progress) = &options.progress {
        progress.report(Progress::new(
            steps(iterations),
            steps(options.max_iterations),
        ));
    }
}

/// Fails once `cancellation`, if any, has been requested.
fn poll(cancellation: Option<&Cancellation>) -> Result<(), Cancelled> {
    cancellation.map_or(Ok(()), Cancellation::check)
}

/// A step count as progress units.
fn steps(count: usize) -> u64 {
    u64::try_from(count).unwrap_or(u64::MAX)
}

struct Limits {
    gradient_tolerance: f64,
    max_step: f64,
}

fn validate(options: &MinimizeOptions) -> Result<Limits, MinimizationError> {
    let gradient_tolerance = options.gradient_tolerance;
    let max_step = options.max_step.as_nm();
    if !(gradient_tolerance.is_finite() && gradient_tolerance > 0.0) {
        return Err(MinimizationError::invalid_option(
            MinimizeOption::GradientTolerance,
        ));
    }
    if !(max_step.is_finite() && max_step > 0.0) {
        return Err(MinimizationError::invalid_option(MinimizeOption::MaxStep));
    }
    if options.memory == 0 {
        return Err(MinimizationError::invalid_option(MinimizeOption::Memory));
    }
    if options.max_line_search_evaluations == 0 {
        return Err(MinimizationError::invalid_option(
            MinimizeOption::MaxLineSearchEvaluations,
        ));
    }
    Ok(Limits {
        gradient_tolerance,
        max_step,
    })
}

/// The minimized function: the potential plus position restraints, over the
/// flattened coordinates in nm of the moving atoms only.
struct Objective {
    /// Input coordinates; fixed atoms are always copied from here.
    base: Vec<Point3>,
    /// Dense indices of the moving atoms, ascending.
    moving: Vec<usize>,
    restraints: Vec<ActiveRestraint>,
}

struct ActiveRestraint {
    index: usize,
    /// Position of the atom in `Objective::moving`, or `None` when it is fixed.
    slot: Option<usize>,
    reference: Point3,
    force_constant: f64,
}

impl Objective {
    fn new(scope: &MinimizationScope, base: &[Point3]) -> Self {
        let moving: Vec<usize> = scope.moving.indices().iter().map(|i| i.index()).collect();
        let restraints = scope
            .restraints
            .iter()
            .map(|restraint| ActiveRestraint {
                index: restraint.atom.index(),
                slot: moving.binary_search(&restraint.atom.index()).ok(),
                reference: restraint.reference,
                force_constant: restraint.force_constant,
            })
            .collect();
        Self {
            base: base.to_vec(),
            moving,
            restraints,
        }
    }

    /// Full coordinates with the moving atoms at `x`.
    fn positions(&self, x: &[f64]) -> Vec<Point3> {
        let mut points = self.base.clone();
        for (&index, &[x, y, z]) in self.moving.iter().zip(x.as_chunks::<3>().0) {
            points[index] = Point3::new(x, y, z);
        }
        points
    }

    /// Builds a point from a potential evaluation at `positions`, whose
    /// gradient `workspace` holds.
    fn point(
        &self,
        positions: Positions,
        energy: Energy,
        workspace: &Workspace,
    ) -> Result<Point, EvaluationError> {
        let points = positions.values();
        let full = workspace.gradient();
        let mut x = Vec::with_capacity(3 * self.moving.len());
        let mut gradient = Vec::with_capacity(3 * self.moving.len());
        for &index in &self.moving {
            let (p, g) = (points[index], full[index]);
            x.extend([p.x, p.y, p.z]);
            gradient.extend([g.x, g.y, g.z]);
        }
        let mut restraint_energy = 0.0;
        for restraint in &self.restraints {
            let d = points[restraint.index] - restraint.reference;
            restraint_energy += 0.5 * restraint.force_constant * d.norm_squared();
            if let Some(slot) = restraint.slot {
                let g = d * restraint.force_constant;
                gradient[3 * slot] += g.x;
                gradient[3 * slot + 1] += g.y;
                gradient[3 * slot + 2] += g.z;
            }
        }
        let objective = energy.total().as_kj_per_mol() + restraint_energy;
        if !objective.is_finite() {
            return Err(EvaluationError::non_finite_energy());
        }
        Ok(Point {
            x,
            gradient,
            objective,
            restraint_energy,
            positions,
            energy,
            full_gradient: full.to_vec(),
        })
    }
}

/// One accepted or trial configuration. `x` and `gradient` hold the
/// flattened coordinates (nm) and minimized-energy gradient of the moving
/// atoms; `positions`, the potential's `energy`, and its `full_gradient` cover
/// every atom.
struct Point {
    x: Vec<f64>,
    gradient: Vec<f64>,
    /// The minimized energy: the potential's plus the restraints'.
    objective: f64,
    restraint_energy: f64,
    positions: Positions,
    energy: Energy,
    full_gradient: Vec<Vector3>,
}

impl Point {
    fn energy(&self) -> f64 {
        self.objective
    }
}

struct Pair {
    s: Vec<f64>,
    y: Vec<f64>,
    rho: f64,
}

/// The L-BFGS two-loop recursion: returns `-H g`.
fn two_loop(history: &VecDeque<Pair>, gradient: &[f64]) -> Vec<f64> {
    let mut q = gradient.to_vec();
    let mut alphas = Vec::with_capacity(history.len());
    for pair in history.iter().rev() {
        let alpha = pair.rho * dot(&pair.s, &q);
        axpy(&mut q, -alpha, &pair.y);
        alphas.push(alpha);
    }
    if let Some(last) = history.back() {
        let gamma = 1.0 / (last.rho * dot(&last.y, &last.y));
        q.iter_mut().for_each(|v| *v *= gamma);
    }
    for (pair, alpha) in history.iter().zip(alphas.into_iter().rev()) {
        let beta = pair.rho * dot(&pair.y, &q);
        axpy(&mut q, alpha - beta, &pair.s);
    }
    q.iter_mut().for_each(|v| *v = -*v);
    q
}

struct Search<'a, P: ?Sized> {
    potential: &'a P,
    objective: &'a Objective,
    /// Scratch structure carrying the topology, cell, and annotations of the input.
    trial: Structure,
    /// Buffers every trial evaluation reuses.
    workspace: Workspace,
    evaluations: usize,
    /// Polled before every trial evaluation.
    cancellation: Option<&'a Cancellation>,
}

/// A line-search sample: `phi = E(x + alpha d)` and `dphi = g . d`.
struct Sample {
    alpha: f64,
    phi: f64,
    dphi: f64,
    point: Option<Point>,
}

impl<P: Potential + ?Sized> Search<'_, P> {
    /// Evaluates `x + alpha d`. Singular coordinates yield an infinite energy;
    /// coordinates that round back to `x` yield `None`.
    fn sample(
        &mut self,
        from: &Point,
        direction: &[f64],
        alpha: f64,
    ) -> Result<Option<Sample>, MinimizationError> {
        let x: Vec<f64> = from
            .x
            .iter()
            .zip(direction)
            .map(|(x, d)| x + alpha * d)
            .collect();
        if x == from.x {
            return Ok(None);
        }
        let positions = Positions::from_nm(self.objective.positions(&x))
            .map_err(MinimizationError::position)?;
        self.trial
            .geometry_mut()
            .set_positions(positions.values())
            .map_err(MinimizationError::geometry)?;
        let view = self.trial.as_structure_view();
        poll(self.cancellation)?;
        self.evaluations += 1;
        match self
            .potential
            .evaluate_into(view, &mut self.workspace)
            .and_then(|energy| self.objective.point(positions, energy, &self.workspace))
        {
            Ok(point) => Ok(Some(Sample {
                alpha,
                phi: point.energy(),
                dphi: dot(&point.gradient, direction),
                point: Some(point),
            })),
            Err(error) if error.is_invalid_geometry() => Ok(Some(Sample {
                alpha,
                phi: f64::INFINITY,
                dphi: f64::NAN,
                point: None,
            })),
            Err(error) => Err(error.into()),
        }
    }

    /// Strong-Wolfe line search (Nocedal and Wright, algorithms 3.5 and 3.6).
    ///
    /// Returns the accepted point, or the best sufficient-decrease point found
    /// when the evaluation budget runs out, or `None` without any decrease.
    fn line_search(
        &mut self,
        from: &Point,
        direction: &[f64],
        slope: f64,
        mut alpha: f64,
        alpha_max: f64,
        budget: usize,
    ) -> Result<Option<Point>, MinimizationError> {
        let phi0 = from.energy();
        let armijo = |s: &Sample| s.phi.is_finite() && s.phi <= phi0 + ARMIJO * s.alpha * slope;
        let curvature = |s: &Sample| s.dphi.abs() <= -CURVATURE * slope;
        let start = Sample {
            alpha: 0.0,
            phi: phi0,
            dphi: slope,
            point: None,
        };
        let mut used = 0;
        let mut previous = start;
        let (mut lo, mut hi) = loop {
            if used == budget {
                return Ok(previous.point);
            }
            used += 1;
            let Some(sample) = self.sample(from, direction, alpha)? else {
                return Ok(previous.point);
            };
            if !armijo(&sample) || (previous.alpha > 0.0 && sample.phi >= previous.phi) {
                break (previous, sample);
            }
            if curvature(&sample) {
                return Ok(sample.point);
            }
            if sample.dphi >= 0.0 {
                break (sample, previous);
            }
            if alpha >= alpha_max {
                // The displacement bound is reached with sufficient decrease.
                return Ok(sample.point);
            }
            alpha = (2.0 * alpha).min(alpha_max);
            previous = sample;
        };
        // `lo` always satisfies sufficient decrease and has the lowest energy.
        while used < budget {
            used += 1;
            let trial = interpolate(&lo, &hi);
            let Some(sample) = self.sample(from, direction, trial)? else {
                break;
            };
            if !armijo(&sample) || sample.phi >= lo.phi {
                hi = sample;
            } else {
                if curvature(&sample) {
                    return Ok(sample.point);
                }
                if sample.dphi * (hi.alpha - lo.alpha) >= 0.0 {
                    hi = lo;
                }
                lo = sample;
            }
        }
        Ok(lo.point)
    }
}

/// Safeguarded cubic interpolation of the minimum between two samples, with
/// bisection when the cubic is undefined or leaves the inner interval.
fn interpolate(lo: &Sample, hi: &Sample) -> f64 {
    let (a, b) = (lo.alpha, hi.alpha);
    let midpoint = 0.5 * (a + b);
    let (left, right) = (a.min(b), a.max(b));
    let margin = 0.1 * (right - left);
    if !(hi.phi.is_finite() && hi.dphi.is_finite()) {
        return midpoint;
    }
    let d1 = lo.dphi + hi.dphi - 3.0 * (lo.phi - hi.phi) / (a - b);
    let radicand = d1 * d1 - lo.dphi * hi.dphi;
    if radicand < 0.0 {
        return midpoint;
    }
    let d2 = (b - a).signum() * radicand.sqrt();
    let candidate = b - (b - a) * (hi.dphi + d2 - d1) / (hi.dphi - lo.dphi + 2.0 * d2);
    if candidate.is_finite() && candidate >= left + margin && candidate <= right - margin {
        candidate
    } else {
        midpoint
    }
}

fn max_atom_norm(x: &[f64]) -> f64 {
    x.as_chunks::<3>()
        .0
        .iter()
        .map(|&[x, y, z]| Vector3::new(x, y, z).norm())
        .fold(0.0, f64::max)
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

fn axpy(y: &mut [f64], a: f64, x: &[f64]) {
    for (y, x) in y.iter_mut().zip(x) {
        *y += a * x;
    }
}

/// A [`MinimizeOptions`] field with an unusable value.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum MinimizeOption {
    /// [`MinimizeOptions::gradient_tolerance`] is not finite and positive.
    GradientTolerance,
    /// [`MinimizeOptions::max_step`] is not finite and positive.
    MaxStep,
    /// [`MinimizeOptions::memory`] is zero.
    Memory,
    /// [`MinimizeOptions::max_line_search_evaluations`] is zero.
    MaxLineSearchEvaluations,
}

impl fmt::Display for MinimizeOption {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::GradientTolerance => "The gradient tolerance is not finite and positive.",
            Self::MaxStep => "The maximum step is not finite and positive.",
            Self::Memory => "The L-BFGS memory is zero.",
            Self::MaxLineSearchEvaluations => "The line-search evaluation limit is zero.",
        })
    }
}

/// Why [`minimize`] rejected a [`PositionRestraint`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum RestraintProblem {
    /// The atom is not in the scope's topology.
    UnknownAtom,
    /// The reference position is not finite.
    NonFiniteReference,
    /// The force constant is not finite and non-negative.
    ForceConstant,
}

impl fmt::Display for RestraintProblem {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::UnknownAtom => "The atom is not in the topology.",
            Self::NonFiniteReference => "The reference position is not finite.",
            Self::ForceConstant => "The force constant is negative or not finite.",
        })
    }
}

/// The quantity that stopped being representable during a minimization.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum NumericalFailure {
    /// The maximum per-atom gradient norm is not finite.
    MaxGradientNorm,
    /// Even the steepest-descent slope is not finite and negative.
    SteepestDescentSlope,
    /// The step-length bound is not finite and positive.
    StepLengthBound,
}

impl fmt::Display for NumericalFailure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::MaxGradientNorm => "The largest atom gradient is not finite.",
            Self::SteepestDescentSlope => "The steepest-descent slope is not finite and negative.",
            Self::StepLengthBound => "The step length bound is not finite and positive.",
        })
    }
}

error_type!(
    /// A minimization that could not run or could not continue.
    /// [`kind`](MinimizationError::kind) classifies what a caller can act on,
    /// the `Display` text is the message, and `source()` is the typed cause.
    MinimizationError,
    MinimizationErrorKind
);

/// What stopped a minimization.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum MinimizationErrorKind {
    /// An option has an unusable value.
    InvalidOption(MinimizeOption),
    /// A position restraint is unusable.
    InvalidRestraint {
        /// The restrained atom.
        atom: AtomIndex,
        /// What is wrong with the restraint.
        problem: RestraintProblem,
    },
    /// Finite evaluations cannot produce a representable descent step.
    NumericalFailure(NumericalFailure),
    /// The initial evaluation failed, or a trial failed for a reason other
    /// than singular geometry; the source is the [`EvaluationError`].
    Evaluation,
    /// The moving atoms of a [`MinimizationScope`]
    /// ([`TopologyMismatch::Selection`]) do not share the minimized
    /// structure's topology layout, or the view given to
    /// [`Minimization::to_structure`] ([`TopologyMismatch::Structure`]) does
    /// not share the minimized one.
    TopologyMismatch(TopologyMismatch),
    /// The minimized structure could not be built; see the source.
    Geometry,
    /// The positions could not be updated; see the source.
    Position,
    /// The [`MinimizeOptions::cancellation`] stopped the minimization; the
    /// source is the [`Cancelled`] value.
    Cancelled,
}

impl Eq for MinimizationError {}

impl MinimizationError {
    fn invalid_option(option: MinimizeOption) -> Self {
        Self::new(
            MinimizationErrorKind::InvalidOption(option),
            option.to_string(),
        )
    }

    fn numerical_failure(failure: NumericalFailure) -> Self {
        Self::new(
            MinimizationErrorKind::NumericalFailure(failure),
            format!("Cannot continue the minimization. {failure}"),
        )
    }

    fn topology_mismatch(mismatch: TopologyMismatch) -> Self {
        Self::new(
            MinimizationErrorKind::TopologyMismatch(mismatch),
            mismatch.to_string(),
        )
    }

    /// The minimized structure could not be built because of `source`.
    fn geometry(source: impl std::error::Error + Send + Sync + 'static) -> Self {
        Self::new(
            MinimizationErrorKind::Geometry,
            "Cannot build the minimized structure.",
        )
        .with_source(source)
    }

    /// The positions could not be updated because of `source`.
    fn position(source: impl std::error::Error + Send + Sync + 'static) -> Self {
        Self::new(
            MinimizationErrorKind::Position,
            "Cannot update the positions.",
        )
        .with_source(source)
    }
}

/// A failed evaluation is the source of an
/// [`Evaluation`](MinimizationErrorKind::Evaluation) error.
impl From<EvaluationError> for MinimizationError {
    fn from(error: EvaluationError) -> Self {
        Self::new(
            MinimizationErrorKind::Evaluation,
            "Cannot evaluate the potential.",
        )
        .with_source(error)
    }
}

impl From<Cancelled> for MinimizationError {
    fn from(cancelled: Cancelled) -> Self {
        Self::new(
            MinimizationErrorKind::Cancelled,
            "The minimization stopped.",
        )
        .with_source(cancelled)
    }
}
