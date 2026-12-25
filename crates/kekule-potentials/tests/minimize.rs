//! L-BFGS minimization: convergence, observers, limits, line-search failures,
//! options, fixed atoms and position restraints.

use std::num::NonZeroUsize;
use std::ops::ControlFlow;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

use kekule::diagnostics::{Cancellation, TopologyMismatch};
use kekule::math::{Point3, Vector3};
use kekule::parallel::{Progress, Run, ScopedThreads};
use kekule::structure::{Positions, Structure, StructureView};
use kekule::topology::{AtomSelection, Topology};
use kekule::units::{
    Quantity, ANGSTROM, CANONICAL_ENERGY_UNIT, CANONICAL_GRADIENT_UNIT,
    KILOJOULE_PER_MOLE_PER_NANOMETER, KILOJOULE_PER_MOLE_PER_SQUARE_NANOMETER, NANOMETER,
};
use kekule_potentials::{
    minimize, minimize_scoped, minimize_scoped_with, minimize_with, Energy, Evaluation,
    EvaluationError, MinimizationError, MinimizationScope, MinimizationStatus, MinimizeOption,
    MinimizeOptions, Potential, RestraintProblem, SingularGeometry, TermKey, Workspace,
};

/// `sum_i sum_axis k_axis * scale * (x - center_i)^2`, optionally singular
/// beyond a wall at `x > wall` and optionally with a constant energy.
struct Bowl {
    topology: Arc<Topology>,
    centers: Vec<Point3>,
    stiffness: [f64; 3],
    scale: f64,
    wall: f64,
    flat_energy: bool,
}

impl Bowl {
    fn new(structure: &Structure, centers: Vec<Point3>) -> Self {
        Self {
            topology: structure.shared_topology(),
            centers,
            stiffness: [1.0, 100.0, 10_000.0],
            scale: 1.0,
            wall: f64::INFINITY,
            flat_energy: false,
        }
    }
}

impl Potential for Bowl {
    fn topology(&self) -> &Topology {
        &self.topology
    }

    fn evaluate(&self, structure: StructureView<'_>) -> Result<Evaluation, EvaluationError> {
        if !self.topology.shares_layout(structure.topology()) {
            return Err(EvaluationError::TopologyMismatch(
                TopologyMismatch::Structure,
            ));
        }
        let x = structure.positions().values().into_value();
        let mut energy = 0.0;
        let mut gradient = Vec::with_capacity(x.len());
        for (index, (p, c)) in x.iter().zip(&self.centers).enumerate() {
            if p.x > self.wall {
                return Err(EvaluationError::InvalidGeometry {
                    term: TermKey::new("test.wall").unwrap(),
                    atoms: vec![structure.topology().atom_ids()[index]],
                    kind: SingularGeometry::CoincidentAtoms,
                });
            }
            let d = [p.x - c.x, p.y - c.y, p.z - c.z];
            let k = self.stiffness.map(|k| k * self.scale);
            energy += (0..3).map(|i| k[i] * d[i] * d[i]).sum::<f64>();
            gradient.push(Vector3::new(
                2.0 * k[0] * d[0],
                2.0 * k[1] * d[1],
                2.0 * k[2] * d[2],
            ));
        }
        if self.flat_energy {
            energy = 1.0;
        }
        Evaluation::new(
            structure,
            Energy::new(Quantity::new(energy, CANONICAL_ENERGY_UNIT))?,
            Quantity::new(gradient, CANONICAL_GRADIENT_UNIT),
        )
    }
}

fn structure(points: &[Point3]) -> Structure {
    Structure::new(
        kekule::smiles::to_topology("CCO").unwrap(),
        Positions::new(Quantity::new(points, NANOMETER)).unwrap(),
    )
    .unwrap()
}

fn start() -> Structure {
    structure(&[
        Point3::new(0.3, -0.2, 0.1),
        Point3::new(-0.1, 0.4, 0.05),
        Point3::new(0.2, 0.2, -0.3),
    ])
}

fn centers() -> Vec<Point3> {
    vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.1, 0.2, 0.0),
        Point3::new(0.4, -0.1, 0.2),
    ]
}

fn tight(tolerance: f64) -> MinimizeOptions {
    MinimizeOptions::default()
        .with_gradient_tolerance(Quantity::new(tolerance, KILOJOULE_PER_MOLE_PER_NANOMETER))
        .unwrap()
}

#[test]
fn lbfgs_converges_on_an_ill_conditioned_bowl() {
    let structure = start();
    let bowl = Bowl::new(&structure, centers());
    let result = minimize(&bowl, structure.as_structure_view(), &tight(1e-6)).unwrap();
    assert_eq!(result.status(), MinimizationStatus::Converged);
    // Steepest descent needs on the order of the condition number (1e4) steps.
    assert!(
        result.iterations() < 100,
        "{} iterations",
        result.iterations()
    );
    for (p, c) in result
        .positions()
        .values()
        .into_value()
        .iter()
        .zip(centers())
    {
        assert!((p.x - c.x).abs() < 1e-6 && (p.y - c.y).abs() < 1e-7 && (p.z - c.z).abs() < 1e-9);
    }
    assert!(result.final_evaluation().max_gradient_norm().into_value() <= 1e-6);
    assert!(result.evaluations() > result.iterations());
}

#[test]
fn every_accepted_step_is_observed_and_observers_can_stop() {
    let structure = start();
    let bowl = Bowl::new(&structure, centers());
    let mut energies = Vec::new();
    let result = minimize_with(
        &bowl,
        structure.as_structure_view(),
        &tight(1e-6),
        |step| {
            energies.push(step.energy().total().into_value());
            assert_eq!(step.iteration(), energies.len());
            assert_eq!(step.positions().len(), 3);
            if step.iteration() == 3 {
                ControlFlow::Break(())
            } else {
                ControlFlow::Continue(())
            }
        },
        Run::default(),
    )
    .unwrap();
    assert_eq!(result.status(), MinimizationStatus::Stopped);
    assert_eq!(result.iterations(), 3);
    assert!(energies.windows(2).all(|w| w[1] < w[0]));
    assert_eq!(
        result.final_evaluation().energy().total().into_value(),
        energies[2]
    );
}

/// Counts the calls of each evaluation method of a [`Bowl`].
struct Counted {
    bowl: Bowl,
    evaluate: AtomicUsize,
    evaluate_into: AtomicUsize,
}

impl Potential for Counted {
    fn topology(&self) -> &Topology {
        self.bowl.topology()
    }

    fn evaluate(&self, structure: StructureView<'_>) -> Result<Evaluation, EvaluationError> {
        self.evaluate.fetch_add(1, Ordering::Relaxed);
        self.bowl.evaluate(structure)
    }

    fn evaluate_into(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
    ) -> Result<Energy, EvaluationError> {
        self.evaluate_into.fetch_add(1, Ordering::Relaxed);
        let evaluation = self.bowl.evaluate(structure)?;
        workspace
            .begin(structure.atom_count())
            .copy_from_slice(evaluation.gradient().into_value());
        workspace.finish(structure, evaluation.into_energy())
    }
}

#[test]
fn every_evaluation_goes_through_one_workspace() {
    let structure = start();
    let counted = Counted {
        bowl: Bowl::new(&structure, centers()),
        evaluate: AtomicUsize::new(0),
        evaluate_into: AtomicUsize::new(0),
    };
    let result = minimize(&counted, structure.as_structure_view(), &tight(1e-6)).unwrap();
    assert_eq!(counted.evaluate.load(Ordering::Relaxed), 0);
    assert_eq!(
        counted.evaluate_into.load(Ordering::Relaxed),
        result.evaluations()
    );
    // The same path as the bowl's own `evaluate`, so the same result.
    let direct = minimize(
        &Bowl::new(&structure, centers()),
        structure.as_structure_view(),
        &tight(1e-6),
    )
    .unwrap();
    assert_eq!(result, direct);
    let evaluation = Bowl::new(&structure, centers())
        .evaluate(
            result
                .to_structure(structure.as_structure_view())
                .unwrap()
                .as_structure_view(),
        )
        .unwrap();
    assert_eq!(result.final_evaluation(), &evaluation);
}

#[test]
fn iteration_limit_is_reported() {
    let structure = start();
    let bowl = Bowl::new(&structure, centers());
    let options = tight(1e-9).with_max_iterations(2);
    let result = minimize(&bowl, structure.as_structure_view(), &options).unwrap();
    assert_eq!(result.status(), MinimizationStatus::MaxIterations);
    assert_eq!(result.iterations(), 2);
    let converged = minimize(
        &bowl,
        structure.as_structure_view(),
        &tight(1e9).with_max_iterations(0),
    )
    .unwrap();
    assert_eq!(converged.status(), MinimizationStatus::Converged);
    assert_eq!(converged.positions(), structure.positions());
}

#[test]
fn singular_trials_are_backtracked_but_other_failures_abort() {
    let structure = start();
    let mut bowl = Bowl::new(&structure, centers());
    // The minimum at x = 0.4 lies just inside a wall the long trial steps cross.
    bowl.wall = 0.401;
    let options = tight(1e-6)
        .with_max_step(Quantity::new(1.0, NANOMETER))
        .unwrap();
    let result = minimize(&bowl, structure.as_structure_view(), &options).unwrap();
    assert_eq!(result.status(), MinimizationStatus::Converged);

    bowl.wall = 0.2;
    let error = minimize(&bowl, structure.as_structure_view(), &options).unwrap_err();
    assert!(matches!(
        error,
        MinimizationError::Evaluation(error)
            if matches!(*error, EvaluationError::InvalidGeometry { .. })
    ));

    let unrelated = start();
    let error = minimize(
        &Bowl::new(&unrelated, centers()),
        structure.as_structure_view(),
        &options,
    )
    .unwrap_err();
    assert_eq!(
        error,
        MinimizationError::Evaluation(Box::new(EvaluationError::TopologyMismatch(
            TopologyMismatch::Structure
        )))
    );
}

#[test]
fn gradients_inconsistent_with_the_energy_stop_the_line_search() {
    let structure = start();
    let mut bowl = Bowl::new(&structure, centers());
    bowl.flat_energy = true;
    let result = minimize(
        &bowl,
        structure.as_structure_view(),
        &MinimizeOptions::default(),
    )
    .unwrap();
    assert_eq!(result.status(), MinimizationStatus::LineSearchFailed);
    assert_eq!(result.iterations(), 0);
    assert_eq!(result.positions(), structure.positions());
}

#[test]
fn displacements_that_round_away_stop_the_line_search() {
    let far = Point3::new(1e15, 1e15, 1e15);
    let structure = structure(&[far; 3]);
    let mut bowl = Bowl::new(&structure, vec![Point3::new(1e15 + 1.0, 1e15, 1e15); 3]);
    bowl.stiffness = [1.0; 3];
    let options = MinimizeOptions::default()
        .with_max_step(Quantity::new(1e-6, NANOMETER))
        .unwrap();
    let result = minimize(&bowl, structure.as_structure_view(), &options).unwrap();
    assert_eq!(result.status(), MinimizationStatus::LineSearchFailed);
    assert_eq!(result.positions(), structure.positions());
}

#[test]
fn progress_is_independent_of_the_gradient_scale() {
    let structure = start();
    let ratio = |scale: f64| {
        let mut bowl = Bowl::new(&structure, centers());
        bowl.scale = scale;
        let options = tight(1e-300).with_max_iterations(3);
        let result = minimize(&bowl, structure.as_structure_view(), &options).unwrap();
        assert_eq!(result.iterations(), 3, "scale {scale}");
        let initial = result.initial_energy().total().into_value();
        result.final_evaluation().energy().total().into_value() / initial
    };
    let reference = ratio(1.0);
    assert!(reference < 1.0);
    for scale in [1e-100, 1e100] {
        let observed = ratio(scale);
        assert!(
            (observed - reference).abs() < 1e-9,
            "scale {scale}: {observed} vs {reference}"
        );
    }
}

#[test]
fn invalid_options_are_rejected_when_set() {
    let tolerance = |value: f64| {
        MinimizeOptions::default()
            .with_gradient_tolerance(Quantity::new(value, KILOJOULE_PER_MOLE_PER_NANOMETER))
            .unwrap_err()
    };
    for (error, option) in [
        (tolerance(0.0), MinimizeOption::GradientTolerance),
        (tolerance(f64::NAN), MinimizeOption::GradientTolerance),
        (
            MinimizeOptions::default()
                .with_max_step(Quantity::new(0.0, NANOMETER))
                .unwrap_err(),
            MinimizeOption::MaxStep,
        ),
        (
            MinimizeOptions::default().with_memory(0).unwrap_err(),
            MinimizeOption::Memory,
        ),
        (
            MinimizeOptions::default()
                .with_max_line_search_evaluations(0)
                .unwrap_err(),
            MinimizeOption::MaxLineSearchEvaluations,
        ),
    ] {
        assert_eq!(error, MinimizationError::InvalidOptions(option));
    }
    assert!(matches!(
        MinimizeOptions::default().with_max_step(Quantity::new(1.0, CANONICAL_ENERGY_UNIT)),
        Err(MinimizationError::Unit(_))
    ));
}

/// `sum_i |x_{i+1} - x_i - offset|^2`: neighbours pull on each other, so a
/// moving atom between fixed ones settles at their midpoint.
struct Chain {
    topology: Arc<Topology>,
    offset: Vector3,
}

impl Potential for Chain {
    fn topology(&self) -> &Topology {
        &self.topology
    }

    fn evaluate(&self, structure: StructureView<'_>) -> Result<Evaluation, EvaluationError> {
        if !self.topology.shares_layout(structure.topology()) {
            return Err(EvaluationError::TopologyMismatch(
                TopologyMismatch::Structure,
            ));
        }
        let x = structure.positions().values().into_value();
        let mut energy = 0.0;
        let mut gradient = vec![Vector3::zero(); x.len()];
        for i in 1..x.len() {
            let d = x[i] - x[i - 1] - self.offset;
            energy += d.norm_squared();
            gradient[i] += 2.0 * d;
            gradient[i - 1] -= 2.0 * d;
        }
        Evaluation::new(
            structure,
            Energy::new(Quantity::new(energy, CANONICAL_ENERGY_UNIT))?,
            Quantity::new(gradient, CANONICAL_GRADIENT_UNIT),
        )
    }
}

fn moving(structure: &Structure, indices: &[usize]) -> MinimizationScope {
    let atoms = indices.iter().map(|&i| structure.topology().atom_ids()[i]);
    MinimizationScope::moving(
        AtomSelection::from_atoms(structure.shared_topology(), atoms).unwrap(),
    )
}

#[test]
fn fixed_atoms_keep_their_bits_and_pull_on_the_moving_atoms() {
    // Signed zeros and subnormals expose any arithmetic on fixed coordinates.
    let structure = structure(&[
        Point3::new(-0.0, 5e-324, 0.1),
        Point3::new(0.7, -0.4, 0.3),
        Point3::new(0.2, -0.0, -0.3),
    ]);
    let chain = Chain {
        topology: structure.shared_topology(),
        offset: Vector3::new(0.1, 0.0, 0.0),
    };
    let scope = moving(&structure, &[1]);
    let result =
        minimize_scoped(&chain, structure.as_structure_view(), &scope, &tight(1e-8)).unwrap();
    assert_eq!(result.status(), MinimizationStatus::Converged);
    let input = structure.positions().values().into_value();
    let output = result.positions().values().into_value();
    for i in [0, 2] {
        let bits = |p: &Point3| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()];
        assert_eq!(bits(&output[i]), bits(&input[i]));
    }
    // The fixed neighbours set the minimum: their midpoint.
    let midpoint = input[0] + (input[2] - input[0]) / 2.0;
    assert!((output[1] - midpoint).norm() < 1e-9, "{:?}", output[1]);
    assert!(result.max_gradient().into_value() <= 1e-8);
    // Fixed atoms still feel forces; the convergence measure ignores them.
    assert!(result.final_evaluation().max_gradient_norm().into_value() > 1e-3);
    assert_eq!(result.restraint_energy().into_value(), 0.0);
    // Moving every atom reaches the unconstrained minimum instead.
    let free = minimize(&chain, structure.as_structure_view(), &tight(1e-8)).unwrap();
    let all = minimize_scoped(
        &chain,
        structure.as_structure_view(),
        &MinimizationScope::all(structure.shared_topology()),
        &tight(1e-8),
    )
    .unwrap();
    assert_eq!(free, all);
    assert_eq!(
        free.max_gradient(),
        free.final_evaluation().max_gradient_norm()
    );
    assert!(free.final_evaluation().energy().total().into_value() < 1e-14);
}

#[test]
fn moving_atoms_converge_in_an_ill_conditioned_bowl_with_others_fixed() {
    let structure = start();
    let bowl = Bowl::new(&structure, centers());
    let scope = moving(&structure, &[0, 2]);
    let result =
        minimize_scoped(&bowl, structure.as_structure_view(), &scope, &tight(1e-6)).unwrap();
    assert_eq!(result.status(), MinimizationStatus::Converged);
    let output = result.positions().values().into_value();
    assert_eq!(output[1], structure.positions().values().into_value()[1]);
    for i in [0, 2] {
        assert!((output[i] - centers()[i]).norm() < 1e-6);
    }
}

#[test]
fn a_restraint_holds_an_atom_near_its_reference() {
    let structure = start();
    let mut bowl = Bowl::new(&structure, centers());
    bowl.stiffness = [1.0, 1.0, 1.0];
    let atom = structure.topology().atom_ids()[2];
    let reference = Point3::new(0.0, 0.0, 0.0);
    // `k/2 |r - r_ref|^2` against the bowl's `|r - c|^2` balances at
    // `(2c + k r_ref) / (2 + k)`.
    for k in [10.0, 1.0e6] {
        let scope = MinimizationScope::all(structure.shared_topology())
            .with_position_restraint(
                atom,
                Quantity::new(reference, NANOMETER),
                Quantity::new(k, KILOJOULE_PER_MOLE_PER_SQUARE_NANOMETER),
            )
            .unwrap();
        let result =
            minimize_scoped(&bowl, structure.as_structure_view(), &scope, &tight(1e-6)).unwrap();
        assert_eq!(result.status(), MinimizationStatus::Converged);
        let o = Point3::origin();
        let expected = o + (2.0 * (centers()[2] - o) + k * (reference - o)) / (2.0 + k);
        let position = result.positions().values().into_value()[2];
        assert!((position - expected).norm() < 1e-7, "k {k}: {position:?}");
        let restraint = 0.5 * k * (position - reference).norm_squared();
        assert!((result.restraint_energy().into_value() - restraint).abs() < 1e-12);
        // The potential's own evaluation excludes the restraint.
        let minimized = result.to_structure(structure.as_structure_view()).unwrap();
        assert_eq!(
            &bowl.evaluate(minimized.as_structure_view()).unwrap(),
            result.final_evaluation()
        );
    }
    // A stiff restraint holds the atom within 1e-5 nm.
    let stiff = MinimizationScope::all(structure.shared_topology())
        .with_position_restraint(
            atom,
            Quantity::new(Point3::new(1.0, 1.0, 1.0), ANGSTROM),
            Quantity::new(1.0e7, KILOJOULE_PER_MOLE_PER_SQUARE_NANOMETER),
        )
        .unwrap();
    let result =
        minimize_scoped(&bowl, structure.as_structure_view(), &stiff, &tight(1e-4)).unwrap();
    let position = result.positions().values().into_value()[2];
    assert!((position - Point3::new(0.1, 0.1, 0.1)).norm() < 1e-5);
    // A restraint on a fixed atom adds a constant energy and no force.
    let fixed = moving(&structure, &[0, 1])
        .with_position_restraint(
            atom,
            Quantity::new(reference, NANOMETER),
            Quantity::new(2.0, KILOJOULE_PER_MOLE_PER_SQUARE_NANOMETER),
        )
        .unwrap();
    let result =
        minimize_scoped(&bowl, structure.as_structure_view(), &fixed, &tight(1e-6)).unwrap();
    assert_eq!(result.status(), MinimizationStatus::Converged);
    let start = structure.positions().values().into_value()[2];
    assert_eq!(result.positions().values().into_value()[2], start);
    let constant = (start - reference).norm_squared();
    assert!((result.restraint_energy().into_value() - constant).abs() < 1e-15);
}

#[test]
fn scoped_observers_see_restraint_energies_and_can_stop() {
    let structure = start();
    let bowl = Bowl::new(&structure, centers());
    let atom = structure.topology().atom_ids()[0];
    let scope = moving(&structure, &[0, 1])
        .with_position_restraint(
            atom,
            Quantity::new(Point3::new(0.3, -0.2, 0.1), NANOMETER),
            Quantity::new(100.0, KILOJOULE_PER_MOLE_PER_SQUARE_NANOMETER),
        )
        .unwrap();
    let mut seen = Vec::new();
    let result = minimize_scoped_with(
        &bowl,
        structure.as_structure_view(),
        &scope,
        &tight(1e-6),
        |step| {
            seen.push((step.restraint_energy().into_value(), step.max_gradient()));
            assert_eq!(
                step.positions().values().into_value()[2],
                structure.positions().values().into_value()[2]
            );
            if step.iteration() == 2 {
                ControlFlow::Break(())
            } else {
                ControlFlow::Continue(())
            }
        },
        Run::default(),
    )
    .unwrap();
    assert_eq!(result.status(), MinimizationStatus::Stopped);
    assert_eq!(result.iterations(), 2);
    let (restraint, max_gradient) = seen[1];
    assert!(restraint > 0.0);
    assert_eq!(result.restraint_energy().into_value(), restraint);
    assert_eq!(result.max_gradient(), max_gradient);
}

#[test]
fn an_empty_scope_converges_without_moving() {
    let structure = start();
    let bowl = Bowl::new(&structure, centers());
    let scope = MinimizationScope::moving(AtomSelection::empty(structure.shared_topology()));
    let result =
        minimize_scoped(&bowl, structure.as_structure_view(), &scope, &tight(1e-6)).unwrap();
    assert_eq!(result.status(), MinimizationStatus::Converged);
    assert_eq!(result.iterations(), 0);
    assert_eq!(result.evaluations(), 1);
    assert_eq!(result.positions(), structure.positions());
    assert_eq!(result.max_gradient().into_value(), 0.0);
}

#[test]
fn invalid_scopes_and_restraints_are_rejected() {
    let structure = start();
    let bowl = Bowl::new(&structure, centers());
    let other = self::structure(&centers());
    let foreign = MinimizationScope::all(other.shared_topology());
    assert_eq!(
        minimize_scoped(&bowl, structure.as_structure_view(), &foreign, &tight(1e-6)).unwrap_err(),
        MinimizationError::TopologyMismatch(TopologyMismatch::Selection)
    );

    let atom = structure.topology().atom_ids()[0];
    let scope = || MinimizationScope::all(structure.shared_topology());
    let origin = Quantity::new(Point3::origin(), NANOMETER);
    let k = |value: f64| Quantity::new(value, KILOJOULE_PER_MOLE_PER_SQUARE_NANOMETER);
    let water = kekule::smiles::to_topology("O.O").unwrap();
    let unknown = water.atom_ids()[1];
    let problem = |error: MinimizationError| match error {
        MinimizationError::InvalidRestraint { atom, problem } => (atom, problem),
        other => panic!("unexpected {other:?}"),
    };
    assert_eq!(
        problem(
            scope()
                .with_position_restraint(unknown, origin, k(1.0))
                .unwrap_err()
        ),
        (unknown, RestraintProblem::UnknownAtom)
    );
    let nan = Quantity::new(Point3::new(f64::NAN, 0.0, 0.0), NANOMETER);
    assert_eq!(
        problem(
            scope()
                .with_position_restraint(atom, nan, k(1.0))
                .unwrap_err()
        ),
        (atom, RestraintProblem::NonFiniteReference)
    );
    for value in [-1.0, f64::INFINITY, f64::NAN] {
        assert_eq!(
            problem(
                scope()
                    .with_position_restraint(atom, origin, k(value))
                    .unwrap_err()
            ),
            (atom, RestraintProblem::ForceConstant)
        );
    }
    assert!(matches!(
        scope().with_position_restraint(atom, origin, Quantity::new(1.0, NANOMETER)),
        Err(MinimizationError::Unit(_))
    ));
    let error = scope()
        .with_position_restraint(atom, origin, k(-1.0))
        .unwrap_err();
    assert_eq!(
        error.to_string(),
        format!(
            "The position restraint on {atom} is unusable. The force constant is negative or not finite."
        )
    );
    // A zero force constant is allowed and changes nothing.
    let zero = scope()
        .with_position_restraint(atom, origin, k(0.0))
        .unwrap();
    assert_eq!(zero.position_restraints()[0].force_constant(), k(0.0));
    assert_eq!(zero.position_restraints()[0].atom(), atom);
    assert_eq!(
        minimize_scoped(&bowl, structure.as_structure_view(), &zero, &tight(1e-6)).unwrap(),
        minimize(&bowl, structure.as_structure_view(), &tight(1e-6)).unwrap()
    );
}

/// A bowl that notes the threads and the progress its runs report to.
struct Observed {
    bowl: Bowl,
    threads: Mutex<Vec<usize>>,
    /// Fails as cancelled at this evaluation, counted from one.
    cancelled_at: usize,
}

impl Potential for Observed {
    fn topology(&self) -> &Topology {
        self.bowl.topology()
    }

    fn evaluate(&self, structure: StructureView<'_>) -> Result<Evaluation, EvaluationError> {
        self.bowl.evaluate(structure)
    }

    fn evaluate_into_with(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
        run: Run<'_>,
    ) -> Result<Energy, EvaluationError> {
        let mut threads = self.threads.lock().unwrap();
        threads.push(run.executor().parallelism().get());
        run.report(Progress::new(999, 999));
        if threads.len() == self.cancelled_at {
            let cancellation = Cancellation::new(|| true);
            return Err(cancellation.check().unwrap_err().into());
        }
        self.bowl.evaluate_into(structure, workspace)
    }
}

#[test]
fn evaluations_share_the_executor_and_cancellation_but_not_the_progress() {
    let structure = start();
    let view = structure.as_structure_view();
    let observed = |cancelled_at| Observed {
        bowl: Bowl::new(&structure, centers()),
        threads: Mutex::default(),
        cancelled_at,
    };
    let executor = ScopedThreads::new(NonZeroUsize::new(3).unwrap());
    let reports = Mutex::new(Vec::new());
    let report = |progress: Progress| reports.lock().unwrap().push(progress.completed());
    let run = Run::new().with_executor(&executor).with_progress(&report);
    let minimize = |potential: &Observed| {
        minimize_with(
            potential,
            view,
            &tight(1e-6),
            |_| ControlFlow::Continue(()),
            run,
        )
    };
    let potential = observed(0);
    let result = minimize(&potential).unwrap();
    let threads = potential.threads.into_inner().unwrap();
    assert_eq!(threads, vec![3; result.evaluations()]);
    assert!(!reports.lock().unwrap().contains(&999));
    // Cancelled in its first evaluation, and in one of the line search.
    for evaluation in [1, 4] {
        let error = minimize(&observed(evaluation)).unwrap_err();
        assert!(matches!(error, MinimizationError::Cancelled(_)), "{error}");
    }
}
