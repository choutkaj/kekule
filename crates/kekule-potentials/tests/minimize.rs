//! L-BFGS minimization: convergence, observers, limits, line-search failures,
//! options, fixed atoms and position restraints.

use std::ops::ControlFlow;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

use kekule::diagnostics::{Cancellation, Cancelled, Progress, ProgressCallback, TopologyMismatch};
use kekule::math::{Point3, Vector3};
use kekule::structure::{Positions, Structure, StructureView};
use kekule::topology::{AtomIndex, AtomSelection, Topology};
use kekule::units::{Length, MolarEnergy};
use kekule_potentials::{
    minimize, minimize_with, Energy, EvaluationError, EvaluationErrorKind, MinimizationError,
    MinimizationErrorKind, MinimizationObserver, MinimizationScope, MinimizationStatus,
    MinimizeOption, MinimizeOptions, PositionRestraint, Potential, RestraintProblem,
    SingularGeometry, TermKey, Workspace,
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

    fn compute(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
    ) -> Result<Energy, EvaluationError> {
        let x = structure.positions().values();
        let mut energy = 0.0;
        let mut gradient = Vec::with_capacity(x.len());
        for (index, (p, c)) in x.iter().zip(&self.centers).enumerate() {
            if p.x > self.wall {
                return Err(EvaluationError::invalid_geometry(
                    TermKey::new("test.wall").unwrap(),
                    vec![AtomIndex::new(u32::try_from(index).unwrap())],
                    SingularGeometry::CoincidentAtoms,
                ));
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
        workspace.begin(x.len()).copy_from_slice(&gradient);
        Energy::new(MolarEnergy::from_kj_per_mol(energy))
    }
}

fn structure(points: &[Point3]) -> Structure {
    Structure::new(
        kekule::smiles::read("CCO").unwrap(),
        Positions::from_nm(points).unwrap(),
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
    MinimizeOptions {
        gradient_tolerance: tolerance,
        ..MinimizeOptions::default()
    }
}

fn scoped(tolerance: f64, scope: MinimizationScope) -> MinimizeOptions {
    MinimizeOptions {
        scope: Some(scope),
        ..tight(tolerance)
    }
}

fn restrained(
    mut scope: MinimizationScope,
    atom: AtomIndex,
    reference: Point3,
    force_constant: f64,
) -> MinimizationScope {
    scope.restraints.push(PositionRestraint {
        atom,
        reference,
        force_constant,
    });
    scope
}

/// The evaluation error that caused `error`.
fn evaluation(error: &MinimizationError) -> &EvaluationError {
    std::error::Error::source(error)
        .and_then(|source| source.downcast_ref::<EvaluationError>())
        .expect("an evaluation error is the source")
}

#[test]
fn lbfgs_converges_on_an_ill_conditioned_bowl() {
    let structure = start();
    let bowl = Bowl::new(&structure, centers());
    let result = minimize_with(&bowl, structure.as_structure_view(), &tight(1e-6)).unwrap();
    assert_eq!(result.status, MinimizationStatus::Converged);
    // Steepest descent needs on the order of the condition number (1e4) steps.
    assert!(result.iterations < 100, "{} iterations", result.iterations);
    for (p, c) in result.positions.values().iter().zip(centers()) {
        assert!((p.x - c.x).abs() < 1e-6 && (p.y - c.y).abs() < 1e-7 && (p.z - c.z).abs() < 1e-9);
    }
    assert!(result.final_evaluation.max_gradient_norm() <= 1e-6);
    assert!(result.evaluations > result.iterations);
}

#[test]
fn every_accepted_step_is_observed_and_observers_can_stop() {
    let structure = start();
    let bowl = Bowl::new(&structure, centers());
    let energies = Arc::new(Mutex::new(Vec::new()));
    let seen = Arc::clone(&energies);
    let observer = MinimizationObserver::new(move |step| {
        let mut energies = seen.lock().unwrap();
        energies.push(step.energy.total().as_kj_per_mol());
        assert_eq!(step.iteration, energies.len());
        assert_eq!(step.positions.len(), 3);
        if step.iteration == 3 {
            ControlFlow::Break(())
        } else {
            ControlFlow::Continue(())
        }
    });
    let options = MinimizeOptions {
        observer: Some(observer),
        ..tight(1e-6)
    };
    let result = minimize_with(&bowl, structure.as_structure_view(), &options).unwrap();
    let energies = energies.lock().unwrap();
    assert_eq!(result.status, MinimizationStatus::Stopped);
    assert_eq!(result.iterations, 3);
    assert!(energies.windows(2).all(|w| w[1] < w[0]));
    assert_eq!(
        result.final_evaluation.energy().total().as_kj_per_mol(),
        energies[2]
    );
}

/// Counts the calls of each method of a [`Bowl`].
struct Counted {
    bowl: Bowl,
    compute: AtomicUsize,
    compute_energy: AtomicUsize,
}

impl Potential for Counted {
    fn topology(&self) -> &Topology {
        self.bowl.topology()
    }

    fn compute(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
    ) -> Result<Energy, EvaluationError> {
        self.compute.fetch_add(1, Ordering::Relaxed);
        self.bowl.compute(structure, workspace)
    }

    fn compute_energy(&self, structure: StructureView<'_>) -> Result<Energy, EvaluationError> {
        self.compute_energy.fetch_add(1, Ordering::Relaxed);
        self.bowl.compute_energy(structure)
    }
}

#[test]
fn every_evaluation_goes_through_one_workspace() {
    let structure = start();
    let counted = Counted {
        bowl: Bowl::new(&structure, centers()),
        compute: AtomicUsize::new(0),
        compute_energy: AtomicUsize::new(0),
    };
    let result = minimize_with(&counted, structure.as_structure_view(), &tight(1e-6)).unwrap();
    assert_eq!(counted.compute_energy.load(Ordering::Relaxed), 0);
    assert_eq!(counted.compute.load(Ordering::Relaxed), result.evaluations);
    // The same path as the bowl's own `evaluate`, so the same result.
    let direct = minimize_with(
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
    assert_eq!(result.final_evaluation, evaluation);
}

#[test]
fn iteration_limit_is_reported() {
    let structure = start();
    let bowl = Bowl::new(&structure, centers());
    let options = MinimizeOptions {
        max_iterations: 2,
        ..tight(1e-9)
    };
    let result = minimize_with(&bowl, structure.as_structure_view(), &options).unwrap();
    assert_eq!(result.status, MinimizationStatus::MaxIterations);
    assert_eq!(result.iterations, 2);
    let converged = minimize_with(
        &bowl,
        structure.as_structure_view(),
        &MinimizeOptions {
            max_iterations: 0,
            ..tight(1e9)
        },
    )
    .unwrap();
    assert_eq!(converged.status, MinimizationStatus::Converged);
    assert_eq!(&converged.positions, structure.positions());
}

#[test]
fn singular_trials_are_backtracked_but_other_failures_abort() {
    let structure = start();
    let mut bowl = Bowl::new(&structure, centers());
    // The minimum at x = 0.4 lies just inside a wall the long trial steps cross.
    bowl.wall = 0.401;
    let options = MinimizeOptions {
        max_step: Length::from_nm(1.0),
        ..tight(1e-6)
    };
    let result = minimize_with(&bowl, structure.as_structure_view(), &options).unwrap();
    assert_eq!(result.status, MinimizationStatus::Converged);

    bowl.wall = 0.2;
    let error = minimize_with(&bowl, structure.as_structure_view(), &options).unwrap_err();
    assert_eq!(error.kind(), &MinimizationErrorKind::Evaluation);
    assert!(matches!(
        evaluation(&error).kind(),
        EvaluationErrorKind::InvalidGeometry { .. }
    ));

    let unrelated = start();
    let error = minimize_with(
        &Bowl::new(&unrelated, centers()),
        structure.as_structure_view(),
        &options,
    )
    .unwrap_err();
    assert_eq!(error.kind(), &MinimizationErrorKind::Evaluation);
    assert_eq!(error.to_string(), "Cannot evaluate the potential.");
    assert_eq!(
        evaluation(&error).kind(),
        &EvaluationErrorKind::TopologyMismatch(TopologyMismatch::Structure)
    );
}

#[test]
fn gradients_inconsistent_with_the_energy_stop_the_line_search() {
    let structure = start();
    let mut bowl = Bowl::new(&structure, centers());
    bowl.flat_energy = true;
    let result = minimize(&bowl, structure.as_structure_view()).unwrap();
    assert_eq!(result.status, MinimizationStatus::LineSearchFailed);
    assert_eq!(result.iterations, 0);
    assert_eq!(&result.positions, structure.positions());
}

#[test]
fn displacements_that_round_away_stop_the_line_search() {
    let far = Point3::new(1e15, 1e15, 1e15);
    let structure = structure(&[far; 3]);
    let mut bowl = Bowl::new(&structure, vec![Point3::new(1e15 + 1.0, 1e15, 1e15); 3]);
    bowl.stiffness = [1.0; 3];
    let options = MinimizeOptions {
        max_step: Length::from_nm(1e-6),
        ..MinimizeOptions::default()
    };
    let result = minimize_with(&bowl, structure.as_structure_view(), &options).unwrap();
    assert_eq!(result.status, MinimizationStatus::LineSearchFailed);
    assert_eq!(&result.positions, structure.positions());
}

#[test]
fn progress_is_independent_of_the_gradient_scale() {
    let structure = start();
    let ratio = |scale: f64| {
        let mut bowl = Bowl::new(&structure, centers());
        bowl.scale = scale;
        let options = MinimizeOptions {
            max_iterations: 3,
            ..tight(1e-300)
        };
        let result = minimize_with(&bowl, structure.as_structure_view(), &options).unwrap();
        assert_eq!(result.iterations, 3, "scale {scale}");
        let initial = result.initial_energy.total().as_kj_per_mol();
        result.final_evaluation.energy().total().as_kj_per_mol() / initial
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
fn invalid_options_are_rejected_when_minimizing() {
    let structure = start();
    let bowl = Bowl::new(&structure, centers());
    let rejected = |options: MinimizeOptions| {
        minimize_with(&bowl, structure.as_structure_view(), &options).unwrap_err()
    };
    let default = MinimizeOptions::default;
    for (error, option) in [
        (rejected(tight(0.0)), MinimizeOption::GradientTolerance),
        (rejected(tight(f64::NAN)), MinimizeOption::GradientTolerance),
        (
            rejected(MinimizeOptions {
                max_step: Length::from_nm(0.0),
                ..default()
            }),
            MinimizeOption::MaxStep,
        ),
        (
            rejected(MinimizeOptions {
                memory: 0,
                ..default()
            }),
            MinimizeOption::Memory,
        ),
        (
            rejected(MinimizeOptions {
                max_line_search_evaluations: 0,
                ..default()
            }),
            MinimizeOption::MaxLineSearchEvaluations,
        ),
    ] {
        assert_eq!(error.kind(), &MinimizationErrorKind::InvalidOption(option));
        assert_eq!(error.to_string(), option.to_string());
    }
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

    fn compute(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
    ) -> Result<Energy, EvaluationError> {
        let x = structure.positions().values();
        let mut energy = 0.0;
        let gradient = workspace.begin(x.len());
        for i in 1..x.len() {
            let d = x[i] - x[i - 1] - self.offset;
            energy += d.norm_squared();
            gradient[i] += 2.0 * d;
            gradient[i - 1] -= 2.0 * d;
        }
        Energy::new(MolarEnergy::from_kj_per_mol(energy))
    }
}

fn moving(structure: &Structure, indices: &[usize]) -> MinimizationScope {
    let atoms = indices
        .iter()
        .map(|&i| AtomIndex::new(u32::try_from(i).unwrap()));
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
    let result = minimize_with(
        &chain,
        structure.as_structure_view(),
        &scoped(1e-8, scope.clone()),
    )
    .unwrap();
    assert_eq!(result.status, MinimizationStatus::Converged);
    let input = structure.positions().values();
    let output = result.positions.values();
    for i in [0, 2] {
        let bits = |p: &Point3| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()];
        assert_eq!(bits(&output[i]), bits(&input[i]));
    }
    // The fixed neighbours set the minimum: their midpoint.
    let midpoint = input[0] + (input[2] - input[0]) / 2.0;
    assert!((output[1] - midpoint).norm() < 1e-9, "{:?}", output[1]);
    assert!(result.max_gradient <= 1e-8);
    // Fixed atoms still feel forces; the convergence measure ignores them.
    assert!(result.final_evaluation.max_gradient_norm() > 1e-3);
    assert_eq!(result.restraint_energy.as_kj_per_mol(), 0.0);
    // Moving every atom reaches the unconstrained minimum instead.
    let free = minimize_with(&chain, structure.as_structure_view(), &tight(1e-8)).unwrap();
    let all = minimize_with(
        &chain,
        structure.as_structure_view(),
        &scoped(1e-8, MinimizationScope::all(structure.shared_topology())),
    )
    .unwrap();
    assert_eq!(free, all);
    assert_eq!(free.max_gradient, free.final_evaluation.max_gradient_norm());
    assert!(free.final_evaluation.energy().total().as_kj_per_mol() < 1e-14);
}

#[test]
fn moving_atoms_converge_in_an_ill_conditioned_bowl_with_others_fixed() {
    let structure = start();
    let bowl = Bowl::new(&structure, centers());
    let scope = moving(&structure, &[0, 2]);
    let result = minimize_with(
        &bowl,
        structure.as_structure_view(),
        &scoped(1e-6, scope.clone()),
    )
    .unwrap();
    assert_eq!(result.status, MinimizationStatus::Converged);
    let output = result.positions.values();
    assert_eq!(output[1], structure.positions().values()[1]);
    for i in [0, 2] {
        assert!((output[i] - centers()[i]).norm() < 1e-6);
    }
}

#[test]
fn a_restraint_holds_an_atom_near_its_reference() {
    let structure = start();
    let mut bowl = Bowl::new(&structure, centers());
    bowl.stiffness = [1.0, 1.0, 1.0];
    let atom = AtomIndex::new(2);
    let reference = Point3::new(0.0, 0.0, 0.0);
    // `k/2 |r - r_ref|^2` against the bowl's `|r - c|^2` balances at
    // `(2c + k r_ref) / (2 + k)`.
    for k in [10.0, 1.0e6] {
        let scope = restrained(
            MinimizationScope::all(structure.shared_topology()),
            atom,
            reference,
            k,
        );
        let result = minimize_with(
            &bowl,
            structure.as_structure_view(),
            &scoped(1e-6, scope.clone()),
        )
        .unwrap();
        assert_eq!(result.status, MinimizationStatus::Converged);
        let o = Point3::origin();
        let expected = o + (2.0 * (centers()[2] - o) + k * (reference - o)) / (2.0 + k);
        let position = result.positions.values()[2];
        assert!((position - expected).norm() < 1e-7, "k {k}: {position:?}");
        let restraint = 0.5 * k * (position - reference).norm_squared();
        assert!((result.restraint_energy.as_kj_per_mol() - restraint).abs() < 1e-12);
        // The potential's own evaluation excludes the restraint.
        let minimized = result.to_structure(structure.as_structure_view()).unwrap();
        assert_eq!(
            bowl.evaluate(minimized.as_structure_view()).unwrap(),
            result.final_evaluation
        );
    }
    // A stiff restraint holds the atom within 1e-5 nm.
    let angstrom = Length::from_angstrom(1.0).as_nm();
    let stiff = restrained(
        MinimizationScope::all(structure.shared_topology()),
        atom,
        Point3::new(angstrom, angstrom, angstrom),
        1.0e7,
    );
    let result = minimize_with(
        &bowl,
        structure.as_structure_view(),
        &scoped(1e-4, stiff.clone()),
    )
    .unwrap();
    let position = result.positions.values()[2];
    assert!((position - Point3::new(0.1, 0.1, 0.1)).norm() < 1e-5);
    // A restraint on a fixed atom adds a constant energy and no force.
    let fixed = restrained(moving(&structure, &[0, 1]), atom, reference, 2.0);
    let result = minimize_with(
        &bowl,
        structure.as_structure_view(),
        &scoped(1e-6, fixed.clone()),
    )
    .unwrap();
    assert_eq!(result.status, MinimizationStatus::Converged);
    let start = structure.positions().values()[2];
    assert_eq!(result.positions.values()[2], start);
    let constant = (start - reference).norm_squared();
    assert!((result.restraint_energy.as_kj_per_mol() - constant).abs() < 1e-15);
}

#[test]
fn scoped_observers_see_restraint_energies_and_can_stop() {
    let structure = start();
    let bowl = Bowl::new(&structure, centers());
    let atom = AtomIndex::new(0);
    let scope = restrained(
        moving(&structure, &[0, 1]),
        atom,
        Point3::new(0.3, -0.2, 0.1),
        100.0,
    );
    let seen = Arc::new(Mutex::new(Vec::new()));
    let observed = Arc::clone(&seen);
    let fixed = structure.positions().values()[2];
    let observer = MinimizationObserver::new(move |step| {
        let mut seen = observed.lock().unwrap();
        seen.push((step.restraint_energy.as_kj_per_mol(), step.max_gradient));
        assert_eq!(step.positions.values()[2], fixed);
        if step.iteration == 2 {
            ControlFlow::Break(())
        } else {
            ControlFlow::Continue(())
        }
    });
    let options = MinimizeOptions {
        observer: Some(observer),
        ..scoped(1e-6, scope)
    };
    let result = minimize_with(&bowl, structure.as_structure_view(), &options).unwrap();
    let seen = seen.lock().unwrap();
    assert_eq!(result.status, MinimizationStatus::Stopped);
    assert_eq!(result.iterations, 2);
    let (restraint, max_gradient) = seen[1];
    assert!(restraint > 0.0);
    assert_eq!(result.restraint_energy.as_kj_per_mol(), restraint);
    assert_eq!(result.max_gradient, max_gradient);
}

#[test]
fn an_empty_scope_converges_without_moving() {
    let structure = start();
    let bowl = Bowl::new(&structure, centers());
    let scope = MinimizationScope::moving(AtomSelection::empty(structure.shared_topology()));
    let result = minimize_with(
        &bowl,
        structure.as_structure_view(),
        &scoped(1e-6, scope.clone()),
    )
    .unwrap();
    assert_eq!(result.status, MinimizationStatus::Converged);
    assert_eq!(result.iterations, 0);
    assert_eq!(result.evaluations, 1);
    assert_eq!(&result.positions, structure.positions());
    assert_eq!(result.max_gradient, 0.0);
}

#[test]
fn invalid_scopes_and_restraints_are_rejected() {
    let structure = start();
    let bowl = Bowl::new(&structure, centers());
    let other = self::structure(&centers());
    let foreign = MinimizationScope::all(other.shared_topology());
    assert_eq!(
        minimize_with(
            &bowl,
            structure.as_structure_view(),
            &scoped(1e-6, foreign.clone())
        )
        .unwrap_err()
        .kind(),
        &MinimizationErrorKind::TopologyMismatch(TopologyMismatch::Selection)
    );

    let atom = AtomIndex::new(0);
    let scope = || MinimizationScope::all(structure.shared_topology());
    let origin = Point3::origin();
    let unknown = AtomIndex::new(u32::try_from(structure.atom_count()).unwrap());
    let rejected = |atom, reference, force_constant| {
        let scope = restrained(scope(), atom, reference, force_constant);
        minimize_with(&bowl, structure.as_structure_view(), &scoped(1e-6, scope)).unwrap_err()
    };
    let problem = |error: MinimizationError| match error.kind() {
        &MinimizationErrorKind::InvalidRestraint { atom, problem } => (atom, problem),
        other => panic!("unexpected {other:?}"),
    };
    assert_eq!(
        problem(rejected(unknown, origin, 1.0)),
        (unknown, RestraintProblem::UnknownAtom)
    );
    let nan = Point3::new(f64::NAN, 0.0, 0.0);
    assert_eq!(
        problem(rejected(atom, nan, 1.0)),
        (atom, RestraintProblem::NonFiniteReference)
    );
    for value in [-1.0, f64::INFINITY, f64::NAN] {
        assert_eq!(
            problem(rejected(atom, origin, value)),
            (atom, RestraintProblem::ForceConstant)
        );
    }
    let error = rejected(atom, origin, -1.0);
    assert_eq!(
        error.to_string(),
        format!(
            "The position restraint on {atom} is unusable. The force constant is negative or not finite."
        )
    );
    // A zero force constant is allowed and changes nothing.
    let zero = restrained(scope(), atom, origin, 0.0);
    assert_eq!(zero.restraints[0].force_constant, 0.0);
    assert_eq!(zero.restraints[0].atom, atom);
    assert_eq!(
        minimize_with(
            &bowl,
            structure.as_structure_view(),
            &scoped(1e-6, zero.clone())
        )
        .unwrap(),
        minimize_with(&bowl, structure.as_structure_view(), &tight(1e-6)).unwrap()
    );
}

#[test]
fn options_cancel_before_an_evaluation_and_count_steps_as_progress() {
    let structure = start();
    let view = structure.as_structure_view();
    let bowl = Bowl::new(&structure, centers());
    let reports = Arc::new(Mutex::new(Vec::new()));
    let seen = Arc::clone(&reports);
    let options = MinimizeOptions {
        progress: Some(ProgressCallback::new(move |progress| {
            seen.lock().unwrap().push(progress);
        })),
        ..tight(1e-6)
    };
    let result = minimize_with(&bowl, view, &options).unwrap();
    assert_eq!(result.status, MinimizationStatus::Converged);
    // Before the first step, then after each accepted one, of the maximum.
    let steps = |count: usize| u64::try_from(count).unwrap();
    let expected: Vec<Progress> = (0..=result.iterations)
        .map(|iteration| Progress::new(steps(iteration), steps(options.max_iterations)))
        .collect();
    assert_eq!(*reports.lock().unwrap(), expected);
    // Cancelled before its first evaluation, and before one of the line search.
    for polls in [1, 4] {
        let counted = Counted {
            bowl: Bowl::new(&structure, centers()),
            compute: AtomicUsize::new(0),
            compute_energy: AtomicUsize::new(0),
        };
        let asked = AtomicUsize::new(0);
        let cancellation =
            Cancellation::new(move || asked.fetch_add(1, Ordering::Relaxed) + 1 >= polls);
        let options = MinimizeOptions {
            cancellation: Some(cancellation),
            ..tight(1e-6)
        };
        let error = minimize_with(&counted, view, &options).unwrap_err();
        assert_eq!(error.kind(), &MinimizationErrorKind::Cancelled, "{error}");
        assert_eq!(error.to_string(), "The minimization stopped.");
        let source = std::error::Error::source(&error).unwrap();
        assert!(source.downcast_ref::<Cancelled>().is_some());
        assert_eq!(counted.compute.load(Ordering::Relaxed), polls - 1);
    }
}
