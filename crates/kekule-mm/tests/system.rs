//! Building and validating molecular-mechanics systems by hand, their error
//! messages, and the evaluation of a hand-built system.

use std::sync::Arc;

use kekule::diagnostics::{Countable, IndexOutOfRange, LengthMismatch};
use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::parallel::Run;
use kekule::structure::{Positions, Structure, StructureView};
use kekule::topology::{AtomIndex, Topology};
use kekule::units::{Angle, Length, MolarEnergy};
use kekule_mm::{
    CosineAngle, CosineAngleForm, DistanceConstraint, FourierTerm, HarmonicAngle, HarmonicBond,
    Inversion, MmParameter, MmPotential, MmSystem, MmSystemErrorKind, PeriodicTorsion, ScaledPair,
    SigmaMixing, VdwCutoff,
};
use kekule_potentials::{
    ComponentKey, Energy, EvaluationError, EvaluationErrorKind, Potential, Sum, Workspace,
};

fn at(i: u32) -> AtomIndex {
    AtomIndex::new(i)
}

/// Formaldehyde, H0 C1 H2 O3.
fn topology() -> Arc<Topology> {
    Arc::new(
        kekule::smiles::read("[H]C([H])=O", &Default::default())
            .unwrap()
            .topology,
    )
}

fn structure(topology: &Arc<Topology>, points: &[[f64; 3]]) -> Structure {
    let points = points
        .iter()
        .map(|&[x, y, z]| Point3::new(x, y, z))
        .collect::<Vec<_>>();
    Structure::new(Arc::clone(topology), Positions::from_nm(points).unwrap()).unwrap()
}

fn energy(potential: &MmPotential, structure: &Structure, key: &ComponentKey) -> f64 {
    potential
        .energy(structure.as_structure_view())
        .unwrap()
        .component(key)
        .unwrap()
        .as_kj_per_mol()
}

fn kj(value: f64) -> MolarEnergy {
    MolarEnergy::from_kj_per_mol(value)
}

#[test]
fn terms_keep_their_values_and_reject_bad_values() {
    let bond = HarmonicBond::new([at(0), at(1)], 1.0, Length::from_angstrom(1.1)).unwrap();
    assert!((bond.length().as_nm() - 0.11).abs() < 1e-15);
    assert_eq!(bond.atoms(), [at(0), at(1)]);
    let angle = HarmonicAngle::new(
        [at(0), at(1), at(2)],
        // 1 kcal/(mol rad^2).
        MolarEnergy::from_kcal_per_mol(1.0).as_kj_per_mol(),
        Angle::from_degrees(90.0),
    )
    .unwrap();
    assert!((angle.k() - 4.184).abs() < 1e-12);
    assert!((angle.angle().as_radians() - std::f64::consts::FRAC_PI_2).abs() < 1e-15);

    let error = FourierTerm::new(kj(f64::NAN), 3, Angle::from_radians(0.0)).unwrap_err();
    assert!(matches!(
        error.kind(),
        MmSystemErrorKind::InvalidParameter {
            parameter: MmParameter::TorsionK,
            ..
        }
    ));
    assert_eq!(
        error.to_string(),
        "A torsion k of NaN kJ/mol is not finite."
    );

    let error = CosineAngle::new(
        [at(0), at(1), at(2)],
        kj(1.0),
        CosineAngleForm::Periodic {
            n: 5,
            theta0: Angle::from_radians(0.0),
        },
    )
    .unwrap_err();
    assert_eq!(error.kind(), &MmSystemErrorKind::InvalidAnglePeriodicity(5));
    assert_eq!(
        error.to_string(),
        "An angle periodicity of 5 is not 1, 2, 3 or 4."
    );
    let error = CosineAngle::new(
        [at(0), at(1), at(2)],
        kj(1.0),
        CosineAngleForm::General {
            coefficients: [0.0, f64::INFINITY, 0.0],
        },
    )
    .unwrap_err();
    assert_eq!(
        error.to_string(),
        "A cosine angle coefficient of inf is not finite."
    );
    let error =
        Inversion::new([at(0), at(1), at(2), at(3)], kj(1.0), [f64::NAN, 0.0, 0.0]).unwrap_err();
    assert_eq!(
        error.to_string(),
        "An inversion coefficient of NaN is not finite."
    );
    let error = DistanceConstraint::new([at(0), at(1)], Length::from_nm(0.0)).unwrap_err();
    assert_eq!(
        error.to_string(),
        "A constraint distance of 0 nm is not positive."
    );
    let error = ScaledPair::new([at(0), at(1)], 0.5, f64::NAN).unwrap_err();
    assert_eq!(
        error.to_string(),
        "An electrostatics exception scale of NaN is not finite."
    );
    // Force constants may be negative: no sign is checked.
    assert!(HarmonicBond::new([at(0), at(1)], -1.0, Length::from_nm(0.1),).is_ok());
}

#[test]
fn build_rejects_inconsistent_parts() {
    let topology = topology();
    let bond = |a, b| HarmonicBond::new([at(a), at(b)], 1.0, Length::from_nm(0.1)).unwrap();
    let build = |builder: kekule_mm::MmSystemBuilder| builder.build().unwrap_err();

    let error = build(MmSystem::builder(Arc::clone(&topology)).with_bonds(vec![bond(0, 4)]));
    assert_eq!(
        error.kind(),
        &MmSystemErrorKind::IndexOutOfRange(IndexOutOfRange::new(Countable::Atom, 4, 4))
    );
    assert_eq!(
        error.to_string(),
        "Atom 4 does not exist. There are 4 atoms."
    );

    let error = build(MmSystem::builder(Arc::clone(&topology)).with_bonds(vec![bond(1, 1)]));
    assert_eq!(error.kind(), &MmSystemErrorKind::RepeatedAtom(at(1)));
    assert_eq!(error.to_string(), "A term names atom 1 more than once.");

    let error = build(MmSystem::builder(Arc::clone(&topology)).with_charges(vec![0.0; 3]));
    assert_eq!(
        error.kind(),
        &MmSystemErrorKind::LengthMismatch(LengthMismatch::new(Countable::PartialCharge, 4, 3))
    );
    assert_eq!(
        error.to_string(),
        "There are 3 partial charges instead of 4."
    );

    let error = build(MmSystem::builder(Arc::clone(&topology)).with_masses(vec![1.0; 5]));
    assert_eq!(error.to_string(), "There are 5 masses instead of 4.");
    let error =
        build(MmSystem::builder(Arc::clone(&topology)).with_masses(vec![1.0, 12.0, 0.0, 16.0]));
    assert_eq!(error.to_string(), "A mass of 0 Da is not positive.");

    let error = build(MmSystem::builder(Arc::clone(&topology)).with_lennard_jones(
        vec![0.3, 0.3, -0.3, 0.3],
        vec![0.1; 4],
        SigmaMixing::Arithmetic,
    ));
    assert_eq!(error.to_string(), "A sigma of -0.3 nm is negative.");
    let error = build(MmSystem::builder(Arc::clone(&topology)).with_lennard_jones(
        vec![0.3; 4],
        vec![0.1; 3],
        SigmaMixing::Arithmetic,
    ));
    assert_eq!(
        error.to_string(),
        "There are 3 vdW parameters instead of 4."
    );

    let error = build(
        MmSystem::builder(Arc::clone(&topology)).with_vdw_cutoff(VdwCutoff::SigmaMultiple(0.0)),
    );
    assert_eq!(
        error.to_string(),
        "A vdW cutoff multiple of 0 is not positive."
    );

    let error =
        build(MmSystem::builder(Arc::clone(&topology)).with_exclusions(vec![[at(2), at(2)]]));
    assert_eq!(error.kind(), &MmSystemErrorKind::SelfPair(at(2)));
    assert_eq!(error.to_string(), "A nonbonded pair names atom 2 twice.");

    // A pair may appear once, in one list, in either atom order.
    let error = build(
        MmSystem::builder(Arc::clone(&topology))
            .with_exclusions(vec![[at(3), at(0)]])
            .with_scaled_pairs(vec![ScaledPair::new([at(0), at(3)], 0.5, 0.5).unwrap()]),
    );
    assert_eq!(
        error.kind(),
        &MmSystemErrorKind::DuplicatePair([at(0), at(3)])
    );
    assert_eq!(
        error.to_string(),
        "The nonbonded pair of atom 0 and atom 3 is listed more than once."
    );
}

#[test]
fn masses_default_to_standard_atomic_weights() {
    let topology = topology();
    let system = MmSystem::builder(Arc::clone(&topology)).build().unwrap();
    let masses = system.masses().unwrap();
    assert_eq!(masses.len(), 4);
    assert!((masses[0] - 1.008).abs() < 1e-3 && (masses[3] - 15.999).abs() < 1e-3);

    let given = MmSystem::builder(Arc::clone(&topology))
        .with_masses(vec![2.0, 12.0, 2.0, 16.0])
        .build()
        .unwrap();
    assert_eq!(given.masses().unwrap(), &[2.0, 12.0, 2.0, 16.0]);

    let isotopic = Arc::new(
        kekule::smiles::read("[2H]C([2H])=O", &Default::default())
            .unwrap()
            .topology,
    );
    let system = MmSystem::builder(isotopic).build().unwrap();
    assert!((system.masses().unwrap()[0] - 2.014).abs() < 1e-3);
}

#[test]
fn charges_are_replaced_only_on_a_system_with_electrostatics() {
    let topology = topology();
    let charged = MmSystem::builder(Arc::clone(&topology))
        .with_charges(vec![0.1, 0.2, 0.1, -0.4])
        .build()
        .unwrap();
    let replaced = charged.clone().with_charges(vec![0.0; 4]).unwrap();
    assert_eq!(replaced.charges().unwrap(), &[0.0; 4]);
    assert!(charged.with_charges(vec![f64::NAN; 4]).is_err());

    let neutral = MmSystem::builder(Arc::clone(&topology)).build().unwrap();
    assert!(neutral.charges().is_none());
    let error = neutral.with_charges(vec![0.0; 4]).unwrap_err();
    assert_eq!(error.kind(), &MmSystemErrorKind::NoElectrostatics);
    assert_eq!(
        error.to_string(),
        "Cannot replace the charges. The system has no electrostatics."
    );
}

/// The Coulomb constant in kJ nm / (mol e^2), as CODATA 2018 gives it.
const COULOMB: f64 = 138.935_457_644_381_98;

#[test]
fn electrostatics_are_added_only_to_a_system_without_them() {
    // H0 C1 H2 O3 on a line, 0.1 nm apart.
    let topology = topology();
    let points = [
        [0.0, 0.0, 0.0],
        [0.1, 0.0, 0.0],
        [0.2, 0.0, 0.0],
        [0.3, 0.0, 0.0],
    ];
    let structure = structure(&topology, &points);
    let q = [0.1, 0.2, 0.1, -0.4];
    // H0-C1 is excluded and H0-O3 scaled by a half; H0-H2, C1-H2, C1-O3 and
    // H2-O3 interact fully. The scaled pair keeps its van der Waals scale.
    let system = MmSystem::builder(Arc::clone(&topology))
        .with_exclusions(vec![[at(0), at(1)]])
        .with_scaled_pairs(vec![ScaledPair::new([at(3), at(0)], 0.25, 0.5).unwrap()])
        .build()
        .unwrap();
    let added = system.clone().with_electrostatics(q.to_vec()).unwrap();
    assert_eq!(added.charges().unwrap(), &q);
    assert_eq!(added.exclusions(), system.exclusions());
    assert_eq!(added.scaled_pairs(), system.scaled_pairs());
    let potential = MmPotential::new(added.clone());
    assert_eq!(potential.component_keys().len(), 6);
    assert!(potential.component_keys()[5] == ComponentKey::ELECTROSTATICS);
    let pairs = [
        (0, 2, 1.0),
        (1, 2, 1.0),
        (1, 3, 1.0),
        (2, 3, 1.0),
        (0, 3, 0.5),
    ];
    let expected: f64 = pairs
        .iter()
        .map(|&(i, j, scale)| {
            let r = 0.1 * f64::from(j - i);
            scale * COULOMB * q[i as usize] * q[j as usize] / r
        })
        .sum();
    let actual = energy(&potential, &structure, &ComponentKey::ELECTROSTATICS);
    assert!(
        (actual - expected).abs() < 1e-12 * expected.abs(),
        "{actual} != {expected}"
    );
    // Without charges, the same system has no electrostatics component.
    assert_eq!(MmPotential::new(system.clone()).component_keys().len(), 5);

    // Charges once added are replaced, not added again.
    let error = added.with_electrostatics(vec![0.0; 4]).unwrap_err();
    assert_eq!(error.kind(), &MmSystemErrorKind::ElectrostaticsPresent);
    assert_eq!(
        error.to_string(),
        "Cannot add electrostatics. The system already has charges."
    );
    // The charges are checked as the builder checks them.
    assert_eq!(
        system
            .clone()
            .with_electrostatics(vec![0.0; 3])
            .unwrap_err()
            .kind(),
        &MmSystemErrorKind::LengthMismatch(LengthMismatch::new(Countable::PartialCharge, 4, 3))
    );
    assert!(matches!(
        system
            .clone()
            .with_electrostatics(vec![f64::NAN; 4])
            .map_err(|error| error.kind().clone()),
        Err(MmSystemErrorKind::InvalidParameter {
            parameter: MmParameter::Charge,
            ..
        })
    ));
}

/// Every term kind on formaldehyde, each checked against its closed form.
#[test]
fn a_hand_built_system_evaluates_every_term() {
    let topology = topology();
    // C at the origin, O along x, H in the xy plane; H2 lifted out of plane.
    let points = [
        [-0.06, 0.09, 0.0],
        [0.0, 0.0, 0.0],
        [-0.06, -0.09, 0.02],
        [0.12, 0.0, 0.0],
    ];
    let structure = structure(&topology, &points);
    let bond = HarmonicBond::new([at(1), at(3)], 1000.0, Length::from_nm(0.1)).unwrap();
    let harmonic = HarmonicAngle::new(
        [at(0), at(1), at(3)],
        10.0,
        Angle::from_radians(std::f64::consts::FRAC_PI_2),
    )
    .unwrap();
    let cosine = CosineAngle::new(
        [at(2), at(1), at(3)],
        kj(2.0),
        CosineAngleForm::General {
            coefficients: [1.0, 0.5, 0.25],
        },
    )
    .unwrap();
    let improper = PeriodicTorsion::new(
        [at(0), at(1), at(2), at(3)],
        vec![FourierTerm::new(kj(1.5), 2, Angle::from_radians(0.0)).unwrap()],
    );
    let inversion =
        Inversion::new([at(0), at(1), at(3), at(2)], kj(3.0), [1.0, -1.0, 0.0]).unwrap();
    let system = MmSystem::builder(Arc::clone(&topology))
        .with_bonds(vec![bond])
        .with_harmonic_angles(vec![harmonic])
        .with_cosine_angles(vec![cosine])
        .with_improper_torsions(vec![improper])
        .with_inversions(vec![inversion])
        .with_lennard_jones(
            vec![0.25, 0.3, 0.25, 0.3],
            vec![0.05, 0.2, 0.05, 0.2],
            SigmaMixing::Geometric,
        )
        .with_charges(vec![0.1, 0.3, 0.1, -0.5])
        .with_exclusions(vec![[at(0), at(1)], [at(1), at(2)], [at(1), at(3)]])
        .with_scaled_pairs(vec![
            ScaledPair::new([at(0), at(2)], 0.5, 0.0).unwrap(),
            ScaledPair::new([at(2), at(3)], 0.0, 0.5).unwrap(),
        ])
        .with_constraints(vec![DistanceConstraint::new(
            [at(1), at(3)],
            Length::from_nm(0.1),
        )
        .unwrap()])
        .build()
        .unwrap();
    let potential = MmPotential::new(system);
    let x = points.map(|[x, y, z]| Point3::new(x, y, z));
    let d = |a: usize, b: usize| (x[a] - x[b]).norm_squared().sqrt();
    let theta = |a: usize, b: usize, c: usize| {
        let (u, v) = (x[a] - x[b], x[c] - x[b]);
        (u.dot(v) / (u.norm_squared() * v.norm_squared()).sqrt()).acos()
    };

    // The bond is stretched; the constraint on it changes nothing.
    let e = energy(&potential, &structure, &ComponentKey::BONDS);
    assert!((e - 0.5 * 1000.0 * (d(1, 3) - 0.1).powi(2)).abs() < 1e-12);

    let t = theta(2, 1, 3);
    let expected = 0.5 * 10.0 * (theta(0, 1, 3) - std::f64::consts::FRAC_PI_2).powi(2)
        + 2.0 * (1.0 + 0.5 * t.cos() + 0.25 * (2.0 * t).cos());
    let e = energy(&potential, &structure, &ComponentKey::ANGLES);
    assert!((e - expected).abs() < 1e-12, "{e} {expected}");

    // Improper torsions and inversions share one component.
    let (a, b, c, dd) = (x[0], x[1], x[2], x[3]);
    let b1 = b - a;
    let b2 = c - b;
    let b3 = dd - c;
    let n1 = b1.cross(b2);
    let n2 = b2.cross(b3);
    let phi = (b2.dot(n1.cross(n2)) / b2.norm_squared().sqrt()).atan2(n1.dot(n2));
    let normal = (x[0] - x[1]).cross(x[3] - x[1]);
    let bond = x[2] - x[1];
    let sin_omega = (normal.dot(bond) / (normal.norm_squared() * bond.norm_squared()).sqrt()).abs();
    let cos_omega = (1.0 - sin_omega * sin_omega).sqrt();
    let expected = 1.5 * (1.0 + (2.0 * phi).cos()) + 3.0 * (1.0 - cos_omega);
    let e = energy(&potential, &structure, &ComponentKey::IMPROPER_TORSIONS);
    assert!((e - expected).abs() < 1e-12, "{e} {expected}");
    assert_eq!(
        energy(&potential, &structure, &ComponentKey::PROPER_TORSIONS),
        0.0
    );

    // Pairs 0-2 (vdW only, half), 0-3 (full), 2-3 (Coulomb only, half).
    let lj = |i: usize, j: usize, sigma: f64, epsilon: f64| {
        let s6 = (sigma / d(i, j)).powi(6);
        4.0 * epsilon * (s6 * s6 - s6)
    };
    let expected =
        0.5 * lj(0, 2, 0.25, 0.05) + lj(0, 3, (0.25_f64 * 0.3).sqrt(), (0.05_f64 * 0.2).sqrt());
    let e = energy(&potential, &structure, &ComponentKey::VAN_DER_WAALS);
    assert!((e - expected).abs() < 1e-12, "{e} {expected}");
    let coulomb = 138.935_457_644_381_98;
    let expected = coulomb * (0.1 * -0.5 / d(0, 3) + 0.5 * 0.1 * -0.5 / d(2, 3));
    let e = energy(&potential, &structure, &ComponentKey::ELECTROSTATICS);
    assert!((e - expected).abs() < 1e-12, "{e} {expected}");

    // The gradient differentiates the energy.
    let evaluation = potential.evaluate(structure.as_structure_view()).unwrap();
    let h = 1e-6;
    for (atom, g) in evaluation.gradient().iter().enumerate() {
        for axis in 0..3 {
            let shifted = |sign: f64| {
                let mut moved = points;
                moved[atom][axis] += sign * h;
                potential
                    .energy(self::structure(&topology, &moved).as_structure_view())
                    .unwrap()
                    .total()
                    .as_kj_per_mol()
            };
            let numerical = (shifted(1.0) - shifted(-1.0)) / (2.0 * h);
            let analytic = [g.x, g.y, g.z][axis];
            assert!(
                (analytic - numerical).abs() < 1e-5 * (1.0 + numerical.abs()),
                "atom {atom} axis {axis}: {analytic} {numerical}"
            );
        }
    }
    let components = potential
        .evaluate_components(structure.as_structure_view())
        .unwrap();
    assert_eq!(components.len(), 6);
    let sum = components
        .iter()
        .fold(vec![Vector3::zero(); 4], |mut sum, c| {
            for (s, g) in sum.iter_mut().zip(c.gradient()) {
                *s += *g;
            }
            sum
        });
    for (s, g) in sum.iter().zip(evaluation.gradient()) {
        assert!((*s - *g).norm_squared() < 1e-20);
    }
}

#[test]
fn components_follow_the_charges() {
    let topology = topology();
    let neutral = MmPotential::new(MmSystem::builder(Arc::clone(&topology)).build().unwrap());
    assert_eq!(
        neutral.component_keys(),
        [
            ComponentKey::BONDS,
            ComponentKey::ANGLES,
            ComponentKey::PROPER_TORSIONS,
            ComponentKey::IMPROPER_TORSIONS,
            ComponentKey::VAN_DER_WAALS,
        ]
    );
    let charged = MmPotential::new(
        MmSystem::builder(Arc::clone(&topology))
            .with_charges(vec![0.0; 4])
            .build()
            .unwrap(),
    );
    assert_eq!(charged.component_keys().len(), 6);
    assert!(charged.component_keys()[5] == ComponentKey::ELECTROSTATICS);
    assert!(Arc::ptr_eq(&charged.shared_topology(), &topology));
    assert_eq!(charged.system().topology().atom_count(), 4);

    let points = [
        [0.0, 0.0, 0.0],
        [0.1, 0.0, 0.0],
        [0.2, 0.0, 0.0],
        [0.3, 0.0, 0.0],
    ];
    let structure = structure(&topology, &points);
    let energy = neutral.energy(structure.as_structure_view()).unwrap();
    assert_eq!(energy.components().len(), 5);
    let mut periodic = structure.clone();
    periodic.geometry_mut().set_cell(Some(
        PeriodicCell::orthorhombic(Vector3::new(3.0, 3.0, 3.0), [true; 3]).unwrap(),
    ));
    assert_eq!(
        neutral
            .evaluate(periodic.as_structure_view())
            .map_err(|error| error.kind().clone()),
        Err(EvaluationErrorKind::UnsupportedPeriodicCell)
    );
}

#[test]
fn a_cutoff_drops_distant_lennard_jones_pairs() {
    let topology = Arc::new(
        kekule::smiles::read("[He].[He]", &Default::default())
            .unwrap()
            .topology,
    );
    let system = |cutoff| {
        MmPotential::new(
            MmSystem::builder(Arc::clone(&topology))
                .with_lennard_jones(vec![0.25; 2], vec![0.1; 2], SigmaMixing::Arithmetic)
                .with_vdw_cutoff(cutoff)
                .build()
                .unwrap(),
        )
    };
    let (open, cut) = (
        system(VdwCutoff::None),
        system(VdwCutoff::SigmaMultiple(2.0)),
    );
    let near = structure(&topology, &[[0.0; 3], [0.4, 0.0, 0.0]]);
    let far = structure(&topology, &[[0.0; 3], [0.6, 0.0, 0.0]]);
    let key = ComponentKey::VAN_DER_WAALS;
    assert_eq!(energy(&open, &near, &key), energy(&cut, &near, &key));
    assert!(energy(&open, &far, &key) < 0.0);
    assert_eq!(energy(&cut, &far, &key), 0.0);
}

/// `1/2 |x|^2` kJ/mol per atom, with `x` in nm; its energy is not decomposed.
struct Tether(Arc<Topology>);

impl Potential for Tether {
    fn topology(&self) -> &Topology {
        &self.0
    }

    fn compute(
        &self,
        structure: StructureView<'_>,
        workspace: &mut Workspace,
        _: Run<'_>,
    ) -> Result<Energy, EvaluationError> {
        let points = structure.positions().values();
        let energy = points
            .iter()
            .map(|p| 0.5 * (p.x * p.x + p.y * p.y + p.z * p.z))
            .sum();
        let gradient = workspace.begin(points.len());
        for (g, p) in gradient.iter_mut().zip(points) {
            *g = Vector3::new(p.x, p.y, p.z);
        }
        Energy::new(MolarEnergy::from_kj_per_mol(energy))
    }
}

#[test]
fn a_sum_flattens_the_system_components_and_adds_its_parts() {
    let topology = topology();
    let bond = HarmonicBond::new([at(1), at(3)], 1000.0, Length::from_nm(0.1)).unwrap();
    let system = MmSystem::builder(Arc::clone(&topology))
        .with_bonds(vec![bond])
        .with_lennard_jones(
            vec![0.25, 0.3, 0.25, 0.3],
            vec![0.05, 0.2, 0.05, 0.2],
            SigmaMixing::Arithmetic,
        )
        .with_charges(vec![0.1, 0.3, 0.1, -0.5])
        .with_exclusions(vec![[at(1), at(3)]])
        .build()
        .unwrap();
    let mm = Arc::new(MmPotential::new(system));
    let tether = Arc::new(Tether(Arc::clone(&topology)));
    let structure = structure(
        &topology,
        &[
            [-0.06, 0.09, 0.0],
            [0.0, 0.0, 0.0],
            [-0.06, -0.09, 0.02],
            [0.12, 0.0, 0.0],
        ],
    );
    let (mm_label, tether_label) = (
        ComponentKey::new("test.mm").unwrap(),
        ComponentKey::new("test.tether").unwrap(),
    );
    let sum = |prefixed| {
        Sum::builder(Arc::clone(&topology))
            .with_part(mm_label.clone(), Arc::clone(&mm))
            .with_part(tether_label.clone(), Arc::clone(&tether))
            .with_prefixed_components(prefixed)
            .build()
            .unwrap()
    };

    let own = mm.evaluate(structure.as_structure_view()).unwrap();
    let alone = tether.evaluate(structure.as_structure_view()).unwrap();
    for prefixed in [false, true] {
        let sum = sum(prefixed);
        let mut expected = mm
            .component_keys()
            .iter()
            .map(|key| {
                if prefixed {
                    ComponentKey::new(format!("test.mm.{}", key.as_str())).unwrap()
                } else {
                    key.clone()
                }
            })
            .collect::<Vec<_>>();
        assert_eq!(expected.len(), 6);
        expected.push(tether_label.clone());
        assert!(sum.component_keys() == expected.as_slice(), "{prefixed}");

        let evaluation = sum.evaluate(structure.as_structure_view()).unwrap();
        let energy = evaluation.energy();
        for (key, component) in mm.component_keys().iter().zip(&expected) {
            assert_eq!(
                energy.component(component),
                own.energy().component(key),
                "{component:?}"
            );
        }
        assert_eq!(
            energy.component(&tether_label),
            Some(alone.energy().total())
        );
        let total = own.energy().total().as_kj_per_mol() + alone.energy().total().as_kj_per_mol();
        assert!(
            (energy.total().as_kj_per_mol() - total).abs() <= 1e-12 * total.abs(),
            "{} {total}",
            energy.total().as_kj_per_mol()
        );
        let parts = own.gradient().iter().zip(alone.gradient());
        for (g, (a, b)) in evaluation.gradient().iter().zip(parts) {
            for (x, y) in [(g.x, a.x + b.x), (g.y, a.y + b.y), (g.z, a.z + b.z)] {
                assert!((x - y).abs() <= 1e-12 * (1.0 + y.abs()), "{x} {y}");
            }
        }
    }
}
