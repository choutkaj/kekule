//! Component and term names, energy components, and component evaluations.

use kekule::math::Vector3;
use kekule::topology::AtomIndex;
use kekule::units::{Length, MolarEnergy};
use kekule_potentials::names::{components, terms};
use kekule_potentials::{
    ComponentEvaluation, Energy, EnergyComponent, EvaluationError, EvaluationErrorKind, Potential,
    SingularGeometry, Sum,
};

use crate::support::{start, Quadratic, Split};

#[test]
fn well_known_names_are_their_texts() {
    let components = [
        (components::BONDS, "bonds"),
        (components::ANGLES, "angles"),
        (components::PROPER_TORSIONS, "proper_torsions"),
        (components::IMPROPER_TORSIONS, "improper_torsions"),
        (components::VAN_DER_WAALS, "van_der_waals"),
        (components::ELECTROSTATICS, "electrostatics"),
        (components::SOLVATION, "solvation"),
    ];
    for (constant, text) in components {
        assert_eq!(constant, text);
    }
    let terms = [
        (terms::HARMONIC_BOND, "harmonic_bond"),
        (terms::HARMONIC_ANGLE, "harmonic_angle"),
        (terms::COSINE_ANGLE, "cosine_angle"),
        (terms::PROPER_TORSION, "proper_torsion"),
        (terms::IMPROPER_TORSION, "improper_torsion"),
        (terms::INVERSION, "inversion"),
        (terms::NONBONDED_PAIR, "nonbonded_pair"),
        (terms::SOLVATION, "solvation"),
    ];
    for (constant, text) in terms {
        assert_eq!(constant, text);
    }
}

#[test]
fn messages_quote_component_and_term_names() {
    let atom = AtomIndex::new(1);
    let error = EvaluationError::invalid_geometry(
        "test.wall",
        vec![atom],
        SingularGeometry::CoincidentAtoms,
    );
    assert_eq!(
        error.kind(),
        &EvaluationErrorKind::InvalidGeometry {
            term: "test.wall",
            atoms: vec![atom],
            kind: SingularGeometry::CoincidentAtoms,
        }
    );
    assert_eq!(
        error.to_string(),
        format!("The \"test.wall\" term of {atom} has coincident atoms.")
    );
    let built_in = EvaluationError::invalid_geometry(
        terms::HARMONIC_BOND,
        vec![atom, atom],
        SingularGeometry::CoincidentAtoms,
    );
    assert_eq!(
        built_in.to_string(),
        format!("The \"harmonic_bond\" term of {atom} and {atom} has coincident atoms.")
    );
    let repeated = Energy::from_components([
        EnergyComponent::new("test.a", MolarEnergy::from_kj_per_mol(1.0)),
        EnergyComponent::new("test.a", MolarEnergy::from_kj_per_mol(2.0)),
    ])
    .unwrap_err();
    assert_eq!(
        repeated.kind(),
        &EvaluationErrorKind::DuplicateComponent("test.a")
    );
    assert_eq!(
        repeated.to_string(),
        "The energy decomposition repeats the \"test.a\" component."
    );
    let van_der_waals = Energy::from_components([
        EnergyComponent::new(components::VAN_DER_WAALS, MolarEnergy::from_kj_per_mol(1.0)),
        EnergyComponent::new(components::VAN_DER_WAALS, MolarEnergy::from_kj_per_mol(2.0)),
    ])
    .unwrap_err();
    assert_eq!(
        van_der_waals.to_string(),
        "The energy decomposition repeats the \"van_der_waals\" component."
    );
    let structure = start();
    let mut liar = Split::new(&structure);
    liar.reported = Some(vec!["test.a", "test.c"]);
    let undeclared = Sum::builder(structure.shared_topology())
        .with_part("test.bowl", Quadratic::new(&structure, 1.0))
        .with_part(components::SOLVATION, liar)
        .build()
        .unwrap()
        .energy(structure.as_structure_view())
        .unwrap_err();
    assert_eq!(
        undeclared.kind(),
        &EvaluationErrorKind::UndeclaredComponents {
            part: components::SOLVATION
        }
    );
    assert_eq!(
        undeclared.to_string(),
        "The \"solvation\" part returned energy components other than the ones it declares."
    );
}

#[test]
fn backend_failures_keep_their_cause_as_the_source() {
    let cause = std::io::Error::other("model server unavailable");
    let error = EvaluationError::backend(cause);
    assert_eq!(error.kind(), &EvaluationErrorKind::Backend);
    assert_eq!(error.to_string(), "The potential backend failed.");
    let source = std::error::Error::source(&error).unwrap();
    assert_eq!(source.to_string(), "model server unavailable");
    assert!(source.downcast_ref::<std::io::Error>().is_some());
    assert_eq!(
        error,
        EvaluationError::backend(std::io::Error::other("model server unavailable"))
    );
    // Errors compare by kind and message; backend causes differ in their
    // sources.
    let timeout = EvaluationError::backend(std::io::Error::other("timeout"));
    assert_ne!(
        std::error::Error::source(&timeout).unwrap().to_string(),
        source.to_string()
    );
}

#[test]
fn energies_decompose_under_open_names() {
    let energy = Energy::from_components([
        EnergyComponent::new(components::BONDS, MolarEnergy::from_kj_per_mol(1.0)),
        EnergyComponent::new("alpb.polar", MolarEnergy::from_kcal_per_mol(1.0)),
    ])
    .unwrap();
    let polar = energy.component("alpb.polar").unwrap();
    assert!((polar.as_kj_per_mol() - 4.184).abs() < 1e-12);
    assert_eq!(energy.total().as_kj_per_mol(), 1.0 + polar.as_kj_per_mol());
    assert_eq!(energy.component(components::ANGLES), None);
    let first = &energy.components()[0];
    assert_eq!(first.name, components::BONDS);
    assert_eq!(first.energy.as_kj_per_mol(), 1.0);
}

#[test]
fn component_evaluations_are_validated() {
    let structure = start();
    let view = structure.as_structure_view();
    let energy = MolarEnergy::from_kj_per_mol;
    let gradient = |values: Vec<Vector3>| values;
    let ones = vec![Vector3::new(1.0, 2.0, 3.0); 3];

    // A gradient in kJ/(mol A), converted to kJ/(mol nm) by the caller.
    let per_angstrom = Length::from_nm(1.0).as_angstrom();
    let component = ComponentEvaluation::new(
        view,
        "alpb.polar",
        MolarEnergy::from_kcal_per_mol(1.0),
        ones.iter().map(|g| *g * per_angstrom).collect(),
    )
    .unwrap();
    assert_eq!(component.name(), "alpb.polar");
    assert!((component.energy().as_kj_per_mol() - 4.184).abs() < 1e-12);
    for g in component.gradient() {
        let expected = Vector3::new(10.0, 20.0, 30.0);
        assert!((*g - expected).norm() < 1e-12, "{g:?}");
    }

    let new = |e, g| ComponentEvaluation::new(view, components::SOLVATION, e, g);
    let kind = |result: Result<ComponentEvaluation, EvaluationError>| {
        result.map_err(|error| error.kind().clone())
    };
    assert_eq!(
        kind(new(energy(f64::NAN), gradient(ones.clone()))),
        Err(EvaluationErrorKind::NonFiniteEnergy)
    );
    assert!(matches!(
        kind(new(energy(1.0), gradient(ones[..2].to_vec()))),
        Err(EvaluationErrorKind::LengthMismatch(_))
    ));
    let mut infinite = ones;
    infinite[2].y = f64::INFINITY;
    assert_eq!(
        kind(new(energy(1.0), gradient(infinite))),
        Err(EvaluationErrorKind::NonFiniteGradient {
            atom: AtomIndex::new(2)
        })
    );
}
