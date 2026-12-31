//! Component and term keys, energy components, and component evaluations.

use kekule::math::Vector3;
use kekule::topology::AtomIndex;
use kekule::units::{Length, MolarEnergy};
use kekule_potentials::{
    ComponentEvaluation, ComponentKey, Energy, EnergyComponent, EvaluationError,
    EvaluationErrorKind, Potential, PotentialError, PotentialErrorKind, SingularGeometry, Sum,
    TermKey, MAX_KEY_LEN,
};

use crate::support::{key, start, Quadratic, Split};

/// The rejected text of an invalid-key error.
fn rejected(error: &PotentialError) -> &str {
    match error.kind() {
        PotentialErrorKind::InvalidKey { text } => text,
        kind => panic!("not an invalid key: {kind:?}"),
    }
}

const COMPONENTS: [(ComponentKey, &str, &str); 7] = [
    (ComponentKey::BONDS, "bonds", "bonds"),
    (ComponentKey::ANGLES, "angles", "angles"),
    (
        ComponentKey::PROPER_TORSIONS,
        "proper_torsions",
        "proper torsions",
    ),
    (
        ComponentKey::IMPROPER_TORSIONS,
        "improper_torsions",
        "improper torsions",
    ),
    (
        ComponentKey::VAN_DER_WAALS,
        "van_der_waals",
        "van der Waals",
    ),
    (
        ComponentKey::ELECTROSTATICS,
        "electrostatics",
        "electrostatics",
    ),
    (ComponentKey::SOLVATION, "solvation", "solvation"),
];

const TERMS: [(TermKey, &str, &str); 8] = [
    (TermKey::HARMONIC_BOND, "harmonic_bond", "harmonic bond"),
    (TermKey::HARMONIC_ANGLE, "harmonic_angle", "harmonic angle"),
    (TermKey::COSINE_ANGLE, "cosine_angle", "cosine angle"),
    (TermKey::PROPER_TORSION, "proper_torsion", "proper torsion"),
    (
        TermKey::IMPROPER_TORSION,
        "improper_torsion",
        "improper torsion",
    ),
    (TermKey::INVERSION, "inversion", "inversion"),
    (TermKey::NONBONDED_PAIR, "nonbonded_pair", "nonbonded pair"),
    (TermKey::SOLVATION, "solvation", "solvation term"),
];

fn invalid() -> Vec<String> {
    let mut texts = [
        "",
        "bond",
        "Bond",
        "BONDS",
        "electrostatic",
        "torsion",
        "alpb",
        ".",
        "alpb.",
        ".polar",
        "alpb..polar",
        "Alpb.polar",
        "alpb.Polar",
        "1alpb.polar",
        "alpb.1polar",
        "_alpb.polar",
        "alpb._polar",
        "alpb.po-lar",
        "alpb.po lar",
        " alpb.polar",
        "alpb.polar ",
        "alpb.polär",
        "alpb/polar",
    ]
    .map(str::to_owned)
    .to_vec();
    texts.push(format!("a.{}", "b".repeat(MAX_KEY_LEN - 1)));
    texts
}

#[test]
fn namespaced_keys_are_accepted() {
    let longest = format!("a.{}", "b".repeat(MAX_KEY_LEN - 2));
    assert_eq!(longest.len(), MAX_KEY_LEN);
    for text in [
        "alpb.polar",
        "a.b",
        "kekule.mm",
        "x1.y_2.z3_",
        "alpb.born_radius.cache",
        &longest,
    ] {
        let component = ComponentKey::new(text.to_owned()).unwrap();
        assert_eq!(component.as_str(), text);
        assert_eq!(component.as_ref(), text);
        assert_eq!(TermKey::new(text.to_owned()).unwrap().as_str(), text);
    }
}

#[test]
fn bare_typo_uppercase_empty_and_long_keys_are_rejected() {
    for text in invalid() {
        let error = ComponentKey::new(text.clone()).unwrap_err();
        assert_eq!(rejected(&error), text);
        let term = TermKey::new(text.clone()).unwrap_err();
        assert_eq!(rejected(&term), text);
        assert_eq!(text.parse::<ComponentKey>(), Err(error.clone()));
        assert_eq!(ComponentKey::try_from(text.as_str()), Err(error));
        assert_eq!(TermKey::try_from(text.as_str()), Err(term));
    }
    // A bare word is valid only as a well-known key of its own kind.
    assert!(ComponentKey::new("harmonic_bond").is_err());
    assert!(TermKey::new("bonds").is_err());
}

#[test]
fn key_errors_name_the_kind_and_shorten_long_text() {
    let error: PotentialError = ComponentKey::new("Bond").unwrap_err();
    assert_eq!(error.to_string(), "\"Bond\" is not a valid component key.");
    assert_eq!(
        "bond".parse::<TermKey>().unwrap_err().to_string(),
        "\"bond\" is not a valid term key."
    );
    let long = format!("a.{}", "b".repeat(MAX_KEY_LEN));
    let error = ComponentKey::new(long.clone()).unwrap_err();
    assert_eq!(rejected(&error), long);
    assert_eq!(
        error.to_string(),
        format!("\"a.{}…\" is not a valid component key.", "b".repeat(62))
    );
    // Exactly 64 characters are quoted whole, counted as characters.
    let edge = format!("ä{}", "B".repeat(63));
    assert_eq!(
        TermKey::new(edge.clone()).unwrap_err().to_string(),
        format!("\"{edge}\" is not a valid term key.")
    );
    let over = format!("{edge}C");
    assert_eq!(
        TermKey::new(over).unwrap_err().to_string(),
        format!("\"{edge}…\" is not a valid term key.")
    );
}

/// Keys built in constant contexts, as a potential's static key list.
static STATIC_KEYS: [ComponentKey; 3] = [
    ComponentKey::from_static("alpb.polar"),
    ComponentKey::from_static("van_der_waals"),
    ComponentKey::from_static("kekule.mm.bonds"),
];
const WALL: TermKey = TermKey::from_static("test.wall");

#[test]
fn static_keys_are_checked_like_parsed_keys() {
    assert_eq!(STATIC_KEYS[0], key("alpb.polar"));
    assert!(STATIC_KEYS[1] == ComponentKey::VAN_DER_WAALS);
    assert_eq!(STATIC_KEYS[1].to_string(), "van der Waals");
    assert_eq!(STATIC_KEYS[2].as_str(), "kekule.mm.bonds");
    assert_eq!(WALL, TermKey::new("test.wall").unwrap());
    assert!(TermKey::from_static("harmonic_bond") == TermKey::HARMONIC_BOND);
}

#[test]
#[should_panic(expected = "the text is not a valid component key")]
fn static_component_keys_reject_invalid_text() {
    let text = std::hint::black_box("bond");
    let _ = ComponentKey::from_static(text);
}

#[test]
#[should_panic(expected = "the text is not a valid term key")]
fn static_term_keys_reject_invalid_text() {
    let text = std::hint::black_box("Alpb.wall");
    let _ = TermKey::from_static(text);
}

#[test]
fn clones_share_their_text() {
    let parsed: ComponentKey = "alpb.polar".parse().unwrap();
    let clone = parsed.clone();
    assert_eq!(parsed.as_str().as_ptr(), clone.as_str().as_ptr());
    let owned = ComponentKey::new(String::from("alpb.polar")).unwrap();
    assert_eq!(owned.clone().as_str().as_ptr(), owned.as_str().as_ptr());
    assert_eq!(format!("{parsed:?}"), "ComponentKey(\"alpb.polar\")");
}

#[test]
fn well_known_keys_round_trip_and_display_as_phrases() {
    for (constant, text, phrase) in COMPONENTS {
        assert_eq!(constant.as_str(), text);
        assert_eq!(constant.to_string(), phrase);
        assert!(text.parse::<ComponentKey>().unwrap() == constant);
        assert!(ComponentKey::try_from(text).unwrap() == constant);
        assert!(ComponentKey::new(text.to_owned()).unwrap() == constant);
    }
    for (constant, text, phrase) in TERMS {
        assert_eq!(constant.as_str(), text);
        assert_eq!(constant.to_string(), phrase);
        assert!(text.parse::<TermKey>().unwrap() == constant);
        assert!(TermKey::try_from(text).unwrap() == constant);
    }
    assert_eq!(
        format!("{:<16}|", ComponentKey::VAN_DER_WAALS),
        "van der Waals   |"
    );
}

#[test]
fn custom_keys_round_trip_and_display_quoted() {
    let polar = ComponentKey::new("alpb.polar").unwrap();
    assert_eq!(polar.to_string(), "\"alpb.polar\"");
    assert_eq!(polar.as_str().parse::<ComponentKey>().unwrap(), polar);
    let born = TermKey::new("alpb.born_radius").unwrap();
    assert_eq!(born.to_string(), "\"alpb.born_radius\" term");
    assert_eq!(born.as_str().parse::<TermKey>().unwrap(), born);
    // A static key is kept without a copy.
    let text: &'static str = "alpb.nonpolar";
    assert_eq!(
        ComponentKey::new(text).unwrap().as_str().as_ptr(),
        text.as_ptr()
    );
    // Keys order and compare by their text.
    assert!(ComponentKey::new("a.b").unwrap() < ComponentKey::new("a.c").unwrap());
    assert!(ComponentKey::BONDS != polar);
}

#[test]
fn messages_name_custom_keys() {
    let atom = AtomIndex::new(1);
    let error = EvaluationError::invalid_geometry(
        TermKey::new("test.wall").unwrap(),
        vec![atom],
        SingularGeometry::CoincidentAtoms,
    );
    assert_eq!(
        error.kind(),
        &EvaluationErrorKind::InvalidGeometry {
            term: TermKey::new("test.wall").unwrap(),
            atoms: vec![atom],
            kind: SingularGeometry::CoincidentAtoms,
        }
    );
    assert_eq!(
        error.to_string(),
        format!("The \"test.wall\" term of {atom} has coincident atoms.")
    );
    let built_in = EvaluationError::invalid_geometry(
        TermKey::HARMONIC_BOND,
        vec![atom, atom],
        SingularGeometry::CoincidentAtoms,
    );
    assert_eq!(
        built_in.to_string(),
        format!("The harmonic bond of {atom} and {atom} has coincident atoms.")
    );
    let repeated = Energy::from_components([
        EnergyComponent::new(key("test.a"), MolarEnergy::from_kj_per_mol(1.0)),
        EnergyComponent::new(key("test.a"), MolarEnergy::from_kj_per_mol(2.0)),
    ])
    .unwrap_err();
    assert_eq!(
        repeated.kind(),
        &EvaluationErrorKind::DuplicateComponent(key("test.a"))
    );
    assert_eq!(
        repeated.to_string(),
        "The energy decomposition repeats the \"test.a\" component."
    );
    let van_der_waals = Energy::from_components([
        EnergyComponent::new(
            ComponentKey::VAN_DER_WAALS,
            MolarEnergy::from_kj_per_mol(1.0),
        ),
        EnergyComponent::new(
            ComponentKey::VAN_DER_WAALS,
            MolarEnergy::from_kj_per_mol(2.0),
        ),
    ])
    .unwrap_err();
    assert_eq!(
        van_der_waals.to_string(),
        "The energy decomposition repeats the van der Waals component."
    );
    let structure = start();
    let mut liar = Split::new(&structure);
    liar.reported = Some(vec![key("test.a"), key("test.c")]);
    let undeclared = Sum::builder(structure.shared_topology())
        .with_part(key("test.bowl"), Quadratic::new(&structure, 1.0))
        .with_part(ComponentKey::SOLVATION, liar)
        .build()
        .unwrap()
        .energy(structure.as_structure_view())
        .unwrap_err();
    assert_eq!(
        undeclared.kind(),
        &EvaluationErrorKind::UndeclaredComponents {
            part: ComponentKey::SOLVATION
        }
    );
    assert_eq!(
        undeclared.to_string(),
        "The solvation part returned energy components other than the ones it declares."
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
fn energies_decompose_under_open_keys() {
    let energy = Energy::from_components([
        EnergyComponent::new(ComponentKey::BONDS, MolarEnergy::from_kj_per_mol(1.0)),
        EnergyComponent::new(key("alpb.polar"), MolarEnergy::from_kcal_per_mol(1.0)),
    ])
    .unwrap();
    let polar = energy.component(&key("alpb.polar")).unwrap();
    assert!((polar.as_kj_per_mol() - 4.184).abs() < 1e-12);
    assert_eq!(energy.total().as_kj_per_mol(), 1.0 + polar.as_kj_per_mol());
    assert_eq!(energy.component(&ComponentKey::ANGLES), None);
    let first = &energy.components()[0];
    assert!(first.key == ComponentKey::BONDS);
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
        key("alpb.polar"),
        MolarEnergy::from_kcal_per_mol(1.0),
        ones.iter().map(|g| *g * per_angstrom).collect(),
    )
    .unwrap();
    assert_eq!(component.key(), &key("alpb.polar"));
    assert!((component.energy().as_kj_per_mol() - 4.184).abs() < 1e-12);
    for g in component.gradient() {
        let expected = Vector3::new(10.0, 20.0, 30.0);
        assert!((*g - expected).norm() < 1e-12, "{g:?}");
    }

    let new = |e, g| ComponentEvaluation::new(view, ComponentKey::SOLVATION, e, g);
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
