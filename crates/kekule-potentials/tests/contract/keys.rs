//! Component and term keys, energy components, and component evaluations.

use kekule::math::Vector3;
use kekule::units::{
    Quantity, CANONICAL_ENERGY_UNIT, CANONICAL_GRADIENT_UNIT, KILOCALORIE_PER_MOLE,
    KILOJOULE_PER_MOLE_PER_ANGSTROM, NANOMETER,
};
use kekule_potentials::{
    ComponentEvaluation, ComponentKey, Energy, EnergyComponent, EvaluationError, KeyError,
    SingularGeometry, TermKey, MAX_KEY_LEN,
};

use crate::support::{key, start};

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
        assert_eq!(error.text(), text);
        let term = TermKey::new(text.clone()).unwrap_err();
        assert_eq!(term.text(), text);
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
    let error: KeyError = ComponentKey::new("Bond").unwrap_err();
    assert_eq!(error.to_string(), "\"Bond\" is not a valid component key.");
    assert_eq!(
        "bond".parse::<TermKey>().unwrap_err().to_string(),
        "\"bond\" is not a valid term key."
    );
    let long = format!("a.{}", "b".repeat(MAX_KEY_LEN));
    let error = ComponentKey::new(long.clone()).unwrap_err();
    assert_eq!(error.text(), long);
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
    let structure = start();
    let atom = structure.topology().atom_ids()[1];
    let error = EvaluationError::InvalidGeometry {
        term: TermKey::new("test.wall").unwrap(),
        atoms: vec![atom],
        kind: SingularGeometry::CoincidentAtoms,
    };
    assert_eq!(
        error.to_string(),
        format!("The \"test.wall\" term of {atom} has coincident atoms.")
    );
    let built_in = EvaluationError::InvalidGeometry {
        term: TermKey::HARMONIC_BOND,
        atoms: vec![atom, atom],
        kind: SingularGeometry::CoincidentAtoms,
    };
    assert_eq!(
        built_in.to_string(),
        format!("The harmonic bond of {atom} and {atom} has coincident atoms.")
    );
    let repeated = Energy::from_components([
        EnergyComponent::new(key("test.a"), Quantity::new(1.0, CANONICAL_ENERGY_UNIT)),
        EnergyComponent::new(key("test.a"), Quantity::new(2.0, CANONICAL_ENERGY_UNIT)),
    ])
    .unwrap_err();
    assert_eq!(repeated, EvaluationError::DuplicateComponent(key("test.a")));
    assert_eq!(
        repeated.to_string(),
        "The energy decomposition repeats the \"test.a\" component."
    );
    assert_eq!(
        EvaluationError::DuplicateComponent(ComponentKey::VAN_DER_WAALS).to_string(),
        "The energy decomposition repeats the van der Waals component."
    );
    assert_eq!(
        EvaluationError::UndeclaredComponents {
            part: ComponentKey::SOLVATION
        }
        .to_string(),
        "The solvation part returned energy components other than the ones it declares."
    );
}

#[test]
fn energies_decompose_under_open_keys() {
    let energy = Energy::from_components([
        EnergyComponent::new(
            ComponentKey::BONDS,
            Quantity::new(1.0, CANONICAL_ENERGY_UNIT),
        ),
        EnergyComponent::new(key("alpb.polar"), Quantity::new(1.0, KILOCALORIE_PER_MOLE)),
    ])
    .unwrap();
    let polar = energy.component(&key("alpb.polar")).unwrap();
    assert_eq!(polar.unit(), CANONICAL_ENERGY_UNIT);
    assert!((polar.into_value() - 4.184).abs() < 1e-12);
    assert_eq!(energy.total().into_value(), 1.0 + polar.into_value());
    assert_eq!(energy.component(&ComponentKey::ANGLES), None);
    let first = &energy.components()[0];
    assert!(*first.key() == ComponentKey::BONDS);
    assert_eq!(first.energy().into_value(), 1.0);
}

#[test]
fn component_evaluations_are_validated() {
    let structure = start();
    let view = structure.as_structure_view();
    let energy = |value| Quantity::new(value, CANONICAL_ENERGY_UNIT);
    let gradient = |values: Vec<Vector3>| Quantity::new(values, CANONICAL_GRADIENT_UNIT);
    let ones = vec![Vector3::new(1.0, 2.0, 3.0); 3];

    let component = ComponentEvaluation::new(
        view,
        key("alpb.polar"),
        Quantity::new(1.0, KILOCALORIE_PER_MOLE),
        Quantity::new(ones.clone(), KILOJOULE_PER_MOLE_PER_ANGSTROM),
    )
    .unwrap();
    assert_eq!(component.key(), &key("alpb.polar"));
    assert_eq!(component.energy().unit(), CANONICAL_ENERGY_UNIT);
    assert!((component.energy().into_value() - 4.184).abs() < 1e-12);
    assert_eq!(component.gradient().unit(), CANONICAL_GRADIENT_UNIT);
    for g in component.gradient().value() {
        let expected = Vector3::new(10.0, 20.0, 30.0);
        assert!((*g - expected).norm() < 1e-12, "{g:?}");
    }

    let new = |e, g| ComponentEvaluation::new(view, ComponentKey::SOLVATION, e, g);
    assert!(matches!(
        new(Quantity::new(1.0, NANOMETER), gradient(ones.clone())),
        Err(EvaluationError::Unit(_))
    ));
    assert!(matches!(
        new(energy(1.0), Quantity::new(ones.clone(), NANOMETER)),
        Err(EvaluationError::Unit(_))
    ));
    assert_eq!(
        new(energy(f64::NAN), gradient(ones.clone())),
        Err(EvaluationError::NonFiniteEnergy)
    );
    assert!(matches!(
        new(energy(1.0), gradient(ones[..2].to_vec())),
        Err(EvaluationError::GradientCountMismatch(_))
    ));
    let mut infinite = ones;
    infinite[2].y = f64::INFINITY;
    assert_eq!(
        new(energy(1.0), gradient(infinite)),
        Err(EvaluationError::NonFiniteGradient {
            atom: structure.topology().atom_ids()[2]
        })
    );
}
