use std::collections::BTreeMap;

use super::average_mass;
use super::data;
use super::formula::add_count;
use crate::diagnostics::ChemistryErrorKind;
use crate::perception::Perception;
use kekule_core::molecule::Element;

fn element(symbol: &str) -> Element {
    Element::from_symbol(symbol).expect("test element")
}

#[test]
fn formal_charge_applies_electron_mass_correction() {
    let sodium = crate::test_fixtures::read_smiles("[Na+]").expect("sodium parses");
    let chloride = crate::test_fixtures::read_smiles("[Cl-]").expect("chloride parses");
    let sodium_mass = average_mass(&sodium, &Perception::empty(&sodium)).expect("sodium mass");
    let chloride_mass =
        average_mass(&chloride, &Perception::empty(&chloride)).expect("chloride mass");
    assert!((sodium_mass - (22.990 - data::ELECTRON_MASS_DA)).abs() < 1.0e-12);
    assert!((chloride_mass - (35.45 + data::ELECTRON_MASS_DA)).abs() < 1.0e-12);
}

#[test]
fn formula_count_overflow_is_checked() {
    let mut counts = BTreeMap::from([((element("H"), None), u64::MAX)]);
    let error = add_count(&mut counts, element("H"), None, 1).expect_err("the count overflows");
    assert_eq!(
        error.kind(),
        &ChemistryErrorKind::CountOverflow {
            element: element("H"),
            mass_number: None,
        }
    );
    assert_eq!(error.to_string(), "The formula count of H is too large.");
}
