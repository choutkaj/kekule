use std::collections::BTreeMap;

use super::data;
use super::formula::add_count;
use super::{average_mass, molecular_formula, monoisotopic_mass};
use crate::diagnostics::ChemistryErrorKind;
use kekule_core::molecule::{Atom, AtomRadical, BondOrder, Element, ImplicitHydrogens};
use crate::perception::{Perceived, Perception};

fn element(symbol: &str) -> Element {
    Element::from_symbol(symbol).expect("test element")
}

#[test]
fn hill_order_isotope_order_and_accessors_are_stable() {
    let mut graph = kekule_core::topology::TopologyEditor::new();
    let mut carbon_13_atom = Atom::new(element("C"));
    carbon_13_atom = carbon_13_atom.with_isotope(std::num::NonZeroU16::new(13));
    carbon_13_atom = carbon_13_atom.with_hydrogens(ImplicitHydrogens::Fixed(0));
    let mut carbon_12_atom = carbon_13_atom.clone();
    carbon_12_atom = carbon_12_atom.with_isotope(std::num::NonZeroU16::new(12));
    let carbon_13 = graph
        .add_atom(carbon_13_atom)
        .expect("atom identifier capacity");
    let oxygen = graph
        .add_atom(Atom::new(element("O")).with_hydrogens(ImplicitHydrogens::Fixed(0)))
        .expect("atom identifier capacity");
    let carbon = graph
        .add_atom(Atom::new(element("C")).with_hydrogens(ImplicitHydrogens::Fixed(0)))
        .expect("atom identifier capacity");
    let carbon_12 = graph
        .add_atom(carbon_12_atom)
        .expect("atom identifier capacity");
    graph
        .add_bond(carbon_13, oxygen, BondOrder::Single)
        .expect("first connecting bond");
    graph
        .add_bond(oxygen, carbon, BondOrder::Single)
        .expect("second connecting bond");
    graph
        .add_bond(carbon, carbon_12, BondOrder::Single)
        .expect("third connecting bond");
    let graph = graph.into_unchecked();
    let formula = molecular_formula(Perceived::unchecked(&graph, &Perception::empty(&graph)))
        .expect("formula");

    assert_eq!(formula.to_string(), "C[12C][13C]O");
    assert_eq!(formula.count(element("C")), 3);
    assert_eq!(formula.unlabeled_count(element("C")), 1);
    assert_eq!(formula.isotope_count(element("C"), 13), 1);
    assert_eq!(
        formula.terms().collect::<Vec<_>>(),
        vec![
            (element("C"), None, 1),
            (element("C"), Some(12), 1),
            (element("C"), Some(13), 1),
            (element("O"), None, 1),
        ]
    );
}

#[test]
fn formal_charge_applies_electron_mass_correction() {
    let sodium = crate::test_fixtures::read_smiles("[Na+]").expect("sodium parses");
    let chloride = crate::test_fixtures::read_smiles("[Cl-]").expect("chloride parses");
    let sodium_mass = average_mass(Perceived::unchecked(&sodium, &Perception::empty(&sodium)))
        .expect("sodium mass");
    let chloride_mass = average_mass(Perceived::unchecked(
        &chloride,
        &Perception::empty(&chloride),
    ))
    .expect("chloride mass");
    assert!((sodium_mass - (22.990 - data::ELECTRON_MASS_DA)).abs() < 1.0e-12);
    assert!((chloride_mass - (35.45 + data::ELECTRON_MASS_DA)).abs() < 1.0e-12);
}

#[test]
fn radicals_need_no_mass_correction_beyond_charge() {
    let mut graph = kekule_core::topology::TopologyEditor::new();
    let mut carbon = Atom::new(element("C"));
    carbon = carbon.with_radical(AtomRadical::new(1, Some(2)));
    carbon = carbon.with_hydrogens(ImplicitHydrogens::Fixed(0));
    graph.add_atom(carbon).expect("atom identifier capacity");
    let molecule = graph;
    let molecule = molecule.into_unchecked();
    assert_eq!(
        molecular_formula(Perceived::unchecked(
            &molecule,
            &Perception::empty(&molecule)
        ))
        .expect("formula")
        .to_string(),
        "C"
    );
    assert_eq!(
        monoisotopic_mass(Perceived::unchecked(
            &molecule,
            &Perception::empty(&molecule)
        ))
        .expect("radical mass"),
        12.0
    );
}

#[test]
fn unavailable_weights_and_isotopes_are_structured_errors() {
    let technetium = crate::test_fixtures::read_smiles("[Tc]").expect("technetium parses");
    let error = average_mass(Perceived::unchecked(
        &technetium,
        &Perception::empty(&technetium),
    ))
    .expect_err("technetium has no standard atomic weight");
    assert!(matches!(
        error.kind(),
        ChemistryErrorKind::MissingStandardAtomicWeight {
            element: actual_element,
            ..
        } if *actual_element == element("Tc")
    ));
    let error = monoisotopic_mass(Perceived::unchecked(
        &technetium,
        &Perception::empty(&technetium),
    ))
    .expect_err("technetium has no natural isotope");
    assert!(matches!(
        error.kind(),
        ChemistryErrorKind::MissingNaturalIsotope {
            element: actual_element,
            ..
        } if *actual_element == element("Tc")
    ));

    let technetium_99 =
        crate::test_fixtures::read_smiles("[99Tc]").expect("technetium isotope parses");
    let average = average_mass(Perceived::unchecked(
        &technetium_99,
        &Perception::empty(&technetium_99),
    ))
    .expect("labeled isotope has an AME mass");
    let monoisotopic = monoisotopic_mass(Perceived::unchecked(
        &technetium_99,
        &Perception::empty(&technetium_99),
    ))
    .expect("labeled isotope has an AME mass");
    assert_eq!(average, monoisotopic);
    assert!((average - 98.906_249_681).abs() < 1.0e-12);

    let mut graph = kekule_core::topology::TopologyEditor::new();
    let mut impossible = Atom::new(element("C"));
    impossible = impossible.with_isotope(std::num::NonZeroU16::new(999));
    graph
        .add_atom(impossible)
        .expect("atom identifier capacity");
    let graph = graph.into_unchecked();
    let error = monoisotopic_mass(Perceived::unchecked(&graph, &Perception::empty(&graph)))
        .expect_err("carbon 999 has no AME mass");
    assert!(matches!(
        error.kind(),
        ChemistryErrorKind::UnknownIsotope {
            mass_number: 999,
            ..
        }
    ));
}

#[test]
fn empty_molecule_has_empty_formula_and_zero_masses() {
    let molecule = kekule_core::topology::TopologyEditor::new();
    let molecule = molecule.into_unchecked();
    let formula = molecular_formula(Perceived::unchecked(
        &molecule,
        &Perception::empty(&molecule),
    ))
    .expect("formula");
    assert!(formula.is_empty());
    assert_eq!(formula.to_string(), "");
    assert_eq!(
        average_mass(Perceived::unchecked(
            &molecule,
            &Perception::empty(&molecule)
        ))
        .expect("mass"),
        0.0
    );
    assert_eq!(
        monoisotopic_mass(Perceived::unchecked(
            &molecule,
            &Perception::empty(&molecule)
        ))
        .expect("mass"),
        0.0
    );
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
