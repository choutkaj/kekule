//! EEQ-graph charges. The expected values come from an independent Python
//! implementation of the same rules with the tables of tad-multicharge 0.8.0
//! and tad-mctc 0.11.3; the equations are checked against published charges
//! in the module's unit tests.

use std::error::Error;

use kekule::charges::{self, ChargeError, ChargeModelError, EeqGraph, PartialCharges};
use kekule::molecule::{Atom, BondOrder, Element, MoleculeEditor};
use kekule::perception::PreparationError;
use kekule::smiles;
use kekule::topology::Topology;

fn assign(text: &str) -> Result<PartialCharges, ChargeError> {
    charges::assign(&EeqGraph, smiles::to_topology(text).unwrap())
}

fn values(text: &str) -> Vec<f64> {
    assign(text).unwrap().to_quantity().into_value()
}

fn assert_close(actual: &[f64], expected: &[f64]) {
    assert_eq!(actual.len(), expected.len());
    for (charge, expected) in actual.iter().zip(expected) {
        assert!((charge - expected).abs() < 1e-11, "{actual:?}");
    }
}

fn source(error: &ChargeError) -> &ChargeModelError {
    error.source().unwrap().downcast_ref().unwrap()
}

#[test]
fn charges_are_those_of_the_reference_implementation() {
    #[rustfmt::skip]
    let cases: &[(&str, &[f64])] = &[
        ("[H]O[H]", &[0.337362128251, -0.674724256503, 0.337362128251]),
        ("C([H])([H])([H])C(=O)[O-]", &[-0.290972838639, 0.033562575791, 0.033562575791, 0.033562575791, 0.302746351057, -0.556230619895, -0.556230619895]),
        ("C([H])([H])([H])[N+]([H])([H])[H]", &[0.025282519712, 0.206614803262, 0.206614803262, 0.206614803262, -0.933567442309, 0.429480170937, 0.429480170937, 0.429480170937]),
        ("FC(F)(F)S(=O)(=O)N([H])[H]", &[-0.135332448985, 0.276358059464, -0.135332448985, -0.135332448985, 0.660019769517, -0.276568840234, -0.276568840234, -0.685938583606, 0.354347891023, 0.354347891023]),
        ("C1(=C(C(=C(C(=C1[H])[H])[H])[H])[H])[H]", &[-0.109326769769, -0.109326769769, -0.109326769769, -0.109326769769, -0.109326769769, -0.109326769769, 0.109326769769, 0.109326769769, 0.109326769769, 0.109326769769, 0.109326769769, 0.109326769769]),
        ("Cl[Zn]Cl", &[-0.250439839790, 0.500879679580, -0.250439839790]),
        ("[H]N([H])([H])[Pt](Cl)(Cl)N([H])([H])[H]", &[0.310671936345, -1.018343771341, 0.310671936345, 0.310671936345, 0.602918206477, -0.215131140933, -0.215131140933, -1.018343771341, 0.310671936345, 0.310671936345, 0.310671936345]),
        ("[H][Si](F)(Br)I", &[0.090622457018, 0.238694570246, -0.215462989255, -0.067308141900, -0.046545896109]),
        ("C([H])([H])([H])[Se][As]([H])B(O[H])O[H]", &[-0.268043822903, 0.120388040338, 0.120388040338, 0.120388040338, -0.036915608516, 0.131447897920, 0.059679297981, 0.075379296723, -0.420173782030, 0.258818190921, -0.420173782030, 0.258818190921]),
        ("F[U](F)(F)(F)(F)F", &[-0.151296637801, 0.907779826806, -0.151296637801, -0.151296637801, -0.151296637801, -0.151296637801, -0.151296637801]),
    ];
    for (text, expected) in cases {
        assert_close(&values(text), expected);
    }
}

#[test]
fn every_element_to_lawrencium_is_charged_and_no_other() {
    for number in 1..=103 {
        let element = Element::from_atomic_number(number).unwrap();
        let charges = values(&format!("F[{}]", element.symbol()));
        assert!(charges[0].abs() < 1.0, "element {number}: {charges:?}");
    }
    let error = assign("F[Rf]").unwrap_err();
    assert!(
        matches!(&error, ChargeError::Model { definition: Some(id), .. } if id.index() == 0),
        "{error:?}"
    );
    assert_eq!(
        source(&error).to_string(),
        "Atom 1 has no parameters in the charge model \"kekule.eeq_graph\"."
    );
}

#[test]
fn bond_orders_and_the_place_of_a_formal_charge_do_not_matter() {
    // The two resonance forms of imidazolium, and an acetate whose charge
    // sits on either oxygen.
    let one = "C1(=C(N(C(=[N+]1[H])[H])[H])[H])[H]";
    let two = "C1(=C([N+](=C(N1[H])[H])[H])[H])[H]";
    assert_close(&values(one), &values(two));
    let acetate = values("C([H])([H])([H])C(=O)[O-]");
    assert_close(&values("C([H])([H])([H])C([O-])=O"), &acetate);
    assert!((acetate[5] - acetate[6]).abs() < 1e-12);
    // Nor does it matter whether ammonia's bond to zinc is dative or single.
    let ammine = |order, nitrogen_charge, zinc_charge| {
        let mut editor = MoleculeEditor::new();
        let mut add = |number, charge| {
            let element = Element::from_atomic_number(number).unwrap();
            editor
                .add_atom(Atom::new(element).with_formal_charge(charge))
                .unwrap()
        };
        let nitrogen = add(7, nitrogen_charge);
        let zinc = add(30, zinc_charge);
        let hydrogens = [add(1, 0), add(1, 0), add(1, 0)];
        editor.add_bond(nitrogen, zinc, order).unwrap();
        for hydrogen in hydrogens {
            editor
                .add_bond(nitrogen, hydrogen, BondOrder::Single)
                .unwrap();
        }
        let topology = Topology::from_molecule(editor.finish().unwrap()).unwrap();
        let charges = charges::assign(&EeqGraph, topology).unwrap();
        charges.to_quantity().into_value()
    };
    let dative = ammine(BondOrder::Dative, 0, 2);
    assert_close(&ammine(BondOrder::Single, 1, 1), &dative);
}

#[test]
fn atom_order_does_not_matter() {
    let forward = values("FC(Cl)(Br)C(=O)O[H]");
    let backward = values("[H]OC(=O)C(Br)(Cl)F");
    // F C Cl Br C O O H against H O C O C Br Cl F.
    let reordered = [7, 4, 6, 5, 2, 3, 1, 0].map(|index| backward[index]);
    assert_close(&reordered, &forward);
}

#[test]
fn instances_share_their_definitions_charges_and_sum_to_their_formal_charges() {
    let charges = assign("[H]O[H].[H]O[H].[Na+].[Cl-]").unwrap();
    let all = charges.charges().into_value();
    assert_eq!(all[..3], all[3..6]);
    assert_eq!(all[6..], [1.0, -1.0]);
    assert_eq!(charges.origins().len(), 4);
    assert_eq!(charges.origins()[3].model().as_str(), "kekule.eeq_graph");
}

#[test]
fn hydrogens_must_be_atoms() {
    let error = assign("CO").unwrap_err();
    assert!(matches!(
        source(&error),
        ChargeModelError::Preparation(error)
            if matches!(&**error, PreparationError::ImplicitHydrogens(atoms) if atoms.len() == 2)
    ));
    assert_eq!(
        source(&error).to_string(),
        "Atoms 0 and 1 have implicit hydrogens. Add them as explicit atoms."
    );
}

/// A 6 x 6 x 6 block of the rock-salt lattice of iron oxide, where solving
/// the equations regardless would give charges above 100 e.
#[test]
fn a_cluster_without_equilibrium_charges_fails() {
    const EDGE: usize = 6;
    let mut editor = MoleculeEditor::new();
    let [iron, oxygen] = [26, 8].map(|number| Element::from_atomic_number(number).unwrap());
    let mut atoms = Vec::new();
    for index in 0..EDGE.pow(3) {
        let cell = [index / (EDGE * EDGE), index / EDGE % EDGE, index % EDGE];
        let odd = cell.iter().sum::<usize>() % 2 == 1;
        let atom = Atom::new(if odd { iron } else { oxygen });
        atoms.push(editor.add_atom(atom).unwrap());
        for (step, coordinate) in [EDGE * EDGE, EDGE, 1].into_iter().zip(cell) {
            if coordinate > 0 {
                editor
                    .add_bond(atoms[index - step], atoms[index], BondOrder::Single)
                    .unwrap();
            }
        }
    }
    let topology = Topology::from_molecule(editor.finish().unwrap()).unwrap();
    let error = charges::assign(&EeqGraph, topology).unwrap_err();
    assert_eq!(source(&error), &ChargeModelError::NoMinimum);
    assert_eq!(
        source(&error).to_string(),
        "The molecule has no equilibrium charges."
    );
}
