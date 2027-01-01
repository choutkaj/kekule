//! Bond orders, formal charges and hydrogen counts perceived from
//! coordinates.

use kekule_chem::bond_orders::{
    assign_bond_orders_with, assign_listed_bond_orders, assign_listed_bond_orders_with,
    infer_bond_orders_with, BondOrderIssue, BondOrderOptions, HydrogenCompleteness,
};
use kekule_chem::diagnostics::ChemistryErrorKind;
use kekule_chem::perception::Perception;
use kekule_core::diagnostics::Severity;
use kekule_core::math::Point3;
use kekule_core::molecule::{BondOrder, Element, ImplicitHydrogens};
use kekule_core::structure::Structure;
use kekule_core::topology::AtomIndex;
use kekule_core::topology::Rewrite;
use kekule_core::topology::Topology;
use kekule_io::pdb;
use kekule_io::xyz::{self, XyzRead, XyzReadOptions};

use crate::support::{self, issue_messages, read_smiles, CoordinateCase};

/// The note of a frame read without bond order perception.
const ORDERS_UNKNOWN: &str = "The XYZ file states no bond orders or charges. Bonds are read as \
                              single or dative, and atoms as neutral.";

/// The note of a frame whose bond orders are perceived.
const ORDERS_PERCEIVED: &str =
    "The XYZ file states no bond orders or charges. They are perceived from the coordinates.";

fn cases() -> Vec<CoordinateCase> {
    support::coordinate_cases()
}

/// The molecules of at most forty atoms, for the tests that assign each
/// several times.
fn small_cases() -> Vec<CoordinateCase> {
    let mut cases = cases();
    cases.retain(|case| case.atoms.len() <= 40);
    cases
}

fn case(name: &str) -> CoordinateCase {
    support::coordinate_case(name)
}

fn frame(atoms: &[(&str, [f64; 3])]) -> String {
    support::xyz_frame(atoms)
}

fn canonical(molecule: &Topology) -> String {
    support::stated_hydrogen_smiles(molecule)
}

fn canonical_smiles(source: &str) -> String {
    canonical(&read_smiles(source).unwrap())
}

/// The canonical SMILES of several molecules, as [`molecules`] joins them.
fn canonical_set(sources: &[&str]) -> String {
    let mut parts = sources
        .iter()
        .map(|source| canonical_smiles(source))
        .collect::<Vec<_>>();
    parts.sort();
    parts.join(".")
}

fn perceiving(options: BondOrderOptions) -> XyzReadOptions {
    XyzReadOptions {
        bond_orders: Some(options),
        ..XyzReadOptions::default()
    }
}

fn interpret(text: &str, options: XyzReadOptions) -> XyzRead {
    xyz::read_record_with(text, &options).unwrap()
}

/// The canonical SMILES of the molecules of a frame, sorted and joined by
/// dots.
fn perceived(text: &str, options: BondOrderOptions) -> String {
    let structure = interpret(text, perceiving(options)).structure;
    molecules(&structure)
}

fn molecules(structure: &Structure) -> String {
    let topology = structure.topology();
    let mut parts = topology
        .molecules()
        .map(|molecule| canonical(&molecule.to_topology().0))
        .collect::<Vec<_>>();
    parts.sort();
    parts.join(".")
}

/// The first molecule of `topology`, copied out.
fn first_molecule(topology: &Topology) -> Topology {
    topology.molecule(0).unwrap().to_topology().0
}

fn index(row: usize) -> AtomIndex {
    AtomIndex::new(u32::try_from(row).unwrap())
}

/// A displacement of at most `size` along each axis, the same for the same
/// `seed`.
fn jitter(seed: usize, size: f64) -> [f64; 3] {
    let mut state = (seed as u64)
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        ((state >> 11) as f64 / (1_u64 << 53) as f64 * 2.0 - 1.0) * size
    };
    [next(), next(), next()]
}

#[test]
fn molecules_with_their_hydrogens_read_as_drawn() {
    let mut wrong = Vec::new();
    for case in cases() {
        let found = perceived(&case.with_hydrogens(), BondOrderOptions::default());
        let expected = canonical_smiles(&case.drawn);
        if found != expected {
            wrong.push(format!("{}: {found}, not {expected}", case.name));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

#[test]
fn heavy_atoms_alone_read_as_the_neutral_form() {
    let mut wrong = Vec::new();
    for case in cases() {
        let found = perceived(&case.without_hydrogens(), BondOrderOptions::default());
        let expected = canonical_smiles(&case.heavy);
        if found != expected {
            wrong.push(format!("{}: {found}, not {expected}", case.name));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

#[test]
fn coordinate_errors_of_a_few_hundredths_of_an_angstrom_change_nothing_with_hydrogens() {
    let mut wrong = Vec::new();
    for mut case in cases() {
        for (atom, (_, position)) in case.atoms.iter_mut().enumerate() {
            let shift = jitter(atom + 17 * case.name.len(), 0.03);
            for axis in 0..3 {
                position[axis] += shift[axis];
            }
        }
        let found = perceived(&case.with_hydrogens(), BondOrderOptions::default());
        let expected = canonical_smiles(&case.drawn);
        if found != expected {
            wrong.push(format!("{}: {found}, not {expected}", case.name));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

#[test]
fn the_result_does_not_depend_on_atom_order_or_orientation() {
    for case in small_cases() {
        // Reversed atom order, rotated about two axes and moved.
        let (sin, cos) = 0.7_f64.sin_cos();
        let mut moved = CoordinateCase {
            name: case.name.clone(),
            drawn: case.drawn.clone(),
            heavy: case.heavy.clone(),
            atoms: case.atoms.iter().rev().cloned().collect(),
        };
        for (_, [x, y, z]) in &mut moved.atoms {
            let (a, b) = (*x * cos - *y * sin, *x * sin + *y * cos);
            let (c, d) = (b * cos - *z * sin, b * sin + *z * cos);
            (*x, *y, *z) = (a + 3.0, c - 11.0, d + 0.5);
        }
        for text in [
            (case.with_hydrogens(), moved.with_hydrogens()),
            (case.without_hydrogens(), moved.without_hydrogens()),
        ] {
            assert_eq!(
                perceived(&text.0, BondOrderOptions::default()),
                perceived(&text.1, BondOrderOptions::default()),
                "{}",
                case.name
            );
        }
    }
}

#[test]
fn assignment_is_deterministic_and_every_assigned_atom_has_a_valence() {
    for case in small_cases() {
        for text in [case.with_hydrogens(), case.without_hydrogens()] {
            let report = interpret(&text, perceiving(BondOrderOptions::default()));
            let structure = &report.structure;
            let again = interpret(&text, perceiving(BondOrderOptions::default()));
            // Each read builds its own structure, so the reports and the
            // topologies are compared.
            assert_eq!(
                (
                    report.frame,
                    &report.comment,
                    &report.inferred_bonds,
                    &report.bond_orders,
                    &report.issues,
                    report.structure.topology()
                ),
                (
                    again.frame,
                    &again.comment,
                    &again.inferred_bonds,
                    &again.bond_orders,
                    &again.issues,
                    again.structure.topology()
                ),
                "{}",
                case.name
            );
            let assignment = report.bond_orders.unwrap();
            assert_eq!(assignment.unresolved_atoms().count(), 0, "{}", case.name);
            assert!(assignment.penalty.is_finite(), "{}", case.name);
            // The valence model accepts what was assigned.
            Perception::perceive(structure.topology()).unwrap_or_else(|error| {
                panic!("{}: {error}", case.name);
            });
        }
    }
}

#[test]
fn a_frame_is_read_single_bonded_unless_perception_is_asked_for() {
    let benzene = case("benzene").with_hydrogens();
    let report = interpret(&benzene, Default::default());
    assert!(report
        .inferred_bonds
        .iter()
        .all(|bond| bond.order == BondOrder::Single));
    assert_eq!(issue_messages(&report.issues), [ORDERS_UNKNOWN]);
    assert_eq!(report.issues[0].severity(), Severity::Note);
    assert!(report.bond_orders.is_none());

    let report = interpret(&benzene, perceiving(BondOrderOptions::default()));
    let structure = &report.structure;
    assert_eq!(molecules(structure), canonical_smiles("c1ccccc1"));
    assert_eq!(issue_messages(&report.issues), [ORDERS_PERCEIVED]);
    assert_eq!(report.issues[0].severity(), Severity::Note);
    assert_eq!(
        report.issues[0].to_string(),
        "The XYZ file states no bond orders or charges. They are perceived from the coordinates."
    );
    let assignment = report.bond_orders.unwrap();
    assert_eq!(assignment.hydrogens, HydrogenCompleteness::Complete);
    // Six carbons; hydrogens keep their state.
    assert_eq!(assignment.atoms.len(), 6);
    assert!(assignment
        .atoms
        .iter()
        .all(|atom| atom.element == Element::C
            && atom.formal_charge == 0
            && atom.implicit_hydrogens == 0
            && atom.neighbors == 3
            && atom.pyramidality.unwrap() < 0.05));
    // Six ring bonds, three of them double, and six bonds to hydrogen.
    assert_eq!(assignment.bonds.len(), 12);
    let double = assignment
        .bonds
        .iter()
        .filter(|bond| bond.order == BondOrder::Double)
        .collect::<Vec<_>>();
    assert_eq!(double.len(), 3);
    for bond in double {
        let length = bond.length.as_angstrom();
        assert!((1.35..1.45).contains(&length), "{length}");
    }
    assert!(assignment.coordination_bonds.is_empty());
    assert!(assignment.alternatives.is_empty());
    assert_eq!(assignment.assigned_charge(), 0);
    // The report's bonds carry the perceived orders.
    assert_eq!(
        report
            .inferred_bonds
            .iter()
            .filter(|bond| bond.order == BondOrder::Double)
            .count(),
        3
    );
}

#[test]
fn hydrogens_are_detected_as_complete_polar_or_missing() {
    let acetamide = case("acetamide");
    let options = BondOrderOptions::default();
    let read = |text: &str| {
        let report = interpret(text, perceiving(options));
        let structure = &report.structure;
        (molecules(structure), report.bond_orders.unwrap().hydrogens)
    };
    let expected = canonical_smiles("CC(N)=O");
    assert_eq!(
        read(&acetamide.with_hydrogens()),
        (expected.clone(), HydrogenCompleteness::Complete)
    );
    assert_eq!(
        read(&acetamide.without_hydrogens()),
        (expected.clone(), HydrogenCompleteness::Missing)
    );
    // The hydrogens of the nitrogen alone, as a united-atom model has them:
    // those bonded to a carbon are dropped.
    let carbons = acetamide
        .atoms
        .iter()
        .filter(|(element, _)| element == "C")
        .map(|(_, position)| *position)
        .collect::<Vec<_>>();
    let on_carbon = |position: &[f64; 3]| {
        carbons.iter().any(|carbon| {
            let squared = (0..3)
                .map(|axis| (carbon[axis] - position[axis]).powi(2))
                .sum::<f64>();
            squared < 1.2 * 1.2
        })
    };
    let polar = frame(
        &acetamide
            .atoms
            .iter()
            .filter(|(element, position)| element != "H" || !on_carbon(position))
            .map(|(element, position)| (element.as_str(), *position))
            .collect::<Vec<_>>(),
    );
    assert_eq!(read(&polar), (expected, HydrogenCompleteness::PolarOnly));
}

/// A planar methyl: a carbon with three hydrogens.
const PLANAR_METHYL: &str =
    "4\n\nC 0.0 0.0 0.0\nH 1.08 0.0 0.0\nH -0.54 0.935 0.0\nH -0.54 -0.935 0.0\n";

/// A methane that lacks one hydrogen.
const METHANE_LESS_ONE: &str =
    "4\n\nC 0.0 0.0 0.0\nH 0.63 0.63 0.63\nH -0.63 -0.63 0.63\nH -0.63 0.63 -0.63\n";

/// A carbon with one hydrogen.
const METHYLIDYNE: &str = "2\n\nC 0.0 0.0 0.0\nH 1.09 0.0 0.0\n";

#[test]
fn no_radical_is_invented() {
    let complete = BondOrderOptions {
        hydrogens: HydrogenCompleteness::Complete,
        ..BondOrderOptions::default()
    };
    let carbon = |structure: &Structure| {
        let topology = structure.topology();
        let molecule = first_molecule(topology);
        let (_, atom) = molecule.atoms().next().unwrap();
        assert_eq!(atom.element(), Element::C);
        (atom.radical(), atom.formal_charge(), atom.hydrogens())
    };

    // With its hydrogens stated complete, a carbon with three is an ion,
    // and the ion of the other sign is the reported alternative.
    for text in [PLANAR_METHYL, METHANE_LESS_ONE] {
        let report = interpret(text, perceiving(complete));
        let structure = &report.structure;
        let (radical, charge, hydrogens) = carbon(structure);
        assert_eq!(radical, None);
        assert_eq!(charge.abs(), 1);
        assert_eq!(hydrogens, ImplicitHydrogens::Fixed(0));
        let assignment = report.bond_orders.unwrap();
        assert_eq!(assignment.unresolved_atoms().count(), 0);
        assert_eq!(assignment.alternatives.len(), 1);
        assert_eq!(assignment.alternatives[0].atoms[0].formal_charge, -charge);
        // A neutral molecule is then no assignment.
        let report = interpret(
            text,
            perceiving(BondOrderOptions {
                total_charge: Some(0),
                ..complete
            }),
        );
        assert_eq!(
            report.issues[1].message(),
            format!("No assignment has a total charge of 0. The result has {charge}.")
        );
        assert_eq!(report.issues[1].severity(), Severity::Warning);
    }

    // A carbon with one hydrogen has no valence at any charge, and is
    // reported without one.
    let report = interpret(METHYLIDYNE, perceiving(complete));
    let structure = &report.structure;
    assert_eq!(
        issue_messages(&report.issues),
        [
            ORDERS_PERCEIVED,
            "Atom 1 (C) has no valence its element allows. Check its bonds and hydrogens.",
        ]
    );
    assert_eq!(report.issues[1].severity(), Severity::Warning);
    assert_eq!(report.issues[1].atoms(), [index(0)]);
    assert_eq!(
        report.issues[1].to_string(),
        "Atom 1 (C) has no valence its element allows. Check its bonds and hydrogens."
    );
    assert_eq!(carbon(structure), (None, 0, ImplicitHydrogens::Fixed(0)));
}

#[test]
fn hydrogens_that_do_not_account_for_the_geometry_are_read_as_incomplete() {
    // Left to decide, a pyramidal carbon with three hydrogens lacks one.
    for text in [METHANE_LESS_ONE, METHYLIDYNE] {
        let report = interpret(text, perceiving(BondOrderOptions::default()));
        let structure = &report.structure;
        assert_eq!(
            issue_messages(&report.issues),
            [
                ORDERS_PERCEIVED,
                "The hydrogen atoms do not account for the geometry. Atoms took implicit \
                 hydrogens.",
            ]
        );
        assert_eq!(report.issues[1].severity(), Severity::Warning);
        assert_eq!(
            report.bond_orders.unwrap().hydrogens,
            HydrogenCompleteness::Incomplete
        );
        assert_eq!(molecules(structure), canonical_smiles("C"));
    }
    assert_eq!(
        BondOrderIssue::<AtomIndex>::HydrogensIncomplete.to_string(),
        "The hydrogen atoms do not account for the geometry. Atoms took implicit hydrogens."
    );

    // A planar one is the cation its geometry says, and a molecule with
    // every hydrogen stays as it is.
    let report = interpret(PLANAR_METHYL, perceiving(BondOrderOptions::default()));
    assert_eq!(
        report.bond_orders.unwrap().hydrogens,
        HydrogenCompleteness::Complete
    );

    // An ethanol that lacks a hydrogen of its methyl is still ethanol.
    let ethanol = [
        ("C", [-0.887, 0.175, -0.012]),
        ("C", [0.461, -0.516, -0.047]),
        ("O", [1.443, 0.324, 0.546]),
        ("H", [-1.688, -0.524, -0.288]),
        ("H", [-1.076, 0.571, 0.994]),
        ("H", [-0.892, 1.017, -0.713]),
        ("H", [0.422, -1.459, 0.512]),
        ("H", [0.716, -0.748, -1.090]),
        ("H", [1.487, 1.118, 0.004]),
    ];
    let partial = ethanol
        .iter()
        .enumerate()
        .filter(|(row, _)| *row != 4)
        .map(|(_, atom)| *atom)
        .collect::<Vec<_>>();
    assert_eq!(
        perceived(&frame(&ethanol), BondOrderOptions::default()),
        canonical_smiles("CCO")
    );
    let report = interpret(&frame(&partial), perceiving(BondOrderOptions::default()));
    let structure = &report.structure;
    assert_eq!(molecules(structure), canonical_smiles("CCO"));
    assert_eq!(
        report.bond_orders.unwrap().hydrogens,
        HydrogenCompleteness::Incomplete
    );
}

#[test]
fn a_total_charge_chooses_the_protonation_state() {
    let glycine = case("glycine_zwitterion").without_hydrogens();
    let charged = |total: i32| {
        perceived(
            &glycine,
            BondOrderOptions {
                total_charge: Some(total),
                ..BondOrderOptions::default()
            },
        )
    };
    assert_eq!(charged(0), canonical_smiles("NCC(=O)O"));
    assert_eq!(charged(-1), canonical_smiles("NCC(=O)[O-]"));
    assert_eq!(charged(1), canonical_smiles("[NH3+]CC(=O)O"));

    // A charge no assignment has is reported, and the result is the free one.
    let water = "3\n\nO 0.000 0.000 0.000\nH 0.957 0.000 0.000\nH -0.240 0.927 0.000\n";
    let report = interpret(
        water,
        perceiving(BondOrderOptions {
            total_charge: Some(3),
            ..BondOrderOptions::default()
        }),
    );
    let structure = &report.structure;
    assert_eq!(molecules(structure), canonical_smiles("O"));
    let unreachable = "No assignment has a total charge of 3. The result has 0.";
    assert_eq!(report.issues[1].message(), unreachable);

    // An atom that is not assigned keeps its charge, so a frame of one
    // metal atom reaches no total but zero.
    for (requested, reached) in [(0, true), (1, false)] {
        let report = interpret(
            "1\n\nNa 0.0 0.0 0.0\n",
            perceiving(BondOrderOptions {
                total_charge: Some(requested),
                ..BondOrderOptions::default()
            }),
        );
        let unreachable = support::has_issue(&report.issues, "No assignment has a total charge");
        assert_eq!(unreachable, !reached, "{requested}");
    }
    assert_eq!(
        BondOrderIssue::<AtomIndex>::TotalChargeUnreachable {
            requested: 3,
            assigned: 0,
        }
        .to_string(),
        unreachable
    );
}

#[test]
fn a_total_charge_is_shared_among_the_molecules_of_a_frame() {
    // Acetic acid and methylamine, far apart, without hydrogens.
    let acid = case("acetic_acid");
    let mut atoms = acid
        .atoms
        .iter()
        .filter(|(element, _)| element != "H")
        .map(|(element, position)| (element.as_str(), *position))
        .collect::<Vec<_>>();
    atoms.push(("C", [20.0, 0.0, 0.0]));
    atoms.push(("N", [21.47, 0.0, 0.0]));
    let text = frame(&atoms);
    assert_eq!(
        perceived(&text, BondOrderOptions::default()),
        canonical_set(&["CC(=O)O", "CN"])
    );
    assert_eq!(
        perceived(
            &text,
            BondOrderOptions {
                total_charge: Some(-1),
                ..BondOrderOptions::default()
            }
        ),
        canonical_set(&["CC(=O)[O-]", "CN"])
    );
    assert_eq!(
        perceived(
            &text,
            BondOrderOptions {
                total_charge: Some(1),
                ..BondOrderOptions::default()
            }
        ),
        canonical_set(&["CC(=O)O", "C[NH3+]"])
    );
}

#[test]
fn a_tautomer_that_fits_as_well_is_reported_as_an_alternative() {
    // A carboxylic acid drawn with equal C-O lengths: either oxygen may hold
    // the hydrogen.
    let text = frame(&[
        ("C", [-1.50, 0.0, 0.0]),
        ("C", [0.0, 0.0, 0.0]),
        ("O", [0.63, 1.09, 0.0]),
        ("O", [0.63, -1.09, 0.0]),
    ]);
    let report = interpret(&text, perceiving(BondOrderOptions::default()));
    let structure = &report.structure;
    assert_eq!(molecules(structure), canonical_smiles("CC(=O)O"));
    let assignment = report.bond_orders.unwrap();
    let alternative = &assignment.alternatives[0];
    assert!(alternative.penalty < 1.0e-9);
    // The two oxygens trade their hydrogen, and the two bonds their order.
    let mut oxygens = alternative
        .atoms
        .iter()
        .map(|atom| (atom.atom, atom.implicit_hydrogens))
        .collect::<Vec<_>>();
    oxygens.sort();
    let chosen = |atom: AtomIndex| {
        assignment
            .atoms
            .iter()
            .find(|assigned| assigned.atom == atom)
            .unwrap()
            .implicit_hydrogens
    };
    assert_eq!(oxygens.len(), 2);
    for (atom, hydrogens) in oxygens {
        assert_eq!(hydrogens, 1 - chosen(atom));
    }
    assert_eq!(alternative.bonds.len(), 2);
    let ambiguous = support::issue_containing(
        &report.issues,
        "nearly as plausible as the perceived bond orders",
    );
    // Every alternative within the margin counts.
    let margin = BondOrderOptions::default().ambiguity_margin;
    let close = (assignment.alternatives.iter())
        .filter(|alternative| alternative.penalty <= margin)
        .count();
    let expected = match close {
        1 => "1 other assignment is nearly as plausible as the perceived bond orders.".to_owned(),
        alternatives => format!(
            "{alternatives} other assignments are nearly as plausible as the perceived bond \
             orders."
        ),
    };
    assert_eq!(ambiguous.message(), expected);
    assert_eq!(ambiguous.severity(), Severity::Warning);

    // No margin, no alternatives.
    let report = interpret(
        &text,
        perceiving(BondOrderOptions {
            ambiguity_margin: 0.0,
            ..BondOrderOptions::default()
        }),
    );
    assert!(report.bond_orders.unwrap().alternatives.is_empty());
    assert_eq!(issue_messages(&report.issues), [ORDERS_PERCEIVED]);
}

#[test]
fn donors_of_a_metal_take_the_charge_of_their_anion_and_coordination_stays() {
    // Tetrachlorozincate.
    let zincate = frame(&[
        ("Zn", [0.0, 0.0, 0.0]),
        ("Cl", [1.31, 1.31, 1.31]),
        ("Cl", [-1.31, -1.31, 1.31]),
        ("Cl", [-1.31, 1.31, -1.31]),
        ("Cl", [1.31, -1.31, -1.31]),
    ]);
    let report = interpret(&zincate, perceiving(BondOrderOptions::default()));
    let structure = &report.structure;
    let assignment = report.bond_orders.unwrap();
    assert_eq!(assignment.coordination_bonds.len(), 4);
    assert!(assignment.bonds.is_empty());
    assert_eq!(assignment.atoms.len(), 4);
    assert!(assignment
        .atoms
        .iter()
        .all(|atom| atom.element == Element::CL && atom.formal_charge == -1));
    assert!(report
        .inferred_bonds
        .iter()
        .all(|bond| bond.order == BondOrder::Dative));
    let molecule = first_molecule(structure.topology());
    assert_eq!(molecule.formal_charge(), -4);

    // An acetate on a zinc through one oxygen, with its hydrogens.
    let acetate = case("acetate");
    let mut atoms = acetate
        .atoms
        .iter()
        .map(|(element, position)| (element.as_str(), *position))
        .collect::<Vec<_>>();
    let oxygen = acetate
        .atoms
        .iter()
        .rfind(|(element, _)| element == "O")
        .unwrap()
        .1;
    let carbon = acetate.atoms[1].1;
    // Two ångström beyond the oxygen, along the bond from the carbon.
    let direction = [0, 1, 2].map(|axis| oxygen[axis] - carbon[axis]);
    let length = direction
        .iter()
        .map(|value| value * value)
        .sum::<f64>()
        .sqrt();
    atoms.push((
        "Zn",
        [0, 1, 2].map(|axis| oxygen[axis] + 2.0 * direction[axis] / length),
    ));
    let report = interpret(&frame(&atoms), perceiving(BondOrderOptions::default()));
    let assignment = report.bond_orders.unwrap();
    assert_eq!(assignment.coordination_bonds.len(), 1);
    let charged = assignment
        .atoms
        .iter()
        .filter(|atom| atom.formal_charge != 0)
        .map(|atom| (atom.element, atom.formal_charge))
        .collect::<Vec<_>>();
    assert_eq!(charged, [(Element::O, -1)]);
    assert_eq!(
        assignment
            .bonds
            .iter()
            .filter(|bond| bond.order == BondOrder::Double)
            .count(),
        1
    );
    assert_eq!(assignment.unresolved_atoms().count(), 0);
}

#[test]
fn a_molecule_is_inferred_without_change_and_assigned_in_place() {
    let structure = interpret(&case("acetone").with_hydrogens(), Default::default()).structure;
    assert_eq!(structure.topology().molecule_count(), 1);
    let molecule = structure.topology().clone();
    let positions = structure.positions();
    let options = BondOrderOptions::default();

    let unchanged = molecule.clone();
    let inferred = infer_bond_orders_with(&molecule, positions, &options).unwrap();
    assert_eq!(molecule, unchanged);
    assert_eq!(
        inferred
            .bonds
            .iter()
            .filter(|bond| bond.order == BondOrder::Double)
            .count(),
        1
    );

    let Rewrite {
        topology: assigned_molecule,
        report: assigned,
        ..
    } = assign_bond_orders_with(&molecule, positions, &options).unwrap();
    assert_eq!(assigned, inferred);
    assert_eq!(canonical(&assigned_molecule), canonical_smiles("CC(C)=O"));
}

#[test]
fn molecule_assignment_fails_without_changing_the_draft() {
    let structure = interpret(&case("coronene").with_hydrogens(), Default::default()).structure;
    assert_eq!(structure.topology().molecule_count(), 1);
    let molecule = structure.topology().clone();
    let positions = structure.positions();
    let options = BondOrderOptions::default();
    let before = molecule.clone();

    let short = support::positions(vec![Point3::new(0.0, 0.0, 0.0)]);
    let error = assign_bond_orders_with(&molecule, &short, &options).unwrap_err();
    assert!(matches!(
        error.kind(),
        ChemistryErrorKind::LengthMismatch(_)
    ));

    let error = assign_bond_orders_with(
        &molecule,
        positions,
        &BondOrderOptions {
            max_search_states: 4,
            ..options
        },
    )
    .unwrap_err();
    assert!(
        matches!(error.kind(), ChemistryErrorKind::Limit(_)),
        "{error:?}"
    );
    assert_eq!(
        error.to_string(),
        "Bond order assignment exceeds its search limit. Raise the limit."
    );
    assert_eq!(molecule, before);

    // The same limit fails interpretation.
    let error = xyz::read_record_with(
        &case("coronene").with_hydrogens(),
        &perceiving(BondOrderOptions {
            max_search_states: 4,
            ..options
        }),
    )
    .unwrap_err();
    assert_eq!(
        error.kind(),
        kekule_core::diagnostics::DiagnosticKind::Limit
    );
    assert_eq!(
        error.stage(),
        kekule_core::diagnostics::FormatStage::Interpret
    );
}

#[test]
fn a_structure_draft_is_assigned_for_the_listed_atoms_alone() {
    // Acetone and acetonitrile in one frame.
    let acetone = case("acetone");
    let nitrile = case("acetonitrile");
    let mut atoms = acetone
        .atoms
        .iter()
        .map(|(element, position)| (element.as_str(), *position))
        .collect::<Vec<_>>();
    let first = atoms.len();
    atoms.extend(
        nitrile
            .atoms
            .iter()
            .map(|(element, [x, y, z])| (element.as_str(), [x + 30.0, *y, *z])),
    );
    let structure = interpret(&frame(&atoms), Default::default()).structure;

    let positions = structure.positions();
    let ids = structure.topology().atom_indices().collect::<Vec<_>>();
    let options = BondOrderOptions::default();
    let Rewrite {
        topology: assigned,
        report: assignment,
        ..
    } = assign_listed_bond_orders_with(structure.topology(), positions, &ids[first..], &options)
        .unwrap();
    assert_eq!(assignment.atoms.len(), 3);
    assert_eq!(
        assignment
            .bonds
            .iter()
            .filter(|bond| bond.order == BondOrder::Triple)
            .count(),
        1
    );
    // The acetone keeps its single bonds.
    assert_eq!(
        assigned
            .bonds()
            .filter(|(_, bond)| bond.order() != BondOrder::Single)
            .count(),
        1
    );

    let Rewrite {
        topology,
        edit_map: map,
        ..
    } = assign_listed_bond_orders_with(structure.topology(), positions, &ids, &options).unwrap();
    assert_eq!(
        molecules(&structure.edited(topology, &map, &[]).unwrap()),
        canonical_set(&["CC#N", "CC(C)=O"])
    );

    // An atom listed twice is refused, and the topology is unchanged.
    let error = assign_listed_bond_orders_with(
        structure.topology(),
        positions,
        &[ids[0], ids[1], ids[0]],
        &options,
    )
    .unwrap_err();
    assert_eq!(error.kind(), &ChemistryErrorKind::InvalidListedAtom(2));
    assert_eq!(
        error.to_string(),
        "Listed atom 3 is not in the topology, or is listed twice."
    );
    assert!(structure
        .topology()
        .bonds()
        .all(|(_, bond)| bond.order() == BondOrder::Single));
}

#[test]
fn bonds_to_atoms_out_of_scope_keep_their_order_and_count_as_valence() {
    // N-methylacetamide without hydrogens: the carbonyl carbon and oxygen
    // alone are listed, so the carbon's bonds to its methyl and nitrogen
    // stay single and the carbonyl is found.
    let amide = case("n_methylacetamide");
    let structure = interpret(&amide.without_hydrogens(), Default::default()).structure;
    let editor = structure.topology();
    let listed = editor
        .atoms()
        .filter(|(id, atom)| {
            atom.element() == Element::O
                || editor.neighbors(*id).is_some_and(|mut neighbors| {
                    neighbors.any(|other| editor.atom(other).unwrap().element() == Element::O)
                })
        })
        .map(|(id, _)| id)
        .collect::<Vec<_>>();
    assert_eq!(listed.len(), 2);
    let assignment = assign_listed_bond_orders(editor, structure.positions(), &listed)
        .unwrap()
        .report;
    assert_eq!(assignment.atoms.len(), 2);
    assert_eq!(assignment.bonds.len(), 1);
    assert_eq!(assignment.bonds[0].order, BondOrder::Double);
    assert_eq!(assignment.unresolved_atoms().count(), 0);
}

#[test]
fn a_hundred_and_fifty_atoms_are_assigned_within_the_default_limit() {
    let peptide = case("decapeptide");
    assert!(peptide.atoms.len() > 150);
    for text in [peptide.with_hydrogens(), peptide.without_hydrogens()] {
        assert_eq!(
            perceived(&text, BondOrderOptions::default()),
            canonical_smiles(&peptide.drawn)
        );
    }
}

/// The sixty carbons of a truncated icosahedron with bonds of 1.42 Å.
fn fullerene() -> String {
    let phi = (1.0 + 5.0_f64.sqrt()) / 2.0;
    let seeds = [
        [0.0, 1.0, 3.0 * phi],
        [1.0, 2.0 + phi, 2.0 * phi],
        [phi, 2.0, 2.0 * phi + 1.0],
    ];
    let mut atoms: Vec<(&str, [f64; 3])> = Vec::new();
    for seed in seeds {
        for signs in 0..8_u8 {
            let signed: [f64; 3] = std::array::from_fn(|axis| {
                if signs >> axis & 1 == 1 {
                    -seed[axis]
                } else {
                    seed[axis]
                }
            });
            // A coordinate of zero has one sign.
            if (0..3).any(|axis| seed[axis] == 0.0 && signs >> axis & 1 == 1) {
                continue;
            }
            for shift in 0..3 {
                atoms.push((
                    "C",
                    std::array::from_fn(|axis| 0.71 * signed[(axis + shift) % 3]),
                ));
            }
        }
    }
    assert_eq!(atoms.len(), 60);
    frame(&atoms)
}

#[test]
fn a_cage_of_fused_rings_is_assigned_within_the_default_limit() {
    // Every bond of the cage has the same length, so the search has nothing
    // to prune by; the listing of alternatives must not solve it again for
    // each atom.
    let text = fullerene();
    let complete = BondOrderOptions {
        hydrogens: HydrogenCompleteness::Complete,
        ..BondOrderOptions::default()
    };
    let report = interpret(&text, perceiving(complete));
    let structure = &report.structure;
    let topology = structure.topology();
    let molecule = first_molecule(topology);
    assert_eq!(molecule.atom_count(), 60);
    assert_eq!(
        molecule
            .bonds()
            .filter(|(_, bond)| bond.order() == BondOrder::Double)
            .count(),
        30
    );
    assert!(molecule
        .atoms()
        .all(|(_, atom)| atom.formal_charge() == 0
            && atom.hydrogens() == ImplicitHydrogens::Fixed(0)));
    let assignment = report.bond_orders.unwrap();
    assert_eq!(assignment.unresolved_atoms().count(), 0);
    assert!(assignment.alternatives.is_empty());

    // Without the statement the carbons, none of which is planar, may each
    // lack a hydrogen; that reading is found as fast.
    let structure = interpret(&text, perceiving(BondOrderOptions::default())).structure;
    let topology = structure.topology();
    assert_eq!(first_molecule(topology).atom_count(), 60);
}

#[test]
fn a_ring_sulfur_keeps_two_single_bonds() {
    // The bonds of a thiophene's sulfur are as short as double bonds of
    // carbon and sulfur, and a sulfur with four bonds leaves every atom
    // valent, so only the rarity of that sulfur decides.
    let thiophene = case("thiophene");
    for text in [thiophene.with_hydrogens(), thiophene.without_hydrogens()] {
        let structure = interpret(&text, perceiving(BondOrderOptions::default())).structure;
        let topology = structure.topology();
        let molecule = first_molecule(topology);
        let (sulfur, _) = molecule
            .atoms()
            .find(|(_, atom)| atom.element() == Element::S)
            .unwrap();
        let at_sulfur = molecule
            .bonds()
            .filter(|(_, bond)| bond.a() == sulfur || bond.b() == sulfur)
            .map(|(_, bond)| bond.order())
            .collect::<Vec<_>>();
        assert_eq!(at_sulfur, [BondOrder::Single, BondOrder::Single]);
    }
}

/// The hydrogens a SMILES of molecules joined by dots gives its atoms.
fn hydrogens_of(source: &str) -> usize {
    source
        .split('.')
        .map(|part| {
            let molecule = read_smiles(part).unwrap();
            let perception = Perception::perceive(&molecule).unwrap();
            molecule
                .atoms()
                .map(|(id, _)| perception.implicit_hydrogens(id).unwrap())
                .sum::<usize>()
        })
        .sum()
}

/// The canonical SMILES of molecules joined by dots, as [`molecules`]
/// joins them.
fn canonical_parts(source: &str) -> String {
    canonical_set(&source.split('.').collect::<Vec<_>>())
}

/// What a deposited model reads as, and the reading without its disputed
/// bonds: the hydrogens it gives the atoms, how many bonds it makes single,
/// and its penalty.
fn disputed(name: &str) -> (String, Option<(usize, usize, f64)>) {
    disputed_with(name, BondOrderOptions::default())
}

/// [`disputed`] with other options.
fn disputed_with(name: &str, options: BondOrderOptions) -> (String, Option<(usize, usize, f64)>) {
    let case = support::deposited_model(name);
    let report = interpret(&case.without_hydrogens(), perceiving(options));
    let structure = &report.structure;
    let assignment = report.bond_orders.unwrap();
    let mut listed = assignment
        .alternatives
        .iter()
        .filter(|alternative| alternative.without_disputed_bonds);
    let alternative = listed.next().map(|alternative| {
        assert!(alternative
            .bonds
            .iter()
            .all(|bond| bond.order == BondOrder::Single));
        let hydrogens = assignment
            .atoms
            .iter()
            .map(|atom| {
                alternative
                    .atoms
                    .iter()
                    .find(|other| other.atom == atom.atom)
                    .unwrap_or(atom)
                    .implicit_hydrogens
            })
            .map(usize::from)
            .sum();
        (hydrogens, alternative.bonds.len(), alternative.penalty)
    });
    assert!(listed.next().is_none());
    (molecules(structure), alternative)
}

#[test]
fn a_short_bond_between_carbons_that_stand_as_saturated_ones_is_listed_as_single() {
    // The octyl chain of octyl glucoside 752 of 1Q4G has two bonds of
    // 1.37 Å between carbons whose angles are near 112°. They read as
    // double bonds, and the octyl chain is listed beside them, far beyond
    // the margin.
    let case = support::deposited_model("glucoside-short-chain");
    let (read, alternative) = disputed(&case.name);
    assert_eq!(read, canonical_smiles(&case.heavy));
    let (hydrogens, bonds, penalty) = alternative.unwrap();
    assert_eq!(hydrogens, hydrogens_of(&case.drawn));
    assert_eq!(bonds, 2);
    assert!(penalty > BondOrderOptions::default().ambiguity_margin);

    // The detergent 1174 of 1QJP has a bond of 1.14 Å between carbons whose
    // bonds make angles of 146° and 139°, and the spermine 14 of 2DCG one of
    // 1.33 Å.
    for (name, orders) in [("polyether-short-end", 1), ("spermine-short-bond", 1)] {
        let case = support::deposited_model(name);
        let (read, alternative) = disputed(name);
        assert_eq!(read, canonical_smiles(&case.heavy), "{name}");
        let (hydrogens, bonds, _) = alternative.unwrap();
        assert_eq!(hydrogens, hydrogens_of(&case.drawn), "{name}");
        assert_eq!(bonds, orders, "{name}");
    }
}

#[test]
fn the_reading_without_disputed_bonds_is_listed_without_a_margin() {
    // A margin of zero lists no other alternative.
    let name = "glucoside-short-chain";
    let without_margin = BondOrderOptions {
        ambiguity_margin: 0.0,
        ..BondOrderOptions::default()
    };
    assert_eq!(disputed_with(name, without_margin), disputed(name));
    let case = support::deposited_model(name);
    let report = interpret(&case.without_hydrogens(), perceiving(without_margin));
    assert_eq!(report.bond_orders.unwrap().alternatives.len(), 1);
}

#[test]
fn a_long_bond_between_flat_carbons_is_single_outside_a_ring_and_listed_in_one() {
    // The pyranose ring of octyl glucoside 501 of 1M2Z has flat carbons
    // 1.54 Å apart. In a ring such bonds are mostly those of aromatic
    // systems, so they read as double, and the sugar is listed.
    // The entry lacks the oxygen between ring and chain.
    let case = support::deposited_model("glucoside-flat-ring");
    let (read, alternative) = disputed(&case.name);
    assert_eq!(read, canonical_parts(&case.heavy));
    let (hydrogens, bonds, penalty) = alternative.unwrap();
    assert_eq!(hydrogens, hydrogens_of(&case.drawn));
    assert_eq!(bonds, 2);
    assert!(penalty > BondOrderOptions::default().ambiguity_margin);

    // The chain of the amine oxide 1325 of 1DXR starts with a bond of
    // 1.53 Å at a carbon with an angle of 127°: outside a ring it is single.
    let case = support::deposited_model("amine-oxide-long-bond");
    let (read, alternative) = disputed(&case.name);
    assert_eq!(read, canonical_smiles(&case.heavy));
    assert_eq!(case.heavy, case.drawn);
    assert_eq!(alternative, None);
}

#[test]
fn a_carbon_and_an_oxygen_alone_are_carbon_monoxide_at_its_length() {
    // The ligand of the haem of 1MBC, 1.17 Å long.
    let case = support::deposited_model("carbon-monoxide");
    assert_eq!(
        perceived(&case.without_hydrogens(), BondOrderOptions::default()),
        canonical_smiles("[C-]#[O+]")
    );
    // At the length of a carbonyl group they are formaldehyde, and at that
    // of a single bond methanol.
    for (length, expected) in [(1.13, "[C-]#[O+]"), (1.22, "C=O"), (1.42, "CO")] {
        let text = frame(&[("C", [0.0, 0.0, 0.0]), ("O", [length, 0.0, 0.0])]);
        assert_eq!(
            perceived(&text, BondOrderOptions::default()),
            canonical_smiles(expected),
            "{length}"
        );
    }
}

#[test]
fn strong_acids_take_their_anion_on_request() {
    let ionized = BondOrderOptions {
        strong_acids_ionized: true,
        ..BondOrderOptions::default()
    };
    assert!(!BondOrderOptions::default().strong_acids_ionized);
    for (name, expected) in [
        ("methanesulfonate", "CS(=O)(=O)[O-]"),
        ("methyl_phosphate", "COP(=O)([O-])[O-]"),
        ("dimethyl_phosphate", "COP(=O)([O-])OC"),
        ("methylphosphonic_acid", "CP(=O)([O-])[O-]"),
        // Weak acids and groups that are no acid stay as they are.
        ("acetic_acid", "CC(=O)O"),
        ("phenylboronic_acid", "OB(O)c1ccccc1"),
        ("dimethyl_sulfone", "CS(C)(=O)=O"),
        ("dimethyl_sulfoxide", "CS(C)=O"),
        ("methanesulfonamide", "CS(N)(=O)=O"),
        // A nitro group is no acid, and a nitrate ester has no hydrogen to
        // lose.
        ("nitromethane", "C[N+](=O)[O-]"),
        ("methyl_nitrate", "CO[N+](=O)[O-]"),
    ] {
        let case = case(name);
        assert_eq!(
            perceived(&case.without_hydrogens(), ionized),
            canonical_smiles(expected),
            "{name}"
        );
        // Hydrogen atoms say what the acid is.
        assert_eq!(
            perceived(&case.with_hydrogens(), ionized),
            perceived(&case.with_hydrogens(), BondOrderOptions::default()),
            "{name}"
        );
    }

    // The buffer of 1DG9 and the nucleotide of 1HWI, as deposited.
    for (name, expected) in [
        ("sulfonic-acid", "OCCN1CCN(CCS(=O)(=O)[O-])CC1"),
        (
            "diphosphate",
            "Nc1ncnc2n(cnc12)C1OC(COP([O-])(=O)OP([O-])([O-])=O)C(O)C1O",
        ),
    ] {
        let case = support::deposited_model(name);
        let text = case.without_hydrogens();
        assert_eq!(
            perceived(&text, BondOrderOptions::default()),
            canonical_smiles(&case.heavy),
            "{name}"
        );
        assert_eq!(case.heavy, case.drawn, "{name}");
        assert_eq!(
            perceived(&text, ionized),
            canonical_smiles(expected),
            "{name}"
        );
    }

    // The nitrate 130 of 2LZT: nitric acid as it stands, and the ion the
    // dictionary draws on request.
    let case = support::deposited_model("nitrate");
    let text = case.without_hydrogens();
    assert_eq!(
        perceived(&text, BondOrderOptions::default()),
        canonical_smiles(&case.heavy)
    );
    assert_eq!(case.heavy, "O[N+]([O-])=O");
    assert_eq!(perceived(&text, ionized), canonical_smiles(&case.drawn));
    assert_eq!(case.drawn, "[O-][N+]([O-])=O");
}

/// How the atoms of one residue of a PDB excerpt read when they alone are
/// assigned.
#[derive(Debug, PartialEq)]
struct ResidueReading {
    hydrogens: HydrogenCompleteness,
    /// Whether the hydrogens were reported as incomplete.
    reported: bool,
    /// The atoms that take a charge, by name.
    charged: Vec<String>,
    /// The atoms that take implicit hydrogens, by name, with the count.
    implicit: Vec<(String, u8)>,
    /// The double bonds, by the names of their atoms.
    double: Vec<String>,
}

fn reading(
    hydrogens: HydrogenCompleteness,
    reported: bool,
    charged: &[&str],
    implicit: &[(&str, u8)],
    double: &[&str],
) -> ResidueReading {
    ResidueReading {
        hydrogens,
        reported,
        charged: charged.iter().map(|&name| name.to_owned()).collect(),
        implicit: implicit
            .iter()
            .map(|&(name, count)| (name.to_owned(), count))
            .collect(),
        double: double.iter().map(|&name| name.to_owned()).collect(),
    }
}

/// Reads the residue with author sequence number `sequence_id` of the PDB
/// excerpt `excerpt`, whose bonds are those of its `CONECT` and `LINK`
/// records, all single.
fn read_residue(excerpt: &str, sequence_id: &str, options: BondOrderOptions) -> ResidueReading {
    let text = std::fs::read_to_string(support::fixture(excerpt)).unwrap();
    let structure = pdb::parse(&text)
        .unwrap()
        .interpret()
        .unwrap()
        .into_structure();
    let topology = structure.topology();
    let mut atoms = Vec::new();
    for residue in topology.residues() {
        if residue.author_seq_id() == Some(sequence_id) {
            for &atom in residue.atom_indices() {
                let name = topology.author_atom_name(atom).unwrap().to_owned();
                atoms.push((atom, name));
            }
        }
    }
    let editor = &topology;
    let name = |atom| {
        let found = atoms.iter().find(|(id, _)| *id == atom);
        found.map_or_else(|| "?".to_owned(), |(_, name)| name.clone())
    };
    let ids = atoms.iter().map(|(id, _)| *id).collect::<Vec<_>>();
    let assignment = assign_listed_bond_orders_with(editor, structure.positions(), &ids, &options)
        .unwrap()
        .report;
    assert_eq!(assignment.unresolved_atoms().count(), 0);
    let mut charged = Vec::new();
    let mut implicit = Vec::new();
    for atom in assignment.atoms {
        if atom.formal_charge != 0 {
            charged.push(name(atom.atom));
        }
        if atom.implicit_hydrogens > 0 {
            implicit.push((name(atom.atom), atom.implicit_hydrogens));
        }
    }
    let mut double = Vec::new();
    for bond in assignment.bonds {
        if bond.order != BondOrder::Single {
            assert_eq!(bond.order, BondOrder::Double);
            let (a, b) = editor.bond(bond.bond).unwrap().endpoints();
            double.push(format!("{}={}", name(a), name(b)));
        }
    }
    charged.sort();
    implicit.sort();
    double.sort();
    ResidueReading {
        hydrogens: assignment.hydrogens,
        reported: assignment
            .issues
            .contains(&BondOrderIssue::HydrogensIncomplete),
        charged,
        implicit,
        double,
    }
}

#[test]
fn a_hydroxyl_group_without_its_hydrogen_takes_it_where_hydrogens_are_incomplete() {
    use HydrogenCompleteness::{Complete, Incomplete};
    // The cellopentaose of the neutron model 3X2P has deuterium atoms on
    // its carbons and on most of its hydroxyl groups.
    let excerpt = "pdb/excerpts/3X2P-cellopentaose.pdb";
    let default = BondOrderOptions::default();
    let added = BondOrderOptions {
        hydroxyl_hydrogens_added: true,
        ..default
    };
    assert!(!default.hydroxyl_hydrogens_added);
    assert!(added.hydroxyl_hydrogens_added);

    // Glucose 1 lacks the hydrogens of two carbons, so its hydrogens read
    // as incomplete. The oxygens on those carbons and a third take a
    // hydrogen: pyramidal carbons make no enolates of them.
    let first = reading(
        Incomplete,
        true,
        &[],
        &[("C1", 1), ("C2", 1), ("O1", 1), ("O2", 1), ("O3", 1)],
        &[],
    );
    assert_eq!(read_residue(excerpt, "1", default), first);
    assert_eq!(read_residue(excerpt, "1", added), first);

    // Glucoses 2, 3 and 5 have every hydrogen but those of one or two
    // hydroxyl groups, which read as alkoxides until the caller says that
    // the model lacks such hydrogens.
    for (residue, oxygens) in [("2", &["O2"][..]), ("3", &["O2", "O6"]), ("5", &["O6"])] {
        assert_eq!(
            read_residue(excerpt, residue, default),
            reading(Complete, false, oxygens, &[], &[]),
            "{residue}"
        );
        let hydroxyls = oxygens.iter().map(|&name| (name, 1)).collect::<Vec<_>>();
        assert_eq!(
            read_residue(excerpt, residue, added),
            reading(Incomplete, true, &[], &hydroxyls, &[]),
            "{residue}"
        );
        // Stated hydrogens decide: complete ones leave the alkoxide, and
        // incomplete ones need no option.
        assert_eq!(
            read_residue(
                excerpt,
                residue,
                BondOrderOptions {
                    hydrogens: Complete,
                    ..added
                }
            ),
            reading(Complete, false, oxygens, &[], &[]),
            "{residue}"
        );
        assert_eq!(
            read_residue(
                excerpt,
                residue,
                BondOrderOptions {
                    hydrogens: Incomplete,
                    ..default
                }
            ),
            reading(Incomplete, false, &[], &hydroxyls, &[]),
            "{residue}"
        );
    }

    // Glucose 4 has every hydrogen, and the option changes nothing.
    let whole = reading(Complete, false, &[], &[], &[]);
    assert_eq!(read_residue(excerpt, "4", default), whole);
    assert_eq!(read_residue(excerpt, "4", added), whole);

    // The dexamethasone 301 of 1M2Z has one hydrogen atom. Its three
    // hydroxyl groups take theirs, the one on a carbon with two neighbors
    // too, which is no aldehyde at 1.42 Å from its oxygen.
    let steroid = read_residue("pdb/excerpts/1M2Z-dexamethasone.pdb", "301", default);
    assert_eq!(steroid.hydrogens, Incomplete);
    assert!(steroid.reported);
    assert_eq!(steroid.charged, Vec::<String>::new());
    assert_eq!(steroid.double, ["C1=C2", "C20=O4", "C3=O1", "C4=C5"]);
    for name in ["O2", "O3", "O5"] {
        assert!(steroid.implicit.contains(&(name.to_owned(), 1)), "{name}");
    }
    assert!(steroid.implicit.contains(&("C21".to_owned(), 2)));
    assert_eq!(
        steroid
            .implicit
            .iter()
            .map(|(_, count)| usize::from(*count))
            .sum::<usize>(),
        28
    );
}

/// The frame of a molecule without the hydrogens bonded to its oxygens.
fn without_hydroxyl_hydrogens(case: &CoordinateCase) -> String {
    let oxygens = case
        .atoms
        .iter()
        .filter(|(element, _)| element == "O")
        .map(|(_, position)| *position)
        .collect::<Vec<_>>();
    let on_oxygen = |position: &[f64; 3]| {
        oxygens.iter().any(|oxygen| {
            let squared = (0..3)
                .map(|axis| (oxygen[axis] - position[axis]).powi(2))
                .sum::<f64>();
            squared < 1.2 * 1.2
        })
    };
    frame(
        &case
            .atoms
            .iter()
            .filter(|(element, position)| element != "H" || !on_oxygen(position))
            .map(|(element, position)| (element.as_str(), *position))
            .collect::<Vec<_>>(),
    )
}

#[test]
fn an_oxygen_on_a_flat_carbon_keeps_its_charge() {
    let added = BondOrderOptions {
        hydroxyl_hydrogens_added: true,
        ..BondOrderOptions::default()
    };
    let incomplete = BondOrderOptions {
        hydrogens: HydrogenCompleteness::Incomplete,
        ..BondOrderOptions::default()
    };
    // An alcohol without the hydrogen of its oxygen is an alkoxide, or the
    // alcohol where hydrogens are missing.
    let alcohol = without_hydroxyl_hydrogens(&case("trifluoroethanol"));
    assert_eq!(
        perceived(&alcohol, BondOrderOptions::default()),
        canonical_smiles("[O-]CC(F)(F)F")
    );
    for options in [added, incomplete] {
        assert_eq!(perceived(&alcohol, options), canonical_smiles("OCC(F)(F)F"));
    }
    // A phenolate, an enolate and a carboxylate are what their flat carbons
    // say they are.
    for (name, expected) in [
        ("phenol", "[O-]c1ccccc1"),
        ("propen_2_ol", "CC([O-])=C"),
        ("acetic_acid", "CC([O-])=O"),
    ] {
        let text = without_hydroxyl_hydrogens(&case(name));
        for options in [BondOrderOptions::default(), added, incomplete] {
            assert_eq!(
                perceived(&text, options),
                canonical_smiles(expected),
                "{name}"
            );
        }
    }
    // A molecule with every hydrogen is read as before.
    for case in small_cases() {
        let text = case.with_hydrogens();
        let report = interpret(&text, perceiving(added));
        let plain = interpret(&text, perceiving(BondOrderOptions::default()));
        assert_eq!(report.bond_orders, plain.bond_orders, "{}", case.name);
    }
}
