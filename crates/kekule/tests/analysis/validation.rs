//! Structure validation: problems made on purpose are reported with their
//! atoms and values, and crystal structures stay quiet.

use kekule::macromolecular::{ModelSelection, StructureInterpretOptions};
use kekule::math::Point3;
use kekule::molecule::{Atom, BondOrder, Element, ImplicitHydrogens, MoleculeEditor};
use kekule::smiles;
use kekule::structure::validation::{
    validate, ValidationError, ValidationIssue, ValidationIssueKind, ValidationOption,
    ValidationOptions,
};
use kekule::structure::{Positions, Structure};
use kekule::topology::{AtomSelection, TopologyAtomIndex};
use kekule::units::{Quantity, ANGSTROM, DEGREE};

fn structure(smiles: &str, points: &[[f64; 3]]) -> Structure {
    let points = points
        .iter()
        .map(|&[x, y, z]| Point3::new(x, y, z))
        .collect::<Vec<_>>();
    let positions = Positions::new(Quantity::new(points, ANGSTROM)).unwrap();
    Structure::new(smiles::to_topology(smiles).unwrap(), positions).unwrap()
}

/// A fixture's first coordinate model, as read.
fn fixture(path: &str) -> Structure {
    let path = format!("{}/tests/fixtures/{path}", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(&path).unwrap();
    read(&text, path.ends_with(".pdb"))
}

fn read(text: &str, pdb: bool) -> Structure {
    let options = StructureInterpretOptions::default().with_model_selection(ModelSelection::First);
    let interpretation = if pdb {
        kekule::pdb::parse_str(text, Default::default())
            .unwrap()
            .interpret(options)
    } else {
        kekule::mmcif::parse_str(text, Default::default())
            .unwrap()
            .interpret(options)
    };
    interpretation.unwrap().into_structure()
}

fn issues(structure: &Structure, atoms: Option<&AtomSelection>) -> Vec<ValidationIssue> {
    validate(
        structure.as_structure_view(),
        atoms,
        &ValidationOptions::default(),
    )
    .unwrap()
    .issues()
    .to_vec()
}

fn kinds(issues: &[ValidationIssue]) -> Vec<ValidationIssueKind> {
    issues.iter().map(ValidationIssue::kind).collect()
}

fn indices(atoms: &[TopologyAtomIndex]) -> Vec<usize> {
    atoms.iter().map(|atom| atom.index()).collect()
}

fn angstrom(length: &Quantity<f64>) -> f64 {
    length.value_in(ANGSTROM).unwrap()
}

/// Methane's hydrogens at 1.09 Å, tetrahedral, after its carbon.
fn methane() -> Vec<[f64; 3]> {
    let d = 1.09 / 3.0_f64.sqrt();
    vec![
        [0.0, 0.0, 0.0],
        [d, d, d],
        [d, -d, -d],
        [-d, d, -d],
        [-d, -d, d],
    ]
}

#[test]
fn ideal_molecules_have_no_issues() {
    let report = validate(
        structure("C([H])([H])([H])[H]", &methane()).as_structure_view(),
        None,
        &ValidationOptions::default(),
    )
    .unwrap();
    assert_eq!(report.atom_count(), 5);
    assert!(report.issues().is_empty());

    // Cyclopropane's 60° angles are its ring's, not a problem.
    let side = 1.51;
    let height = side * 3.0_f64.sqrt() / 2.0;
    let ring = structure(
        "C1CC1",
        &[[0.0, 0.0, 0.0], [side, 0.0, 0.0], [side / 2.0, height, 0.0]],
    );
    assert_eq!(issues(&ring, None), []);
}

#[test]
fn a_misplaced_hydrogen_stretches_its_bond_and_squeezes_its_angles() {
    let mut points = methane();
    points[1][2] -= 2.0;
    let found = issues(&structure("C([H])([H])([H])[H]", &points), None);
    assert_eq!(
        kinds(&found),
        [
            ValidationIssueKind::BondLength,
            ValidationIssueKind::Angle,
            ValidationIssueKind::Angle,
            ValidationIssueKind::Angle,
        ]
    );
    let ValidationIssue::BondLength {
        atoms,
        length,
        ideal,
    } = &found[0]
    else {
        panic!("a bond length issue first");
    };
    assert_eq!(indices(atoms), [0, 1]);
    assert!((angstrom(ideal) - 1.09).abs() < 1e-12);
    assert!((angstrom(length) - 1.634).abs() < 1e-3, "{length:?}");
    for issue in &found[1..] {
        let ValidationIssue::Angle { atoms, ideal, .. } = issue else {
            panic!("angle issues after the bond");
        };
        assert_eq!(atoms[1].index(), 0, "the carbon is the centre");
        assert!(atoms.iter().any(|atom| atom.index() == 1));
        assert!((ideal.value_in(DEGREE).unwrap() - 109.471).abs() < 1e-3);
    }
    // Worst first within a kind.
    assert!(found[1..]
        .windows(2)
        .all(|pair| pair[0].severity() >= pair[1].severity()));
}

#[test]
fn close_atoms_clash_by_van_der_waals_or_covalent_radii() {
    // Two methanes 0.5 Å apart.
    let pair = structure("C.C", &[[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]]);
    let found = issues(&pair, None);
    let [ValidationIssue::Clash {
        atoms,
        distance,
        minimum,
    }] = found.as_slice()
    else {
        panic!("one clash: {found:?}");
    };
    assert_eq!(indices(atoms), [0, 1]);
    assert!((angstrom(distance) - 0.5).abs() < 1e-12);
    // 60 % of twice carbon's 1.70 Å.
    assert!((angstrom(minimum) - 2.04).abs() < 1e-12);

    // A metal coordinates closer: 75 % of zinc's and nitrogen's covalent
    // radii, 1.22 Å and 0.71 Å.
    let coordinated = structure("[Zn+2].N", &[[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]]);
    assert_eq!(issues(&coordinated, None), []);
    let squeezed = structure("[Zn+2].N", &[[0.0, 0.0, 0.0], [1.2, 0.0, 0.0]]);
    let found = issues(&squeezed, None);
    let [ValidationIssue::Clash { minimum, .. }] = found.as_slice() else {
        panic!("one clash: {found:?}");
    };
    assert!((angstrom(minimum) - 0.75 * 1.93).abs() < 1e-12);
}

#[test]
fn valences_and_charges_outside_the_builder_table_are_reported() {
    let charged = structure("[OH2+2]", &[[0.0, 0.0, 0.0]]);
    let found = issues(&charged, None);
    assert_eq!(
        found,
        [ValidationIssue::Charge {
            atom: TopologyAtomIndex::new(0),
            charge: 2,
            allowed: &[-1, 0, 1],
        }]
    );

    // A pentavalent carbon.
    let crowded = structure(
        "CC(C)(C)(C)C",
        &[
            [-1.54, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [1.54, 0.0, 0.0],
            [0.0, 1.54, 0.0],
            [0.0, -1.54, 0.0],
            [0.0, 0.0, 1.54],
        ],
    );
    let found = issues(&crowded, None);
    assert!(
        found.contains(&ValidationIssue::Valence {
            atom: TopologyAtomIndex::new(1),
            valence: 5,
            allowed: &[4],
        }),
        "{found:?}"
    );
    assert!(
        !found.iter().any(
            |issue| issue.kind() == ValidationIssueKind::Angle && issue.atoms()[1].index() == 1
        ),
        "an atom off its valences has no angles: {found:?}"
    );

    // An ethyl radical without its radical: CH3–CH2 with fixed counts.
    let mut editor = MoleculeEditor::new();
    let [a, b] = [3, 2].map(|hydrogens| {
        editor
            .add_atom(Atom::new(Element::C).with_hydrogens(ImplicitHydrogens::Fixed(hydrogens)))
            .unwrap()
    });
    editor.add_bond(a, b, BondOrder::Single).unwrap();
    let positions = Positions::new(Quantity::new(
        vec![Point3::origin(), Point3::new(1.54, 0.0, 0.0)],
        ANGSTROM,
    ))
    .unwrap();
    let ethyl = Structure::from_molecule(editor.finish().unwrap(), &positions).unwrap();
    assert_eq!(
        issues(&ethyl, None),
        [ValidationIssue::Valence {
            atom: TopologyAtomIndex::new(1),
            valence: 3,
            allowed: &[4],
        }]
    );
}

#[test]
fn issues_touching_validated_atoms_are_reported() {
    // A methane 0.5 Å from another, with a stretched hydrogen far away.
    let mut points = methane();
    points[4] = [0.0, 0.0, 10.0];
    points.extend([[0.5, 0.0, 0.0]]);
    let both = structure("C([H])([H])([H])[H].C", &points);
    let topology = both.shared_topology();
    let select = |atoms: &[u32]| {
        AtomSelection::from_indices(
            topology.clone(),
            atoms.iter().map(|i| TopologyAtomIndex::new(*i)),
        )
        .unwrap()
    };
    // The second carbon clashes with the first, worst, and with three of
    // its hydrogens.
    let clashes = issues(&both, Some(&select(&[5])));
    assert_eq!(
        clashes
            .iter()
            .map(|issue| indices(issue.atoms()))
            .collect::<Vec<_>>(),
        [[0, 5], [1, 5], [2, 5], [3, 5]]
    );
    assert!(clashes
        .iter()
        .all(|issue| issue.kind() == ValidationIssueKind::Clash));
    // The stretched hydrogen's bond and angles from the hydrogen's side.
    let hydrogen = issues(&both, Some(&select(&[4])));
    assert_eq!(hydrogen[0].kind(), ValidationIssueKind::BondLength);
    assert!(hydrogen
        .iter()
        .all(|issue| issue.atoms().iter().any(|atom| atom.index() == 4)));
    // Every issue, each once, from the whole structure.
    let report = validate(
        both.as_structure_view(),
        None,
        &ValidationOptions::default(),
    )
    .unwrap();
    assert_eq!(report.atom_count(), 6);
    assert_eq!(report.issues_of(ValidationIssueKind::Clash).len(), 4);
    assert_eq!(report.issues_of(ValidationIssueKind::BondLength).len(), 1);
    assert!(report.issues_of(ValidationIssueKind::Valence).is_empty());
    assert!(issues(&both, Some(&select(&[]))).is_empty());
}

#[test]
fn crystal_structures_stay_quiet() {
    for path in [
        "mmcif/1ACJ.cif",
        "mmcif/1CRN.cif",
        "mmcif/1EHZ.cif",
        "mmcif/1EMA.cif",
        "mmcif/1IRO.cif",
        "mmcif/2ITO.cif",
        "mmcif/3PTB.cif",
        "mmcif/6OIM.cif",
        "mmcif/9UOH.cif",
        "pdb/1CRN.pdb",
        "pdb/1IRO.pdb",
    ] {
        let structure = fixture(path);
        assert_eq!(issues(&structure, None), [], "{path}");
    }
    // 1AKE's issues are its Ap5A inhibitor's: a stretched P–O bond and two
    // wide P–O–P angles.
    let adenylate_kinase = fixture("mmcif/1AKE.cif");
    let found = issues(&adenylate_kinase, None);
    assert_eq!(
        kinds(&found),
        [
            ValidationIssueKind::BondLength,
            ValidationIssueKind::Angle,
            ValidationIssueKind::Angle
        ]
    );
    for issue in &found {
        for &atom in issue.atoms() {
            let residue = adenylate_kinase.topology().atom_at(atom).unwrap().residue();
            assert_eq!(residue.unwrap().name(), "AP5");
        }
    }
}

#[test]
fn chain_breaks_leave_polymers_quiet_and_collapsed_hydrogens_are_reported() {
    // Crambin without residue 10: the residues beside the gap are short of
    // valence, as the file leaves them.
    let text = std::fs::read_to_string(format!(
        "{}/tests/fixtures/pdb/1CRN.pdb",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap();
    let gapped = text
        .lines()
        .filter(|line| !(line.starts_with("ATOM") && &line[22..26] == "  10"))
        .collect::<Vec<_>>()
        .join("\n");
    let broken = read(&gapped, true);
    assert_eq!(broken.atom_count(), 327 - 11);
    assert_eq!(issues(&broken, None), []);

    // 1K1H, a solution NMR structure, has methyl hydrogens 0.4–0.5 Å from
    // their carbons.
    let duplex = fixture("mmcif/1K1H.cif");
    let found = issues(&duplex, None);
    let short = found
        .iter()
        .filter_map(|issue| match issue {
            ValidationIssue::BondLength { length, ideal, .. } => {
                Some(angstrom(length) / angstrom(ideal))
            }
            _ => None,
        })
        .collect::<Vec<_>>();
    assert!(short.len() >= 12, "{found:?}");
    assert!(short.iter().all(|ratio| *ratio < 0.75), "{short:?}");
}

/// The valence issues of `structure` with a polymer's open valences
/// reported: residue name and number, atom name, valence, and the valences
/// the atom's element and charge take. Asserts that no other issue is found
/// that the default options do not find.
fn open_valences(structure: &Structure) -> Vec<(String, String, usize, Vec<u8>)> {
    let options = ValidationOptions::default().with_open_polymer_valences_reported(true);
    assert!(options.open_polymer_valences_reported());
    let report = validate(structure.as_structure_view(), None, &options).unwrap();
    let rest = |issues: &[ValidationIssue]| {
        issues
            .iter()
            .filter(|issue| issue.kind() != ValidationIssueKind::Valence)
            .cloned()
            .collect::<Vec<_>>()
    };
    assert_eq!(rest(report.issues()), rest(&issues(structure, None)));
    report
        .issues_of(ValidationIssueKind::Valence)
        .iter()
        .map(|issue| {
            let ValidationIssue::Valence {
                atom,
                valence,
                allowed,
            } = issue
            else {
                panic!("a valence issue: {issue:?}");
            };
            let atom = structure.topology().atom_at(*atom).unwrap();
            let residue = atom.residue().unwrap();
            let name = atom.atom_site().unwrap().metadata().auth_atom_id();
            (
                format!("{} {}", residue.name(), residue.author_seq_id().unwrap()),
                name.unwrap().to_owned(),
                *valence,
                allowed.to_vec(),
            )
        })
        .collect()
}

#[test]
fn open_polymer_valences_are_reported_on_request() {
    // 1ZNF, a zinc finger in solution, carries every hydrogen. Its charged
    // side chains, its capped ends, and the cysteines and histidines that
    // hold the zinc have complete valences.
    let text = std::fs::read_to_string(format!(
        "{}/tests/fixtures/pdb/1ZNF-model1.pdb",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap();
    let whole = read(&text, true);
    assert_eq!(whole.atom_count(), 424);
    assert_eq!(open_valences(&whole), []);

    // Without phenylalanine 10 the chain is open on both sides of the gap,
    // which the default options leave unreported.
    let without = |dropped: &dyn Fn(&str) -> bool| {
        let kept = text
            .lines()
            .filter(|line| !(line.starts_with("ATOM") && dropped(line)))
            .collect::<Vec<_>>()
            .join("\n");
        read(&kept, true)
    };
    let broken = without(&|line| &line[17..26] == "PHE A  10");
    assert_eq!(broken.atom_count(), 424 - 20);
    assert_eq!(issues(&broken, None), []);
    assert_eq!(
        open_valences(&broken),
        [
            ("SER 9".to_owned(), "C".to_owned(), 3, vec![4]),
            ("VAL 11".to_owned(), "N".to_owned(), 2, vec![3]),
        ]
    );

    // A hydrogen that the file lacks is no open valence: its carbon counts
    // it as an implicit hydrogen.
    let short = without(&|line| &line[12..26] == " HB2 LEU A   5");
    assert_eq!(short.atom_count(), 424 - 1);
    assert_eq!(open_valences(&short), []);
}

#[test]
fn options_and_selections_are_checked() {
    assert_eq!(
        ValidationOptions::default()
            .with_clash_fraction(-0.1)
            .unwrap_err(),
        ValidationError::InvalidOption(ValidationOption::ClashFraction)
    );
    assert_eq!(
        ValidationOptions::default()
            .with_bond_tolerance(f64::NAN)
            .unwrap_err()
            .to_string(),
        "The bond length tolerance is negative or not finite."
    );
    assert_eq!(
        ValidationOptions::default()
            .with_angle_tolerance(Quantity::new(1.0, ANGSTROM))
            .unwrap_err()
            .to_string(),
        "The angle tolerance is not an angle from 0 to 180 degrees."
    );
    let options = ValidationOptions::default()
        .with_metal_clash_fraction(0.5)
        .unwrap()
        .with_angle_tolerance(Quantity::new(30.0, DEGREE))
        .unwrap();
    assert_eq!(options.metal_clash_fraction(), 0.5);
    assert!((options.angle_tolerance().value_in(DEGREE).unwrap() - 30.0).abs() < 1e-12);

    // A tighter bond tolerance reports a bond the default allows.
    let long = structure("CC", &[[0.0, 0.0, 0.0], [1.7, 0.0, 0.0]]);
    assert_eq!(issues(&long, None), []);
    let strict = ValidationOptions::default()
        .with_bond_tolerance(0.05)
        .unwrap();
    let report = validate(long.as_structure_view(), None, &strict).unwrap();
    assert_eq!(kinds(report.issues()), [ValidationIssueKind::BondLength]);

    let other = structure("C", &[[0.0, 0.0, 0.0]]);
    let foreign = AtomSelection::all(other.shared_topology());
    let error = validate(
        long.as_structure_view(),
        Some(&foreign),
        &ValidationOptions::default(),
    )
    .unwrap_err();
    assert_eq!(
        error.to_string(),
        "The atom selection has a different topology layout."
    );
}
