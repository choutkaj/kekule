use kekule_core::diagnostics::{
    DiagnosticKind, Format, FormatErrorDetail, FormatStage, Severity, SourceLocation,
};
use kekule_core::math::Point3;
use kekule_core::molecule::{BondOrder, Element, ImplicitHydrogens};
use kekule_core::topology::AtomIndex;
use kekule_core::units::{Length, LengthUnit};
use kekule_io::xyz::{
    self, XyzFrameSelection, XyzRead, XyzReadOptions, XyzStructureSetInterpretOptions,
    XyzWriteOptions,
};

use crate::support::{issue_containing, issue_messages};

const WATER: &str = "3\nwater\nO 0.000 0.000 0.000\nH 0.957 0.000 0.000\nH -0.240 0.927 0.000\n";

/// The note of every frame read without bond order perception.
const ORDERS_UNKNOWN: &str = "The XYZ file states no bond orders or charges. Bonds are read as \
                              single or dative, and atoms as neutral.";

fn interpret(text: &str, options: XyzReadOptions) -> XyzRead {
    xyz::read(text, &options).unwrap()
}

/// The failure to read `text`, which parses but does not interpret.
fn interpret_error(text: &str, options: XyzReadOptions) -> kekule_core::diagnostics::FormatError {
    let error = xyz::read(text, &options).unwrap_err();
    assert_eq!(error.stage(), FormatStage::Interpret, "{error}");
    error
}

fn index(row: u32) -> AtomIndex {
    AtomIndex::new(row)
}

#[test]
fn benzene_infers_single_bonds_and_fixes_hydrogens_at_zero() {
    // A regular hexagon of carbons (C-C 1.39 A) with hydrogens 1.08 A out.
    let mut text = String::from("12\nbenzene\n");
    for (radius, element) in [(1.39, "C"), (2.47, "H")] {
        for k in 0..6 {
            let angle = f64::from(k) * std::f64::consts::PI / 3.0;
            text.push_str(&format!(
                "{element} {:.4} {:.4} 0.0\n",
                radius * angle.cos(),
                radius * angle.sin()
            ));
        }
    }
    let interpretation = interpret(&text, Default::default());
    let topology = interpretation.structure.topology();
    assert_eq!(topology.molecule_count(), 1);
    assert_eq!(topology.atom_count(), 12);
    assert_eq!(topology.bond_count(), 12);
    let report = &interpretation;
    assert_eq!(report.inferred_bonds.len(), 12);
    assert!(report
        .inferred_bonds
        .iter()
        .all(|bond| bond.order == BondOrder::Single));
    assert_eq!(issue_messages(&report.issues), [ORDERS_UNKNOWN]);
    assert_eq!(report.issues[0].severity(), Severity::Note);
    // Dense atom order is the atom-line order.
    for row in 0..12 {
        let element = topology.atom(index(row)).unwrap().element();
        assert_eq!(element, if row < 6 { Element::C } else { Element::H });
    }
    for (_, atom) in topology.atoms() {
        assert_eq!(atom.hydrogens(), ImplicitHydrogens::Fixed(0));
    }
    let bond = report.inferred_bonds[0];
    assert_eq!(bond.atoms, [index(0), index(1)]);
    assert!((bond.distance.as_angstrom() - 1.39).abs() < 1e-3);
    assert!((bond.cutoff.as_angstrom() - (0.76 + 0.76 + 0.45)).abs() < 1e-12);
    assert_eq!(report.bond_tolerance(), Length::from_angstrom(0.3));
    assert_eq!(report.long_bond_tolerance(), Length::from_angstrom(0.45));
}

#[test]
fn interleaved_molecules_keep_atom_line_order() {
    // Two waters 3 A apart, listed oxygens first.
    let text = "6\n\nO 0 0 0\nO 3 0 0\nH 0.96 0 0\nH 3.96 0 0\nH -0.24 0.93 0\nH 2.76 0.93 0\n";
    let interpretation = interpret(text, Default::default());
    let topology = interpretation.structure.topology();
    assert_eq!(topology.molecule_count(), 2);
    assert_eq!(topology.bond_count(), 4);
    let molecule_of = |row| topology.molecule_of(index(row)).unwrap().index();
    assert_eq!(molecule_of(0), molecule_of(2));
    assert_eq!(molecule_of(0), molecule_of(4));
    assert_eq!(molecule_of(1), molecule_of(3));
    assert_ne!(molecule_of(0), molecule_of(1));
    let positions = interpretation.structure.positions();
    let x = |row: usize| {
        positions
            .get(row)
            .unwrap()
            .scaled(Length::from_nm(1.0).as_angstrom())
            .x
    };
    assert!((x(1) - 3.0).abs() < 1e-12 && (x(3) - 3.96).abs() < 1e-12);
    assert_eq!(topology.residues().count(), 2);
    assert!(topology.residues().all(|residue| residue.name() == "UNL"));
}

#[test]
fn metal_ligand_contacts_are_dative_and_close_contacts_unbonded() {
    let text = "4\n\nFe 0 0 0\nCl 2.2 0 0\nHe 5 5 5\nHe 5.3 5 5\n";
    let interpretation = interpret(text, Default::default());
    let report = &interpretation;
    assert_eq!(report.inferred_bonds.len(), 1);
    assert_eq!(report.inferred_bonds[0].order, BondOrder::Dative);
    assert_eq!(interpretation.structure.topology().molecule_count(), 3);
    assert_eq!(
        issue_messages(&report.issues),
        [
            ORDERS_UNKNOWN,
            "Atoms 3 and 4 are only 0.30 Å apart. They are not bonded."
        ]
    );
    let contact = &report.issues[1];
    assert_eq!(contact.severity(), Severity::Warning);
    assert_eq!(contact.atoms(), [index(2), index(3)]);
}

#[test]
fn elements_without_a_covalent_radius_use_the_reported_fallback() {
    let interpretation = interpret("2\n\nEs 0 0 0\nEs 9 0 0\n", Default::default());
    let report = &interpretation;
    assert_eq!(
        report.fallback_covalent_radius(),
        Length::from_angstrom(0.77)
    );
    assert_eq!(
        issue_messages(&report.issues),
        [
            ORDERS_UNKNOWN,
            "Atom 1 (Es) has no tabulated covalent radius. Its bonds use the fallback radius.",
            "Atom 2 (Es) has no tabulated covalent radius. Its bonds use the fallback radius.",
        ]
    );
    for (issue, atom) in report.issues[1..].iter().zip([index(0), index(1)]) {
        assert_eq!(issue.severity(), Severity::Warning);
        assert_eq!(issue.atoms(), [atom]);
    }
}

#[test]
fn element_tokens_accept_any_case_and_atomic_numbers() {
    let interpretation = interpret(
        "3\n\nc 0 0 0\nCL 1.76 0 0\n6 -1.5 0 0\n",
        Default::default(),
    );
    let topology = interpretation.structure.topology();
    let elements = (0..3)
        .map(|row| topology.atom(index(row)).unwrap().element())
        .collect::<Vec<_>>();
    assert_eq!(
        elements,
        [Element::C, Element::from_symbol("Cl").unwrap(), Element::C]
    );
    let error = interpret_error("1\n\nXx 0 0 0\n", Default::default());
    assert_eq!(
        (error.format(), error.kind()),
        (Format::Xyz, DiagnosticKind::InvalidValue)
    );
    assert_eq!(error.location().unwrap().line(), 3);
}

#[test]
fn extra_columns_fail_unless_reported_as_omitted() {
    let text = "1\nProperties=species:S:1:pos:R:3:charge:R:1\nHe 0 0 0 0.5\n";
    let error = interpret_error(text, Default::default());
    assert_eq!(error.kind(), DiagnosticKind::Unsupported);
    assert_eq!(error.location().unwrap().line(), 3);
    let options = XyzReadOptions {
        lenient: true,
        ..XyzReadOptions::default()
    };
    let interpretation = interpret(text, options);
    let issues = &interpretation.issues;
    assert_eq!(
        issue_messages(issues),
        [
            ORDERS_UNKNOWN,
            "The columns after the coordinates of atom 1 at line 3 are not read."
        ]
    );
    let omission = &issues[1];
    assert_eq!(omission.severity(), Severity::Warning);
    assert_eq!(
        (omission.atoms(), omission.location()),
        (&[index(0)][..], Some(SourceLocation::at_line(3)))
    );
    assert_eq!(
        interpretation.comment,
        "Properties=species:S:1:pos:R:3:charge:R:1"
    );
    // The columns of several atom lines are one issue.
    let text = "2\nProperties=species:S:1:pos:R:3:charge:R:1\nHe 0 0 0 0.5\nHe 9 0 0 -0.5\n";
    let interpretation = interpret(text, options);
    let issues = &interpretation.issues;
    assert_eq!(
        issue_messages(issues),
        [
            ORDERS_UNKNOWN,
            "The columns after the coordinates of 2 atoms from line 3 are not read."
        ]
    );
    assert_eq!(
        (issues[1].atoms(), issues[1].location()),
        (&[index(0), index(1)][..], Some(SourceLocation::at_line(3)))
    );
}

#[test]
fn frame_selection_follows_the_request() {
    let two = format!("{WATER}{}", WATER.replace("water", "second"));
    let error = interpret_error(&two, Default::default());
    assert_eq!(error.kind(), DiagnosticKind::Inconsistent);
    let first = interpret(
        &two,
        XyzReadOptions {
            frame: XyzFrameSelection::First,
            ..XyzReadOptions::default()
        },
    );
    assert_eq!(first.frame, 0);
    let second = interpret(
        &two,
        XyzReadOptions {
            frame: XyzFrameSelection::Index(1),
            ..XyzReadOptions::default()
        },
    );
    assert_eq!((second.frame, second.comment.as_str()), (1, "second"));
    let error = interpret_error(
        &two,
        XyzReadOptions {
            frame: XyzFrameSelection::Index(2),
            ..XyzReadOptions::default()
        },
    );
    assert_eq!(
        error.detail(),
        Some(&FormatErrorDetail::UnknownRequestedModel {
            model_id: "2".into()
        })
    );
    let error = interpret_error("", Default::default());
    assert_eq!(error.detail(), Some(&FormatErrorDetail::NoCoordinateModels));
}

#[test]
fn frames_of_the_same_connectivity_form_a_structure_set() {
    let stretched = "3\nstretched\nO 0 0 0\nH 1.0 0 0\nH -0.25 0.95 0\n";
    let document = xyz::parse_str(&format!("{WATER}{stretched}"), Default::default()).unwrap();
    let interpretation = document
        .interpret_structure_set(Default::default())
        .unwrap();
    let set = interpretation.structure_set();
    assert_eq!(set.len(), 2);
    assert_eq!(interpretation.reports().len(), 2);
    assert_eq!(interpretation.reports()[1].comment, "stretched");
    let x = set.get(1).unwrap().positions().get(1).unwrap();
    assert!((x.scaled(Length::from_nm(1.0).as_angstrom()).x - 1.0).abs() < 1e-12);
    // An XYZ file states no time or step; each frame's coordinates are its
    // geometry's.
    assert!(set
        .iter()
        .all(|geometry| geometry.time().is_none() && geometry.step().is_none()));
    assert_eq!(set.topology().atom_count(), 3);
    assert_eq!(set.topology().bond_count(), 2);
    let frames = [
        [[0.0, 0.0, 0.0], [0.957, 0.0, 0.0], [-0.24, 0.927, 0.0]],
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [-0.25, 0.95, 0.0]],
    ];
    for (geometry, frame) in set.iter().zip(frames) {
        assert_points(geometry.positions(), frame);
    }

    let selected = document
        .interpret_structure_set(XyzStructureSetInterpretOptions {
            frames: Some(vec![1]),
            ..XyzStructureSetInterpretOptions::default()
        })
        .unwrap();
    assert_eq!(selected.reports()[0].frame, 1);
    assert_eq!(selected.reports()[0].comment, "stretched");
    assert_eq!(selected.structure_set().len(), 1);
    assert_points(
        selected.structure_set().get(0).unwrap().positions(),
        frames[1],
    );
    assert!(document
        .interpret_structure_set(XyzStructureSetInterpretOptions {
            frames: Some(Vec::new()),
            ..XyzStructureSetInterpretOptions::default()
        })
        .is_err());
    let error = document
        .interpret_structure_set(XyzStructureSetInterpretOptions {
            frames: Some(vec![0, 0]),
            ..XyzStructureSetInterpretOptions::default()
        })
        .unwrap_err();
    assert!(matches!(
        error.detail(),
        Some(FormatErrorDetail::DuplicateRequestedModel { .. })
    ));
}

#[test]
fn frames_that_disagree_fail_the_structure_set() {
    let dissociated = "3\n\nO 0 0 0\nH 0.957 0 0\nH -2.4 9.3 0\n";
    let document = xyz::parse_str(&format!("{WATER}{dissociated}"), Default::default()).unwrap();
    let error = document
        .interpret_structure_set(Default::default())
        .unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Inconsistent);
    assert_eq!(
        error.detail(),
        Some(&FormatErrorDetail::InconsistentTopology {
            model_id: "1".into()
        })
    );
    let other_atoms = "3\n\nS 0 0 0\nH 0.957 0 0\nH -0.24 0.927 0\n";
    let document = xyz::parse_str(&format!("{WATER}{other_atoms}"), Default::default()).unwrap();
    let error = document
        .interpret_structure_set(Default::default())
        .unwrap_err();
    assert_eq!(
        error.detail(),
        Some(&FormatErrorDetail::InconsistentAtomSet {
            model_id: "1".into()
        })
    );
}

#[test]
fn length_units_scale_bond_inference() {
    let bohr = "2\n\nH 0 0 0\nH 1.4 0 0\n";
    let interpretation = interpret(
        bohr,
        XyzReadOptions {
            length_unit: LengthUnit::Bohr,
            ..XyzReadOptions::default()
        },
    );
    assert_eq!(interpretation.inferred_bonds.len(), 1);
    let distance = interpretation.inferred_bonds[0].distance;
    assert!((distance.as_bohr() - 1.4).abs() < 1e-9);
    let position = interpretation.structure.positions().get(1).unwrap();
    assert!((position.scaled(Length::from_nm(1.0).as_bohr()).x - 1.4).abs() < 1e-9);
    // Read as angstrom, the same numbers are too far apart to bond.
    assert!(interpret(bohr, Default::default())
        .inferred_bonds
        .is_empty());
}

#[test]
fn overlapping_atoms_hit_the_contact_limit() {
    let mut text = String::from("40\n\n");
    for k in 0..40 {
        text.push_str(&format!("C {} 0 0\n", f64::from(k) * 0.01));
    }
    let error = interpret_error(&text, Default::default());
    assert_eq!(error.kind(), DiagnosticKind::Limit);
    assert_eq!(
        error.limit_exceeded().unwrap().limit(),
        xyz::DEFAULT_XYZ_MAX_ATOM_CONTACTS
    );
    let options = XyzReadOptions {
        max_atom_contacts: 64,
        ..XyzReadOptions::default()
    };
    assert_eq!(
        interpret(&text, options).structure.topology().bond_count(),
        0
    );
    assert!(xyz::read(
        &text,
        &XyzReadOptions {
            max_atom_contacts: 0,
            ..XyzReadOptions::default()
        }
    )
    .is_err());
}

#[test]
fn water_boxes_partition_into_molecules() {
    let mut text = String::new();
    let mut count = 0;
    for i in 0..10 {
        for j in 0..10 {
            for k in 0..10 {
                let (x, y, z) = (f64::from(i) * 3.1, f64::from(j) * 3.1, f64::from(k) * 3.1);
                text.push_str(&format!(
                    "O {x} {y} {z}\nH {} {y} {z}\nH {} {} {z}\n",
                    x + 0.957,
                    x - 0.24,
                    y + 0.927
                ));
                count += 3;
            }
        }
    }
    let text = format!("{count}\nbox\n{text}");
    let interpretation = interpret(&text, Default::default());
    let topology = interpretation.structure.topology();
    assert_eq!(topology.molecule_count(), 1000);
    assert_eq!(topology.bond_count(), 2000);
    // Identical waters are one unique molecule.
    assert_eq!(topology.unique_molecules().len(), 1);
}

#[test]
fn later_frames_keep_element_errors_and_locate_mismatches() {
    // An invalid element in a later frame fails as it would in the first.
    let document = xyz::parse_str(
        &format!("{WATER}3\n\nXx 0 0 0\nH 1 0 0\nH 0 1 0\n"),
        Default::default(),
    )
    .unwrap();
    let error = document
        .interpret_structure_set(Default::default())
        .unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::InvalidValue);
    assert_eq!(error.location().unwrap().line(), 8);
    // Mismatches name the frame's count line.
    let document = xyz::parse_str(
        &format!("{WATER}3\n\nS 0 0 0\nH 0.957 0 0\nH -0.24 0.927 0\n"),
        Default::default(),
    )
    .unwrap();
    let error = document
        .interpret_structure_set(Default::default())
        .unwrap_err();
    assert_eq!(error.location().unwrap().line(), 6);
    let document = xyz::parse_str(
        &format!("{WATER}3\n\nO 0 0 0\nH 0.957 0 0\nH -2.4 9.3 0\n"),
        Default::default(),
    )
    .unwrap();
    let error = document
        .interpret_structure_set(Default::default())
        .unwrap_err();
    assert!(matches!(
        error.detail(),
        Some(FormatErrorDetail::InconsistentTopology { .. })
    ));
    assert_eq!(error.location().unwrap().line(), 6);
}

#[test]
fn coordinates_beyond_the_grid_range_fail() {
    let error = interpret_error("2\n\nC 0 0 0\nC 2e15 0 0\n", Default::default());
    assert_eq!(error.kind(), DiagnosticKind::InvalidValue);
    assert_eq!(error.location().unwrap().line(), 4);
    // Far apart but indexable atoms are simply unbonded.
    let interpretation = interpret("2\n\nC 0 0 0\nC 1e14 0 0\n", Default::default());
    assert_eq!(interpretation.structure.topology().molecule_count(), 2);
}

#[test]
fn xyz_structures_export_to_pdb_and_mmcif_when_implicit_hydrogens_are_omitted() {
    use kekule_core::diagnostics::{UnrepresentablePolicy, WriteOmission};
    use kekule_io::mmcif::{self, MmcifWriteOptions};
    use kekule_io::pdb::{self, PdbWriteOptions};

    // XYZ lists every atom, so every count is fixed at zero.
    let structure = interpret(WATER, Default::default()).structure;
    let omitted = [WriteOmission::ImplicitHydrogens { atoms: 3 }];

    assert_eq!(
        pdb::write(&structure, Default::default())
            .unwrap_err()
            .kind(),
        DiagnosticKind::Unsupported
    );
    let options = PdbWriteOptions {
        implicit_hydrogens: UnrepresentablePolicy::Omit,
        ..PdbWriteOptions::default()
    };
    let (text, report) = pdb::write(&structure, options).unwrap();
    assert_eq!(report.omissions, omitted);
    let reread = pdb::parse_str(&text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap();
    assert_eq!(reread.topology().atom_count(), 3);
    assert_eq!(reread.topology().bond_count(), 2);

    assert_eq!(
        mmcif::write([&structure], Default::default())
            .unwrap_err()
            .kind(),
        DiagnosticKind::Unsupported
    );
    let options = MmcifWriteOptions {
        implicit_hydrogens: UnrepresentablePolicy::Omit,
        ..MmcifWriteOptions::default()
    };
    let (text, report) = mmcif::write([&structure], options.clone()).unwrap();
    assert_eq!(report.omissions, omitted);
    let reread = mmcif::parse_str(&text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap();
    assert_eq!(reread.topology().atom_count(), 3);
    // `write_to` returns the same report.
    let mut sink = Vec::new();
    let streamed = mmcif::write_to(&mut sink, [&structure], options).unwrap();
    assert_eq!(streamed.omissions, omitted);
    assert_eq!(String::from_utf8(sink).unwrap(), text);
}

#[test]
fn omitting_implicit_hydrogens_still_rejects_other_chemistry() {
    use kekule_core::diagnostics::UnrepresentablePolicy;
    use kekule_core::structure::{Positions, Structure};
    use kekule_io::mmcif::{self, MmcifWriteOptions};
    use kekule_io::pdb::{self, PdbWriteOptions};

    // Carbon-13 is an isotope neither format can name.
    let topology = kekule_chem::smiles::read("[13CH4]", &Default::default())
        .unwrap()
        .topology;
    let structure = Structure::new(topology, Positions::zeros(1)).unwrap();
    let pdb_options = PdbWriteOptions {
        implicit_hydrogens: UnrepresentablePolicy::Omit,
        ..PdbWriteOptions::default()
    };
    let error = pdb::write(&structure, pdb_options).unwrap_err();
    assert!(error.message().contains("isotope"), "{error}");
    let mmcif_options = MmcifWriteOptions {
        implicit_hydrogens: UnrepresentablePolicy::Omit,
        ..MmcifWriteOptions::default()
    };
    let error = mmcif::write([&structure], mmcif_options).unwrap_err();
    assert!(error.message().contains("isotope"), "{error}");
}

fn water_atoms(stretch: f64) -> Vec<xyz::XyzAtom> {
    vec![
        xyz::XyzAtom::new(Element::O, Point3::new(0.0, 0.0, 0.0)),
        xyz::XyzAtom::new(Element::H, Point3::new(stretch, 0.0, 0.0)),
        xyz::XyzAtom::new(Element::H, Point3::new(-0.240, 0.927, 0.0)),
    ]
}

#[test]
fn documents_built_from_atoms_interpret_as_parsed_files() {
    let built = xyz::XyzDocument::new(vec![xyz::XyzFrame::new("water", water_atoms(0.957))]);
    let parsed = xyz::parse_str(WATER, Default::default()).unwrap();
    assert_eq!(built.frames()[0].atoms()[1].element(), "H");
    assert_eq!(built.frames()[0].atoms()[1].extra(), None);
    let from_atoms = built.interpret_structure_set(Default::default()).unwrap();
    let from_text = parsed.interpret_structure_set(Default::default()).unwrap();
    assert_eq!(from_atoms.reports(), from_text.reports());
    assert_eq!(from_atoms.topology().bond_count(), 2);
    for row in 0..3 {
        let atoms = from_atoms.topology().atom(index(row)).unwrap();
        let text = from_text.topology().atom(index(row)).unwrap();
        assert_eq!(atoms.element(), text.element());
    }
    assert_eq!(
        from_atoms.structure_set().get(0).unwrap().positions(),
        from_text.structure_set().get(0).unwrap().positions()
    );
    // Reading the text gives the frame's report and structure.
    let read = xyz::read(WATER, &Default::default()).unwrap();
    let [report] = from_atoms.reports() else {
        panic!("one frame")
    };
    assert_eq!(
        (
            read.frame,
            &read.comment,
            &read.inferred_bonds,
            &read.bond_orders,
            &read.issues
        ),
        (
            report.frame,
            &report.comment,
            &report.inferred_bonds,
            &report.bond_orders,
            &report.issues
        )
    );
    assert_eq!(read.structure.topology(), from_atoms.topology());
    assert_eq!(
        read.structure.positions(),
        from_atoms.structure_set().get(0).unwrap().positions()
    );

    let stretched = "3\nstretched\nO 0 0 0\nH 1.0 0 0\nH -0.240 0.927 0\n";
    let built = xyz::XyzDocument::new(vec![
        xyz::XyzFrame::new("water", water_atoms(0.957)),
        xyz::XyzFrame::new("stretched", water_atoms(1.0)),
    ]);
    let parsed = xyz::parse_str(&format!("{WATER}{stretched}"), Default::default()).unwrap();
    let from_atoms = built.interpret_structure_set(Default::default()).unwrap();
    let from_text = parsed.interpret_structure_set(Default::default()).unwrap();
    assert_eq!(from_atoms.reports(), from_text.reports());
    assert_eq!(from_atoms.structure_set().len(), 2);
    for geometry in 0..2 {
        assert_eq!(
            from_atoms
                .structure_set()
                .get(geometry)
                .unwrap()
                .positions(),
            from_text.structure_set().get(geometry).unwrap().positions()
        );
    }
    for interpretation in [&from_atoms, &from_text] {
        let set = interpretation.structure_set();
        assert!(set
            .iter()
            .all(|geometry| geometry.time().is_none() && geometry.step().is_none()));
        assert_eq!(set.topology().bond_count(), 2);
        assert_points(
            set.get(1).unwrap().positions(),
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [-0.24, 0.927, 0.0]],
        );
    }
}

#[test]
fn built_atoms_and_frames_are_located_by_position_and_parsed_ones_keep_lines() {
    let parsed = xyz::parse_str(WATER, Default::default()).unwrap();
    let parsed_frame = parsed.frames()[0].clone();
    let lone = xyz::XyzAtom::new(Element::HE, Point3::new(0.0, 0.0, 0.0));
    assert_eq!(lone.location().line(), 1);
    let mut atoms = vec![lone];
    atoms.extend(parsed_frame.atoms().iter().cloned());
    let mixed = xyz::XyzFrame::new("", atoms);
    let lines = mixed
        .atoms()
        .iter()
        .map(|atom| atom.location().line())
        .collect::<Vec<_>>();
    assert_eq!(lines, [1, 3, 4, 5]);
    assert_eq!(mixed.location().line(), 1);
    let document = xyz::XyzDocument::new(vec![
        parsed_frame,
        mixed,
        xyz::XyzFrame::new("", water_atoms(0.957)),
    ]);
    let lines = document
        .frames()
        .iter()
        .map(|frame| frame.location().line())
        .collect::<Vec<_>>();
    assert_eq!(lines, [1, 2, 3]);
}

#[test]
fn built_documents_fail_as_parsing_would_reject_them() {
    for (position, line) in [
        (Point3::new(0.0, f64::NAN, 0.0), 3),
        (Point3::new(f64::INFINITY, 0.0, 0.0), 3),
        (Point3::new(0.0, 0.0, 2.0e15), 3),
    ] {
        let mut atoms = water_atoms(0.957);
        atoms[2] = xyz::XyzAtom::new(Element::H, position);
        let error = xyz::XyzDocument::new(vec![xyz::XyzFrame::new("", atoms)])
            .interpret_structure_set(Default::default())
            .unwrap_err();
        assert_eq!(error.kind(), DiagnosticKind::InvalidValue, "{position:?}");
        assert_eq!(error.location().map(|at| at.line()), Some(line));
        assert!(matches!(
            error.detail(),
            Some(FormatErrorDetail::Model { model_id }) if model_id == "0"
        ));
    }

    let document = xyz::XyzDocument::new(vec![
        xyz::XyzFrame::new("", water_atoms(0.957)),
        xyz::XyzFrame::new("", Vec::new()),
    ]);
    let error = document
        .interpret_structure_set(XyzStructureSetInterpretOptions {
            frames: Some(vec![1]),
            ..XyzStructureSetInterpretOptions::default()
        })
        .unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::InvalidValue);
    assert_eq!(error.location().map(|at| at.line()), Some(2));
    let error = document
        .interpret_structure_set(Default::default())
        .unwrap_err();
    assert!(matches!(
        error.detail(),
        Some(FormatErrorDetail::InconsistentAtomSet { model_id }) if model_id == "1"
    ));

    let error = xyz::XyzDocument::new(Vec::new())
        .interpret_structure_set(Default::default())
        .unwrap_err();
    assert!(matches!(
        error.detail(),
        Some(FormatErrorDetail::NoCoordinateModels)
    ));
}

#[test]
fn a_structure_writes_as_one_frame_under_the_set_rules() {
    use kekule_core::diagnostics::{GeometryField, UnrepresentablePolicy, WriteOmission};
    use kekule_core::math::{PeriodicCell, Vector3};

    let options = || xyz::XyzWriteOptions {
        decimal_places: 3,
        comment: "water".into(),
        ..xyz::XyzWriteOptions::default()
    };
    let mut structure = interpret(WATER, Default::default()).structure;
    let bonds = WriteOmission::Bonds { bonds: 2 };
    let (text, report) = xyz::write(&structure, options()).unwrap();
    assert_eq!(text, WATER);
    assert_eq!(report.omissions, [bonds]);

    // Occupancies are left out and reported under every policy.
    structure
        .geometry_mut()
        .set_occupancies(Some(vec![Some(0.5), None, None]))
        .unwrap();
    let (text, report) = xyz::write(&structure, options()).unwrap();
    assert_eq!(text, WATER);
    assert_eq!(
        report.omissions,
        [bonds, WriteOmission::Occupancies { structures: 1 }]
    );

    // A cell fails unless the cell policy omits it.
    let cell = PeriodicCell::orthorhombic(Vector3::new(2.0, 2.0, 2.0), [true; 3]).unwrap();
    structure.geometry_mut().set_cell(Some(cell));
    let mut written = Vec::new();
    let error = xyz::write_to(&mut written, &structure, options()).unwrap_err();
    assert!(written.is_empty());
    assert_eq!(error.kind(), DiagnosticKind::Unsupported);
    assert_eq!(error.record(), None);
    assert!(matches!(
        error.detail(),
        Some(FormatErrorDetail::UnrepresentableState(GeometryField::Cell))
    ));
    assert_eq!(
        error.to_string(),
        "Cannot write the XYZ output. The periodic cell of the structure has no XYZ representation."
    );
    let (text, report) = xyz::write(
        &structure,
        XyzWriteOptions {
            cell: UnrepresentablePolicy::Omit,
            ..options()
        },
    )
    .unwrap();
    assert_eq!(text, WATER);
    assert_eq!(
        report.omissions,
        [
            bonds,
            WriteOmission::Cell { structures: 1 },
            WriteOmission::Occupancies { structures: 1 },
        ]
    );
}

/// Asserts that `positions` are the decimal coordinates `expected` of an XYZ
/// file, in angstroms, up to the rounding of their storage in nanometres.
fn assert_points(positions: &kekule_core::structure::Positions, expected: [[f64; 3]; 3]) {
    assert_eq!(positions.len(), expected.len());
    for (index, expected) in expected.into_iter().enumerate() {
        let point = positions
            .get(index)
            .unwrap()
            .scaled(Length::from_nm(1.0).as_angstrom());
        for (actual, expected) in [point.x, point.y, point.z].into_iter().zip(expected) {
            assert!((actual - expected).abs() <= 1e-12, "{actual} != {expected}");
        }
    }
}

/// Bicyclo[1.1.1]pentane: bridgehead carbons 1.86 Å apart, each bonded to
/// three methylene carbons 1.545 Å away and one hydrogen.
fn bicyclopentane() -> String {
    let mut atoms = vec![
        ("C", [0.0, 0.0, 0.93]),
        ("C", [0.0, 0.0, -0.93]),
        ("H", [0.0, 0.0, 2.02]),
        ("H", [0.0, 0.0, -2.02]),
    ];
    let (radius, bond, tilt) = (1.234_f64, 1.09_f64, 55.0_f64.to_radians());
    for k in 0..3 {
        let angle = f64::from(k) * std::f64::consts::TAU / 3.0;
        let (x, y) = (angle.cos(), angle.sin());
        atoms.push(("C", [radius * x, radius * y, 0.0]));
        for side in [1.0, -1.0] {
            let out = radius + bond * tilt.cos();
            atoms.push(("H", [out * x, out * y, side * bond * tilt.sin()]));
        }
    }
    let mut text = format!("{}\nbicyclo[1.1.1]pentane\n", atoms.len());
    for (element, [x, y, z]) in atoms {
        text.push_str(&format!("{element} {x:.4} {y:.4} {z:.4}\n"));
    }
    text
}

#[test]
fn every_frame_reports_unknown_bond_orders_and_charges() {
    let interpretation = interpret(WATER, Default::default());
    let issues = &interpretation.issues;
    assert_eq!(issue_messages(issues), [ORDERS_UNKNOWN]);
    assert_eq!(issues[0].severity(), Severity::Note);
    assert_eq!((issues[0].location(), issues[0].atoms()), (None, &[][..]));
}

#[test]
fn bicyclopentane_bridgeheads_stay_unbonded() {
    let interpretation = interpret(&bicyclopentane(), Default::default());
    let topology = interpretation.structure.topology();
    assert_eq!(topology.bond_count(), 14);
    let report = &interpretation;
    assert!(!report
        .inferred_bonds
        .iter()
        .any(|bond| bond.atoms == [index(0), index(1)]));
    let unbonded = issue_containing(&report.issues, "near bonding distance");
    assert_eq!(
        unbonded.message(),
        "Atoms 1 and 2 are 1.86 Å apart, near bonding distance. They are not bonded."
    );
    assert_eq!(unbonded.severity(), Severity::Warning);
    assert_eq!(unbonded.atoms(), [index(0), index(1)]);
    assert!(!crate::support::has_issue(
        &report.issues,
        "more than its largest valence"
    ));
}

#[test]
fn a_long_bond_within_valence_is_kept() {
    // Dinitrogen tetroxide: the N-N bond is 1.78 A, 0.36 A beyond the
    // radii sum.
    let text = "6\nN2O4\nN 0 0 0.89\nN 0 0 -0.89\nO 1.10 0 1.43\nO -1.10 0 1.43\nO 1.10 0 -1.43\nO -1.10 0 -1.43\n";
    let interpretation = interpret(text, Default::default());
    assert_eq!(interpretation.structure.topology().bond_count(), 5);
    assert_eq!(issue_messages(&interpretation.issues), [ORDERS_UNKNOWN]);
}

#[test]
fn atoms_beyond_their_largest_valence_are_reported() {
    // Five hydrogens 1.09 A around one carbon, a trigonal bipyramid.
    let s = 1.09 * 3.0_f64.sqrt() / 2.0;
    let text = format!(
        "6\nCH5\nC 0 0 0\nH 0 0 1.09\nH 0 0 -1.09\nH 1.09 0 0\nH -0.545 {s:.4} 0\nH -0.545 -{s:.4} 0\n"
    );
    let interpretation = interpret(&text, Default::default());
    assert_eq!(interpretation.structure.topology().bond_count(), 5);
    let exceeded = issue_containing(&interpretation.issues, "more than its largest valence");
    assert_eq!(
        exceeded.message(),
        "Atom 1 (C) has 5 single bonds, more than its largest valence of 4. Its distances do \
         not give its connectivity."
    );
    assert_eq!(exceeded.severity(), Severity::Warning);
    assert_eq!(exceeded.atoms(), [index(0)]);
}

#[test]
fn alkali_metals_do_not_bond_the_carbon_of_a_chelating_carboxylate() {
    // Acetate in the xy plane with the metal on the O-C-O bisector, 2.40 A
    // (Na) or 2.80 A (K) from both oxygens.
    for (metal, oxygen_distance) in [("Na", 2.40_f64), ("K", 2.80)] {
        let y = 0.61 + (oxygen_distance.powi(2) - 1.09_f64.powi(2)).sqrt();
        let text = format!(
            "8\nacetate\nC 0 0 0\nO 1.09 0.61 0\nO -1.09 0.61 0\nC 0 -1.52 0\nH 1.03 -1.88 0\nH -0.51 -1.88 0.89\nH -0.51 -1.88 -0.89\n{metal} 0 {y:.4} 0\n"
        );
        let interpretation = interpret(&text, Default::default());
        let metal_bonds = interpretation
            .inferred_bonds
            .iter()
            .filter(|bond| bond.atoms[1] == index(7))
            .map(|bond| (bond.atoms[0], bond.order))
            .collect::<Vec<_>>();
        assert_eq!(
            metal_bonds,
            [(index(1), BondOrder::Dative), (index(2), BondOrder::Dative)],
            "{metal}"
        );
        assert!(
            interpretation.issues.iter().any(|issue| {
                issue.message().starts_with("Atoms 1 and 8 are ")
                    && issue
                        .message()
                        .ends_with(" apart, near bonding distance. They are not bonded.")
                    && issue.atoms() == [index(0), index(7)]
            }),
            "{metal}: {:#?}",
            issue_messages(&interpretation.issues)
        );
    }
}

#[test]
fn long_metal_carbon_contacts_are_reported_unbonded() {
    // The Li-C distance of methyllithium's tetramer.
    let interpretation = interpret("2\n\nLi 0 0 0\nC 0 0 2.28\n", Default::default());
    let report = &interpretation;
    assert!(report.inferred_bonds.is_empty());
    assert_eq!(
        issue_messages(&report.issues),
        [
            ORDERS_UNKNOWN,
            "Atoms 1 and 2 are 2.28 Å apart, near bonding distance. They are not bonded."
        ]
    );
    assert_eq!(report.issues[1].severity(), Severity::Warning);
    assert_eq!(report.issues[1].atoms(), [index(0), index(1)]);
}

/// A reader that counts the bytes taken from it.
struct Counting<'a> {
    bytes: &'a [u8],
    taken: std::rc::Rc<std::cell::Cell<usize>>,
}

impl std::io::Read for Counting<'_> {
    fn read(&mut self, buffer: &mut [u8]) -> std::io::Result<usize> {
        let read = std::io::Read::read(&mut self.bytes, buffer)?;
        self.taken.set(self.taken.get() + read);
        Ok(read)
    }
}

#[test]
fn the_first_frame_streams_without_the_rest_of_the_input() {
    // A complete frame, a frame cut short, and a long tail.
    let first = "1\nhelium\nHe 0 0 0\n";
    let text = format!("{first}2\n\nHe 0 0 0\n{}", "x".repeat(1 << 20));
    let taken = std::rc::Rc::new(std::cell::Cell::new(0));
    let reader = Counting {
        bytes: text.as_bytes(),
        taken: std::rc::Rc::clone(&taken),
    };
    let mut frames = xyz::frames(reader, Default::default());
    let frame = frames.next().unwrap().unwrap();
    assert_eq!(frame.comment(), "helium");
    assert_eq!(frame.atoms().len(), 1);
    // One buffer's worth at most.
    assert!(taken.get() <= 8 * 1024, "{} bytes read", taken.get());
    let set = xyz::XyzDocument::new(vec![frame])
        .interpret_structure_set(Default::default())
        .unwrap()
        .into_structure_set();
    assert_eq!(set.len(), 1);
    assert_eq!(set.topology().atom_count(), 1);
    // The second frame fails at its second atom line and ends the stream.
    let error = frames.next().unwrap().unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Syntax);
    assert_eq!(error.location().map(|at| at.line()), Some(7));
    assert!(frames.next().is_none());
    // The whole input does not parse.
    assert!(xyz::parse_str(&text, Default::default()).is_err());
}

#[test]
fn streamed_frames_are_the_parsed_frames_and_fail_as_parsing_does() {
    for text in [
        WATER,
        "2\r\n water? \r\nO 0 0 0\r\nH 0.96 0 0 0.41 charge\r\n",
        "1\rHe\rHe 0 0 0\r1\r\rNe 1 0 0",
        "1\n\nHe 0 0 0\n\n \n",
        "",
    ] {
        let streamed = xyz::frames(text.as_bytes(), Default::default())
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
        let parsed = xyz::parse_str(text, Default::default()).unwrap();
        assert_eq!(streamed, parsed.frames(), "{text:?}");
    }
    for text in [
        "x\n\n",
        "0\n\n",
        "2\n\nHe 0 0 0\n",
        "1\n\nHe 0 0\n",
        "1\n\nHe 0 nan 0\n",
        "1\n\nHe 0 0 0\n\n1\n",
        "1\n",
    ] {
        let streamed = xyz::frames(text.as_bytes(), Default::default())
            .find_map(Result::err)
            .unwrap();
        let parsed = xyz::parse_str(text, Default::default()).unwrap_err();
        assert_eq!(streamed.kind(), parsed.kind(), "{text:?}");
        assert_eq!(streamed.location(), parsed.location(), "{text:?}");
        assert_eq!(streamed.to_string(), parsed.to_string(), "{text:?}");
    }
}

#[test]
fn streamed_limits_count_the_input_read_so_far() {
    let first = "1\n\nHe 0 0 0\n";
    let text = format!("{first}{first}");
    let options = xyz::XyzParseOptions {
        max_input_bytes: first.len(),
        ..xyz::XyzParseOptions::default()
    };
    let mut frames = xyz::frames(text.as_bytes(), options);
    assert!(frames.next().unwrap().is_ok());
    let error = frames.next().unwrap().unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Limit);
    assert_eq!(error.location().map(|at| at.line()), Some(4));
    assert!(frames.next().is_none());

    let options = xyz::XyzParseOptions {
        max_atom_records: 1,
        ..xyz::XyzParseOptions::default()
    };
    let mut frames = xyz::frames(text.as_bytes(), options);
    assert!(frames.next().unwrap().is_ok());
    let error = frames.next().unwrap().unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Limit);
    assert!(frames.next().is_none());

    let error = xyz::frames(&b"1\n\xff\nHe 0 0 0\n"[..], Default::default())
        .next()
        .unwrap()
        .unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Io);
    assert_eq!(error.location().map(|at| at.line()), Some(2));
}

/// A reader of `x` without end, and no line end.
struct Endless;

impl std::io::Read for Endless {
    fn read(&mut self, buffer: &mut [u8]) -> std::io::Result<usize> {
        buffer.fill(b'x');
        Ok(buffer.len())
    }
}

#[test]
fn an_endless_line_ends_at_the_input_limit() {
    let options = xyz::XyzParseOptions {
        max_input_bytes: 64,
        ..xyz::XyzParseOptions::default()
    };
    let error = xyz::frames(Endless, options).next().unwrap().unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Limit);
    assert_eq!(error.location().map(|at| at.line()), Some(1));

    // After a complete frame, the line that runs on fails and ends the stream.
    let first = "1\n\nHe 0 0 0\n";
    let reader = std::io::Read::chain(first.as_bytes(), Endless);
    let mut frames = xyz::frames(reader, options);
    assert!(frames.next().unwrap().is_ok());
    let error = frames.next().unwrap().unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Limit);
    assert_eq!(error.location().map(|at| at.line()), Some(4));
    assert!(frames.next().is_none());
}

#[test]
fn frames_keep_comments_extra_columns_and_lines() {
    let text = "2\r\n water? \r\nO 0 0 0\r\nH 0.96 0 0 0.41 charge\r\n";
    let document = xyz::parse_str(text, xyz::XyzParseOptions::default()).unwrap();
    let [frame] = document.frames() else {
        panic!("one frame")
    };
    assert_eq!(frame.comment(), " water? ");
    assert_eq!(frame.atoms()[1].element(), "H");
    assert_eq!(frame.atoms()[1].position(), Point3::new(0.96, 0.0, 0.0));
    assert_eq!(frame.atoms()[1].extra(), Some("0.41 charge"));
    assert_eq!(frame.atoms()[0].extra(), None);
    assert_eq!(frame.atoms()[1].location().line(), 4);
}

#[test]
fn malformed_frames_fail_with_typed_kinds_and_lines() {
    for (text, kind, line) in [
        ("x\n\n", DiagnosticKind::Syntax, 1),
        ("0\n\n", DiagnosticKind::InvalidValue, 1),
        ("2\n\nHe 0 0 0\n", DiagnosticKind::Syntax, 1),
        ("1\n\nHe 0 0\n", DiagnosticKind::Syntax, 3),
        ("1\n\nHe 0 nan 0\n", DiagnosticKind::InvalidValue, 3),
        ("1\n\nHe 0 0 0\n\n1\n", DiagnosticKind::Syntax, 5),
        ("1\n", DiagnosticKind::Syntax, 1),
    ] {
        let error = xyz::parse_str(text, xyz::XyzParseOptions::default()).unwrap_err();
        assert_eq!(error.kind(), kind, "{text:?}");
        assert_eq!(error.location().map(|at| at.line()), Some(line), "{text:?}");
    }
    assert!(xyz::parse_str("", xyz::XyzParseOptions::default())
        .unwrap()
        .frames()
        .is_empty());
    assert_eq!(
        xyz::parse_str("1\n\nHe 0 0 0\n\n \n", xyz::XyzParseOptions::default())
            .unwrap()
            .frames()
            .len(),
        1
    );
}

#[test]
fn limits_bound_input_and_atom_lines() {
    let options = xyz::XyzParseOptions {
        max_atom_records: 1,
        ..xyz::XyzParseOptions::default()
    };
    let error = xyz::parse_str("2\n\nHe 0 0 0\nHe 3 0 0\n", options).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Limit);
    assert_eq!(
        error.limit_exceeded().unwrap().resource(),
        kekule_core::diagnostics::Resource::Atoms
    );
    // A huge declared count fails on the limit before allocating.
    let error =
        xyz::parse_str("18446744073709551615\n\n", xyz::XyzParseOptions::default()).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Limit);
    let options = xyz::XyzParseOptions {
        max_input_bytes: 3,
        ..xyz::XyzParseOptions::default()
    };
    let error = xyz::parse_str("1\n\nHe 0 0 0\n", options).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Limit);
}
