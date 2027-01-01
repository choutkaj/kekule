use crate::molfile;
use crate::molfile::parse_molfile_document;
use crate::test_fixtures::{
    perceive, read_molfile, read_molfile_with_report, MolfileInterpretationTestExt,
};
use kekule_core::diagnostics::SourceLocation;
use kekule_core::topology::AtomIndex;
use kekule_core::{molecule::ImplicitHydrogens, stereo::StereoDescriptor};

fn atom_cfg_tetrahedron(cfg: u8, fourth: Option<&str>) -> String {
    let atoms = if fourth.is_some() { 5 } else { 4 };
    let extra_atom = fourth
        .map(|symbol| format!("M  V30 15 {symbol} 0 -1 0 0\n"))
        .unwrap_or_default();
    let extra_bond = fourth.map(|_| "M  V30 4 1 99 15\n").unwrap_or_default();
    // Deliberately nonmonotonic atom serials and bond rows: parity follows
    // atom-block position, not serial number or incident-bond insertion order.
    format!("parity\nkekule\n\n  0  0  0  0  0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS {atoms} {} 0 0 0\nM  V30 BEGIN ATOM\nM  V30 99 C 0 0 0 0 CFG={cfg}\nM  V30 20 F 1 0 0 0\nM  V30 70 Cl -1 0 0 0\nM  V30 4 Br 0 1 0 0\n{extra_atom}M  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 3 1 99 4\nM  V30 1 1 99 20\nM  V30 2 1 99 70\n{extra_bond}M  V30 END BOND\nM  V30 END CTAB\nM  END\n", atoms - 1)
}

#[test]
fn v3000_atom_cfg_preserves_parity_unknown_and_atom_block_order() {
    // Reference: RDKit 2026.03.6 AssignAtomChiralTagsFromMolParity,
    // followed by rdCIPLabeler.AssignCIPLabels (the default reader only
    // retains molParity, so the explicit parity conversion is required).
    for (fourth, expected) in [
        (None, StereoDescriptor::S),
        (Some("I"), StereoDescriptor::R),
        (Some("H"), StereoDescriptor::S),
    ] {
        for cfg in 0..=3 {
            let source = atom_cfg_tetrahedron(cfg, fourth);
            let (molecule, report) = read_molfile_with_report(&source).unwrap();
            assert_eq!(report.created_stereo_elements.len(), usize::from(cfg != 0));
            if cfg == 0 {
                continue;
            }
            assert_eq!(
                molecule
                    .stereo_elements()
                    .next()
                    .unwrap()
                    .1
                    .is_explicitly_unknown(),
                cfg == 3
            );
            let mut perception = perceive(&molecule).unwrap();
            let assigned =
                kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception)
                    .unwrap();
            if cfg == 3 {
                assert!(assigned.assigned.is_empty());
            } else {
                let expected = if cfg == 1 {
                    expected
                } else if expected == StereoDescriptor::R {
                    StereoDescriptor::S
                } else {
                    StereoDescriptor::R
                };
                assert_eq!(assigned.assigned[0].descriptor, expected);
            }
            let interpreted = molfile::read_record(&source).unwrap();
            for output in [
                molfile::write_with(
                    &interpreted.structure,
                    &molfile::MolfileWriteOptions {
                        version: molfile::MolfileWriteVersion::V2000,
                        ..molfile::MolfileWriteOptions::default()
                    },
                )
                .unwrap()
                .0,
                molfile::write_with(
                    &interpreted.structure,
                    &molfile::MolfileWriteOptions {
                        version: molfile::MolfileWriteVersion::V3000,
                        ..molfile::MolfileWriteOptions::default()
                    },
                )
                .unwrap()
                .0,
            ] {
                let reread = read_molfile(&output).unwrap();
                let mut reread_perception = perceive(&reread).unwrap();
                assert_eq!(
                    kekule_chem::stereo::cip::assign_cip_descriptors(
                        &reread,
                        &mut reread_perception
                    )
                    .unwrap()
                    .assigned,
                    assigned.assigned
                );
            }
        }
    }
    for cfg in ["4", "-1", "1 CFG=1"] {
        assert!(parse_molfile_document(
            &atom_cfg_tetrahedron(1, None).replace("CFG=1", &format!("CFG={cfg}")),
            Default::default()
        )
        .is_err());
    }
}

#[test]
fn molfile_drawings_of_double_bonds_without_e_z_round_trip_unmarked() {
    // 2-methylbut-2-ene: the drawn C(CH3)2=CH bond has no configuration to
    // assert, so it reads without E/Z and writes without a crossed bond.
    let drawing = "\n  kekule\n\n  5  4  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\n    1.3300    0.0000    0.0000 C   0  0  0  0  0  0\n   -0.7000    1.2000    0.0000 C   0  0  0  0  0  0\n   -0.7000   -1.2000    0.0000 C   0  0  0  0  0  0\n    2.0000    1.2000    0.0000 C   0  0  0  0  0  0\n  1  2  2  0\n  1  3  1  0\n  1  4  1  0\n  2  5  1  0\nM  END\n";
    let interpretation = molfile::read_record(drawing).unwrap();
    assert!(interpretation
        .structure
        .topology()
        .stereo_elements()
        .next()
        .is_none());
    let written = molfile::write(&interpretation.structure).unwrap().0;
    let document = parse_molfile_document(&written, Default::default()).unwrap();
    assert!(
        document.bonds().iter().all(|bond| bond.stereo.is_none()),
        "{written}"
    );
}

#[test]
fn v3000_valence_is_source_semantics_but_unsupported_chemistry_is_interpretation_owned() {
    let valence = "\
declared valence
kekule

  0  0  0  0  0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 1 0 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0 0 0 0 VAL=4
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 END BOND
M  V30 END CTAB
M  END
";
    let document =
        parse_molfile_document(valence, Default::default()).expect("VAL is valid V3000 syntax");
    let molecule = document
        .read(false)
        .expect("VAL can be interpreted from source semantics")
        .into_molecule();
    let carbon = molecule.atom(AtomIndex::new(0)).expect("carbon");
    assert_eq!(carbon.hydrogens(), ImplicitHydrogens::Fixed(4));

    let zero_declarations = valence.replace("VAL=4", "VAL=-1");
    let document = parse_molfile_document(&zero_declarations, Default::default())
        .expect("zero-count sentinels are valid syntax");
    let molecule = document
        .read(false)
        .expect("zero-count sentinels have exact source semantics")
        .into_molecule();
    let carbon = molecule.atom(AtomIndex::new(0)).expect("carbon");
    assert_eq!(carbon.hydrogens(), ImplicitHydrogens::Fixed(0));

    let undeclared = valence.replace(" VAL=4", "");
    let document = parse_molfile_document(&undeclared, Default::default())
        .expect("undeclared atom is valid syntax");
    let molecule = document
        .read(false)
        .expect("undeclared hydrogen policy interprets")
        .into_molecule();
    assert_eq!(
        molecule
            .atom(AtomIndex::new(0))
            .expect("carbon")
            .hydrogens(),
        ImplicitHydrogens::Inferred
    );

    let unsupported = valence.replace("1 C 0 0 0 0 VAL=4", "1 Xx 0 0 0 0");
    let document = parse_molfile_document(&unsupported, Default::default())
        .expect("unknown symbol remains valid syntax");
    assert!(document
        .read(false)
        .expect_err("core element support belongs to interpretation")
        .message()
        .contains("is unknown"));
}

#[test]
fn mol_v3000_bond_block_is_optional_without_declared_bonds() {
    // RDKit 2026.03.6 `MolToV3KMolBlock` writes the first two inputs byte for
    // byte, omitting the BOND section of a CTAB without bonds, and
    // `MolFromMolBlock` reads them back. It rejects declared bonds without one.
    let ions = "\n     RDKit          2D\n\n  0  0  0  0  0  0  0  0  0  0999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 Na 0.000000 0.000000 0.000000 0 CHG=1 VAL=-1\nM  V30 2 Cl 1.000000 0.000000 0.000000 0 CHG=-1\nM  V30 END ATOM\nM  V30 END CTAB\nM  END\n";
    let methane = "\n     RDKit          2D\n\n  0  0  0  0  0  0  0  0  0  0999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0.000000 0.000000 0.000000 0\nM  V30 END ATOM\nM  V30 END CTAB\nM  END\n";
    let highlighted = methane.replace(
        "M  V30 END CTAB",
        "M  V30 BEGIN COLLECTION\nM  V30 MDLV30/HILITE ATOMS=(1 1)\nM  V30 END COLLECTION\nM  V30 END CTAB",
    );
    let hilite = molfile::MolfileUnsupported {
        content: molfile::MolfileUnsupportedContent::Collection("MDLV30/HILITE".to_owned()),
        location: SourceLocation::at_line(11),
    };
    for (input, charges, unsupported) in [
        (ions, vec![1, -1], vec![]),
        (methane, vec![0], vec![]),
        (highlighted.as_str(), vec![0], vec![hilite]),
    ] {
        let document = parse_molfile_document(input, Default::default()).unwrap();
        assert!(document.bonds().is_empty(), "{input}");
        assert_eq!(
            document
                .atoms()
                .iter()
                .map(|atom| atom.formal_charge)
                .collect::<Vec<_>>(),
            charges
        );
        assert_eq!(document.unsupported(), unsupported);
        let structure = document.read(true).unwrap().structure;
        assert_eq!(structure.topology().molecule_count(), charges.len());
        assert_eq!(structure.topology().bond_count(), 0);
    }
}
