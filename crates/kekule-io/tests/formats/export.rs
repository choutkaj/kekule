use kekule_chem::descriptors::molecular_formula;
use kekule_chem::perception::{Perceived, Perception};
use kekule_chem::smiles;
use kekule_core::molecule::{Atom, Element, ImplicitHydrogens};
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::{Topology, TopologyEditor};
use kekule_io::molfile::{self, MolfileWriteOptions, MolfileWriteVersion};
use kekule_io::sdf::{self, SdfRecordSource, SdfWriteOptions};
use std::num::NonZeroU32;

fn molecule(source: &str) -> Topology {
    smiles::read(source).unwrap()
}

/// The molecular formula of `molecule` under its default perception.
fn formula(molecule: &Topology) -> impl PartialEq + std::fmt::Debug + use<> {
    let perception = Perception::perceive(molecule).unwrap();
    molecular_formula(molecule, &perception).unwrap()
}

/// The atoms, bonds, and stereo of a topology, without its hierarchy, which
/// a Molfile reader adds and SMILES has none of.
fn graph(
    topology: &Topology,
) -> (
    Vec<kekule_core::molecule::Atom>,
    Vec<kekule_core::molecule::Bond>,
    Vec<kekule_core::stereo::StereoElement>,
) {
    (
        topology.atoms().map(|(_, atom)| atom.clone()).collect(),
        topology.bonds().map(|(_, bond)| bond.clone()).collect(),
        (topology.stereo_elements())
            .map(|(_, element)| element.clone())
            .collect(),
    )
}

#[test]
fn isomeric_export_preserves_aromatic_carbon_and_nitrogen_isotopes() {
    for source in ["[13CH]1=CC=CC=C1", "[13cH]1ccccc1", "[15nH]1cccc1"] {
        for perceive_first in [false, true] {
            let original = molecule(source);
            let perception = Perception::perceive(&original).unwrap();
            let written = if perceive_first {
                smiles::write_with(
                    (&original, &perception),
                    &smiles::SmilesWriteOptions::isomeric(),
                )
            } else {
                smiles::write_with(&original, &smiles::SmilesWriteOptions::isomeric())
            }
            .unwrap();
            let restored = molecule(&written);
            assert_eq!(
                original
                    .atoms()
                    .filter_map(|(_, atom)| atom.isotope())
                    .collect::<Vec<_>>(),
                restored
                    .atoms()
                    .filter_map(|(_, atom)| atom.isotope())
                    .collect::<Vec<_>>(),
                "{source} -> {written}"
            );
            assert_eq!(
                formula(&original),
                formula(&restored),
                "{source} -> {written}"
            );
        }
    }
}

#[test]
fn bracket_metadata_export_preserves_the_perceived_hydrogen_count() {
    for (symbol, map, isotope, charge) in [
        ("C", Some(7), None, 0),
        ("C", None, Some(13), 0),
        ("N", None, None, 1),
        ("O", Some(3), Some(18), 0),
    ] {
        let atom = Atom::new(Element::from_symbol(symbol).unwrap())
            .with_atom_map(map.and_then(NonZeroU32::new))
            .with_isotope(isotope.and_then(std::num::NonZeroU16::new))
            .with_formal_charge(charge);
        let mut editor = TopologyEditor::new();
        editor.add_atom(atom).unwrap();
        let (original, _) = editor.finish().unwrap();
        let empty = Perception::empty(&original);
        let unperceived = (&original, &empty);
        for options in [
            smiles::SmilesWriteOptions::ordinary(),
            smiles::SmilesWriteOptions::isomeric(),
        ] {
            let error = smiles::write_with(unperceived, &options).unwrap_err();
            assert_eq!(
                error.kind(),
                kekule_core::diagnostics::DiagnosticKind::MissingPerception
            );
        }
        if map.is_some() || charge != 0 {
            let error = smiles::write_with(unperceived, &smiles::SmilesWriteOptions::canonical())
                .unwrap_err();
            assert_eq!(
                error.kind(),
                kekule_core::diagnostics::DiagnosticKind::MissingPerception
            );
        }
        let perception = Perception::perceive(&original).unwrap();
        let perceived = (&original, &perception);
        for options in [
            smiles::SmilesWriteOptions::ordinary(),
            smiles::SmilesWriteOptions::isomeric(),
        ] {
            let written = smiles::write_with(perceived, &options).unwrap();
            let restored = molecule(&written);
            assert_eq!(
                formula(&original),
                formula(&restored),
                "{symbol} -> {written}"
            );
            assert_eq!(
                restored
                    .atoms()
                    .next()
                    .unwrap()
                    .1
                    .atom_map()
                    .map(NonZeroU32::get),
                map
            );
        }
    }
}

#[test]
fn canonical_hydrogen_collapse_requires_a_known_parent_count() {
    let inferred = molecule("[H]C");
    let empty = Perception::empty(&inferred);
    let unperceived = (&inferred, &empty);
    let error =
        smiles::write_with(unperceived, &smiles::SmilesWriteOptions::canonical()).unwrap_err();
    assert_eq!(
        error.kind(),
        kekule_core::diagnostics::DiagnosticKind::MissingPerception
    );
    assert_eq!(
        error.message(),
        "The molecule has no valence perception. Perceive it first."
    );
    // The perceived molecule, and one whose counts are fixed.
    let fixed = molecule("[H][CH3]");
    let inferred_perception = Perception::perceive(&inferred).unwrap();
    let fixed_perception = Perception::empty(&fixed);
    for (original, perception) in [
        (&inferred, &inferred_perception),
        (&fixed, &fixed_perception),
    ] {
        let original = Perceived::new(original, perception).unwrap();
        let written = smiles::write_with(
            (original.topology(), original.perception()),
            &smiles::SmilesWriteOptions::canonical(),
        )
        .unwrap();
        assert_eq!(written, "C");
        let restored = molecule(&written);
        let perception = Perception::perceive(&restored).unwrap();
        let restored = Perceived::new(&restored, &perception).unwrap();
        assert_eq!(
            molecular_formula(original.topology(), original.perception()).unwrap(),
            molecular_formula(restored.topology(), restored.perception()).unwrap()
        );
    }
}

#[test]
fn canonical_bracket_hydrogens_are_materialized_after_explicit_perception() {
    let mut editor = TopologyEditor::new();
    let carbon = Atom::new(Element::from_symbol("C").unwrap()).with_atom_map(NonZeroU32::new(7));
    editor.add_atom(carbon).unwrap();
    let (methane, _) = editor.finish().unwrap();
    let empty = Perception::empty(&methane);
    assert!(
        smiles::write_with((&methane, &empty), &smiles::SmilesWriteOptions::canonical()).is_err()
    );
    let perception = Perception::perceive(&methane).unwrap();
    let methane = Perceived::new(&methane, &perception).unwrap();
    let written = smiles::write_with(
        (methane.topology(), methane.perception()),
        &smiles::SmilesWriteOptions::canonical(),
    )
    .unwrap();
    assert_eq!(written, "[CH4:7]");
    let restored = molecule(&written);
    let perception = Perception::perceive(&restored).unwrap();
    let restored = Perceived::new(&restored, &perception).unwrap();
    assert_eq!(
        molecular_formula(methane.topology(), methane.perception()).unwrap(),
        molecular_formula(restored.topology(), restored.perception()).unwrap()
    );
}

#[test]
fn unperceived_organic_and_fixed_bracket_atoms_remain_writeable() {
    for source in [
        "C",
        "N",
        "O",
        "F",
        "[NH4+]",
        "[Na+]",
        "[13CH4]",
        "N[C@H](O)C",
        "F/C=C/F",
    ] {
        let original = molecule(source);
        let written =
            smiles::write_with(&original, &smiles::SmilesWriteOptions::isomeric()).unwrap();
        let restored = molecule(&written);
        assert_eq!(restored.formal_charge(), original.formal_charge());
        assert_eq!(
            restored.stereo_elements().count(),
            original.stereo_elements().count()
        );
    }
}

#[test]
fn minimum_formal_charge_round_trips_without_overflow() {
    let parsed = molecule("[C-128]");
    let atom = Atom::new(Element::from_symbol("C").unwrap())
        .with_formal_charge(i8::MIN)
        .with_hydrogens(ImplicitHydrogens::Fixed(0));
    let mut editor = TopologyEditor::new();
    editor.add_atom(atom).unwrap();
    let (constructed, _) = editor.finish().unwrap();
    for original in [parsed, constructed] {
        for options in [
            smiles::SmilesWriteOptions::ordinary(),
            smiles::SmilesWriteOptions::isomeric(),
            smiles::SmilesWriteOptions::canonical(),
        ] {
            let written = smiles::write_with(&original, &options).unwrap();
            assert_eq!(molecule(&written).formal_charge(), i64::from(i8::MIN));
        }
    }
}

#[test]
fn molfile_control_text_in_positional_headers_is_not_a_terminator() {
    let original = molecule("CO");
    for version in [MolfileWriteVersion::V2000, MolfileWriteVersion::V3000] {
        let written = molfile::write_with(
            &original,
            &MolfileWriteOptions {
                version,
                ..MolfileWriteOptions::default()
            },
        )
        .unwrap()
        .0;
        for header in 0..3 {
            let mut lines = written.lines().collect::<Vec<_>>();
            lines[header] = "M  END";
            let read = molfile::read_record(&lines.join("\n")).unwrap();
            assert_eq!(read.structure.topology().atom_count(), 2);
        }
    }
}

#[test]
fn sdf_control_text_title_round_trips_or_is_rejected_before_writing() {
    let mol = molfile::write_with(
        &molecule("CO"),
        &molfile::MolfileWriteOptions {
            version: molfile::MolfileWriteVersion::V2000,
            ..molfile::MolfileWriteOptions::default()
        },
    )
    .unwrap()
    .0;
    let structure = molfile::read(&mol).unwrap();
    for version in [MolfileWriteVersion::V2000, MolfileWriteVersion::V3000] {
        let options = SdfWriteOptions::from(MolfileWriteOptions {
            version,
            ..MolfileWriteOptions::default()
        });
        let record = SdfRecordSource {
            title: "M  END",
            ..SdfRecordSource::structure(&structure)
        };
        let written = sdf::write_with([record], &options).unwrap().0;
        let records = sdf::records(written.as_bytes())
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
        assert_eq!(records.len(), 1);
        assert_eq!(records[0].molfile.title, "M  END");
        assert_eq!(records[0].molfile.structure.topology().atom_count(), 2);
        for title in ["$$$$", " $$$$ "] {
            let record = SdfRecordSource {
                title,
                ..SdfRecordSource::structure(&structure)
            };
            let mut output = Vec::new();
            assert!(sdf::write_to_with(&mut output, [record], &options).is_err());
            assert!(output.is_empty());
        }
    }
}

#[test]
fn v3000_preserves_fixed_zero_hydrogens_without_changing_inferred_or_nonzero_counts() {
    for source in [
        "[C]", "[O]", "[N]", "[H]", "[13C]", "[O-]", "[C]C", "[CH]", "C",
    ] {
        // Exercise the H declaration independently of SMILES radical inference.
        // MOL represents these atom states without a radical assertion; it cannot
        // preserve the unspecified spin of under-coordinated bracket atoms.
        let original = molecule(source);
        let ids = original.atom_indices().collect::<Vec<_>>();
        let mut editor = original.edit();
        for id in ids {
            editor.atom_mut(id).unwrap().set_radical(None);
        }
        let (original, _) = editor.finish().unwrap();
        let written = molfile::write_with(
            &original,
            &molfile::MolfileWriteOptions {
                version: molfile::MolfileWriteVersion::V3000,
                ..molfile::MolfileWriteOptions::default()
            },
        )
        .unwrap()
        .0;
        let restored = molfile::read(&written).unwrap().topology().clone();
        assert_eq!(graph(&original), graph(&restored), "{source} -> {written}");
        assert_eq!(
            formula(&original),
            formula(&restored),
            "{source} -> {written}"
        );
    }
}

#[test]
fn automatic_molfile_and_sdf_promotion_preserve_zero_hydrogens_on_repeated_molecules() {
    let atom =
        Atom::new(Element::from_symbol("C").unwrap()).with_hydrogens(ImplicitHydrogens::Fixed(0));
    let mut editor = TopologyEditor::new();
    for _ in 0..1_000 {
        editor.add_atom(atom.clone()).unwrap();
    }
    let (topology, _) = editor.finish().unwrap();
    let structure = Structure::new(topology, Positions::zeros(1_000)).unwrap();
    let molfile = molfile::write(&structure).unwrap().0;
    let sdf = sdf::write(&[structure]).unwrap().0;
    assert!(molfile.contains("V3000"));
    assert!(sdf.contains("V3000"));
    let molfile_structure = molfile::read(&molfile).unwrap();
    let sdf_structure = sdf::read(&sdf).unwrap();
    for restored in [molfile_structure, sdf_structure] {
        assert_eq!(restored.topology().molecule_count(), 1_000);
        assert!(restored
            .topology()
            .atoms()
            .all(|(_, atom)| atom.hydrogens() == ImplicitHydrogens::Fixed(0)));
        let topology = restored.topology();
        let perception = Perception::perceive(topology).unwrap();
        for molecule in topology.molecules() {
            let atom = molecule.atom_indices()[0];
            assert_eq!(
                perception
                    .valence()
                    .and_then(|valence| valence.inferred_hydrogen_count(atom)),
                Some(0)
            );
        }
    }
}
