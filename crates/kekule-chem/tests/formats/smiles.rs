//! SMILES interpretation: CXSMILES radicals and fields, grammar errors,
//! source aromaticity and bracket radicals.

use kekule_chem::perception::Perception;
use kekule_chem::smiles;
use kekule_core::diagnostics::{DiagnosticKind, FormatError, FormatStage, SourceLocation};
use kekule_core::molecule::AtomRadical;
use kekule_core::topology::AtomIndex;

use crate::support::read_smiles;
use crate::support::{aromatic_bond, chain_text, perceive, read_smiles_components};
use kekule_chem::perception::Perceived;
use kekule_chem::smiles as smiles_api;
use kekule_core::molecule::{BondOrder, ImplicitHydrogens};
use kekule_core::stereo::{StereoCarrier, StereoElementKind, TetrahedralOrientation};
use kekule_core::topology::BondIndex;
use std::num::{NonZeroU16, NonZeroU32};

fn byte_offset(error: &FormatError) -> usize {
    error
        .location()
        .and_then(|location| location.column())
        .expect("SMILES failures carry a byte column")
        - 1
}

#[test]
fn cxsmiles_radicals_preserve_electron_occupancy_and_explicit_spin() {
    for (code, electrons, spin) in [
        (1, 1, None),
        (2, 2, None),
        (3, 2, Some(1)),
        (4, 2, Some(3)),
        (5, 3, None),
        (6, 3, Some(2)),
        (7, 3, Some(4)),
    ] {
        for base in ["C".to_owned(), format!("[CH{}]", 4 - electrons)] {
            let source = format!("{base} |^{code}:0| radical");
            let interpretation = smiles::read_record(&source).unwrap();
            assert!(interpretation.omitted_cx_fields.is_empty());
            let molecule = interpretation.topology;
            let atom = molecule.atom(AtomIndex::new(0)).unwrap();
            assert_eq!(
                atom.radical(),
                AtomRadical::new(electrons, spin),
                "{source}"
            );
            let perception = Perception::perceive(&molecule).unwrap();
            assert_eq!(
                molecule
                    .atom(AtomIndex::new(0))
                    .unwrap()
                    .hydrogens()
                    .represented_count()
                    + perception
                        .valence()
                        .and_then(|valence| valence.inferred_hydrogen_count(AtomIndex::new(0)))
                        .unwrap(),
                4 - electrons
            );
        }
    }
    let source = "C(.O)N |^1:2,^2:1|";
    let interpreted = smiles::read_record(source).unwrap();
    let topology = &interpreted.topology;
    assert_eq!(
        topology.atom(AtomIndex::new(2)).unwrap().radical(),
        AtomRadical::new(1, None)
    );
    assert_eq!(
        topology.atom(AtomIndex::new(1)).unwrap().radical(),
        AtomRadical::new(2, None)
    );
    assert_eq!(topology.atom(AtomIndex::new(0)).unwrap().radical(), None);
}

#[test]
fn cxsmiles_rejects_ambiguous_invalid_and_unsupported_chemical_fields() {
    use DiagnosticKind::*;
    use FormatStage::{Interpret, Parse};

    // Field text starts at byte 14 of `F[C@H](Cl)Br |...|`.
    for (fields, stage, kind, offset) in [
        ("^0:1", Parse, InvalidValue, 15),
        ("^8:1", Parse, InvalidValue, 15),
        ("^1:", Parse, Syntax, 17),
        ("^1:4", Interpret, InvalidReference, 14),
        ("^1:-1", Parse, Syntax, 17),
        ("^1:1,1", Interpret, Inconsistent, 14),
        ("^1:1,^2:1", Interpret, Inconsistent, 19),
        ("a:1,1", Interpret, Inconsistent, 14),
        ("a:1,&2:1", Interpret, Inconsistent, 18),
        ("a:0", Interpret, Chemistry, 14),
        ("&:1", Parse, Syntax, 15),
        ("&999999999999999999999999999999:1", Parse, InvalidValue, 15),
        ("&1:1,", Parse, Syntax, 19),
        ("&1:1,,r", Parse, Syntax, 19),
        ("r,r", Interpret, Inconsistent, 16),
        ("r:0", Interpret, Unsupported, 14),
        ("&1:1,unknown:0", Interpret, Unsupported, 19),
        ("w:0.0", Interpret, Unsupported, 14),
        ("C:0.0", Interpret, Unsupported, 14),
        ("(0,0,0)", Interpret, Unsupported, 14),
    ] {
        let source = format!("F[C@H](Cl)Br |{fields}|");
        let error = smiles::read_record(&source).unwrap_err();
        assert_eq!(
            (error.stage(), error.kind(), byte_offset(&error)),
            (stage, kind, offset),
            "{source}: {error}"
        );
        if error.stage() == Interpret {
            assert!(error.message().contains("CXSMILES"), "{source}: {error}");
        }
    }
}

#[test]
fn malformed_smiles_grammar_is_rejected_by_the_document_parser() {
    for (input, kind, offset) in [
        ("C(", DiagnosticKind::Syntax, 2),
        ("C1", DiagnosticKind::Syntax, 2),
        ("C%1", DiagnosticKind::Syntax, 1),
        ("C%a1", DiagnosticKind::Syntax, 1),
        ("C=", DiagnosticKind::Syntax, 1),
        ("=C", DiagnosticKind::Syntax, 0),
        ("C..C", DiagnosticKind::Syntax, 2),
        ("C=1CCCCC-1", DiagnosticKind::Inconsistent, 9),
        ("[]", DiagnosticKind::Syntax, 0),
        ("[13]", DiagnosticKind::Syntax, 0),
        ("[é]", DiagnosticKind::Syntax, 0),
        ("[C@@@H]", DiagnosticKind::Unsupported, 4),
        ("[C/]", DiagnosticKind::Unsupported, 2),
        ("[*]", DiagnosticKind::Syntax, 1),
        ("[C+999]", DiagnosticKind::InvalidValue, 6),
        ("[C:]", DiagnosticKind::Syntax, 3),
        ("[Clx]", DiagnosticKind::Unsupported, 3),
        ("[si]1ccccc1", DiagnosticKind::Unsupported, 2),
        ("Cé", DiagnosticKind::Syntax, 1),
    ] {
        let parsed = std::panic::catch_unwind(|| smiles::read_record(input))
            .unwrap_or_else(|_| panic!("`{input}` panicked"));
        let error = parsed.expect_err("malformed SMILES must fail document parsing");
        assert_eq!(error.stage(), FormatStage::Parse, "{input}: {error}");
        assert_eq!(
            (error.kind(), byte_offset(&error)),
            (kind, offset),
            "{input}: {error}"
        );
        assert_eq!(
            error.location(),
            Some(SourceLocation::at_column(1, offset + 1))
        );
    }
    assert_eq!(
        smiles::read_record("C(").unwrap_err().to_string(),
        "Cannot parse the SMILES input at line 1, column 3. A branch is not closed."
    );
}

#[test]
fn smiles_interpretation_rejects_inconsistent_source_aromaticity() {
    let cases = [
        ("c", 0, "The aromatic atom has no aromatic bond."),
        ("c-C", 0, "The aromatic atom has no aromatic bond."),
        ("c-c", 0, "The aromatic atom has no aromatic bond."),
        ("c=C", 0, "The aromatic atom has no aromatic bond."),
        (
            "C:C",
            1,
            "The aromatic bond joins an atom that is not aromatic.",
        ),
        (
            "c:C",
            1,
            "The aromatic bond joins an atom that is not aromatic.",
        ),
        (
            "C:c",
            1,
            "The aromatic bond joins an atom that is not aromatic.",
        ),
    ];

    for (source, offset, message) in cases {
        let error = match smiles::read_record(source) {
            Ok(_) => panic!("inconsistent source aromaticity should fail: {source}"),
            Err(error) => error,
        };
        assert_eq!(
            error.stage(),
            FormatStage::Interpret,
            "source syntax should parse: {source}"
        );

        assert_eq!(byte_offset(&error), offset, "{source}: {error}");
        assert_eq!(error.message(), message, "{source}: {error}");
    }
}

#[test]
fn bracket_atoms_interpret_radical_electrons_without_asserting_spin() {
    for (smiles, atom_index, electrons) in [
        ("[C]", 0, 4),
        ("[C]C", 0, 3),
        ("C=[C]", 1, 2),
        ("C#[C]", 1, 1),
        ("[N]", 0, 3),
        ("[O]", 0, 2),
        ("[c]1ccccc1", 0, 1),
        ("[CH4]", 0, 0),
        ("[NH4+]", 0, 0),
        ("[CH2-]", 0, 1),
        ("[Co]", 0, 1),
        ("[Co+]", 0, 0),
        ("[Co]C", 0, 0),
        ("[H]", 0, 1),
        ("[He]", 0, 0),
        ("[BH2]", 0, 1),
        ("[BH4-]", 0, 0),
        ("[F]", 0, 1),
        ("[Cl]", 0, 1),
        ("[PH4]", 0, 1),
        ("[SH3]", 0, 1),
        ("[SH]", 0, 1),
        ("[Na+]", 0, 0),
        ("[CoH]", 0, 1),
        ("[Co+127]", 0, 0),
        ("[C+127]", 0, 131),
        ("[C-128]", 0, 0),
    ] {
        let molecule = read_smiles(smiles).expect("bracket SMILES should interpret");
        assert_eq!(
            molecule
                .atom(AtomIndex::new(atom_index))
                .expect("bracket atom")
                .radical(),
            AtomRadical::new(electrons, None),
            "{smiles}"
        );
    }

    let error = smiles::read_record("[Xx]")
        .expect_err("unsupported core element belongs to interpretation");
    assert_eq!(
        error.stage(),
        FormatStage::Interpret,
        "element spelling is valid syntax"
    );
    assert!(error.message().contains("is unknown"));
}

#[test]
fn smiles_components_follow_connectivity_across_fragments_and_branches() {
    for (source, counts) in [
        ("C1.C1", vec![2]),
        ("C(C.C)", vec![2, 1]),
        ("C(.O)N", vec![2, 1]),
        ("C1.C2.C12", vec![3]),
    ] {
        let components = read_smiles_components(source).unwrap();
        assert_eq!(
            components
                .iter()
                .map(|molecule| molecule.atom_count())
                .collect::<Vec<_>>(),
            counts,
            "{source}"
        );
        assert_eq!(
            components
                .iter()
                .map(|molecule| molecule.bond_count())
                .sum::<usize>(),
            counts.iter().sum::<usize>() - counts.len()
        );
    }
}

#[test]
fn smiles_rejects_directional_projection_that_invents_an_alkene_assertion() {
    let mut mol = read_smiles("F/C=C/C=C/C=C/F").unwrap();
    let middle = mol.stereo_elements().find_map(|(id, element)| matches!(&element.kind, StereoElementKind::DoubleBond(value) if value.bond == BondIndex::new(3)).then_some(id)).unwrap();
    crate::support::edit(&mut mol, |editor| {
        editor.remove_stereo_element(middle).unwrap();
    });
    let perception = perceive(&mol).unwrap();
    assert_eq!(mol.stereo_elements().count(), 2);
    assert!(smiles_api::write_with(
        (&mol, &perception),
        &smiles_api::SmilesWriteOptions::isomeric()
    )
    .unwrap_err()
    .message()
    .contains("would add or lose double-bond stereo"));
    assert!(smiles_api::write_with(
        (&mol, &perception),
        &smiles_api::SmilesWriteOptions::canonical()
    )
    .unwrap_err()
    .message()
    .contains("would add or lose double-bond stereo"));
}

fn aromatic_atom(perception: &Perception, atom: AtomIndex) -> bool {
    perception
        .aromaticity()
        .map(|aromaticity| aromaticity.atom_is_aromatic(atom))
        == Some(true)
}

fn inferred_hydrogens(perception: &Perception, atom: AtomIndex) -> Option<u8> {
    perception
        .valence()
        .and_then(|valence| valence.inferred_hydrogen_count(atom))
}

fn aromatic_atom_count(molecule: Perceived<'_>) -> usize {
    molecule
        .atom_indices()
        .filter(|atom| aromatic_atom(molecule.perception(), *atom))
        .count()
}

fn aromatic_bond_count(molecule: Perceived<'_>) -> usize {
    molecule
        .bond_indices()
        .filter(|bond| aromatic_bond(molecule.perception(), *bond))
        .count()
}

#[test]
fn cxsmiles_radicals_override_inference_without_overwriting_source_assertions() {
    for source in ["c1ccccc1 |^1:0|", "[c]1ccccc1 |^1:0|"] {
        let molecule = read_smiles(source).unwrap();
        let perception = perceive(&molecule).unwrap();
        assert_eq!(
            molecule.atom(AtomIndex::new(0)).unwrap().radical(),
            AtomRadical::new(1, None)
        );
        assert_eq!(
            perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(AtomIndex::new(0))),
            Some(0)
        );
        assert_eq!(
            molecule
                .atom(AtomIndex::new(0))
                .unwrap()
                .hydrogens()
                .represented_count(),
            0
        );
        assert_eq!(
            aromatic_atom_count(Perceived::new(&molecule, &perception).unwrap()),
            6
        );
    }
    // Import and perception must not silently rewrite contradictory source
    // assertions. The RDKit-like fixed-H valence policy is not a general
    // electronic-state validator.
    let molecule = read_smiles("[CH4] |^1:0|").unwrap();
    assert_eq!(
        molecule.atom(AtomIndex::new(0)).unwrap().radical(),
        AtomRadical::new(1, None)
    );
    assert_eq!(
        molecule.atom(AtomIndex::new(0)).unwrap().hydrogens(),
        ImplicitHydrogens::Fixed(4)
    );
    Perception::perceive(&molecule).unwrap();
    assert_eq!(
        molecule.atom(AtomIndex::new(0)).unwrap().radical(),
        AtomRadical::new(1, None)
    );
}

#[test]
fn smiles_interprets_branches_rings_brackets_and_fragments_canonically_without_perceiving() {
    let components = read_smiles_components("C(C)O.C1=CC=CC=C1.[13NH4+:7].F[C@@H](N)O")
        .expect("smiles should parse");

    assert_eq!(components.len(), 4);
    assert_eq!(
        components
            .iter()
            .map(|molecule| molecule.atom_count())
            .sum::<usize>(),
        14
    );
    assert_eq!(
        components
            .iter()
            .map(|molecule| molecule.bond_count())
            .sum::<usize>(),
        11
    );
    let bracket_atom = components[2].atom(AtomIndex::new(0)).expect("bracket atom");
    assert_eq!(bracket_atom.isotope(), NonZeroU16::new(13));
    assert_eq!(bracket_atom.hydrogens(), ImplicitHydrogens::Fixed(4));
    assert_eq!(bracket_atom.formal_charge(), 1);
    assert_eq!(bracket_atom.atom_map(), NonZeroU32::new(7));
    let chiral_atom = components[3]
        .atom(AtomIndex::new(1))
        .expect("chiral bracket atom");
    assert_eq!(chiral_atom.hydrogens(), ImplicitHydrogens::Fixed(1));
    let stereo = components[3]
        .stereo_elements()
        .map(|(_, element)| element)
        .collect::<Vec<_>>();
    assert_eq!(stereo.len(), 1);
    match &stereo[0].kind {
        StereoElementKind::Tetrahedral(tetrahedral) => {
            assert_eq!(tetrahedral.center, AtomIndex::new(1));
            assert_eq!(
                tetrahedral.orientation,
                Some(TetrahedralOrientation::CounterClockwise)
            );
            assert!(tetrahedral
                .carriers
                .contains(&StereoCarrier::ImplicitHydrogen));
        }
        other => panic!("expected tetrahedral stereo, found {other:?}"),
    }
}

#[test]
fn smiles_brackets_publish_exact_hydrogen_declarations() {
    for (source, declaration, perceived_implicit) in [
        ("C", ImplicitHydrogens::Inferred, 4),
        ("[C]", ImplicitHydrogens::Fixed(0), 0),
        ("[CH]", ImplicitHydrogens::Fixed(1), 0),
        ("[NH4+]", ImplicitHydrogens::Fixed(4), 0),
    ] {
        let molecule = read_smiles(source)
            .unwrap_or_else(|error| panic!("{source} should interpret: {error}"));
        let atom = molecule.atom(AtomIndex::new(0)).expect("source atom");
        assert_eq!(atom.hydrogens(), declaration, "{source}");

        let perception =
            perceive(&molecule).unwrap_or_else(|error| panic!("{source} should perceive: {error}"));
        assert_eq!(
            molecule
                .atom(AtomIndex::new(0))
                .expect("perceived atom")
                .hydrogens(),
            declaration,
            "perception must not rewrite {source}"
        );
        assert_eq!(
            perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(AtomIndex::new(0))),
            Some(perceived_implicit),
            "{source}"
        );
    }
}

#[test]
fn metal_bound_organic_subset_halogen_keeps_rdkit_no_implicit_state() {
    let small = read_smiles("Br[Pt+2]Br").expect("platinum bromide salt parses");
    let small_perception = perceive(&small).expect("platinum bromide salt perceives");

    let bromines = small
        .atoms()
        .filter(|(_, atom)| atom.element().symbol() == "Br")
        .map(|(atom_id, atom)| {
            (
                !atom.hydrogens().is_inferred(),
                inferred_hydrogens(&small_perception, atom_id).unwrap_or(0),
            )
        })
        .collect::<Vec<_>>();
    assert_eq!(bromines, vec![(false, 0), (false, 0)]);

    let aryl_bromide = read_smiles("c1ccccc1Br").expect("aryl bromide should parse");
    perceive(&aryl_bromide).expect("aryl bromide should perceive");
    let bromine = aryl_bromide
        .atoms()
        .find_map(|(_, atom)| (atom.element().symbol() == "Br").then_some(atom))
        .expect("bromine atom");
    assert!(bromine.hydrogens().is_inferred());
}

#[test]
fn aromatic_chalcogen_bracket_atoms_localize_without_perceiving() {
    let components = read_smiles_components("[se]1cccc1.[te]1cccc1")
        .expect("aromatic selenium and tellurium bracket atoms should parse");

    let chalcogens = components
        .iter()
        .flat_map(|molecule| molecule.atoms())
        .filter(|(_, atom)| matches!(atom.element().symbol(), "Se" | "Te"))
        .map(|(_, atom)| {
            (
                atom.element().symbol().to_owned(),
                !atom.hydrogens().is_inferred(),
            )
        })
        .collect::<Vec<_>>();
    assert_eq!(
        chalcogens,
        vec![("Se".to_owned(), true), ("Te".to_owned(), true)]
    );
    assert!(components.iter().all(|molecule| molecule
        .bonds()
        .all(|(_, bond)| matches!(bond.order(), BondOrder::Single | BondOrder::Double))));
}

#[test]
fn aromatic_smiles_omitted_bonds_perceive_with_expected_hydrogens() {
    let benzene = read_smiles("c1ccccc1").expect("benzene should parse");
    assert_eq!(
        benzene
            .bonds()
            .filter(|(_, bond)| bond.order() == BondOrder::Double)
            .count(),
        3
    );
    let benzene_perception = perceive(&benzene).expect("benzene should perceive");
    for atom_id in benzene.atom_indices() {
        assert_eq!(inferred_hydrogens(&benzene_perception, atom_id), Some(1));
        assert!(aromatic_atom(&benzene_perception, atom_id));
    }

    let pyridine = read_smiles("n1ccccc1").expect("pyridine should parse");
    let pyridine_perception = perceive(&pyridine).expect("pyridine should perceive");
    assert_eq!(
        inferred_hydrogens(&pyridine_perception, AtomIndex::new(0)),
        Some(0)
    );
    for atom_id in 1..6 {
        assert_eq!(
            inferred_hydrogens(&pyridine_perception, AtomIndex::new(atom_id)),
            Some(1)
        );
    }

    let pyridinium = read_smiles("[nH+]1ccccc1").expect("pyridinium should parse");
    let pyridinium_perception = perceive(&pyridinium).expect("pyridinium should perceive");
    let nitrogen = pyridinium.atom(AtomIndex::new(0)).expect("nitrogen");
    assert!(aromatic_atom(&pyridinium_perception, AtomIndex::new(0)));
    assert_eq!(nitrogen.formal_charge(), 1);
    assert_eq!(nitrogen.radical(), None);
    assert_eq!(nitrogen.hydrogens(), ImplicitHydrogens::Fixed(1));
    assert_eq!(
        inferred_hydrogens(&pyridinium_perception, AtomIndex::new(0)),
        Some(0)
    );
    assert_eq!(
        aromatic_bond_count(Perceived::new(&pyridinium, &pyridinium_perception).unwrap()),
        pyridinium.bond_count()
    );
    assert_eq!(
        pyridinium
            .bonds()
            .filter(|(_, bond)| bond.order() == BondOrder::Double)
            .count(),
        3
    );

    for smiles in [
        "[nH]1cccc1",
        "c1ccoc1",
        "c1ccsc1",
        "c1ccc2ccccc2c1",
        "Cc1ccccc1",
        "c1ccccc1.CC",
        "C%10CCCCC%10",
    ] {
        let components = read_smiles_components(smiles)
            .unwrap_or_else(|_| panic!("supported aromatic SMILES should parse: {smiles}"));
        for molecule in &components {
            let perception = perceive(molecule).unwrap_or_else(|_| {
                panic!("supported aromatic component should perceive: {smiles}")
            });
            let written = smiles_api::write_with(
                (molecule, &perception),
                &smiles_api::SmilesWriteOptions::ordinary(),
            )
            .unwrap_or_else(|_| panic!("supported aromatic component should write: {smiles}"));
            read_smiles(&written)
                .unwrap_or_else(|_| panic!("writer output should parse: {written}"));
        }
    }
}

#[test]
fn invalid_lowercase_aromatic_ring_returns_structured_error() {
    for smiles in ["c1cccc1", "c1ccccc1.c1cccc1"] {
        let error = read_smiles_components(smiles)
            .expect_err("unlocalizable aromatic source must fail interpretation");
        assert!(chain_text(&*error).contains("cannot be localized"));
    }
}

#[test]
fn smiles_source_aromaticity_validation_preserves_supported_forms() {
    for source in [
        "cc",
        "c:c",
        "c1:c:c:c:c:c:1",
        "n1ccccc1",
        "c1ccoc1",
        "c1ccc2ccccc2c1",
        "c1ccccc1-C",
        "c1ccccc1-c1ccccc1",
    ] {
        let molecule = read_smiles(source)
            .unwrap_or_else(|_| panic!("consistent source aromaticity should publish: {source}"));

        assert!(molecule
            .bonds()
            .all(|(_, bond)| matches!(bond.order(), BondOrder::Single | BondOrder::Double)));
    }
}
