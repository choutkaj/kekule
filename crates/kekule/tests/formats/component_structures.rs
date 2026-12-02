use std::collections::BTreeMap;

use kekule::components::{
    Component, ComponentCoordinatePreference, ComponentCoordinates, ComponentInterpretIssue,
    ComponentInterpretOptions, ComponentInterpretation, ComponentLibrary,
};
use kekule::diagnostics::DiagnosticKind;
use kekule::math::Point3;
use kekule::mmcif;
use kekule::molecule::BondOrder;
use kekule::stereo::{cip, StereoDescriptor, StereoElementKind};
use kekule::units::{Quantity, ANGSTROM};

/// The text of a bundled dictionary entry, as downloaded from the RCSB
/// (`https://files.rcsb.org/ligands/download/<ID>.cif`); tools/components
/// records the files and their checksums.
fn entry_text(id: &str) -> String {
    let path = format!("{}/data/components/{id}.cif", env!("CARGO_MANIFEST_DIR"));
    std::fs::read_to_string(&path).unwrap_or_else(|error| panic!("{path}: {error}"))
}

fn component(text: &str) -> Component {
    let document = mmcif::parse_str(text, Default::default()).expect("entry parses");
    Component::from_mmcif_block(&document.blocks()[0]).expect("entry reads")
}

/// Asserts two positions agree to rounding, in any length unit.
fn assert_close(left: Option<Quantity<Point3>>, right: Option<Quantity<Point3>>) {
    let [left, right] = [left, right].map(|point| {
        let point = point.unwrap().into_unit(ANGSTROM).unwrap().into_value();
        [point.x, point.y, point.z]
    });
    for (left, right) in left.into_iter().zip(right) {
        assert!((left - right).abs() < 1e-9, "{left} and {right}");
    }
}

fn options(coordinates: ComponentCoordinatePreference) -> ComponentInterpretOptions {
    ComponentInterpretOptions::default().with_coordinates(coordinates)
}

/// The CIP descriptor of each configuration of the structure, by the
/// dictionary names of the center or of the double bond's atoms.
fn descriptors(
    interpretation: &ComponentInterpretation,
) -> BTreeMap<Vec<String>, StereoDescriptor> {
    let topology = interpretation.topology();
    let instance = topology.instances().next().expect("one molecule");
    let names = topology
        .atom_sites()
        .map(|site| {
            let atom = site.atom().id();
            assert_eq!(atom.instance(), instance.id());
            (
                atom.atom(),
                site.metadata().label_atom_id().unwrap().to_owned(),
            )
        })
        .collect::<BTreeMap<_, _>>();
    let mut molecule = instance.molecule().clone();
    molecule.perceive().unwrap();
    cip::assign_cip_descriptors(&mut molecule, Default::default()).unwrap();
    let ranked = molecule.perception().cip().unwrap();
    molecule
        .stereo_elements()
        .filter_map(|(id, element)| {
            let mut key = match &element.kind {
                StereoElementKind::Tetrahedral(stereo) => vec![names[&stereo.center].clone()],
                StereoElementKind::DoubleBond(stereo) => {
                    vec![names[&stereo.left].clone(), names[&stereo.right].clone()]
                }
                _ => return None,
            };
            key.sort();
            Some((key, ranked.cip_descriptor(id)?))
        })
        .collect()
}

/// The configurations the entry states, keyed as in [`descriptors`].
fn stated(component: &Component) -> BTreeMap<Vec<String>, StereoDescriptor> {
    let atoms = component.atoms();
    let centers = atoms
        .iter()
        .filter_map(|atom| Some((vec![atom.name().to_owned()], atom.stereo()?)));
    let bonds = component.bonds().iter().filter_map(|bond| {
        let mut key = bond
            .atoms()
            .map(|index| atoms[index].name().to_owned())
            .to_vec();
        key.sort();
        Some((key, bond.stereo()?))
    });
    centers.chain(bonds).collect()
}

/// The configurations the entry states at atoms other than phosphorus, and
/// the mismatches its phosphorus configurations give: the terminal oxygens of
/// a phosphate interchange by proton transfer and resonance, so its
/// phosphorus is no stereocenter, whatever the dictionary states.
fn stated_without_phosphorus(
    component: &Component,
) -> (
    BTreeMap<Vec<String>, StereoDescriptor>,
    Vec<ComponentInterpretIssue>,
) {
    let phosphorus = |name: &str| {
        component
            .atom(name)
            .is_some_and(|(_, atom)| atom.element().symbol() == "P")
    };
    let (mut mismatches, kept): (Vec<_>, Vec<_>) = stated(component)
        .into_iter()
        .partition(|(key, _)| key.len() == 1 && phosphorus(&key[0]));
    // The report names them in the entry's atom order.
    mismatches.sort_by_key(|(key, _)| component.atom(&key[0]).map(|(index, _)| index));
    let mismatches = mismatches
        .into_iter()
        .map(
            |(atom_names, stated)| ComponentInterpretIssue::StereoMismatch {
                atom_names,
                stated: Some(stated),
                perceived: None,
            },
        )
        .collect();
    (kept.into_iter().collect(), mismatches)
}

#[test]
fn ideal_coordinates_give_the_stated_stereo() {
    // Alanine's and threonine's centers, the ribose of ATP, both riboses of
    // NAD, the amino acid, ribose, and sulfonium of SAM, and chlorophyll a's
    // centers and its E double bond. The dictionary also states the
    // phosphorus configurations of ATP and NAD.
    for (id, count, phosphorus) in [
        ("ALA", 1, 0),
        ("THR", 2, 0),
        ("ATP", 4, 2),
        ("NAD", 8, 1),
        ("SAM", 6, 0),
        ("CLA", 6, 0),
    ] {
        let component = component(&entry_text(id));
        let interpretation = component.interpret(Default::default()).unwrap();
        assert_eq!(
            interpretation.report().coordinates(),
            ComponentCoordinates::Ideal,
            "{id}"
        );
        let (stated, mut mismatches) = stated_without_phosphorus(&component);
        assert_eq!(
            (stated.len(), mismatches.len()),
            (count, phosphorus),
            "{id}"
        );
        let mut issues = interpretation.report().issues().to_vec();
        let order = |issue: &ComponentInterpretIssue| format!("{issue:?}");
        issues.sort_by_key(order);
        mismatches.sort_by_key(order);
        assert_eq!(issues, mismatches, "{id}");
        assert_eq!(descriptors(&interpretation), stated, "{id}");
    }
}

#[test]
fn the_stated_configurations_are_read() {
    let atp = component(&entry_text("ATP"));
    let stereo = |name: &str| atp.atom(name).unwrap().1.stereo();
    assert_eq!(stereo("C1'"), Some(StereoDescriptor::R));
    assert_eq!(stereo("C3'"), Some(StereoDescriptor::S));
    assert_eq!(stereo("N9"), None);
    let chlorophyll = component(&entry_text("CLA"));
    let double_bonds = chlorophyll
        .bonds()
        .iter()
        .filter_map(|bond| {
            let [a, b] = bond.atoms().map(|index| chlorophyll.atoms()[index].name());
            Some((a, b, bond.stereo()?))
        })
        .collect::<Vec<_>>();
    assert_eq!(double_bonds, [("C2", "C3", StereoDescriptor::E)]);
}

#[test]
fn bundled_entries_differ_from_their_stated_stereo_only_where_known() {
    let mut mismatches = Vec::new();
    for component in ComponentLibrary::bundled().components() {
        let interpretation = component.interpret(Default::default()).unwrap();
        assert_eq!(
            interpretation.report().coordinates(),
            ComponentCoordinates::Ideal
        );
        for issue in interpretation.report().issues() {
            if let ComponentInterpretIssue::StereoMismatch {
                atom_names,
                stated,
                perceived,
            } = issue
            {
                mismatches.push((component.id(), atom_names.join("-"), *stated, *perceived));
            }
        }
    }
    use StereoDescriptor::{R, S};
    // The dictionary states configurations at phosphate phosphorus atoms,
    // whose terminal oxygens interchange, so they are no stereocenters, and
    // one at the iron-bound nitrogen of heme c.
    fn phosphate(
        id: &'static str,
        atom: &str,
        stated: StereoDescriptor,
    ) -> (
        &'static str,
        String,
        Option<StereoDescriptor>,
        Option<StereoDescriptor>,
    ) {
        (id, atom.to_owned(), Some(stated), None)
    }
    assert_eq!(
        mismatches,
        [
            phosphate("ACO", "P1A", S),
            phosphate("ACO", "P2A", S),
            phosphate("ADP", "PA", S),
            phosphate("ATP", "PB", R),
            phosphate("ATP", "PA", R),
            phosphate("COA", "P1A", S),
            phosphate("COA", "P2A", S),
            phosphate("FAD", "PA", R),
            phosphate("FAD", "P", R),
            ("HEC", "NA".to_owned(), Some(R), None),
            phosphate("NAD", "PA", S),
            phosphate("NAI", "PA", S),
            phosphate("NAI", "PN", S),
            phosphate("NAP", "PA", R),
            phosphate("NDP", "PA", S),
            phosphate("NDP", "PN", S),
            phosphate("TPP", "PA", S),
        ]
    );
}

#[test]
fn variants_keep_only_the_coordinates_their_bonds_fit() {
    let library = ComponentLibrary::bundled();
    for (id, hydrogen) in [("ASP", "HD1"), ("GLU", "HE1")] {
        let variant = library.variants(id).next().unwrap();
        // The hydrogen moved to the other oxygen of the acid.
        let (_, atom) = variant.atom(hydrogen).unwrap();
        assert_eq!(atom.position(ComponentCoordinates::Ideal), None);
        assert_eq!(atom.position(ComponentCoordinates::Model), None);
        let error = variant.interpret(Default::default()).unwrap_err();
        assert_eq!(error.kind(), DiagnosticKind::InvalidValue);
    }
    // The histidine tautomers only lose a hydrogen.
    for variant in library.variants("HIS") {
        let interpretation = variant.interpret(Default::default()).unwrap();
        assert_eq!(interpretation.report().issues(), []);
    }
}

#[test]
fn the_structure_is_one_residue_with_dictionary_names() {
    let component = component(&entry_text("ATP"));
    let interpretation = component.interpret(Default::default()).unwrap();
    let structure = interpretation.structure();
    let topology = structure.topology();
    assert_eq!(topology.instances().len(), 1);
    assert_eq!(structure.atom_count(), component.atoms().len());
    assert_eq!(topology.chains().len(), 1);
    let chain = topology.chains().next().unwrap();
    assert_eq!(chain.label_id(), "A");
    assert_eq!(chain.residues().len(), 1);
    let residue = chain.residues().next().unwrap();
    assert_eq!(residue.name(), "ATP");
    assert_eq!(residue.label_seq_id(), Some(1));
    for (site, atom) in topology.atom_sites().zip(component.atoms()) {
        assert_eq!(site.metadata().label_atom_id(), Some(atom.name()));
        assert_eq!(site.metadata().auth_atom_id(), Some(atom.name()));
        assert_close(
            structure.position(site.atom().id()),
            atom.position(ComponentCoordinates::Ideal),
        );
    }
    // Every hydrogen is listed, so none is implicit.
    let mut molecule = topology.instances().next().unwrap().molecule().clone();
    let hydrogens = molecule
        .atoms()
        .filter(|(_, atom)| atom.element().atomic_number() == 1)
        .count();
    assert_eq!(hydrogens, 16);
    molecule.perceive().unwrap();
    assert!(molecule
        .atom_ids()
        .all(|atom| molecule.implicit_hydrogens(atom) == Some(0)));
}

#[test]
fn model_coordinates_are_chosen_or_used_when_ideal_ones_are_missing() {
    let text = entry_text("ATP");
    let atp = component(&text);
    let model = atp
        .interpret(options(ComponentCoordinatePreference::Model))
        .unwrap();
    assert_eq!(model.report().coordinates(), ComponentCoordinates::Model);
    let (stated_elsewhere, phosphorus) = stated_without_phosphorus(&atp);
    assert_eq!(model.report().issues().len(), phosphorus.len());
    assert!(phosphorus
        .iter()
        .all(|issue| model.report().issues().contains(issue)));
    let first = model.topology().atom_sites().next().unwrap().atom().id();
    assert_close(
        model.structure().position(first),
        atp.atoms()[0].position(ComponentCoordinates::Model),
    );
    assert_eq!(descriptors(&model), stated_elsewhere);

    // An entry flagged as lacking ideal coordinates.
    let flag = "_chem_comp.pdbx_ideal_coordinates_missing_flag  N";
    assert!(text.contains(flag));
    let flagged =
        component(&text.replace(flag, "_chem_comp.pdbx_ideal_coordinates_missing_flag  Y"));
    assert!(!flagged.has_coordinates(ComponentCoordinates::Ideal));
    assert!(flagged.atoms()[0]
        .position(ComponentCoordinates::Ideal)
        .is_none());
    let interpretation = flagged.interpret(Default::default()).unwrap();
    assert_eq!(
        interpretation.report().coordinates(),
        ComponentCoordinates::Model
    );
    let names = atp
        .atoms()
        .iter()
        .map(|atom| atom.name().to_owned())
        .collect::<Vec<_>>();
    let mut expected = vec![ComponentInterpretIssue::ModelCoordinatesUsed { atom_names: names }];
    expected.extend(phosphorus.iter().cloned());
    assert_eq!(interpretation.report().issues(), expected);
    let error = flagged
        .interpret(options(ComponentCoordinatePreference::Ideal))
        .unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::InvalidValue);

    // One atom without ideal coordinates.
    let ideal = "-0.830  -0.418   3.647";
    assert!(text.contains(ideal));
    let partial = component(&text.replace(ideal, "?       ?        ?    "));
    let interpretation = partial.interpret(Default::default()).unwrap();
    let mut expected = vec![ComponentInterpretIssue::ModelCoordinatesUsed {
        atom_names: vec!["C1'".to_owned()],
    }];
    expected.extend(phosphorus);
    assert_eq!(interpretation.report().issues(), expected);
    let error = partial
        .interpret(options(ComponentCoordinatePreference::Ideal))
        .unwrap_err();
    assert!(
        error
            .to_string()
            .contains("Atom \"C1'\" of component \"ATP\" has no ideal coordinates."),
        "{error}"
    );
}

#[test]
fn heme_is_one_molecule_with_dative_iron_bonds() {
    let heme = component(&entry_text("HEM"));
    assert_eq!(heme.model_coordinates_source(), Some("3IA3"));
    let interpretation = heme.interpret(Default::default()).unwrap();
    let topology = interpretation.topology();
    assert_eq!(topology.instances().len(), 1);
    let molecule = topology.instances().next().unwrap().molecule();
    assert_eq!(molecule.atom_count(), 75);
    let atom_id = |name: &str| molecule.atom_ids().nth(heme.atom(name).unwrap().0).unwrap();
    for nitrogen in ["NA", "NB", "NC", "ND"] {
        let bond = molecule
            .bond_between(atom_id("FE"), atom_id(nitrogen))
            .unwrap();
        assert_eq!(molecule.bond(bond).unwrap().order(), BondOrder::Dative);
    }
    let charge = |name: &str| molecule.atom(atom_id(name)).unwrap().formal_charge();
    assert_eq!(
        ["FE", "NA", "NB", "NC", "ND", "O2A", "O2D"].map(charge),
        [0, -1, 0, -1, 0, 0, 0]
    );
    // The entry charges the propionate oxygens that carry its hydrogens.
    assert_eq!(
        interpretation.report().issues(),
        [
            ComponentInterpretIssue::ChargesUnknown {
                atom_names: vec!["FE".to_owned()]
            },
            ComponentInterpretIssue::ChargeChanged {
                atom_name: "O2A".to_owned(),
                stated: -1,
                charge: 0
            },
            ComponentInterpretIssue::ChargeChanged {
                atom_name: "O2D".to_owned(),
                stated: -1,
                charge: 0
            },
        ]
    );
    molecule.clone().perceive().unwrap();
}

#[test]
fn a_contradicted_configuration_is_reported_and_not_replaced() {
    // Alanine stated R, whose coordinates are S.
    let row = "ALA CA  CA  C 0 1 N N S";
    let text = entry_text("ALA");
    assert!(text.contains(row));
    let alanine = component(&text.replace(row, "ALA CA  CA  C 0 1 N N R"));
    assert_eq!(
        alanine.atom("CA").unwrap().1.stereo(),
        Some(StereoDescriptor::R)
    );
    let interpretation = alanine.interpret(Default::default()).unwrap();
    assert_eq!(
        interpretation.report().issues(),
        [ComponentInterpretIssue::StereoMismatch {
            atom_names: vec!["CA".to_owned()],
            stated: Some(StereoDescriptor::R),
            perceived: Some(StereoDescriptor::S),
        }]
    );
    assert_eq!(
        descriptors(&interpretation),
        BTreeMap::from([(vec!["CA".to_owned()], StereoDescriptor::S)])
    );
}

#[test]
fn an_invalid_valence_leaves_the_structure_without_stereo() {
    // A bond from alanine's methyl carbon to its amine nitrogen.
    let row = "ALA OXT HXT SING N N 12 
";
    let text = entry_text("ALA");
    assert!(text.contains(row));
    let alanine = component(&text.replace(
        row,
        &format!(
            "{row}ALA N   CB  SING N N 13 
"
        ),
    ));
    let interpretation = alanine.interpret(Default::default()).unwrap();
    let [ComponentInterpretIssue::CoordinateStereoValenceUnsupported { atom_name, error }] =
        interpretation.report().issues()
    else {
        panic!("{:?}", interpretation.report().issues());
    };
    assert_eq!(atom_name, "N");
    assert_eq!(error.violations.len(), 2);
    let molecule = interpretation
        .topology()
        .instances()
        .next()
        .unwrap()
        .molecule();
    assert_eq!(molecule.stereo_elements().count(), 0);
    let text = interpretation.report().issues()[0].to_string();
    assert!(text.starts_with("Atom \"N\" has valence 4"), "{text}");
    assert!(text.ends_with(" The structure has no stereo."), "{text}");
}

#[test]
fn invalid_coordinates_and_stereo_fail_to_read() {
    let text = entry_text("ALA");
    for (from, to, message) in [
        (
            "ALA CA  CA  C 0 1 N N S",
            "ALA CA  CA  C 0 1 N N X",
            "Atom \"CA\" of component \"ALA\" has unknown stereo configuration \"X\".",
        ),
        (
            "-0.966 0.493  1.500",
            "abc    0.493  1.500",
            "Atom \"N\" of component \"ALA\" has invalid coordinate \"abc\".",
        ),
        (
            "-0.966 0.493  1.500",
            "?      0.493  1.500",
            "Atom \"N\" of component \"ALA\" lacks a coordinate.",
        ),
    ] {
        assert!(text.contains(from), "{from}");
        let document = mmcif::parse_str(&text.replace(from, to), Default::default()).unwrap();
        let error = Component::from_mmcif_block(&document.blocks()[0]).unwrap_err();
        assert_eq!(error.kind(), DiagnosticKind::InvalidValue);
        assert!(error.to_string().contains(message), "{error}");
    }
}

#[test]
fn issue_texts_are_sentences() {
    let names = |names: &[&str]| names.iter().map(|name| (*name).to_owned()).collect();
    let issues = [
        ComponentInterpretIssue::ModelCoordinatesUsed {
            atom_names: names(&["C1"]),
        },
        ComponentInterpretIssue::ChargesUnknown {
            atom_names: names(&["FE1", "FE2", "FE3"]),
        },
        ComponentInterpretIssue::ChargeChanged {
            atom_name: "O2A".to_owned(),
            stated: -1,
            charge: 0,
        },
        ComponentInterpretIssue::StereoMismatch {
            atom_names: names(&["C2", "C3"]),
            stated: Some(StereoDescriptor::E),
            perceived: Some(StereoDescriptor::Z),
        },
        ComponentInterpretIssue::StereoMismatch {
            atom_names: names(&["PA"]),
            stated: None,
            perceived: Some(StereoDescriptor::S),
        },
        ComponentInterpretIssue::StereoMismatch {
            atom_names: names(&["NA"]),
            stated: Some(StereoDescriptor::R),
            perceived: None,
        },
    ];
    let texts = issues.iter().map(ToString::to_string).collect::<Vec<_>>();
    assert_eq!(
        texts,
        [
            "Atom \"C1\" has no ideal coordinates. The structure has the model coordinates.",
            "Atoms \"FE1\", \"FE2\" and \"FE3\" have no stated charge. They are read as neutral.",
            "Atom \"O2A\" cannot hold the stated charge -1 with its bonds and hydrogens. It has charge 0.",
            "The bond between atoms \"C2\" and \"C3\" is Z in the coordinates but E in the dictionary.",
            "Atom \"PA\" is S in the coordinates but has no configuration in the dictionary.",
            "Atom \"NA\" has no configuration in the coordinates but is R in the dictionary.",
        ]
    );
}
