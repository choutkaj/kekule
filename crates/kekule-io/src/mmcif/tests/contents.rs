use crate::mmcif::{self, MmcifEntityClassifications, MmcifWriteErrorKind, MmcifWriteOptions};
use crate::provenance::{AtomProvenance, EntityKind, StructureProvenance};
use kekule_core::fixed_u32_id::FixedId;
use kekule_core::math::Point3;
use kekule_core::molecule::{Atom, BondOrder, Element};

use crate::test_fixtures::{mmcif_issue, test_positions};
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::{polymer, AtomIndex, TopologyEditor};

const SPLIT_SOURCE_CHAIN: &str = r#"
data_split_source_chain
loop_
_entity.id
_entity.type
7 polymer
loop_
_struct_asym.id
_struct_asym.entity_id
A 7
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM 1 C CA GLY A 7 1 0.0 0.0 0.0
ATOM 2 C CA ALA A 7 2 10.0 0.0 0.0
"#;

fn parse(input: &str) -> mmcif::MmcifDocument {
    mmcif::parse_str(input, Default::default()).expect("mmCIF parses")
}

#[test]
fn mmcif_writer_keeps_one_source_asym_entity_across_disconnected_molecules() {
    let interpreted = (parse(SPLIT_SOURCE_CHAIN))
        .interpret(Default::default())
        .unwrap();
    assert_eq!(interpreted.topology().molecule_count(), 2);
    assert_eq!(interpreted.topology().chains().count(), 1);
    assert!(interpreted
        .provenance()
        .atoms()
        .iter()
        .flatten()
        .all(|atom| {
            atom.entity_id() == Some("7") && atom.entity_kind() == &EntityKind::Polymer
        }));

    let written = mmcif::write(
        [{
            let mut block = mmcif::MmcifBlockSource::structure(interpreted.structure());
            block.entities =
                mmcif::MmcifEntities::Provenance(std::slice::from_ref(interpreted.provenance()));
            block
        }],
        MmcifWriteOptions::default(),
    )
    .map(|(text, _)| text)
    .expect("a source asymmetry may span disconnected molecule instances");
    let document = parse(&written);
    let block = &document.blocks()[0];
    let struct_asym = block
        .loop_with_tag("_struct_asym.id")
        .expect("writer emits structural asymmetries");
    assert_eq!(struct_asym.row_count(), 1);
    let asym_entity = struct_asym
        .value(0, "_struct_asym.entity_id")
        .unwrap()
        .optional_text()
        .unwrap();
    let atom_sites = block
        .loop_with_tag("_atom_site.label_entity_id")
        .expect("writer emits atom sites");
    assert!((0..atom_sites.row_count()).all(|row| {
        atom_sites
            .value(row, "_atom_site.label_entity_id")
            .and_then(|value| value.optional_text())
            == Some(asym_entity)
    }));

    let round_trip = document.interpret(Default::default()).unwrap();
    assert_eq!(round_trip.topology().molecule_count(), 2);
    assert_eq!(round_trip.topology().chains().count(), 1);
    assert_eq!(round_trip.topology().bond_count(), 0);
    assert!(round_trip
        .topology()
        .molecules()
        .all(|molecule| round_trip.provenance().entity_kinds(molecule) == [EntityKind::Polymer]));

    let mut generic = MmcifEntityClassifications::new();
    for molecule in 0..interpreted.topology().molecule_count() {
        generic.insert(molecule, EntityKind::Polymer).unwrap();
    }
    let generic_written = mmcif::write(
        [{
            let mut block = mmcif::MmcifBlockSource::structure(interpreted.structure());
            block.entities = mmcif::MmcifEntities::Classifications(&generic);
            block
        }],
        MmcifWriteOptions::default(),
    )
    .map(|(text, _)| text)
    .expect("consistent generic classifications represent a cross-molecule chain");
    let generic_round_trip = (parse(&generic_written))
        .interpret(Default::default())
        .unwrap();
    assert_eq!(generic_round_trip.topology().molecule_count(), 2);
    assert_eq!(generic_round_trip.topology().chains().count(), 1);

    let mut conflicting = MmcifEntityClassifications::new();
    conflicting.insert(0, EntityKind::Polymer).unwrap();
    conflicting.insert(1, EntityKind::NonPolymer).unwrap();
    // Without provenance nothing says the two residues were read as one asym,
    // so molecules stated as different kinds become asyms of their own.
    let split_written = mmcif::write(
        [{
            let mut block = mmcif::MmcifBlockSource::structure(interpreted.structure());
            block.entities = mmcif::MmcifEntities::Classifications(&conflicting);
            block
        }],
        MmcifWriteOptions::default(),
    )
    .map(|(text, _)| text)
    .expect("classifications without provenance split the chain's asyms");
    let split_round_trip = (parse(&split_written))
        .interpret(Default::default())
        .unwrap();
    let kinds = split_round_trip
        .topology()
        .molecules()
        .map(|molecule| split_round_trip.provenance().entity_kinds(molecule))
        .collect::<Vec<_>>();
    assert_eq!(
        kinds,
        [vec![EntityKind::Polymer], vec![EntityKind::NonPolymer]]
    );

    let mut contradictory = interpreted.provenance().clone();
    // The atom of the second molecule.
    contradictory.atoms[1].as_mut().unwrap().entity_id = Some("8".to_owned());
    assert!(matches!(
        mmcif_issue(mmcif::write([{ let mut block = mmcif::MmcifBlockSource::structure(interpreted.structure()); block.entities = mmcif::MmcifEntities::Provenance(std::slice::from_ref(&contradictory)); block }], MmcifWriteOptions::default()).map(|(text, _)| text)),
        Some(MmcifWriteErrorKind::ConflictingAsymEntityIds { asym_id, .. })
            if asym_id == "A"
    ));
}

#[test]
fn mmcif_writer_rejects_ambiguous_atom_identity() {
    let carbon = Element::from_symbol("C").unwrap();
    let mut editor = TopologyEditor::new();
    let left = editor.add_atom(Atom::new(carbon)).unwrap();
    let right = editor.add_atom(Atom::new(carbon)).unwrap();
    editor.add_bond(left, right, BondOrder::Single).unwrap();
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor
        .add_residue(chain, "GLY", Some(1), None, None)
        .unwrap();
    for atom in [left, right] {
        editor.set_atom_residue(atom, Some(residue)).unwrap();
        editor.set_label_atom_name(atom, Some("CA")).unwrap();
    }
    let (topology, _) = editor.finish().unwrap();
    let positions = test_positions(vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)]);
    let structure = Structure::new(topology, positions).unwrap();
    let provenance = provenance_with_entity_kinds(&structure, &[EntityKind::NonPolymer]);
    assert!(matches!(
        mmcif_issue(
            mmcif::write(
                [{
                    let mut block = mmcif::MmcifBlockSource::structure(&structure);
                    block.entities =
                        mmcif::MmcifEntities::Provenance(std::slice::from_ref(&provenance));
                    block
                }],
                MmcifWriteOptions::default()
            )
            .map(|(text, _)| text)
        ),
        Some(MmcifWriteErrorKind::DuplicateAtomIdentity(_))
    ));
}

#[test]
fn mmcif_writer_entity_types_follow_inference_reports_and_explicit_classes() {
    enum Source {
        Inferred,
        Provenance(EntityKind),
        Explicit(EntityKind),
    }
    use EntityKind::{Branched, NonPolymer, Polymer, Water};
    let ligand = hierarchical_single_atom_structure("LIG", "C1", "C");
    let glycine = hierarchical_single_atom_structure("GLY", "CA", "C");
    let sugar_atom = hierarchical_single_atom_structure("NAG", "C1", "C");
    let carbon = small_single_atom_structure("C");
    let oxygen = small_single_atom_structure("O");
    let glucose = carbohydrate_structure(&["GLC"], &[]);
    let trisaccharide = carbohydrate_structure(&["GLC", "GAL", "GLC"], &[(0, 1), (1, 2)]);
    for (case, structure, source, expected) in [
        (
            "hierarchical ligand",
            &ligand,
            Source::Inferred,
            "non-polymer",
        ),
        (
            "hierarchical ligand",
            &ligand,
            Source::Explicit(NonPolymer),
            "non-polymer",
        ),
        ("bare carbon", &carbon, Source::Inferred, "non-polymer"),
        (
            "bare carbon",
            &carbon,
            Source::Provenance(NonPolymer),
            "non-polymer",
        ),
        // A neutral oxygen atom is not inferred to be water.
        ("bare oxygen", &oxygen, Source::Inferred, "non-polymer"),
        (
            "bare oxygen",
            &oxygen,
            Source::Explicit(NonPolymer),
            "non-polymer",
        ),
        ("bare oxygen", &oxygen, Source::Explicit(Water), "water"),
        ("bare oxygen", &oxygen, Source::Provenance(Water), "water"),
        (
            "glycine residue",
            &glycine,
            Source::Provenance(Polymer),
            "polymer",
        ),
        (
            "NAG residue",
            &sugar_atom,
            Source::Provenance(Branched),
            "branched",
        ),
        (
            "NAG residue",
            &sugar_atom,
            Source::Explicit(Branched),
            "branched",
        ),
        (
            "NAG residue",
            &sugar_atom,
            Source::Explicit(Polymer),
            "polymer",
        ),
        (
            "one-residue carbohydrate",
            &glucose,
            Source::Inferred,
            "non-polymer",
        ),
        (
            "trisaccharide",
            &trisaccharide,
            Source::Explicit(Branched),
            "branched",
        ),
        (
            "trisaccharide",
            &trisaccharide,
            Source::Explicit(Polymer),
            "polymer",
        ),
    ] {
        let written = match source {
            Source::Inferred => {
                mmcif::write([structure], MmcifWriteOptions::default()).map(|(text, _)| text)
            }
            Source::Provenance(kind) => {
                let provenance = provenance_with_entity_kinds(structure, &[kind]);
                mmcif::write(
                    [{
                        let mut block = mmcif::MmcifBlockSource::structure(structure);
                        block.entities =
                            mmcif::MmcifEntities::Provenance(std::slice::from_ref(&provenance));
                        block
                    }],
                    MmcifWriteOptions::default(),
                )
                .map(|(text, _)| text)
            }
            Source::Explicit(kind) => {
                let classifications = classifications_for(structure, kind);
                mmcif::write(
                    [{
                        let mut block = mmcif::MmcifBlockSource::structure(structure);
                        block.entities = mmcif::MmcifEntities::Classifications(&classifications);
                        block
                    }],
                    MmcifWriteOptions::default(),
                )
                .map(|(text, _)| text)
            }
        }
        .unwrap_or_else(|error| panic!("{case}: {error}"));
        assert_eq!(written_entity_types(&written), [expected], "{case}");
    }
}

#[test]
fn mmcif_writer_rejects_conflicting_missing_duplicate_and_unknown_classifications() {
    // The atoms of one molecule outside the hierarchy state two kinds.
    let pair = small_structure(&["C", "C"]);
    let provenance =
        provenance_with_entity_kinds(&pair, &[EntityKind::Polymer, EntityKind::Branched]);
    assert!(matches!(
        mmcif_issue(
            mmcif::write(
                [{
                    let mut block = mmcif::MmcifBlockSource::structure(&pair);
                    block.entities =
                        mmcif::MmcifEntities::Provenance(std::slice::from_ref(&provenance));
                    block
                }],
                MmcifWriteOptions::default()
            )
            .map(|(text, _)| text)
        ),
        Some(MmcifWriteErrorKind::ConflictingEntityClassifications { molecule: 0, .. })
    ));

    let structure = hierarchical_single_atom_structure("NAG", "C1", "C");
    let molecule = 0;
    let provenance = provenance_with_entity_kinds(
        &structure,
        &[EntityKind::Other("unsupported-kind".to_owned())],
    );
    assert_eq!(
        mmcif_issue(
            mmcif::write(
                [{
                    let mut block = mmcif::MmcifBlockSource::structure(&structure);
                    block.entities =
                        mmcif::MmcifEntities::Provenance(std::slice::from_ref(&provenance));
                    block
                }],
                MmcifWriteOptions::default()
            )
            .map(|(text, _)| text)
        ),
        Some(MmcifWriteErrorKind::UnsupportedEntityClassification {
            molecule,
            classification: "unsupported-kind".to_owned(),
        })
    );

    let mut duplicate = MmcifEntityClassifications::new();
    duplicate.insert(molecule, EntityKind::Branched).unwrap();
    assert_eq!(
        mmcif_issue(duplicate.insert(molecule, EntityKind::Polymer)),
        Some(MmcifWriteErrorKind::DuplicateEntityClassification(molecule))
    );

    let unknown = structure.topology().molecule_count();
    let mut classifications = MmcifEntityClassifications::new();
    classifications
        .insert(unknown, EntityKind::NonPolymer)
        .unwrap();
    assert_eq!(
        mmcif_issue(
            mmcif::write(
                [{
                    let mut block = mmcif::MmcifBlockSource::structure(&structure);
                    block.entities = mmcif::MmcifEntities::Classifications(&classifications);
                    block
                }],
                MmcifWriteOptions::default()
            )
            .map(|(text, _)| text)
        ),
        Some(MmcifWriteErrorKind::UnknownClassifiedMolecule(unknown))
    );
}

/// `_entity.type` of every entity in written mmCIF, in entity order.
fn written_entity_types(text: &str) -> Vec<String> {
    let document = parse(text);
    let block = &document.blocks()[0];
    match block.loop_with_tag("_entity.type") {
        Some(table) => (0..table.row_count())
            .map(|row| table.value(row, "_entity.type").unwrap().text().to_owned())
            .collect(),
        None => vec![block.item("_entity.type").unwrap().text().to_owned()],
    }
}

fn classifications_for(structure: &Structure, kind: EntityKind) -> MmcifEntityClassifications {
    let mut classifications = MmcifEntityClassifications::new();
    for molecule in 0..structure.topology().molecule_count() {
        classifications.insert(molecule, kind.clone()).unwrap();
    }
    classifications
}

/// Provenance of every atom, read from the chain of its residue, with the
/// entity kinds `kinds` in turn: atom `i` takes `kinds[i % kinds.len()]`.
fn provenance_with_entity_kinds(
    structure: &Structure,
    kinds: &[EntityKind],
) -> StructureProvenance {
    let topology = structure.topology();
    let atoms = (0..topology.atom_count())
        .map(|index| {
            let atom = AtomIndex::from_index(index);
            let residue = topology.residue_of(atom);
            Some(AtomProvenance {
                type_symbol: topology.atom(atom).unwrap().element().symbol().to_owned(),
                source_line: index + 1,
                source_order: index,
                atom_site_id: Some((index + 1).to_string()),
                atom_name: polymer::atom_name(topology, atom)
                    .unwrap_or_default()
                    .to_owned(),
                label_component_id: None,
                component_id: residue.map_or("MOL", |residue| residue.name()).to_owned(),
                auth_component_id: None,
                label_asym_id: None,
                asym_id: residue
                    .map_or_else(String::new, |residue| residue.chain().label_id().to_owned()),
                auth_asym_id: None,
                entity_id: None,
                entity_kind: kinds[index % kinds.len()].clone(),
                residue_key: String::new(),
                label_sequence_id: residue.and_then(|residue| residue.label_seq_id()),
                author_sequence_id: None,
                insertion_code: None,
                occurrence: None,
                selected_alternate_location: None,
            })
        })
        .collect();
    StructureProvenance {
        atoms,
        ..StructureProvenance::default()
    }
}

/// One molecule outside the hierarchy: a chain of atoms of `elements`.
fn small_structure(elements: &[&str]) -> Structure {
    let mut editor = TopologyEditor::new();
    let atoms = elements
        .iter()
        .map(|element| {
            editor
                .add_atom(Atom::new(Element::from_symbol(element).unwrap()))
                .unwrap()
        })
        .collect::<Vec<_>>();
    for pair in atoms.windows(2) {
        editor
            .add_bond(pair[0], pair[1], BondOrder::Single)
            .unwrap();
    }
    let (topology, _) = editor.finish().unwrap();
    Structure::new(topology, Positions::zeros(atoms.len())).unwrap()
}

fn small_single_atom_structure(element: &str) -> Structure {
    small_structure(&[element])
}

fn hierarchical_single_atom_structure(
    component: &str,
    atom_name: &str,
    element: &str,
) -> Structure {
    let mut editor = TopologyEditor::new();
    let atom = editor
        .add_atom(Atom::new(Element::from_symbol(element).unwrap()))
        .unwrap();
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor
        .add_residue(chain, component, Some(1), None, None)
        .unwrap();
    editor.set_atom_residue(atom, Some(residue)).unwrap();
    editor.set_label_atom_name(atom, Some(atom_name)).unwrap();
    let (topology, _) = editor.finish().unwrap();
    Structure::new(topology, Positions::zeros(1)).unwrap()
}

fn carbohydrate_structure(components: &[&str], bonds: &[(usize, usize)]) -> Structure {
    let mut editor = TopologyEditor::new();
    let atoms = components
        .iter()
        .map(|_| {
            editor
                .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
                .unwrap()
        })
        .collect::<Vec<_>>();
    for &(left, right) in bonds {
        editor
            .add_bond(atoms[left], atoms[right], BondOrder::Single)
            .unwrap();
    }
    let chain = editor.add_chain("A", None).unwrap();
    for (index, (&component, &atom)) in components.iter().zip(&atoms).enumerate() {
        let residue = editor
            .add_residue(chain, component, Some(index as i32 + 1), None, None)
            .unwrap();
        editor.set_atom_residue(atom, Some(residue)).unwrap();
        editor.set_label_atom_name(atom, Some("C1")).unwrap();
    }
    let (topology, _) = editor.finish().unwrap();
    Structure::new(topology, Positions::zeros(atoms.len())).unwrap()
}
