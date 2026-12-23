use crate::macromolecular::{EntityKind, InstanceProvenance, StructureProvenance};
use crate::math::Point3;
use crate::mmcif::{self, MmcifEntityClassifications, MmcifWriteErrorKind, MmcifWriteOptions};
use crate::molecule::{Atom, BondOrder, Element};

use crate::structure::{Positions, Structure, StructureBuilder};
use crate::test_fixtures::{mmcif_issue, test_positions};
use crate::topology::AtomSiteMetadata;
use crate::topology::{InstanceAtomId, MoleculeInstanceId};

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
    assert_eq!(interpreted.topology().instance_count(), 2);
    assert_eq!(interpreted.topology().chains().count(), 1);
    assert!(interpreted
        .provenance()
        .instances()
        .iter()
        .flat_map(|instance| instance.atoms())
        .all(|atom| {
            atom.entity_id() == Some("7") && atom.entity_kind() == &EntityKind::Polymer
        }));

    let written = mmcif::write(
        [mmcif::MmcifBlockSource::structure(interpreted.structure())
            .with_provenance(std::slice::from_ref(interpreted.provenance()))],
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
    assert_eq!(round_trip.topology().instance_count(), 2);
    assert_eq!(round_trip.topology().chains().count(), 1);
    assert_eq!(round_trip.topology().bond_count(), 0);
    assert!(round_trip
        .provenance()
        .instances()
        .iter()
        .all(|instance| { instance.entity_kinds() == [EntityKind::Polymer] }));

    let mut generic = MmcifEntityClassifications::new();
    for molecule in interpreted
        .topology()
        .instances()
        .map(|molecule| molecule.id())
    {
        generic.insert(molecule, EntityKind::Polymer).unwrap();
    }
    let generic_written = mmcif::write(
        [mmcif::MmcifBlockSource::structure(interpreted.structure())
            .with_classifications(&generic)],
        MmcifWriteOptions::default(),
    )
    .map(|(text, _)| text)
    .expect("consistent generic classifications represent a cross-molecule chain");
    let generic_round_trip = (parse(&generic_written))
        .interpret(Default::default())
        .unwrap();
    assert_eq!(generic_round_trip.topology().instance_count(), 2);
    assert_eq!(generic_round_trip.topology().chains().count(), 1);

    let mut conflicting = MmcifEntityClassifications::new();
    let molecules = interpreted
        .topology()
        .instance_records()
        .map(|(molecule, _)| molecule)
        .collect::<Vec<_>>();
    conflicting
        .insert(molecules[0], EntityKind::Polymer)
        .unwrap();
    conflicting
        .insert(molecules[1], EntityKind::NonPolymer)
        .unwrap();
    assert!(matches!(
        mmcif_issue(mmcif::write([mmcif::MmcifBlockSource::structure(interpreted.structure()).with_classifications(&conflicting)], MmcifWriteOptions::default()).map(|(text, _)| text)),
        Some(MmcifWriteErrorKind::ConflictingAsymEntityClassifications {
            asym_id,
            ..
        }) if asym_id == "A"
    ));

    let mut contradictory = interpreted.provenance().clone();
    contradictory.instances[1].atoms[0].entity_id = Some("8".to_owned());
    assert!(matches!(
        mmcif_issue(mmcif::write([mmcif::MmcifBlockSource::structure(interpreted.structure()).with_provenance(std::slice::from_ref(&contradictory))], MmcifWriteOptions::default()).map(|(text, _)| text)),
        Some(MmcifWriteErrorKind::ConflictingAsymEntityIds { asym_id, .. })
            if asym_id == "A"
    ));
}

#[test]
fn mmcif_writer_rejects_ambiguous_atom_identity() {
    let carbon = Element::from_symbol("C").unwrap();
    let mut graph = crate::molecule::MoleculeEditor::new();
    let left = graph
        .add_atom(Atom::new(carbon))
        .expect("atom identifier capacity");
    let right = graph
        .add_atom(Atom::new(carbon))
        .expect("atom identifier capacity");
    graph
        .add_bond(left, right, BondOrder::Single)
        .expect("connected duplicate-identity fixture");
    let positions = test_positions(vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)]);
    let macro_molecule = graph.finish().unwrap();
    let mut builder = StructureBuilder::new();
    let instance = builder
        .add_molecule(macro_molecule.clone(), &positions)
        .unwrap();
    let chain = builder
        .topology_mut()
        .hierarchy_mut()
        .add_chain("A", None)
        .unwrap();
    let residue = builder
        .topology_mut()
        .hierarchy_mut()
        .add_residue(chain, "GLY", Some(1), None, None)
        .unwrap();
    for atom in [left, right] {
        builder
            .topology_mut()
            .hierarchy_mut()
            .add_atom_site(
                residue,
                InstanceAtomId::new(instance, atom),
                AtomSiteMetadata::default().with_label_atom_id(Some("CA".to_owned())),
            )
            .unwrap();
    }
    let structure = builder.build().unwrap();
    let provenance = provenance_with_entity_kinds(&structure, &[EntityKind::NonPolymer]);
    assert!(matches!(
        mmcif_issue(
            mmcif::write(
                [mmcif::MmcifBlockSource::structure(&structure)
                    .with_provenance(std::slice::from_ref(&provenance))],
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
                    [mmcif::MmcifBlockSource::structure(structure)
                        .with_provenance(std::slice::from_ref(&provenance))],
                    MmcifWriteOptions::default(),
                )
                .map(|(text, _)| text)
            }
            Source::Explicit(kind) => {
                let classifications = classifications_for(structure, kind);
                mmcif::write(
                    [mmcif::MmcifBlockSource::structure(structure)
                        .with_classifications(&classifications)],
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
    let structure = hierarchical_single_atom_structure("NAG", "C1", "C");
    let molecule = structure.topology().instance_records().next().unwrap().0;
    let provenance =
        provenance_with_entity_kinds(&structure, &[EntityKind::Polymer, EntityKind::Branched]);
    assert!(matches!(
        mmcif_issue(mmcif::write([mmcif::MmcifBlockSource::structure(&structure).with_provenance(std::slice::from_ref(&provenance))], MmcifWriteOptions::default()).map(|(text, _)| text)),
        Some(MmcifWriteErrorKind::ConflictingEntityClassifications {
            molecule: conflicted,
            ..
        }) if conflicted == molecule
    ));

    let provenance = provenance_with_entity_kinds(&structure, &[]);
    assert_eq!(
        mmcif_issue(
            mmcif::write(
                [mmcif::MmcifBlockSource::structure(&structure)
                    .with_provenance(std::slice::from_ref(&provenance))],
                MmcifWriteOptions::default()
            )
            .map(|(text, _)| text)
        ),
        Some(MmcifWriteErrorKind::MissingEntityClassification(molecule))
    );

    let provenance = provenance_with_entity_kinds(
        &structure,
        &[EntityKind::Other("unsupported-kind".to_owned())],
    );
    assert_eq!(
        mmcif_issue(
            mmcif::write(
                [mmcif::MmcifBlockSource::structure(&structure)
                    .with_provenance(std::slice::from_ref(&provenance))],
                MmcifWriteOptions::default()
            )
            .map(|(text, _)| text)
        ),
        Some(MmcifWriteErrorKind::UnsupportedEntityClassification {
            molecule,
            classification: "unsupported-kind".to_owned(),
        })
    );

    let mut provenance = provenance_with_entity_kinds(&structure, &[EntityKind::Branched]);
    provenance.instances.push(provenance.instances[0].clone());
    assert_eq!(
        mmcif_issue(
            mmcif::write(
                [mmcif::MmcifBlockSource::structure(&structure)
                    .with_provenance(std::slice::from_ref(&provenance))],
                MmcifWriteOptions::default()
            )
            .map(|(text, _)| text)
        ),
        Some(MmcifWriteErrorKind::DuplicateEntityClassification(molecule))
    );

    let mut duplicate = MmcifEntityClassifications::new();
    duplicate.insert(molecule, EntityKind::Branched).unwrap();
    assert_eq!(
        mmcif_issue(duplicate.insert(molecule, EntityKind::Polymer)),
        Some(MmcifWriteErrorKind::DuplicateEntityClassification(molecule))
    );

    let unknown = MoleculeInstanceId::new(u32::MAX);
    let mut classifications = MmcifEntityClassifications::new();
    classifications
        .insert(unknown, EntityKind::NonPolymer)
        .unwrap();
    assert_eq!(
        mmcif_issue(
            mmcif::write(
                [mmcif::MmcifBlockSource::structure(&structure)
                    .with_classifications(&classifications)],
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
    for molecule in structure
        .topology()
        .instances()
        .map(|molecule| molecule.id())
    {
        classifications.insert(molecule, kind.clone()).unwrap();
    }
    classifications
}

fn provenance_with_entity_kinds(
    structure: &Structure,
    kinds: &[EntityKind],
) -> StructureProvenance {
    StructureProvenance {
        instances: structure
            .topology()
            .instance_records()
            .map(|(molecule, _)| InstanceProvenance {
                molecule,
                coordinate_model_id: "1".to_owned(),
                asym_ids: Vec::new(),
                entity_ids: Vec::new(),
                entity_kinds: kinds.to_vec(),
                atoms: Vec::new(),
            })
            .collect(),
        ..StructureProvenance::default()
    }
}

fn small_single_atom_structure(element: &str) -> Structure {
    let mut graph = crate::molecule::MoleculeEditor::new();
    graph
        .add_atom(Atom::new(Element::from_symbol(element).unwrap()))
        .unwrap();
    let positions = Positions::zeros(1);
    let molecule = graph.finish().unwrap();
    let mut builder = StructureBuilder::new();
    builder.add_molecule(molecule.clone(), &positions).unwrap();
    builder.build().unwrap()
}

fn hierarchical_single_atom_structure(
    component: &str,
    atom_name: &str,
    element: &str,
) -> Structure {
    let mut graph = crate::molecule::MoleculeEditor::new();
    let atom = graph
        .add_atom(Atom::new(Element::from_symbol(element).unwrap()))
        .unwrap();
    let positions = Positions::zeros(1);
    let molecule = graph.finish().unwrap();
    let mut builder = StructureBuilder::new();
    let instance = builder.add_molecule(molecule.clone(), &positions).unwrap();
    let chain = builder
        .topology_mut()
        .hierarchy_mut()
        .add_chain("A", None)
        .unwrap();
    let residue = builder
        .topology_mut()
        .hierarchy_mut()
        .add_residue(chain, component, Some(1), None, None)
        .unwrap();
    builder
        .topology_mut()
        .hierarchy_mut()
        .add_atom_site(
            residue,
            InstanceAtomId::new(instance, atom),
            AtomSiteMetadata::default().with_label_atom_id(Some(atom_name.to_owned())),
        )
        .unwrap();
    builder.build().unwrap()
}

fn carbohydrate_structure(components: &[&str], bonds: &[(usize, usize)]) -> Structure {
    let mut graph = crate::molecule::MoleculeEditor::new();
    let atoms = components
        .iter()
        .map(|_| {
            graph
                .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
                .unwrap()
        })
        .collect::<Vec<_>>();
    for &(left, right) in bonds {
        graph
            .add_bond(atoms[left], atoms[right], BondOrder::Single)
            .unwrap();
    }
    let molecule = graph.finish().unwrap();
    let mut builder = StructureBuilder::new();
    let instance = builder
        .add_molecule(molecule.clone(), &Positions::zeros(atoms.len()))
        .unwrap();
    let chain = builder
        .topology_mut()
        .hierarchy_mut()
        .add_chain("A", None)
        .unwrap();
    for (index, (&component, atom)) in components.iter().zip(atoms).enumerate() {
        let residue = builder
            .topology_mut()
            .hierarchy_mut()
            .add_residue(chain, component, Some(index as i32 + 1), None, None)
            .unwrap();
        builder
            .topology_mut()
            .hierarchy_mut()
            .add_atom_site(
                residue,
                InstanceAtomId::new(instance, atom),
                AtomSiteMetadata::default().with_label_atom_id(Some("C1".to_owned())),
            )
            .unwrap();
    }
    builder.build().unwrap()
}
