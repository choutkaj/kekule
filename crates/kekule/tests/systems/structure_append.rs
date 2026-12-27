use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::molecule::{Atom, AtomId, BondOrder, Element};
use kekule::properties::{PropertyColumn, PropertyKey, PropertyTable, PropertyValue};
use kekule::structure::{Positions, Structure, StructureEditError, StructureEditor, StructureSet};
use kekule::topology::{
    edit::TopologyEditor, AtomSiteMetadata, InstanceAtomId, InstanceBondId, MoleculeClass,
    MoleculeInstanceId, ResidueClass, Topology, TopologyAtomIndex,
};
use kekule::units::{Quantity, ANGSTROM, KELVIN, NANOMETER, SQUARE_ANGSTROM};
use std::collections::BTreeMap;
use std::sync::Arc;

use crate::support::classed_instances;

fn key(name: &str) -> PropertyKey {
    PropertyKey::new(name).unwrap()
}
fn index(structure: &Structure, atom: InstanceAtomId) -> TopologyAtomIndex {
    structure.topology().atom_index(atom).unwrap()
}
fn occupancy(structure: &Structure, atom: InstanceAtomId) -> Option<f64> {
    structure.occupancy(index(structure, atom))
}
fn b_factor(structure: &Structure, atom: InstanceAtomId) -> Option<Quantity<f64>> {
    structure.b_factor(index(structure, atom))
}
fn atom_value(
    structure: &Structure,
    atom: InstanceAtomId,
    name: &PropertyKey,
) -> Option<PropertyValue> {
    structure
        .properties()
        .atoms()
        .value(name, index(structure, atom))
        .unwrap()
}
fn set_atom_value(
    structure: &mut Structure,
    atom: InstanceAtomId,
    name: PropertyKey,
    value: PropertyValue,
) {
    let row = index(structure, atom);
    structure
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .set_value(name, row, Some(value))
        .unwrap();
}
fn atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).unwrap())
}
fn positions(count: usize) -> Positions {
    Positions::new(Quantity::new(
        (0..count)
            .map(|i| Point3::new(i as f64 + 0.25, 2.0, -1.0))
            .collect::<Vec<_>>(),
        ANGSTROM,
    ))
    .unwrap()
}
fn structure(smiles: &str) -> Structure {
    let molecule = kekule::smiles::to_molecules(smiles).unwrap().pop().unwrap();
    Structure::from_molecule(molecule.clone(), &positions(molecule.atom_count())).unwrap()
}
fn column(len: usize, offset: i64, conflict: bool) -> PropertyColumn {
    let values = (0..len)
        .map(|i| (i % 3 != 1).then_some(offset + i as i64))
        .collect::<Vec<_>>();
    if conflict {
        PropertyColumn::String(
            values
                .into_iter()
                .map(|v| v.map(|v| v.to_string()))
                .collect(),
        )
    } else {
        PropertyColumn::Int(values)
    }
}

// Focused synthetic regression: repeated stereochemical definitions and hierarchy
// that crosses molecular boundaries, with annotations in every supported domain.
fn annotated(conflict: Option<&str>) -> Structure {
    let mut molecule = kekule::smiles::to_molecules("N[C@@H](C)C(=O)O")
        .unwrap()
        .pop()
        .unwrap();
    molecule.perceive().unwrap();
    kekule::stereo::cip::assign_cip_descriptors(&mut molecule, Default::default()).unwrap();
    let mut chemistry = molecule.to_editor();
    chemistry
        .properties_mut()
        .owner_mut()
        .insert(key("definition_note"), PropertyValue::String("keep".into()))
        .unwrap();
    for id in molecule.atom_ids() {
        chemistry
            .properties_mut()
            .atoms_mut()
            .set_value(
                key("tag"),
                id,
                Some(PropertyValue::Int(100 + id.index() as i64)),
            )
            .unwrap();
    }
    for id in molecule.bond_ids() {
        chemistry
            .properties_mut()
            .bonds_mut()
            .set_value(
                key("tag"),
                id,
                Some(PropertyValue::Int(200 + id.index() as i64)),
            )
            .unwrap();
    }
    let molecule = chemistry.finish().unwrap();
    assert!(molecule.perception().valence().is_some());
    assert!(molecule.perception().cip().is_some());
    assert!(molecule.stereo_elements().count() > 0);
    // The same molecule with two explicit classes: one definition shared by
    // the first two instances and one for the third.
    let molecule = Arc::new(molecule);
    let shared = classed_instances(Arc::clone(&molecule), MoleculeClass::Other, 2);
    let mut editor = TopologyEditor::from_topology(shared);
    let third = editor
        .add_molecule(Arc::clone(&molecule))
        .unwrap()
        .atoms()
        .clone();
    editor
        .set_molecule_class(third[&AtomId::new(0)], MoleculeClass::SmallMolecule)
        .unwrap();
    let mut instances = [0, 1]
        .map(|instance| {
            molecule
                .atom_ids()
                .map(|atom| {
                    let id = InstanceAtomId::new(MoleculeInstanceId::new(instance), atom);
                    (atom, editor.atom_handle(id).unwrap())
                })
                .collect::<BTreeMap<_, _>>()
        })
        .to_vec();
    instances.push(third);
    let chain = editor.add_chain("A", Some("source-A".into())).unwrap();
    let residue = editor
        .add_residue(chain, "LIG", Some(9), Some("42".into()), Some("B".into()))
        .unwrap();
    editor
        .set_residue_component_ids(residue, Some("ALA".into()), Some("ALT".into()))
        .unwrap();
    for atoms in instances {
        for (id, value) in molecule.atoms() {
            editor
                .add_atom_site(
                    residue,
                    atoms[&id],
                    AtomSiteMetadata::default()
                        .with_type_symbol(Some(value.element().symbol().into()))
                        .with_label_asym_id(Some("A".into()))
                        .with_auth_asym_id(Some("source-A".into()))
                        .with_label_atom_id(Some(format!("L{}", id.index())))
                        .with_auth_atom_id(Some(format!("X{}", id.index()))),
                )
                .unwrap();
        }
    }
    editor
        .set_residue_class(residue, ResidueClass::Other)
        .unwrap();
    let mut topology = editor.finish().unwrap();
    assert_eq!(topology.definition_count(), 2);
    let atom_count = molecule.atom_count() * 3;
    let bond_count = molecule.bond_count() * 3;
    topology
        .properties_mut()
        .molecule_instances_mut()
        .insert(key("tag"), column(3, 300, conflict == Some("instance")))
        .unwrap();
    topology
        .properties_mut()
        .atoms_mut()
        .insert(
            key("tag"),
            column(atom_count, 400, conflict == Some("topology atom")),
        )
        .unwrap();
    topology
        .properties_mut()
        .bonds_mut()
        .insert(
            key("tag"),
            column(bond_count, 500, conflict == Some("topology bond")),
        )
        .unwrap();
    topology
        .properties_mut()
        .chains_mut()
        .insert(key("tag"), column(1, 600, conflict == Some("chain")))
        .unwrap();
    topology
        .properties_mut()
        .residues_mut()
        .insert(key("tag"), column(1, 700, conflict == Some("residue")))
        .unwrap();
    topology
        .properties_mut()
        .atom_sites_mut()
        .insert(
            key("tag"),
            column(atom_count, 800, conflict == Some("atom site")),
        )
        .unwrap();
    topology
        .properties_mut()
        .owner_mut()
        .insert(
            key("system_note"),
            PropertyValue::String("original system".into()),
        )
        .unwrap();
    let mut structure = Structure::new(topology, positions(atom_count)).unwrap();
    structure
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .insert(
            key("tag"),
            column(atom_count, 900, conflict == Some("geometry atom")),
        )
        .unwrap();
    structure
        .geometry_mut()
        .properties_mut()
        .bonds_mut()
        .insert(
            key("tag"),
            column(bond_count, 1000, conflict == Some("geometry bond")),
        )
        .unwrap();
    for i in (0..atom_count).step_by(2) {
        let row = TopologyAtomIndex::new(i as u32);
        structure
            .geometry_mut()
            .set_occupancy(row, Some(0.75))
            .unwrap();
        structure
            .geometry_mut()
            .set_b_factor(row, Some(Quantity::new(15.0 + i as f64, SQUARE_ANGSTROM)))
            .unwrap();
    }
    structure
        .geometry_mut()
        .properties_mut()
        .owner_mut()
        .insert(key("energy"), PropertyValue::Int(-12))
        .unwrap();
    structure
}

fn table_cell<R>(
    table: &PropertyTable<R>,
    name: &PropertyKey,
    row: usize,
) -> Option<PropertyValue> {
    table
        .get(name)
        .and_then(|column| column.value(row).unwrap())
}

fn assert_rows<R>(source: &PropertyTable<R>, target: &PropertyTable<R>, pairs: &[(usize, usize)]) {
    for name in source.keys() {
        for &(from, to) in pairs {
            assert_eq!(
                table_cell(source, name, from),
                table_cell(target, name, to),
                "{name:?}, row {from}"
            );
        }
    }
}

fn assert_same_rows<R>(source: &PropertyTable<R>, target: &PropertyTable<R>) {
    assert_rows(
        source,
        target,
        &(0..source.len()).map(|i| (i, i)).collect::<Vec<_>>(),
    );
}

// Append-only fixture checks: occurrences retain their local chemistry IDs and
// appear after the destination occurrences. This is an expected layout, not an
// editor-supplied correspondence; every row, endpoint and hierarchy link is checked.
fn assert_import(source: &Structure, target: &Structure, first_instance: usize) {
    let instance =
        |id: MoleculeInstanceId| MoleculeInstanceId::new((first_instance + id.index()) as u32);
    let atom = |id: InstanceAtomId| InstanceAtomId::new(instance(id.instance()), id.atom());
    let atoms = source
        .topology()
        .atom_ids()
        .iter()
        .map(|&id| {
            let other = atom(id);
            assert_eq!(
                source.topology().atom(id).unwrap().atom(),
                target.topology().atom(other).unwrap().atom()
            );
            assert_eq!(
                source.position(id).unwrap(),
                target.position(other).unwrap()
            );
            assert_eq!(occupancy(source, id), occupancy(target, other));
            assert_eq!(b_factor(source, id), b_factor(target, other));
            let before = source.topology().atom(id).unwrap().atom_site();
            let after = target.topology().atom(other).unwrap().atom_site();
            assert_eq!(before.is_some(), after.is_some());
            if let (Some(before), Some(after)) = (before, after) {
                assert_eq!(before.metadata(), after.metadata());
                assert_rows(
                    source.topology().properties().atom_sites(),
                    target.topology().properties().atom_sites(),
                    &[(before.id().index(), after.id().index())],
                );
                let (before, after) = (before.residue(), after.residue());
                assert_eq!(before.atom_sites().len(), after.atom_sites().len());
                assert_eq!(before.name(), after.name());
                assert_eq!(before.label_seq_id(), after.label_seq_id());
                assert_eq!(before.author_seq_id(), after.author_seq_id());
                assert_eq!(before.insertion_code(), after.insertion_code());
                assert_eq!(before.label_comp_id(), after.label_comp_id());
                assert_eq!(before.author_comp_id(), after.author_comp_id());
                assert_eq!(before.class(), after.class());
                assert_rows(
                    source.topology().properties().residues(),
                    target.topology().properties().residues(),
                    &[(before.id().index(), after.id().index())],
                );
                let (before, after) = (before.chain(), after.chain());
                assert_eq!(before.residues().len(), after.residues().len());
                assert_eq!(before.label_id(), after.label_id());
                assert_eq!(before.author_id(), after.author_id());
                assert_rows(
                    source.topology().properties().chains(),
                    target.topology().properties().chains(),
                    &[(before.id().index(), after.id().index())],
                );
            }
            (
                source.topology().atom_index(id).unwrap().index(),
                target.topology().atom_index(other).unwrap().index(),
            )
        })
        .collect::<Vec<_>>();
    assert_rows(
        source.properties().atoms(),
        target.properties().atoms(),
        &atoms,
    );
    assert_rows(
        source.topology().properties().atoms(),
        target.topology().properties().atoms(),
        &atoms,
    );
    let bonds = source
        .topology()
        .bond_ids()
        .iter()
        .map(|&id| {
            let other = InstanceBondId::new(instance(id.instance()), id.bond());
            let before = source.topology().bond(id).unwrap();
            let after = target.topology().bond(other).unwrap();
            assert_eq!(before.order(), after.order());
            assert_eq!(
                atom(InstanceAtomId::new(id.instance(), before.a())),
                InstanceAtomId::new(other.instance(), after.a())
            );
            assert_eq!(
                atom(InstanceAtomId::new(id.instance(), before.b())),
                InstanceAtomId::new(other.instance(), after.b())
            );
            (
                source.topology().bond_index(id).unwrap().index(),
                target.topology().bond_index(other).unwrap().index(),
            )
        })
        .collect::<Vec<_>>();
    assert_rows(
        source.properties().bonds(),
        target.properties().bonds(),
        &bonds,
    );
    assert_rows(
        source.topology().properties().bonds(),
        target.topology().properties().bonds(),
        &bonds,
    );
    for molecule in source.topology().instances() {
        let id = molecule.id();
        let other = instance(id);
        let before = molecule.definition();
        let after = target.topology().instance(other).unwrap().definition();
        assert_eq!(before.class(), after.class());
        assert_eq!(before.molecule(), after.molecule());
        assert_eq!(
            before.molecule().properties(),
            after.molecule().properties()
        );
        assert_eq!(
            before.molecule().perception(),
            after.molecule().perception()
        );
        assert_rows(
            source.topology().properties().molecule_instances(),
            target.topology().properties().molecule_instances(),
            &[(id.index(), other.index())],
        );
    }
}

#[test]
fn complete_import_preserves_every_scope_and_explicit_definition_reuse() {
    let source = annotated(None);
    let before = format!("{source:?}");
    let mut editor = source.to_editor();
    let first = editor.append_structure(&source).unwrap();
    assert_eq!(
        first.report().cleared_topology_properties(),
        vec![key("system_note")]
    );
    assert_eq!(
        first.report().cleared_geometry_properties(),
        vec![key("energy")]
    );
    assert_eq!(
        first.report().omitted_topology_properties(),
        vec![key("system_note")]
    );
    assert_eq!(
        first.report().omitted_geometry_properties(),
        vec![key("energy")]
    );
    let second = editor
        .append_structure(&source.as_structure_view())
        .unwrap();
    assert!(second.report().cleared_geometry_properties().is_empty());
    assert!(second.report().cleared_topology_properties().is_empty());
    let result = editor.finish().unwrap();
    let target = &result;
    assert_eq!(target.atom_count(), source.atom_count() * 3);
    assert_eq!(target.topology().instance_count(), 9);
    // The copies share the draft's identical definitions.
    assert_eq!(target.topology().definition_count(), 2);
    assert_eq!(target.topology().chains().count(), 3); // Equal labels never merge chains.
    assert_eq!(target.topology().residues().count(), 3);
    assert_eq!(
        target.topology().atom_sites().count(),
        source.topology().atom_sites().count() * 3
    );
    assert!(target.properties().owner().is_empty());
    assert!(target.topology().properties().owner().is_empty());
    assert_import(&source, target, 3);
    assert_import(&source, target, 6);
    assert_same_rows(source.properties().atoms(), target.properties().atoms());
    assert_same_rows(source.properties().bonds(), target.properties().bonds());
    let (from, to) = (
        source.topology().properties(),
        target.topology().properties(),
    );
    assert_same_rows(from.molecule_instances(), to.molecule_instances());
    assert_same_rows(from.atoms(), to.atoms());
    assert_same_rows(from.bonds(), to.bonds());
    assert_same_rows(from.chains(), to.chains());
    assert_same_rows(from.residues(), to.residues());
    assert_same_rows(from.atom_sites(), to.atom_sites());
    for &id in source.topology().atom_ids() {
        assert_eq!(target.position(id).unwrap(), source.position(id).unwrap());
        assert_ne!(first.atom(id).unwrap(), second.atom(id).unwrap());
    }
    // Explicitly reused occurrences share a definition; ones of another class
    // do not.
    for first_instance in [3, 6] {
        let defs = source
            .topology()
            .instances()
            .map(|molecule| {
                target
                    .topology()
                    .instance(MoleculeInstanceId::new(
                        first_instance + molecule.id().index() as u32,
                    ))
                    .unwrap()
                    .definition_id()
            })
            .collect::<Vec<_>>();
        assert_eq!(defs[0], defs[1]);
        assert_ne!(defs[0], defs[2]);
    }
    assert_eq!(format!("{source:?}"), before);
    assert!(!Arc::ptr_eq(
        &target.shared_topology(),
        &source.shared_topology()
    ));
}

#[test]
fn append_composes_with_generic_atom_bond_edits_and_preserves_geometry_through_splits_and_merges() {
    let receptor = structure("CC");
    let ligand = structure("CO");
    let receptor_atom = receptor.topology().atom_ids()[0];
    let ligand_atoms = ligand.topology().atom_ids();
    let source_bond = ligand.topology().bond_ids()[0];
    let mut editor = receptor.to_editor();
    // Existing deleted slots must not shift imported coordinates or property rows.
    editor
        .delete_atom(
            editor
                .topology()
                .atom_handle(receptor.topology().atom_ids()[1])
                .unwrap(),
        )
        .unwrap();
    let imported = editor.append_structure(&ligand).unwrap();
    let left = imported.atom(ligand_atoms[0]).unwrap();
    let right = imported.atom(ligand_atoms[1]).unwrap();
    let hydrogen = editor
        .add_atom(
            atom("H"),
            Quantity::new(Point3::new(9.0, 1.0, 2.0), ANGSTROM),
        )
        .unwrap();
    editor.add_bond(left, hydrogen, BondOrder::Single).unwrap();
    editor
        .add_bond(
            editor.topology().atom_handle(receptor_atom).unwrap(),
            left,
            BondOrder::Single,
        )
        .unwrap();
    let linked = editor.clone().finish().unwrap();
    assert_eq!(linked.topology().instance_count(), 1);
    assert_eq!(linked.atom_count(), 4);
    assert_eq!(linked.topology().bond_ids().len(), 3);
    let oxygen = linked
        .topology()
        .atoms()
        .find(|a| a.element().symbol() == "O")
        .unwrap()
        .id();
    assert_eq!(
        linked.position(oxygen).unwrap(),
        ligand.position(ligand_atoms[1]).unwrap()
    );
    let h = linked
        .topology()
        .atoms()
        .find(|a| a.element().symbol() == "H")
        .unwrap()
        .id();
    assert_eq!(
        linked.position(h).unwrap(),
        Quantity::new(Point3::new(9.0, 1.0, 2.0), ANGSTROM)
            .into_unit(NANOMETER)
            .unwrap()
    );
    let removed = imported.bond(source_bond).unwrap();
    editor.delete_bond(removed).unwrap();
    assert!(editor.topology().bond(removed).is_none());
    let split = editor.clone().finish().unwrap();
    assert_eq!(split.topology().instance_count(), 2);
    assert_eq!(split.atom_count(), 4);
    assert_eq!(split.topology().bond_ids().len(), 2);
    let oxygen = split
        .topology()
        .atoms()
        .find(|a| a.element().symbol() == "O")
        .unwrap()
        .id();
    let oxygen_molecule = split
        .topology()
        .instance(oxygen.instance())
        .unwrap()
        .molecule();
    assert_eq!(oxygen_molecule.atom_count(), 1);
    assert_eq!(
        split.position(oxygen).unwrap(),
        ligand.position(ligand_atoms[1]).unwrap()
    );
    editor.delete_atom(left).unwrap();
    editor.delete_atom(right).unwrap();
    assert!(editor.topology().atom(left).is_none());
    assert!(editor.topology().atom(right).is_none());
    let deleted = editor.finish().unwrap();
    assert_eq!(deleted.atom_count(), 2);
    assert_eq!(deleted.topology().instance_count(), 2);
    assert_eq!(deleted.topology().bond_ids().len(), 0);
    assert_eq!(
        deleted
            .topology()
            .atoms()
            .map(|a| a.element().symbol())
            .collect::<Vec<_>>(),
        ["C", "H"]
    );
    assert_eq!(
        deleted.position(deleted.topology().atom_ids()[0]).unwrap(),
        receptor.position(receptor_atom).unwrap()
    );
    assert_eq!(
        deleted.position(deleted.topology().atom_ids()[1]).unwrap(),
        linked.position(h).unwrap()
    );
}

#[test]
fn import_handles_reject_foreign_drafts_and_remain_invalid_after_clear_and_recovery() {
    let source = structure("CO");
    let mut editor = source.to_editor();
    let imported = editor.append_structure(&source).unwrap();
    let mut foreign = source.to_editor();
    foreign.append_structure(&source).unwrap();
    let imported_atom = imported.atom(source.topology().atom_ids()[0]).unwrap();
    assert!(foreign.position(imported_atom).is_none());
    assert!(foreign.delete_atom(imported_atom).is_err());
    let invalid = InstanceAtomId::new(MoleculeInstanceId::new(999), AtomId::new(0));
    assert!(imported.atom(invalid).is_none());
    editor.clear();
    let failure = editor.try_finish().unwrap_err();
    let mut editor = failure.into_draft();
    editor
        .add_atom(atom("Na"), Quantity::new(Point3::origin(), NANOMETER))
        .unwrap();
    assert!(editor.position(imported_atom).is_none());
    assert!(editor.delete_atom(imported_atom).is_err());
    let result = editor.finish().unwrap();
    assert_eq!(result.atom_count(), 1);
    assert_eq!(result.topology().instance_count(), 1);
    assert_eq!(
        result
            .topology()
            .atom(result.topology().atom_ids()[0])
            .unwrap()
            .element()
            .symbol(),
        "Na"
    );
    assert_eq!(
        result
            .position(result.topology().atom_ids()[0])
            .unwrap()
            .into_value(),
        Point3::origin()
    );
}

/// The messages of `error` and its sources, joined by `: `.
fn error_chain(error: &(dyn std::error::Error + 'static)) -> String {
    let mut text = error.to_string();
    let mut source = error.source();
    while let Some(cause) = source {
        text.push_str(": ");
        text.push_str(&cause.to_string());
        source = cause.source();
    }
    text
}

#[test]
fn all_property_domain_conflicts_roll_back_and_can_be_retried() {
    for domain in [
        "instance",
        "topology atom",
        "topology bond",
        "chain",
        "residue",
        "atom site",
        "geometry atom",
        "geometry bond",
    ] {
        let destination = annotated(None);
        let incompatible = annotated(Some(domain));
        let mut editor = destination.to_editor();
        editor.append_structure(&destination).unwrap();
        let before = format!("{editor:?}");
        let error = editor.append_structure(&incompatible).unwrap_err();
        // The domain is the message; the conflicting key is in the source.
        let chain = error_chain(&error);
        assert!(chain.contains(domain), "{chain}");
        assert!(chain.contains("tag"), "{chain}");
        assert_eq!(format!("{editor:?}"), before, "rollback for {domain}");
        editor.append_structure(&destination).unwrap();
        let result = editor.finish().unwrap();
        assert_import(&destination, &result, 3);
        assert_import(&destination, &result, 6);
    }
}

#[test]
fn coordinates_and_property_units_are_preserved_with_missing_rows() {
    let mut destination = structure("CC");
    let mut source = structure("CO");
    let destination_atom = destination.topology().atom_ids()[0];
    let source_atom = source.topology().atom_ids()[0];
    set_atom_value(
        &mut destination,
        destination_atom,
        key("distance"),
        PropertyValue::real(10.0, ANGSTROM).unwrap(),
    );
    set_atom_value(
        &mut source,
        source_atom,
        key("distance"),
        PropertyValue::real(2.0, NANOMETER).unwrap(),
    );
    set_atom_value(
        &mut destination,
        destination_atom,
        key("destination_only"),
        PropertyValue::Bool(true),
    );
    set_atom_value(
        &mut source,
        source_atom,
        key("source_only"),
        PropertyValue::String("note".into()),
    );
    source
        .geometry_mut()
        .set_positions(Quantity::new(
            vec![Point3::new(2.0, 3.0, 4.0), Point3::new(-1.0, 8.0, 0.0)],
            NANOMETER,
        ))
        .unwrap();
    let mut editor = destination.to_editor();
    editor.append_structure(&source).unwrap();
    let result = editor.finish().unwrap();
    let target = &result;
    let new_atom = target.topology().atom_ids()[2];
    assert_eq!(
        target.position(new_atom).unwrap(),
        source.position(source_atom).unwrap()
    );
    for (id, expected) in [(destination_atom, 1.0), (new_atom, 2.0)] {
        let Some(PropertyValue::Real { value, unit }) = atom_value(target, id, &key("distance"))
        else {
            panic!("real value")
        };
        assert!(
            (Quantity::new(value, unit)
                .into_unit(NANOMETER)
                .unwrap()
                .into_value()
                - expected)
                .abs()
                < 1e-12
        );
    }
    assert_eq!(atom_value(target, new_atom, &key("destination_only")), None);
    assert_eq!(
        atom_value(target, destination_atom, &key("source_only")),
        None
    );
    assert_eq!(
        atom_value(target, target.topology().atom_ids()[3], &key("distance")),
        None
    );
    // An incompatible dimension rejects even though both columns are Real.
    source
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .remove(&key("distance"))
        .unwrap();
    set_atom_value(
        &mut source,
        source_atom,
        key("distance"),
        PropertyValue::real(300.0, KELVIN).unwrap(),
    );
    let mut editor = destination.to_editor();
    let before = format!("{editor:?}");
    assert!(matches!(
        editor.append_structure(&source),
        Err(StructureEditError::AppendProperty {
            domain: kekule::properties::PropertyDomain::GeometryAtoms,
            ..
        })
    ));
    assert_eq!(format!("{editor:?}"), before);
    // So does a value too large for the draft's unit: the largest length in
    // nanometres has no finite value in ångströms.
    source
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .remove(&key("distance"))
        .unwrap();
    set_atom_value(
        &mut source,
        source_atom,
        key("distance"),
        PropertyValue::real(f64::MAX, NANOMETER).unwrap(),
    );
    let mut editor = destination.to_editor();
    let before = format!("{editor:?}");
    assert!(matches!(
        editor.append_structure(&source),
        Err(StructureEditError::AppendProperty {
            domain: kekule::properties::PropertyDomain::GeometryAtoms,
            ..
        })
    ));
    assert_eq!(format!("{editor:?}"), before);
}

fn cell(size: f64, axes: [bool; 3]) -> PeriodicCell {
    PeriodicCell::orthorhombic(
        Quantity::new(Vector3::new(size, size, size), NANOMETER),
        axes,
    )
    .unwrap()
}

#[test]
fn periodic_cell_rules_are_explicit_and_transactional() {
    let mut source = structure("CO");
    source.geometry_mut().set_cell(Some(cell(4.0, [true; 3])));
    let mut empty = StructureEditor::new();
    empty.append_structure(&source).unwrap();
    assert_eq!(empty.finish().unwrap().cell(), source.cell());
    let destination = structure("C");
    let mut editor = destination.to_editor();
    let before = format!("{editor:?}");
    assert!(matches!(
        editor.append_structure(&source),
        Err(StructureEditError::IncompatibleAppendCell)
    ));
    assert_eq!(format!("{editor:?}"), before);
    editor.set_cell(Some(
        PeriodicCell::orthorhombic(
            Quantity::new(Vector3::new(40.0, 40.0, 40.0), ANGSTROM),
            [true; 3],
        )
        .unwrap(),
    ));
    editor.append_structure(&source).unwrap();
    for wrong in [
        cell(5.0, [true; 3]),
        cell(4.0 + 1e-10, [true; 3]),
        cell(4.0, [true, true, false]),
    ] {
        source.geometry_mut().set_cell(Some(wrong));
        let before = format!("{editor:?}");
        assert!(matches!(
            editor.append_structure(&source),
            Err(StructureEditError::IncompatibleAppendCell)
        ));
        assert_eq!(format!("{editor:?}"), before);
    }
    source.geometry_mut().set_cell(None);
    editor.append_structure(&source).unwrap();
    let expected = *editor.cell().unwrap();
    assert_eq!(editor.finish().unwrap().cell(), Some(&expected));
}

#[test]
fn borrowed_member_geometry_and_plain_finish_need_no_intermediate_structure() {
    let source = annotated(None);
    let set = StructureSet::from_structures([source.clone()]).unwrap();
    let member = set.iter().next().unwrap();
    let mut editor = StructureEditor::new();
    let imported = editor.append_structure(&member).unwrap();
    for &id in source.topology().atom_ids() {
        assert_eq!(
            editor.position(imported.atom(id).unwrap()).unwrap(),
            source.position(id).unwrap()
        );
    }
    let result = editor.finish().unwrap();
    assert_eq!(result.atom_count(), source.atom_count());
    assert_eq!(
        result.topology().definition_count(),
        source.topology().definition_count()
    );
    assert_eq!(result.properties().atoms(), source.properties().atoms());
}

#[test]
fn editing_one_imported_occurrence_preserves_others_and_their_instance_annotations() {
    let source = annotated(None);
    let mut editor = StructureEditor::new();
    let imported = editor.append_structure(&source).unwrap();
    let source_atom = source.topology().atom_ids()[0];
    let replacement = source
        .topology()
        .atom(source_atom)
        .unwrap()
        .atom()
        .clone()
        .with_formal_charge(1);
    editor
        .replace_atom(imported.atom(source_atom).unwrap(), replacement)
        .unwrap();
    let result = editor.finish().unwrap();
    assert_eq!(result.topology().definition_count(), 3);
    assert_eq!(result.positions(), source.positions());
    assert_eq!(
        result.topology().atom(source_atom).unwrap().formal_charge(),
        1
    );
    for molecule in source.topology().instances() {
        let id = molecule.id();
        let target = id; // No membership change: occurrences retain their input order.
        let before = molecule.molecule();
        let after = result.topology().instance(target).unwrap().molecule();
        if id == source_atom.instance() {
            assert_eq!(
                result
                    .topology()
                    .properties()
                    .molecule_instances()
                    .value(&key("tag"), target)
                    .unwrap(),
                None
            );
            assert!(after.perception().valence().is_none());
        } else {
            assert_eq!(before, after);
            assert_eq!(before.perception(), after.perception());
            assert_rows(
                source.topology().properties().molecule_instances(),
                result.topology().properties().molecule_instances(),
                &[(id.index(), target.index())],
            );
        }
    }
}

#[test]
fn edited_source_ids_and_reordered_definition_occurrences_keep_dense_state_associated() {
    let molecule = kekule::smiles::to_molecules("CCO").unwrap().pop().unwrap();
    let mut edit = molecule.to_editor();
    edit.delete_atom(AtomId::new(0)).unwrap();
    let sparse = edit.finish().unwrap();
    // Publication renumbers the surviving atoms densely.
    assert_eq!(
        sparse.atom_ids().collect::<Vec<_>>(),
        [AtomId::new(0), AtomId::new(1)]
    );
    let sodium = kekule::smiles::to_molecules("[Na+]")
        .unwrap()
        .pop()
        .unwrap();
    let sparse = Arc::new(sparse);
    let mut topology =
        Topology::from_molecules([Arc::new(sodium), Arc::clone(&sparse), sparse]).unwrap();
    assert_eq!(topology.definition_count(), 2);
    topology
        .properties_mut()
        .atoms_mut()
        .insert(key("tag"), column(5, 200, false))
        .unwrap();
    topology
        .properties_mut()
        .bonds_mut()
        .insert(key("tag"), column(2, 300, false))
        .unwrap();
    let mut source = Structure::new(topology, positions(5)).unwrap();
    let mut geometry = source.geometry_mut();
    let mut properties = geometry.properties_mut();
    properties
        .atoms_mut()
        .insert(key("tag"), column(5, 400, false))
        .unwrap();
    properties
        .bonds_mut()
        .insert(key("tag"), column(2, 500, false))
        .unwrap();
    let mut destination = structure("CCC").into_editor();
    let deleted = destination.topology().atom_ids().next().unwrap();
    destination.delete_atom(deleted).unwrap();
    destination.append_structure(&source).unwrap();
    let result = destination.finish().unwrap();
    assert_import(&source, &result, 1);
    assert_eq!(result.topology().definition_count(), 3);
}

fn kras() -> Structure {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/mmcif/9UOH.cif");
    kekule::mmcif::parse_str(&std::fs::read_to_string(path).unwrap(), Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
        .into_structure()
}

#[test]
fn appended_copies_share_identical_definitions() {
    // Two separately read copies share no definition by allocation.
    let (first, second) = (kras(), kras());
    let source = first.topology();
    assert_eq!(source.definition_count(), 6);
    let instances = source.instance_count();
    let mut editor = StructureEditor::new();
    editor.append_structure(&first).unwrap();
    editor.append_structure(&second).unwrap();
    let merged = editor.finish().unwrap();
    assert_eq!(merged.topology().definition_count(), 6);
    assert_eq!(merged.topology().instance_count(), 2 * instances);
    let definition = |structure: &Structure, index: usize| {
        structure
            .topology()
            .instance(MoleculeInstanceId::new(index as u32))
            .unwrap()
            .definition_id()
    };
    for index in 0..instances {
        assert_eq!(
            definition(&merged, index),
            definition(&merged, instances + index)
        );
    }

    // Appending to a draft of the merged structure shares its source definitions.
    let mut editor = merged.to_editor();
    editor.append_structure(&kras()).unwrap();
    let tripled = editor.finish().unwrap();
    assert_eq!(tripled.topology().definition_count(), 6);
    assert_eq!(tripled.topology().instance_count(), 3 * instances);
    for index in 0..instances {
        assert_eq!(
            definition(&tripled, index),
            definition(&tripled, 2 * instances + index)
        );
    }

    // Editing one occurrence of a shared definition leaves the others.
    let gdp = source
        .residues()
        .find(|residue| residue.name() == "GDP")
        .unwrap();
    let gdp_atom = gdp.atom_sites().next().unwrap().atom();
    let mut editor = tripled.to_editor();
    let charged = gdp_atom.atom().clone().with_formal_charge(1);
    let target = editor
        .topology()
        .atom_handle(InstanceAtomId::new(
            MoleculeInstanceId::new((2 * instances + gdp_atom.id().instance().index()) as u32),
            gdp_atom.id().atom(),
        ))
        .unwrap();
    editor.replace_atom(target, charged).unwrap();
    let edited = editor.finish().unwrap();
    assert_eq!(edited.topology().definition_count(), 7);
    let gdp_instance = gdp_atom.id().instance().index();
    let molecule = |index: usize| {
        edited
            .topology()
            .instance(MoleculeInstanceId::new(index as u32))
            .unwrap()
            .molecule()
            .clone()
    };
    let original = source
        .instance(gdp_atom.id().instance())
        .unwrap()
        .molecule();
    assert_eq!(&molecule(gdp_instance), original);
    assert_eq!(&molecule(instances + gdp_instance), original);
    assert_ne!(&molecule(2 * instances + gdp_instance), original);
}

#[test]
fn a_class_edit_stays_with_its_occurrence_around_appends() {
    let water = kekule::smiles::to_molecules("O").unwrap().pop().unwrap();
    let mut editor = TopologyEditor::new();
    let atom = editor.add_molecule(water).unwrap().atoms()[&AtomId::new(0)];
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor.add_residue(chain, "UNL", None, None, None).unwrap();
    editor
        .add_atom_site(residue, atom, AtomSiteMetadata::default())
        .unwrap();
    editor
        .set_residue_class(residue, ResidueClass::Water)
        .unwrap();
    let source = Structure::new(editor.finish().unwrap(), positions(1)).unwrap();
    let residue = source.topology().residues().next().unwrap().id();
    let classes = |structure: &Structure| {
        structure
            .topology()
            .instances()
            .map(|instance| instance.class())
            .collect::<Vec<_>>()
    };
    assert_eq!(classes(&source), [MoleculeClass::Water]);
    let to_ion = |editor: &mut StructureEditor| {
        let handle = editor.topology().residue_handle(residue).unwrap();
        editor
            .topology_mut()
            .set_residue_class(handle, ResidueClass::Ion)
            .unwrap();
    };

    // Edit, then append: the appended original keeps its class.
    let mut editor = source.to_editor();
    to_ion(&mut editor);
    assert_eq!(
        classes(&editor.clone().finish().unwrap()),
        [MoleculeClass::Ion]
    );
    editor.append_structure(&source).unwrap();
    let merged = editor.finish().unwrap();
    assert_eq!(merged.topology().definition_count(), 2);
    assert_eq!(classes(&merged), [MoleculeClass::Ion, MoleculeClass::Water]);

    // Append, then edit: the occurrences share a definition until the edit
    // gives the edited one its own.
    let mut editor = source.to_editor();
    editor.append_structure(&source).unwrap();
    assert_eq!(
        editor
            .clone()
            .finish()
            .unwrap()
            .topology()
            .definition_count(),
        1
    );
    to_ion(&mut editor);
    let merged = editor.finish().unwrap();
    assert_eq!(merged.topology().definition_count(), 2);
    assert_eq!(classes(&merged), [MoleculeClass::Ion, MoleculeClass::Water]);
}

#[test]
fn a_class_edit_of_one_water_leaves_the_others() {
    let structure = kras();
    let water = structure
        .topology()
        .definitions()
        .find(|definition| definition.class() == MoleculeClass::Water)
        .unwrap()
        .id();
    let waters = structure
        .topology()
        .instances()
        .filter(|instance| instance.definition_id() == water)
        .collect::<Vec<_>>();
    assert_eq!(waters.len(), 93);
    let residue = waters[0].residues().next().unwrap().id();
    let mut editor = structure.to_editor();
    let handle = editor.topology().residue_handle(residue).unwrap();
    editor
        .topology_mut()
        .set_residue_class(handle, ResidueClass::Ion)
        .unwrap();
    let edited = editor.finish().unwrap();
    let topology = edited.topology();
    assert_eq!(topology.definition_count(), 7);
    let ion = topology.instance(waters[0].id()).unwrap();
    assert_eq!(ion.class(), MoleculeClass::Ion);
    let others = waters[1..]
        .iter()
        .map(|water| topology.instance(water.id()).unwrap())
        .collect::<Vec<_>>();
    assert!(others
        .iter()
        .all(|water| water.class() == MoleculeClass::Water));
    assert!(others
        .iter()
        .all(|water| water.definition_id() == others[0].definition_id()));
    assert_ne!(ion.definition_id(), others[0].definition_id());
}

/// Appended copies whose chains are renamed keep every residue label and
/// site metadata of their source, except that a site's chain identifiers
/// take the new ones where they named the old ones. The source keeps its
/// own.
#[test]
fn renamed_copies_keep_their_labels_and_site_metadata() {
    let kras = kras();
    // The first site names a chain of its own, which renaming keeps.
    let mut editor = kras.to_editor();
    let odd = kras.topology().atom_sites().next().unwrap();
    let handle = editor.topology().atom_site_handle(odd.id()).unwrap();
    let metadata = odd.metadata().clone().with_label_asym_id(Some("Z".into()));
    editor.set_atom_site_metadata(handle, metadata).unwrap();
    let source = editor.finish().unwrap();
    // Owned copies, taken before appending: a change to the shared rows in
    // place would show in the source as in the copies.
    let labels = |site: kekule::topology::AtomSiteView<'_>| {
        let residue = site.residue();
        format!(
            "{:?}",
            (
                residue.name(),
                residue.label_comp_id(),
                residue.author_comp_id(),
                residue.label_seq_id(),
                residue.author_seq_id(),
                residue.insertion_code(),
            )
        )
    };
    let snapshot = |structure: &Structure| {
        structure
            .topology()
            .atom_sites()
            .map(|site| {
                let chain = site.residue().chain();
                (
                    labels(site),
                    site.metadata().clone(),
                    chain.label_id().to_owned(),
                    chain.author_id().map(str::to_owned),
                )
            })
            .collect::<Vec<_>>()
    };
    let sites = snapshot(&source);

    let copies = 3;
    let mut editor = StructureEditor::new();
    for copy in 0..copies {
        let appended = editor.append_structure(&source).unwrap();
        for chain in source.topology().chains().filter(|_| copy > 0) {
            editor
                .set_chain_identifiers(
                    appended.chain(chain.id()).unwrap(),
                    format!("{}{copy}", chain.label_id()),
                    chain.author_id().map(|author| format!("{author}{copy}")),
                )
                .unwrap();
        }
    }
    let merged = editor.finish().unwrap();
    assert_eq!(snapshot(&source), sites);
    assert_eq!(merged.topology().atom_sites().len(), copies * sites.len());
    for (index, site) in merged.topology().atom_sites().enumerate() {
        let copy = index / sites.len();
        let (residue_labels, metadata, label, author) = &sites[index % sites.len()];
        assert_eq!(&labels(site), residue_labels, "site {index}");
        let mut expected = metadata.clone();
        if copy > 0 {
            if expected.label_asym_id() == Some(label) {
                expected = expected.with_label_asym_id(Some(format!("{label}{copy}")));
            }
            if expected.auth_asym_id().is_some() && expected.auth_asym_id() == author.as_deref() {
                expected = expected
                    .with_auth_asym_id(author.as_ref().map(|author| format!("{author}{copy}")));
            }
        }
        assert_eq!(site.metadata(), &expected, "site {index}");
    }
    let first = merged.topology().atom_sites().nth(sites.len()).unwrap();
    assert_eq!(first.metadata().label_asym_id(), Some("Z"));
    assert_ne!(
        first.metadata().auth_asym_id(),
        odd.metadata().auth_asym_id()
    );
}
