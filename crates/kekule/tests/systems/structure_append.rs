//! Appending structures: [`Structure::appended`] copies other structures'
//! topologies and geometry rows into one, and [`TopologyEditor::append`]
//! with [`Structure::edited`] composes an append with other edits.

use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::molecule::{Atom, Element};
use kekule::properties::{
    PropertyColumn, PropertyDomain, PropertyKey, PropertyTable, PropertyUnit, PropertyValue,
};
use kekule::structure::{
    Forces, Positions, Structure, StructureError, StructureSet, StructureView, Velocities,
};
use kekule::topology::{
    AtomIndex, BondIndex, ChainIndex, EditMap, ResidueIndex, Topology, TopologyEditError,
    TopologyEditor,
};
use kekule::units::{Area, Length, Time};
use std::collections::BTreeMap;
use std::sync::Arc;

fn key(name: &str) -> PropertyKey {
    PropertyKey::new(name).unwrap()
}
fn atom_value(structure: &Structure, atom: AtomIndex, name: &PropertyKey) -> Option<PropertyValue> {
    structure
        .topology()
        .properties()
        .atoms()
        .value(name, atom)
        .unwrap()
}
fn set_atom_value(
    structure: &mut Structure,
    atom: AtomIndex,
    name: PropertyKey,
    value: PropertyValue,
) {
    structure
        .topology_properties_mut()
        .atoms_mut()
        .set_value(name, atom, Some(value))
        .unwrap();
}
fn atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).unwrap())
}
fn positions(count: usize) -> Positions {
    Positions::from_angstrom(
        (0..count)
            .map(|i| Point3::new(i as f64 + 0.25, 2.0, -1.0))
            .collect::<Vec<_>>(),
    )
    .unwrap()
}
fn structure(smiles: &str) -> Structure {
    let topology = kekule::smiles::to_topology(smiles).unwrap();
    let count = topology.atom_count();
    Structure::new(topology, positions(count)).unwrap()
}
/// A structure of no atoms, the destination of a draft that starts empty.
fn empty() -> Structure {
    Structure::new(Topology::default(), Positions::zeros(0)).unwrap()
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

/// A draft of `destination`'s topology with each of `sources` appended, the
/// append maps, and the position of every appended atom by draft index.
fn appended(
    destination: &Structure,
    sources: &[StructureView<'_>],
) -> (TopologyEditor, Vec<EditMap>, BTreeMap<AtomIndex, Point3>) {
    let mut editor = destination.topology().edit();
    let mut maps = Vec::new();
    let mut added = BTreeMap::new();
    for source in sources {
        let map = editor.append(source.topology()).unwrap();
        for atom in source.topology().atom_ids() {
            added.insert(map.atom(atom).unwrap(), source.position(atom).unwrap());
        }
        maps.push(map);
    }
    (editor, maps, added)
}

/// Publishes `editor`, a draft of `destination`'s topology, and carries the
/// destination's geometry through it, with `added` positions by draft index
/// for the atoms the draft added.
fn publish(
    destination: &Structure,
    editor: TopologyEditor,
    added: &BTreeMap<AtomIndex, Point3>,
) -> (Structure, EditMap) {
    let (topology, map) = editor.finish().unwrap();
    let points = map
        .inverse_atoms()
        .into_iter()
        .map(Option::unwrap)
        .filter(|draft| draft.index() >= map.source_atom_count())
        .map(|draft| added[&draft])
        .collect::<Vec<_>>();
    (destination.edited(topology, &map, &points).unwrap(), map)
}

/// `destination` with each of `sources` appended, and where each source's
/// entities landed.
fn append(destination: &Structure, sources: &[StructureView<'_>]) -> (Structure, Vec<Landing>) {
    let (target, maps) = destination.appended(sources).unwrap();
    // The same append through a draft gives the same topology and lands
    // every entity in the same place.
    let (editor, drafted, _) = appended(destination, sources);
    let (through_draft, published) = editor.finish().unwrap();
    assert_eq!(*target.topology(), through_draft);
    for (map, drafted) in maps.iter().zip(&drafted) {
        assert_eq!(Landing::of(map), Landing::new(drafted, &published));
    }
    (target, maps.iter().map(Landing::of).collect())
}

/// Where the atoms, bonds, chains, and residues of an appended topology
/// landed in the published one.
#[derive(Debug, PartialEq)]
struct Landing {
    atoms: Vec<AtomIndex>,
    bonds: Vec<BondIndex>,
    chains: Vec<ChainIndex>,
    residues: Vec<ResidueIndex>,
}

impl Landing {
    /// The landing of a map in which every appended entity survives.
    fn of(map: &EditMap) -> Self {
        Self {
            atoms: map.atoms().iter().map(|atom| atom.unwrap()).collect(),
            bonds: map.bonds().iter().map(|bond| bond.unwrap()).collect(),
            chains: map.chains().iter().map(|chain| chain.unwrap()).collect(),
            residues: map
                .residues()
                .iter()
                .map(|residue| residue.unwrap())
                .collect(),
        }
    }

    /// Composes the append map with the publication map; every appended
    /// entity survives.
    fn new(appended: &EditMap, published: &EditMap) -> Self {
        Self {
            atoms: appended
                .atoms()
                .iter()
                .map(|draft| published.atom(draft.unwrap()).unwrap())
                .collect(),
            bonds: appended
                .bonds()
                .iter()
                .map(|draft| published.bond(draft.unwrap()).unwrap())
                .collect(),
            chains: appended
                .chains()
                .iter()
                .map(|draft| published.chain(draft.unwrap()).unwrap())
                .collect(),
            residues: appended
                .residues()
                .iter()
                .map(|draft| published.residue(draft.unwrap()).unwrap())
                .collect(),
        }
    }
}

// Focused synthetic regression: three copies of one stereochemical molecule
// in one residue that crosses molecular boundaries, perceived, with
// annotations in every supported domain.
fn annotated(conflict: Option<&str>) -> Structure {
    let mut molecule = kekule::smiles::to_topology("N[C@@H](C)C(=O)O").unwrap();
    molecule.perceive().unwrap();
    kekule::stereo::cip::assign_cip_descriptors(&mut molecule, Default::default()).unwrap();
    assert!(molecule.perception().valence().is_some());
    assert!(molecule.perception().cip().is_some());
    assert!(molecule.stereo_elements().count() > 0);
    let mut editor = TopologyEditor::new();
    let copies = (0..3)
        .map(|_| editor.append(&molecule).unwrap())
        .collect::<Vec<_>>();
    let chain = editor.add_chain("A", Some("source-A".into())).unwrap();
    let residue = editor
        .add_residue(chain, "LIG", Some(9), Some("42".into()), Some("B".into()))
        .unwrap();
    editor
        .set_residue_component_ids(residue, Some("ALA".into()), Some("ALT".into()))
        .unwrap();
    for copy in &copies {
        for id in molecule.atom_ids() {
            let atom = copy.atom(id).unwrap();
            editor.set_atom_residue(atom, Some(residue)).unwrap();
            editor
                .set_label_atom_name(atom, Some(&format!("L{}", id.index())))
                .unwrap();
            editor
                .set_author_atom_name(atom, Some(&format!("X{}", id.index())))
                .unwrap();
        }
    }
    let (mut topology, _) = editor.finish().unwrap();
    topology.perceive().unwrap();
    kekule::stereo::cip::assign_cip_descriptors(&mut topology, Default::default()).unwrap();
    assert_eq!(topology.molecule_count(), 3);
    let atom_count = molecule.atom_count() * 3;
    let bond_count = molecule.bond_count() * 3;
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
        .insert(key("tag"), column(atom_count, 900, false))
        .unwrap();
    structure
        .geometry_mut()
        .properties_mut()
        .bonds_mut()
        .insert(key("tag"), column(bond_count, 1000, false))
        .unwrap();
    for i in (0..atom_count).step_by(2) {
        let row = AtomIndex::new(i as u32);
        structure
            .geometry_mut()
            .set_occupancy(row, Some(0.75))
            .unwrap();
        structure
            .geometry_mut()
            .set_b_factor(row, Some(Area::from_angstrom2(15.0 + i as f64)))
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

/// Checks every atom, bond, position, hierarchy label, and topology
/// property row of `source` against where `landing` says it went in
/// `target`, and each source molecule against the molecule it became.
fn assert_import(source: &Structure, target: &Structure, landing: &Landing) {
    let (from, to) = (source.topology(), target.topology());
    let atoms = from
        .atom_ids()
        .map(|id| {
            let other = landing.atoms[id.index()];
            assert_eq!(from.atom(id).unwrap(), to.atom(other).unwrap());
            assert_eq!(
                source.position(id).unwrap(),
                target.position(other).unwrap()
            );
            assert_eq!(from.label_atom_name(id), to.label_atom_name(other));
            assert_eq!(from.author_atom_name(id), to.author_atom_name(other));
            let (before, after) = (from.residue_of(id), to.residue_of(other));
            assert_eq!(before.is_some(), after.is_some());
            if let (Some(before), Some(after)) = (before, after) {
                assert_eq!(landing.residues[before.index().index()], after.index());
                assert_eq!(before.atoms().len(), after.atoms().len());
                assert_eq!(before.name(), after.name());
                assert_eq!(before.label_seq_id(), after.label_seq_id());
                assert_eq!(before.author_seq_id(), after.author_seq_id());
                assert_eq!(before.insertion_code(), after.insertion_code());
                assert_eq!(before.label_comp_id(), after.label_comp_id());
                assert_eq!(before.author_comp_id(), after.author_comp_id());
                assert_eq!(before.class(), after.class());
                assert_rows(
                    from.properties().residues(),
                    to.properties().residues(),
                    &[(before.index().index(), after.index().index())],
                );
                let (before, after) = (before.chain(), after.chain());
                assert_eq!(landing.chains[before.index().index()], after.index());
                assert_eq!(before.residues().len(), after.residues().len());
                assert_eq!(before.label_id(), after.label_id());
                assert_eq!(before.author_id(), after.author_id());
                assert_rows(
                    from.properties().chains(),
                    to.properties().chains(),
                    &[(before.index().index(), after.index().index())],
                );
            }
            (id.index(), other.index())
        })
        .collect::<Vec<_>>();
    assert_rows(from.properties().atoms(), to.properties().atoms(), &atoms);
    let bonds = from
        .bonds()
        .map(|(id, before)| {
            let other = landing.bonds[id.index()];
            let after = to.bond(other).unwrap();
            assert_eq!(before.order(), after.order());
            assert_eq!(landing.atoms[before.a().index()], after.a());
            assert_eq!(landing.atoms[before.b().index()], after.b());
            (id.index(), other.index())
        })
        .collect::<Vec<_>>();
    assert_rows(from.properties().bonds(), to.properties().bonds(), &bonds);
    for molecule in from.molecules() {
        let first = landing.atoms[molecule.atoms()[0].index()];
        let copy = to.molecule_of(first).unwrap();
        assert_eq!(molecule.class(), copy.class());
        assert_eq!(molecule.to_topology().0, copy.to_topology().0);
    }
}

#[test]
fn complete_import_preserves_every_topology_scope_and_shares_unique_molecules() {
    let source = annotated(None);
    let before = format!("{source:?}");
    let view = source.as_structure_view();
    let (target, landings) = append(&source, &[view, view]);
    assert_eq!(target.atom_count(), source.atom_count() * 3);
    assert_eq!(target.topology().molecule_count(), 9);
    // Every copy is one unique molecule.
    let unique = target.topology().unique_molecules();
    assert_eq!(unique.len(), 1);
    assert!((0..9).all(|molecule| unique.class_of(molecule) == Some(0)));
    assert_eq!(target.topology().chain_count(), 3); // Equal labels never merge chains.
    assert_eq!(target.topology().residue_count(), 3);
    // The destination keeps its owner properties; the appended copies'
    // are not copied.
    assert_eq!(
        target.topology().properties().owner(),
        source.topology().properties().owner()
    );
    assert_eq!(target.properties().owner(), source.properties().owner());
    // Appending changes chemistry, so perception is dropped and not copied.
    assert!(target.topology().perception().valence().is_none());
    assert!(target.topology().perception().cip().is_none());
    assert_import(&source, &target, &landings[0]);
    assert_import(&source, &target, &landings[1]);
    // The destination's own atoms keep their rows in every table.
    assert_same_rows(source.properties().atoms(), target.properties().atoms());
    assert_same_rows(source.properties().bonds(), target.properties().bonds());
    let (from, to) = (
        source.topology().properties(),
        target.topology().properties(),
    );
    assert_same_rows(from.atoms(), to.atoms());
    assert_same_rows(from.bonds(), to.bonds());
    assert_same_rows(from.chains(), to.chains());
    assert_same_rows(from.residues(), to.residues());
    for id in source.topology().atom_ids() {
        assert_eq!(target.position(id).unwrap(), source.position(id).unwrap());
        assert_eq!(target.occupancy(id), source.occupancy(id));
        assert_eq!(target.b_factor(id), source.b_factor(id));
        assert_ne!(landings[0].atoms[id.index()], landings[1].atoms[id.index()]);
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
    let receptor_atom = AtomIndex::new(0);
    let source_bond = BondIndex::new(0);
    let mut editor = receptor.topology().edit();
    // Existing deleted slots must not shift imported coordinates or property rows.
    editor.delete_atom(AtomIndex::new(1)).unwrap();
    let imported = editor.append(ligand.topology()).unwrap();
    let left = imported.atom(AtomIndex::new(0)).unwrap();
    let right = imported.atom(AtomIndex::new(1)).unwrap();
    let hydrogen = editor.add_atom(atom("H")).unwrap();
    let hydrogen_position = Point3::new(0.9, 0.1, 0.2);
    let added = BTreeMap::from([
        (left, ligand.position(AtomIndex::new(0)).unwrap()),
        (right, ligand.position(AtomIndex::new(1)).unwrap()),
        (hydrogen, hydrogen_position),
    ]);
    editor
        .add_bond(left, hydrogen, kekule::molecule::BondOrder::Single)
        .unwrap();
    editor
        .add_bond(receptor_atom, left, kekule::molecule::BondOrder::Single)
        .unwrap();
    let (linked, _) = publish(&receptor, editor.clone(), &added);
    assert_eq!(linked.topology().molecule_count(), 1);
    assert_eq!(linked.atom_count(), 4);
    assert_eq!(linked.topology().bond_count(), 3);
    let find = |structure: &Structure, symbol: &str| {
        structure
            .topology()
            .atoms()
            .find(|(_, atom)| atom.element().symbol() == symbol)
            .unwrap()
            .0
    };
    let oxygen = find(&linked, "O");
    assert_eq!(
        linked.position(oxygen).unwrap(),
        ligand.position(AtomIndex::new(1)).unwrap()
    );
    let h = find(&linked, "H");
    assert_eq!(linked.position(h).unwrap(), hydrogen_position);
    let removed = imported.bond(source_bond).unwrap();
    editor.delete_bond(removed).unwrap();
    assert!(editor.bond(removed).is_none());
    let (split, _) = publish(&receptor, editor.clone(), &added);
    assert_eq!(split.topology().molecule_count(), 2);
    assert_eq!(split.atom_count(), 4);
    assert_eq!(split.topology().bond_count(), 2);
    let oxygen = find(&split, "O");
    assert_eq!(
        split.topology().molecule_of(oxygen).unwrap().atom_count(),
        1
    );
    assert_eq!(
        split.position(oxygen).unwrap(),
        ligand.position(AtomIndex::new(1)).unwrap()
    );
    editor.delete_atom(left).unwrap();
    editor.delete_atom(right).unwrap();
    assert!(editor.atom(left).is_none());
    assert!(editor.atom(right).is_none());
    let (deleted, _) = publish(&receptor, editor, &added);
    assert_eq!(deleted.atom_count(), 2);
    assert_eq!(deleted.topology().molecule_count(), 2);
    assert_eq!(deleted.topology().bond_count(), 0);
    assert_eq!(
        deleted
            .topology()
            .atoms()
            .map(|(_, a)| a.element().symbol())
            .collect::<Vec<_>>(),
        ["C", "H"]
    );
    assert_eq!(
        deleted.position(AtomIndex::new(0)).unwrap(),
        receptor.position(receptor_atom).unwrap()
    );
    assert_eq!(
        deleted.position(AtomIndex::new(1)).unwrap(),
        linked.position(h).unwrap()
    );
}

#[test]
fn appended_indices_stay_invalid_after_clearing_the_draft() {
    let source = structure("CO");
    let mut editor = source.topology().edit();
    let imported = editor.append(source.topology()).unwrap();
    let imported_atom = imported.atom(AtomIndex::new(0)).unwrap();
    assert!(imported.atom(AtomIndex::new(999)).is_none());
    editor.clear();
    assert!(editor.atom(imported_atom).is_none());
    assert!(editor.delete_atom(imported_atom).is_err());
    let sodium = editor.add_atom(atom("Na")).unwrap();
    // Cleared slots are never reused.
    assert_ne!(sodium, imported_atom);
    assert!(editor.atom(imported_atom).is_none());
    assert!(editor.delete_atom(imported_atom).is_err());
    let (result, map) = publish(
        &source,
        editor,
        &BTreeMap::from([(sodium, Point3::origin())]),
    );
    assert!(source
        .topology()
        .atom_ids()
        .all(|atom| map.atom(atom).is_none()));
    assert_eq!(result.atom_count(), 1);
    assert_eq!(result.topology().molecule_count(), 1);
    assert_eq!(
        result
            .topology()
            .atom(AtomIndex::new(0))
            .unwrap()
            .element()
            .symbol(),
        "Na"
    );
    assert_eq!(
        result.position(AtomIndex::new(0)).unwrap(),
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
    for domain in ["topology atom", "topology bond", "chain", "residue"] {
        let destination = annotated(None);
        let incompatible = annotated(Some(domain));
        let mut editor = destination.topology().edit();
        let first = editor.append(destination.topology()).unwrap();
        let before = format!("{editor:?}");
        let error = editor.append(incompatible.topology()).unwrap_err();
        // The domain is the message; the conflicting key is in the source.
        let chain = error_chain(&error);
        assert!(chain.contains(domain), "{chain}");
        assert!(chain.contains("tag"), "{chain}");
        assert_eq!(format!("{editor:?}"), before, "rollback for {domain}");
        let second = editor.append(destination.topology()).unwrap();
        let mut added = BTreeMap::new();
        for map in [&first, &second] {
            for atom in destination.topology().atom_ids() {
                added.insert(map.atom(atom).unwrap(), destination.position(atom).unwrap());
            }
        }
        let (result, published) = publish(&destination, editor, &added);
        assert_import(&destination, &result, &Landing::new(&first, &published));
        assert_import(&destination, &result, &Landing::new(&second, &published));
    }
}

#[test]
fn coordinates_and_property_units_are_preserved_with_missing_rows() {
    let mut destination = structure("CC");
    let mut source = structure("CO");
    let destination_atom = AtomIndex::new(0);
    let source_atom = AtomIndex::new(0);
    set_atom_value(
        &mut destination,
        destination_atom,
        key("distance"),
        PropertyValue::real(10.0, PropertyUnit::Angstrom).unwrap(),
    );
    set_atom_value(
        &mut source,
        source_atom,
        key("distance"),
        PropertyValue::real(2.0, PropertyUnit::Nanometer).unwrap(),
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
        .set_positions(&[Point3::new(2.0, 3.0, 4.0), Point3::new(-1.0, 8.0, 0.0)])
        .unwrap();
    let (target, _) = append(&destination, &[source.as_structure_view()]);
    let new_atom = AtomIndex::new(2);
    assert_eq!(
        target.position(new_atom).unwrap(),
        source.position(source_atom).unwrap()
    );
    for (id, expected) in [(destination_atom, 1.0), (new_atom, 2.0)] {
        let Some(PropertyValue::Real { value, unit }) = atom_value(&target, id, &key("distance"))
        else {
            panic!("real value")
        };
        assert!(
            (value * unit.conversion_factor_to(PropertyUnit::Nanometer).unwrap() - expected).abs()
                < 1e-12
        );
    }
    assert_eq!(
        atom_value(&target, new_atom, &key("destination_only")),
        None
    );
    assert_eq!(
        atom_value(&target, destination_atom, &key("source_only")),
        None
    );
    assert_eq!(
        atom_value(&target, AtomIndex::new(3), &key("distance")),
        None
    );
    // An incompatible dimension rejects even though both columns are Real.
    source
        .topology_properties_mut()
        .atoms_mut()
        .remove(&key("distance"))
        .unwrap();
    set_atom_value(
        &mut source,
        source_atom,
        key("distance"),
        PropertyValue::real(300.0, PropertyUnit::Kelvin).unwrap(),
    );
    let mut editor = destination.topology().edit();
    let before = format!("{editor:?}");
    assert!(matches!(
        editor.append(source.topology()),
        Err(TopologyEditError::AppendProperty {
            domain: PropertyDomain::TopologyAtoms,
            ..
        })
    ));
    assert_eq!(format!("{editor:?}"), before);
    // So does a value too large for the draft's unit: the largest length in
    // nanometres has no finite value in ångströms.
    source
        .topology_properties_mut()
        .atoms_mut()
        .remove(&key("distance"))
        .unwrap();
    set_atom_value(
        &mut source,
        source_atom,
        key("distance"),
        PropertyValue::real(f64::MAX, PropertyUnit::Nanometer).unwrap(),
    );
    let mut editor = destination.topology().edit();
    let before = format!("{editor:?}");
    assert!(matches!(
        editor.append(source.topology()),
        Err(TopologyEditError::AppendProperty {
            domain: PropertyDomain::TopologyAtoms,
            ..
        })
    ));
    assert_eq!(format!("{editor:?}"), before);
}

#[test]
fn a_set_member_appends_into_an_empty_structure_without_an_intermediate_one() {
    let source = annotated(None);
    let set = StructureSet::from_structures([source.clone()]).unwrap();
    let member = set.iter().next().unwrap();
    let (result, landings) = append(&empty(), &[member]);
    assert_eq!(result.atom_count(), source.atom_count());
    assert_eq!(result.positions(), source.positions());
    assert_eq!(result.occupancies(), source.occupancies());
    assert_eq!(result.b_factors(), source.b_factors());
    assert_eq!(result.properties().atoms(), source.properties().atoms());
    assert_eq!(
        result.topology().unique_molecules().len(),
        source.topology().unique_molecules().len()
    );
    assert_eq!(
        result.topology().properties().atoms(),
        source.topology().properties().atoms()
    );
    assert_import(&source, &result, &landings[0]);
}

#[test]
fn editing_one_appended_molecule_leaves_the_others() {
    let source = annotated(None);
    let mut editor = TopologyEditor::new();
    let imported = editor.append(source.topology()).unwrap();
    let source_atom = AtomIndex::new(0);
    let replacement = source
        .topology()
        .atom(source_atom)
        .unwrap()
        .clone()
        .with_formal_charge(1);
    editor
        .replace_atom(imported.atom(source_atom).unwrap(), replacement)
        .unwrap();
    let added = source
        .topology()
        .atom_ids()
        .map(|atom| (imported.atom(atom).unwrap(), source.position(atom).unwrap()))
        .collect();
    let (result, _) = publish(&empty(), editor, &added);
    // The edited molecule is a unique molecule of its own.
    assert_eq!(result.topology().unique_molecules().len(), 2);
    assert_eq!(result.positions(), source.positions());
    assert_eq!(
        result.topology().atom(source_atom).unwrap().formal_charge(),
        1
    );
    assert!(result.topology().perception().valence().is_none());
    // No membership change: molecules keep their input order.
    for (before, after) in source
        .topology()
        .molecules()
        .zip(result.topology().molecules())
    {
        if before.contains(source_atom) {
            assert_ne!(before.to_topology().0, after.to_topology().0);
        } else {
            assert_eq!(before.to_topology().0, after.to_topology().0);
        }
    }
}

#[test]
fn appending_after_a_deletion_keeps_every_row_with_its_atom() {
    let mut edit = kekule::smiles::to_topology("CCO").unwrap().edit();
    edit.delete_atom(AtomIndex::new(0)).unwrap();
    let (fragment, _) = edit.finish().unwrap();
    // Publication renumbers the surviving atoms densely.
    assert_eq!(
        fragment.atom_ids().collect::<Vec<_>>(),
        [AtomIndex::new(0), AtomIndex::new(1)]
    );
    let sodium = kekule::smiles::to_topology("[Na+]").unwrap();
    let mut editor = TopologyEditor::new();
    for part in [&sodium, &fragment, &fragment] {
        editor.append(part).unwrap();
    }
    let (mut topology, _) = editor.finish().unwrap();
    assert_eq!(topology.unique_molecules().len(), 2);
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
    let source = Structure::new(topology, positions(5)).unwrap();
    let destination = structure("CCC");
    let (mut editor, maps, added) = appended(&destination, &[source.as_structure_view()]);
    editor.delete_atom(AtomIndex::new(0)).unwrap();
    let (result, published) = publish(&destination, editor, &added);
    assert_import(&source, &result, &Landing::new(&maps[0], &published));
    assert_eq!(result.topology().unique_molecules().len(), 3);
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
fn appended_copies_share_unique_molecules() {
    let (first, second) = (kras(), kras());
    let source = first.topology();
    // The protein, which coordinates Mg2+ and through it GDP, the
    // inhibitor, a sulfate, and water.
    let classes = source.unique_molecules().len();
    assert_eq!(classes, 4);
    let molecules = source.molecule_count();
    let (merged, _) = append(
        &empty(),
        &[first.as_structure_view(), second.as_structure_view()],
    );
    let unique = merged.topology().unique_molecules();
    assert_eq!(unique.len(), classes);
    assert_eq!(merged.topology().molecule_count(), 2 * molecules);
    for index in 0..molecules {
        assert_eq!(unique.class_of(index), unique.class_of(molecules + index));
    }

    // Appending to a draft of the merged structure shares its classes.
    let (tripled, _) = append(&merged, &[kras().as_structure_view()]);
    let unique = tripled.topology().unique_molecules();
    assert_eq!(unique.len(), classes);
    assert_eq!(tripled.topology().molecule_count(), 3 * molecules);
    for index in 0..molecules {
        assert_eq!(
            unique.class_of(index),
            unique.class_of(2 * molecules + index)
        );
    }

    // Editing one copy of a shared molecule leaves the others.
    let gdp = source
        .residues()
        .find(|residue| residue.name() == "GDP")
        .unwrap();
    let gdp_atom = gdp.atoms()[0];
    let gdp_molecule = source.molecule_of(gdp_atom).unwrap().index();
    let mut editor = tripled.topology().edit();
    let charged = source.atom(gdp_atom).unwrap().clone().with_formal_charge(1);
    let target = AtomIndex::new((2 * source.atom_count() + gdp_atom.index()) as u32);
    editor.replace_atom(target, charged).unwrap();
    let (edited, _) = publish(&tripled, editor, &BTreeMap::new());
    assert_eq!(edited.topology().unique_molecules().len(), classes + 1);
    let molecule = |index: usize| edited.topology().molecule(index).unwrap().to_topology().0;
    let original = source.molecule(gdp_molecule).unwrap().to_topology().0;
    assert_eq!(molecule(gdp_molecule), original);
    assert_eq!(molecule(molecules + gdp_molecule), original);
    assert_ne!(molecule(2 * molecules + gdp_molecule), original);
}

/// Appended copies whose chains are renamed keep every residue label and
/// atom name of their source. The source keeps its own.
#[test]
fn renamed_copies_keep_their_labels_and_atom_names() {
    let source = kras();
    // Owned copies, taken before appending: a change to the shared rows in
    // place would show in the source as in the copies.
    let snapshot = |structure: &Structure| {
        let topology = structure.topology();
        let residues = topology
            .residues()
            .map(|residue| {
                let chain = residue.chain();
                (
                    format!(
                        "{:?}",
                        (
                            residue.name(),
                            residue.label_comp_id(),
                            residue.author_comp_id(),
                            residue.label_seq_id(),
                            residue.author_seq_id(),
                            residue.insertion_code(),
                            residue.atoms().len(),
                        )
                    ),
                    chain.label_id().to_owned(),
                    chain.author_id().map(str::to_owned),
                )
            })
            .collect::<Vec<_>>();
        let atoms = topology
            .atom_ids()
            .map(|atom| {
                (
                    topology.label_atom_name(atom).map(str::to_owned),
                    topology.author_atom_name(atom).map(str::to_owned),
                )
            })
            .collect::<Vec<_>>();
        (residues, atoms)
    };
    let (residues, atoms) = snapshot(&source);

    let copies = 3;
    let mut editor = TopologyEditor::new();
    let mut added = BTreeMap::new();
    for copy in 0..copies {
        let appended = editor.append(source.topology()).unwrap();
        for atom in source.topology().atom_ids() {
            added.insert(appended.atom(atom).unwrap(), source.position(atom).unwrap());
        }
        for chain in source.topology().chains().filter(|_| copy > 0) {
            editor
                .set_chain_identifiers(
                    appended.chain(chain.index()).unwrap(),
                    format!("{}{copy}", chain.label_id()),
                    chain.author_id().map(|author| format!("{author}{copy}")),
                )
                .unwrap();
        }
    }
    let (merged, _) = publish(&empty(), editor, &added);
    assert_eq!(snapshot(&source), (residues.clone(), atoms.clone()));
    let (merged_residues, merged_atoms) = snapshot(&merged);
    assert_eq!(merged_residues.len(), copies * residues.len());
    for (index, (labels, label, author)) in merged_residues.iter().enumerate() {
        let copy = index / residues.len();
        let (expected, source_label, source_author) = &residues[index % residues.len()];
        assert_eq!(labels, expected, "residue {index}");
        let (expected_label, expected_author) = match copy {
            0 => (source_label.clone(), source_author.clone()),
            _ => (
                format!("{source_label}{copy}"),
                source_author
                    .as_ref()
                    .map(|author| format!("{author}{copy}")),
            ),
        };
        assert_eq!(label, &expected_label, "residue {index}");
        assert_eq!(author, &expected_author, "residue {index}");
    }
    assert_eq!(merged_atoms.len(), copies * atoms.len());
    for (index, names) in merged_atoms.iter().enumerate() {
        assert_eq!(names, &atoms[index % atoms.len()], "atom {index}");
    }
}

fn geometry_value(
    structure: &Structure,
    atom: AtomIndex,
    name: &PropertyKey,
) -> Option<PropertyValue> {
    structure.properties().atoms().value(name, atom).unwrap()
}

#[test]
fn geometry_rows_follow_their_atoms_with_units_converted() {
    let mut destination = structure("CC");
    let mut source = structure("CO");
    let first = AtomIndex::new(0);
    let mut geometry = destination.geometry_mut();
    geometry.set_occupancy(first, Some(0.5)).unwrap();
    geometry
        .properties_mut()
        .atoms_mut()
        .set_value(
            key("distance"),
            first,
            Some(PropertyValue::real(10.0, PropertyUnit::Angstrom).unwrap()),
        )
        .unwrap();
    geometry
        .properties_mut()
        .owner_mut()
        .insert(key("model"), PropertyValue::String("receptor".into()))
        .unwrap();
    geometry.set_time(Some(Time::from_ps(4.0))).unwrap();
    geometry.set_step(Some(7));
    let mut geometry = source.geometry_mut();
    geometry
        .set_b_factor(AtomIndex::new(1), Some(Area::from_angstrom2(20.0)))
        .unwrap();
    geometry
        .properties_mut()
        .atoms_mut()
        .set_value(
            key("distance"),
            AtomIndex::new(1),
            Some(PropertyValue::real(2.0, PropertyUnit::Nanometer).unwrap()),
        )
        .unwrap();
    geometry
        .properties_mut()
        .owner_mut()
        .insert(key("ligand"), PropertyValue::Bool(true))
        .unwrap();
    geometry.set_time(Some(Time::from_ps(9.0))).unwrap();
    let (target, _) = append(&destination, &[source.as_structure_view()]);
    assert_eq!(
        target.occupancies(),
        Some(&[Some(0.5), None, None, None][..])
    );
    assert_eq!(
        target.b_factor(AtomIndex::new(3)).map(Area::as_angstrom2),
        Some(20.0)
    );
    assert_eq!(target.b_factor(AtomIndex::new(2)), None);
    for (atom, expected) in [(0, Some(1.0)), (1, None), (2, None), (3, Some(2.0))] {
        let value = geometry_value(&target, AtomIndex::new(atom), &key("distance")).map(|value| {
            let PropertyValue::Real { value, unit } = value else {
                panic!("real value")
            };
            value * unit.conversion_factor_to(PropertyUnit::Nanometer).unwrap()
        });
        match (value, expected) {
            (Some(value), Some(expected)) => assert!((value - expected).abs() < 1e-12),
            (value, expected) => assert_eq!(value, expected),
        }
    }
    // The destination's owner values, time, and step describe the result;
    // the source's describe only its part.
    let owner = target.properties().owner();
    assert_eq!(
        owner.get(&key("model")),
        Some(&PropertyValue::String("receptor".into()))
    );
    assert_eq!(owner.get(&key("ligand")), None);
    assert_eq!(target.time(), Some(Time::from_ps(4.0)));
    assert_eq!(target.step(), Some(7));
    // A column of another type rejects the append.
    source
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .remove(&key("distance"))
        .unwrap();
    source
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .set_value(
            key("distance"),
            AtomIndex::new(0),
            Some(PropertyValue::Bool(true)),
        )
        .unwrap();
    assert!(matches!(
        destination.appended(&[source.as_structure_view()]),
        Err(StructureError::Property(_))
    ));
}

fn cell(size: f64, axes: [bool; 3]) -> PeriodicCell {
    PeriodicCell::orthorhombic(Vector3::new(size, size, size), axes).unwrap()
}

#[test]
fn periodic_cells_must_agree_unless_a_part_has_none() {
    let source = structure("CO").with_cell(cell(4.0, [true; 3]));
    // An empty structure without a cell takes the source's.
    let (adopted, _) = append(&empty(), &[source.as_structure_view()]);
    assert_eq!(adopted.cell(), source.cell());
    // A structure with atoms and no cell does not.
    let destination = structure("C");
    let error = destination
        .appended(&[source.as_structure_view()])
        .unwrap_err();
    assert_eq!(error, StructureError::IncompatibleAppendCell { source: 0 });
    assert_eq!(
        error.to_string(),
        "Appended structure 0 has another periodic cell than the structure it joins. Give both the same cell before appending."
    );
    // The same cell, written in other units, agrees.
    let destination = destination.with_cell(
        PeriodicCell::orthorhombic(
            Vector3::new(40.0, 40.0, 40.0) * Length::from_angstrom(1.0).as_nm(),
            [true; 3],
        )
        .unwrap(),
    );
    let (joined, _) = append(&destination, &[source.as_structure_view()]);
    assert_eq!(joined.cell(), destination.cell());
    let moved = cell(4.0, [true; 3])
        .with_origin(Point3::new(0.5, 0.0, 0.0))
        .unwrap();
    for wrong in [
        cell(5.0, [true; 3]),
        cell(4.0 + 1e-10, [true; 3]),
        cell(4.0, [true, true, false]),
        moved,
    ] {
        let wrong = structure("CO").with_cell(wrong);
        assert_eq!(
            destination.appended(&[source.as_structure_view(), wrong.as_structure_view()]),
            Err(StructureError::IncompatibleAppendCell { source: 1 })
        );
    }
    // A source without a cell takes the destination's.
    let (joined, _) = append(&destination, &[structure("CO").as_structure_view()]);
    assert_eq!(joined.cell(), destination.cell());
}

#[test]
fn velocities_and_forces_append_only_when_every_part_has_them() {
    let dynamic = |smiles: &str, scale: f64| {
        let mut structure = structure(smiles);
        let count = structure.atom_count();
        let vectors = (0..count)
            .map(|i| Vector3::new(scale * (i as f64 + 1.0), 0.0, 0.0))
            .collect::<Vec<_>>();
        let mut geometry = structure.geometry_mut();
        geometry
            .set_velocities(Some(Velocities::new(vectors.clone()).unwrap()))
            .unwrap();
        geometry
            .set_forces(Some(Forces::new(vectors).unwrap()))
            .unwrap();
        structure
    };
    let destination = dynamic("CC", 1.0);
    let source = dynamic("O", 10.0);
    let (target, _) = append(
        &destination,
        &[source.as_structure_view(), empty().as_structure_view()],
    );
    let expected = [1.0, 2.0, 10.0].map(|x| Vector3::new(x, 0.0, 0.0));
    assert_eq!(target.velocities().unwrap().values(), expected);
    assert_eq!(target.forces().unwrap().values(), expected);
    let error = destination
        .appended(&[structure("O").as_structure_view()])
        .unwrap_err();
    assert_eq!(error, StructureError::MixedAppendDynamics);
    assert_eq!(
        error.to_string(),
        "Some appended structures have velocities or forces and others lack them. Remove them from every structure or give them to every one before appending."
    );
    let (still, _) = append(&structure("CC"), &[structure("O").as_structure_view()]);
    assert!(still.velocities().is_none() && still.forces().is_none());
}

#[test]
fn an_append_map_leads_into_the_draft() {
    // Only the appended atoms of the draft have an atom of the source.
    let mut editor = kekule::smiles::to_topology("O").unwrap().into_editor();
    let map = editor
        .append(&kekule::smiles::to_topology("N").unwrap())
        .unwrap();
    assert_eq!(map.atoms(), [Some(AtomIndex::new(1))]);
    assert_eq!(map.atom_count(), 2);
    assert_eq!(map.inverse_atoms(), [None, Some(AtomIndex::new(0))]);
    // Composed with the publication, the map leads into the result.
    let (destination, sources) = (structure("O"), structure("N"));
    let (_, maps) = destination
        .appended(&[sources.as_structure_view()])
        .unwrap();
    assert_eq!(maps[0].atom_count(), 2);
    assert_eq!(maps[0].inverse_atoms(), [None, Some(AtomIndex::new(0))]);
}
