//! Topology edits and structures carried through them: indices, maps,
//! hierarchy, properties, stereo, and geometry rows.

use crate::support::hierarchy_record;
use kekule_core::diagnostics::{Countable, EditErrorKind, LengthMismatch};
use kekule_core::math::Point3;
use kekule_core::molecule::{Atom, Bond, BondOrder, Element};
use kekule_core::properties::{PropertyColumn, PropertyKey, PropertyUnit, PropertyValue};
use kekule_core::stereo::{
    StereoElement, StereoElementId, StereoElementKind, StereoGroup, StereoGroupKind,
    TetrahedralOrientation,
};
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::ResidueLabels;
use kekule_core::topology::Rewrite;
use kekule_core::topology::{
    AtomIndex, BondIndex, EditMap, MoleculeClass, Topology, TopologyEditor,
};
use kekule_core::units::Length;
use std::num::NonZeroU16;

fn topology(text: &str) -> Topology {
    kekule_chem::smiles::read(text).unwrap()
}
fn atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).unwrap())
}
/// An atom whose hydrogen count is fixed at zero, so publication needs no
/// perception.
fn bare_atom(atomic_number: u8) -> Atom {
    Atom::new(Element::from_atomic_number(atomic_number).unwrap())
        .with_hydrogens(kekule_core::molecule::ImplicitHydrogens::Fixed(0))
}
fn key(name: &str) -> PropertyKey {
    PropertyKey::new(name).unwrap()
}
/// A point `x` Å along x, in nm.
fn angstrom(x: f64) -> Point3 {
    Point3::new(x, 0.0, 0.0).scaled(Length::from_angstrom(1.0).as_nm())
}
fn positions(xs: &[f64]) -> Positions {
    Positions::from_angstrom(
        xs.iter()
            .map(|&x| Point3::new(x, 0.0, 0.0))
            .collect::<Vec<_>>(),
    )
    .unwrap()
}
fn structure(text: &str) -> Structure {
    let topology = topology(text);
    let xs = (0..topology.atom_count())
        .map(|i| i as f64)
        .collect::<Vec<_>>();
    Structure::new(topology, positions(&xs)).unwrap()
}
fn atoms(topology: &Topology) -> Vec<AtomIndex> {
    topology.atom_indices().collect()
}
/// `source` carried through the finished `editor`, a draft of its topology,
/// with `added` positions for the added atoms.
fn edited(source: &Structure, editor: TopologyEditor, added: &[Point3]) -> (Structure, EditMap) {
    let (topology, map) = editor.finish().unwrap();
    (source.edited(topology, &map, added).unwrap(), map)
}

fn has_bond(topology: &Topology, a: usize, b: usize) -> bool {
    topology
        .bond_between(AtomIndex::new(a as u32), AtomIndex::new(b as u32))
        .is_some()
}

fn same_molecule(topology: &Topology, a: AtomIndex, b: AtomIndex) -> bool {
    topology.molecule_of(a).unwrap().index() == topology.molecule_of(b).unwrap().index()
}

#[test]
fn split_then_merge_keeps_indices_geometry_and_hierarchy() {
    let mut editor = topology("CCC").edit();
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor
        .add_residue(chain, ResidueLabels::new("UNL").with_label_seq_id(1))
        .unwrap();
    for atom in editor.atom_indices().collect::<Vec<_>>() {
        editor.set_atom_residue(atom, Some(residue)).unwrap();
    }
    let (built, _) = editor.finish().unwrap();
    let source = Structure::new(built, positions(&[1.0, 2.0, 3.0])).unwrap();
    let atoms = atoms(source.topology());
    let mut editor = source.topology().edit();
    let removed = source.topology().bond_indices().next().unwrap();
    editor.remove_bond(removed).unwrap();
    editor.validate().unwrap();
    let (split, map) = edited(&source, editor.clone(), &[]);
    assert_eq!(split.topology().molecule_count(), 2);
    assert_eq!(split.topology().chain_count(), 1);
    assert_eq!(split.topology().residue_count(), 1);
    assert_eq!(split.topology().residues().next().unwrap().atoms().len(), 3);
    assert_eq!(split.positions(), source.positions());
    for &before in &atoms {
        let after = map.atom(before).unwrap();
        assert_eq!(source.position(before), split.position(after));
        assert_eq!(
            split.topology().residue_of(after).unwrap().name(),
            source.topology().residue_of(before).unwrap().name()
        );
    }
    editor
        .add_bond(atoms[0], atoms[2], BondOrder::Single)
        .unwrap();
    let (merged, _) = edited(&source, editor, &[]);
    assert_eq!(merged.topology().molecule_count(), 1);
    assert!(!has_bond(merged.topology(), 0, 1));
    assert_eq!(merged.topology().bond_count(), 2);
    assert_eq!(merged.positions(), source.positions());
    assert_eq!(source.topology().bond_count(), 2);
}

#[test]
fn merging_fragments_of_two_split_molecules_keeps_their_annotations() {
    // Two H2 molecules with per-atom and per-bond annotations.
    let mut editor = topology("[H][H].[H][H]").edit();
    let atoms = editor.atom_indices().collect::<Vec<_>>();
    for (offset, &atom) in atoms.iter().enumerate() {
        editor
            .properties_mut()
            .atoms_mut()
            .set_value(
                key("tag"),
                atom,
                Some(PropertyValue::Int(1 + offset as i64)),
            )
            .unwrap();
    }
    let bonds = editor.bond_indices().collect::<Vec<_>>();
    for (&bond, first) in bonds.iter().zip([1, 3]) {
        editor
            .properties_mut()
            .bonds_mut()
            .set_value(key("bond_tag"), bond, Some(PropertyValue::Int(first)))
            .unwrap();
    }
    let (source, _) = editor.finish().unwrap();
    let mut editor = source.edit();
    // Split both molecules, then join one fragment of each (H-H + H-H -> H + H-H + H).
    for bond in source.bond_indices() {
        editor.remove_bond(bond).unwrap();
    }
    editor
        .add_bond(atoms[1], atoms[2], BondOrder::Single)
        .unwrap();
    let (edited, _) = editor.finish().unwrap();

    let properties = edited.properties();
    let mut molecules = edited
        .molecules()
        .map(|molecule| {
            let mut tags = molecule
                .atoms()
                .iter()
                .map(|&atom| properties.atoms().value(&key("tag"), atom).unwrap())
                .collect::<Vec<_>>();
            tags.sort_by_key(|tag| format!("{tag:?}"));
            let bond_tags = molecule
                .bonds()
                .iter()
                .map(|&bond| properties.bonds().value(&key("bond_tag"), bond).unwrap())
                .collect::<Vec<_>>();
            (tags, bond_tags)
        })
        .collect::<Vec<_>>();
    molecules.sort_by_key(|o| format!("{o:?}"));
    let int = |value| Some(PropertyValue::Int(value));
    assert_eq!(
        molecules,
        vec![
            (vec![int(1)], vec![]),
            (vec![int(2), int(3)], vec![None]),
            (vec![int(4)], vec![]),
        ]
    );
    assert_eq!(edited.bond_count(), 1);
}

#[test]
fn a_bond_between_molecules_merges_them_but_keeps_distinct_chains() {
    let mut editor = topology("C.C").edit();
    for (atom, label) in atoms(&topology("C.C")).into_iter().zip(["A", "B"]) {
        let chain = editor.add_chain(label, None).unwrap();
        let residue = editor.add_residue(chain, "UNL").unwrap();
        editor.set_atom_residue(atom, Some(residue)).unwrap();
    }
    let (built, _) = editor.finish().unwrap();
    let source = Structure::new(built, positions(&[2.0, 6.0])).unwrap();
    let atoms = atoms(source.topology());
    let mut editor = source.topology().edit();
    editor
        .add_bond(atoms[0], atoms[1], BondOrder::Single)
        .unwrap();
    let (result, map) = edited(&source, editor, &[]);
    assert_eq!(result.topology().molecule_count(), 1);
    assert_eq!(result.topology().bond_count(), 1);
    assert_eq!(result.topology().chain_count(), 2);
    assert_eq!(result.topology().residue_count(), 2);
    assert_eq!(result.positions(), source.positions());
    assert!(has_bond(result.topology(), 0, 1));
    for &before in &atoms {
        let after = map.atom(before).unwrap();
        assert_eq!(source.position(before), result.position(after));
        assert_eq!(
            result.topology().chain_of(after).unwrap().label_id(),
            source.topology().chain_of(before).unwrap().label_id()
        );
        assert!(same_molecule(result.topology(), after, atoms[0]));
    }
}

#[test]
fn editing_one_of_equal_molecules_leaves_the_others() {
    let mut editor = TopologyEditor::new();
    for _ in 0..3 {
        editor.append(&topology("O")).unwrap();
    }
    let (source, _) = editor.finish().unwrap();
    let source_atoms = atoms(&source);
    let mut editor = source.edit();
    editor.replace_atom(source_atoms[1], atom("N")).unwrap();
    let (result, _) = editor.finish().unwrap();
    let unique = result.unique_molecules();
    assert_eq!(unique.len(), 2);
    assert_eq!(unique.class_of(0), unique.class_of(2));
    for atom in [source_atoms[0], source_atoms[2]] {
        assert_eq!(result.atom(atom).unwrap().element().symbol(), "O");
    }
    let changed = source_atoms[1];
    assert_eq!(result.atom(changed).unwrap().element().symbol(), "N");
    assert_ne!(
        result.molecule_of(changed).unwrap().class(),
        MoleculeClass::Water
    );
    assert_eq!(source.unique_molecules().len(), 1);
    assert_eq!(
        source.atom(source_atoms[1]).unwrap().element().symbol(),
        "O"
    );
}

#[test]
fn no_op_and_geometry_only_edits_keep_the_source_layout() {
    let mut source = structure("CO");
    source
        .geometry_mut()
        .properties_mut()
        .owner_mut()
        .insert(key("label"), PropertyValue::Int(9))
        .unwrap();
    let topology = source.shared_topology();
    let (no_op, map) = edited(&source, topology.edit(), &[]);
    assert!(map.is_identity());
    assert_eq!(no_op, source);
    assert!(no_op.topology().shares_layout(&topology));
    let mut editor = topology.edit();
    let id = editor.atom_indices().next().unwrap();
    editor
        .replace_atom(id, editor.atom(id).unwrap().clone())
        .unwrap();
    let (mut result, _) = edited(&source, editor, &[]);
    result.set_position(id, Point3::new(3.0, 0.0, 0.0)).unwrap();
    assert!(result.topology().shares_layout(&topology));
    assert_eq!(
        result.properties().owner().get(&key("label")),
        source.properties().owner().get(&key("label"))
    );
    assert_eq!(result.position(id).unwrap().x, 3.0);
    assert_ne!(result.positions(), source.positions());
}

#[test]
fn deletion_prunes_hierarchy_and_carries_properties_and_coordinates() {
    let mut editor = topology("C.C").edit();
    for (atom, label) in atoms(&topology("C.C")).into_iter().zip(["A", "B"]) {
        let chain = editor.add_chain(label, None).unwrap();
        let residue = editor.add_residue(chain, "UNL").unwrap();
        editor.set_atom_residue(atom, Some(residue)).unwrap();
    }
    editor
        .properties_mut()
        .atoms_mut()
        .insert(key("static"), PropertyColumn::Int(vec![Some(1), Some(2)]))
        .unwrap();
    let (built, _) = editor.finish().unwrap();
    let mut source = Structure::new(built, positions(&[4.0, 9.0])).unwrap();
    let source_atoms = atoms(source.topology());
    source
        .geometry_mut()
        .set_occupancy(source_atoms[1], Some(0.7))
        .unwrap();
    source
        .geometry_mut()
        .properties_mut()
        .owner_mut()
        .insert(key("energy"), PropertyValue::Int(10))
        .unwrap();
    source
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .insert(key("live"), PropertyColumn::Int(vec![Some(7), Some(8)]))
        .unwrap();
    let mut editor = source.topology().edit();
    editor.remove_atom(source_atoms[0]).unwrap();
    assert!(editor.atom(source_atoms[0]).is_none());
    let oxygen = editor.add_atom(atom("O")).unwrap();
    let (result, map) = edited(&source, editor, &[angstrom(5.0)]);
    assert_eq!(map.atom(source_atoms[0]), None);
    let retained = map.atom(source_atoms[1]).unwrap();
    let new = map.atom(oxygen).unwrap();
    assert_eq!((retained, new), (AtomIndex::new(0), AtomIndex::new(1)));
    assert_eq!(result.topology().chain_count(), 1);
    assert_eq!(result.topology().residue_count(), 1);
    assert_eq!(
        result.topology().residues().next().unwrap().atoms(),
        [retained]
    );
    // The geometry's owner properties are kept through the edit.
    assert_eq!(
        result.properties().owner().get(&key("energy")),
        Some(&PropertyValue::Int(10))
    );
    assert_eq!(result.position(retained), source.position(source_atoms[1]));
    assert_eq!(result.occupancy(retained), Some(0.7));
    let topology_value = |atom| {
        result
            .topology()
            .properties()
            .atoms()
            .value(&key("static"), atom)
            .unwrap()
    };
    let geometry_value = |atom| {
        result
            .properties()
            .atoms()
            .value(&key("live"), atom)
            .unwrap()
    };
    assert_eq!(topology_value(retained), Some(PropertyValue::Int(2)));
    assert_eq!(geometry_value(retained), Some(PropertyValue::Int(8)));
    assert_eq!(result.occupancy(new), None);
    assert_eq!(geometry_value(new), None);
    assert_eq!(topology_value(new), None);
    assert_eq!(result.atom_count(), 2);
    assert_eq!(result.topology().atom(new).unwrap().element().symbol(), "O");
    assert_eq!(result.positions(), &positions(&[9.0, 5.0]));
}

#[test]
fn two_publications_of_one_draft_have_equal_content_and_their_own_layouts() {
    let source = structure("CCC");
    let bonds = source.topology().bond_indices().collect::<Vec<_>>();
    let mut editor = source.topology().edit();
    editor
        .properties_mut()
        .bonds_mut()
        .set_value(key("static"), bonds[1], Some(PropertyValue::Int(23)))
        .unwrap();
    editor.remove_bond(bonds[0]).unwrap();
    let (first, first_map) = editor.clone().finish().unwrap();
    let (second, second_map) = editor.finish().unwrap();
    assert_eq!(first, second);
    assert!(!first.shares_layout(&second));
    assert_eq!(first.properties(), second.properties());
    assert_eq!(first_map.atoms(), second_map.atoms());
    assert_eq!(first_map.bonds(), second_map.bonds());
    assert_eq!(first.molecule_count(), 2);
    assert_eq!(first.bond_count(), 1);
    let finished = source.edited(first, &first_map, &[]).unwrap();
    let recovered = source.edited(second, &second_map, &[]).unwrap();
    assert_eq!(finished.properties(), recovered.properties());
    assert_eq!(finished.positions(), recovered.positions());
    assert_eq!(finished.cell(), recovered.cell());
    assert_eq!(finished.positions(), source.positions());
    let bond = first_map.bond(bonds[1]).unwrap();
    assert_eq!(bond, BondIndex::new(0));
    assert_eq!(
        finished
            .topology()
            .properties()
            .bonds()
            .value(&key("static"), bond)
            .unwrap(),
        Some(PropertyValue::Int(23))
    );
}

#[test]
fn failures_leave_the_draft_unchanged_and_a_failed_publication_is_recoverable() {
    let source = structure("CC");
    let atoms = atoms(source.topology());
    let mut editor = source.topology().edit();
    let invalid = AtomIndex::new(9);
    let before = format!("{editor:?}");
    assert!(editor.remove_atoms([atoms[0], invalid]).is_err());
    assert!(editor
        .add_bond(atoms[0], atoms[1], BondOrder::Single)
        .is_err());
    assert_eq!(format!("{editor:?}"), before);

    // A non-finite added position fails the remap; a batch naming a missing
    // atom changes no position.
    let mut probe = editor.clone();
    probe.add_atom(atom("O")).unwrap();
    let (grown, map) = probe.finish().unwrap();
    let error = source
        .edited(grown, &map, &[Point3::new(f64::NAN, 0.0, 0.0)])
        .unwrap_err();
    assert!(matches!(
        error.kind(),
        EditErrorKind::NonFinite { index: Some(_) }
    ));
    let message = error.to_string();
    assert!(
        message.starts_with("The value in row ") && message.ends_with(" is not finite."),
        "{message}"
    );
    let mut moved = source.clone();
    assert!(moved
        .set_atom_positions([(atoms[0], angstrom(0.0)), (invalid, angstrom(0.0))])
        .is_err());
    assert_eq!(moved.positions(), source.positions());

    // An empty topology publishes.
    let mut emptied = editor.clone();
    emptied.remove_atoms(atoms.clone()).unwrap();
    let (empty, map) = emptied.finish().unwrap();
    assert_eq!(empty.atom_count(), 0);
    assert!(map.atoms().iter().all(Option::is_none));
    assert_eq!(source.edited(empty, &map, &[]).unwrap().atom_count(), 0);

    // A draft that does not publish comes back unchanged with the error.
    let chlorine = editor.add_atom(atom("Cl")).unwrap();
    for order in [
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Double,
        BondOrder::Double,
    ] {
        let oxygen = editor.add_atom(atom("O")).unwrap();
        editor.add_bond(chlorine, oxygen, order).unwrap();
    }
    let before = format!("{editor:?}");
    let failure = editor.finish().unwrap_err();
    assert!(matches!(
        failure.error().kind(),
        EditErrorKind::UnnormalizedOxohalogen { .. }
    ));
    assert_eq!(failure.to_string(), failure.error().to_string());
    assert_eq!(format!("{:?}", failure.draft()), before);
    let mut editor = failure.into_draft();
    assert_eq!(editor.normalize_oxohalogens(), [chlorine]);
    assert_eq!(editor.finish().unwrap().0.atom_count(), 7);
}

#[test]
fn append_keeps_source_indices_and_order() {
    let mut ethane = topology("CCC").edit();
    ethane.remove_atom(AtomIndex::new(0)).unwrap();
    let (ethane, _) = ethane.finish().unwrap();
    let source = Structure::new(ethane, positions(&[3.0, 7.0])).unwrap();
    let mut editor = source.topology().edit();
    let appended = editor.append(&topology("O")).unwrap();
    let oxygen = appended.atom(AtomIndex::new(0)).unwrap();
    let (result, map) = edited(&source, editor, &[angstrom(8.0)]);
    for id in source.topology().atom_indices() {
        assert_eq!(map.atom(id), Some(id));
        assert_eq!(result.position(id), source.position(id));
    }
    for id in source.topology().bond_indices() {
        assert_eq!(map.bond(id), Some(id));
    }
    assert_eq!(result.atom_count(), 3);
    assert_eq!(map.atom(oxygen), Some(AtomIndex::new(2)));
    assert_eq!(
        result
            .topology()
            .atom(AtomIndex::new(2))
            .unwrap()
            .element()
            .symbol(),
        "O"
    );
    assert_eq!(result.positions(), &positions(&[3.0, 7.0, 8.0]));
}

#[test]
fn append_property_conflicts_roll_back_and_stereo_survives_unrelated_append() {
    let first = AtomIndex::new(0);
    let mut left = topology("C");
    left.properties_mut()
        .atoms_mut()
        .set_value(key("tag"), first, Some(PropertyValue::Int(3)))
        .unwrap();
    let mut right = topology("C");
    right
        .properties_mut()
        .atoms_mut()
        .set_value(key("tag"), first, Some(PropertyValue::String("x".into())))
        .unwrap();
    let mut editor = topology("O").edit();
    editor.append(&left).unwrap();
    let before = format!("{editor:?}");
    assert!(matches!(
        editor.append(&right).unwrap_err().kind(),
        EditErrorKind::AppendProperty { .. }
    ));
    assert_eq!(format!("{editor:?}"), before);
    let stereo = topology("F[C@](Cl)(Br)I");
    let mut editor = stereo.edit();
    editor.append(&topology("O")).unwrap();
    let (topology, _) = editor.finish().unwrap();
    assert_eq!(topology.stereo_elements().count(), 1);
    assert_eq!(topology.molecule(0).unwrap().to_topology().0, stereo);
}

#[test]
fn draft_columns_round_trip() {
    let source = topology("CCC");
    let mut editor = source.edit();
    let deleted = editor.atom_indices().next().unwrap();
    editor.remove_atom(deleted).unwrap();
    // Draft rows are atom slots; the deleted atom keeps an allocated, missing row.
    assert_eq!(
        editor
            .properties_mut()
            .atoms_mut()
            .insert(
                key("tag"),
                PropertyColumn::Int(vec![Some(0), Some(1), Some(2)])
            )
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::RemovedRow {
            index: deleted.index()
        })
    );
    editor
        .properties_mut()
        .atoms_mut()
        .insert(
            key("tag"),
            PropertyColumn::Int(vec![None, Some(1), Some(2)]),
        )
        .unwrap();
    let column = editor
        .properties()
        .atoms()
        .get(&key("tag"))
        .unwrap()
        .clone();
    assert_eq!(column.len(), 3);
    assert_eq!(
        editor
            .properties_mut()
            .atoms_mut()
            .insert(key("tag"), column.clone())
            .unwrap(),
        Some(column.clone())
    );
    assert_eq!(
        editor.properties_mut().atoms_mut().remove(&key("tag")),
        Some(column)
    );
    // An empty draft publishes an empty topology.
    assert_eq!(TopologyEditor::new().finish().unwrap().0.atom_count(), 0);
}

#[test]
fn rewiring_keeps_bond_identity_and_properties() {
    let source = structure("CC.O");
    let bond = source.topology().bond_indices().next().unwrap();
    let mut editor = source.topology().edit();
    let atoms = editor.atom_indices().collect::<Vec<_>>();
    editor
        .properties_mut()
        .bonds_mut()
        .set_value(key("static"), bond, Some(PropertyValue::Int(20)))
        .unwrap();
    let before = editor.bond(bond).unwrap().clone();
    assert!(editor.set_bond_endpoints(bond, atoms[2], atoms[2]).is_err());
    assert_eq!(editor.bond(bond).unwrap(), &before);
    editor.set_bond_endpoints(bond, atoms[0], atoms[2]).unwrap();
    let (result, map) = edited(&source, editor, &[]);
    let target = map.bond(bond).unwrap();
    let topology = result.topology();
    assert_eq!(topology.molecule_count(), 2);
    let actual = topology.bond(target).unwrap();
    // Survivors keep source order: C0, the now-isolated C1, then O.
    let [a, isolated, b] = [0, 1, 2].map(AtomIndex::new);
    assert!(same_molecule(topology, a, b));
    assert!(!same_molecule(topology, a, isolated));
    assert_eq!(actual.endpoints(), (a, b));
    assert_eq!(
        topology
            .properties()
            .bonds()
            .value(&key("static"), target)
            .unwrap(),
        Some(PropertyValue::Int(20))
    );
    assert_eq!(topology.bond_count(), 1);
    assert_eq!(actual.order(), BondOrder::Single);
    // Rewiring CC.O to C-O + C repartitions molecules without reordering atoms.
    assert_eq!(result.positions(), &positions(&[0.0, 1.0, 2.0]));
    assert_eq!(
        topology
            .atoms()
            .map(|(_, a)| a.element().symbol())
            .collect::<Vec<_>>(),
        ["C", "C", "O"]
    );
}

#[test]
fn bond_replacement_rolls_back_failures_and_keeps_the_index() {
    let source = structure("CC.O");
    let mut editor = source.topology().edit();
    let atoms = editor.atom_indices().collect::<Vec<_>>();
    let bond = editor.bond_indices().next().unwrap();
    editor
        .properties_mut()
        .bonds_mut()
        .set_value(key("tag"), bond, Some(PropertyValue::Int(7)))
        .unwrap();
    let previous = editor.bond(bond).unwrap().clone();
    let snapshot = format!("{editor:?}");
    assert_eq!(
        editor
            .replace_bond(bond, Bond::new(atoms[2], atoms[2], BondOrder::Double))
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::SelfBond(atoms[2]))
    );
    assert_eq!(format!("{editor:?}"), snapshot);

    let replacement = Bond::new(atoms[0], atoms[2], BondOrder::Double);
    assert_eq!(
        editor.replace_bond(bond, replacement.clone()).unwrap(),
        previous
    );
    assert_eq!(editor.bond(bond).unwrap(), &replacement);
    assert_eq!(
        editor
            .properties()
            .bonds()
            .value(&key("tag"), bond)
            .unwrap(),
        Some(PropertyValue::Int(7))
    );
    let (result, _) = editor.finish().unwrap();
    assert_eq!(result.molecule_count(), 2);
    assert_eq!(result.bond_count(), 1);
    assert_eq!(result.bonds().next().unwrap().1.order(), BondOrder::Double);
}

#[test]
fn geometry_property_batch_recreation_preserves_signed_zero() {
    let mut structure = structure("C");
    let atom = structure.topology().atom_indices().next().unwrap();
    structure
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .set_value(
            key("length"),
            atom,
            Some(PropertyValue::Real {
                value: 0.0,
                unit: PropertyUnit::Nanometer,
            }),
        )
        .unwrap();
    structure
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .set_values(
            key("length"),
            [
                (atom, None),
                (
                    atom,
                    Some(PropertyValue::Real {
                        value: -0.0,
                        unit: PropertyUnit::Nanometer,
                    }),
                ),
            ],
        )
        .unwrap();
    let Some(PropertyValue::Real { value, .. }) = structure
        .properties()
        .atoms()
        .value(&key("length"), atom)
        .unwrap()
    else {
        panic!("expected recreated real column");
    };
    assert!(value.is_sign_negative());
}

#[test]
fn property_batches_are_transactional_and_follow_ordered_update_semantics() {
    // `$read` and `$write` are evaluated afresh at each use.
    macro_rules! check_atom_batches {
        ($read:expr, $write:expr, $atoms:expr) => {{
            let atoms: Vec<AtomIndex> = $atoms;
            $write
                .atoms_mut()
                .set_value(key("untouched"), atoms[0], Some(PropertyValue::Int(1)))
                .unwrap();
            let untouched_atoms = $read.atoms().get(&key("untouched")).cloned();
            $write
                .atoms_mut()
                .set_value(key("edited"), atoms[0], Some(PropertyValue::Int(3)))
                .unwrap();
            $write
                .atoms_mut()
                .set_values(
                    key("edited"),
                    [
                        (atoms[0], Some(PropertyValue::Int(3))),
                        (atoms[0], None),
                        (
                            atoms[1],
                            Some(PropertyValue::Real {
                                value: 10.0,
                                unit: PropertyUnit::Angstrom,
                            }),
                        ),
                        (
                            atoms[1],
                            Some(PropertyValue::Real {
                                value: 2.0,
                                unit: PropertyUnit::Nanometer,
                            }),
                        ),
                    ],
                )
                .unwrap();
            assert_eq!(
                $read.atoms().value(&key("edited"), atoms[1]).unwrap(),
                Some(PropertyValue::Real {
                    value: 20.0,
                    unit: PropertyUnit::Angstrom
                })
            );
            let snapshot = $read.atoms().get(&key("edited")).cloned();
            assert!($write
                .atoms_mut()
                .set_values(
                    key("edited"),
                    [
                        (
                            atoms[0],
                            Some(PropertyValue::Real {
                                value: 1.0,
                                unit: PropertyUnit::Angstrom
                            })
                        ),
                        (atoms[1], Some(PropertyValue::String("bad type".into()))),
                    ]
                )
                .is_err());
            assert_eq!($read.atoms().get(&key("edited")).cloned(), snapshot);
            assert_eq!(
                $read.atoms().get(&key("untouched")).cloned(),
                untouched_atoms
            );
        }};
    }
    macro_rules! check_bond_batches {
        ($read:expr, $write:expr, $bonds:expr) => {{
            let bonds: Vec<BondIndex> = $bonds;
            $write
                .bonds_mut()
                .set_value(key("untouched"), bonds[0], Some(PropertyValue::Int(2)))
                .unwrap();
            let untouched_bonds = $read.bonds().get(&key("untouched")).cloned();
            $write
                .bonds_mut()
                .set_value(key("edited"), bonds[0], Some(PropertyValue::Int(3)))
                .unwrap();
            $write
                .bonds_mut()
                .set_values(
                    key("edited"),
                    [
                        (bonds[0], Some(PropertyValue::Int(3))),
                        (bonds[0], None),
                        (bonds[1], Some(PropertyValue::String("new type".into()))),
                    ],
                )
                .unwrap();
            assert_eq!(
                $read.bonds().value(&key("edited"), bonds[1]).unwrap(),
                Some(PropertyValue::String("new type".into()))
            );
            let snapshot = $read.bonds().get(&key("edited")).cloned();
            assert!($write
                .bonds_mut()
                .set_values(
                    key("edited"),
                    [
                        (bonds[0], Some(PropertyValue::String("staged".into()))),
                        (bonds[1], Some(PropertyValue::Int(4))),
                    ]
                )
                .is_err());
            assert_eq!($read.bonds().get(&key("edited")).cloned(), snapshot);
            $write
                .bonds_mut()
                .set_values(key("edited"), [(bonds[1], None)])
                .unwrap();
            assert!($read.bonds().get(&key("edited")).is_none());
            assert_eq!(
                $read.bonds().get(&key("untouched")).cloned(),
                untouched_bonds
            );
        }};
    }

    let mut source = structure("CCC");
    let mut editor = source.topology().edit();
    editor
        .properties_mut()
        .owner_mut()
        .insert(key("owner"), PropertyValue::String("retained".into()))
        .unwrap();
    let (atoms, bonds) = (
        editor.atom_indices().collect(),
        editor.bond_indices().collect(),
    );
    check_atom_batches!(editor.properties(), editor.properties_mut(), atoms);
    check_bond_batches!(editor.properties(), editor.properties_mut(), bonds);
    assert_eq!(
        editor.properties().owner().get(&key("owner")),
        Some(&PropertyValue::String("retained".into()))
    );
    editor.finish().unwrap();

    source
        .geometry_mut()
        .properties_mut()
        .owner_mut()
        .insert(key("owner"), PropertyValue::String("retained".into()))
        .unwrap();
    check_atom_batches!(
        source.properties(),
        source.geometry_mut().properties_mut(),
        source.topology().atom_indices().collect()
    );
    assert_eq!(
        source.properties().owner().get(&key("owner")),
        Some(&PropertyValue::String("retained".into()))
    );
    // Generic geometry keys are unreserved: "occupancy" is independent of
    // the typed occupancy state.
    let atom = source.topology().atom_indices().next().unwrap();
    source
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .set_values(key("occupancy"), [(atom, Some(PropertyValue::Int(1)))])
        .unwrap();
    assert_eq!(source.occupancy(atom), None);
}

#[test]
fn an_added_atom_takes_a_new_index_and_missing_geometry_rows() {
    let mut source = Structure::new(topology("C"), positions(&[3.0])).unwrap();
    let id = source.topology().atom_indices().next().unwrap();
    source.geometry_mut().set_occupancy(id, Some(0.5)).unwrap();
    source
        .set_atom_positions([(id, Point3::new(0.4, 0.0, 0.0))])
        .unwrap();
    assert_eq!(
        source
            .position(id)
            .unwrap()
            .scaled(Length::from_nm(1.0).as_angstrom())
            .x,
        4.0
    );
    assert_eq!(source.occupancy(id), Some(0.5));
    source
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .set_values(key("tag"), [(id, Some(PropertyValue::Int(7)))])
        .unwrap();
    assert_eq!(
        source.properties().atoms().value(&key("tag"), id).unwrap(),
        Some(PropertyValue::Int(7))
    );
    let mut editor = source.topology().edit();
    editor.remove_atom(id).unwrap();
    let replacement = editor.add_atom(atom("N")).unwrap();
    assert_ne!(id, replacement);
    assert!(editor.atom(id).is_none());
    let (result, map) = edited(&source, editor, &[Point3::origin()]);
    assert_eq!(map.atom(id), None);
    let new = map.atom(replacement).unwrap();
    assert_eq!(new, AtomIndex::new(0));
    assert_eq!(result.atom_count(), 1);
    assert_eq!(result.topology().molecule_count(), 1);
    assert_eq!(result.topology().atom(new).unwrap().element().symbol(), "N");
    assert_eq!(result.positions(), &positions(&[0.0]));
    assert_eq!(result.occupancy(new), None);
    assert_eq!(
        result.properties().atoms().value(&key("tag"), new).unwrap(),
        None
    );
}

#[test]
fn extending_a_structure_keeps_its_state_and_gives_new_atoms_missing_rows() {
    let mut draft = topology("NCC").edit();
    draft.remove_atom(AtomIndex::new(0)).unwrap();
    let (carbon, _) = draft.finish().unwrap();
    let mut editor = TopologyEditor::new();
    let first = editor.append(&carbon).unwrap();
    editor.append(&carbon).unwrap();
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor.add_residue(chain, "UNL").unwrap();
    let a = first.atom(AtomIndex::new(0)).unwrap();
    editor.set_atom_residue(a, Some(residue)).unwrap();
    editor
        .properties_mut()
        .atoms_mut()
        .set_value(key("static"), a, Some(PropertyValue::Int(8)))
        .unwrap();
    editor
        .properties_mut()
        .owner_mut()
        .insert(key("old_owner"), PropertyValue::Int(2))
        .unwrap();
    let (built, map) = editor.finish().unwrap();
    let a = map.atom(a).unwrap();
    assert_eq!(a.index(), 0);
    let mut source = Structure::new(built, positions(&[2.0, 3.0, 5.0, 6.0])).unwrap();
    source
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .set_value(key("dynamic"), a, Some(PropertyValue::Int(4)))
        .unwrap();
    source
        .geometry_mut()
        .properties_mut()
        .owner_mut()
        .insert(key("old_owner"), PropertyValue::Int(1))
        .unwrap();
    assert_eq!(source.topology().unique_molecules().len(), 1);
    let (unchanged, _) = edited(&source, source.topology().edit(), &[]);
    assert_eq!(unchanged.properties(), source.properties());
    assert_eq!(
        unchanged.topology().properties(),
        source.topology().properties()
    );

    let mut extended = source.topology().edit();
    extended.append(&carbon).unwrap();
    let (result, map) = edited(&source, extended, positions(&[8.0, 9.0]).values());
    assert_eq!(map.added_atom_count(), 2);
    assert_eq!(result.topology().unique_molecules().len(), 1);
    for atom in source.topology().atom_indices() {
        assert_eq!(map.atom(atom), Some(atom));
    }
    for bond in source.topology().bond_indices() {
        assert_eq!(map.bond(bond), Some(bond));
    }
    assert_eq!(
        result.positions().values()[..4],
        source.positions().values()[..]
    );
    // The hierarchy stays; the added atoms have no residue.
    let (after, before) = (
        hierarchy_record(result.topology()),
        hierarchy_record(source.topology()),
    );
    assert_eq!(after.chains, before.chains);
    assert_eq!(after.residues, before.residues);
    assert_eq!(after.atoms[..4], before.atoms[..]);
    assert!(after.atoms[4..].iter().all(|atom| atom.residue.is_none()));
    let dynamic = |atom| {
        result
            .properties()
            .atoms()
            .value(&key("dynamic"), atom)
            .unwrap()
    };
    assert_eq!(dynamic(a), Some(PropertyValue::Int(4)));
    assert_eq!(
        result
            .topology()
            .properties()
            .atoms()
            .value(&key("static"), a)
            .unwrap(),
        Some(PropertyValue::Int(8))
    );
    assert_eq!(dynamic(AtomIndex::new(4)), None);
    // Owner properties of the topology and of the geometry follow the edit.
    assert_eq!(
        result.properties().owner().get(&key("old_owner")),
        Some(&PropertyValue::Int(1))
    );
    assert_eq!(
        result
            .topology()
            .properties()
            .owner()
            .get(&key("old_owner")),
        Some(&PropertyValue::Int(2))
    );
}

#[test]
fn sparse_batches_are_atomic_and_deleted_rows_do_not_poison_new_values() {
    let mut source = structure("CCC");
    let ids = atoms(source.topology());
    let before = source.positions().clone();
    assert!(source
        .set_atom_positions([
            (ids[0], angstrom(4.0)),
            (ids[1], Point3::new(f64::NAN, 0.0, 0.0)),
        ])
        .is_err());
    assert_eq!(source.positions(), &before);
    let error = source
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .set_values(
            key("tag"),
            [
                (ids[0], Some(PropertyValue::Int(1))),
                (ids[1], Some(PropertyValue::String("bad".into()))),
            ],
        )
        .unwrap_err();
    assert_eq!(
        error.kind(),
        &EditErrorKind::PropertyTypeMismatch { key: key("tag") }
    );
    assert!(source.properties().atoms().get(&key("tag")).is_none());
    let mut editor = source.topology().edit();
    editor
        .properties_mut()
        .atoms_mut()
        .set_value(key("tag"), ids[0], Some(PropertyValue::Int(5)))
        .unwrap();
    editor.remove_atom(ids[0]).unwrap();
    editor
        .properties_mut()
        .atoms_mut()
        .set_value(
            key("tag"),
            ids[1],
            Some(PropertyValue::String("valid".into())),
        )
        .unwrap();
    let (mut result, _) = edited(&source, editor, &[]);
    let snapshot = result.positions().clone();
    assert!(result
        .set_atom_positions([
            (AtomIndex::new(1), angstrom(0.0)),
            (AtomIndex::new(2), angstrom(0.0)),
        ])
        .is_err());
    assert_eq!(result.positions(), &snapshot);
    assert_eq!(
        result
            .topology()
            .properties()
            .atoms()
            .value(&key("tag"), AtomIndex::new(0))
            .unwrap(),
        Some(PropertyValue::String("valid".into()))
    );
}

#[test]
fn unchanged_setters_keep_the_layout() {
    let carbon = topology("CC");
    let a = carbon.atom_indices().next().unwrap();
    let b = carbon.bond_indices().next().unwrap();
    let mut editor = carbon.edit();
    editor
        .replace_atom(a, editor.atom(a).unwrap().clone())
        .unwrap();
    editor.set_bond_order(b, BondOrder::Single).unwrap();
    editor
        .properties_mut()
        .atoms_mut()
        .set_value(key("absent"), a, None)
        .unwrap();
    editor
        .properties_mut()
        .bonds_mut()
        .set_value(key("absent"), b, None)
        .unwrap();
    let (unchanged, _) = editor.finish().unwrap();
    assert!(unchanged.shares_layout(&carbon));
}

#[test]
fn split_publication_keeps_surviving_stereo_and_prunes_changed_centers() {
    let source = topology("F[C@](Cl)(Br)CC");
    let mut editor = source.edit();
    let terminal = editor
        .atoms()
        .find(|(id, a)| a.element().symbol() == "C" && editor.neighbors(*id).unwrap().count() == 1)
        .unwrap()
        .0;
    let cut = editor.incident_bonds(terminal).unwrap().next().unwrap().0;
    editor.remove_bond(cut).unwrap();
    let (result, _) = editor.clone().finish().unwrap();
    assert_eq!(result.molecule_count(), 2);
    assert_eq!(result.stereo_elements().count(), 1);
    // Two carriers deleted leave the center two hydrogens.
    let halogens = editor
        .atoms()
        .filter(|(_, a)| ["F", "Cl"].contains(&a.element().symbol()))
        .map(|(id, _)| id)
        .collect::<Vec<_>>();
    editor.remove_atoms(halogens).unwrap();
    let (result, _) = editor.finish().unwrap();
    assert_eq!(result.stereo_elements().count(), 0);
}

#[test]
fn branches_and_cleared_drafts_never_reuse_indices() {
    let source = topology("C");
    let a = source.atom_indices().next().unwrap();
    let mut first = source.edit();
    // Drafts of one topology name its atoms alike.
    assert_eq!(source.edit().atom(a), first.atom(a));
    let mut branch = first.clone();
    let c = first.add_atom(atom("O")).unwrap();
    let d = branch.add_atom(atom("N")).unwrap();
    // A branch numbers its additions as the draft it came from does, and
    // holds its own atoms.
    assert_eq!(c, d);
    assert_eq!(first.atom(c).unwrap().element().symbol(), "O");
    assert_eq!(branch.atom(d).unwrap().element().symbol(), "N");
    first.clear();
    let e = first.add_atom(atom("C")).unwrap();
    assert_ne!(a, e);
    assert_ne!(c, e);
    assert!(first.atom(a).is_none());
    assert!(first.atom(c).is_none());
    let (cleared, map) = first.finish().unwrap();
    assert_eq!(cleared.atom_count(), 1);
    assert_eq!(map.atom(a), None);
    assert_eq!(map.atom(e), Some(AtomIndex::new(0)));
}

#[test]
fn the_edit_map_tracks_deletion_added_atoms_and_bonds() {
    let source = Structure::new(Topology::default(), Positions::zeros(0)).unwrap();
    let mut editor = source.topology().edit();
    let a = editor.add_atom(bare_atom(6)).unwrap();
    let b = editor.add_atom(bare_atom(8)).unwrap();
    let c = editor.add_atom(bare_atom(7)).unwrap();
    let removed = editor.add_atom(bare_atom(1)).unwrap();
    editor.remove_atom(removed).unwrap();
    let bond = editor.add_bond(a, c, BondOrder::Single).unwrap();
    let bohr = |x: f64| Point3::new(x, 0.0, 0.0).scaled(Length::from_bohr(1.0).as_nm());
    let (structure, map) = edited(&source, editor, &[bohr(1.0), bohr(2.0), bohr(3.0)]);
    assert!(map.atom(removed).is_none());
    assert_eq!(map.added_atom_count(), 3);
    for (index, (handle, x)) in [(a, 1.), (b, 2.), (c, 3.)].into_iter().enumerate() {
        let id = map.atom(handle).unwrap();
        assert_eq!(id, AtomIndex::new(index as u32));
        assert!(
            (structure
                .position(id)
                .unwrap()
                .scaled(Length::from_nm(1.0).as_bohr())
                .x
                - x)
                .abs()
                < 1e-12
        );
    }
    let id = map.bond(bond).unwrap();
    assert_eq!(id, BondIndex::new(0));
    let mut next = structure.topology().edit();
    next.remove_bond(id).unwrap();
    let (split, second) = edited(&structure, next, &[]);
    assert!(second.bond(id).is_none());
    assert_eq!(split.topology().molecule_count(), 3);
}

#[test]
fn a_no_op_publication_keeps_the_layout_and_maps_only_source_atoms() {
    let mut editor = TopologyEditor::new();
    editor.add_atom(bare_atom(2)).unwrap();
    let (helium, _) = editor.finish().unwrap();
    let atom = helium.atom_indices().next().unwrap();
    let (topology, map) = helium.edit().finish().unwrap();
    assert!(topology.shares_layout(&helium));
    assert_eq!(map.atom(atom), Some(atom));
    let mut other = helium.edit();
    let added = other.add_atom(bare_atom(2)).unwrap();
    assert!(map.atom(added).is_none());
}

/// Three stereocenters, the first two in an AND group.
fn grouped_stereo_molecule() -> Topology {
    let mut editor = topology("C[C@H](F)[C@H](Cl)[C@H](Br)C").edit();
    let ids = editor.stereo_element_ids().collect::<Vec<_>>();
    assert_eq!(ids.len(), 3);
    editor
        .add_stereo_group(StereoGroup::new(StereoGroupKind::And, ids[..2].to_vec()))
        .unwrap();
    editor.finish().unwrap().0
}

/// Two copies of `molecule`, in one topology.
fn twice(molecule: &Topology) -> Topology {
    let mut editor = TopologyEditor::new();
    editor.append(molecule).unwrap();
    editor.append(molecule).unwrap();
    editor.finish().unwrap().0
}

fn inverted(element: &StereoElement) -> StereoElement {
    let mut element = element.clone();
    let StereoElementKind::Tetrahedral(stereo) = &mut element.kind else {
        panic!("a tetrahedral element");
    };
    stereo.orientation = stereo.orientation.map(|orientation| match orientation {
        TetrahedralOrientation::Clockwise => TetrahedralOrientation::CounterClockwise,
        TetrahedralOrientation::CounterClockwise => TetrahedralOrientation::Clockwise,
    });
    element
}

/// The stereo elements on the atoms of molecule `molecule`.
fn stereo_of(topology: &Topology, molecule: usize) -> Vec<(StereoElementId, StereoElement)> {
    let molecule = topology.molecule(molecule).unwrap();
    topology
        .stereo_elements()
        .filter(|(_, element)| {
            molecule
                .atoms()
                .iter()
                .any(|&atom| element.references_atom(atom))
        })
        .map(|(id, element)| (id, element.clone()))
        .collect()
}

/// The stereo groups, each with its member elements.
fn groups_of(topology: &Topology) -> Vec<(StereoGroupKind, Vec<StereoElement>)> {
    topology
        .stereo_groups()
        .map(|(_, group)| {
            let members = group
                .members
                .iter()
                .map(|&id| topology.stereo_element(id).unwrap().clone())
                .collect();
            (group.kind, members)
        })
        .collect()
}

#[test]
fn removing_one_molecule_stereo_leaves_the_others() {
    let molecule = topology("F[C@](Cl)(Br)I");
    assert_eq!(molecule.stereo_elements().count(), 1);
    let original = Structure::new(twice(&molecule), Positions::zeros(10)).unwrap();
    let mut editor = original.topology().edit();
    for (id, _) in stereo_of(original.topology(), 0) {
        editor.remove_stereo_element(id).unwrap();
    }
    let (result, _) = edited(&original, editor, &[]);
    let counts = (0..2)
        .map(|molecule| stereo_of(result.topology(), molecule).len())
        .collect::<Vec<_>>();
    assert_eq!(counts, vec![0, 1]);
    assert_eq!(result.positions(), original.positions());
    assert!((0..2).all(|molecule| stereo_of(original.topology(), molecule).len() == 1));
}

#[test]
fn stereo_element_replacement_keeps_groups_other_elements_and_identity() {
    let source = twice(&grouped_stereo_molecule());
    let before = stereo_of(&source, 0);
    let grouped = before.iter().find(|(_, e)| e.group().is_some()).unwrap();
    let ungrouped = before.iter().find(|(_, e)| e.group().is_none()).unwrap();

    let mut editor = source.edit();
    editor
        .replace_stereo_element(grouped.0, inverted(&grouped.1))
        .unwrap();
    editor
        .replace_stereo_element(ungrouped.0, inverted(&ungrouped.1))
        .unwrap();
    // Restating the stereo an element already has changes nothing.
    for (id, element) in stereo_of(&source, 1) {
        editor.replace_stereo_element(id, element).unwrap();
    }
    let (result, map) = editor.finish().unwrap();

    let expected = before
        .iter()
        .map(|(id, e)| {
            let replaced = *id == grouped.0 || *id == ungrouped.0;
            (*id, if replaced { inverted(e) } else { e.clone() })
        })
        .collect::<Vec<_>>();
    assert_eq!(stereo_of(&result, 0), expected);
    assert_eq!(groups_of(&result).len(), groups_of(&source).len());
    for ((kind, members), (source_kind, source_members)) in
        groups_of(&result).into_iter().zip(groups_of(&source))
    {
        assert_eq!(kind, source_kind);
        assert_eq!(members.len(), source_members.len());
    }
    assert_eq!(stereo_of(&result, 1), stereo_of(&source, 1));
    // Atoms and bonds keep their indices; the layout is new.
    assert!(map.is_identity());
    assert!(result.atoms().eq(source.atoms()));
    assert!(result.bonds().eq(source.bonds()));
    assert!(!result.shares_layout(&source));
}

#[test]
fn stereo_element_replacement_is_atomic_and_keeps_positions() {
    let molecule = grouped_stereo_molecule();
    let xs = (0..molecule.atom_count())
        .map(|i| i as f64)
        .collect::<Vec<_>>();
    let original = Structure::new(molecule, positions(&xs)).unwrap();
    let before = stereo_of(original.topology(), 0);
    let grouped = before.iter().find(|(_, e)| e.group().is_some()).unwrap();

    // A replacement that drops its element from the group is refused.
    let mut editor = original.topology().edit();
    let snapshot = format!("{editor:?}");
    assert!(matches!(
        editor
            .replace_stereo_element(grouped.0, StereoElement::new(grouped.1.kind.clone()))
            .unwrap_err()
            .kind(),
        EditErrorKind::InvalidStereo(_)
    ));
    assert_eq!(format!("{editor:?}"), snapshot);
    let (unchanged, _) = editor.clone().finish().unwrap();
    assert_eq!(stereo_of(&unchanged, 0), before);

    editor
        .replace_stereo_element(grouped.0, inverted(&grouped.1))
        .unwrap();
    let (result, _) = edited(&original, editor, &[]);
    assert_eq!(result.positions(), original.positions());
    assert_ne!(stereo_of(result.topology(), 0), before);
}

#[test]
fn editor_property_guards_reject_deleted_rows_with_the_typed_error() {
    let source = structure("CO");
    let value = Some(PropertyValue::Int(1));
    let mut editor = source.topology().edit();
    let chain = editor.add_chain("A", None).unwrap();
    let [carbon, oxygen]: [AtomIndex; 2] = editor
        .atom_indices()
        .collect::<Vec<_>>()
        .try_into()
        .unwrap();
    let bond = editor.bond_indices().next().unwrap();
    editor.remove_bond(bond).unwrap();
    editor.remove_atom(oxygen).unwrap();
    editor.remove_chain(chain).unwrap();
    let mut properties = editor.properties_mut();
    assert_eq!(
        properties
            .atoms_mut()
            .set_value(key("tag"), oxygen, value.clone())
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::RemovedRow {
            index: oxygen.index()
        })
    );
    assert_eq!(
        properties
            .bonds_mut()
            .set_values(key("tag"), [(bond, value.clone())])
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::RemovedRow {
            index: bond.index()
        })
    );
    assert_eq!(
        properties
            .chains_mut()
            .set_value(key("tag"), chain, value.clone())
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::RemovedRow {
            index: chain.index()
        })
    );
    // Clearing a deleted row is a no-op, and reading it fails.
    properties
        .atoms_mut()
        .set_value(key("tag"), oxygen, None)
        .unwrap();
    let removed = |index: usize| EditErrorKind::RemovedRow { index };
    assert_eq!(
        properties
            .atoms()
            .value(&key("tag"), oxygen)
            .map_err(|error| error.kind().clone()),
        Err(removed(oxygen.index()))
    );
    assert_eq!(
        properties
            .atoms()
            .row_has_data(oxygen)
            .map_err(|error| error.kind().clone()),
        Err(removed(oxygen.index()))
    );
    assert_eq!(
        properties
            .bonds()
            .value_ref(&key("tag"), bond)
            .map_err(|error| error.kind().clone()),
        Err(removed(bond.index()))
    );
    assert_eq!(
        properties
            .chains()
            .value(&key("tag"), chain)
            .map_err(|error| error.kind().clone()),
        Err(removed(chain.index()))
    );
    editor
        .properties_mut()
        .atoms_mut()
        .set_value(key("tag"), carbon, value.clone())
        .unwrap();
    assert_eq!(
        editor.properties().atoms().get(&key("tag")).cloned(),
        Some(PropertyColumn::Int(vec![Some(1), None]))
    );
    // The published topology has no row for the deleted atom.
    let (topology, _) = editor.finish().unwrap();
    assert_eq!(
        topology.properties().atoms().get(&key("tag")).cloned(),
        Some(PropertyColumn::Int(vec![Some(1)]))
    );
}

#[test]
fn owner_only_topology_edits_publish_a_new_topology_of_the_same_layout() {
    let source = topology("C");
    let mut editor = source.edit();
    editor
        .properties_mut()
        .owner_mut()
        .insert(key("note"), PropertyValue::String("edited".into()))
        .unwrap();
    let (edited, _) = editor.finish().unwrap();
    assert_eq!(
        edited.properties().owner().get(&key("note")),
        Some(&PropertyValue::String("edited".into()))
    );
    assert_eq!(source.properties().owner().get(&key("note")), None);
    assert!(edited.shares_layout(&source));
}

#[test]
fn stereo_restated_from_coordinates_keeps_groups_and_identity() {
    use kekule_chem::stereo::coordinates::{infer_coordinate_stereo, state_coordinate_stereo};
    let molecule = grouped_stereo_molecule();
    let points = (0..molecule.atom_count())
        .map(|index| {
            let t = index as f64;
            Point3::new(
                1.5 * t + (1.3 * t).sin(),
                1.7 * (2.1 * t).cos(),
                1.9 * (0.9 * t + 0.4).sin(),
            )
        })
        .collect::<Vec<_>>();
    let positions = Positions::from_angstrom(points.clone()).unwrap();
    // The molecule alone, restated.
    let Rewrite {
        topology: stated,
        report: statement,
        ..
    } = state_coordinate_stereo(&molecule, &positions, &Default::default()).unwrap();
    let groups = groups_of(&stated);
    let [(kind, members)] = &groups[..] else {
        panic!("expected the AND group, got {groups:?}");
    };
    assert_eq!(*kind, StereoGroupKind::And);
    assert_eq!(members.len(), 2);
    // Only a reported group's members may disagree with the coordinates.
    for id in infer_coordinate_stereo(&stated, &positions, &Default::default())
        .unwrap()
        .disagreements
    {
        assert!(stated.stereo_element(id).unwrap().group().is_some());
        assert!(!statement.contradicted_groups.is_empty());
    }

    // Two copies at the same coordinates, restated in place.
    let original = Structure::new(
        twice(&molecule),
        Positions::from_angstrom([points.clone(), points].concat()).unwrap(),
    )
    .unwrap();
    let Rewrite {
        topology: once,
        edit_map: first,
        ..
    } = state_coordinate_stereo(
        original.topology(),
        original.positions(),
        &Default::default(),
    )
    .unwrap();
    // Restating again changes nothing.
    let Rewrite {
        topology: twice,
        edit_map: second,
        ..
    } = state_coordinate_stereo(&once, original.positions(), &Default::default()).unwrap();
    assert!(first.is_identity());
    assert!(second.is_identity());
    let (result, map) = edited(&original, twice.into_editor(), &[]);
    for molecule in result.topology().molecules() {
        assert_eq!(molecule.to_topology().0, stated);
    }
    assert_eq!(groups_of(result.topology()).len(), 2);
    assert_eq!(result.positions(), original.positions());
    assert!(map.is_identity());
    assert!(result.topology().atoms().eq(original.topology().atoms()));
    assert!(result.topology().bonds().eq(original.topology().bonds()));
}

#[test]
fn appended_copies_join_their_unique_molecule() {
    let water = topology("O");
    let methane = topology("C");
    let mut editor = TopologyEditor::new();
    for _ in 0..3 {
        editor.append(&water).unwrap();
    }
    editor.append(&methane).unwrap();
    let (source, _) = editor.finish().unwrap();
    assert_eq!(
        (source.unique_molecules().len(), source.molecule_count()),
        (2, 4)
    );
    let water_class = source.molecule(0).unwrap().class();
    let methane_class = source.molecule(3).unwrap().class();

    // Appending copies adds no unique molecule, and residues do not split
    // one.
    let mut editor = source.edit();
    let chain = editor.add_chain("S", None).unwrap();
    for _ in 0..5 {
        let added = editor.append(&water).unwrap();
        let residue = editor.add_residue(chain, "HOH").unwrap();
        for &atom in added.atoms().iter().flatten() {
            editor.set_atom_residue(atom, Some(residue)).unwrap();
        }
    }
    editor.append(&methane).unwrap();
    let (extended, _) = editor.finish().unwrap();
    let unique = extended.unique_molecules();
    assert_eq!((unique.len(), extended.molecule_count()), (2, 10));
    let waters = unique.classes()[unique.class_of(0).unwrap()]
        .members()
        .len();
    assert_eq!(waters, 8);
    // Classes are derived: the copies keep the class of the molecule they
    // copy, except the waters in residues `HOH`, which those residues name.
    let classes = extended
        .molecules()
        .map(|molecule| molecule.class())
        .collect::<Vec<_>>();
    let mut expected = vec![water_class; 3];
    expected.push(methane_class);
    expected.extend([MoleculeClass::Water; 5]);
    expected.push(methane_class);
    assert_eq!(classes, expected);

    // An edit of an appended copy's chemistry gives it a class of its own,
    // as it does a source molecule.
    let mut editor = source.edit();
    let added = editor.append(&water).unwrap();
    editor
        .replace_atom(added.atom(AtomIndex::new(0)).unwrap(), atom("S"))
        .unwrap();
    assert_eq!(editor.finish().unwrap().0.unique_molecules().len(), 3);

    // A structure takes one position per added atom.
    let structure = Structure::new(source.clone(), Positions::zeros(source.atom_count())).unwrap();
    let mut editor = structure.topology().edit();
    let added = editor.append(&water).unwrap();
    let first = added.atom(AtomIndex::new(0)).unwrap();
    let (topology, map) = editor.finish().unwrap();
    let atoms = water.atom_count();
    let error = structure
        .edited(topology.clone(), &map, Positions::zeros(atoms + 1).values())
        .unwrap_err();
    assert_eq!(
        error.kind(),
        &EditErrorKind::LengthMismatch(LengthMismatch::new(Countable::Position, atoms, atoms + 1)),
        "{error}"
    );
    let extended = structure
        .edited(topology, &map, positions(&vec![7.0; atoms]).values())
        .unwrap();
    assert_eq!(
        extended
            .position(map.atom(first).unwrap())
            .unwrap()
            .scaled(Length::from_nm(1.0).as_angstrom()),
        Point3::new(7.0, 0.0, 0.0)
    );
    assert_eq!(extended.topology().unique_molecules().len(), 2);
}

#[test]
fn isotope_edits_change_the_unique_molecule_of_one_copy() {
    // An isotope label makes a copy chemically distinct; the stereo of the
    // other copy is untouched.
    let molecule = grouped_stereo_molecule();
    let source = twice(&molecule);
    let mut editor = source.edit();
    let first = AtomIndex::new(0);
    let labelled = editor
        .atom(first)
        .unwrap()
        .clone()
        .with_isotope(NonZeroU16::new(13));
    editor.replace_atom(first, labelled).unwrap();
    let (result, _) = editor.finish().unwrap();
    assert_eq!(result.unique_molecules().len(), 2);
    assert_eq!(stereo_of(&result, 1), stereo_of(&source, 1));
    assert_eq!(result.molecule(1).unwrap().to_topology().0, molecule);
}
