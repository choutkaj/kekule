//! Sets of geometries of the same atoms under several topologies.

use std::sync::Arc;

use kekule_core::diagnostics::{Countable, EditErrorKind, IndexOutOfRange, LengthMismatch};
use kekule_core::math::Point3;
use kekule_core::molecule::valence_model::rdkit_inferred_hydrogen_count;
use kekule_core::molecule::{Atom, BondOrder, Element, ImplicitHydrogens};
use kekule_core::properties::{PropertyColumn, PropertyValue};
use kekule_core::structure::{Geometry, MultiTopologySet, Positions, StructureSet};
use kekule_core::topology::{AtomIndex, Topology, TopologyEditor};

fn atoms(symbols: &[&str]) -> TopologyEditor {
    let mut editor = TopologyEditor::new();
    for symbol in symbols {
        let element = Element::from_symbol(symbol).unwrap();
        editor.add_atom(Atom::new(element)).unwrap();
    }
    editor
}

/// Hydrogen cyanide (bonds H-C, C#N) and hydrogen isocyanide (H-N, C#N) on
/// the atoms H, C, N.
fn isomers() -> [Arc<Topology>; 2] {
    let [hydrogen, carbon, nitrogen] = [0, 1, 2].map(AtomIndex::new);
    [carbon, nitrogen].map(|partner| {
        let mut editor = atoms(&["H", "C", "N"]);
        editor
            .add_bond(hydrogen, partner, BondOrder::Single)
            .unwrap();
        editor
            .add_bond(carbon, nitrogen, BondOrder::Triple)
            .unwrap();
        Arc::new(editor.finish().unwrap().0)
    })
}

fn geometry(x: f64, energy: f64) -> Geometry {
    let points = [Point3::new(x, 0.0, 0.0), Point3::origin(), Point3::origin()];
    let mut geometry = Geometry::new(Positions::from_nm(points).unwrap());
    geometry
        .properties_mut()
        .owner_mut()
        .insert("energy", PropertyValue::real(energy).unwrap())
        .unwrap();
    geometry
}

/// Four geometries, of topologies 0, 1, 0, 1.
fn path() -> MultiTopologySet {
    let geometries = [0.0, 1.0, 2.0, 3.0].map(|x| geometry(x, -x));
    let mut set = MultiTopologySet::from_parts(isomers(), geometries, [0, 1, 0, 1]).unwrap();
    set.properties_mut()
        .insert("method", PropertyValue::String("DFT".into()))
        .unwrap();
    set
}

fn energies(values: &[f64]) -> Option<PropertyColumn> {
    Some(PropertyColumn::Real(
        values.iter().copied().map(Some).collect(),
    ))
}

#[test]
fn geometries_read_with_their_own_topology() {
    let set = path();
    let topologies = set.topologies();
    assert_eq!(set.len(), 4);
    for (index, view) in set.iter().enumerate() {
        let expected = &topologies[index % 2];
        assert!(Arc::ptr_eq(&view.shared_topology(), expected));
        let got = set.get(index).unwrap();
        assert!(Arc::ptr_eq(&got.shared_topology(), expected));
        assert!(got.geometry().shares_storage_with(view.geometry()));
        assert_eq!(view.positions().get(0).unwrap().x, index as f64);
    }
    assert_eq!(set.iter().len(), 4);
    assert!(set.get(4).is_none());
    assert_eq!(set.topology_index(3), Some(1));
    assert_eq!(set.topology_index(4), None);
}

#[test]
fn conversions_to_structure_sets_share_coordinates() {
    let set = path();
    let filtered = set.filter_topology(1).unwrap();
    assert!(Arc::ptr_eq(
        &filtered.shared_topology(),
        &set.topologies()[1]
    ));
    assert_eq!(filtered.column("energy"), energies(&[-1.0, -3.0]));
    assert!(filtered.geometries()[1].shares_storage_with(&set.geometries()[3]));
    assert_eq!(filtered.properties(), set.properties());

    let unified = set.unify_topology(1).unwrap();
    assert!(Arc::ptr_eq(
        &unified.shared_topology(),
        &set.topologies()[1]
    ));
    assert_eq!(unified.len(), 4);
    for (unified, original) in unified.geometries().iter().zip(set.geometries()) {
        assert!(unified.shares_storage_with(original));
    }
    assert_eq!(unified.properties(), set.properties());

    let missing = EditErrorKind::IndexOutOfRange(IndexOutOfRange::new(Countable::Topology, 2, 2));
    assert_eq!(set.filter_topology(2).unwrap_err().kind(), &missing);
    assert_eq!(set.unify_topology(2).unwrap_err().kind(), &missing);
}

/// The property types a filtered set enforces are those of its own
/// geometries, not of the ones left out.
#[test]
fn a_filtered_set_forgets_the_property_types_of_other_geometries() {
    let [first, second] = isomers();
    let plain = Geometry::new(Positions::zeros(3));
    let set =
        MultiTopologySet::from_parts([first, second], [geometry(0.0, 1.0), plain], [0, 1]).unwrap();
    let mut filtered = set.filter_topology(1).unwrap();
    filtered
        .get_mut(0)
        .unwrap()
        .properties_mut()
        .owner_mut()
        .insert("energy", PropertyValue::Int(1))
        .unwrap();
}

#[test]
fn a_structure_set_converts_there_and_back() {
    let [topology, _] = isomers();
    let single =
        StructureSet::from_geometries(topology, [geometry(0.0, 1.0), geometry(1.0, 2.0)]).unwrap();
    let set = MultiTopologySet::from(single.clone());
    assert_eq!(set.topology_indices(), [0, 0]);
    let back = set.filter_topology(0).unwrap();
    assert!(Arc::ptr_eq(
        &back.shared_topology(),
        &single.shared_topology()
    ));
    assert_eq!(back.geometries(), single.geometries());
}

#[test]
fn edits_keep_geometries_and_topology_indices_together() {
    let mut set = path();
    assert_eq!(set.assign_topology(1, 0).unwrap(), 1);
    assert_eq!(set.topology_indices(), [0, 0, 0, 1]);
    set.remove(0).unwrap();
    assert_eq!(set.topology_indices(), [0, 0, 1]);
    assert_eq!(set.column("energy"), energies(&[-1.0, -2.0, -3.0]));

    set.replace(2, geometry(9.0, -9.0)).unwrap();
    assert_eq!(set.topology_index(2), Some(1));

    let selected = set.select([2, 0, 2]).unwrap();
    assert_eq!(selected.topology_indices(), [1, 0, 1]);
    assert_eq!(selected.topologies().len(), 2);
    assert_eq!(selected.column("energy"), energies(&[-9.0, -1.0, -9.0]));
}

#[test]
fn failed_edits_change_nothing() {
    let mut set = path();
    let no_topology =
        EditErrorKind::IndexOutOfRange(IndexOutOfRange::new(Countable::Topology, 2, 2));
    let no_geometry =
        EditErrorKind::IndexOutOfRange(IndexOutOfRange::new(Countable::Geometry, 4, 4));
    let error = set.push(geometry(0.0, 0.0), 2).unwrap_err();
    assert_eq!(error.kind(), &no_topology);
    assert_eq!(
        error.to_string(),
        "Topology 2 does not exist. There are 2 topologies."
    );
    let error = set.push(Geometry::new(Positions::zeros(2)), 0).unwrap_err();
    assert_eq!(error.kind(), &EditErrorKind::InvalidGeometry);
    let error = set.assign_topology(0, 2).unwrap_err();
    assert_eq!(error.kind(), &no_topology);
    for error in [
        set.assign_topology(4, 0).unwrap_err(),
        set.remove(4).unwrap_err(),
        set.select([0, 4]).unwrap_err(),
    ] {
        assert_eq!(error.kind(), &no_geometry);
    }
    assert_eq!(set.topology_indices(), [0, 1, 0, 1]);
    assert_eq!(set.len(), 4);
}

#[test]
fn parts_that_do_not_fit_are_rejected() {
    let none: [Arc<Topology>; 0] = [];
    let error = MultiTopologySet::from_parts(none, [], []).unwrap_err();
    assert_eq!(error.kind(), &EditErrorKind::EmptySource);

    let error = MultiTopologySet::from_parts(isomers(), [geometry(0.0, 0.0)], [0, 1]).unwrap_err();
    assert_eq!(
        error.kind(),
        &EditErrorKind::LengthMismatch(LengthMismatch::new(Countable::TopologyIndex, 1, 2))
    );
}

#[test]
fn every_topology_has_the_same_elements_in_order() {
    let [topology, _] = isomers();
    let mut set = MultiTopologySet::new(topology);
    let finish = |symbols: &[&str]| atoms(symbols).finish().unwrap().0;

    let error = set.push_topology(finish(&["H", "N", "C"])).unwrap_err();
    assert_eq!(
        error.kind(),
        &EditErrorKind::AtomMismatch {
            topology: 1,
            atom: Some(AtomIndex::new(1)),
        }
    );
    assert_eq!(
        error.to_string(),
        "Topology 1 has another element at atom 1 than topology 0."
    );
    let error = set.push_topology(finish(&["H", "C"])).unwrap_err();
    assert_eq!(
        error.kind(),
        &EditErrorKind::AtomMismatch {
            topology: 1,
            atom: None,
        }
    );
    assert_eq!(set.topologies().len(), 1);
    assert_eq!(set.push_topology(finish(&["H", "C", "N"])).unwrap(), 1);
}

/// The implicit hydrogens of an atom, stated or inferred.
fn implicit_hydrogens(topology: &Topology, atom: AtomIndex) -> u8 {
    let value = topology.atom(atom).unwrap();
    match value.hydrogens() {
        ImplicitHydrogens::Fixed(count) => count,
        ImplicitHydrogens::Inferred => rdkit_inferred_hydrogen_count(topology, atom, value),
    }
}

/// Splitting ethane with explicit hydrogens gives two methanes, unless the
/// carbons are then declared to have no implicit hydrogen: the methyl radicals
/// of a homolysis.
#[test]
fn a_broken_bond_leaves_radicals_once_hydrogens_are_declared() {
    let carbons = [0, 1].map(AtomIndex::new);
    let mut editor = atoms(&["C", "C", "H", "H", "H", "H", "H", "H"]);
    let bond = editor
        .add_bond(carbons[0], carbons[1], BondOrder::Single)
        .unwrap();
    for hydrogen in 2..8 {
        let carbon = carbons[usize::from(hydrogen >= 5)];
        editor
            .add_bond(carbon, AtomIndex::new(hydrogen), BondOrder::Single)
            .unwrap();
    }
    let ethane = editor.finish().unwrap().0;
    let split = |declare: bool| {
        let mut editor = ethane.edit();
        editor.remove_bond(bond).unwrap();
        for carbon in carbons.into_iter().filter(|_| declare) {
            let mut carbon = editor.atom_mut(carbon).unwrap();
            carbon.set_hydrogens(ImplicitHydrogens::Fixed(0));
        }
        editor.finish().unwrap().0
    };
    let hydrogens =
        |topology: &Topology| carbons.map(|carbon| implicit_hydrogens(topology, carbon));
    assert_eq!(hydrogens(&ethane), [0, 0]);
    assert_eq!(hydrogens(&split(false)), [1, 1]);
    let radicals = split(true);
    assert_eq!(hydrogens(&radicals), [0, 0]);

    let mut set = MultiTopologySet::new(ethane);
    assert_eq!(set.push_topology(radicals).unwrap(), 1);
}
