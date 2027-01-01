//! Native round trips of multi-topology sets, and rejection of stored sets
//! whose parts do not fit each other.

use std::sync::Arc;

use kekule_chem::smiles;
use kekule_core::diagnostics::{DiagnosticKind, Resource};
use kekule_core::math::Point3;
use kekule_core::properties::PropertyValue;
use kekule_core::structure::{Geometry, MultiTopologySet, Positions, StructureSet};
use kekule_core::topology::Topology;
use kekule_native::native::{
    self, NativeKind, NativeObject, NativeReadErrorKind, NativeReadOptions,
};

use super::native_versions::{chunk, resealed};

fn geometry(x: f64) -> Geometry {
    let points = [Point3::new(x, 0.0, 0.0), Point3::origin()];
    let mut geometry = Geometry::new(Positions::from_nm(points).unwrap());
    geometry
        .properties_mut()
        .owner_mut()
        .insert("energy", PropertyValue::real(-x).unwrap())
        .unwrap();
    geometry
}

/// Ethane breaking into methyl radicals, and a topology without geometries.
fn path() -> MultiTopologySet {
    let topologies = ["CC", "[CH3].[CH3]", "C=C"].map(|text| smiles::read(text).unwrap());
    let geometries = [0.15, 0.2, 0.3, 0.4].map(geometry);
    let mut set = MultiTopologySet::from_parts(topologies, geometries, [0, 0, 1, 0]).unwrap();
    set.properties_mut()
        .insert("method", PropertyValue::String("DFT".into()))
        .unwrap();
    set
}

fn round_trip(set: &MultiTopologySet) -> MultiTopologySet {
    let bytes = native::write(set).unwrap();
    let object = native::read(bytes.as_slice()).unwrap();
    assert_eq!(object.kind(), NativeKind::MultiTopologySet);
    let decoded = object.into_multi_topology_set().unwrap();
    assert!(native::write(&decoded).unwrap() == bytes);
    decoded
}

fn assert_same(decoded: &MultiTopologySet, source: &MultiTopologySet) {
    assert_eq!(decoded.topologies(), source.topologies());
    for (left, right) in decoded.topologies().iter().zip(source.topologies()) {
        assert_eq!(left.properties(), right.properties());
    }
    assert_eq!(decoded.topology_indices(), source.topology_indices());
    assert_eq!(decoded.geometries(), source.geometries());
    assert_eq!(decoded.properties(), source.properties());
}

#[test]
fn a_set_keeps_its_topologies_geometries_and_assignment() {
    let source = path();
    assert_same(&round_trip(&source), &source);

    let empty = MultiTopologySet::new(smiles::read("CC").unwrap());
    assert_same(&round_trip(&empty), &empty);
}

#[test]
fn many_topologies_take_wider_indices() {
    let topology: Arc<Topology> = Arc::new(smiles::read("CC").unwrap());
    let topologies = vec![Arc::clone(&topology); 300];
    let source =
        MultiTopologySet::from_parts(topologies, [geometry(0.1), geometry(0.2)], [299, 0]).unwrap();
    let decoded = round_trip(&source);
    assert_same(&decoded, &source);
    // Each stored topology is a publication of its own.
    let [first, second, ..] = decoded.topologies() else {
        unreachable!("the set has 300 topologies")
    };
    assert!(!first.shares_layout(second));
}

#[test]
fn a_structure_set_is_another_kind() {
    let set = StructureSet::new(smiles::read("CC").unwrap());
    let object = native::read(native::write(&set).unwrap().as_slice()).unwrap();
    let error = object.into_multi_topology_set().unwrap_err();
    assert_eq!(
        error.format_detail::<NativeReadErrorKind>(),
        Some(&NativeReadErrorKind::Kind {
            expected: NativeKind::MultiTopologySet,
            found: NativeKind::StructureSet,
        })
    );
    assert_eq!(
        error.to_string(),
        "Cannot interpret the native input. The input holds a structure set, not a \
         multi-topology set."
    );
}

fn refused(bytes: Vec<u8>, kind: DiagnosticKind, message: &str) {
    let error = native::read(resealed(bytes).as_slice()).unwrap_err();
    assert_eq!(error.kind(), kind, "{error}");
    assert!(error.to_string().contains(message), "{error}");
}

#[test]
fn stored_parts_that_do_not_fit_are_refused() {
    let mut set = path();
    // Without properties the counts start the chunk, after an entry count.
    set.properties_mut().remove("method");
    let bytes = native::write(&set).unwrap();
    let counts = chunk(&bytes, b"MSET") + 8 + 4;
    assert_eq!(bytes[counts..counts + 4], 3u32.to_le_bytes());
    assert_eq!(bytes[counts + 4..counts + 8], 4u32.to_le_bytes());
    assert_eq!(bytes[counts + 8..counts + 13], [1, 0, 0, 1, 0]);

    let mut none = bytes.clone();
    none[counts] = 0;
    refused(
        none,
        DiagnosticKind::Inconsistent,
        "The multi-topology set has no topologies.",
    );

    let mut outside = bytes.clone();
    outside[counts + 9] = 3;
    refused(
        outside,
        DiagnosticKind::InvalidReference,
        "A geometry names topology 3 of a set whose number of topologies is 3.",
    );

    // Atom 0 of the last topology becomes nitrogen.
    let mut other_atoms = bytes.clone();
    let last = bytes
        .windows(4)
        .rposition(|window| window == b"TOPO")
        .unwrap();
    assert_eq!(bytes[last + 12], 6, "a carbon");
    other_atoms[last + 12] = 7;
    refused(
        other_atoms,
        DiagnosticKind::Inconsistent,
        "The stored topologies do not have the same atoms.",
    );
}

#[test]
fn the_item_limit_bounds_topologies_and_geometries() {
    let bytes = native::write(&path()).unwrap();
    for (max_items, observed) in [(2, 3), (3, 4)] {
        let options = NativeReadOptions {
            max_items,
            ..Default::default()
        };
        let error = native::read_with(bytes.as_slice(), &options).unwrap_err();
        let limit = error.limit_exceeded().unwrap();
        assert_eq!(
            (limit.resource(), limit.limit(), limit.observed()),
            (Resource::Records, max_items, observed)
        );
    }
}

#[test]
fn every_truncation_and_corruption_fails_cleanly() {
    let bytes = native::write(&path()).unwrap();
    for len in 0..bytes.len() {
        assert!(native::read(&bytes[..len]).is_err());
    }
    for index in 0..bytes.len() {
        for flip in [0x01, 0x80, 0xFF] {
            let mut corrupted = bytes.clone();
            corrupted[index] ^= flip;
            assert!(native::read(corrupted.as_slice()).is_err(), "byte {index}");
            // Any object a resealed file still gives is valid.
            if let Ok(NativeObject::MultiTopologySet(set)) =
                native::read(resealed(corrupted).as_slice())
            {
                native::write(set.as_ref()).unwrap();
            }
        }
    }
}
