//! Stereo elements decoded from the stereo marks a source states on bonds.

use kekule_core::stereo::{DoubleBondOrientation, StereoCarrier, StereoElementKind};
use kekule_core::topology::{AtomIndex, BondIndex};

use crate::support::read_smiles_with_report;

#[test]
fn interpretation_assembles_paired_directional_marks_into_double_bond_element() {
    let read = read_smiles_with_report("C/C=C\\F").expect("directional smiles should interpret");
    assert_eq!(read.created_stereo_elements.len(), 1);
    assert!(read.topology.stereo_elements().next().is_some());
    let element = read
        .topology
        .stereo_element(read.created_stereo_elements[0])
        .expect("created stereo element");
    match &element.kind {
        StereoElementKind::DoubleBond(stereo) => {
            assert_eq!(stereo.bond, BondIndex::new(1));
            assert_eq!(stereo.left, AtomIndex::new(1));
            assert_eq!(stereo.right, AtomIndex::new(2));
            assert_eq!(stereo.left_carrier, StereoCarrier::Atom(AtomIndex::new(0)));
            assert_eq!(stereo.right_carrier, StereoCarrier::Atom(AtomIndex::new(3)));
            assert_eq!(stereo.orientation, Some(DoubleBondOrientation::Together));
        }
        other => panic!("expected double-bond stereo, found {other:?}"),
    }
}
