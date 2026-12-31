use super::storage::{validate_graph, GraphValidationError};
use super::*;
use crate::diagnostics::EditError;
use crate::{
    molecule::BondOrder,
    stereo::{StereoCarrier, StereoElementId, StereoElementKind, StereoGroupId, StereoViolation},
};

fn carbon() -> Atom {
    Atom::new(Element::from_atomic_number(6).expect("carbon"))
}

#[test]
fn graph_validation_checks_property_domains() {
    for bonds in [false, true] {
        let mut editor = TopologyEditor::new();
        editor.add_atom(carbon()).unwrap();
        if bonds {
            editor.properties.bonds_mut().resize_missing(1);
        } else {
            editor.properties.atoms_mut().resize_missing(0);
        }
        let expected = if bonds {
            GraphValidationError::BondPropertySlotCount {
                expected: 0,
                actual: 1,
            }
        } else {
            GraphValidationError::AtomPropertySlotCount {
                expected: 1,
                actual: 0,
            }
        };
        assert_eq!(validate_graph(&editor), Err(expected));
    }
}

#[test]
fn stereo_publication_issues_have_diagnostic_display_messages() {
    let error = EditError::invalid_stereo(StereoViolation::DuplicateStereoGroupMember {
        group: StereoGroupId::new(2),
        element: StereoElementId::new(7),
    });
    assert_eq!(
        error.to_string(),
        "Stereo group 2 lists stereo element 7 twice."
    );
}

#[test]
fn publication_rejects_a_stereo_focus_changed_by_internal_graph_code() {
    let molecule = crate::smiles::read("F/C=C/F", &Default::default())
        .unwrap()
        .topology;
    let (element, stereo) = molecule.stereo_elements().next().unwrap();
    let StereoElementKind::DoubleBond(stereo) = &stereo.kind else {
        panic!("expected double-bond stereo");
    };
    let bond = stereo.bond;
    let mut editor = molecule.into_editor();
    // Internal algorithms can touch graph storage directly; publication
    // must still reject an assertion invalidated outside the public setter.
    editor.graph.bond_mut(bond).unwrap().order = BondOrder::Single;
    let error = editor.finish().unwrap_err();
    assert_eq!(
        error.error(),
        &EditError::invalid_stereo(StereoViolation::InvalidDoubleBondOrder {
            element,
            bond,
            order: BondOrder::Single,
        })
    );
    let mut repaired = error.into_draft();
    repaired.remove_stereo_element(element).unwrap();
    assert_eq!(repaired.finish().unwrap().0.stereo_elements().count(), 0);
}

#[test]
fn publication_rejects_nonadjacent_stereo_carriers_from_internal_graph_code() {
    let molecule = crate::smiles::read("F[C@]1(Cl)CCNC1", &Default::default())
        .unwrap()
        .topology;
    let (element, original) = molecule.stereo_elements().next().unwrap();
    let mut invalid = original.clone();
    let StereoElementKind::Tetrahedral(stereo) = &mut invalid.kind else {
        panic!("expected tetrahedral stereo");
    };
    let center = stereo.center;
    stereo.carriers[0] = StereoCarrier::Atom(center);
    let mut editor = molecule.into_editor();
    *editor.graph.stereo_element_mut(element).unwrap() = invalid;
    let failure = editor.finish().unwrap_err();
    assert_eq!(
        failure.error(),
        &EditError::invalid_stereo(StereoViolation::TetrahedralCarrierNotAdjacent {
            element,
            center,
            carrier: StereoCarrier::Atom(center),
        })
    );
    let mut repaired = failure.into_draft();
    repaired.remove_stereo_element(element).unwrap();
    repaired.finish().unwrap();
}

#[cfg(target_pointer_width = "64")]
mod capacity;
