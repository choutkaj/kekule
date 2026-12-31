use super::*;
use kekule_core::diagnostics::DiagnosticKind;
use crate::perception::Perceived;
use crate::perception::Perception;
use kekule_core::molecule::Element;
use kekule_core::topology::TopologyEditor;

#[test]
fn canonical_input_complexity_accepts_the_boundary() {
    let molecule = crate::smiles::read("CC", &Default::default())
        .unwrap()
        .topology;
    let perception = Perception::of(&molecule).unwrap();
    let molecule = Perceived::new(&molecule, &perception).unwrap();
    assert_eq!(
        write_canonical_smiles_with_limits(molecule, 16, usize::MAX).unwrap(),
        "CC"
    );
    let error = write_canonical_smiles_with_limits(molecule, 15, usize::MAX).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Limit);
    assert_eq!(
        error.limit_exceeded(),
        Some(LimitExceeded::new(Resource::Work, 15, 16))
    );
}

#[test]
fn canonical_export_bounds_compact_graph_storage_before_scratch_allocation() {
    let mut editor = TopologyEditor::new();
    let carbon = Atom::new(Element::from_symbol("C").unwrap());
    editor.add_atom(carbon.clone()).unwrap();
    for _ in 0..8 {
        let deleted = editor.add_atom(carbon.clone()).unwrap();
        editor.delete_atom(deleted).unwrap();
    }
    let (molecule, _) = editor.finish().unwrap();
    // Deleted draft slots do not survive publication into scratch sizing.
    assert_eq!(molecule.atom_count(), 1);
    let perception = Perception::of(&molecule).unwrap();
    assert_eq!(
        write_canonical_smiles_with_limits(
            Perceived::new(&molecule, &perception).unwrap(),
            usize::MAX,
            1
        )
        .unwrap(),
        "C"
    );
    let chain = crate::smiles::read("CCC", &Default::default())
        .unwrap()
        .topology;
    let perception = Perception::of(&chain).unwrap();
    let error = write_canonical_smiles_with_limits(
        Perceived::new(&chain, &perception).unwrap(),
        usize::MAX,
        4,
    )
    .unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Limit);
    assert_eq!(
        error.limit_exceeded(),
        Some(LimitExceeded::new(Resource::GraphSlots, 4, 5))
    );
}
