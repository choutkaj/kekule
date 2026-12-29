use super::super::*;
use crate::failure::CapacityExceeded;
use crate::failure::Countable;

fn first_unsupported_slot() -> usize {
    usize::try_from(u64::from(u32::MAX) + 1).expect("64-bit usize")
}

#[test]
fn capacity_rejection_does_not_mutate_editor_state() {
    let mut editor = TopologyEditor::new();
    let before = editor.clone();
    assert_eq!(
        editor.add_atom_at_slot(
            Atom::new(Element::from_atomic_number(6).expect("carbon")),
            first_unsupported_slot(),
        ),
        Err(TopologyEditError::CapacityExceeded(CapacityExceeded::new(
            Countable::Atom
        )))
    );
    assert_eq!(editor, before);
}
