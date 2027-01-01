use crate::diagnostics::ChemistryErrorKind;
use crate::perception::Perception;
use crate::perception::{valence as valence_api, valence::ValenceOptions};
use crate::test_fixtures::{carbon, element_atom};
use kekule_core::molecule::{BondOrder, ImplicitHydrogens};

#[test]
fn remove_hydrogens_is_transactional_when_encoded_count_overflows() {
    let mut graph = kekule_core::topology::TopologyEditor::new();
    let mut parent = carbon();
    parent = parent.with_hydrogens(ImplicitHydrogens::Fixed(u8::MAX));
    let parent = graph.add_atom(parent).expect("atom identifier capacity");
    let hydrogen = graph
        .add_atom(element_atom("H"))
        .expect("atom identifier capacity");
    graph
        .add_bond(parent, hydrogen, BondOrder::Single)
        .expect("hydrogen bond");
    let mut molecule = graph.into_unchecked();
    let mut perception = Perception::empty(&molecule);
    valence_api::perceive_valence(
        &molecule,
        &mut perception,
        &ValenceOptions {
            validation: crate::perception::ValenceValidation::Permissive,
            ..ValenceOptions::default()
        },
    )
    .expect("permissive valence perception");
    let original = molecule.clone();

    let error = crate::hydrogens::remove_hydrogens(&mut molecule, &perception)
        .expect_err("256 hydrogens do not fit a count");
    assert_eq!(
        error.kind(),
        &ChemistryErrorKind::HydrogenCountOverflow {
            atom: parent,
            count: 256,
        }
    );
    assert_eq!(
        error.to_string(),
        format!(
            "Atom {} needs 256 hydrogens. That count is too large to store.",
            parent.index()
        )
    );
    assert_eq!(molecule, original);
}
