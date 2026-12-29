//! The represented chemistry model: elements, atoms, radicals, bonds, stored
//! stereo, and the perception and annotations chemistry edits invalidate.

use std::num::NonZeroU32;

use kekule::molecule::{Atom, AtomRadical, Bond, BondOrder, Element, ImplicitHydrogens};
use kekule::perception::aromaticity::{perceive_aromaticity, AromaticityModel};
use kekule::perception::valence::{perceive_valence, ValenceModel};
use kekule::perception::Perception;
use kekule::properties::{PropertyKey, PropertyValue};
use kekule::stereo::{
    cip, AxisOrientation, AxisStereo, DoubleBondOrientation, DoubleBondStereo, StereoCarrier,
    StereoElement, StereoElementId, StereoElementKind, StereoGroup, StereoGroupKind,
    StereoViolation, TetrahedralOrientation, TetrahedralStereo,
};
use kekule::topology::{AtomIndex, EditMap, Topology, TopologyEditError, TopologyEditor};

fn carbon() -> Atom {
    Atom::new(Element::C)
}

fn oxygen() -> Atom {
    Atom::new(Element::O)
}

fn element_atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).expect("test element should be available"))
}

fn invalid_stereo(violation: StereoViolation) -> TopologyEditError {
    TopologyEditError::InvalidStereo(Box::new(violation))
}

fn assert_perceived(perception: &Perception) {
    assert!(perception.valence().is_some());
    assert!(perception.rings().is_some());
    assert!(perception.aromaticity().is_some());
}

fn assert_perception_stale(perception: &Perception) {
    assert!(perception.valence().is_none());
    assert!(perception.rings().is_none());
    assert!(perception.aromaticity().is_none());
    assert!(perception.cip().is_none());
}

/// Asserts that publication kept every draft atom at its draft index, so
/// draft indices still name the published atoms.
fn assert_keeps_draft_indices(map: &EditMap) {
    for (old, new) in map.atoms().iter().enumerate() {
        assert_eq!(new.map(AtomIndex::index), Some(old));
    }
}

/// Publishes `editor` and perceives the result, so every perception section
/// is fresh.
fn perceived(editor: TopologyEditor) -> Topology {
    let (mut topology, map) = editor.finish().expect("test topology publishes");
    assert_keeps_draft_indices(&map);
    topology.perceive().expect("test topology perceives");
    assert_perceived(topology.perception());
    topology
}

/// A ring of `symbols` joined in order by `orders`, the last bond closing it.
fn ring_topology(symbols: &[&str], orders: &[BondOrder]) -> Topology {
    assert_eq!(symbols.len(), orders.len());
    let mut editor = TopologyEditor::new();
    let atoms = symbols
        .iter()
        .map(|symbol| {
            editor
                .add_atom(element_atom(symbol))
                .expect("atom identifier capacity")
        })
        .collect::<Vec<_>>();
    for index in 0..atoms.len() {
        let next = (index + 1) % atoms.len();
        editor
            .add_bond(atoms[index], atoms[next], orders[index])
            .expect("ring bond should be valid");
    }
    editor.finish().expect("ring topology").0
}

/// A center carbon bonded to an oxygen and two carbons, with a clockwise
/// tetrahedral element over them and its implicit hydrogen.
fn tetrahedral_draft() -> (TopologyEditor, StereoElementId) {
    let mut mol = TopologyEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let a = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c = mol.add_atom(carbon()).expect("atom identifier capacity");
    for carrier in [a, b, c] {
        mol.add_bond(center, carrier, BondOrder::Single)
            .expect("carrier bond");
    }
    let element = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo::new(
                center,
                [
                    StereoCarrier::Atom(a),
                    StereoCarrier::Atom(b),
                    StereoCarrier::Atom(c),
                    StereoCarrier::ImplicitHydrogen,
                ],
                Some(TetrahedralOrientation::Clockwise),
            ),
        )))
        .expect("valid stereo element");
    (mol, element)
}

#[test]
fn element_from_atomic_number_accepts_periodic_table_bounds() {
    assert_eq!(
        Element::from_atomic_number(1)
            .expect("hydrogen exists")
            .symbol(),
        "H"
    );
    assert_eq!(
        Element::from_atomic_number(118)
            .expect("oganesson exists")
            .symbol(),
        "Og"
    );
}

#[test]
fn element_from_atomic_number_rejects_out_of_range_values() {
    assert_eq!(Element::from_atomic_number(0), None);
    assert_eq!(Element::from_atomic_number(119), None);
}

#[test]
fn element_from_symbol_is_canonical_and_case_sensitive() {
    assert_eq!(
        Element::from_symbol("C")
            .expect("carbon exists")
            .atomic_number(),
        6
    );
    assert_eq!(
        Element::from_symbol("Cl")
            .expect("chlorine exists")
            .atomic_number(),
        17
    );
    assert_eq!(
        Element::from_symbol("Og")
            .expect("oganesson exists")
            .atomic_number(),
        118
    );
    assert_eq!(Element::from_symbol("CL"), None);
    assert_eq!(Element::from_symbol("Xx"), None);
    assert_eq!(Element::from_symbol("?"), None);
}

#[test]
fn element_symbol_and_display_are_canonical() {
    let iron = Element::from_atomic_number(26).expect("iron exists");

    assert_eq!(iron.symbol(), "Fe");
    assert_eq!(iron.to_string(), "Fe");
}

#[test]
fn atom_new_sets_chemically_general_defaults() {
    let atom = carbon();

    assert_eq!(atom.element().symbol(), "C");
    assert_eq!(atom.isotope(), None);
    assert_eq!(atom.formal_charge(), 0);
    assert_eq!(atom.radical(), None);
    assert_eq!(atom.hydrogens(), ImplicitHydrogens::Inferred);
    assert_eq!(atom.atom_map(), None);
}

#[test]
fn implicit_hydrogens_are_either_wholly_fixed_or_wholly_inferred() {
    for (hydrogens, fixed, represented, resolved_unperceived, resolved_perceived) in [
        (ImplicitHydrogens::Inferred, None, 0, None, Some(5)),
        (ImplicitHydrogens::Fixed(0), Some(0), 0, Some(0), Some(0)),
        (ImplicitHydrogens::Fixed(3), Some(3), 3, Some(3), Some(3)),
    ] {
        assert_eq!(hydrogens.fixed_count(), fixed);
        assert_eq!(hydrogens.represented_count(), represented);
        assert_eq!(hydrogens.is_inferred(), fixed.is_none());
        assert_eq!(hydrogens.resolve(None), resolved_unperceived);
        // A fixed count ignores whatever inference would have supplied.
        assert_eq!(hydrogens.resolve(Some(5)), resolved_perceived);
    }
    assert_eq!(ImplicitHydrogens::default(), ImplicitHydrogens::Inferred);
}

#[test]
fn radical_electron_count_preserves_explicit_or_unspecified_spin() {
    for (electrons, multiplicity) in [(2, 1), (2, 3), (3, 4), (4, 5), (4, 1), (4, 3)] {
        let specified = AtomRadical::new(electrons, Some(multiplicity)).unwrap();
        let unspecified = AtomRadical::new(electrons, None).unwrap();
        assert_eq!(specified.electron_count(), electrons);
        assert_eq!(unspecified.electron_count(), electrons);
        assert_eq!(specified.spin_multiplicity(), Some(multiplicity));
        assert_eq!(unspecified.spin_multiplicity(), None);
        assert_ne!(specified, unspecified);
    }
    assert_ne!(AtomRadical::new(2, Some(1)), AtomRadical::new(2, Some(3)));
}

#[test]
fn single_electron_radicals_are_always_doublets() {
    let unspecified = AtomRadical::new(1, None).unwrap();
    assert_eq!(unspecified, AtomRadical::new(1, Some(2)).unwrap());
    assert_eq!(unspecified.electron_count(), 1);
    assert_eq!(unspecified.spin_multiplicity(), Some(2));
}

#[test]
fn radical_construction_rejects_zero_counts_and_incompatible_spin() {
    for (electrons, multiplicity) in [
        (0, None),
        (0, Some(1)),
        (1, Some(0)),
        (1, Some(1)),
        (1, Some(3)),
        (2, Some(2)),
        (2, Some(5)),
    ] {
        assert_eq!(AtomRadical::new(electrons, multiplicity), None);
    }
    assert_eq!(
        AtomRadical::new(u8::MAX, None).unwrap().electron_count(),
        u8::MAX
    );
    assert!(AtomRadical::new(u8::MAX, Some(254)).is_some());
    assert!(AtomRadical::new(u8::MAX, Some(255)).is_none());
}

#[test]
fn bond_new_sets_endpoints_and_order() {
    let a = AtomIndex::new(3);
    let b = AtomIndex::new(4);
    let single = Bond::new(a, b, BondOrder::Single);
    let double = Bond::new(a, b, BondOrder::Double);

    assert_eq!(single.a(), a);
    assert_eq!(single.b(), b);
    assert_eq!(single.endpoints(), (a, b));
    assert_eq!(single.order(), BondOrder::Single);
    assert_eq!(double.order(), BondOrder::Double);
}

#[test]
fn stereo_elements_and_groups_live_on_molecule() {
    let mut mol = TopologyEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let a = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c = mol.add_atom(carbon()).expect("atom identifier capacity");
    mol.add_bond(center, a, BondOrder::Single).expect("bond");
    mol.add_bond(center, b, BondOrder::Single).expect("bond");
    mol.add_bond(center, c, BondOrder::Single).expect("bond");
    let mut mol = perceived(mol).into_editor();

    let element = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo::new(
                center,
                [
                    StereoCarrier::Atom(a),
                    StereoCarrier::Atom(b),
                    StereoCarrier::Atom(c),
                    StereoCarrier::ImplicitHydrogen,
                ],
                Some(TetrahedralOrientation::Clockwise),
            ),
        )))
        .expect("stereo element should be stored");
    assert!(mol.perception().cip().is_none());

    let stored = mol.stereo_element(element).expect("stored element");
    assert!(stored.is_specified());

    let group = mol
        .add_stereo_group(StereoGroup::new(StereoGroupKind::Absolute, vec![element]))
        .expect("group should be stored");
    assert_eq!(
        mol.stereo_element(element).expect("element").group(),
        Some(group)
    );
    assert_eq!(
        mol.stereo_group(group).expect("group").members,
        vec![element]
    );
}

#[test]
fn stereo_replacement_and_group_creation_preserve_graph_references() {
    let (mut mol, element) = tetrahedral_draft();
    let before = mol.stereo_element(element).expect("element").clone();
    let mut invalid = before.clone();
    let StereoElementKind::Tetrahedral(stereo) = &mut invalid.kind else {
        unreachable!("test element is tetrahedral");
    };
    stereo.center = AtomIndex::new(999);

    assert!(matches!(
        mol.replace_stereo_element(element, invalid),
        Err(TopologyEditError::InvalidAtom(id)) if id == AtomIndex::new(999)
    ));
    assert_eq!(mol.stereo_element(element).expect("element"), &before);

    assert!(matches!(
        mol.add_stereo_group(StereoGroup::new(StereoGroupKind::Absolute, Vec::new())),
        Err(TopologyEditError::InvalidStereo(_))
    ));
    assert!(matches!(
        mol.add_stereo_group(StereoGroup::new(
            StereoGroupKind::Absolute,
            vec![element, element]
        )),
        Err(TopologyEditError::InvalidStereo(_))
    ));
    assert!(mol.stereo_groups().next().is_none());
    assert_eq!(mol.stereo_element(element).expect("element").group(), None);
}

#[test]
fn tetrahedral_stereo_storage_canonicalizes_carrier_permutations() {
    let mut mol = TopologyEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let carriers = ["F", "Cl", "Br", "I"]
        .into_iter()
        .map(element_atom)
        .map(|atom| mol.add_atom(atom).expect("atom identifier capacity"))
        .collect::<Vec<_>>();
    for carrier in &carriers {
        mol.add_bond(center, *carrier, BondOrder::Single)
            .expect("tetrahedral carrier bond");
    }
    let canonical_carriers = carriers
        .iter()
        .copied()
        .map(StereoCarrier::Atom)
        .collect::<Vec<_>>();

    let canonical = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo::new(
                center,
                canonical_carriers.clone().try_into().unwrap(),
                Some(TetrahedralOrientation::Clockwise),
            ),
        )))
        .expect("canonical tetrahedral element");
    let canonical = mol.remove_stereo_element(canonical).unwrap();
    let permuted = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo::new(
                center,
                [
                    canonical_carriers[1],
                    canonical_carriers[0],
                    canonical_carriers[2],
                    canonical_carriers[3],
                ],
                Some(TetrahedralOrientation::CounterClockwise),
            ),
        )))
        .expect("equivalent permuted tetrahedral element");
    assert_eq!(&canonical, mol.stereo_element(permuted).unwrap());

    let mut unknown_mol = mol.clone();
    unknown_mol.remove_stereo_element(permuted).unwrap();
    let unknown = unknown_mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo::new(center, canonical_carriers.clone().try_into().unwrap(), None),
        )))
        .expect("canonical unknown tetrahedral element");
    let unknown = unknown_mol.remove_stereo_element(unknown).unwrap();
    let unknown_permuted = unknown_mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo::new(
                center,
                [
                    canonical_carriers[3],
                    canonical_carriers[1],
                    canonical_carriers[0],
                    canonical_carriers[2],
                ],
                None,
            ),
        )))
        .expect("permuted unknown tetrahedral element");
    assert_eq!(
        &unknown,
        unknown_mol.stereo_element(unknown_permuted).unwrap()
    );

    let replacement = StereoElement::new(StereoElementKind::Tetrahedral(TetrahedralStereo::new(
        center,
        [
            canonical_carriers[2],
            canonical_carriers[1],
            canonical_carriers[0],
            canonical_carriers[3],
        ],
        Some(TetrahedralOrientation::CounterClockwise),
    )));
    mol.replace_stereo_element(permuted, replacement)
        .expect("replacement should use the same canonical storage boundary");
    assert_eq!(&canonical, mol.stereo_element(permuted).unwrap());
}

#[test]
fn double_bond_stereo_storage_canonicalizes_endpoints_and_references() {
    let mut mol = TopologyEditor::new();
    let left = mol.add_atom(carbon()).expect("atom identifier capacity");
    let right = mol.add_atom(carbon()).expect("atom identifier capacity");
    let left_reference = mol
        .add_atom(element_atom("F"))
        .expect("atom identifier capacity");
    let left_alternative = mol
        .add_atom(element_atom("Cl"))
        .expect("atom identifier capacity");
    let right_reference = mol
        .add_atom(element_atom("Br"))
        .expect("atom identifier capacity");
    let right_alternative = mol
        .add_atom(element_atom("I"))
        .expect("atom identifier capacity");
    let double_bond = mol
        .add_bond(left, right, BondOrder::Double)
        .expect("double bond");
    for (endpoint, carrier) in [
        (left, left_reference),
        (left, left_alternative),
        (right, right_reference),
        (right, right_alternative),
    ] {
        mol.add_bond(endpoint, carrier, BondOrder::Single)
            .expect("substituent bond");
    }

    let add = |mol: &mut TopologyEditor,
               left_endpoint,
               right_endpoint,
               left_carrier,
               right_carrier,
               orientation| {
        let mut variant = mol.clone();
        let id = variant
            .add_stereo_element(StereoElement::new(StereoElementKind::DoubleBond(
                DoubleBondStereo::new(
                    double_bond,
                    [left_endpoint, right_endpoint],
                    [
                        StereoCarrier::Atom(left_carrier),
                        StereoCarrier::Atom(right_carrier),
                    ],
                    orientation,
                ),
            )))
            .expect("double-bond stereo element");
        variant.stereo_element(id).unwrap().clone()
    };
    let canonical = add(
        &mut mol,
        left,
        right,
        left_reference,
        right_reference,
        Some(DoubleBondOrientation::Together),
    );
    let alternate_left = add(
        &mut mol,
        left,
        right,
        left_alternative,
        right_reference,
        Some(DoubleBondOrientation::Opposite),
    );
    let reversed_and_alternate = add(
        &mut mol,
        right,
        left,
        right_alternative,
        left_alternative,
        Some(DoubleBondOrientation::Together),
    );
    for equivalent in [alternate_left, reversed_and_alternate] {
        assert_eq!(canonical, equivalent);
    }

    let unknown = add(&mut mol, left, right, left_reference, right_reference, None);
    let unknown_alternatives = add(
        &mut mol,
        right,
        left,
        right_alternative,
        left_alternative,
        None,
    );
    assert_eq!(unknown, unknown_alternatives);
}

#[test]
fn axis_stereo_storage_canonicalizes_reference_carriers() {
    let mut mol = TopologyEditor::new();
    let left = mol.add_atom(carbon()).expect("atom identifier capacity");
    let right = mol.add_atom(carbon()).expect("atom identifier capacity");
    let left_reference = mol
        .add_atom(element_atom("F"))
        .expect("atom identifier capacity");
    let left_alternative = mol
        .add_atom(element_atom("Cl"))
        .expect("atom identifier capacity");
    let right_reference = mol
        .add_atom(element_atom("Br"))
        .expect("atom identifier capacity");
    let right_alternative = mol
        .add_atom(element_atom("I"))
        .expect("atom identifier capacity");
    let axis = mol
        .add_bond(left, right, BondOrder::Single)
        .expect("axis bond");
    for (endpoint, carrier) in [
        (left, left_reference),
        (left, left_alternative),
        (right, right_reference),
        (right, right_alternative),
    ] {
        mol.add_bond(endpoint, carrier, BondOrder::Single)
            .expect("axis substituent bond");
    }

    let add = |mol: &mut TopologyEditor, carriers, orientation| {
        let mut variant = mol.clone();
        let id = variant
            .add_stereo_element(StereoElement::new(StereoElementKind::Axis(
                AxisStereo::new(axis, carriers, orientation),
            )))
            .expect("axis stereo element");
        variant.stereo_element(id).unwrap().clone()
    };
    let canonical = add(
        &mut mol,
        [
            StereoCarrier::Atom(left_reference),
            StereoCarrier::Atom(right_reference),
        ],
        Some(AxisOrientation::Clockwise),
    );
    let reversed = add(
        &mut mol,
        [
            StereoCarrier::Atom(right_reference),
            StereoCarrier::Atom(left_reference),
        ],
        Some(AxisOrientation::Clockwise),
    );
    let alternate_left = add(
        &mut mol,
        [
            StereoCarrier::Atom(left_alternative),
            StereoCarrier::Atom(right_reference),
        ],
        Some(AxisOrientation::CounterClockwise),
    );
    let both_alternatives = add(
        &mut mol,
        [
            StereoCarrier::Atom(right_alternative),
            StereoCarrier::Atom(left_alternative),
        ],
        Some(AxisOrientation::Clockwise),
    );
    for equivalent in [reversed, alternate_left, both_alternatives] {
        assert_eq!(canonical, equivalent);
    }

    let unknown = add(
        &mut mol,
        [
            StereoCarrier::Atom(left_reference),
            StereoCarrier::Atom(right_reference),
        ],
        None,
    );
    let unknown_alternatives = add(
        &mut mol,
        [
            StereoCarrier::Atom(right_alternative),
            StereoCarrier::Atom(left_alternative),
        ],
        None,
    );
    assert_eq!(unknown, unknown_alternatives);
}

#[test]
fn stereo_element_group_membership_is_transactional_and_relation_owned() {
    let (mut mol, element) = tetrahedral_draft();
    let group = mol
        .add_stereo_group(StereoGroup::new(StereoGroupKind::Absolute, vec![element]))
        .expect("stereo group");
    let (mut topology, map) = mol.finish().expect("stereo topology publishes");
    assert_keeps_draft_indices(&map);
    assert_eq!(topology.stereo_element_ids().collect::<Vec<_>>(), [element]);
    topology.perceive().expect("perception");
    cip::assign_cip_descriptors(&mut topology, Default::default()).expect("CIP assignment");
    let perception = topology.perception().clone();
    assert!(perception.cip().is_some());
    let mut mol = topology.into_editor();

    let mut pre_grouped = mol.stereo_element(element).expect("element").clone();
    assert_eq!(pre_grouped.group(), Some(group));
    let StereoElementKind::Tetrahedral(stereo) = &mut pre_grouped.kind else {
        unreachable!("test element is tetrahedral");
    };
    stereo.center = AtomIndex::new(999);
    let before = mol.clone();
    // The draft holds element 0, so the rejected element would have been 1.
    let next_before = StereoElementId::new(1);
    assert_eq!(
        mol.add_stereo_element(pre_grouped),
        Err(invalid_stereo(
            StereoViolation::GroupMembershipOutsideGroupEdit {
                element: next_before,
            }
        ))
    );
    // The rejection reserved no element slot and changed nothing.
    assert_eq!(mol, before);
    assert_eq!(mol.perception(), &perception);

    let removed = mol
        .remove_stereo_element(element)
        .expect("grouped element removal");
    assert_eq!(removed.group(), None);
    assert!(mol.stereo_group(group).is_none());

    let readded = mol
        .add_stereo_element(removed)
        .expect("detached element can be re-added");
    assert_eq!(readded, next_before);
    let regrouped = mol
        .add_stereo_group(StereoGroup::new(StereoGroupKind::Relative, vec![readded]))
        .expect("re-added element can be grouped");
    assert_eq!(
        mol.stereo_element(readded)
            .expect("re-added element")
            .group(),
        Some(regrouped)
    );
}

#[test]
fn topology_deletions_prune_referencing_stereo_state() {
    let mut mol = TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(carbon()).expect("atom identifier capacity");
    let c = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let ab = mol.add_bond(a, b, BondOrder::Double).expect("double bond");
    let ac = mol.add_bond(a, c, BondOrder::Single).expect("single bond");
    let bc = mol.add_bond(b, c, BondOrder::Single).expect("single bond");

    let element = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::DoubleBond(
            DoubleBondStereo::new(
                ab,
                [a, b],
                [StereoCarrier::Atom(c), StereoCarrier::Atom(c)],
                Some(DoubleBondOrientation::Opposite),
            ),
        )))
        .expect("double-bond element");
    mol.add_stereo_group(StereoGroup::new(StereoGroupKind::Relative, vec![element]))
        .expect("group");
    mol.delete_bond(ab).expect("delete double bond");
    assert!(mol.stereo_element(element).is_none());
    assert!(mol
        .stereo_groups()
        .all(|(_, group)| group.members.is_empty()));

    mol.delete_bond(ac).expect("delete bond");

    let fluorine = mol.add_atom(element_atom("F")).unwrap();
    let chlorine = mol.add_atom(element_atom("Cl")).unwrap();
    mol.add_bond(c, fluorine, BondOrder::Single).unwrap();
    mol.add_bond(c, chlorine, BondOrder::Single).unwrap();
    let atom_element = mol
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            TetrahedralStereo::new(
                c,
                [
                    StereoCarrier::Atom(b),
                    StereoCarrier::Atom(fluorine),
                    StereoCarrier::Atom(chlorine),
                    StereoCarrier::ImplicitHydrogen,
                ],
                Some(TetrahedralOrientation::CounterClockwise),
            ),
        )))
        .expect("atom element");
    mol.delete_atom(c).expect("delete atom");
    assert!(mol.stereo_element(atom_element).is_none());
    assert!(mol.bond(bc).is_none());
}

#[test]
fn bond_stereo_focus_rejects_duplicate_or_conflicting_axis_assertions() {
    let molecule = kekule::smiles::to_topology("F/C=C/Cl").unwrap();
    let mut editor = molecule.into_editor();
    let element = editor.stereo_elements().next().unwrap().1.clone();
    assert!(matches!(
        editor.add_stereo_element(element.clone()),
        Err(TopologyEditError::InvalidStereo(_))
    ));
    let StereoElementKind::DoubleBond(stereo) = element.kind else {
        unreachable!()
    };
    let axis = StereoElement::new(StereoElementKind::Axis(AxisStereo::new(
        stereo.bond,
        [stereo.left_carrier, stereo.right_carrier],
        Some(AxisOrientation::Clockwise),
    )));
    assert!(matches!(
        editor.add_stereo_element(axis),
        Err(TopologyEditError::InvalidStereo(_))
    ));
    assert_eq!(editor.stereo_elements().count(), 1);
}

#[test]
fn axis_reference_canonicalization_preserves_exclusive_endpoint_adjacency() {
    let mut editor = TopologyEditor::new();
    let atoms = (0..5)
        .map(|_| editor.add_atom(carbon()).unwrap())
        .collect::<Vec<_>>();
    let axis = editor
        .add_bond(atoms[0], atoms[1], BondOrder::Single)
        .unwrap();
    for (left, right) in [(0, 2), (1, 2), (0, 3), (1, 4)] {
        editor
            .add_bond(atoms[left], atoms[right], BondOrder::Single)
            .unwrap();
    }
    let element = StereoElement::new(StereoElementKind::Axis(AxisStereo::new(
        axis,
        [StereoCarrier::Atom(atoms[3]), StereoCarrier::Atom(atoms[4])],
        Some(AxisOrientation::Clockwise),
    )));
    let id = editor.add_stereo_element(element.clone()).unwrap();
    assert_eq!(editor.stereo_element(id).unwrap(), &element);
    editor.validate().unwrap();
    editor.finish().unwrap();
}

#[test]
fn mutable_payload_access_invalidates_fresh_perception() {
    let mut mol = TopologyEditor::new();
    let a = mol.add_atom(carbon()).expect("atom identifier capacity");
    let b = mol.add_atom(oxygen()).expect("atom identifier capacity");
    let bond = mol
        .add_bond(a, b, BondOrder::Single)
        .expect("bond should be valid");

    let mut mol = perceived(mol).into_editor();
    mol.atom_mut(a).expect("atom exists").set_formal_charge(1);
    assert_perception_stale(mol.perception());

    let mut mol = perceived(mol).into_editor();
    mol.set_bond_order(bond, BondOrder::Double)
        .expect("bond exists");
    assert_perception_stale(mol.perception());
}

#[test]
fn atom_map_only_mutation_invalidates_perception_and_keeps_owner_properties() {
    let mut molecule = TopologyEditor::new();
    let atom = molecule
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let owner_key = PropertyKey::new("calculation_label").unwrap();
    molecule
        .properties_mut()
        .owner_mut()
        .insert(
            owner_key.clone(),
            PropertyValue::String("before mutation".to_owned()),
        )
        .unwrap();
    let mut molecule = perceived(molecule).into_editor();
    let label = PropertyValue::String("before mutation".to_owned());
    assert_eq!(molecule.properties().owner().get(&owner_key), Some(&label));

    molecule
        .atom_mut(atom)
        .unwrap()
        .set_atom_map(NonZeroU32::new(7));

    // A chemistry edit drops perception; annotations follow every edit.
    assert_perception_stale(molecule.perception());
    assert_eq!(molecule.properties().owner().get(&owner_key), Some(&label));
    let (published, _) = molecule.finish().expect("edited topology publishes");
    assert_eq!(published.properties().owner().get(&owner_key), Some(&label));
}

#[test]
fn perception_owned_chemistry_edits_invalidate_dependent_state() {
    let mut methane = TopologyEditor::new();
    methane
        .add_atom(carbon())
        .expect("atom identifier capacity");
    let mut methane = perceived(methane);

    let report = perceive_valence(&mut methane, ValenceModel::RdkitLike, Default::default());

    assert!(report.is_ok());
    assert!(methane.perception().valence().is_some());
    assert!(methane.perception().rings().is_some());
    assert!(methane.perception().aromaticity().is_none());
    assert!(methane.perception().cip().is_none());

    let mut benzene = ring_topology(
        &["C", "C", "C", "C", "C", "C"],
        &[
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
        ],
    );
    benzene.perceive().expect("benzene perceives");
    assert_perceived(benzene.perception());

    perceive_aromaticity(
        &mut benzene,
        AromaticityModel::RdkitLike,
        Default::default(),
    )
    .expect("benzene should be supported");

    assert!(benzene.perception().valence().is_some());
    assert!(benzene.perception().rings().is_some());
    assert!(benzene.perception().aromaticity().is_some());
    assert!(benzene.perception().cip().is_none());
}
