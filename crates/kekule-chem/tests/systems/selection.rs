use crate::support::{edit_result, selection_failure};
use kekule_core::diagnostics::{EditErrorKind, TopologyMismatch};
use std::sync::Arc;

use kekule_core::{
    molecule::{Atom, BondOrder, Element},
    topology::{
        AtomIndex, AtomSelection, BondIndex, BondSelection, BondSelectionMode, Topology,
        TopologyEditor,
    },
};

use kekule_chem::{
    perception::Perception,
    substructure::{PreparedTopologyTarget, SubstructureMatchOptions},
    {smarts, smiles},
};

/// Two acetaldehydes of one unique molecule and a sodium ion.
fn topology() -> Arc<Topology> {
    Arc::new(
        smiles::read("CC=O.CC=O.[Na+]", &Default::default())
            .unwrap()
            .topology,
    )
}

fn atoms(top: &Arc<Topology>, mask: u32) -> AtomSelection {
    AtomSelection::from_atoms(
        Arc::clone(top),
        top.atom_ids()
            .enumerate()
            .filter(|(index, _)| mask & (1 << index) != 0)
            .map(|(_, id)| id),
    )
    .unwrap()
}

fn bonds(top: &Arc<Topology>, mask: u32) -> BondSelection {
    BondSelection::from_bonds(
        Arc::clone(top),
        top.bond_ids()
            .enumerate()
            .filter(|(index, _)| mask & (1 << index) != 0)
            .map(|(_, id)| id),
    )
    .unwrap()
}

#[test]
fn set_algebra_matches_independent_bitset_oracle() {
    let top = topology();
    // Exhaust all subsets of four atoms/bonds, including overlapping and
    // disjoint sets, empty operands, and atoms of several molecules.
    for left in 0..16 {
        let a = atoms(&top, left);
        let ba = bonds(&top, left);
        assert_eq!(a.complement(), atoms(&top, 0x7f ^ left));
        assert_eq!(ba.complement(), bonds(&top, 0xf ^ left));
        assert_eq!(a.len(), left.count_ones() as usize);
        assert_eq!(ba.len(), left.count_ones() as usize);
        for right in 0..16 {
            let b = atoms(&top, right);
            let bb = bonds(&top, right);
            assert_eq!(a.union(&b).unwrap(), atoms(&top, left | right));
            assert_eq!(a.intersection(&b).unwrap(), atoms(&top, left & right));
            assert_eq!(a.difference(&b).unwrap(), atoms(&top, left & !right));
            assert_eq!(
                a.symmetric_difference(&b).unwrap(),
                atoms(&top, left ^ right)
            );
            assert_eq!(a.is_subset(&b).unwrap(), left & !right == 0);
            assert_eq!(a.is_disjoint(&b).unwrap(), left & right == 0);
            assert_eq!(ba.union(&bb).unwrap(), bonds(&top, left | right));
            assert_eq!(ba.intersection(&bb).unwrap(), bonds(&top, left & right));
            assert_eq!(ba.difference(&bb).unwrap(), bonds(&top, left & !right));
            assert_eq!(
                ba.symmetric_difference(&bb).unwrap(),
                bonds(&top, left ^ right)
            );
            assert_eq!(ba.is_subset(&bb).unwrap(), left & !right == 0);
            assert_eq!(ba.is_disjoint(&bb).unwrap(), left & right == 0);
        }
    }
}

#[test]
fn construction_and_click_mutations_validate_sort_and_deduplicate() {
    let top = topology();
    let a = top.atom_ids().collect::<Vec<_>>();
    let b = top.bond_ids().collect::<Vec<_>>();
    let mut selected = AtomSelection::empty(Arc::clone(&top));
    let mut selected_bonds = BondSelection::empty(Arc::clone(&top));
    assert!(selected.is_empty());
    assert!(selected_bonds.is_empty());
    for index in [2, 0, 1] {
        assert!(selected.insert(a[index]).unwrap());
        assert!(!selected.insert(a[index]).unwrap());
        assert!(selected_bonds.insert(b[index]).unwrap());
        assert!(!selected_bonds.insert(b[index]).unwrap());
    }
    assert_eq!(selected.indices(), &a[..3]);
    assert_eq!(selected_bonds.indices(), &b[..3]);
    assert_eq!(selected_bonds.len(), 3);
    assert_eq!(
        BondSelection::from_bonds(Arc::clone(&top), [b[2], b[0], b[1], b[2]]).unwrap(),
        selected_bonds
    );
    assert_eq!(
        AtomSelection::from_atoms(Arc::clone(&top), [a[2], a[0], a[1], a[2]]).unwrap(),
        selected
    );
    assert!(selected.remove(a[1]).unwrap());
    assert!(!selected.remove(a[1]).unwrap());
    assert!(selected.toggle(a[1]).unwrap());
    assert!(!selected.toggle(a[1]).unwrap());
    assert!(selected_bonds.remove(b[1]).unwrap());
    assert!(!selected_bonds.remove(b[1]).unwrap());
    assert!(selected_bonds.toggle(b[1]).unwrap());
    assert!(!selected_bonds.toggle(b[1]).unwrap());
    for (index, id) in a.iter().enumerate() {
        assert_eq!(selected.contains(*id), index == 0 || index == 2);
    }
    for (index, id) in b.iter().enumerate() {
        assert_eq!(selected_bonds.contains(*id), index == 0 || index == 2);
    }
    let invalid_atom = AtomIndex::new(u32::MAX);
    let invalid_bond = BondIndex::new(u32::MAX);
    let before = selected.clone();
    let bonds_before = selected_bonds.clone();
    assert_eq!(
        edit_result(selected.insert(invalid_atom)),
        Err(selection_failure(EditErrorKind::MissingAtom(invalid_atom)))
    );
    assert_eq!(
        edit_result(selected.remove(invalid_atom)),
        Err(selection_failure(EditErrorKind::MissingAtom(invalid_atom)))
    );
    assert_eq!(
        edit_result(selected.toggle(invalid_atom)),
        Err(selection_failure(EditErrorKind::MissingAtom(invalid_atom)))
    );
    assert_eq!(
        edit_result(selected_bonds.insert(invalid_bond)),
        Err(selection_failure(EditErrorKind::MissingBond(invalid_bond)))
    );
    assert_eq!(
        edit_result(selected_bonds.remove(invalid_bond)),
        Err(selection_failure(EditErrorKind::MissingBond(invalid_bond)))
    );
    assert_eq!(
        edit_result(selected_bonds.toggle(invalid_bond)),
        Err(selection_failure(EditErrorKind::MissingBond(invalid_bond)))
    );
    assert_eq!(selected, before);
    assert_eq!(selected_bonds, bonds_before);
    assert!(!selected.contains(invalid_atom));
    assert!(!selected_bonds.contains(invalid_bond));
    assert_eq!(
        edit_result(BondSelection::from_bonds(
            Arc::clone(&top),
            [b[0], invalid_bond]
        )),
        Err(selection_failure(EditErrorKind::MissingBond(invalid_bond)))
    );
    assert_eq!(
        edit_result(BondSelection::from_bonds(
            Arc::clone(&top),
            [BondIndex::new(4)]
        )),
        Err(selection_failure(EditErrorKind::MissingBond(
            BondIndex::new(4)
        )))
    );
    assert_eq!(
        edit_result(AtomSelection::from_atoms(
            Arc::clone(&top),
            [AtomIndex::new(7)]
        )),
        Err(selection_failure(EditErrorKind::MissingAtom(
            AtomIndex::new(7)
        )))
    );
    selected.clear();
    selected_bonds.clear();
    assert_eq!(selected, AtomSelection::empty(Arc::clone(&top)));
    assert_eq!(selected_bonds, BondSelection::empty(Arc::clone(&top)));
    assert!(Arc::ptr_eq(&selected.shared_topology(), &top));
    assert!(Arc::ptr_eq(&selected_bonds.shared_topology(), &top));
    assert!(std::ptr::eq(selected_bonds.topology(), top.as_ref()));
}

#[test]
fn distinct_layouts_are_rejected_even_when_empty_and_content_equal() {
    let top = topology();
    let other = topology();
    assert_eq!(top, other);
    assert!(!top.shares_layout(&other));
    for selected in [
        AtomSelection::empty(Arc::clone(&top)),
        AtomSelection::all(Arc::clone(&top)),
    ] {
        let foreign = AtomSelection::empty(Arc::clone(&other));
        assert_ne!(selected, foreign);
        for result in [
            selected.union(&foreign),
            selected.intersection(&foreign),
            selected.difference(&foreign),
            selected.symmetric_difference(&foreign),
        ] {
            assert_eq!(
                edit_result(result),
                Err(selection_failure(EditErrorKind::TopologyMismatch(
                    TopologyMismatch::Selection
                )))
            );
        }
        assert_eq!(
            edit_result(selected.is_subset(&foreign)),
            Err(selection_failure(EditErrorKind::TopologyMismatch(
                TopologyMismatch::Selection
            )))
        );
        assert_eq!(
            edit_result(selected.is_disjoint(&foreign)),
            Err(selection_failure(EditErrorKind::TopologyMismatch(
                TopologyMismatch::Selection
            )))
        );
    }
    for selected in [
        BondSelection::empty(Arc::clone(&top)),
        BondSelection::all(Arc::clone(&top)),
    ] {
        let foreign = BondSelection::empty(Arc::clone(&other));
        assert_ne!(selected, foreign);
        for result in [
            selected.union(&foreign),
            selected.intersection(&foreign),
            selected.difference(&foreign),
            selected.symmetric_difference(&foreign),
        ] {
            assert_eq!(
                edit_result(result),
                Err(selection_failure(EditErrorKind::TopologyMismatch(
                    TopologyMismatch::Selection
                )))
            );
        }
        assert_eq!(
            edit_result(selected.is_subset(&foreign)),
            Err(selection_failure(EditErrorKind::TopologyMismatch(
                TopologyMismatch::Selection
            )))
        );
        assert_eq!(
            edit_result(selected.is_disjoint(&foreign)),
            Err(selection_failure(EditErrorKind::TopologyMismatch(
                TopologyMismatch::Selection
            )))
        );
        assert_eq!(
            edit_result(selected.ensure_compatible(&other)),
            Err(selection_failure(EditErrorKind::TopologyMismatch(
                TopologyMismatch::Selection
            )))
        );
    }
}

#[test]
fn bond_endpoint_rules_keep_molecules_distinct_and_cover_boundary_edges() {
    let top = topology();
    // Only the first molecule: C-C selected, O unselected.
    let selected = atoms(&top, 0b11);
    assert_eq!(
        selected.to_bonds(BondSelectionMode::Internal),
        bonds(&top, 0b1)
    );
    assert_eq!(
        selected.to_bonds(BondSelectionMode::Incident),
        bonds(&top, 0b11)
    );
    assert_eq!(
        selected.to_bonds(BondSelectionMode::Boundary),
        bonds(&top, 0b10)
    );
    assert_eq!(bonds(&top, 0b1010).to_atoms(), atoms(&top, 0b110110));
    assert_eq!(
        BondSelection::all(Arc::clone(&top)).to_atoms(),
        atoms(&top, 0b111111)
    );
    assert_eq!(
        BondSelection::empty(Arc::clone(&top)).to_atoms(),
        AtomSelection::empty(Arc::clone(&top))
    );
    for mode in [
        BondSelectionMode::Internal,
        BondSelectionMode::Incident,
        BondSelectionMode::Boundary,
    ] {
        assert_eq!(
            AtomSelection::empty(Arc::clone(&top)).to_bonds(mode),
            BondSelection::empty(Arc::clone(&top))
        );
    }
    assert_eq!(
        AtomSelection::all(Arc::clone(&top)).to_bonds(BondSelectionMode::Internal),
        BondSelection::all(Arc::clone(&top))
    );
    assert!(AtomSelection::all(Arc::clone(&top))
        .to_bonds(BondSelectionMode::Boundary)
        .is_empty());
    let molecule = top.molecule_of(AtomIndex::new(3)).unwrap().index();
    assert_eq!(
        BondSelection::for_molecules(Arc::clone(&top), [molecule, molecule]).unwrap(),
        bonds(&top, 0b1100)
    );
    // The molecules of the second molecule's unique molecule hold every bond.
    let unique = top.unique_molecules();
    let class = unique.class_of(molecule).unwrap();
    let members = unique.classes()[class]
        .members()
        .iter()
        .map(|member| member.molecule());
    assert_eq!(
        BondSelection::for_molecules(Arc::clone(&top), members).unwrap(),
        BondSelection::all(Arc::clone(&top))
    );
    assert_eq!(
        edit_result(BondSelection::for_molecules(Arc::clone(&top), [usize::MAX])),
        Err(selection_failure(EditErrorKind::MissingMolecule(
            usize::MAX
        )))
    );
}

#[test]
fn bond_to_atom_round_trip_may_add_unselected_ring_bonds() {
    let top = Arc::new(smiles::read("C1CC1", &Default::default()).unwrap().topology);
    let selected = BondSelection::from_bonds(Arc::clone(&top), top.bond_ids().take(2)).unwrap();
    assert_eq!(selected.len(), 2);
    assert_eq!(selected.to_atoms().len(), 3);
    assert_eq!(
        selected
            .to_atoms()
            .to_bonds(BondSelectionMode::Internal)
            .len(),
        3
    );
    let isolated = Arc::new(
        smiles::read("[Na+].[Cl-]", &Default::default())
            .unwrap()
            .topology,
    );
    assert!(BondSelection::all(Arc::clone(&isolated)).is_empty());
    assert!(BondSelection::all(Arc::clone(&isolated))
        .complement()
        .is_empty());
    assert!(AtomSelection::all(Arc::clone(&isolated))
        .to_bonds(BondSelectionMode::Incident)
        .is_empty());
}

#[test]
fn predicates_and_graph_expansion_respect_membership_and_molecule_boundaries() {
    let top = topology();
    let first =
        |topology: &Topology, atom: AtomIndex| topology.molecule_of(atom).unwrap().index() == 0;
    let oxygen = AtomSelection::from_predicate(Arc::clone(&top), |_, _, atom| {
        atom.element().symbol() == "O"
    });
    assert_eq!(oxygen, atoms(&top, 0b100100));
    assert_eq!(
        oxygen.filter(|topology, atom, _| first(topology, atom)),
        atoms(&top, 0b100)
    );
    let doubles = BondSelection::from_predicate(Arc::clone(&top), |_, _, bond| {
        bond.order() == BondOrder::Double
    });
    assert_eq!(doubles, bonds(&top, 0b1010));
    assert_eq!(
        doubles.filter(|topology, _, bond| first(topology, bond.a())),
        bonds(&top, 0b10)
    );
    assert_eq!(atoms(&top, 1).expand_bonded(0), atoms(&top, 1));
    assert_eq!(atoms(&top, 1).expand_bonded(1), atoms(&top, 0b11));
    assert_eq!(atoms(&top, 1).expand_bonded(2), atoms(&top, 0b111));
    assert_eq!(atoms(&top, 1).expand_bonded(usize::MAX), atoms(&top, 0b111));
    assert_eq!(
        atoms(&top, 0b1000000).expand_bonded(usize::MAX),
        atoms(&top, 0b1000000)
    );
    assert_eq!(
        atoms(&top, 0b1000001).expand_to_molecules(),
        atoms(&top, 0b1000111)
    );
    let empty = AtomSelection::empty(Arc::clone(&top));
    assert_eq!(empty.expand_bonded(usize::MAX), empty);
    assert_eq!(empty.expand_to_molecules(), empty);
    assert_eq!(
        empty.filter(|_, _, _| panic!("empty predicate must not run")),
        empty
    );
    assert_eq!(
        BondSelection::empty(Arc::clone(&top))
            .filter(|_, _, _| panic!("empty predicate must not run")),
        BondSelection::empty(Arc::clone(&top))
    );
}

#[test]
fn topology_query_match_conversion_checks_provenance_before_selecting() {
    let top = topology();
    let perception = Perception::of(&top).unwrap();
    let query = smarts::parse_str("[#6]=[#8]", Default::default()).unwrap();
    let matches = PreparedTopologyTarget::new(&top, &perception)
        .unwrap()
        .all(&query, SubstructureMatchOptions::default())
        .unwrap();
    assert_eq!(
        kekule_chem::substructure::selection_of_topology_matches(Arc::clone(&top), &matches)
            .unwrap(),
        atoms(&top, 0b110110)
    );
    assert_eq!(
        kekule_chem::substructure::selection_of_topology_matches(Arc::clone(&top), &[]).unwrap(),
        AtomSelection::empty(Arc::clone(&top))
    );
    let foreign = topology();
    assert_eq!(
        edit_result(kekule_chem::substructure::selection_of_topology_matches(
            Arc::clone(&foreign),
            &matches
        )),
        Err(selection_failure(EditErrorKind::TopologyMismatch(
            TopologyMismatch::Selection
        )))
    );
}

#[test]
fn all_selects_every_atom_across_copies_of_a_unique_molecule_and_binds_the_layout() {
    let topology = Arc::new(smiles::read("CO.CO", &Default::default()).unwrap().topology);
    assert_eq!(topology.unique_molecules().len(), 1);
    let all = AtomSelection::all(Arc::clone(&topology));
    assert_eq!(
        all.indices()
            .iter()
            .map(|id| id.index())
            .collect::<Vec<_>>(),
        [0, 1, 2, 3]
    );
    assert_eq!(
        all,
        AtomSelection::from_atoms(Arc::clone(&topology), topology.atom_ids()).unwrap()
    );
    assert!(std::ptr::eq(all.topology(), topology.as_ref()));
    assert!(all.ensure_compatible(&topology).is_ok());
    let independent = Arc::new(smiles::read("CO.CO", &Default::default()).unwrap().topology);
    assert_eq!(topology, independent);
    assert!(!topology.shares_layout(&independent));
    assert!(all.ensure_compatible(&independent).is_err());
}

fn carbons(count: usize) -> Arc<Topology> {
    let mut editor = TopologyEditor::new();
    for _ in 0..count {
        editor.add_atom(Atom::new(Element::C)).unwrap();
    }
    Arc::new(editor.finish().unwrap().0)
}

fn indices(raw: &[u32]) -> Vec<AtomIndex> {
    raw.iter().copied().map(AtomIndex::new).collect()
}

#[test]
fn indices_masks_and_ranges_round_trip() {
    for count in [1, 63, 64, 65, 128, 130] {
        let top = carbons(count);
        // Every third atom, plus a full word and a run across a word boundary.
        let raw = (0..count as u32)
            .filter(|index| index % 3 == 0 || (64..128).contains(index) || (60..70).contains(index))
            .collect::<Vec<_>>();
        let expected = AtomSelection::from_atoms(
            Arc::clone(&top),
            top.atom_ids()
                .filter(|atom| raw.contains(&(atom.index() as u32))),
        )
        .unwrap();
        let sorted = AtomSelection::from_sorted_indices(Arc::clone(&top), indices(&raw)).unwrap();
        assert_eq!(sorted, expected);
        let mask = sorted.to_mask();
        assert_eq!(mask.len(), count.div_ceil(64));
        let masked = AtomSelection::from_mask(Arc::clone(&top), &mask).unwrap();
        assert_eq!(masked, expected);
        assert!(Arc::ptr_eq(&masked.shared_topology(), &top));
        let mut reversed = indices(&raw);
        reversed.reverse();
        reversed.extend(indices(&raw));
        assert_eq!(
            AtomSelection::from_atoms(Arc::clone(&top), reversed).unwrap(),
            expected
        );
        let from_ranges = sorted
            .ranges()
            .flat_map(|range| range.map(|index| index as u32))
            .collect::<Vec<_>>();
        assert_eq!(from_ranges, raw);
        assert!(sorted
            .ranges()
            .zip(sorted.ranges().skip(1))
            .all(|(a, b)| a.end < b.start));
        assert!(AtomSelection::all(Arc::clone(&top))
            .ranges()
            .eq(std::iter::once(0..count)));
        assert_eq!(
            AtomSelection::from_mask(
                Arc::clone(&top),
                &AtomSelection::all(Arc::clone(&top)).to_mask()
            )
            .unwrap(),
            AtomSelection::all(Arc::clone(&top))
        );
    }
    let top = carbons(130);
    let selection =
        AtomSelection::from_sorted_indices(Arc::clone(&top), indices(&[1, 2, 3, 7, 64, 65, 129]))
            .unwrap();
    assert_eq!(
        selection.ranges().collect::<Vec<_>>(),
        [1..4, 7..8, 64..66, 129..130]
    );
    assert_eq!(selection.to_mask(), [0b1000_1110, 0b11, 1 << 1]);
}

#[test]
fn index_and_mask_constructors_refuse_invalid_input() {
    let top = carbons(130);
    assert_eq!(
        edit_result(AtomSelection::from_sorted_indices(
            Arc::clone(&top),
            indices(&[1, 5, 5, 9])
        )),
        Err(selection_failure(EditErrorKind::UnsortedAtom(
            AtomIndex::new(5)
        )))
    );
    assert_eq!(
        edit_result(AtomSelection::from_sorted_indices(
            Arc::clone(&top),
            indices(&[1, 9, 4, 200])
        )),
        Err(selection_failure(EditErrorKind::UnsortedAtom(
            AtomIndex::new(4)
        )))
    );
    assert_eq!(
        edit_result(AtomSelection::from_sorted_indices(
            Arc::clone(&top),
            indices(&[1, 129, 130, 500])
        )),
        Err(selection_failure(EditErrorKind::MissingAtom(
            AtomIndex::new(130)
        )))
    );
    assert_eq!(
        edit_result(AtomSelection::from_atoms(
            Arc::clone(&top),
            indices(&[500, 1])
        )),
        Err(selection_failure(EditErrorKind::MissingAtom(
            AtomIndex::new(500)
        )))
    );
    assert_eq!(
        edit_result(AtomSelection::from_mask(Arc::clone(&top), &[0, 0])),
        Err(selection_failure(EditErrorKind::AtomMaskLength {
            expected: 3,
            actual: 2
        }))
    );
    assert_eq!(
        edit_result(AtomSelection::from_mask(Arc::clone(&top), &[0, 0, 0, 0])),
        Err(selection_failure(EditErrorKind::AtomMaskLength {
            expected: 3,
            actual: 4
        }))
    );
    assert_eq!(
        edit_result(AtomSelection::from_mask(Arc::clone(&top), &[0, 0, 0b1010])),
        Err(selection_failure(EditErrorKind::MissingAtom(
            AtomIndex::new(131)
        )))
    );
    assert_eq!(
        edit_result(AtomSelection::from_mask(
            Arc::clone(&top),
            &[0, 0, u64::MAX]
        )),
        Err(selection_failure(EditErrorKind::MissingAtom(
            AtomIndex::new(130)
        )))
    );
}
