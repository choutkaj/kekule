use crate::support::{edit_result, selection_failure};
use kekule_core::diagnostics::{EditErrorKind, TopologyMismatch};
use kekule_core::topology::ResidueLabels;
use std::sync::Arc;

use kekule_chem::smiles;
use kekule_core::units::Length;
use kekule_core::{
    molecule::Element,
    topology::{AtomIndex, AtomSelection, ResidueClass, Topology},
};
use kekule_io::mmcif;

/// Three ethanes. Chain L holds two residues that each cross molecules;
/// atom 4 has no hierarchy; chain M, with the same author identifier as L,
/// holds atom 5 in a residue of its own.
fn topology() -> Arc<Topology> {
    let source = smiles::read("CC.CC.CC").unwrap();
    let atoms = source.atom_indices().collect::<Vec<_>>();
    let mut editor = source.edit();
    let chain = editor.add_chain("L", Some("A".into())).unwrap();
    let first = editor
        .add_residue(
            chain,
            ResidueLabels::new("GLY")
                .with_label_seq_id(1)
                .with_author_seq_id("7"),
        )
        .unwrap();
    let second = editor
        .add_residue(
            chain,
            ResidueLabels::new("ALA")
                .with_label_seq_id(2)
                .with_author_seq_id("7")
                .with_insertion_code("B"),
        )
        .unwrap();
    // One author chain identifier can describe multiple label chains.
    let other = editor.add_chain("M", Some("A".into())).unwrap();
    let ligand = editor
        .add_residue(
            other,
            ResidueLabels::new("LIG")
                .with_label_seq_id(1)
                .with_author_seq_id("1"),
        )
        .unwrap();
    // Each residue of chain L crosses molecules.
    for (index, residue, label, author) in [
        (0, first, "CA", "alpha"),
        (2, first, "N", "nitrogen"),
        (1, second, "CA", "alpha"),
        (3, second, "CA", "other"),
        (5, ligand, "C1", "C1"),
    ] {
        editor
            .set_atom_residue(atoms[index], Some(residue))
            .unwrap();
        editor
            .set_label_atom_name(atoms[index], Some(label))
            .unwrap();
        editor
            .set_author_atom_name(atoms[index], Some(author))
            .unwrap();
    }
    Arc::new(editor.finish().unwrap().0)
}

fn ids(top: &Topology) -> Vec<AtomIndex> {
    top.atom_indices().collect()
}

#[test]
fn set_operations_preserve_atom_order_and_exact_layout() {
    let top = topology();
    let ids = ids(&top);
    let a = AtomSelection::from_atoms(Arc::clone(&top), [ids[4], ids[2], ids[0], ids[2]]).unwrap();
    let b = AtomSelection::from_atoms(Arc::clone(&top), [ids[5], ids[2], ids[1]]).unwrap();
    assert_eq!(
        a.union(&b).unwrap().indices(),
        &[ids[0], ids[1], ids[2], ids[4], ids[5]]
    );
    assert_eq!(a.intersection(&b).unwrap().indices(), &[ids[2]]);
    assert_eq!(a.difference(&b).unwrap().indices(), &[ids[0], ids[4]]);
    let empty = AtomSelection::from_atoms(Arc::clone(&top), []).unwrap();
    assert_eq!(a.union(&empty).unwrap(), a);
    assert_eq!(empty.union(&a).unwrap(), a);
    assert_eq!(a.intersection(&empty).unwrap(), empty);
    assert_eq!(a.difference(&a).unwrap(), empty);
    assert_eq!(empty.difference(&a).unwrap(), empty);
    assert_eq!(a.len(), 3);
    let other = AtomSelection::all(Arc::clone(&topology()));
    assert_eq!(
        edit_result(a.union(&other)),
        Err(selection_failure(EditErrorKind::TopologyMismatch(
            TopologyMismatch::Selection
        )))
    );
    assert_eq!(
        edit_result(empty.intersection(&other)),
        Err(selection_failure(EditErrorKind::TopologyMismatch(
            TopologyMismatch::Selection
        )))
    );
    assert_eq!(
        edit_result(a.difference(&other)),
        Err(selection_failure(EditErrorKind::TopologyMismatch(
            TopologyMismatch::Selection
        )))
    );
}

#[test]
fn residue_expansion_crosses_molecules_and_preserves_unassigned_atoms() {
    let top = topology();
    let ids = ids(&top);
    let selected = AtomSelection::from_atoms(Arc::clone(&top), [ids[0], ids[4]]).unwrap();
    let expanded = selected.expand_to_residues();
    assert_eq!(expanded.indices(), [ids[0], ids[2], ids[4]]);
    assert_eq!(expanded.expand_to_residues(), expanded);
    assert!(std::ptr::eq(expanded.topology(), top.as_ref()));
    let empty = AtomSelection::from_atoms(Arc::clone(&top), []).unwrap();
    assert_eq!(empty.expand_to_residues(), empty);
    let bare = AtomSelection::from_atoms(Arc::clone(&top), [ids[4]]).unwrap();
    assert_eq!(bare.expand_to_residues(), bare);
    let ligand = AtomSelection::from_atoms(Arc::clone(&top), [ids[5]]).unwrap();
    assert_eq!(ligand.expand_to_residues(), ligand);
}

#[test]
fn chain_expansion_crosses_residues_and_molecules_but_retains_unassigned_atoms() {
    let top = topology();
    let ids = ids(&top);
    let selected = AtomSelection::from_atoms(Arc::clone(&top), [ids[0], ids[4]]).unwrap();
    let expanded = selected.expand_to_chains();
    assert_eq!(expanded.indices(), &ids[..5]);
    assert_eq!(expanded.expand_to_chains(), expanded);
    assert!(Arc::ptr_eq(&expanded.shared_topology(), &top));
    let bare = AtomSelection::from_atoms(Arc::clone(&top), [ids[4]]).unwrap();
    assert_eq!(bare.expand_to_chains(), bare);
    let ligand = AtomSelection::from_atoms(Arc::clone(&top), [ids[5]]).unwrap();
    assert_eq!(ligand.expand_to_chains(), ligand);
    let empty = AtomSelection::empty(Arc::clone(&top));
    assert_eq!(empty.expand_to_chains(), empty);
}

#[test]
fn lookup_respects_identifier_namespace_scope_insertion_and_ambiguity() {
    let top = topology();
    let chain = top.chain_by_label_id("L").unwrap();
    assert!(matches!(
        top.chain_by_author_id("A")
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::Ambiguous { matches: 2, .. })
    ));
    assert_eq!(
        top.chain_by_author_id("A").unwrap_err().to_string(),
        "2 chains match author ID \"A\", as a protein and the ligands and waters beside it \
         can share one. Find the chain by its label ID instead."
    );
    assert!(matches!(
        top.chain_by_author_id("L")
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::NotFound(_))
    ));
    let first = chain.residue_by_author_id("7", None).unwrap();
    let second = chain.residue_by_author_id("7", Some("B")).unwrap();
    assert_eq!(first.index(), chain.residue_by_label_id(1).unwrap().index());
    assert_eq!(
        second.index(),
        chain.residue_by_label_id(2).unwrap().index()
    );
    assert_eq!(
        top.residue_by_author_id("A", "7", None).unwrap().index(),
        first.index()
    );
    assert!(matches!(
        chain
            .residue_by_author_id("7", Some("C"))
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::NotFound(_))
    ));
    let ids = ids(&top);
    assert_eq!(first.atom_by_label_name("CA").unwrap(), ids[0]);
    assert_eq!(first.atom_by_author_name("alpha").unwrap(), ids[0]);
    assert!(matches!(
        first
            .atom_by_author_name("CA")
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::NotFound(_))
    ));
    assert!(matches!(
        second
            .atom_by_label_name("CA")
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::Ambiguous { matches: 2, .. })
    ));
    // Label and author names are separate namespaces.
    let ca =
        top.select_atoms(|atom, _| matches!(top.label_atom_name(atom), Some("CA" | "missing")));
    assert_eq!(ca.indices(), [ids[0], ids[1], ids[3]]);
    let authors = top.select_atoms(|atom, _| top.author_atom_name(atom) == Some("alpha"));
    assert_eq!(authors.indices(), [ids[0], ids[1]]);
    assert!(top
        .select_atoms(|atom, _| top.author_atom_name(atom) == Some("CA"))
        .is_empty());
    // The residue classes are derived from the component names.
    let amino = top.select_residues(|residue| residue.class() == ResidueClass::AminoAcid);
    assert_eq!(amino.indices(), [ids[0], ids[1], ids[2], ids[3]]);
    assert_eq!(ca.intersection(&amino).unwrap(), ca);
}

#[test]
fn duplicate_residue_addresses_and_label_chains_are_not_silently_resolved() {
    let top = topology();
    let chain = top.chain_by_label_id("L").unwrap().index();
    let unassigned = AtomIndex::new(4);
    let mut editor = Arc::try_unwrap(top).unwrap().into_editor();
    let duplicate = editor
        .add_residue(
            chain,
            ResidueLabels::new("ALA")
                .with_label_seq_id(1)
                .with_author_seq_id("7"),
        )
        .unwrap();
    editor
        .set_atom_residue(unassigned, Some(duplicate))
        .unwrap();
    // A second label chain L, kept by a residue with an atom of its own.
    let mut source = smiles::read("C").unwrap().edit();
    let other = source.add_chain("L", None).unwrap();
    let residue = source.add_residue(other, "UNL").unwrap();
    source
        .set_atom_residue(AtomIndex::new(0), Some(residue))
        .unwrap();
    editor.append(&source.finish().unwrap().0).unwrap();
    let (top, map) = editor.finish().unwrap();
    let chain = map.chain(chain).unwrap();
    assert!(matches!(
        top.chain_by_label_id("L")
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::Ambiguous { .. })
    ));
    assert!(matches!(
        top.chain(chain)
            .unwrap()
            .residue_by_label_id(1)
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::Ambiguous { .. })
    ));
    assert!(matches!(
        top.residue_by_author_id("A", "7", None)
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::Ambiguous { .. })
    ));
}

#[test]
fn original_1ake_pocket_uses_checked_composition_and_retains_source_associations() {
    let structure = mmcif::parse(include_str!(
        "../../../kekule/tests/fixtures/mmcif/1AKE.cif"
    ))
    .unwrap()
    .interpret()
    .unwrap()
    .into_structure();
    let top = structure.shared_topology();
    let residue = top.residue_by_author_id("A", "215", None).unwrap();
    assert_eq!(residue.name(), "AP5");
    let ligand = top.select_residues(|candidate| candidate.index() == residue.index());
    assert_eq!(ligand.len(), 57);
    let hydrogen = top.select_atoms(|_, atom| atom.element() == Element::from_symbol("H").unwrap());
    let candidates = AtomSelection::all(Arc::clone(&top))
        .difference(&hydrogen)
        .unwrap();
    let nearby = kekule_core::structure::measure::within(
        &structure,
        &candidates,
        &ligand,
        Length::from_angstrom(5.0),
    )
    .unwrap();
    let selected = nearby.expand_to_residues();
    let pocket = structure.subset(&selected).unwrap();
    assert_eq!(pocket.atom_count(), 428);
    assert_eq!(pocket.topology().residues().count(), 69);
    for (&source, target) in selected
        .indices()
        .iter()
        .zip(pocket.topology().atom_indices())
    {
        assert_eq!(
            structure.position(source).unwrap(),
            pocket.position(target).unwrap()
        );
        assert_eq!(
            structure
                .topology()
                .residue_of(source)
                .unwrap()
                .author_seq_id(),
            pocket
                .topology()
                .residue_of(target)
                .unwrap()
                .author_seq_id()
        );
    }
}
