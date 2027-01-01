//! Classes are derived on request: edits, subsets, and appends rederive them
//! from the chemistry and hierarchy the result holds.

use std::sync::Arc;

use kekule_core::molecule::{Atom, Element};
use kekule_core::properties::PropertyValue;
use kekule_core::topology::{
    AtomIndex, AtomSelection, MoleculeClass, ResidueClass, Topology, TopologyEditor,
};

/// The topology of the complete `molecules`, as a whole-molecule subset.
fn molecule_subset(
    source: &Arc<Topology>,
    molecules: impl IntoIterator<Item = usize>,
) -> Result<Topology, Box<dyn std::error::Error>> {
    let molecules = molecules.into_iter().collect::<Vec<_>>();
    let selection = source.select_molecules(|molecule| molecules.contains(&molecule.index()));
    Ok(source.subset(&selection)?.0)
}

/// The topology of every molecule except `molecules`.
fn molecule_complement(
    source: &Arc<Topology>,
    molecules: impl IntoIterator<Item = usize>,
) -> Result<Topology, Box<dyn std::error::Error>> {
    let molecules = molecules.into_iter().collect::<Vec<_>>();
    let selection = source.select_molecules(|molecule| !molecules.contains(&molecule.index()));
    Ok(source.subset(&selection)?.0)
}

fn atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).unwrap())
}

fn classes(topology: &Topology) -> Vec<MoleculeClass> {
    topology.molecules().map(|m| m.class()).collect()
}

#[test]
fn deleting_a_chain_removes_its_residues_and_new_hierarchy_derives_classes_afresh() {
    let mut editor = TopologyEditor::new();
    let carbon = editor.add_atom(atom("C")).unwrap();
    let chain = editor.add_chain("OLD", None).unwrap();
    let residue = editor.add_residue(chain, "UNL").unwrap();
    editor.set_atom_residue(carbon, Some(residue)).unwrap();
    let (source, ids) = editor.finish().unwrap();
    let source = Arc::new(source);
    let carbon = ids.atom(carbon).unwrap();
    let residue = source.residues().next().unwrap().index();

    let mut editor = source.edit();
    let chain = editor.chain_indices().next().unwrap();
    editor.remove_chain(chain).unwrap();
    editor.validate().unwrap();
    let (removed, _) = editor.finish().unwrap();
    assert_eq!(removed.residues().count(), 0);
    assert_eq!(removed.chains().count(), 0);
    let mut editor = removed.into_editor();
    let chain = editor.add_chain("NEW", None).unwrap();
    let reused = editor.add_residue(chain, "UNL").unwrap();
    editor.set_atom_residue(carbon, Some(reused)).unwrap();
    let (result, _) = editor.finish().unwrap();
    let reused = result.residues().next().unwrap();
    assert_eq!(reused.index(), residue);
    assert_eq!(reused.chain().label_id(), "NEW");
    assert_eq!(reused.class(), ResidueClass::Other);
    assert_eq!(classes(&result), vec![MoleculeClass::SmallMolecule]);
    assert_eq!(source.residues().next().unwrap().chain().label_id(), "OLD");
}

#[test]
fn molecule_filters_reclassify_partial_residues() {
    let mut editor = TopologyEditor::new();
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor.add_residue(chain, "UNL").unwrap();
    let mut atoms = Vec::new();
    for symbol in ["O", "H", "H"] {
        let added = editor.add_atom(atom(symbol)).unwrap();
        editor.set_atom_residue(added, Some(residue)).unwrap();
        atoms.push(added);
    }
    let whole = editor.add_residue(chain, "GLC").unwrap();
    let nitrogen = editor.add_atom(atom("N")).unwrap();
    editor.set_atom_residue(nitrogen, Some(whole)).unwrap();
    let (source, ids) = editor.finish().unwrap();
    let source = Arc::new(source);
    let atoms = atoms
        .into_iter()
        .map(|atom| ids.atom(atom).unwrap())
        .collect::<Vec<_>>();
    let nitrogen = ids.atom(nitrogen).unwrap();
    let molecule = |atom: AtomIndex| source.molecule_of(atom).unwrap().index();
    // Three separate atoms of an explicit water in one residue.
    assert_eq!(
        source.residues().map(|r| r.class()).collect::<Vec<_>>(),
        vec![ResidueClass::Water, ResidueClass::Carbohydrate]
    );
    let retained = molecule_subset(&source, [molecule(atoms[0]), molecule(nitrogen)]).unwrap();
    let removed = molecule_complement(&source, [molecule(atoms[1]), molecule(atoms[2])]).unwrap();
    let (subset, _) = source
        .subset(&AtomSelection::from_atoms(Arc::clone(&source), [atoms[0], nitrogen]).unwrap())
        .unwrap();
    for result in [&retained, &removed, &subset] {
        assert_eq!(
            result.residues().map(|r| r.class()).collect::<Vec<_>>(),
            vec![ResidueClass::Other, ResidueClass::Carbohydrate]
        );
    }
    // The class follows the component identifier.
    let mut editor = retained.edit();
    let whole = editor.residue_indices().nth(1).unwrap();
    editor
        .set_residue_component_ids(whole, Some("UNK".into()), None)
        .unwrap();
    assert_eq!(
        editor
            .finish()
            .unwrap()
            .0
            .residues()
            .nth(1)
            .unwrap()
            .class(),
        ResidueClass::Other
    );
}

fn oxygen() -> Topology {
    let mut editor = TopologyEditor::new();
    editor.add_atom(atom("O")).unwrap();
    editor.finish().unwrap().0
}

/// One carbon atom, in no hierarchy: a small molecule by any evidence.
fn carbon() -> Topology {
    let mut editor = TopologyEditor::new();
    editor.add_atom(atom("C")).unwrap();
    editor.finish().unwrap().0
}

/// Appends an oxygen, in a residue of its own named `component` when one is
/// given, and returns its atom.
fn add_oxygen(editor: &mut TopologyEditor, component: Option<&str>) -> AtomIndex {
    let atom = editor
        .append(&oxygen())
        .unwrap()
        .atom(AtomIndex::new(0))
        .unwrap();
    if let Some(component) = component {
        let chain = editor.add_chain("A", None).unwrap();
        let residue = editor.add_residue(chain, component).unwrap();
        editor.set_atom_residue(atom, Some(residue)).unwrap();
    }
    atom
}

#[test]
fn copies_of_one_unique_molecule_are_classed_by_their_own_evidence() {
    let mut editor = TopologyEditor::new();
    add_oxygen(&mut editor, Some("HOH"));
    add_oxygen(&mut editor, Some("NA"));
    let (result, _) = editor.finish().unwrap();
    assert_eq!(result.unique_molecules().len(), 1);
    assert_eq!(classes(&result), [MoleculeClass::Water, MoleculeClass::Ion]);
    assert_eq!(
        result.residues().map(|r| r.class()).collect::<Vec<_>>(),
        vec![ResidueClass::Water, ResidueClass::Ion]
    );

    // An oxygen in no residue states its hydrogens by valence, so it is
    // water by its atoms alone, as the one named `HOH` is by its name.
    let mut editor = TopologyEditor::new();
    add_oxygen(&mut editor, None);
    add_oxygen(&mut editor, Some("HOH"));
    let (result, _) = editor.finish().unwrap();
    assert_eq!(result.unique_molecules().len(), 1);
    assert_eq!(
        classes(&result),
        [MoleculeClass::Water, MoleculeClass::Water]
    );

    let mut editor = TopologyEditor::new();
    editor.append(&carbon()).unwrap();
    add_oxygen(&mut editor, Some("NA"));
    let (result, _) = editor.finish().unwrap();
    assert_eq!(
        classes(&result),
        [MoleculeClass::SmallMolecule, MoleculeClass::Ion]
    );
}

/// One oxygen in a residue named `HOH`, whose label component is `label`.
fn water_editor(label: &str) -> TopologyEditor {
    let mut editor = TopologyEditor::new();
    let atom = add_oxygen(&mut editor, Some("HOH"));
    let residue = editor.atom_residue(atom).unwrap();
    editor
        .set_residue_component_ids(residue, Some(label.into()), None)
        .unwrap();
    editor
}

fn water(label: &str) -> Topology {
    water_editor(label).finish().unwrap().0
}

fn water_classes(topology: &Topology) -> (MoleculeClass, ResidueClass) {
    (
        topology.molecules().next().unwrap().class(),
        topology.residues().next().unwrap().class(),
    )
}

#[test]
fn resumed_editing_reinfers_changed_component_identity_like_fresh_construction() {
    let source = water("HOH");
    assert_eq!(
        water_classes(&source),
        (MoleculeClass::Water, ResidueClass::Water)
    );
    let residue = source.residues().next().unwrap().index();
    let mut editor = source.into_editor();
    editor
        .set_residue_component_ids(residue, Some("UNK".into()), None)
        .unwrap();
    let (rebuilt, _) = editor.finish().unwrap();
    let fresh = water("UNK");
    assert_eq!(
        water_classes(&rebuilt),
        (MoleculeClass::SmallMolecule, ResidueClass::Other)
    );
    assert_eq!(rebuilt, fresh);
}

#[test]
fn no_op_property_and_append_edits_keep_untouched_classes() {
    let source = Arc::new(water("HOH"));
    assert!(source.edit().finish().unwrap().0.shares_layout(&source));
    let mut editor = source.edit();
    editor
        .properties_mut()
        .owner_mut()
        .insert(String::from("label"), PropertyValue::Int(1))
        .unwrap();
    assert_eq!(
        water_classes(&editor.finish().unwrap().0),
        water_classes(&source)
    );
    let mut editor = source.edit();
    editor.append(&carbon()).unwrap();
    let (appended, _) = editor.finish().unwrap();
    assert_eq!(water_classes(&appended), water_classes(&source));
    assert_eq!(
        appended.molecules().nth(1).unwrap().class(),
        MoleculeClass::SmallMolecule
    );
}

#[test]
fn hierarchy_edits_reinfer_source_molecule_classes_and_preserve_shared_snapshot() {
    let source = Arc::new(carbon());
    let mut editor = source.edit();
    let atom = editor.atom_indices().next().unwrap();
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor.add_residue(chain, "HOH").unwrap();
    editor.set_atom_residue(atom, Some(residue)).unwrap();
    let (result, _) = editor.finish().unwrap();
    assert_eq!(
        water_classes(&result),
        (MoleculeClass::Water, ResidueClass::Water)
    );
    assert_eq!(
        source.molecules().next().unwrap().class(),
        MoleculeClass::SmallMolecule
    );
    assert_eq!(source.chains().len(), 0);
    let mut editor = result.edit();
    let residue = editor.residue_indices().next().unwrap();
    editor
        .set_residue_component_ids(residue, Some("UNK".into()), None)
        .unwrap();
    let renamed = editor.finish().unwrap().0;
    assert_eq!(
        water_classes(&renamed),
        (MoleculeClass::SmallMolecule, ResidueClass::Other)
    );
    assert_eq!(renamed, carbon_in_residue("HOH", "UNK"));
}

/// One carbon in a residue named `name`, whose label component is `label`.
fn carbon_in_residue(name: &str, label: &str) -> Topology {
    let mut editor = TopologyEditor::new();
    let atom = editor
        .append(&carbon())
        .unwrap()
        .atom(AtomIndex::new(0))
        .unwrap();
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor.add_residue(chain, name).unwrap();
    editor.set_atom_residue(atom, Some(residue)).unwrap();
    editor
        .set_residue_component_ids(residue, Some(label.into()), None)
        .unwrap();
    editor.finish().unwrap().0
}

#[test]
fn subsets_keep_classes_derived_from_their_evidence() {
    let source = Arc::new(water("HOH"));
    let (target, _) = source
        .subset(&AtomSelection::all(Arc::clone(&source)))
        .unwrap();
    assert_eq!(
        water_classes(&target),
        (MoleculeClass::Water, ResidueClass::Water)
    );
    let mut editor = target.edit();
    let residue = editor.residue_indices().next().unwrap();
    editor
        .set_residue_component_ids(residue, Some("UNK".into()), None)
        .unwrap();
    assert_eq!(
        water_classes(&editor.finish().unwrap().0),
        (MoleculeClass::SmallMolecule, ResidueClass::Other)
    );
}
