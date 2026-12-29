use std::sync::Arc;

use crate::support::classed_instances;
use kekule::molecule::{Atom, BondOrder, Element, Molecule};
use kekule::topology::TopologyEditor;
use kekule::topology::AtomIndex;
use kekule::properties::{PropertyKey, PropertyValue};
use kekule::topology::{
    edit::{AtomIndex, TopologyEditor},
    AtomSelection, AtomSiteMetadata, ClassAssignment, MoleculeClass, MoleculeInstanceId,
    ResidueClass, Topology,
};

/// The topology of the complete `instances`, as a whole-instance subset.
fn instance_subset(
    source: &Arc<Topology>,
    instances: impl IntoIterator<Item = MoleculeInstanceId>,
) -> Result<Arc<Topology>, Box<dyn std::error::Error>> {
    let selection = AtomSelection::for_instances(Arc::clone(source), instances)?;
    Ok(kekule::topology::Topology::subset(source.clone(), &selection)?.shared_topology())
}

/// The topology of every instance except `instances`.
fn instance_complement(
    source: &Arc<Topology>,
    instances: impl IntoIterator<Item = MoleculeInstanceId>,
) -> Result<Arc<Topology>, Box<dyn std::error::Error>> {
    let selection = AtomSelection::for_instances(Arc::clone(source), instances)?.complement();
    Ok(kekule::topology::Topology::subset(source.clone(), &selection)?.shared_topology())
}

fn atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).unwrap())
}

fn molecule(text: &str) -> Molecule {
    kekule::smiles::to_molecules(text).unwrap().pop().unwrap()
}

fn single_atom(symbol: &str) -> Molecule {
    let mut editor = TopologyEditor::new();
    editor.add_atom(atom(symbol)).unwrap();
    editor.finish().unwrap()
}

fn classes(topology: &Topology) -> Vec<MoleculeClass> {
    topology.instances().map(|m| m.class()).collect()
}

fn split_editor() -> (TopologyEditor, Vec<AtomIndex>) {
    let mut editor = Topology::from_molecule((molecule("CCCC")).clone())
        .unwrap()
        .into_editor();
    let atoms = editor.atom_ids().collect::<Vec<_>>();
    let middle = editor.bond_between(atoms[1], atoms[2]).unwrap().unwrap();
    editor.delete_bond(middle).unwrap();
    editor
        .set_molecule_class(atoms[0], MoleculeClass::Other)
        .unwrap();
    editor
        .set_molecule_class(atoms[3], MoleculeClass::Ion)
        .unwrap();
    (editor, atoms)
}

#[test]
fn component_overrides_survive_chemical_changes_to_unrelated_fragments() {
    for operation in 0..5 {
        let (mut editor, atoms) = split_editor();
        let bond = editor.bond_between(atoms[2], atoms[3]).unwrap().unwrap();
        match operation {
            0 => {
                editor.replace_atom(atoms[2], atom("N")).unwrap();
            }
            1 => {
                editor.set_bond_order(bond, BondOrder::Double).unwrap();
            }
            2 => {
                editor.delete_bond(bond).unwrap();
            }
            3 => {
                editor.delete_atom(atoms[2]).unwrap();
            }
            _ => {
                editor.delete_atom(atoms[3]).unwrap();
            }
        }
        let target = editor.finish().unwrap();
        let result = classes(&target);
        assert_eq!(result[0], MoleculeClass::Other, "operation {operation}");
        assert!(result[1..]
            .iter()
            .all(|class| *class == MoleculeClass::SmallMolecule));
    }
}

#[test]
fn merging_and_rewiring_invalidate_only_touched_components_in_historical_groups() {
    for rewire in [false, true] {
        let (mut editor, atoms) = split_editor();
        let added = editor.add_atom(atom("C")).unwrap();
        editor
            .set_molecule_class(added, MoleculeClass::Water)
            .unwrap();
        if rewire {
            let bond = editor.bond_between(atoms[2], atoms[3]).unwrap().unwrap();
            editor.set_bond_endpoints(bond, atoms[2], added).unwrap();
        } else {
            editor.add_bond(atoms[3], added, BondOrder::Single).unwrap();
        }
        let target = editor.finish().unwrap();
        let result = classes(&target);
        assert_eq!(result[0], MoleculeClass::Other);
        assert_eq!(result.len(), if rewire { 3 } else { 2 });
        assert!(result[1..]
            .iter()
            .all(|class| *class == MoleculeClass::SmallMolecule));
    }

    let mut editor = Topology::from_molecule((molecule("CCCCCC")).clone())
        .unwrap()
        .into_editor();
    let atoms = editor.atom_ids().collect::<Vec<_>>();
    for (left, right) in [(1, 2), (3, 4)] {
        let bond = editor
            .bond_between(atoms[left], atoms[right])
            .unwrap()
            .unwrap();
        editor.delete_bond(bond).unwrap();
    }
    for (index, class) in [
        (0, MoleculeClass::Other),
        (2, MoleculeClass::Ion),
        (4, MoleculeClass::Water),
    ] {
        editor.set_molecule_class(atoms[index], class).unwrap();
    }
    editor
        .add_bond(atoms[3], atoms[4], BondOrder::Single)
        .unwrap();
    assert_eq!(
        classes(&editor.finish().unwrap()),
        vec![MoleculeClass::Other, MoleculeClass::SmallMolecule]
    );
}

#[test]
fn failed_and_noop_edits_retain_component_override_assignments() {
    let (mut editor, atoms) = split_editor();
    let bond = editor.bond_between(atoms[2], atoms[3]).unwrap().unwrap();
    let previous = editor.atom(atoms[2]).unwrap().clone();
    editor.replace_atom(atoms[2], previous).unwrap();
    editor.set_bond_order(bond, BondOrder::Single).unwrap();
    editor.set_bond_endpoints(bond, atoms[3], atoms[2]).unwrap();
    assert!(editor
        .add_bond(atoms[2], atoms[2], BondOrder::Single)
        .is_err());
    assert!(editor
        .add_bond(atoms[2], atoms[3], BondOrder::Single)
        .is_err());
    assert!(editor.set_bond_endpoints(bond, atoms[2], atoms[2]).is_err());
    assert_eq!(
        classes(&editor.finish().unwrap()),
        vec![MoleculeClass::Other, MoleculeClass::Ion]
    );
}

#[test]
fn published_hierarchy_removal_discards_orphaned_explicit_residue_assignments() {
    let mut editor = TopologyEditor::new();
    let carbon = editor.add_molecule(single_atom("C")).unwrap();
    let atom = carbon.atoms()[&AtomIndex::new(0)];
    let chain = editor.add_chain("OLD", None).unwrap();
    let residue = editor.add_residue(chain, "UNL", None, None, None).unwrap();
    editor
        .add_atom_site(residue, atom, AtomSiteMetadata::default())
        .unwrap();
    editor
        .set_residue_class(residue, ResidueClass::Ion)
        .unwrap();
    let (source, ids) = editor.finish_with_correspondence().unwrap();
    let source = Arc::new(source);
    let (atom, _) = ids.atom(atom).unwrap();
    let residue = source.residues().next().unwrap().id();

    for recoverable in [false, true] {
        let mut editor = source.to_editor();
        let chain = editor.chains().next().unwrap().0;
        editor.delete_chain(chain).unwrap();
        editor.validate().unwrap();
        let removed = if recoverable {
            editor.try_finish().unwrap()
        } else {
            editor.finish().unwrap()
        };
        assert_eq!(removed.residues().count(), 0);
        let mut editor = removed.into_editor();
        let chain = editor.add_chain("NEW", None).unwrap();
        let reused = editor.add_residue(chain, "UNL", None, None, None).unwrap();
        let handle = editor.atom_handle(atom).unwrap();
        editor
            .add_atom_site(reused, handle, AtomSiteMetadata::default())
            .unwrap();
        let result = editor.finish().unwrap();
        let reused = result.residues().next().unwrap();
        assert_eq!(reused.id(), residue);
        assert_eq!(reused.class(), ResidueClass::Other);
        assert_eq!(classes(&result), vec![MoleculeClass::SmallMolecule]);
    }
    assert_eq!(source.residues().next().unwrap().class(), ResidueClass::Ion);
}

#[test]
fn cleared_class_assignments_are_inferred_again_on_rebuild() {
    let mut editor = TopologyEditor::new();
    let oxygen = editor.add_molecule(single_atom("O")).unwrap();
    let atom = oxygen.atoms()[&AtomIndex::new(0)];
    let chain = editor.add_chain("W", None).unwrap();
    let residue = editor.add_residue(chain, "HOH", None, None, None).unwrap();
    editor
        .add_atom_site(residue, atom, AtomSiteMetadata::default())
        .unwrap();
    editor
        .set_residue_class(residue, ResidueClass::Ion)
        .unwrap();
    editor.set_molecule_class(atom, MoleculeClass::Ion).unwrap();
    let explicit = editor.finish().unwrap();
    let residue = explicit.residues().next().unwrap().id();
    assert_eq!(
        explicit.residue(residue).unwrap().class_assignment(),
        ClassAssignment::Explicit(ResidueClass::Ion)
    );
    assert_eq!(
        explicit.instances().next().unwrap().class_assignment(),
        ClassAssignment::Explicit(MoleculeClass::Ion)
    );

    let mut rebuilt = explicit.into_editor();
    let handle = rebuilt.residue_handle(residue).unwrap();
    rebuilt.clear_residue_class(handle).unwrap();
    let oxygen = rebuilt.atom_ids().next().unwrap();
    rebuilt.clear_molecule_class(oxygen).unwrap();
    let inferred = rebuilt.finish().unwrap();
    assert_eq!(
        inferred.residue(residue).unwrap().class_assignment(),
        ClassAssignment::Inferred(ResidueClass::Water)
    );
    assert_eq!(
        inferred.instances().next().unwrap().class_assignment(),
        ClassAssignment::Inferred(MoleculeClass::Water)
    );
}

#[test]
fn instance_filters_reclassify_partial_residues_and_preserve_complete_assignments() {
    for explicit in [false, true] {
        let mut editor = TopologyEditor::new();
        let chain = editor.add_chain("A", None).unwrap();
        let residue = editor.add_residue(chain, "UNL", None, None, None).unwrap();
        let mut handles = Vec::new();
        for symbol in ["O", "H", "H"] {
            let added = editor.add_molecule(single_atom(symbol)).unwrap();
            let atom = added.atoms()[&AtomIndex::new(0)];
            editor
                .add_atom_site(residue, atom, AtomSiteMetadata::default())
                .unwrap();
            handles.push(atom);
        }
        if explicit {
            editor
                .set_residue_class(residue, ResidueClass::Water)
                .unwrap();
        }
        let whole = editor.add_residue(chain, "UNL", None, None, None).unwrap();
        let nitrogen = editor.add_molecule(single_atom("N")).unwrap();
        let nitrogen_handle = nitrogen.atoms()[&AtomIndex::new(0)];
        editor
            .add_atom_site(whole, nitrogen_handle, AtomSiteMetadata::default())
            .unwrap();
        editor
            .set_residue_class(whole, ResidueClass::Carbohydrate)
            .unwrap();
        let (source, ids) = editor.finish_with_correspondence().unwrap();
        let source = Arc::new(source);
        let atoms = handles
            .into_iter()
            .map(|atom| ids.atom(atom).unwrap().0)
            .collect::<Vec<_>>();
        let (nitrogen_atom, _) = ids.atom(nitrogen_handle).unwrap();
        let instance = nitrogen_atom.instance();
        let whole = source.residues().nth(1).unwrap().id();
        assert_eq!(
            source.residues().next().unwrap().class(),
            ResidueClass::Water
        );
        let retained = instance_subset(&source, [atoms[0].instance(), instance]).unwrap();
        let removed =
            instance_complement(&source, [atoms[1].instance(), atoms[2].instance()]).unwrap();
        let subset = kekule::topology::Topology::subset(
            Arc::clone(&source),
            &AtomSelection::from_atoms(Arc::clone(&source), [atoms[0], nitrogen_atom]).unwrap(),
        )
        .unwrap();
        for result in [&*retained, &*removed, subset.topology()] {
            assert_eq!(
                result.residues().map(|r| r.class()).collect::<Vec<_>>(),
                vec![ResidueClass::Other, ResidueClass::Carbohydrate]
            );
        }
        let mut editor = retained.to_editor();
        let whole = editor.residue_handle(whole).unwrap();
        editor
            .set_residue_component_ids(whole, Some("UNK".into()), None)
            .unwrap();
        assert_eq!(
            editor.finish().unwrap().residues().nth(1).unwrap().class(),
            ResidueClass::Carbohydrate
        );
    }
}

/// Adds an instance of `oxygen`, in a residue of its own named `component`
/// when one is given, and returns its atom.
fn add_instance(
    editor: &mut TopologyEditor,
    oxygen: &Arc<Molecule>,
    component: Option<&str>,
    residue_class: Option<ResidueClass>,
) -> AtomIndex {
    let atom = editor.add_molecule(Arc::clone(oxygen)).unwrap().atoms()[&AtomIndex::new(0)];
    place(editor, atom, component, residue_class);
    atom
}

/// Puts `atom` in a residue of its own named `component`, when one is given.
fn place(
    editor: &mut TopologyEditor,
    atom: AtomIndex,
    component: Option<&str>,
    residue_class: Option<ResidueClass>,
) {
    if let Some(component) = component {
        let chain = editor.add_chain("A", None).unwrap();
        let residue = editor
            .add_residue(chain, component, None, None, None)
            .unwrap();
        editor
            .add_atom_site(residue, atom, AtomSiteMetadata::default())
            .unwrap();
        if let Some(class) = residue_class {
            editor.set_residue_class(residue, class).unwrap();
        }
    }
}

#[test]
fn reused_definitions_combine_the_informative_evidence_of_every_instance() {
    for explicit in [false, true] {
        let oxygen = Arc::new(oxygen());
        let editor = if explicit {
            let shared = classed_instances(oxygen, MoleculeClass::Water, 2);
            let mut editor = TopologyEditor::from_topology(shared);
            let atoms = editor.atom_ids().collect::<Vec<_>>();
            place(&mut editor, atoms[0], Some("HOH"), None);
            place(&mut editor, atoms[1], Some("UNK"), Some(ResidueClass::Ion));
            editor
        } else {
            let mut editor = TopologyEditor::new();
            add_instance(&mut editor, &oxygen, Some("HOH"), None);
            add_instance(&mut editor, &oxygen, Some("UNK"), Some(ResidueClass::Ion));
            editor
        };
        let result = editor.finish().unwrap();
        assert_eq!(result.definition_count(), 1);
        assert_eq!(
            result.definitions().next().unwrap().class(),
            if explicit {
                MoleculeClass::Water
            } else {
                MoleculeClass::Other
            }
        );
        assert_eq!(
            result.residues().map(|r| r.class()).collect::<Vec<_>>(),
            vec![ResidueClass::Water, ResidueClass::Ion]
        );
    }
    let oxygen = Arc::new(oxygen());
    let mut editor = TopologyEditor::new();
    add_instance(&mut editor, &oxygen, None, None);
    add_instance(&mut editor, &oxygen, Some("HOH"), None);
    let result = editor.finish().unwrap();
    assert_eq!(result.definition_count(), 1);
    assert_eq!(
        result.definitions().next().unwrap().class(),
        MoleculeClass::Water
    );
}

#[test]
fn uninformative_and_unrelated_appends_preserve_complete_entity_cached_classes() {
    let oxygen = Arc::new(oxygen());
    let mut editor = TopologyEditor::new();
    add_instance(&mut editor, &oxygen, Some("HOH"), None);
    add_instance(&mut editor, &oxygen, Some("UNK"), Some(ResidueClass::Ion));
    let source = Arc::new(editor.finish().unwrap());
    let retained = source.instances().next().unwrap().id();
    // The retained class deliberately remembers the complete source definition.
    // An added instance of it takes that class as it is, so neither an
    // uninformative nor a differently named occurrence recomputes it.
    for component in [None, Some("HOH"), Some("UNK")] {
        let retained = instance_subset(&source, [retained]).unwrap();
        let definition = retained.instances().next().unwrap().definition_id();
        assert_eq!(
            retained.definition(definition).unwrap().class(),
            MoleculeClass::Other
        );
        let mut editor = Arc::unwrap_or_clone(retained).into_editor();
        let added = editor.add_instance(definition).unwrap().atoms()[&AtomIndex::new(0)];
        place(&mut editor, added, component, None);
        editor.add_molecule(molecule("CC")).unwrap();
        let result = editor.finish().unwrap();
        assert_eq!(result.definition_count(), 2);
        let classes = result
            .instances()
            .map(|instance| instance.class())
            .collect::<Vec<_>>();
        assert_eq!(
            classes,
            [
                MoleculeClass::Other,
                MoleculeClass::Other,
                MoleculeClass::SmallMolecule
            ]
        );
    }
}

fn oxygen() -> Molecule {
    let mut editor = TopologyEditor::new();
    editor.add_atom(atom("O")).unwrap();
    editor.finish().unwrap()
}

/// One oxygen in a residue named `HOH`, whose label component is `label`.
fn water_editor(label: &str) -> TopologyEditor {
    let mut editor = TopologyEditor::new();
    let atom = editor.add_molecule(oxygen()).unwrap().atoms()[&AtomIndex::new(0)];
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor.add_residue(chain, "HOH", None, None, None).unwrap();
    editor
        .add_atom_site(residue, atom, AtomSiteMetadata::default())
        .unwrap();
    editor
        .set_residue_component_ids(residue, Some(label.into()), None)
        .unwrap();
    editor
}

fn water(label: &str) -> Topology {
    water_editor(label).finish().unwrap()
}

fn water_classes(topology: &Topology) -> (MoleculeClass, ResidueClass) {
    (
        topology.instances().next().unwrap().class(),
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
    let residue = source.residues().next().unwrap().id();
    let mut editor = source.into_editor();
    let handle = editor.residue_handle(residue).unwrap();
    editor
        .set_residue_component_ids(handle, Some("UNK".into()), None)
        .unwrap();
    let rebuilt = editor.finish().unwrap();
    let fresh = water("UNK");
    assert_eq!(
        water_classes(&rebuilt),
        (MoleculeClass::SmallMolecule, ResidueClass::Other)
    );
    assert!(rebuilt.same_layout(&fresh));
}

#[test]
fn explicit_classes_survive_changed_component_evidence_and_rebuilding() {
    let mut editor = water_editor("HOH");
    let atom = editor.atom_ids().next().unwrap();
    let residue = editor.residues().next().unwrap().0;
    // An explicit assignment equal to the inferred value still expresses intent.
    editor
        .set_molecule_class(atom, MoleculeClass::Water)
        .unwrap();
    editor
        .set_residue_class(residue, ResidueClass::Water)
        .unwrap();
    let source = Arc::new(editor.finish().unwrap());
    let inferred = water("HOH");
    assert!(source.same_layout(&inferred));
    let residue = source.residues().next().unwrap().id();
    let mut editor = source.to_editor();
    let residue_handle = editor.residue_handle(residue).unwrap();
    editor
        .set_residue_component_ids(residue_handle, Some("UNK".into()), None)
        .unwrap();
    let rebuilt = editor.finish().unwrap();
    assert_eq!(
        water_classes(&rebuilt),
        (MoleculeClass::Water, ResidueClass::Water)
    );
    assert_eq!(
        water_classes(&rebuilt.into_editor().finish().unwrap()),
        (MoleculeClass::Water, ResidueClass::Water)
    );
}

#[test]
fn no_op_and_append_preserve_untouched_classes_and_explicit_intent() {
    let source = Arc::new(water("HOH"));
    assert!(TopologyEditor::from_topology(Arc::clone(&source))
        .finish()
        .unwrap()
        .shares_layout(&source));
    let mut editor = source.to_editor();
    editor.add_molecule(oxygen()).unwrap();
    let appended = editor.finish().unwrap();
    assert_eq!(water_classes(&appended), water_classes(&source));
    assert_eq!(
        appended.instances().nth(1).unwrap().class(),
        MoleculeClass::SmallMolecule
    );
}

#[test]
fn hierarchy_edits_reinfer_source_molecule_classes_and_preserve_shared_snapshot() {
    let source = Arc::new(Topology::from_molecule(oxygen().clone()).unwrap());
    let mut editor = source.to_editor();
    let atom = editor.atom_ids().next().unwrap();
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor.add_residue(chain, "HOH", None, None, None).unwrap();
    editor
        .add_atom_site(residue, atom, AtomSiteMetadata::default())
        .unwrap();
    let result = editor.finish().unwrap();
    assert_eq!(
        water_classes(&result),
        (MoleculeClass::Water, ResidueClass::Water)
    );
    assert_eq!(
        source.instances().next().unwrap().class(),
        MoleculeClass::SmallMolecule
    );
    assert_eq!(source.chains().len(), 0);
    let mut editor = result.to_editor();
    let residue = editor.residues().next().unwrap().0;
    editor
        .set_residue_component_ids(residue, Some("UNK".into()), None)
        .unwrap();
    assert!(editor.finish().unwrap().same_layout(&water("UNK")));
}

#[test]
fn transformations_do_not_promote_inferred_classes_to_explicit_overrides() {
    let source = Arc::new(water("HOH"));
    let subset = kekule::topology::Topology::subset(
        source.clone(),
        &AtomSelection::all(Arc::clone(&source)),
    )
    .unwrap();
    let (target, _) = subset.into_parts();
    let mut editor = target.to_editor();
    let residue = editor.residues().next().unwrap().0;
    editor
        .set_residue_component_ids(residue, Some("UNK".into()), None)
        .unwrap();
    assert_eq!(
        water_classes(&editor.finish().unwrap()),
        (MoleculeClass::SmallMolecule, ResidueClass::Other)
    );
}

#[test]
fn preserved_inferred_class_survives_no_op_rebuilding_until_its_evidence_changes() {
    let oxygen = Arc::new(oxygen());
    let mut editor = TopologyEditor::new();
    let first = add_instance(&mut editor, &oxygen, Some("HOH"), None);
    add_instance(&mut editor, &oxygen, Some("UNK"), Some(ResidueClass::Ion));
    let (source, ids) = editor.finish_with_correspondence().unwrap();
    let source = Arc::new(source);
    let first = ids.atom(first).unwrap().0.instance();
    let residue = source.residues().next().unwrap().id();
    assert_eq!(
        source.instances().next().unwrap().class(),
        MoleculeClass::Other
    );
    let retained = instance_subset(&source, [first]).unwrap();
    assert_eq!(
        water_classes(&retained),
        (MoleculeClass::Other, ResidueClass::Water)
    );
    let mut editor = retained.to_editor();
    editor
        .properties_mut()
        .owner_mut()
        .insert(PropertyKey::new("label").unwrap(), PropertyValue::Int(1))
        .unwrap();
    assert_eq!(
        water_classes(&editor.finish().unwrap()),
        water_classes(&retained)
    );
    let mut editor = retained.to_editor();
    let site = editor.atom_sites().next().unwrap().0;
    let metadata = editor
        .atom_site(site)
        .unwrap()
        .metadata()
        .clone()
        .with_type_symbol(Some("O".into()));
    editor.set_atom_site_metadata(site, metadata).unwrap();
    let residue_handle = editor.residues().next().unwrap().0;
    editor
        .set_residue_class(residue_handle, ResidueClass::Water)
        .unwrap();
    assert_eq!(
        editor.residue(residue_handle).unwrap().class_override(),
        Some(ResidueClass::Water)
    );
    assert_eq!(
        water_classes(&editor.finish().unwrap()),
        water_classes(&retained)
    );
    let rebuilt = Arc::try_unwrap(retained)
        .unwrap()
        .into_editor()
        .finish()
        .unwrap();
    assert_eq!(
        water_classes(&rebuilt),
        (MoleculeClass::Other, ResidueClass::Water)
    );
    let mut editor = rebuilt.into_editor();
    editor.add_molecule(Arc::clone(&oxygen)).unwrap();
    let appended = editor.finish().unwrap();
    assert_eq!(
        water_classes(&appended),
        (MoleculeClass::Other, ResidueClass::Water)
    );
    let mut editor = appended.into_editor();
    let handle = editor.residue_handle(residue).unwrap();
    editor
        .set_residue_component_ids(handle, Some("UNK".into()), None)
        .unwrap();
    assert_eq!(
        water_classes(&editor.finish().unwrap()),
        (MoleculeClass::SmallMolecule, ResidueClass::Other)
    );
}
