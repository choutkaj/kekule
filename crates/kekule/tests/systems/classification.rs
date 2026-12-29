use std::sync::Arc;

use crate::support::classed_instances;

use kekule::molecule::{Atom, BondOrder, Element, ImplicitHydrogens, Molecule};
use kekule::topology::TopologyEditor;
use kekule::topology::AtomIndex;
use kekule::structure::{Positions, Structure, StructureEditor};
use kekule::topology::{
    edit::TopologyEditor, AtomSelection, AtomSiteMetadata, AtomIndex, MoleculeClass,
    ResidueClass, Topology,
};

fn atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).unwrap())
}

fn linear_residue_topology(
    residue_names: &[&str],
    atom_names: (&str, &str),
) -> (Topology, Vec<[kekule::topology::AtomIndex; 2]>) {
    let mut editor = TopologyEditor::new();
    let mut residue_atoms: Vec<[kekule::topology::AtomIndex; 2]> = Vec::new();
    for _ in residue_names {
        let first = editor.add_atom(atom("C")).unwrap();
        let second = editor.add_atom(atom("N")).unwrap();
        editor.add_bond(first, second, BondOrder::Single).unwrap();
        if let Some(previous) = residue_atoms.last().copied() {
            editor
                .add_bond(previous[1], first, BondOrder::Single)
                .unwrap();
        }
        residue_atoms.push([first, second]);
    }
    let molecule = editor.finish().unwrap();
    let mut editor = TopologyEditor::new();
    let instance = editor.add_molecule(molecule).unwrap();
    let chain = editor.add_chain("A", None).unwrap();
    for (index, (&name, atoms)) in residue_names.iter().zip(&residue_atoms).enumerate() {
        let residue = editor
            .add_residue(chain, name, Some(index as i32 + 1), None, None)
            .unwrap();
        for (atom, name) in atoms.iter().zip([atom_names.0, atom_names.1]) {
            editor
                .add_atom_site(
                    residue,
                    instance.atoms()[atom],
                    AtomSiteMetadata::default().with_label_atom_id(Some(name.to_owned())),
                )
                .unwrap();
        }
    }
    (editor.finish().unwrap(), residue_atoms)
}

fn one_residue_topology(
    molecule: &Molecule,
    component: &str,
) -> (Topology, kekule::topology::ResidueIndex) {
    let mut editor = TopologyEditor::new();
    let instance = editor.add_molecule(molecule.clone()).unwrap();
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor
        .add_residue(chain, component, Some(1), None, None)
        .unwrap();
    for (index, &atom) in instance.atoms().values().enumerate() {
        editor
            .add_atom_site(
                residue,
                atom,
                AtomSiteMetadata::default().with_label_atom_id(Some(format!("X{}", index + 1))),
            )
            .unwrap();
    }
    let topology = editor.finish().unwrap();
    let residue = topology.residues().next().unwrap().id();
    (topology, residue)
}

#[test]
fn ordinary_connected_molecule_defaults_to_small_molecule() {
    let molecule = kekule::smiles::to_molecules("CCO").unwrap().pop().unwrap();
    let (topology, residue) = one_residue_topology(&molecule, "UNL");
    let instance = topology.instances().next().unwrap();
    assert_eq!(instance.class(), MoleculeClass::SmallMolecule);
    assert_eq!(
        topology.instance(instance.id()).unwrap().class(),
        MoleculeClass::SmallMolecule
    );
    assert_eq!(
        topology.residue(residue).unwrap().class(),
        ResidueClass::Other
    );
}

#[test]
fn water_and_monoatomic_ions_use_strong_local_evidence() {
    let mut water_editor = TopologyEditor::new();
    let oxygen = atom("O").with_hydrogens(ImplicitHydrogens::Fixed(2));
    water_editor.add_atom(oxygen).unwrap();
    let explicit_water = Topology::from_molecule(water_editor.finish().unwrap().clone()).unwrap();
    assert_eq!(
        explicit_water.instances().next().unwrap().class(),
        MoleculeClass::Water
    );

    let mut oxygen_only = TopologyEditor::new();
    oxygen_only.add_atom(atom("O")).unwrap();
    let (oxygen_only, residue) = one_residue_topology(&oxygen_only.finish().unwrap(), "HOH");
    assert_eq!(
        oxygen_only.residue(residue).unwrap().class(),
        ResidueClass::Water
    );
    assert_eq!(
        oxygen_only.instances().next().unwrap().class(),
        MoleculeClass::Water
    );

    let mut ion_editor = TopologyEditor::new();
    let sodium = atom("Na").with_formal_charge(1);
    ion_editor.add_atom(sodium).unwrap();
    let ion = Topology::from_molecule(ion_editor.finish().unwrap().clone()).unwrap();
    assert_eq!(ion.instances().next().unwrap().class(), MoleculeClass::Ion);
}

#[test]
fn peptide_and_modified_peptide_classify_as_protein() {
    let (peptide, _) = linear_residue_topology(&["ALA", "GLY"], ("N", "C"));
    assert_eq!(
        peptide.instances().next().unwrap().class(),
        MoleculeClass::Protein
    );
    assert!(peptide
        .residues()
        .all(|residue| residue.class() == ResidueClass::AminoAcid));

    let (modified, _) = linear_residue_topology(&["ALA", "MSE", "GLY"], ("N", "C"));
    assert_eq!(
        modified.instances().next().unwrap().class(),
        MoleculeClass::Protein
    );
    assert_eq!(
        modified.residues().nth(1).unwrap().class(),
        ResidueClass::Other
    );
}

#[test]
fn dna_rna_and_modified_backbones_classify_from_phosphodiester_links() {
    let (dna, _) = linear_residue_topology(&["DA", "DC"], ("P", "O3'"));
    assert_eq!(dna.instances().next().unwrap().class(), MoleculeClass::Dna);
    let (rna, _) = linear_residue_topology(&["A", "U"], ("P", "O3'"));
    assert_eq!(rna.instances().next().unwrap().class(), MoleculeClass::Rna);

    let (modified_dna, _) = linear_residue_topology(&["DA", "5MC", "DG"], ("P", "O3'"));
    assert_eq!(
        modified_dna.instances().next().unwrap().class(),
        MoleculeClass::Dna
    );
    let (modified_rna, _) = linear_residue_topology(&["A", "PSU", "G"], ("P", "O3'"));
    assert_eq!(
        modified_rna.instances().next().unwrap().class(),
        MoleculeClass::Rna
    );

    let (hybrid, _) = linear_residue_topology(&["DA", "A"], ("P", "O3'"));
    assert_eq!(
        hybrid.instances().next().unwrap().class(),
        MoleculeClass::Other
    );
}

#[test]
fn recognized_carbohydrate_component_classifies_its_molecule() {
    let mut editor = TopologyEditor::new();
    editor.add_atom(atom("C")).unwrap();
    let (topology, residue) = one_residue_topology(&editor.finish().unwrap(), "GLC");
    assert_eq!(
        topology.residue(residue).unwrap().class(),
        ResidueClass::Carbohydrate
    );
    assert_eq!(
        topology.instances().next().unwrap().class(),
        MoleculeClass::Carbohydrate
    );
}

#[test]
fn explicit_definition_and_residue_overrides_win() {
    let molecule = kekule::smiles::to_molecules("CC").unwrap().pop().unwrap();
    let mut editor = TopologyEditor::new();
    let instance = editor.add_molecule(molecule).unwrap();
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor
        .add_residue(chain, "UNL", Some(1), None, None)
        .unwrap();
    for &atom in instance.atoms().values() {
        editor
            .add_atom_site(residue, atom, AtomSiteMetadata::default())
            .unwrap();
    }
    let atom = instance.atoms()[&AtomIndex::new(0)];
    editor
        .set_molecule_class(atom, MoleculeClass::Protein)
        .unwrap();
    editor
        .set_residue_class(residue, ResidueClass::AminoAcid)
        .unwrap();
    let topology = editor.finish().unwrap();
    let definition = topology.instances().next().unwrap().definition_id();
    let residue = topology.residues().next().unwrap().id();
    assert_eq!(
        topology.definition(definition).unwrap().class(),
        MoleculeClass::Protein
    );
    assert_eq!(
        topology.residue(residue).unwrap().class(),
        ResidueClass::AminoAcid
    );
}

#[test]
fn reused_definition_shares_class_and_conflicting_strong_instances_become_other() {
    let (template, _) = linear_residue_topology(&["ALA", "GLY"], ("N", "C"));
    let molecule = template.instances().next().unwrap().molecule().clone();
    let atoms = molecule.atom_ids().collect::<Vec<_>>();
    let molecule = Arc::new(molecule);
    let mut editor = TopologyEditor::new();
    let peptide = editor.add_molecule(Arc::clone(&molecule)).unwrap();
    let dna = editor.add_molecule(molecule).unwrap();
    for (chain_name, instance, residues, names) in [
        ("P", &peptide, ["ALA", "GLY"], ["N", "C"]),
        ("D", &dna, ["DA", "DC"], ["P", "O3'"]),
    ] {
        let chain = editor.add_chain(chain_name, None).unwrap();
        for index in 0..2 {
            let residue = editor
                .add_residue(chain, residues[index], Some(index as i32 + 1), None, None)
                .unwrap();
            for offset in 0..2 {
                editor
                    .add_atom_site(
                        residue,
                        instance.atoms()[&atoms[index * 2 + offset]],
                        AtomSiteMetadata::default()
                            .with_label_atom_id(Some(names[offset].to_owned())),
                    )
                    .unwrap();
            }
        }
    }
    let topology = editor.finish().unwrap();
    assert_eq!(topology.definition_count(), 1);
    let definition = topology.instances().next().unwrap().definition_id();
    assert_eq!(
        topology.definition(definition).unwrap().class(),
        MoleculeClass::Other
    );
    assert!(topology
        .instances()
        .all(|instance| instance.class() == MoleculeClass::Other));
}

#[test]
fn append_preserves_class_and_structural_subset_reinfers() {
    let (protein, residue_atoms) = linear_residue_topology(&["ALA", "GLY"], ("N", "C"));
    let source = Arc::new(protein);
    assert_eq!(
        source.instances().next().unwrap().class(),
        MoleculeClass::Protein
    );
    let instance = source.instances().next().unwrap().id();
    let first_residue = AtomSelection::from_atoms(
        Arc::clone(&source),
        residue_atoms[0]
            .iter()
            .copied()
            .map(|atom| AtomIndex::new(instance, atom)),
    )
    .unwrap();
    let subset = kekule::topology::Topology::subset(source.clone(), &first_residue).unwrap();
    assert_eq!(
        subset.topology().instances().next().unwrap().class(),
        MoleculeClass::SmallMolecule
    );
    drop(subset);
    drop(first_residue);

    let existing_class = source.instances().next().unwrap().class();
    let existing_residue_classes = source
        .residues()
        .map(|residue| residue.class())
        .collect::<Vec<_>>();
    let mut editor = Arc::try_unwrap(source).unwrap().into_editor();
    let ligand = kekule::smiles::to_molecules("CCO").unwrap().pop().unwrap();
    editor.add_molecule(ligand).unwrap();
    let appended = editor.finish().unwrap();
    assert_eq!(appended.instances().next().unwrap().class(), existing_class);
    assert_eq!(
        appended
            .residues()
            .map(|residue| residue.class())
            .collect::<Vec<_>>(),
        existing_residue_classes
    );
}

#[test]
fn subsets_reuse_compact_definitions_and_preserve_only_complete_entity_classes() {
    let mut editor = TopologyEditor::new();
    let removed = editor.add_atom(atom("C")).unwrap();
    let first = editor.add_atom(atom("C")).unwrap();
    let second = editor.add_atom(atom("C")).unwrap();
    editor.add_bond(removed, first, BondOrder::Single).unwrap();
    let bond = editor.add_bond(first, second, BondOrder::Single).unwrap();
    editor.delete_atom(removed).unwrap();
    let (molecule, ids) = editor.finish_with_correspondence().unwrap();
    // Publication compacts the deleted leading slot.
    let (first, second, bond) = (
        ids.atom(first).unwrap(),
        ids.atom(second).unwrap(),
        ids.bond(bond).unwrap(),
    );
    let shared = classed_instances(Arc::new(molecule), MoleculeClass::Other, 3);
    let instances = shared.instances().map(|m| m.id()).collect::<Vec<_>>();
    let mut editor = TopologyEditor::from_topology(shared);
    for (name, &instance) in ["A", "B", "C"].into_iter().zip(&instances) {
        let chain = editor.add_chain(name, None).unwrap();
        let residue = editor.add_residue(chain, "UNL", None, None, None).unwrap();
        for atom in [first, second] {
            let atom = editor
                .atom_handle(AtomIndex::new(instance, atom))
                .unwrap();
            editor
                .add_atom_site(residue, atom, AtomSiteMetadata::default())
                .unwrap();
        }
        editor
            .set_residue_class(residue, ResidueClass::Water)
            .unwrap();
    }
    let source = Arc::new(editor.finish().unwrap());
    assert_eq!(source.definition_count(), 1);
    let selection = AtomSelection::from_atoms(
        Arc::clone(&source),
        instances.iter().enumerate().flat_map(|(index, &instance)| {
            [first, second]
                .into_iter()
                .take(if index == 2 { 1 } else { 2 })
                .map(move |atom| AtomIndex::new(instance, atom))
        }),
    )
    .unwrap();
    let subset = kekule::topology::Topology::subset(source.clone(), &selection).unwrap();
    let target = subset.topology();
    assert_eq!(target.definition_count(), 2);
    let molecules = target.instances().collect::<Vec<_>>();
    assert_eq!(molecules[0].definition_id(), molecules[1].definition_id());
    assert_ne!(molecules[0].definition_id(), molecules[2].definition_id());
    assert_eq!(
        molecules
            .iter()
            .map(|molecule| molecule.class())
            .collect::<Vec<_>>(),
        [
            MoleculeClass::Other,
            MoleculeClass::Other,
            MoleculeClass::SmallMolecule
        ]
    );
    assert_eq!(
        target
            .residues()
            .map(|residue| residue.class())
            .collect::<Vec<_>>(),
        [
            ResidueClass::Water,
            ResidueClass::Water,
            ResidueClass::Other
        ]
    );
    for &instance in &instances {
        assert_eq!(
            subset
                .correspondence()
                .target_atom(AtomIndex::new(instance, first))
                .unwrap()
                .atom()
                .raw(),
            0
        );
    }
    for &instance in &instances[..2] {
        assert_eq!(
            subset
                .correspondence()
                .target_atom(AtomIndex::new(instance, second))
                .unwrap()
                .atom()
                .raw(),
            1
        );
        assert_eq!(
            subset
                .correspondence()
                .target_bond(kekule::topology::BondIndex::new(instance, bond))
                .unwrap()
                .bond()
                .raw(),
            0
        );
    }
}

#[test]
fn typed_class_selections_select_instances_and_residues() {
    let (protein, _) = linear_residue_topology(&["ALA", "GLY"], ("N", "C"));
    let topology = Arc::new(protein);
    assert_eq!(
        AtomSelection::for_molecule_classes(Arc::clone(&topology), [MoleculeClass::Protein])
            .unwrap()
            .indices()
            .len(),
        topology.atom_count()
    );
    assert_eq!(
        AtomSelection::for_residue_classes(Arc::clone(&topology), [ResidueClass::AminoAcid])
            .unwrap()
            .indices()
            .len(),
        topology.atom_count()
    );
}

#[test]
fn generic_mmcif_writing_maps_canonical_protein_water_and_small_molecule_classes() {
    let molecule = kekule::smiles::to_molecules("CC").unwrap().pop().unwrap();
    let structure =
        Structure::from_molecule(molecule.clone(), &Positions::zeros(molecule.atom_count()))
            .unwrap();
    let written = kekule::mmcif::write([&structure], Default::default())
        .map(|(text, _)| text)
        .unwrap();
    assert!(written.contains("1 non-polymer"));

    let (protein, _) = linear_residue_topology(&["ALA", "GLY"], ("N", "C"));
    let protein = Structure::new(protein, Positions::zeros(4)).unwrap();
    let written = kekule::mmcif::write([&protein], Default::default())
        .map(|(text, _)| text)
        .unwrap();
    assert!(written.contains("1 polymer"));

    let mut water_editor = TopologyEditor::new();
    water_editor.add_atom(atom("O")).unwrap();
    let (water, _) = one_residue_topology(&water_editor.finish().unwrap(), "HOH");
    let water = Structure::new(water, Positions::zeros(1)).unwrap();
    let written = kekule::mmcif::write([&water], Default::default())
        .map(|(text, _)| text)
        .unwrap();
    assert!(written.contains("1 water"));
}

#[test]
fn readme_combined_structure_workflow_needs_no_mmcif_classification_sidecar() {
    let first = kekule::smiles::to_molecules("CC").unwrap().pop().unwrap();
    let second = kekule::smiles::to_molecules("CO").unwrap().pop().unwrap();
    let mut editor = StructureEditor::new();
    let first_count = first.atom_count();
    let first = editor
        .add_molecule(first, &Positions::zeros(first_count))
        .unwrap();
    let second_count = second.atom_count();
    let second = editor
        .add_molecule(second, &Positions::zeros(second_count))
        .unwrap();
    let (combined, ids) = editor.finish_with_correspondence().unwrap();
    let [first_id, second_id] = [first, second].map(|added| {
        ids.atom(added.atoms()[&AtomIndex::new(0)])
            .unwrap()
            .0
            .instance()
    });
    assert_eq!(
        combined.topology().instance(first_id).unwrap().class(),
        MoleculeClass::SmallMolecule
    );
    assert_eq!(
        combined.topology().instance(second_id).unwrap().class(),
        MoleculeClass::SmallMolecule
    );
    let mut output = Vec::new();
    kekule::mmcif::write_to(&mut output, [&combined], Default::default()).unwrap();
    // Two non-polymer entities, whose `MOL` component shares one table.
    let output = String::from_utf8(output).unwrap();
    let entities = output
        .lines()
        .filter(|line| line.starts_with(|first: char| first.is_ascii_digit()))
        .filter(|line| line.ends_with(" non-polymer"))
        .count();
    assert_eq!(entities, 2, "{output}");
}
