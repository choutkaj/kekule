use std::sync::Arc;

use kekule::molecule::{Atom, BondOrder, Element, ImplicitHydrogens};
use kekule::structure::{Positions, Structure};
use kekule::topology::{
    AtomIndex, AtomSelection, MoleculeClass, ResidueClass, ResidueIndex, Topology, TopologyEditor,
};

fn atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).unwrap())
}

fn single_atom(atom: Atom) -> Topology {
    let mut editor = TopologyEditor::new();
    editor.add_atom(atom).unwrap();
    editor.finish().unwrap().0
}

/// A chain of residues, each of a C and an N bonded in sequence, with the
/// two atoms named `atom_names`, and the atoms of each residue.
fn linear_residue_topology(
    residue_names: &[&str],
    atom_names: (&str, &str),
) -> (Topology, Vec<[AtomIndex; 2]>) {
    let mut editor = TopologyEditor::new();
    let chain = editor.add_chain("A", None).unwrap();
    let mut residue_atoms: Vec<[AtomIndex; 2]> = Vec::new();
    for (index, &name) in residue_names.iter().enumerate() {
        let first = editor.add_atom(atom("C")).unwrap();
        let second = editor.add_atom(atom("N")).unwrap();
        editor.add_bond(first, second, BondOrder::Single).unwrap();
        if let Some(previous) = residue_atoms.last().copied() {
            editor
                .add_bond(previous[1], first, BondOrder::Single)
                .unwrap();
        }
        let residue = editor
            .add_residue(chain, name, Some(index as i32 + 1), None, None)
            .unwrap();
        for (atom, name) in [first, second]
            .into_iter()
            .zip([atom_names.0, atom_names.1])
        {
            editor.set_atom_residue(atom, Some(residue)).unwrap();
            editor.set_label_atom_name(atom, Some(name)).unwrap();
        }
        residue_atoms.push([first, second]);
    }
    let (topology, map) = editor.finish().unwrap();
    let residue_atoms = residue_atoms
        .into_iter()
        .map(|atoms| atoms.map(|atom| map.atom(atom).unwrap()))
        .collect();
    (topology, residue_atoms)
}

fn one_residue_topology(molecule: &Topology, component: &str) -> (Topology, ResidueIndex) {
    let mut editor = TopologyEditor::new();
    let added = editor.append(molecule).unwrap();
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor
        .add_residue(chain, component, Some(1), None, None)
        .unwrap();
    for (index, atom) in molecule.atom_ids().enumerate() {
        let atom = added.atom(atom).unwrap();
        editor.set_atom_residue(atom, Some(residue)).unwrap();
        editor
            .set_label_atom_name(atom, Some(&format!("X{}", index + 1)))
            .unwrap();
    }
    let (topology, _) = editor.finish().unwrap();
    let residue = topology.residues().next().unwrap().index();
    (topology, residue)
}

fn first_class(topology: &Topology) -> MoleculeClass {
    topology.molecules().next().unwrap().class()
}

#[test]
fn ordinary_connected_molecule_defaults_to_small_molecule() {
    let molecule = kekule::smiles::to_topology("CCO").unwrap();
    let (topology, residue) = one_residue_topology(&molecule, "UNL");
    let molecule = topology.molecules().next().unwrap();
    assert_eq!(molecule.class(), MoleculeClass::SmallMolecule);
    assert_eq!(
        topology.molecule(molecule.index()).unwrap().class(),
        MoleculeClass::SmallMolecule
    );
    assert_eq!(
        topology.residue(residue).unwrap().class(),
        ResidueClass::Other
    );
}

#[test]
fn water_and_monoatomic_ions_use_strong_local_evidence() {
    let explicit_water = single_atom(atom("O").with_hydrogens(ImplicitHydrogens::Fixed(2)));
    assert_eq!(first_class(&explicit_water), MoleculeClass::Water);

    let (oxygen_only, residue) = one_residue_topology(&single_atom(atom("O")), "HOH");
    assert_eq!(
        oxygen_only.residue(residue).unwrap().class(),
        ResidueClass::Water
    );
    assert_eq!(first_class(&oxygen_only), MoleculeClass::Water);

    let ion = single_atom(atom("Na").with_formal_charge(1));
    assert_eq!(first_class(&ion), MoleculeClass::Ion);
}

#[test]
fn peptide_and_modified_peptide_classify_as_protein() {
    let (peptide, _) = linear_residue_topology(&["ALA", "GLY"], ("N", "C"));
    assert_eq!(first_class(&peptide), MoleculeClass::Protein);
    assert!(peptide
        .residues()
        .all(|residue| residue.class() == ResidueClass::AminoAcid));

    let (modified, _) = linear_residue_topology(&["ALA", "MSE", "GLY"], ("N", "C"));
    assert_eq!(first_class(&modified), MoleculeClass::Protein);
    assert_eq!(
        modified.residues().nth(1).unwrap().class(),
        ResidueClass::Other
    );
}

#[test]
fn dna_rna_and_modified_backbones_classify_from_phosphodiester_links() {
    let (dna, _) = linear_residue_topology(&["DA", "DC"], ("P", "O3'"));
    assert_eq!(first_class(&dna), MoleculeClass::Dna);
    let (rna, _) = linear_residue_topology(&["A", "U"], ("P", "O3'"));
    assert_eq!(first_class(&rna), MoleculeClass::Rna);

    let (modified_dna, _) = linear_residue_topology(&["DA", "5MC", "DG"], ("P", "O3'"));
    assert_eq!(first_class(&modified_dna), MoleculeClass::Dna);
    let (modified_rna, _) = linear_residue_topology(&["A", "PSU", "G"], ("P", "O3'"));
    assert_eq!(first_class(&modified_rna), MoleculeClass::Rna);

    let (hybrid, _) = linear_residue_topology(&["DA", "A"], ("P", "O3'"));
    assert_eq!(first_class(&hybrid), MoleculeClass::Other);
}

#[test]
fn a_metal_ion_with_the_waters_it_coordinates_is_an_ion() {
    // Hexaaquamagnesium: each water's oxygen donates to the magnesium.
    let mut editor = TopologyEditor::new();
    let chain = editor.add_chain("A", None).unwrap();
    let magnesium = editor.add_atom(atom("Mg").with_formal_charge(2)).unwrap();
    let residue = editor
        .add_residue(chain, "MG", Some(1), None, None)
        .unwrap();
    editor.set_atom_residue(magnesium, Some(residue)).unwrap();
    for number in 2..8 {
        let oxygen = editor
            .add_atom(atom("O").with_hydrogens(ImplicitHydrogens::Fixed(2)))
            .unwrap();
        let water = editor
            .add_residue(chain, "HOH", Some(number), None, None)
            .unwrap();
        editor.set_atom_residue(oxygen, Some(water)).unwrap();
        editor
            .add_bond(oxygen, magnesium, BondOrder::Dative)
            .unwrap();
    }
    let (topology, _) = editor.finish().unwrap();
    assert_eq!(topology.molecule_count(), 1);
    assert_eq!(first_class(&topology), MoleculeClass::Ion);

    // A methyl group on the magnesium, in no ion or water, makes it a small
    // molecule.
    let mut editor = topology.edit();
    let carbon = editor.add_atom(atom("C")).unwrap();
    let magnesium = editor.atom_ids().next().unwrap();
    editor
        .add_bond(carbon, magnesium, BondOrder::Single)
        .unwrap();
    let (topology, _) = editor.finish().unwrap();
    assert_eq!(first_class(&topology), MoleculeClass::SmallMolecule);
}

#[test]
fn recognized_carbohydrate_component_classifies_its_molecule() {
    let (topology, residue) = one_residue_topology(&single_atom(atom("C")), "GLC");
    assert_eq!(
        topology.residue(residue).unwrap().class(),
        ResidueClass::Carbohydrate
    );
    assert_eq!(first_class(&topology), MoleculeClass::Carbohydrate);
}

#[test]
fn copies_of_one_unique_molecule_take_the_class_of_their_own_evidence() {
    // One chemistry, once named as a peptide and once as DNA: one unique
    // molecule, but classes are derived per molecule from its own residues.
    let (template, _) = linear_residue_topology(&["ALA", "GLY"], ("N", "C"));
    let mut editor = TopologyEditor::new();
    let peptide = editor.append(&template).unwrap();
    let dna = editor.append(&template).unwrap();
    for (chain_name, map, residues, names) in [
        ("P", &peptide, ["ALA", "GLY"], ["N", "C"]),
        ("D", &dna, ["DA", "DC"], ["P", "O3'"]),
    ] {
        let chain = editor.add_chain(chain_name, None).unwrap();
        for (index, name) in residues.into_iter().enumerate() {
            let residue = editor
                .add_residue(chain, name, Some(index as i32 + 1), None, None)
                .unwrap();
            for (offset, atom_name) in names.into_iter().enumerate() {
                let atom = map
                    .atom(AtomIndex::new((index * 2 + offset) as u32))
                    .unwrap();
                editor.set_atom_residue(atom, Some(residue)).unwrap();
                editor.set_label_atom_name(atom, Some(atom_name)).unwrap();
            }
        }
    }
    let (topology, _) = editor.finish().unwrap();
    assert_eq!(topology.unique_molecules().len(), 1);
    assert_eq!(
        topology.molecules().map(|m| m.class()).collect::<Vec<_>>(),
        [MoleculeClass::Protein, MoleculeClass::Dna]
    );
}

#[test]
fn append_preserves_class_and_structural_subset_reinfers() {
    let (protein, residue_atoms) = linear_residue_topology(&["ALA", "GLY"], ("N", "C"));
    let source = Arc::new(protein);
    assert_eq!(first_class(&source), MoleculeClass::Protein);
    let first_residue =
        AtomSelection::from_atoms(Arc::clone(&source), residue_atoms[0].iter().copied()).unwrap();
    let (subset, _) = source.subset(&first_residue).unwrap();
    assert_eq!(first_class(&subset), MoleculeClass::SmallMolecule);
    drop(first_residue);

    let existing_class = first_class(&source);
    let existing_residue_classes = source
        .residues()
        .map(|residue| residue.class())
        .collect::<Vec<_>>();
    let mut editor = Arc::try_unwrap(source).unwrap().into_editor();
    let ligand = kekule::smiles::to_topology("CCO").unwrap();
    editor.append(&ligand).unwrap();
    let (appended, _) = editor.finish().unwrap();
    assert_eq!(first_class(&appended), existing_class);
    assert_eq!(
        appended.molecule(1).unwrap().class(),
        MoleculeClass::SmallMolecule
    );
    assert_eq!(
        appended
            .residues()
            .map(|residue| residue.class())
            .collect::<Vec<_>>(),
        existing_residue_classes
    );
}

#[test]
fn subsets_group_complete_molecules_and_rederive_classes_of_cut_ones() {
    let mut editor = TopologyEditor::new();
    let removed = editor.add_atom(atom("C")).unwrap();
    let first = editor.add_atom(atom("C")).unwrap();
    let second = editor.add_atom(atom("C")).unwrap();
    editor.add_bond(removed, first, BondOrder::Single).unwrap();
    let bond = editor.add_bond(first, second, BondOrder::Single).unwrap();
    editor.delete_atom(removed).unwrap();
    let (molecule, ids) = editor.finish().unwrap();
    // Publication compacts the deleted leading slot.
    let (first, second, bond) = (
        ids.atom(first).unwrap(),
        ids.atom(second).unwrap(),
        ids.bond(bond).unwrap(),
    );
    assert_eq!((first.index(), second.index(), bond.index()), (0, 1, 0));

    // Three ethanes, each in a residue of its own.
    let mut editor = TopologyEditor::new();
    for name in ["A", "B", "C"] {
        let copy = editor.append(&molecule).unwrap();
        let chain = editor.add_chain(name, None).unwrap();
        let residue = editor.add_residue(chain, "UNL", None, None, None).unwrap();
        for atom in [first, second] {
            editor
                .set_atom_residue(copy.atom(atom).unwrap(), Some(residue))
                .unwrap();
        }
    }
    let (source, _) = editor.finish().unwrap();
    let source = Arc::new(source);
    assert_eq!(source.unique_molecules().len(), 1);
    let atom_of =
        |copy: usize, atom: AtomIndex| source.molecule(copy).unwrap().atoms()[atom.index()];
    let bond_of = |copy: usize| source.molecule(copy).unwrap().bonds()[bond.index()];
    // The third ethane loses its second carbon.
    let selection = AtomSelection::from_atoms(
        Arc::clone(&source),
        (0..3).flat_map(|copy| {
            [first, second]
                .into_iter()
                .take(if copy == 2 { 1 } else { 2 })
                .map(move |atom| atom_of(copy, atom))
        }),
    )
    .unwrap();
    let (target, map) = source.subset(&selection).unwrap();
    let unique = target.unique_molecules();
    assert_eq!(unique.len(), 2);
    assert_eq!(unique.class_of(0), unique.class_of(1));
    assert_ne!(unique.class_of(0), unique.class_of(2));
    // Classes are derived from what each subset molecule and residue holds.
    assert_eq!(
        target.molecules().map(|m| m.class()).collect::<Vec<_>>(),
        [
            MoleculeClass::SmallMolecule,
            MoleculeClass::SmallMolecule,
            MoleculeClass::SmallMolecule
        ]
    );
    assert_eq!(
        target
            .residues()
            .map(|residue| residue.class())
            .collect::<Vec<_>>(),
        [
            ResidueClass::Other,
            ResidueClass::Other,
            ResidueClass::Other
        ]
    );
    for copy in 0..3 {
        let molecule = target.molecule(copy).unwrap();
        assert_eq!(
            map.atom(atom_of(copy, first)),
            Some(molecule.atoms()[first.index()])
        );
    }
    for copy in 0..2 {
        let molecule = target.molecule(copy).unwrap();
        assert_eq!(
            map.atom(atom_of(copy, second)),
            Some(molecule.atoms()[second.index()])
        );
        assert_eq!(
            map.bond(bond_of(copy)),
            Some(molecule.bonds()[bond.index()])
        );
    }
    assert_eq!(map.atom(atom_of(2, second)), None);
    assert_eq!(map.bond(bond_of(2)), None);
}

#[test]
fn typed_class_selections_select_molecules_and_residues() {
    let (protein, _) = linear_residue_topology(&["ALA", "GLY"], ("N", "C"));
    let topology = Arc::new(protein);
    assert_eq!(
        AtomSelection::for_molecule_classes(Arc::clone(&topology), [MoleculeClass::Protein])
            .indices()
            .len(),
        topology.atom_count()
    );
    assert_eq!(
        AtomSelection::for_residue_classes(Arc::clone(&topology), [ResidueClass::AminoAcid])
            .indices()
            .len(),
        topology.atom_count()
    );
}

#[test]
fn generic_mmcif_writing_maps_canonical_protein_water_and_small_molecule_classes() {
    let molecule = kekule::smiles::to_topology("CC").unwrap();
    let count = molecule.atom_count();
    let structure = Structure::new(molecule, Positions::zeros(count)).unwrap();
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

    let (water, _) = one_residue_topology(&single_atom(atom("O")), "HOH");
    let water = Structure::new(water, Positions::zeros(1)).unwrap();
    let written = kekule::mmcif::write([&water], Default::default())
        .map(|(text, _)| text)
        .unwrap();
    assert!(written.contains("1 water"));
}

#[test]
fn readme_combined_structure_workflow_needs_no_mmcif_classification_sidecar() {
    let first = kekule::smiles::to_topology("CC").unwrap();
    let second = kekule::smiles::to_topology("CO").unwrap();
    let mut editor = TopologyEditor::new();
    let first_map = editor.append(&first).unwrap();
    let second_map = editor.append(&second).unwrap();
    let (topology, map) = editor.finish().unwrap();
    let [first_atom, second_atom] = [first_map, second_map]
        .map(|added| map.atom(added.atom(AtomIndex::new(0)).unwrap()).unwrap());
    for atom in [first_atom, second_atom] {
        assert_eq!(
            topology.molecule_of(atom).unwrap().class(),
            MoleculeClass::SmallMolecule
        );
    }
    assert_ne!(
        topology.molecule_of(first_atom).unwrap().index(),
        topology.molecule_of(second_atom).unwrap().index()
    );
    let count = topology.atom_count();
    let combined = Structure::new(topology, Positions::zeros(count)).unwrap();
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
