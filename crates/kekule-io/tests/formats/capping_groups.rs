//! Capping groups read with a component dictionary: the bond to the
//! neighbour fills the valence the component leaves open, and replaces a
//! hydrogen only where the component has none open.
//!
//! The components are excerpts of the wwPDB Chemical Component Dictionary
//! and the peptide is an excerpt of entry 1ZNF (see the `provenance.toml`
//! files beside them).

use std::sync::Arc;

use kekule_chem::perception::{Perceived, Perception};
use kekule_core::units::Length;
use kekule_io::components::{
    Component, ComponentCoordinates, ComponentDictionary, ComponentDictionaryEntry,
    ComponentLibrary,
};
use kekule_io::interpretation::{ConnectivityOptions, StructureInterpretation};

use crate::component_dictionary::{
    document, excess, file, heavy_atoms, hetatm, name_of, open, read_pdb, NamedExcess,
};
use crate::support::fixture;

fn caps() -> Arc<ComponentDictionary> {
    let entries = document("caps.cif")
        .blocks()
        .iter()
        .map(|block| ComponentDictionaryEntry::from_mmcif_block(block).unwrap())
        .collect::<Vec<_>>();
    Arc::new(open(file(&entries)).unwrap())
}

fn with_caps() -> ConnectivityOptions {
    ConnectivityOptions {
        dictionary: Some(caps()),
        ..ConnectivityOptions::default()
    }
}

/// The charge and the hydrogens, atoms and implicit ones together, of each
/// heavy atom of the residues named `residue`, in file order.
fn states(result: StructureInterpretation, residue: &str) -> Vec<(String, i8, usize)> {
    let structure = result.into_structure();
    let perception = Perception::perceive(structure.topology()).unwrap();
    let topology = Perceived::new(structure.topology(), &perception).unwrap();
    topology
        .atoms()
        .filter(|&(atom, chemistry)| {
            topology
                .residue_of(atom)
                .is_some_and(|site| site.name() == residue)
                && chemistry.element().atomic_number() != 1
        })
        .map(|(atom, chemistry)| {
            (
                name_of(&topology, atom),
                chemistry.formal_charge(),
                topology.total_hydrogens(atom).unwrap(),
            )
        })
        .collect()
}

fn named<const N: usize>(states: [(&str, i8, usize); N]) -> Vec<(String, i8, usize)> {
    states
        .map(|(name, charge, hydrogens)| (name.to_owned(), charge, hydrogens))
        .to_vec()
}

/// The first model of 1ZNF: a peptide between an acetyl group and an amide
/// cap, with every hydrogen.
fn capped_peptide() -> String {
    std::fs::read_to_string(fixture("pdb/1ZNF-model1.pdb")).unwrap()
}

/// `text` without the records of its hydrogens.
fn without_hydrogens(text: &str) -> String {
    text.lines()
        .filter(|line| {
            !(line.starts_with("ATOM") || line.starts_with("HETATM"))
                || line.get(76..78).map(str::trim) != Some("H")
        })
        .flat_map(|line| [line, "\n"])
        .collect()
}

#[test]
fn an_amide_cap_keeps_both_hydrogens_and_takes_no_charge() {
    for text in [capped_peptide(), without_hydrogens(&capped_peptide())] {
        let read = read_pdb(&text, with_caps());
        assert_eq!(excess(&read), Vec::<NamedExcess>::new());
        assert_eq!(states(read, "NH2"), named([("N", 0, 2)]));
    }
}

#[test]
fn an_acetyl_cap_gives_up_the_hydrogen_of_its_carbonyl_carbon() {
    for text in [capped_peptide(), without_hydrogens(&capped_peptide())] {
        let read = read_pdb(&text, with_caps());
        assert_eq!(
            states(read, "ACE"),
            named([("C", 0, 0), ("O", 0, 0), ("CH3", 0, 3)])
        );
    }
}

/// The heavy atoms of the ideal model of the bundled glycine, moved so that
/// its atom `from` lies 1.4 Å along x from `site`.
fn glycine_at(site: [f64; 3], from: &str) -> Vec<(String, String, [f64; 3])> {
    let glycine = ComponentLibrary::bundled().get("GLY").unwrap();
    let atoms = heavy_atoms(glycine, [0.0; 3]);
    let anchor = atoms.iter().find(|(name, ..)| name == from).unwrap().2;
    let offset = [0, 1, 2].map(|axis| site[axis] - anchor[axis] + [1.4, 0.0, 0.0][axis]);
    heavy_atoms(glycine, offset)
        .into_iter()
        .filter(|(name, ..)| name != "OXT")
        .collect()
}

/// A glycine whose atom `from` is bonded by a `LINK` record to atom `target`
/// of a residue of `component` at `atoms`.
fn bound_to_glycine(
    component: &Component,
    atoms: &[(String, String, [f64; 3])],
    target: &str,
    from: &str,
) -> String {
    let site = atoms.iter().find(|(name, ..)| name == target).unwrap().2;
    format!(
        "LINK         {from:<3} GLY A   1                 {target:<3} {:>3} A   2     1555   1555  1.40  \n{}{}END\n",
        component.id(),
        hetatm("GLY", 1, &glycine_at(site, from)),
        hetatm(component.id(), 2, atoms),
    )
}

fn cap(id: &str) -> Arc<ComponentDictionaryEntry> {
    caps().get(id).unwrap().unwrap()
}

#[test]
fn a_methylamide_cap_gives_up_one_hydrogen_of_its_nitrogen() {
    let entry = cap("NME");
    let atoms = heavy_atoms(entry.component(), [0.0; 3]);
    let read = read_pdb(
        &bound_to_glycine(entry.component(), &atoms, "N", "C"),
        with_caps(),
    );
    assert_eq!(excess(&read), Vec::<NamedExcess>::new());
    assert_eq!(states(read, "NME"), named([("N", 0, 1), ("C", 0, 3)]));
}

#[test]
fn a_formyl_cap_gives_up_one_hydrogen_of_its_carbon() {
    let entry = cap("FOR");
    let atoms = heavy_atoms(entry.component(), [0.0; 3]);
    let read = read_pdb(
        &bound_to_glycine(entry.component(), &atoms, "C", "N"),
        with_caps(),
    );
    assert_eq!(excess(&read), Vec::<NamedExcess>::new());
    assert_eq!(states(read, "FOR"), named([("C", 0, 1), ("O", 0, 0)]));
}

#[test]
fn a_methyl_group_given_as_a_residue_keeps_three_hydrogens() {
    // The component is the methyl radical, with model coordinates only.
    let entry = cap("74C");
    let component = entry.component();
    let carbon = component.atoms().iter().find(|atom| atom.name() == "C");
    let point = carbon
        .unwrap()
        .position(ComponentCoordinates::Model)
        .unwrap()
        .scaled(Length::from_nm(1.0).as_angstrom());
    let atoms = [("C".to_owned(), "C".to_owned(), [point.x, point.y, point.z])];
    let read = read_pdb(&bound_to_glycine(component, &atoms, "C", "N"), with_caps());
    assert_eq!(excess(&read), Vec::<NamedExcess>::new());
    assert_eq!(states(read, "74C"), named([("C", 0, 3)]));
}

#[test]
fn a_sugar_bound_to_a_nitrogen_gives_up_its_anomeric_hydroxyl() {
    let entry = cap("NAG");
    let atoms = heavy_atoms(entry.component(), [0.0; 3])
        .into_iter()
        .filter(|(name, ..)| name != "O1")
        .collect::<Vec<_>>();
    let read = read_pdb(
        &bound_to_glycine(entry.component(), &atoms, "C1", "N"),
        with_caps(),
    );
    assert_eq!(excess(&read), Vec::<NamedExcess>::new());
    let sugar = states(read, "NAG");
    assert!(sugar.iter().all(|&(_, charge, _)| charge == 0));
    assert!(sugar.contains(&("C1".to_owned(), 0, 1)));
}
