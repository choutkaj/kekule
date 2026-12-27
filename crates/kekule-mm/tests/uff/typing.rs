//! UFF atom labels and the failures of typing.
//!
//! Every expected label below was checked against RDKit Release_2026_03_3: on
//! RDKit-embedded conformers of these molecules, both toolkits report equal
//! van der Waals and bond-stretch parameters, energies and gradients, which
//! fix the label of every atom. The exceptions are atoms whose label has no
//! row, which RDKit leaves untyped and this crate gives a row of their
//! element, and lawrencium, which RDKit's table names `Lw`.

use std::sync::Arc;

use kekule::math::Point3;
use kekule::molecule::{AtomId, BondOrder, Molecule};
use kekule::perception::PreparationError;
use kekule::smiles;
use kekule::structure::{Positions, Structure};
use kekule::topology::{InstanceAtomId, MoleculeDefinitionId, MoleculeInstanceId, TopologyBuilder};
use kekule::units::{Quantity, NANOMETER};
use kekule_mm::uff::{UffError, UffParameters, UnsupportedBond};

/// The first molecule of a SMILES string, with hydrogens made explicit.
fn explicit(text: &str) -> Molecule {
    let mut molecule = smiles::to_molecules(text).unwrap().remove(0);
    molecule.perceive().unwrap();
    molecule.add_hydrogens(Default::default()).unwrap();
    molecule
}

/// Parameterizes one instance of each molecule at the origin; typing reads no
/// coordinates.
fn parameterize(molecules: Vec<Molecule>) -> Result<UffParameters, UffError> {
    let mut builder = TopologyBuilder::new();
    for molecule in molecules {
        let definition = builder.add_molecule_definition(molecule).unwrap();
        builder.add_instance(definition).unwrap();
    }
    let topology = Arc::new(builder.build().unwrap());
    let points = vec![Point3::new(0.0, 0.0, 0.0); topology.atom_count()];
    let structure = Structure::new(
        topology,
        Positions::new(Quantity::new(points, NANOMETER)).unwrap(),
    )
    .unwrap();
    kekule_mm::uff::parameterize(structure.as_structure_view())
}

/// The labels of a molecule's non-hydrogen atoms, in SMILES order.
fn heavy_labels(text: &str) -> Vec<&'static str> {
    let molecule = explicit(text);
    let heavy = molecule
        .atom_ids()
        .filter(|&atom| molecule.atom(atom).unwrap().element().atomic_number() != 1)
        .count();
    let parameters = parameterize(vec![molecule]).unwrap();
    let labels: Vec<_> = parameters.atom_types().iter().map(|t| t.label()).collect();
    assert!(
        labels[heavy..].iter().all(|&label| label == "H_"),
        "{labels:?}"
    );
    // Every label below has a row of its own.
    assert_eq!(parameters.approximated_atoms(), [], "{text}");
    labels[..heavy].to_vec()
}

fn instance_atom(instance: u32, atom: u32) -> InstanceAtomId {
    InstanceAtomId::new(MoleculeInstanceId::new(instance), AtomId::new(atom))
}

#[test]
fn labels_follow_rdkits_typing() {
    let expected: &[(&str, &[&str])] = &[
        ("C=O", &["C_2", "O_2"]),
        ("CC", &["C_3", "C_3"]),
        ("C=CC", &["C_2", "C_2", "C_3"]),
        ("C=CC=C", &["C_R", "C_R", "C_R", "C_R"]),
        ("C#C", &["C_1", "C_1"]),
        ("C=C=C", &["C_R", "C_1", "C_R"]),
        ("CC#N", &["C_3", "C_1", "N_1"]),
        ("c1ccccc1", &["C_R"; 6]),
        (
            "Oc1ccccc1",
            &["O_R", "C_R", "C_R", "C_R", "C_R", "C_R", "C_R"],
        ),
        (
            "Nc1ccccc1",
            &["N_R", "C_R", "C_R", "C_R", "C_R", "C_R", "C_R"],
        ),
        ("c1ccsc1", &["C_R", "C_R", "C_R", "S_R", "C_R"]),
        (
            "[O-][n+]1ccccc1",
            &["O_R", "N_R", "C_R", "C_R", "C_R", "C_R", "C_R"],
        ),
        ("CC(N)=O", &["C_3", "C_R", "N_R", "O_R"]),
        ("CC(=O)[O-]", &["C_3", "C_R", "O_R", "O_R"]),
        ("NC(N)=[NH2+]", &["N_R", "C_R", "N_R", "N_R"]),
        ("C[N+](=O)[O-]", &["C_3", "N_R", "O_R", "O_R"]),
        ("CN=[N+]=[N-]", &["C_3", "N_R", "N_1", "N_R"]),
        ("CC=NC", &["C_3", "C_2", "N_2", "C_3"]),
        ("CC(C)=S", &["C_3", "C_2", "C_3", "S_2"]),
        ("[NH4+]", &["N_3"]),
        ("O", &["O_3"]),
        ("CO", &["C_3", "O_3"]),
        ("COC", &["C_3", "O_3", "C_3"]),
        ("OO", &["O_3", "O_3"]),
        ("C1=CC1", &["C_2", "C_2", "C_3"]),
        ("C1=CCC1", &["C_2", "C_2", "C_3", "C_3"]),
        ("CSC", &["C_3", "S_3+2", "C_3"]),
        ("CS(C)=O", &["C_3", "S_3+4", "C_3", "O_2"]),
        ("CS(C)(=O)=O", &["C_3", "S_3+6", "C_3", "O_2", "O_2"]),
        ("CS(N)(=O)=O", &["C_3", "S_3+6", "N_3", "O_2", "O_2"]),
        ("C[Se][Se]C", &["C_3", "Se3+2", "Se3+2", "C_3"]),
        ("CP(C)C", &["C_3", "P_3+3", "C_3", "C_3"]),
        (
            "COP(=O)(OC)OC",
            &["C_3", "O_3", "P_3+5", "O_2", "O_3", "C_3", "O_3", "C_3"],
        ),
        ("FP(F)(F)(F)F", &["F_", "P_3+5", "F_", "F_", "F_", "F_"]),
        ("C[As](C)C", &["C_3", "As3+3", "C_3", "C_3"]),
        ("C[Si](C)(C)C", &["C_3", "Si3", "C_3", "C_3", "C_3"]),
        ("OB(O)O", &["O_3", "B_2", "O_3", "O_3"]),
    ];
    for &(text, labels) in expected {
        assert_eq!(heavy_labels(text), labels, "{text}");
    }
}

#[test]
fn a_nitro_group_with_pentavalent_nitrogen_is_typed_charge_separated() {
    // Kekule's valence model rejects the pentavalent form, so the molecule is
    // parameterized as read, without perception.
    let molecule = smiles::to_molecules("[H]C([H])([H])N(=O)=O")
        .unwrap()
        .remove(0);
    let parameters = parameterize(vec![molecule.clone()]).unwrap();
    let labels: Vec<_> = parameters.atom_types().iter().map(|t| t.label()).collect();
    assert_eq!(labels, ["H_", "C_3", "H_", "H_", "N_R", "O_R", "O_R"]);
    // The parameterized topology keeps the molecule as drawn.
    let definition = parameters.topology().definitions().next().unwrap();
    assert_eq!(definition.molecule(), &molecule);
}

#[test]
fn labels_without_a_row_take_a_row_of_their_element() {
    // (SMILES, the row atom 1 takes), with the label typing builds for it.
    let cases = [
        // Zn1+2: the only zinc row.
        ("C[Zn]C", "Zn3+2"),
        // S_6+6: the only sulfur row flagged +6.
        ("FS(F)(F)(F)(F)F", "S_3+6"),
        // Pt6+2: the only platinum row.
        ("C[Pt]C", "Pt4+2"),
        // Ti2+4: of Ti3+4 and Ti6+4, the digit nearest sp2.
        ("C[Ti]C", "Ti3+4"),
        // Gd5+3: the only gadolinium row.
        ("C[Gd]C", "Gd6+3"),
        // U_1+4: the only uranium row.
        ("C[U]C", "U_6+4"),
        // Xe5+4: the only xenon row.
        ("F[Xe]F", "Xe4+4"),
    ];
    for (text, row) in cases {
        let parameters = parameterize(vec![explicit(text)]).unwrap();
        assert_eq!(parameters.atom_types()[1].label(), row, "{text}");
        // Only the central atom's parameters are approximate.
        assert_eq!(
            parameters.approximated_atoms(),
            [instance_atom(0, 1)],
            "{text}"
        );
    }
}

#[test]
fn approximated_atoms_are_listed_in_dense_order() {
    let parameters =
        parameterize(vec![explicit("C[Zn]C"), explicit("CC"), explicit("C[Pt]C")]).unwrap();
    assert_eq!(
        parameters.approximated_atoms(),
        [instance_atom(0, 1), instance_atom(2, 1)]
    );
}

#[test]
fn free_ions_take_their_elements_row_without_being_approximated() {
    // (SMILES, row, van der Waals distance in Å, depth in kcal/mol)
    let cases = [
        ("[Zn+2]", "Zn3+2", 2.763, 0.124),
        ("[Ca+2]", "Ca6+2", 3.399, 0.238),
        ("[Fe+2]", "Fe3+2", 2.912, 0.013),
        ("[Mn+2]", "Mn6+2", 2.961, 0.013),
        ("[Gd+3]", "Gd6+3", 3.368, 0.009),
    ];
    for (text, row, distance, depth) in cases {
        let parameters = parameterize(vec![explicit(text)]).unwrap();
        let kind = parameters.atom_types()[0];
        assert_eq!(kind.label(), row, "{text}");
        assert_eq!(kind.vdw_distance().into_value(), distance * 0.1, "{text}");
        assert_eq!(kind.vdw_depth().into_value(), depth * 4.184, "{text}");
        // A free ion reads only van der Waals parameters, which every row
        // of its element shares.
        assert_eq!(parameters.approximated_atoms(), [], "{text}");
    }
    // A ligand beside its ion.
    let parameters = parameterize(vec![explicit("CC(=O)[O-]"), explicit("[Zn+2]")]).unwrap();
    assert_eq!(parameters.atom_types().last().unwrap().label(), "Zn3+2");
    assert_eq!(parameters.approximated_atoms(), []);
}

#[test]
fn lawrencium_takes_its_row() {
    for text in ["[Lr]", "[Lr+3]"] {
        let parameters = parameterize(vec![explicit(text)]).unwrap();
        let kind = parameters.atom_types()[0];
        assert_eq!(kind.label(), "Lr6+3", "{text}");
        assert_eq!(kind.vdw_distance().into_value(), 3.236 * 0.1, "{text}");
        assert_eq!(kind.vdw_depth().into_value(), 0.011 * 4.184, "{text}");
    }
    // Six bonds build the row's own label.
    let parameters = parameterize(vec![explicit("F[Lr](F)(F)(F)(F)F")]).unwrap();
    assert_eq!(parameters.atom_types()[1].label(), "Lr6+3");
    assert_eq!(parameters.approximated_atoms(), []);
}

#[test]
fn every_untyped_atom_is_named_with_its_label() {
    // Rutherfordium (Z = 104) is beyond the table.
    let error = parameterize(vec![explicit("CC"), explicit("C[Rf]C")]).unwrap_err();
    let UffError::UntypedAtoms { atoms, .. } = &error else {
        panic!("{error:?}");
    };
    assert_eq!(error.definition(), MoleculeDefinitionId::new(1));
    assert_eq!(atoms.len(), 1);
    assert_eq!((atoms[0].atom(), atoms[0].label()), (AtomId::new(1), "Rf1"));
    assert_eq!(
        error.to_string(),
        "Atom 1 of definition 1 has no UFF atom type for \"Rf1\"."
    );
}

#[test]
fn implicit_hydrogens_are_rejected() {
    let mut molecule = smiles::to_molecules("CO").unwrap().remove(0);
    molecule.perceive().unwrap();
    let error = parameterize(vec![molecule]).unwrap_err();
    assert!(
        matches!(
            &error,
            UffError::Preparation { source, .. }
                if matches!(**source, PreparationError::ImplicitHydrogens(_))
        ),
        "{error:?}"
    );
    assert_eq!(
        kekule::diagnostics::ErrorChain::new(&error).to_string(),
        "Cannot prepare definition 0. Atoms 0 and 1 have implicit hydrogens. Add them as \
         explicit atoms."
    );
}

/// A molecule whose first bond, between its first two atoms, is given
/// `order`.
fn with_first_bond(text: &str, order: BondOrder) -> Molecule {
    let molecule = explicit(text);
    let bond = molecule.bond_ids().next().unwrap();
    let mut editor = molecule.to_editor();
    editor.bond_mut(bond).unwrap().set_order(order);
    editor.finish().unwrap()
}

#[test]
fn zero_order_and_metal_free_dative_bonds_are_rejected() {
    let error = parameterize(vec![with_first_bond("[Na][Cl]", BondOrder::Zero)]).unwrap_err();
    assert!(
        matches!(
            error,
            UffError::UnsupportedBond {
                reason: UnsupportedBond::ZeroOrder,
                ..
            }
        ),
        "{error:?}"
    );
    assert_eq!(
        error.to_string(),
        "The bond between atoms 0 and 1 of definition 0 has order zero."
    );
    let error = parameterize(vec![with_first_bond("NB", BondOrder::Dative)]).unwrap_err();
    assert!(
        matches!(
            error,
            UffError::UnsupportedBond {
                reason: UnsupportedBond::DativeWithoutMetal,
                ..
            }
        ),
        "{error:?}"
    );
    assert_eq!(
        error.to_string(),
        "The dative bond between atoms 0 and 1 of definition 0 does not join exactly one metal."
    );
}
