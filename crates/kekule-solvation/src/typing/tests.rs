use kekule_chem::perception::aromaticity::{
    perceive_aromaticity, AromaticityModel, AromaticityOptions,
};
use kekule_core::topology::Topology;

use super::atom_types;

/// The types of a SMILES string's atoms in order, then of its hydrogens, each
/// with its neighbor's index.
fn typed(smiles: &str) -> (Vec<String>, Vec<(usize, String)>) {
    let mut molecule = kekule_chem::smiles::read(smiles, &Default::default())
        .unwrap()
        .topology;
    let perception = kekule_chem::perception::Perception::of(&molecule).unwrap();
    kekule_chem::hydrogens::add_hydrogens(&mut molecule, &perception, Default::default()).unwrap();
    let mut heavy = Vec::new();
    let mut hydrogens = Vec::new();
    let types = types(&mut molecule);
    for ((atom, data), key) in molecule.atoms().zip(types) {
        if data.element().atomic_number() == 1 {
            let mut neighbors = molecule.incident_bonds(atom).unwrap();
            let (_, bond) = neighbors.next().unwrap();
            let (a, b) = bond.endpoints();
            hydrogens.push((if a == atom { b } else { a }.index(), key));
        } else {
            heavy.push(key);
        }
    }
    (heavy, hydrogens)
}

fn types(molecule: &mut Topology) -> Vec<String> {
    let mut perception = kekule_chem::perception::Perception::of(molecule).unwrap();
    let options = AromaticityOptions::for_molecule(molecule);
    perceive_aromaticity(
        molecule,
        &mut perception,
        AromaticityOptions {
            model: AromaticityModel::Mdl,
            ..options
        },
    )
    .unwrap();
    let perceived = kekule_chem::perception::Perceived::new(molecule, &perception).unwrap();
    atom_types(perceived)
        .iter()
        .map(|t| t.to_string())
        .collect()
}

/// Molecules in SMILES with the types of their atoms, which a hydrogen's type
/// follows from. Five-membered rings as in pyrrole and indole are not aromatic
/// in the MDL model.
const TABLE: &[(&str, &str)] = &[
    ("O", "O.oh"),
    ("CO", "C O.oh"),
    ("COC", "C O C"),
    ("CC(=O)C", "C C O.dbl C"),
    ("CC(=O)[O-]", "C C O.minus O.minus"),
    ("CC(=O)O", "C C O.dbl O.oh"),
    ("C[NH3+]", "C N.plus"),
    ("CN", "C N"),
    ("N(C)(C)C", "N C C C"),
    ("N", "N"),
    ("c1ccccc1N", "C.ar C.ar C.ar C.ar C.ar C.ar N.conj"),
    ("CC(=O)NC", "C C O.dbl N.conj C"),
    ("n1ccccc1", "N.ar C.ar C.ar C.ar C.ar C.ar"),
    ("[nH]1cccc1", "N.conj C C C C"),
    ("[nH]1cncc1", "N.conj C N.dbl C C"),
    ("[nH]1c[nH+]cc1", "N.plus C N.plus C C"),
    ("NC(N)=[NH2+]", "N.plus C N.plus N.plus"),
    ("CC#N", "C C N.sp1"),
    ("C[N+](=O)[O-]", "C N.plus O.minus.zw O.minus.zw"),
    ("CS(=O)(=O)[O-]", "C S O.minus O.minus O.minus"),
    ("CS(=O)(=O)N", "C S O.dbl O.dbl N.conj"),
    ("C=NC", "C N.dbl C"),
    ("c1ccccc1O", "C.ar C.ar C.ar C.ar C.ar C.ar O.oh"),
    ("c1ccccc1[O-]", "C.ar C.ar C.ar C.ar C.ar C.ar O.minus.loc"),
    ("o1cccc1", "O C C C C"),
    (
        "c1ccc2[nH]ccc2c1",
        "C.ar C.ar C.ar C.ar N.conj C C C.ar C.ar",
    ),
    ("CS", "C S"),
    ("[Cl-]", "Cl.minus"),
    ("[OH-]", "O.minus.loc"),
    ("[nH+]1cnccc1", "N.plus C.ar N.ar C.ar C.ar C.ar"),
    // Charges of other elements; more than one is no qualifier.
    ("[Na+]", "Na.plus"),
    ("[Mg+2]", "Mg"),
    ("C[S-]", "C S.minus"),
    ("C[S+](C)C", "C S.plus C C"),
    ("[CH3-]", "C.minus"),
    ("[CH3+]", "C.plus"),
    // Oxygen: one anionic oxygen on its center, several, or a cation beside.
    ("C[O-]", "C O.minus.loc"),
    ("[O-]C=C", "O.minus.loc C C"),
    ("CC(C)=N[O-]", "C C C N.dbl O.minus.loc"),
    ("CO[O-]", "C O O.minus.loc"),
    ("CC([O-])=O", "C C O.minus O.minus"),
    ("COP(OC)(=O)[O-]", "C O P O C O.minus O.minus"),
    ("COP(=O)([O-])[O-]", "C O P O.minus O.minus O.minus"),
    ("CS(=O)[O-]", "C S O.minus O.minus"),
    ("C[N+](C)(C)[O-]", "C N.plus C C O.minus.zw"),
    ("C[S+](C)[O-]", "C S.plus C O.minus.zw"),
    (
        "[O-]c1ccc([N+](=O)[O-])cc1",
        "O.minus.loc C.ar C.ar C.ar C.ar N.plus O.minus.zw O.minus.zw C.ar C.ar",
    ),
    ("CC(C)=[OH+]", "C C C O.plus"),
    ("C[O+]=C", "C O.plus C"),
    ("C[OH+]C", "C O.plus C"),
    // Nitrogen anions with and without a C=O or S=O to spread onto.
    ("CC(=O)[NH-]", "C C O.dbl.am N.minus.am"),
    ("C1CC(=O)[N-]C1=O", "C C C O.dbl.am N.minus.am C O.dbl.am"),
    ("CS(=O)(=O)[NH-]", "C S O.dbl.am O.dbl.am N.minus.am"),
    ("CC(=O)C[NH-]", "C C O.dbl C N.minus"),
    ("[NH-]c1ccccc1", "N.minus C.ar C.ar C.ar C.ar C.ar C.ar"),
    ("[NH-]C#N", "N.minus C N.sp1"),
    ("CC(=S)[NH-]", "C C S N.minus"),
    ("COC[NH-]", "C O C N.minus"),
    ("OC[NH-]", "O.oh C N.minus"),
    // Nitrogens that share a cation's charge, and some that do not.
    ("CC(N)=[NH2+]", "C C N.plus N.plus"),
    ("NC[NH3+]", "N C N.plus"),
    ("O=NC=[NH2+]", "O.dbl N.dbl C N.plus"),
    ("C=CN", "C C N.conj"),
    ("NN", "N N"),
    ("C#[N+][O-]", "C N.plus O.minus.zw"),
];

#[test]
fn types_follow_the_rules() {
    for &(smiles, expected) in TABLE {
        let expected: Vec<&str> = expected.split(' ').collect();
        let (heavy, hydrogens) = typed(smiles);
        assert_eq!(heavy, expected, "{smiles}");
        for (neighbor, key) in hydrogens {
            let parent = expected[neighbor];
            let qualifier = parent
                .find(".plus")
                .or(parent.find(".minus"))
                .map_or("", |start| &parent[start..]);
            assert_eq!(key, format!("H.{}{qualifier}", &parent[..1]), "{smiles}");
        }
    }
}

#[test]
fn hydrogens_elsewhere_have_no_qualifier() {
    for (smiles, expected) in [
        ("[H][H]", vec!["H", "H"]),
        ("[H+]", vec!["H"]),
        ("[H]Cl", vec!["H", "Cl"]),
        ("[H]P([H])[H]", vec!["H", "P", "H", "H"]),
    ] {
        let mut molecule = kekule_chem::smiles::read(smiles, &Default::default())
            .unwrap()
            .topology;
        assert_eq!(types(&mut molecule), expected, "{smiles}");
    }
}
