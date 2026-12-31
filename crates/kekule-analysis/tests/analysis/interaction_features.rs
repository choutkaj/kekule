//! Interaction feature classification: charged groups, donors, acceptors,
//! aromatic rings, halogen donors and hydrophobic atoms of toy molecules, and
//! features of unique molecules mapped onto their members.

use kekule_analysis::interactions::{ChargeSign, ChargedGroupKind, InteractionFeatures};
use kekule_chem::smiles;
use kekule_core::topology::AtomIndex;

#[test]
fn classifies_features() {
    let features = |smiles: &str| {
        InteractionFeatures::new(
            smiles::read(smiles, &Default::default()).unwrap().topology,
            None,
        )
        .unwrap()
    };
    let groups = |smiles: &str| {
        features(smiles)
            .charged_groups()
            .map(|group| (group.sign(), group.kind(), group.charged_atoms().len()))
            .collect::<Vec<_>>()
    };
    use ChargeSign::{Negative, Positive};
    use ChargedGroupKind as K;
    assert_eq!(groups("CC(=O)O"), [(Negative, K::Carboxylate, 2)]);
    assert_eq!(groups("CC(=O)[O-]"), [(Negative, K::Carboxylate, 2)]);
    assert_eq!(groups("COP(=O)(O)O"), [(Negative, K::Phosphate, 3)]);
    assert_eq!(groups("CS(=O)(=O)O"), [(Negative, K::Sulfonate, 3)]);
    assert_eq!(groups("CCN"), [(Positive, K::Amine, 1)]);
    assert_eq!(groups("CC[NH3+]"), [(Positive, K::Amine, 1)]);
    assert_eq!(groups("C[N+](C)(C)C"), [(Positive, K::Amine, 1)]);
    assert_eq!(groups("CC(=N)N"), [(Positive, K::Amidine, 2)]);
    assert_eq!(groups("CNC(=N)N"), [(Positive, K::Guanidine, 3)]);
    assert_eq!(groups("C[S+](C)C"), [(Positive, K::FormalCharge, 1)]);
    // Amides, anilines, esters, nitro groups, geminal diols, and
    // phosphorous-acid-like hydroxyls carry no charge.
    assert!(groups("CC(O)O").is_empty());
    assert!(groups("CP(O)O").is_empty());
    assert_eq!(features("CC(O)O").donors().len(), 2);
    assert!(groups("CC(=O)NC").is_empty());
    assert!(groups("Nc1ccccc1").is_empty());
    assert!(groups("CC(=O)OC").is_empty());
    assert!(groups("C[N+](=O)[O-]").is_empty());
    // A metal bonded to a carboxylate's oxygen leaves it a carboxylate.
    let bound = features("CC(=O)O[Mg+]");
    assert_eq!(
        bound
            .charged_groups()
            .map(|group| group.kind())
            .collect::<Vec<_>>(),
        [K::Carboxylate]
    );
    // Metals are metals, not charged groups.
    assert!(groups("[Zn+2]").is_empty());
    assert_eq!(features("[Zn+2]").metals().len(), 1);

    // An amide nitrogen donates but does not accept; its oxygen accepts.
    let amide = features("CC(=O)NC");
    assert_eq!(
        amide
            .donors()
            .map(|donor| donor.atom().index())
            .collect::<Vec<_>>(),
        [3]
    );
    assert_eq!(
        amide
            .acceptors()
            .iter()
            .map(|atom| atom.index())
            .collect::<Vec<_>>(),
        [2]
    );
    // Pyridine's nitrogen accepts; pyrrole's donates.
    assert_eq!(features("c1ccncc1").acceptors().len(), 1);
    let pyrrole = features("c1cc[nH]c1");
    assert!(pyrrole.acceptors().is_empty());
    assert_eq!(pyrrole.donors().len(), 1);
    // A carboxylic acid's oxygens accept but do not donate.
    let acid = features("CC(=O)O");
    assert_eq!(acid.donors().len(), 0);
    assert_eq!(acid.acceptors().len(), 2);
    // Explicit hydrogens are listed; implicit ones counted.
    let water = features("[H]O[H]");
    let donor = water.donors().next().unwrap();
    assert_eq!(donor.hydrogens().len(), 2);
    assert_eq!(donor.implicit_hydrogen_count(), 0);
    assert_eq!(
        features("O")
            .donors()
            .next()
            .unwrap()
            .implicit_hydrogen_count(),
        2
    );

    // Rings: naphthalene has two; cyclohexane none.
    assert_eq!(features("c1ccc2ccccc2c1").aromatic_rings().len(), 2);
    assert_eq!(features("C1CCCCC1").aromatic_rings().len(), 0);
    // Halogen-bond donors are C–Cl, C–Br, and C–I.
    let halogens = features("FC(Cl)(Br)I.[Cl-]");
    assert_eq!(halogens.halogen_donors().len(), 3);
    // Hydrophobic carbons are bonded only to carbon; the chloride is a
    // metal ligand.
    assert_eq!(halogens.hydrophobic_atoms().len(), 0);
    assert_eq!(halogens.metal_ligands().len(), 1);
    assert_eq!(features("CCO").hydrophobic_atoms().len(), 1);
    assert!(features("CCO").unperceived_molecules().is_empty());
}

#[test]
fn unique_molecules_map_their_features_onto_members() {
    // Classified once per unique molecule and mapped onto each member, in
    // atom order.
    let source = "OC(=O)c1ccccc1.O.OC(=O)c1ccccc1.[NH3+]CC";
    let features = InteractionFeatures::new(
        smiles::read(source, &Default::default()).unwrap().topology,
        None,
    )
    .unwrap();
    let summary = |features: &InteractionFeatures| {
        (
            features
                .donors()
                .map(|donor| (donor.atom(), donor.implicit_hydrogen_count()))
                .collect::<Vec<_>>(),
            features.acceptors().to_vec(),
            features
                .charged_groups()
                .map(|group| (group.sign(), group.atoms().to_vec()))
                .collect::<Vec<_>>(),
            features
                .aromatic_rings()
                .map(|ring| ring.atoms().to_vec())
                .collect::<Vec<_>>(),
            features.hydrophobic_atoms().to_vec(),
        )
    };
    let (donors, _, groups, rings, _) = summary(&features);
    // The acids are deprotonated at pH 7, so the water and the ammonium
    // donate; the groups are both carboxylates and the ammonium.
    assert_eq!(donors.len(), 2);
    assert_eq!(groups.len(), 3);
    assert_eq!(rings.len(), 2);
    assert_eq!(rings[1].iter().min(), Some(&AtomIndex::new(13)));
    assert!(features.unperceived_molecules().is_empty());
}
