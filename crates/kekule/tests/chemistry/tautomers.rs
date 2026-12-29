//! Tautomer enumeration and the canonical tautomer. The parity with RDKit is
//! measured on external molecules by `tools/tautomer-reference`.
use std::collections::BTreeSet;

use kekule::diagnostics::Cancellation;
use kekule::molecule::Molecule;
use kekule::topology::TopologyEditor;
use kekule::topology::AtomIndex;
use kekule::parallel::Run;
use kekule::smiles::{self, SmilesWriteOptions};
use kekule::tautomers::{
    canonical_tautomer, enumerate_tautomers, enumerate_tautomers_with, TautomerCompletion,
    TautomerError, TautomerOptions, TautomerSet, TautomerTransform,
};

fn parse(source: &str) -> Molecule {
    smiles::to_molecules(source).unwrap().pop().unwrap()
}

fn canonical(molecule: &Molecule) -> String {
    let mut molecule = molecule.clone();
    molecule.perceive().unwrap();
    smiles::write(&molecule, SmilesWriteOptions::canonical())
        .map(|(text, _)| text)
        .unwrap()
}

fn atom(index: u32) -> AtomIndex {
    AtomIndex::new(index)
}

fn enumerate(source: &str) -> TautomerSet {
    enumerate_tautomers(&parse(source), &TautomerOptions::default()).unwrap()
}

fn names(set: &TautomerSet) -> BTreeSet<String> {
    (set.tautomers().iter())
        .map(|tautomer| canonical(tautomer.molecule()))
        .collect()
}

fn expect(source: &str, expected: &[&str]) {
    let expected = expected
        .iter()
        .map(|text| canonical(&parse(text)))
        .collect();
    assert_eq!(names(&enumerate(source)), expected, "{source}");
}

#[test]
fn each_kind_of_shift_is_enumerated() {
    // Keto and enol, over one bond and over a double bond.
    expect("CC(C)=O", &["CC(C)=O", "C=C(C)O"]);
    // Amide and imidic acid.
    expect("CNC=O", &["CNC=O", "CN=CO"]);
    // Imine and enamine.
    expect("CC=N", &["CC=N", "C=CN"]);
    // Nitroso and oxime.
    expect("CN=O", &["CN=O", "C=NO"]);
    // Nitro and aci-nitro.
    expect("C[N+](=O)[O-]", &["C[N+](=O)[O-]", "C=[N+](O)[O-]"]);
    // Annular nitrogen of an azole, and lactam with lactim.
    expect("Cc1cc[nH]n1", &["Cc1cc[nH]n1", "Cc1ccn[nH]1"]);
    expect(
        "O=c1cccc[nH]1",
        &["O=c1cccc[nH]1", "Oc1ccccn1", "O=C1CC=CC=N1"],
    );
    // No allenol is made of an enone.
    expect("C=CC=O", &["C=CC=O"]);
    // Cyanate and isocyanate, phosphite and phosphonate.
    expect("OC#N", &["OC#N", "N=C=O"]);
    expect("CP(C)O", &["CP(C)O", "CP(C)=O"]);
    // Guanidine.
    expect("CNC(N)=N", &["CNC(N)=N", "CN=C(N)N"]);
}

#[test]
fn a_molecule_without_mobile_hydrogens_is_its_own_canonical_tautomer() {
    let set = enumerate("CN(C)c1ccccc1");
    assert_eq!(set.completion(), TautomerCompletion::Complete);
    let [only] = set.tautomers() else {
        panic!("one tautomer");
    };
    assert!(only.steps().is_empty() && only.moved_hydrogens().is_empty());
    assert!(set.cleared_stereo().is_empty());
}

#[test]
fn atom_maps_moved_hydrogens_and_steps_refer_to_the_input() {
    // C0 C1(=O2) N3 C4
    let input = parse("CC(=O)NC");
    let set = enumerate("CC(=O)NC");
    let imidic = (set.tautomers().iter())
        .find(|tautomer| canonical(tautomer.molecule()) == canonical(&parse("CC(O)=NC")))
        .unwrap();

    let identity = input.atom_ids().map(Some).collect::<Vec<_>>();
    assert_eq!(imidic.atom_map(), identity);
    let [moved] = imidic.moved_hydrogens() else {
        panic!("one hydrogen moved");
    };
    assert_eq!(
        (moved.from(), moved.to(), moved.hydrogen()),
        (atom(3), atom(2), None)
    );
    let [step] = imidic.steps() else {
        panic!("one step");
    };
    assert_eq!(step.transform(), TautomerTransform::HeteroatomShift13);
    assert_eq!(step.atoms(), [atom(3), atom(1), atom(2)]);
    assert!(!step.is_reversed());
}

#[test]
fn a_hydrogen_atom_moves_as_an_atom() {
    let input = parse("[H]C([H])([H])C(=O)N([H])C([H])([H])[H]");
    let set = enumerate_tautomers(&input, &TautomerOptions::default()).unwrap();
    for tautomer in &set.tautomers()[1..] {
        let molecule = tautomer.molecule();
        assert_eq!(molecule.atom_count(), input.atom_count());
        for moved in tautomer.moved_hydrogens() {
            let removed = moved.hydrogen().expect("hydrogens are atoms");
            assert!(!tautomer.atom_map().contains(&Some(removed)));
        }
        let added = tautomer.atom_map().iter().filter(|atom| atom.is_none());
        assert_eq!(added.count(), tautomer.moved_hydrogens().len());
        // Every atom kept has its element.
        for (id, source) in molecule.atom_ids().zip(tautomer.atom_map()) {
            if let Some(source) = source {
                assert_eq!(
                    molecule.atom(id).unwrap().element(),
                    input.atom(*source).unwrap().element()
                );
            }
        }
    }
    // Written with implicit hydrogens, the set is that of the plain input.
    assert_eq!(
        set.tautomers().len(),
        enumerate("CC(=O)NC").tautomers().len()
    );
}

#[test]
fn every_tautomer_gives_the_same_set_and_canonical_tautomer() {
    for source in [
        "CC1=C(O)CCC1",
        "N=C(N)NCC(=O)O",
        "O=c1cccc[nH]1",
        // Forward transforms alone do not lead back from the 5H-form.
        "c1ccc2[nH]cnc2c1",
        // Charged and zwitterionic molecules.
        "[NH3+]CC(=O)[O-]",
        "C[n+]1cc[nH]c1N",
        // The label of one ring atom means nothing without the other's.
        "NC(=N)NC[C@@H]1CC[C@@H](CC1)C(O)=O",
    ] {
        let set = enumerate(source);
        assert_eq!(set.completion(), TautomerCompletion::Complete, "{source}");
        let (all, best) = (names(&set), canonical(set.canonical().molecule()));
        assert_eq!(all.len(), set.tautomers().len(), "{source}");
        for tautomer in set.tautomers() {
            let name = canonical(tautomer.molecule());
            assert_eq!(tautomer.canonical_smiles(), Some(name.as_str()), "{source}");
            let back = enumerate_tautomers(tautomer.molecule(), &TautomerOptions::default());
            let back = back.unwrap();
            assert_eq!(names(&back), all, "{source} from {name}");
            assert_eq!(
                canonical(back.canonical().molecule()),
                best,
                "{source} from {name}"
            );
            let alone = canonical_tautomer(tautomer.molecule(), &TautomerOptions::default());
            assert_eq!(canonical(alone.unwrap().tautomer().molecule()), best);
        }
    }
}

#[test]
fn the_result_does_not_depend_on_atom_order_or_perception() {
    let sources = ["Nc1nc2[nH]cnc2c(=O)[nH]1", "[nH]1cnc2c1nc(N)[nH]c2=O"];
    let [first, second] = sources.map(enumerate);
    assert_eq!(names(&first), names(&second));
    assert_eq!(
        canonical(first.canonical().molecule()),
        canonical(second.canonical().molecule())
    );
    let mut perceived = parse(sources[0]);
    perceived.perceive().unwrap();
    let again = enumerate_tautomers(&perceived, &TautomerOptions::default()).unwrap();
    let order = |set: &TautomerSet| {
        (set.tautomers().iter())
            .map(|tautomer| tautomer.canonical_smiles().unwrap().to_owned())
            .collect::<Vec<_>>()
    };
    assert_eq!(order(&first), order(&again));
}

#[test]
fn one_way_transforms_are_undone_unless_told_otherwise() {
    // RDKit's transforms lead from other forms to benzimidazole, not back.
    let source = "c1ccc2[nH]cnc2c1";
    let one_way = TautomerOptions::default().with_reversible(false);
    let forward = enumerate_tautomers(&parse(source), &one_way).unwrap();
    let both = enumerate(source);
    assert!(names(&forward).is_subset(&names(&both)));
    assert!(forward.tautomers().len() < both.tautomers().len());
    assert!((forward.tautomers().iter())
        .flat_map(|tautomer| tautomer.steps())
        .all(|step| !step.is_reversed()));
    let undone = (both.tautomers().iter())
        .flat_map(|tautomer| tautomer.steps())
        .find(|step| step.is_reversed());
    assert!(undone.is_some());
}

/// An enol has a double bond without a configuration between two with one,
/// which bond directions cannot state.
#[test]
fn a_double_bond_without_configuration_between_two_with_one_is_told_apart() {
    let every = enumerate("C/C=C/CC(=O)/C=C/C");
    assert_eq!(every.completion(), TautomerCompletion::Complete);

    // Without the vinylogous transforms the outer two keep theirs.
    let kept = [TautomerTransform::KetoEnol, TautomerTransform::EnolKeto];
    let others = (TautomerTransform::ALL.iter().copied()).filter(|one| !kept.contains(one));
    let options = TautomerOptions::default().with_excluded_transforms(others);
    let set = enumerate_tautomers(&parse("C/C=C/CC(=O)/C=C/C"), &options).unwrap();
    let [ketone, enol] = set.tautomers() else {
        panic!("{:?}", names(&set));
    };
    assert_eq!(ketone.canonical_smiles(), Some("C/C=C/CC(=O)/C=C/C"));
    assert_eq!(enol.canonical_smiles(), None);
    assert_eq!(enol.molecule().stereo_elements().count(), 2);
    let again = enumerate_tautomers(enol.molecule(), &options).unwrap();
    assert_eq!(again.tautomers().len(), 2);
    assert_eq!(
        again.canonical().canonical_smiles(),
        ketone.canonical_smiles()
    );
}

#[test]
fn stereo_that_a_transform_destroys_is_cleared_and_the_rest_stays() {
    // C1 is alpha to the ketone, C5 is not.
    let input = parse("C[C@H](F)C(=O)CC[C@H](F)Cl");
    let set = enumerate_tautomers(&input, &TautomerOptions::default()).unwrap();
    assert_eq!(set.cleared_stereo().len(), 1);
    assert!(set.tautomers().len() > 1);
    for tautomer in set.tautomers() {
        assert_eq!(tautomer.molecule().stereo_elements().count(), 1);
    }
    // The input's double bond becomes single in its tautomer.
    let set = enumerate("C/C=C(/C)O");
    assert_eq!(set.cleared_stereo().len(), 1);
    // Nothing moves, so nothing is cleared.
    let set = enumerate("C/C=C/[C@H](F)Cl");
    assert!(set.cleared_stereo().is_empty());
    assert_eq!(set.canonical().molecule().stereo_elements().count(), 2);
}

#[test]
fn fixed_atoms_and_excluded_transforms_are_left_alone() {
    let input = parse("NC(=N)CCC(C)=O");
    let count = |options: TautomerOptions| {
        let set = enumerate_tautomers(&input, &options).unwrap();
        names(&set).len()
    };
    let all = count(TautomerOptions::default());
    // The ketone alone, once its carbonyl carbon is fixed.
    let fixed = TautomerOptions::default().with_fixed_atoms([atom(5)]);
    let set = enumerate_tautomers(&input, &fixed).unwrap();
    assert!(names(&set).len() < all);
    for tautomer in set.tautomers() {
        for step in tautomer.steps() {
            assert!(!step.atoms().contains(&atom(5)));
        }
    }
    // Only the amidine may move.
    let amidine = TautomerOptions::default().with_mobile_atoms([atom(0), atom(1), atom(2)]);
    assert_eq!(count(amidine), 1);
    let nothing = TautomerOptions::default().with_mobile_atoms([]);
    assert_eq!(count(nothing), 1);
    let excluded = TautomerOptions::default().with_excluded_transforms(TautomerTransform::ALL);
    assert_eq!(count(excluded), 1);
}

#[test]
fn a_fixed_atom_tells_symmetric_forms_apart() {
    // The two forms of 4,5-dimethylimidazole are one until a methyl is fixed.
    let input = parse("Cc1nc[nH]c1C");
    let count = |options: TautomerOptions| {
        let set = enumerate_tautomers(&input, &options).unwrap();
        set.tautomers().len()
    };
    let one_methyl = TautomerOptions::default().with_fixed_atoms([atom(0)]);
    let both = TautomerOptions::default().with_fixed_atoms([atom(0), atom(6)]);
    assert_eq!(
        [TautomerOptions::default(), one_methyl, both].map(count),
        [1, 2, 1]
    );
}

#[test]
fn a_fixed_hydrogen_atom_stands_for_its_parent() {
    let input = parse("CC(=O)N([H])C");
    let options = TautomerOptions::default().with_fixed_atoms([atom(4)]);
    let set = enumerate_tautomers(&input, &options).unwrap();
    assert!(set.tautomers().iter().all(|tautomer| tautomer
        .moved_hydrogens()
        .iter()
        .all(|moved| moved.from() != atom(3))));
}

#[test]
fn an_atom_the_molecule_lacks_is_reported() {
    let options = TautomerOptions::default().with_fixed_atoms([atom(9)]);
    let error = enumerate_tautomers(&parse("CC"), &options).unwrap_err();
    assert!(matches!(error, TautomerError::InvalidAtom(id) if id == atom(9)));
    assert_eq!(
        error.to_string(),
        "Cannot restrict tautomers to or from atom 9. The molecule does not have it."
    );
}

#[test]
fn limits_and_cancellation_stop_the_enumeration() {
    let input = parse("Oc1nc(N)nc2[nH]cnc12");
    let few = TautomerOptions::default().with_max_tautomers(3);
    let set = enumerate_tautomers(&input, &few).unwrap();
    assert_eq!(set.completion(), TautomerCompletion::MaxTautomers);
    assert_eq!(set.tautomers().len(), 3);
    let once = TautomerOptions::default().with_max_transforms(1);
    let set = enumerate_tautomers(&input, &once).unwrap();
    assert_eq!(set.completion(), TautomerCompletion::MaxTransforms);
    assert_eq!(set.tautomers().len(), 1);

    let cancellation = Cancellation::new(|| true);
    let run = Run::default().with_cancellation(&cancellation);
    let error = enumerate_tautomers_with(&input, &TautomerOptions::default(), run).unwrap_err();
    assert!(matches!(error, TautomerError::Cancelled(_)));
}

#[test]
fn deuterium_stays_where_it_is() {
    let set = enumerate("[2H]OC=C");
    assert_eq!(set.tautomers().len(), 1);
}

#[test]
fn bonds_smiles_cannot_state_do_not_stop_enumeration() {
    let mut editor: TopologyEditor = parse("CC(=O)NC.[Zn+2]").to_editor();
    // A zinc coordinated by the carbonyl oxygen.
    editor = {
        let mut amide = parse("CC(=O)NC").to_editor();
        let zinc = amide
            .add_atom(editor.atoms().next().unwrap().1.clone())
            .unwrap();
        amide
            .add_bond(atom(2), zinc, kekule::molecule::BondOrder::Dative)
            .unwrap();
        amide
    };
    let set = enumerate_tautomers(&editor.finish().unwrap(), &TautomerOptions::default()).unwrap();
    assert!(set
        .tautomers()
        .iter()
        .all(|tautomer| tautomer.canonical_smiles().is_none()));
}

#[test]
fn transform_names_read_back() {
    for transform in TautomerTransform::ALL {
        assert_eq!(transform.name().parse(), Ok(transform));
    }
}
