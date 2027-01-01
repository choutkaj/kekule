//! Standard forms of records. The parity with RDKit is measured on external
//! molecules by `tools/tautomer-reference`.
use kekule_chem::perception::Perception;
use kekule_chem::smiles::{self, SmilesWriteOptions};
use kekule_chem::standardization::{
    neutral_parent, standardize, standardize_with, NormalizationRule, Standardization,
    StandardizationChange, StandardizationOptions, StandardizationStep,
};
use kekule_core::topology::AtomIndex;
use kekule_core::topology::Topology;

fn canonical(molecule: &Topology) -> String {
    let perception = Perception::perceive(molecule).unwrap();
    smiles::write_with((molecule, &perception), &SmilesWriteOptions::canonical()).unwrap()
}

fn text(source: &str) -> String {
    let mut parts = (smiles::read(source).unwrap().molecules())
        .map(|part| canonical(&part.to_topology().0))
        .collect::<Vec<_>>();
    parts.sort();
    parts.join(".")
}

fn run(source: &str, options: &StandardizationOptions) -> Standardization {
    standardize_with(&smiles::read(source).unwrap(), options).unwrap()
}

fn written(result: &Standardization) -> String {
    let mut parts = (result.topology.molecules())
        .map(|part| canonical(&part.to_topology().0))
        .collect::<Vec<_>>();
    parts.sort();
    parts.join(".")
}

fn only(step: StandardizationStep) -> StandardizationOptions {
    StandardizationOptions {
        steps: vec![step],
        ..StandardizationOptions::default()
    }
}

fn expect(source: &str, options: &StandardizationOptions, expected: &str) {
    assert_eq!(written(&run(source, options)), text(expected), "{source}");
}

#[test]
fn functional_groups_are_written_one_way() {
    let normalize = only(StandardizationStep::Normalize);
    for (source, expected, rule) in [
        ("CN(=O)=O", "C[N+](=O)[O-]", NormalizationRule::Nitro),
        (
            "C[S+2]([O-])([O-])C",
            "CS(C)(=O)=O",
            NormalizationRule::Sulfone,
        ),
        ("CS(C)=O", "C[S+](C)[O-]", NormalizationRule::Sulfoxide),
        ("CN=N#N", "CN=[N+]=[N-]", NormalizationRule::Azide),
        ("C=N#N", "C=[N+]=[N-]", NormalizationRule::Diazo),
        (
            "C[N-]C=[N+](C)C",
            "CN=CN(C)C",
            NormalizationRule::Recombine13,
        ),
        ("C[C+](N)N", "CC(N)=[NH2+]", NormalizationRule::Amidinium),
        (
            "C[N-]c1cccc[n+]1C",
            "CN=c1ccccn1C",
            NormalizationRule::Recombine13AromaticCation,
        ),
        (
            "[O-][n+]1ccccc1",
            "[O-][n+]1ccccc1",
            NormalizationRule::PyridineOxide,
        ),
    ] {
        let result = run(source, &normalize);
        assert_eq!(written(&result), text(expected), "{source}");
        let rules = (result.changes.iter())
            .map(|change| match change {
                StandardizationChange::Normalized { rule, .. } => *rule,
                other => panic!("{source}: {other:?}"),
            })
            .collect::<Vec<_>>();
        if source == expected {
            assert!(rules.is_empty(), "{source}");
        } else {
            assert_eq!(rules, [rule], "{source}");
        }
    }
}

#[test]
fn a_change_names_the_input_atoms_it_touched() {
    let result = run("O.CC(C)CN(=O)=O", &only(StandardizationStep::Normalize));
    let [StandardizationChange::Normalized { atoms, .. }] = result.changes.as_slice() else {
        panic!("one rule applies");
    };
    // The water is atom 0, so the nitro group's atoms are 5, 6 and 7.
    let atoms = atoms.iter().map(|atom| atom.index()).collect::<Vec<_>>();
    assert_eq!(atoms[0], 5);
    assert!(atoms.contains(&6) && atoms.contains(&7));
}

#[test]
fn a_standard_record_comes_back_unchanged() {
    let input = smiles::read("CC(=O)Nc1ccc(O)cc1").unwrap();
    let result = standardize(&input).unwrap();
    assert!(result.changes.is_empty());
    assert_eq!(&result.topology, &input);
    assert!(result.topology.shares_layout(&input));
}

#[test]
fn sulfoxide_stereo_survives_normalization() {
    let result = run("CC[S@](C)=O", &only(StandardizationStep::Normalize));
    assert_eq!(result.changes.len(), 1);
    assert_eq!(result.topology.stereo_elements().count(), 1);
}

#[test]
fn protons_leave_the_strongest_acids() {
    let reionize = only(StandardizationStep::Reionize);
    expect(
        "C1=C(C=CC(=C1)[S]([O-])=O)[S](O)(=O)=O",
        &reionize,
        "O=S(O)c1ccc(S(=O)(=O)[O-])cc1",
    );
    expect("[Na].O=C(O)c1ccccc1", &reionize, "[Na+].O=C([O-])c1ccccc1");
    expect("[Na].[Cl]", &reionize, "[Na+].[Cl-]");
    // A proton moves between components.
    let result = run("CC(=O)O.CC[O-]", &reionize);
    assert_eq!(written(&result), text("CC(=O)[O-].CCO"));
    let [StandardizationChange::ProtonMoved {
        from,
        from_group,
        to,
        to_group,
    }] = result.changes.as_slice()
    else {
        panic!("one proton moves");
    };
    // The acid's hydroxyl oxygen is atom 3; the ethoxide oxygen is atom 6.
    assert_eq!((from.index(), to.index()), (3, 6));
    assert_eq!(
        (*from_group, *to_group),
        ("-CO2H", "-OH (aliphatic alcohol)")
    );
}

#[test]
fn the_order_of_atoms_and_components_does_not_choose_among_equal_groups() {
    let reionize = only(StandardizationStep::Reionize);
    let neutralize = only(StandardizationStep::Neutralize);
    for (options, sources) in [
        (
            &reionize,
            ["[Na].OC(=O)CC(C)C(O)=O", "OC(=O)C(C)CC(O)=O.[Na]"],
        ),
        (
            &neutralize,
            [
                "C[N+](C)(C)CC(C(=O)[O-])CC(=O)[O-]",
                "[O-]C(=O)CC(C([O-])=O)C[N+](C)(C)C",
            ],
        ),
    ] {
        let [first, second] = sources.map(|source| written(&run(source, options)));
        assert_eq!(first, second);
    }
}

#[test]
fn charges_that_hydrogens_can_remove_are_removed() {
    let neutralize = only(StandardizationStep::Neutralize);
    expect("C[NH3+]", &neutralize, "CN");
    expect("CC(=O)[O-]", &neutralize, "CC(=O)O");
    expect("[NH3+]CC(=O)[O-]", &neutralize, "NCC(=O)O");
    expect("C[N+](=O)[O-]", &neutralize, "C[N+](=O)[O-]");
    // A betaine is neutral as it is; one of two carboxylates balances it.
    expect(
        "C[N+](C)(C)CC(=O)[O-]",
        &neutralize,
        "C[N+](C)(C)CC(=O)[O-]",
    );
    // So does one carboxylate beside two such cations.
    let excess = "C[N+](C)(C)CC[N+](C)(C)CC(=O)[O-]";
    expect(excess, &neutralize, excess);
    let all = StandardizationOptions {
        neutralize_all: true,
        ..neutralize.clone()
    };
    expect("C[N+](C)(C)CC(=O)[O-]", &all, "C[N+](C)(C)CC(=O)O");
    // Hydrides move unless only protons may.
    expect("[BH4-]", &neutralize, "B");
    expect("C[CH+]C", &neutralize, "CCC");
    // A cation without a hydrogen, such as a triarylmethyl dye, stays.
    expect("C[C+](C)C", &neutralize, "C[C+](C)C");
    expect("C[C+](C)C", &all, "C[C+](C)C");
    let protons = StandardizationOptions {
        protonation_only: true,
        ..neutralize
    };
    expect("[BH4-]", &protons, "[BH4-]");
    expect("C[CH+]C", &protons, "C[CH+]C");
}

#[test]
fn salts_solvents_and_smaller_components_are_removed() {
    let salts = only(StandardizationStep::RemoveSaltsAndSolvents);
    let result = run("CCCCCCN.Cl.O.c1ccncc1", &salts);
    assert_eq!(written(&result), text("CCCCCCN"));
    // The kept molecule's atoms are the first input molecule's.
    let input = smiles::read("CCCCCCN.Cl.O.c1ccncc1").unwrap();
    assert!(result.source_atoms.iter().all(|atom| input
        .molecule_of(atom.unwrap())
        .unwrap()
        .index()
        == 0));
    let names = (result.changes.iter())
        .map(|change| match change {
            StandardizationChange::Removed { molecule, name } => (*molecule, name.unwrap()),
            other => panic!("{other:?}"),
        })
        .collect::<Vec<_>>();
    assert_eq!(
        names,
        [(1, "chlorine"), (2, "water/hydroxide"), (3, "pyridine")]
    );
    // Something always stays.
    expect("[Na+].[Cl-]", &salts, "[Na+]");

    let largest = only(StandardizationStep::KeepLargestFragment);
    expect("CCO.CCCN", &largest, "CCCN");
    let result = run("CCO.CCCN", &largest);
    assert!(matches!(
        result.changes.as_slice(),
        [StandardizationChange::Removed {
            molecule: 0,
            name: None
        }]
    ));
    expect("CC.O=[Pb]=O", &largest, "CC");
    expect("OS(=O)(=O)O.CC", &largest, "CC");
    let organic = StandardizationOptions {
        prefer_organic: true,
        ..largest
    };
    expect("[Na+].F[P-](F)(F)(F)(F)F.C", &organic, "C");
}

#[test]
fn the_neutral_parent_is_one_form_for_every_salt_of_an_acid() {
    for source in [
        "CC(C)c1ccccc1C(=O)O",
        "CC(C)c1ccccc1C(=O)[O-].[Na+]",
        "[K].CC(C)c1ccccc1C(=O)O",
        "CC(C)c1ccccc1C(=O)O.CS(C)=O.O",
    ] {
        let parent = neutral_parent(&smiles::read(source).unwrap()).unwrap();
        assert_eq!(written(&parent), "CC(C)c1ccccc1C(=O)O", "{source}");
    }
}

#[test]
fn the_default_keeps_every_component_and_its_charge() {
    for (source, expected) in [
        ("[Na+].CC(=O)[O-]", "[Na+].CC(=O)[O-]"),
        ("[K].CC(=O)O.O", "[K+].CC(=O)[O-].O"),
        ("C[NH3+].[Cl-].CN(=O)=O", "C[NH3+].[Cl-].C[N+](=O)[O-]"),
    ] {
        let result = standardize(&smiles::read(source).unwrap()).unwrap();
        assert_eq!(written(&result), text(expected), "{source}");
    }
}

/// Normalization comes first and separates the charges of the solvent.
#[test]
fn dimethyl_sulfoxide_is_a_solvent_in_either_form() {
    let salts = only(StandardizationStep::RemoveSaltsAndSolvents);
    for solvent in ["CS(C)=O", "C[S+](C)[O-]"] {
        let source = format!("CCF.{solvent}");
        expect(&source, &salts, "CCF");
        expect(&source, &StandardizationOptions::neutral_parent(), "CCF");
    }
    expect("CCF.CS(C)(=O)=O", &salts, "CCF.CS(C)(=O)=O");
}

#[test]
fn hydrogen_atoms_are_added_and_removed_as_atoms() {
    let neutralize = only(StandardizationStep::Neutralize);
    let result = run("[H]C([H])([H])[N+]([H])([H])[H]", &neutralize);
    assert_eq!(result.topology.molecule_count(), 1);
    assert_eq!(result.topology.atom_count(), 7);
    assert_eq!(result.source_atoms.iter().flatten().count(), 7);
    // The highest numbered hydrogen went.
    assert!(!result.source_atoms.contains(&Some(AtomIndex::new(7))));

    let result = run("[H]C([H])([H])[O-]", &neutralize);
    assert_eq!(result.topology.molecule_count(), 1);
    assert_eq!(result.topology.atom_count(), 6);
    assert_eq!(
        result
            .source_atoms
            .iter()
            .filter(|atom| atom.is_none())
            .count(),
        1
    );
}

#[test]
fn steps_and_rules_read_back_by_name() {
    for step in StandardizationStep::ALL {
        assert_eq!(step.name().parse(), Ok(step));
    }
    for rule in NormalizationRule::ALL {
        assert_eq!(rule.name().parse(), Ok(rule));
    }
}
