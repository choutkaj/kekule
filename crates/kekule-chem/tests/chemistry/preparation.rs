//! The shared preparation of private copies for atom typing and charging.

use kekule_chem::diagnostics::{ChemistryError, ChemistryErrorKind};
use kekule_chem::perception::{prepare, Perceived, Perception, PreparationPolicy};
use kekule_chem::smiles;
use kekule_core::molecule::BondOrder;
use kekule_core::topology::RepeatedSeparation;
use kekule_core::topology::Topology;

/// [`prepare`] of the one molecule of `topology`.
fn prepare_molecule(
    topology: &Topology,
    policy: PreparationPolicy,
) -> Result<(Topology, Perception), ChemistryError> {
    assert_eq!(topology.molecule_count(), 1);
    prepare(topology.molecule(0).unwrap(), policy)
}

fn molecule(text: &str) -> Topology {
    smiles::read(text, &Default::default()).unwrap().topology
}

fn formal_charges(molecule: &Topology) -> Vec<i8> {
    molecule
        .atoms()
        .map(|(_, atom)| atom.formal_charge())
        .collect()
}

#[test]
fn pentavalent_nitrogen_is_separated_on_a_perceived_copy() {
    let input = molecule("[H]C([H])([H])N(=O)=O");
    let (prepared, perception) = prepare_molecule(&input, PreparationPolicy::default()).unwrap();
    assert_eq!(formal_charges(&prepared), [0, 0, 0, 0, 1, -1, 0]);
    assert!(perception.aromaticity().is_some());
    assert!(prepared.atom_ids().eq(input.atom_ids()));
    // The input is not changed.
    assert_eq!(formal_charges(&input), [0; 7]);
}

/// The orders of bonds whose order preparation changed.
fn changed_orders(input: &Topology, prepared: &Topology) -> Vec<(usize, BondOrder)> {
    input
        .bonds()
        .zip(prepared.bonds())
        .filter(|((_, before), (_, after))| before.order() != after.order())
        .map(|((id, _), (_, after))| (id.index(), after.order()))
        .collect()
}

#[test]
fn pentavalent_nitrogen_oxides_and_azides_are_charge_separated() {
    // H0 C1 H2 H3 N4 (=O5) =O6.
    let nitro = molecule("[H]C([H])([H])N(=O)=O");
    let (prepared, _) = prepare_molecule(&nitro, PreparationPolicy::default()).unwrap();
    assert_eq!(changed_orders(&nitro, &prepared), [(4, BondOrder::Single)]);
    // H0 C1 H2 H3 N4 =N5 #N6: the central nitrogen separates its triple
    // bond's charge.
    let azide = molecule("[H]C([H])([H])N=N#N");
    let (prepared, _) = prepare_molecule(&azide, PreparationPolicy::default()).unwrap();
    assert_eq!(formal_charges(&prepared), [0, 0, 0, 0, 0, 1, -1]);
    assert_eq!(changed_orders(&azide, &prepared), [(5, BondOrder::Double)]);
}

#[test]
fn phosphorus_ylide_oxides_are_charge_separated() {
    // H0 C1 H2 H3 P4 (=O5) =C6: the oxygen takes the charge and the ylide
    // bond stays double.
    let ylide = molecule("[H]C([H])([H])P(=O)=C([H])[H]");
    let (prepared, _) = prepare_molecule(&ylide, PreparationPolicy::default()).unwrap();
    assert_eq!(formal_charges(&prepared)[4..6], [1, -1]);
    assert_eq!(changed_orders(&ylide, &prepared), [(4, BondOrder::Single)]);
    // An already separated or ordinary molecule is only perceived.
    let water = molecule("[H]O[H]");
    Perception::of(&water).unwrap();
    assert_eq!(
        prepare_molecule(&water, PreparationPolicy::default())
            .unwrap()
            .0,
        water
    );
}

#[test]
fn by_default_a_nitrogen_is_charge_separated_once() {
    // O0=N1#N2: separating N=O leaves nitrous oxide, [O-][N+]#N, neutral and
    // with no hydrogens to add.
    let input = molecule("O=N#N");
    let (prepared, _) = prepare_molecule(&input, PreparationPolicy::default()).unwrap();
    assert_eq!(formal_charges(&prepared), [-1, 1, 0]);
    assert_eq!(changed_orders(&input, &prepared), [(0, BondOrder::Single)]);
}

#[test]
fn without_separation_strict_perception_rejects_pentavalent_nitrogen() {
    let policy = PreparationPolicy {
        pnictogen_separation: None,
        ..PreparationPolicy::default()
    };
    let error = prepare_molecule(&molecule("[H]C([H])([H])N(=O)=O"), policy).unwrap_err();
    // The perception failure is the error itself; the message names the step.
    let ChemistryErrorKind::InvalidValence(violations) = error.kind() else {
        panic!("{error:?}");
    };
    assert_eq!(violations.len(), 1);
    assert_eq!(
        error.to_string(),
        "Cannot perceive valence. Atom 4 has valence 5, more than the allowed 3."
    );
}

#[test]
fn permissive_valence_accepts_what_the_strict_model_rejects() {
    let policy = PreparationPolicy {
        pnictogen_separation: None,
        permissive_valence: true,
        ..PreparationPolicy::default()
    };
    let (_, perception) = prepare_molecule(&molecule("FCl(F)F"), policy).unwrap();
    assert!(perception.valence().is_some());
    assert!(perception.aromaticity().is_none());
    assert!(prepare_molecule(&molecule("FCl(F)F"), PreparationPolicy::default()).is_err());
}

#[test]
fn separating_like_rdkit_must_keep_the_total_charge() {
    let policy = PreparationPolicy {
        pnictogen_separation: Some(RepeatedSeparation::LikeRdkit),
        ..PreparationPolicy::default()
    };
    let error = prepare_molecule(&molecule("O=N#N"), policy).unwrap_err();
    assert_eq!(
        error.kind(),
        &ChemistryErrorKind::ChargeChanged {
            before: 0,
            after: -1
        }
    );
    assert_eq!(
        error.to_string(),
        "Separating the charges of pentavalent nitrogen changes the total charge from 0 to -1."
    );
    let (skipped, _) = prepare_molecule(&molecule("O=N#N"), PreparationPolicy::default()).unwrap();
    assert_eq!(skipped.formal_charge(), 0);
}

#[test]
fn implicit_hydrogens_are_rejected_naming_every_atom() {
    let error = prepare_molecule(&molecule("CO"), PreparationPolicy::default()).unwrap_err();
    assert!(matches!(
        error.kind(),
        ChemistryErrorKind::ImplicitHydrogens(atoms) if atoms.len() == 2
    ));
    assert_eq!(
        error.to_string(),
        "Atoms 0 and 1 have implicit hydrogens. Add them as explicit atoms."
    );
}

#[test]
fn radicals_are_rejected_only_when_the_policy_says_so() {
    let methyl = molecule("[H][C]([H])[H]");
    assert!(prepare_molecule(&methyl, PreparationPolicy::default()).is_ok());
    let policy = PreparationPolicy {
        radicals_rejected: true,
        ..PreparationPolicy::default()
    };
    let error = prepare_molecule(&methyl, policy).unwrap_err();
    assert!(matches!(error.kind(), ChemistryErrorKind::Radicals(_)));
    assert_eq!(error.to_string(), "Atom 1 is a radical.");
    // A bare metal ion is no radical.
    assert!(prepare_molecule(&molecule("[Cu+2]"), policy).is_ok());
}

#[test]
fn errors_stay_small() {
    assert!(std::mem::size_of::<ChemistryError>() <= 120);
}

/// The policy OpenFF NAGL reads molecules with, which RDKit sanitized.
fn like_nagl() -> PreparationPolicy {
    PreparationPolicy {
        pnictogen_separation: Some(RepeatedSeparation::LikeRdkit),
        radicals_rejected: true,
        ..PreparationPolicy::default()
    }
}

// Expected graphs are RDKit's sanitized forms, which upstream identifies.
// Canonical SMILES without atom maps compare the graphs.
fn same_graph(prepared: &Topology, expected: &str) -> bool {
    let canonical = |molecule: &Topology| {
        let mut editor = molecule.edit();
        for id in molecule.atom_ids() {
            editor.atom_mut(id).unwrap().set_atom_map(None);
        }
        let (unmapped, _) = editor.finish().unwrap();
        let perception = Perception::of(&unmapped).unwrap();
        smiles::write(
            Perceived::new(&unmapped, &perception).unwrap(),
            smiles::SmilesWriteOptions::canonical(),
        )
        .map(|(text, _)| text)
        .unwrap()
    };
    canonical(prepared) == canonical(&molecule(expected))
}

#[test]
fn like_nagl_neutral_valence_five_nitrogen_matches_charge_separated_input() {
    for (s, expected) in [
        ("[H:4][N:2](=[O:1])=[O:3]", "[H][N+](=O)[O-]"),
        ("[H:4][N:2](#[N:3])[F:1]", "[H][N+](=[N-])F"),
    ] {
        let input = molecule(s);
        let (prepared, _) = prepare_molecule(&input, like_nagl()).unwrap();
        assert!(same_graph(&prepared, expected), "{s}");
        assert!(input.atoms().all(|(_, a)| a.formal_charge() == 0));
    }
}

#[test]
fn like_nagl_the_ash_phosphorus_entry_matches_rdkit_without_mutating_input() {
    let input = molecule("[H:5][N:3]=[P:2](=[O:1])[H:4]");
    let (normalized, _) = prepare_molecule(&input, like_nagl()).unwrap();
    assert!(same_graph(&normalized, "[H]N=[P+]([H])[O-]"));
    assert!(input.atoms().all(|(_, a)| a.formal_charge() == 0));
    assert!(input.atom_ids().eq(normalized.atom_ids()));
    assert_eq!(input.formal_charge(), normalized.formal_charge());
}

#[test]
fn a_nitrogen_counts_its_bonds_and_hydrogens_as_rdkit_does() {
    // The fixed hydrogen makes nitrogen 0 five-valent, so the molecule is
    // perceived and that hydrogen is named.
    let error = prepare_molecule(&molecule("[NH](=O)=O"), like_nagl()).unwrap_err();
    assert_eq!(
        error.kind(),
        &ChemistryErrorKind::ImplicitHydrogens([kekule_core::topology::AtomIndex::new(0)].into())
    );
    assert_eq!(
        error.to_string(),
        "Atom 0 has implicit hydrogens. Add them as explicit atoms."
    );
    // H0 C1 H2 H3 N4 O5 O6 Fe7: a donated pair and a zero-order bond are no
    // valence of the nitrogen.
    let nitro = molecule("[H]C([H])([H])N(=O)(=O)[Fe]");
    for order in [BondOrder::Dative, BondOrder::Zero] {
        let mut editor = nitro.edit();
        let bond = nitro
            .bond_between(
                kekule_core::topology::AtomIndex::new(4),
                kekule_core::topology::AtomIndex::new(7),
            )
            .expect("bonded");
        editor.set_bond_order(bond, order).unwrap();
        let (prepared, _) = prepare_molecule(&editor.finish().unwrap().0, like_nagl()).unwrap();
        assert_eq!(
            formal_charges(&prepared),
            [0, 0, 0, 0, 1, -1, 0, 0],
            "{order:?}"
        );
    }
}
