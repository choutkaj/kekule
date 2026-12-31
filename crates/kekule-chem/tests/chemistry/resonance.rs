use kekule_chem::{
    diagnostics::ChemistryErrorKind,
    perception::aromaticity::{AromaticityModel, AromaticityOptions},
    perception::conjugation::*,
    perception::resonance::*,
    perception::{self, Perceived, Perception, PerceptionStep},
    smiles,
};
use kekule_core::{
    molecule::*,
    topology::{AtomIndex, BondIndex, Topology, TopologyEditor},
};

fn molecule(smi: &str) -> (Topology, Perception) {
    let m = smiles::read(smi, &Default::default()).unwrap().topology;
    let p = Perception::of(&m).unwrap();
    (m, p)
}

fn view<'a>(m: &'a Topology, p: &'a Perception) -> Perceived<'a> {
    Perceived::new(m, p).unwrap()
}

#[test]
fn conjugation_matches_pinned_rdkit_local_rules() {
    for (smi, expected) in [
        ("c1ccccc1", 6),
        ("C=CC=C", 3),
        ("CC(=O)[O-]", 2),
        ("C[N+](=O)[O-]", 2),
        ("Nc1ccccc1", 7),
        ("C=CC", 0),
        ("C=C=C", 2),
        ("[CH2+]C=C", 2),
        ("[CH2-]C=C", 2),
        ("CSC=C", 0),
        ("CC(=O)N", 2),
    ] {
        let (_, p) = molecule(smi);
        assert_eq!(p.conjugation().unwrap().bonds().len(), expected, "{smi}");
    }
}

#[test]
fn default_contributors_and_all_kekule_forms() {
    for (smi, expected) in [
        ("c1ccccc1", 1),
        ("C=CC=C", 1),
        ("CC(=O)[O-]", 2),
        ("C[N+](=O)[O-]", 2),
        ("CC(=O)N", 1),
        ("[CH2+]C=C", 2),
        ("[CH2-]C=C", 2),
        ("C=C=C", 1),
        ("C", 1),
    ] {
        let (m, p) = molecule(smi);
        let result = enumerate_resonance(view(&m, &p), Default::default()).unwrap();
        assert_eq!(result.contributors().len(), expected, "{smi}");
        for i in 0..expected {
            let c = result.to_topology(i).unwrap();
            assert_eq!(c.atom_count(), m.atom_count());
        }
    }
    let (m, p) = molecule("c1ccccc1");
    let all = enumerate_resonance(
        view(&m, &p),
        ResonanceOptions {
            flags: ResonanceFlags::KEKULE_ALL,
            ..ResonanceOptions::default()
        },
    )
    .unwrap();
    assert_eq!(all.contributors().len(), 2);
}

#[test]
fn resonance_perception_is_default_and_follows_aromaticity() {
    let (m, mut p) = molecule("CC(=O)NCC(=O)[O-]");
    let original = m.clone();
    let installed = p.resonance().unwrap().clone();
    assert_eq!(installed.groups().len(), 1);
    perceive_resonance(&m, &mut p).unwrap();
    assert_eq!(p.resonance(), Some(&installed));
    assert_eq!(m, original);
    let before = p.clone();
    assert!(matches!(
        enumerate_resonance(
            view(&m, &p),
            ResonanceOptions {
                max_total_work: 0,
                ..ResonanceOptions::default()
            }
        )
        .map_err(|error| (error.to_string(), error.kind().clone())),
        Err((message, ChemistryErrorKind::Limit(_)))
            if message.starts_with("Resonance enumeration exceeded")
    ));
    assert_eq!(p, before);
    perception::aromaticity::perceive_aromaticity(
        &m,
        &mut p,
        AromaticityOptions {
            model: AromaticityModel::Mdl,
            ..AromaticityOptions::default()
        },
    )
    .unwrap();
    assert!(p.conjugation().is_none());
    assert!(p.resonance().is_none());
    perceive_conjugation(&m, &mut p).unwrap();
    assert!(p.conjugation().is_some());
    assert!(p.resonance().is_none());
    perceive_resonance(&m, &mut p).unwrap();
    assert_eq!(p.resonance(), Some(&installed));
    perceive_conjugation(&m, &mut p).unwrap();
    assert_eq!(p.resonance(), Some(&installed));
}

#[test]
fn missing_prerequisites_do_not_install_empty_state() {
    let m = smiles::read("CC", &Default::default()).unwrap().topology;
    let mut p = Perception::empty(&m);
    let before = p.clone();
    assert_eq!(
        perceive_conjugation(&m, &mut p).map_err(|error| (error.to_string(), error.kind().clone())),
        Err((
            "Cannot perceive conjugation without aromaticity. Perceive aromaticity first."
                .to_owned(),
            ChemistryErrorKind::MissingPerception(PerceptionStep::Aromaticity)
        ))
    );
    assert_eq!(
        perceive_resonance(&m, &mut p).map_err(|error| (error.to_string(), error.kind().clone())),
        Err((
            "Cannot perceive resonance without aromaticity. Perceive aromaticity first.".to_owned(),
            ChemistryErrorKind::MissingPerception(PerceptionStep::Aromaticity)
        ))
    );
    assert!(matches!(
        enumerate_resonance(view(&m, &p), Default::default())
            .map_err(|error| (error.to_string(), error.kind().clone())),
        Err((
            message,
            ChemistryErrorKind::MissingPerception(PerceptionStep::Conjugation)
        )) if message
            == "Cannot enumerate resonance structures without conjugation. Perceive conjugation first."
    ));
    assert_eq!(p, before);
}

#[test]
fn all_flag_combinations_match_pinned_reference_counts() {
    // Independently evaluated with RDKit 2026.03.3. Keep all masks, including
    // redundant combinations, to exercise the implications of both ion flags.
    for (smi, counts) in [
        (
            "c1ccccc1",
            [
                1, 1, 1, 1, 2, 2, 2, 2, 1, 1, 1, 1, 2, 2, 2, 2, 1, 1, 1, 1, 2, 2, 2, 2, 5, 5, 5, 5,
                6, 6, 6, 6,
            ],
        ),
        (
            "CC(=O)N",
            [
                1, 1, 2, 2, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2,
                2, 2, 2, 2,
            ],
        ),
        (
            "C[N+](=O)[O-]",
            [
                2, 2, 2, 2, 2, 2, 2, 2, 4, 4, 4, 4, 4, 4, 4, 4, 2, 2, 2, 2, 2, 2, 2, 2, 4, 4, 4, 4,
                4, 4, 4, 4,
            ],
        ),
        (
            "C=CC#N",
            [
                1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2,
                2, 2, 2, 2,
            ],
        ),
    ] {
        let (m, p) = molecule(smi);
        for (mask, count) in counts.into_iter().enumerate() {
            let forms = enumerate_resonance(
                view(&m, &p),
                ResonanceOptions {
                    flags: ResonanceFlags::from_bits(mask as u8).unwrap(),
                    ..ResonanceOptions::default()
                },
            )
            .unwrap();
            assert_eq!(forms.contributors().len(), count, "{smi}, flags {mask}");
        }
    }
    assert_eq!(ResonanceFlags::from_bits(32), None);
}

#[test]
fn localized_contributors_keep_atom_identity_and_canonical_seed() {
    let (m, p) = molecule("CC(=O)[O-]");
    let forms = enumerate_resonance(view(&m, &p), Default::default()).unwrap();
    let mut signatures: Vec<_> = forms
        .contributors()
        .iter()
        .map(|c| {
            (
                c.formal_charges().map(|(_, q)| q).collect::<Vec<_>>(),
                c.bond_orders().map(|(_, o)| o).collect::<Vec<_>>(),
            )
        })
        .collect();
    signatures.sort_by(|a, b| a.0.cmp(&b.0));
    assert_eq!(
        signatures,
        vec![
            (
                vec![0, 0, -1, 0],
                vec![BondOrder::Single, BondOrder::Single, BondOrder::Double]
            ),
            (
                vec![0, 0, 0, -1],
                vec![BondOrder::Single, BondOrder::Double, BondOrder::Single]
            )
        ]
    );
    let (benzene, benzene_perception) = molecule("c1ccccc1");
    let forms =
        enumerate_resonance(view(&benzene, &benzene_perception), Default::default()).unwrap();
    assert_eq!(
        forms.contributors()[0]
            .bond_orders()
            .map(|(_, o)| o)
            .collect::<Vec<_>>(),
        vec![
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Single,
            BondOrder::Double
        ]
    );
}

#[test]
fn canonical_aromatic_seed_retains_aryne_triple_bonds() {
    let (m, p) = molecule("C1#CC=CC=C1");
    let triple = m
        .bonds()
        .find(|(_, b)| b.order() == BondOrder::Triple)
        .unwrap()
        .0;
    assert_eq!(
        p.aromaticity()
            .map(|aromaticity| aromaticity.bond_is_aromatic(triple)),
        Some(true)
    );
    let result = enumerate_resonance(view(&m, &p), Default::default()).unwrap();
    assert_eq!(result.contributors().len(), 1);
    let orders: std::collections::BTreeMap<_, _> = result.contributors()[0].bond_orders().collect();
    assert_eq!(orders[&triple], BondOrder::Triple);
    assert_eq!(
        orders.values().filter(|&&b| b == BondOrder::Double).count(),
        2
    );
    assert_eq!(
        result.contributors()[0]
            .formal_charges()
            .map(|(_, q)| q)
            .sum::<i8>(),
        0
    );
}

#[test]
fn explicit_preparation_preserves_chemistry_aromaticity_cip_and_output() {
    for model in [AromaticityModel::RdkitLike, AromaticityModel::Mdl] {
        let (m, mut p) = molecule("N[C@@H](C)c1ccccc1");
        perception::aromaticity::perceive_aromaticity(
            &m,
            &mut p,
            AromaticityOptions {
                model,
                ..AromaticityOptions::default()
            },
        )
        .unwrap();
        kekule_chem::stereo::cip::assign_cip_descriptors(&m, &mut p, Default::default()).unwrap();
        let chemistry = m.clone();
        let before = p.clone();
        let text = smiles::write(view(&m, &p), smiles::SmilesWriteOptions::canonical())
            .map(|(text, _)| text)
            .unwrap();
        perceive_conjugation(&m, &mut p).unwrap();
        perceive_resonance(&m, &mut p).unwrap();
        enumerate_resonance(view(&m, &p), Default::default()).unwrap();
        assert_eq!(m, chemistry);
        assert_eq!(p.aromaticity(), before.aromaticity());
        assert_eq!(p.cip(), before.cip());
        assert_eq!(
            smiles::write(view(&m, &p), smiles::SmilesWriteOptions::canonical())
                .map(|(text, _)| text)
                .unwrap(),
            text
        );
        let state = p.clone();
        perceive_resonance(&m, &mut p).unwrap();
        assert_eq!(p, state);
    }
}

#[test]
fn present_empty_sections_and_prerequisite_invalidation() {
    let (m, mut p) = molecule("CC");
    assert!(p.conjugation().is_some());
    assert!(p.resonance().unwrap().groups().is_empty());
    let a = m.atom_ids().next().unwrap();
    let conjugation = p.conjugation().unwrap();
    assert!(!conjugation.atom_is_conjugated(a));
    // The section answers membership; an ID outside the molecule is not a member.
    assert!(!conjugation.atom_is_conjugated(AtomIndex::new(999)));
    let bond = m.bond_ids().next().unwrap();
    assert!(!conjugation.bond_is_conjugated(bond));
    assert!(!conjugation.bond_is_conjugated(BondIndex::new(999)));
    let resonance = p.resonance().unwrap();
    assert!(!resonance.bond_is_delocalized(bond));
    assert!(!resonance.bond_is_delocalized(BondIndex::new(999)));
    assert_eq!(resonance.atom_group(a), None);
    perception::valence::perceive_valence(&m, &mut p, Default::default()).unwrap();
    assert!(p.conjugation().is_none());
    assert!(p.resonance().is_none());
}

#[test]
fn explicit_hydrogens_and_atom_renumbering_preserve_membership() {
    fn mapped_edges((m, p): &(Topology, Perception)) -> std::collections::BTreeSet<[u32; 2]> {
        p.conjugation()
            .unwrap()
            .bonds()
            .map(|id| {
                let b = m.bond(id).unwrap();
                let mut ends = [
                    m.atom(b.a()).unwrap().atom_map().unwrap().get(),
                    m.atom(b.b()).unwrap().atom_map().unwrap().get(),
                ];
                ends.sort();
                ends
            })
            .collect()
    }
    let a = molecule("[CH3:1][C:2](=[O:3])[O-:4]");
    let b = molecule("[O-:4][C:2]([CH3:1])=[O:3]");
    let c = molecule("[O:4]=[C:2]([CH3:1])[O-:3]");
    assert_eq!(mapped_edges(&a), mapped_edges(&b));
    assert_eq!(mapped_edges(&a), mapped_edges(&c));
    for smi in ["CC(=O)[O-]", "CC(=O)N", "C=CC#N", "c1ccccc1"] {
        let (mut explicit, p) = molecule(smi);
        let original = p.conjugation().unwrap().bonds().collect::<Vec<_>>();
        let count = enumerate_resonance(view(&explicit, &p), Default::default())
            .unwrap()
            .contributors()
            .len();
        kekule_chem::hydrogens::add_hydrogens(&mut explicit, &p, Default::default()).unwrap();
        let p = Perception::of(&explicit).unwrap();
        assert_eq!(
            p.conjugation().unwrap().bonds().collect::<Vec<_>>(),
            original
        );
        assert_eq!(
            enumerate_resonance(view(&explicit, &p), Default::default())
                .unwrap()
                .contributors()
                .len(),
            count
        );
    }
}

#[test]
fn saturated_and_unsupported_parts_do_not_hide_supported_groups() {
    for (smi, groups, bonds) in [
        ("C=CC(=O)C=C", 1, 5),
        ("C=CCCC=C", 0, 0),
        ("C=CC=C[SiH2]C=C", 1, 3),
        ("O=C(O)C", 1, 2),
        ("C=CC=O", 1, 3),
        ("C=CC#N", 1, 3),
        ("CC(=S)N", 1, 2),
        ("C=Cc1ccccc1", 1, 8),
    ] {
        let (m, p) = molecule(smi);
        assert_eq!(
            enumerate_resonance(view(&m, &p), Default::default())
                .unwrap()
                .groups()
                .len(),
            groups,
            "{smi}"
        );
        assert_eq!(p.conjugation().unwrap().bonds().len(), bonds, "{smi}");
    }
}

#[test]
fn edited_ids_compact_before_reconstruction_and_enumeration() {
    let mut editor = TopologyEditor::new();
    let carbon = Atom::new(Element::from_symbol("C").unwrap());
    let dead = editor.add_atom(carbon.clone()).unwrap();
    editor.delete_atom(dead).unwrap();
    let a = editor.add_atom(carbon.clone()).unwrap();
    let b = editor.add_atom(carbon.clone()).unwrap();
    let c = editor.add_atom(carbon.clone()).unwrap();
    let d = editor.add_atom(carbon).unwrap();
    let removed = editor.add_bond(a, d, BondOrder::Single).unwrap();
    editor.delete_bond(removed).unwrap();
    editor.add_bond(a, b, BondOrder::Double).unwrap();
    editor.add_bond(b, c, BondOrder::Single).unwrap();
    editor.add_bond(c, d, BondOrder::Double).unwrap();
    let (m, ids) = editor.finish().unwrap();
    // Deleted draft slots do not survive publication.
    assert_eq!((ids.atom(dead), ids.bond(removed)), (None, None));
    let [a, b, c, d] = [a, b, c, d].map(|atom| ids.atom(atom).unwrap());
    assert_eq!([a, b, c, d], [0, 1, 2, 3].map(AtomIndex::new));
    let state = Perception::of(&m).unwrap();
    let p = Perception::of(&m).unwrap();
    assert_eq!(p, state);
    let forms = enumerate_resonance(view(&m, &p), Default::default()).unwrap();
    assert_eq!(
        forms.contributors()[0]
            .formal_charges()
            .map(|(id, _)| id)
            .collect::<Vec<_>>(),
        vec![a, b, c, d]
    );
}

#[test]
fn structure_caps_and_unknown_hydrogens_are_explicit() {
    let (m, p) = molecule("CC(=O)[O-]");
    assert!(enumerate_resonance(
        view(&m, &p),
        ResonanceOptions {
            max_structures: 0,
            max_total_work: 0,
            ..ResonanceOptions::default()
        }
    )
    .unwrap()
    .contributors()
    .is_empty());
    for (cap, count, reached) in [(0, 0, true), (2, 2, true), (3, 2, false)] {
        let forms = enumerate_resonance(
            view(&m, &p),
            ResonanceOptions {
                max_structures: cap,
                ..ResonanceOptions::default()
            },
        )
        .unwrap();
        assert_eq!(forms.contributors().len(), count);
        assert_eq!(forms.limit_reached(), reached);
    }
    assert!(matches!(
        enumerate_resonance(
            view(&m, &p),
            ResonanceOptions {
                max_structures: 1,
                ..ResonanceOptions::default()
            }
        )
        .map_err(|error| (error.to_string(), error.kind().clone())),
        Err((message, ChemistryErrorKind::InvalidOption))
            if message
                == "Cannot enumerate resonance structures because the resonance structure limit is 1. Use 0 or at least 2."
    ));
    let m = smiles::read("CC", &Default::default()).unwrap().topology;
    let mut p = Perception::empty(&m);
    perception::aromaticity::perceive_aromaticity(&m, &mut p, AromaticityOptions::default())
        .unwrap();
    assert!(p.valence().is_none());
    let before = p.clone();
    assert!(matches!(
        perceive_conjugation(&m, &mut p).map_err(|error| (error.to_string(), error.kind().clone())),
        Err((message, ChemistryErrorKind::UnknownHydrogenCount(_)))
            if message.starts_with("Cannot perceive conjugation because the hydrogen count of")
    ));
    assert_eq!(p, before);
    // Neutral molecules need no hydrogen counts; a charge's path does.
    perceive_resonance(&m, &mut p).unwrap();
    assert!(p.resonance().unwrap().groups().is_empty());
    let m = smiles::read("CC(=O)[O-]", &Default::default())
        .unwrap()
        .topology;
    let mut p = Perception::empty(&m);
    perception::aromaticity::perceive_aromaticity(&m, &mut p, AromaticityOptions::default())
        .unwrap();
    assert!(p.valence().is_none());
    let before = p.clone();
    assert!(matches!(
        perceive_resonance(&m, &mut p).map_err(|error| (error.to_string(), error.kind().clone())),
        Err((message, ChemistryErrorKind::UnknownHydrogenCount(_)))
            if message.starts_with("Cannot perceive resonance because the hydrogen count of")
    ));
    assert_eq!(p, before);
}

#[test]
fn a_requested_cancellation_stops_enumeration() {
    use kekule_core::diagnostics::{Cancellation, Cancelled};
    use std::error::Error;

    let (m, p) = molecule("CC(=O)[O-]");
    let never = ResonanceOptions {
        cancellation: Some(Cancellation::new(|| false)),
        ..ResonanceOptions::default()
    };
    let forms = enumerate_resonance(view(&m, &p), never).unwrap();
    let expected = enumerate_resonance(view(&m, &p), ResonanceOptions::default()).unwrap();
    assert_eq!(forms.contributors(), expected.contributors());

    let cancelled = ResonanceOptions {
        cancellation: Some(Cancellation::new(|| true)),
        ..ResonanceOptions::default()
    };
    let error = enumerate_resonance(view(&m, &p), cancelled).unwrap_err();
    assert_eq!(error.kind(), &ChemistryErrorKind::Cancelled);
    assert_eq!(error.to_string(), "Resonance enumeration stopped.");
    assert!(error
        .source()
        .is_some_and(|source| source.downcast_ref::<Cancelled>().is_some()));
}

#[test]
fn progress_counts_the_work_spent_of_the_work_bound() {
    use kekule_core::diagnostics::{Progress, ProgressCallback};
    use std::sync::{Arc, Mutex};

    let (m, p) = molecule("CC(=O)[O-]");
    let seen = Arc::new(Mutex::new(Vec::<Progress>::new()));
    let record = Arc::clone(&seen);
    let options = ResonanceOptions {
        progress: Some(ProgressCallback::new(move |progress| {
            record.lock().unwrap().push(progress);
        })),
        ..ResonanceOptions::default()
    };
    let forms = enumerate_resonance(view(&m, &p), options).unwrap();
    assert_eq!(forms.contributors().len(), 2);
    let bound = ResonanceOptions::DEFAULT_MAX_TOTAL_WORK as u64;
    let seen = seen.lock().unwrap();
    assert!(seen.len() >= 2, "{seen:?}");
    assert_eq!(seen[0], Progress::new(0, bound));
    let last = seen.last().unwrap();
    assert!(last.completed > 0 && last.completed < bound, "{last:?}");
    assert!(seen
        .windows(2)
        .all(|pair| pair[0].completed <= pair[1].completed && pair[1].total == bound));
}

/// Delocalized bonds as sorted pairs of atom-map numbers.
fn delocalized(smi: &str) -> Vec<[u32; 2]> {
    let (m, p) = molecule(smi);
    let resonance = p.resonance().unwrap();
    let map = |atom| m.atom(atom).unwrap().atom_map().map_or(0, |n| n.get());
    let mut pairs: Vec<_> = resonance
        .bonds()
        .map(|id| {
            let bond = m.bond(id).unwrap();
            let mut pair = [map(bond.a()), map(bond.b())];
            pair.sort_unstable();
            pair
        })
        .collect();
    pairs.sort_unstable();
    pairs
}

#[test]
fn moving_charges_delocalize_their_paths() {
    for (smi, groups, bonds) in [
        ("CC(=O)[O-]", 1, 2),
        ("C=CC(=O)[O-]", 1, 2),
        ("[O-]C(=O)C(=O)[O-]", 2, 4),
        ("NC(N)=[NH2+]", 1, 3),
        ("CCCNC(N)=[NH2+]", 1, 3),
        ("CC(N)=[NH2+]", 1, 2),
        ("C[N+](=O)[O-]", 1, 2),
        ("[O-][N+](=O)[O-]", 1, 3),
        ("COP(=O)([O-])[O-]", 1, 3),
        ("COP(=O)([O-])OC", 1, 2),
        ("COP(=S)([O-])[O-]", 1, 3),
        ("CS(=O)(=O)[O-]", 1, 3),
        ("CC(=O)[CH-]C(C)=O", 1, 4),
        ("CC(=O)[N-]C", 1, 2),
        ("CN=[N+]=[N-]", 1, 2),
        ("C=C[O-]", 1, 2),
        ("[CH2+]C=C", 1, 2),
        ("[CH2-]C=C", 1, 2),
        ("[O-]c1ccc(cc1)[N+](=O)[O-]", 1, 2),
    ] {
        let (_, p) = molecule(smi);
        let resonance = p.resonance().unwrap();
        assert_eq!(resonance.groups().len(), groups, "{smi}");
        assert_eq!(resonance.bonds().len(), bonds, "{smi}");
        for (index, group) in resonance.groups().iter().enumerate() {
            for &bond in group.bonds() {
                assert!(resonance.bond_is_delocalized(bond));
                assert_eq!(resonance.bond_group(bond), Some(index));
            }
            for &atom in group.atoms() {
                assert_eq!(resonance.atom_group(atom), Some(index));
            }
        }
    }
}

#[test]
fn neutral_push_pull_aromatic_and_trapped_charges_stay_localized() {
    for smi in [
        "CC(=O)N",
        "CC([O-])=[NH2+]",
        "CC(=O)O",
        "COP(=O)(O)O",
        "CS(C)=O",
        "C[S+](C)[O-]",
        "C[N+](C)(C)[O-]",
        "C[NH3+]",
        "C=[N+](C)C",
        "C=CC=C",
        "C=CC=O",
        "C=Cc1ccccc1",
        "[O-]c1ccccc1",
        "Cc1c[nH+]c[nH]1",
        "c1ccccc1",
    ] {
        let (_, p) = molecule(smi);
        assert!(p.resonance().unwrap().groups().is_empty(), "{smi}");
    }
}

#[test]
fn ylidic_and_double_bonded_drawings_delocalize_alike() {
    for (ylidic, double) in [
        (
            "[CH3:1][O:2][P+:3]([O-:4])([O-:5])[O-:6]",
            "[CH3:1][O:2][P:3](=[O:4])([O-:5])[O-:6]",
        ),
        (
            "[CH3:1][S++:2]([O-:3])([O-:4])[O-:5]",
            "[CH3:1][S:2](=[O:3])(=[O:4])[O-:5]",
        ),
        (
            "[CH3:1][O:2][P+:3]([O-:4])([O-:5])[O:6][CH3:7]",
            "[CH3:1][O:2][P:3](=[O:4])([O-:5])[O:6][CH3:7]",
        ),
    ] {
        assert_eq!(delocalized(ylidic), delocalized(double), "{ylidic}");
        assert!(!delocalized(double).is_empty(), "{double}");
    }
    assert_eq!(
        delocalized("[CH3:1][N+:2](=[O:3])[O-:4]"),
        vec![[2, 3], [2, 4]]
    );
    assert_eq!(
        delocalized("[O-:1][C:2](=[O:3])[CH2:4][C:5](=[O:6])[NH2:7]"),
        vec![[1, 2], [2, 3]]
    );
}
