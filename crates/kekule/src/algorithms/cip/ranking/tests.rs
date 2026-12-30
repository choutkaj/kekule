use super::*;
use crate::failure::Resource;
use crate::molecule::{Perceived, Perception};
use crate::topology::TopologyEditor;
use std::num::NonZeroU16;

fn node_priority(atomic_number: u8, rule1b: u32, isotope: u16) -> NodePriority {
    NodePriority {
        atomic_number: AtomicNumberFraction::element(atomic_number),
        rule1b,
        rule2_mass: if isotope == 0 {
            Rule2Mass::natural(atomic_number)
        } else {
            Rule2Mass::isotope(atomic_number, isotope)
        },
        descriptor: None,
        rule6_atom: None,
    }
}

fn node_priority_with_descriptor(descriptor: StereoDescriptor) -> NodePriority {
    NodePriority {
        descriptor: Some(descriptor),
        ..node_priority(6, 0, 0)
    }
}

fn node_priority_with_rule6_atom(atomic_number: u8, atom: AtomIndex) -> NodePriority {
    NodePriority {
        rule6_atom: Some(atom),
        ..node_priority(atomic_number, 0, 0)
    }
}

fn one_node_signature(rule1b: u32, isotope: u16) -> LigandTree {
    LigandTree {
        priority: node_priority(6, rule1b, isotope),
        children: Vec::new(),
    }
}

fn signature(root: LigandTree) -> LigandSignature {
    LigandSignature {
        root,
        truncated: false,
    }
}

fn branched_carbon_ligand(depth: usize) -> LigandTree {
    let hydrogen = LigandTree {
        priority: node_priority(1, 0, 0),
        children: Vec::new(),
    };
    LigandTree {
        // Repeated molecular identities deliberately represent distinct path
        // occurrences. Their descendants must still be ranked independently.
        priority: node_priority_with_rule6_atom(6, AtomIndex::new(7)),
        children: if depth == 0 {
            vec![hydrogen.clone(), hydrogen.clone(), hydrogen]
        } else {
            vec![
                branched_carbon_ligand(depth - 1),
                branched_carbon_ligand(depth - 1),
                hydrogen,
            ]
        },
    }
}

fn first_carbon_leaf(tree: &mut LigandTree, depth: usize) -> &mut LigandTree {
    let mut leaf = tree;
    for _ in 0..depth {
        leaf = &mut leaf.children[0];
    }
    leaf
}

#[test]
fn tied_branched_ligands_preserve_isotopes_and_distinct_path_occurrences() {
    let right = branched_carbon_ligand(6);
    let mut left = right.clone();
    first_carbon_leaf(&mut left, 6).priority.rule2_mass = Rule2Mass::isotope(6, 13);
    assert_eq!(
        left.recursive_compare(&right, SequenceRule::Rule1a, None),
        Ordering::Equal
    );
    assert_eq!(
        left.recursive_compare(&right, SequenceRule::Rule2, None),
        Ordering::Greater
    );
    assert_eq!(
        right.recursive_compare(&left, SequenceRule::Rule2, None),
        Ordering::Less
    );

    fn reverse_children(tree: &mut LigandTree) {
        tree.children.reverse();
        for child in &mut tree.children {
            reverse_children(child);
        }
    }
    let mut reordered = left.clone();
    reverse_children(&mut reordered);
    assert_eq!(
        signature(left).compare(&signature(reordered)),
        Ordering::Equal
    );
}

#[test]
fn tied_branched_ligands_do_not_share_ordering_between_rule6_references() {
    let mut left = branched_carbon_ligand(5);
    let mut right = left.clone();
    let left_atom = AtomIndex::new(8);
    let right_atom = AtomIndex::new(9);
    first_carbon_leaf(&mut left, 5).priority.rule6_atom = Some(left_atom);
    first_carbon_leaf(&mut right, 5).priority.rule6_atom = Some(right_atom);
    for (reference, expected) in [
        (Some(left_atom), Ordering::Greater),
        (Some(right_atom), Ordering::Less),
        (None, Ordering::Equal),
    ] {
        assert_eq!(
            left.recursive_compare(&right, SequenceRule::Rule6, reference),
            expected
        );
    }
}

#[test]
fn auxiliary_ranking_stops_at_a_proven_order_but_never_promotes_a_truncated_tie() {
    for (smiles, options, resolved) in [
        (
            "[C@H](F)(Cl)CCCC",
            CipAssignmentOptions::default()
                .with_max_depth(32)
                .with_max_nodes(1),
            true,
        ),
        (
            "N[C@@H]([13CH2]CCC)CCCCO",
            CipAssignmentOptions::default()
                .with_max_depth(0)
                .with_max_nodes(100_000),
            false,
        ),
    ] {
        let document = crate::smiles::parse_str(smiles, Default::default())
            .expect("auxiliary ligand regression");
        let molecule = document
            .interpret(Default::default())
            .expect("interpret")
            .into_topology();
        let perception = Perception::of(&molecule).expect("perceive");
        let view = Perceived::unchecked(&molecule, &perception);
        let (element, stereo) = molecule
            .stereo_elements()
            .next()
            .expect("tetrahedral center");
        let StereoElementKind::Tetrahedral(stereo) = &stereo.kind else {
            panic!("tetrahedral");
        };
        let fractions = cip_mancude_atoms(view);
        let graph = build_auxiliary_graph(
            view,
            molecule.atom_ids().last().expect("original root"),
            CipAssignmentOptions::default(),
            &fractions,
            false,
        )
        .expect("complete auxiliary graph");
        let root = graph
            .nodes
            .iter()
            .position(|node| {
                matches!(node.node,
                    LigandNode::Atom { atom, duplicate: None, .. } if atom == stereo.center
                )
            })
            .expect("reroot at the stereo occurrence");
        let descriptors = DescriptorContext::new(element);
        let mut context = LigandBuildContext {
            mol: view,
            descriptor_context: &descriptors,
            options: CipAssignmentOptions::default(),
            mancude_atoms: &fractions,
            atropisomer_mode: false,
        };
        let complete = auxiliary_tetrahedral_signatures(&context, &graph, root, stereo)
            .expect("full ligand signatures");
        let expected = rank_carrier_signatures(element, &complete, None).expect("full ordering");
        context.options = options;
        let result = auxiliary_tetrahedral_signatures(&context, &graph, root, stereo);
        if resolved {
            let signatures = result.expect("distinct carrier elements need one node per ligand");
            assert_eq!(
                rank_carrier_signatures(element, &signatures, None).expect("ordering"),
                expected
            );
        } else {
            assert!(matches!(
                result,
                Err(RankingError::LimitExceeded(limit))
                    if limit.resource() == Resource::DigraphDepth
            ));
        }
    }
}

#[test]
fn auxiliary_traversal_visits_each_occurrence_once_from_every_root() {
    let document = crate::smiles::parse_str("CC1=CCC(C)CC1", Default::default())
        .expect("cyclic branched ligand");
    let molecule = document
        .interpret(Default::default())
        .expect("interpret")
        .into_topology();
    let perception = Perception::of(&molecule).expect("perceive");
    let view = Perceived::unchecked(&molecule, &perception);
    let fractions = cip_mancude_atoms(view);
    let graph = build_auxiliary_graph(
        view,
        molecule.atom_ids().next().expect("root atom"),
        CipAssignmentOptions::default(),
        &fractions,
        false,
    )
    .expect("complete auxiliary digraph");
    assert!(graph.nodes.iter().any(|node| matches!(
        node.node,
        LigandNode::Atom {
            duplicate: Some(DuplicateNode::Ring { .. }),
            ..
        }
    )));
    for root in 0..graph.nodes.len() {
        let traversal = AuxiliaryTraversal::new(&graph, root);
        let mut pending = vec![(root, None)];
        let mut visited = HashSet::new();
        while let Some((node, previous)) = pending.pop() {
            assert!(visited.insert(node), "an occurrence was reached twice");
            // Independently root the undirected tree by excluding the edge
            // just traversed. Original parent edges precede child edges.
            let expected = graph.nodes[node]
                .parent
                .into_iter()
                .chain(graph.nodes[node].children.iter().copied())
                .filter(|neighbor| Some(*neighbor) != previous)
                .collect::<Vec<_>>();
            let outgoing = traversal.outgoing(node).collect::<Vec<_>>();
            assert_eq!(outgoing, expected, "root {root}, occurrence {node}");
            pending.extend(outgoing.into_iter().map(|child| (child, Some(node))));
        }
        assert_eq!(visited.len(), graph.nodes.len());
    }
}

#[test]
fn symmetric_stereo_assertions_do_not_create_cip_centers() {
    let smiles = "C1[C@H]2C[C@H]3C[C@@H]1C[C@@H](C2)C3";
    let document = crate::smiles::parse_str(smiles, Default::default()).expect("SMILES");
    let molecule = document
        .interpret(Default::default())
        .expect("interpret")
        .into_topology();
    let mut perception = Perception::of(&molecule).expect("perceive");
    let report =
        super::assign_cip_descriptors(&molecule, &mut perception, CipAssignmentOptions::default())
            .expect("CIP");
    assert!(
        report.assigned.is_empty(),
        "{smiles}: {:?}",
        report.assigned
    );
}

#[test]
fn trogers_base_retains_the_published_bridged_nitrogen_configuration() {
    // Hanson validation suite VS132 specifies 6S,14S (one-based atom numbers).
    let document = crate::smiles::parse_str(
        "CC=1C=CC=2[N@@]3CC=4C=C(C=CC4[N@](CC2C1)C3)C",
        Default::default(),
    )
    .expect("SMILES");
    let molecule = document
        .interpret(Default::default())
        .expect("interpret")
        .into_topology();
    let mut perception = Perception::of(&molecule).expect("perceive");
    for (element, stereo) in molecule.stereo_elements() {
        let StereoElementKind::Tetrahedral(stereo) = &stereo.kind else {
            panic!("VS132 has only tetrahedral nitrogen configurations");
        };
        let neighbors = match stereo.center.raw() {
            5 => [4, 6, 17],
            13 => [12, 14, 17],
            _ => panic!("unexpected VS132 center"),
        };
        let [aryl, benzyl, bridge] =
            neighbors.map(|atom| StereoCarrier::Atom(AtomIndex::new(atom)));
        // Lexical ring closure order at N5 is [aryl, bridge, benzyl]. Its
        // normalized carrier order requires one parity inversion. The published
        // 3D structure independently gives this orientation at both nitrogens.
        assert_eq!(
            stereo.carriers,
            [aryl, benzyl, bridge, StereoCarrier::ImplicitLonePair]
        );
        assert_eq!(stereo.orientation, Some(TetrahedralOrientation::Clockwise));
        let view = Perceived::unchecked(&molecule, &perception);
        let fractions = cip_mancude_atoms(view);
        let descriptors = DescriptorContext::new(element);
        let context = LigandBuildContext {
            mol: view,
            descriptor_context: &descriptors,
            options: CipAssignmentOptions::default(),
            mancude_atoms: &fractions,
            atropisomer_mode: false,
        };
        let signatures = stereo
            .carriers
            .iter()
            .map(|carrier| {
                (
                    *carrier,
                    carrier_signature(&context, *carrier, stereo.center).expect("ligand signature"),
                )
            })
            .collect::<Vec<_>>();
        let ranked =
            rank_carrier_signatures(element, &signatures, None).expect("constitutional ranking");
        // [N,H,H] > [C,C,C] > [C,H,H] > lone pair. RDKit 2026.03.6
        // reports this same order; its original SMILES discrepancy is local
        // configuration normalization, not a disagreement in sequence rules.
        assert_eq!(
            ranked.carriers,
            vec![bridge, aryl, benzyl, StereoCarrier::ImplicitLonePair]
        );
    }
    let report =
        super::assign_cip_descriptors(&molecule, &mut perception, CipAssignmentOptions::default())
            .expect("CIP");
    assert_eq!(
        report
            .assigned
            .iter()
            .map(|assignment| assignment.descriptor)
            .collect::<Vec<_>>(),
        vec![StereoDescriptor::S, StereoDescriptor::S]
    );
}
#[test]
fn rule1b_ring_duplicate_priority_is_applied_before_isotope_priority() {
    let ring_duplicate = signature(one_node_signature(u32::MAX, 0));
    let isotope = signature(one_node_signature(0, 13));

    assert_eq!(ring_duplicate.compare(&isotope), Ordering::Greater);
    assert_eq!(isotope.compare(&ring_duplicate), Ordering::Less);
}

#[test]
fn rule2_compares_indicated_isotopes_against_natural_atomic_weight() {
    let natural_hydrogen = node_priority(1, 0, 0);
    let protium = node_priority(1, 0, 1);
    let deuterium = node_priority(1, 0, 2);

    assert_eq!(
        natural_hydrogen.compare_by_rule(&protium, SequenceRule::Rule2, None),
        Ordering::Greater
    );
    assert_eq!(
        deuterium.compare_by_rule(&natural_hydrogen, SequenceRule::Rule2, None),
        Ordering::Greater
    );

    let natural_carbon = node_priority(6, 0, 0);
    let carbon_12 = node_priority(6, 0, 12);
    let carbon_13 = node_priority(6, 0, 13);

    assert_eq!(
        natural_carbon.compare_by_rule(&carbon_12, SequenceRule::Rule2, None),
        Ordering::Greater
    );
    assert_eq!(
        carbon_13.compare_by_rule(&natural_carbon, SequenceRule::Rule2, None),
        Ordering::Greater
    );

    let another_natural_hydrogen = node_priority(1, 0, 0);
    assert_eq!(
        natural_hydrogen.compare_by_rule(&another_natural_hydrogen, SequenceRule::Rule2, None),
        Ordering::Equal
    );
}

#[test]
fn isotope_comparison_preserves_atomic_number_order_of_siblings() {
    let ligand = |oxygen_isotope, carbon_isotope| {
        signature(LigandTree {
            priority: node_priority(6, 0, 0),
            children: vec![
                LigandTree {
                    priority: node_priority(8, 0, oxygen_isotope),
                    children: Vec::new(),
                },
                LigandTree {
                    priority: node_priority(6, 0, carbon_isotope),
                    children: Vec::new(),
                },
            ],
        })
    };
    // The oxygen branch is considered first under Rule 1a even when the
    // carbon isotope has a greater mass than either oxygen isotope.
    assert_eq!(ligand(16, 20).compare(&ligand(18, 12)), Ordering::Less);
}

#[test]
fn oxygen_16_ranks_below_natural_oxygen_by_isotopic_mass() {
    assert_eq!(
        Rule2Mass::isotope(8, 16).compare(Rule2Mass::natural(8)),
        Ordering::Less
    );
    assert_eq!(
        Rule2Mass::isotope(8, 18).compare(Rule2Mass::natural(8)),
        Ordering::Greater
    );
}

#[test]
fn zero_isotope_number_denotes_natural_isotopic_composition() {
    for atomic_number in [1, 6, 8, 17, 35, 53] {
        assert_eq!(
            Rule2Mass::isotope(atomic_number, 0),
            Rule2Mass::natural(atomic_number)
        );
    }
}

#[test]
fn truncated_constitutional_ties_cannot_advance_to_isotope_rule() {
    let incomplete = LigandSignature {
        root: one_node_signature(0, 13),
        truncated: true,
    };
    let complete = signature(one_node_signature(0, 12));
    assert_eq!(incomplete.compare(&complete), Ordering::Equal);
}

#[test]
fn rule4b_distinguishes_like_pairs_from_balanced_enantiomorphic_pairs() {
    let ligand = |descriptors: [StereoDescriptor; 2]| {
        signature(LigandTree {
            priority: node_priority(7, 0, 0),
            children: descriptors
                .into_iter()
                .map(|descriptor| LigandTree {
                    priority: node_priority_with_descriptor(descriptor),
                    children: vec![one_node_signature(0, 0)],
                })
                .collect(),
        })
    };
    let like = ligand([StereoDescriptor::R, StereoDescriptor::R]);
    let unlike = ligand([StereoDescriptor::R, StereoDescriptor::S]);
    assert_eq!(
        like.compare_with_flags(&unlike),
        LigandComparison::new(Ordering::Greater, false)
    );
    assert_eq!(
        unlike.compare_with_flags(&like),
        LigandComparison::new(Ordering::Less, false)
    );
}

#[test]
fn isotope_comparison_preserves_recursive_constitutional_branch_order() {
    let branch = |isotope, terminal_element| LigandTree {
        priority: node_priority(6, 0, isotope),
        children: vec![LigandTree {
            priority: node_priority(terminal_element, 0, 0),
            children: Vec::new(),
        }],
    };
    let left = signature(LigandTree {
        priority: node_priority(6, 0, 0),
        children: vec![branch(13, 7), branch(12, 8)],
    });
    let right = signature(LigandTree {
        priority: node_priority(6, 0, 0),
        children: vec![branch(13, 8), branch(12, 7)],
    });
    assert_eq!(left.compare(&right), Ordering::Less);
}

#[test]
fn rule1b_prefers_ring_duplicate_whose_reference_is_closer_to_root() {
    let root_reference = signature(one_node_signature(u32::MAX, 0));
    let deeper_reference = signature(one_node_signature(u32::MAX - 2, 0));

    assert_eq!(root_reference.compare(&deeper_reference), Ordering::Greater);
    assert_eq!(deeper_reference.compare(&root_reference), Ordering::Less);
}

#[test]
fn rule4a_prefers_uppercase_sequence_descriptors_over_pseudo_descriptors() {
    let uppercase = signature(LigandTree {
        priority: node_priority_with_descriptor(StereoDescriptor::R),
        children: Vec::new(),
    });
    let uppercase_axis = signature(LigandTree {
        priority: node_priority_with_descriptor(StereoDescriptor::M),
        children: Vec::new(),
    });
    let sequence = signature(LigandTree {
        priority: node_priority_with_descriptor(StereoDescriptor::SeqCis),
        children: Vec::new(),
    });
    let pseudo = signature(LigandTree {
        priority: node_priority_with_descriptor(StereoDescriptor::LowerR),
        children: Vec::new(),
    });
    let pseudo_axis = signature(LigandTree {
        priority: node_priority_with_descriptor(StereoDescriptor::LowerM),
        children: Vec::new(),
    });
    let unlabeled = signature(one_node_signature(0, 0));

    assert_eq!(uppercase.compare(&pseudo), Ordering::Greater);
    assert_eq!(uppercase_axis.compare(&pseudo_axis), Ordering::Greater);
    assert_eq!(sequence.compare(&pseudo), Ordering::Greater);
    assert_eq!(sequence.compare(&uppercase), Ordering::Equal);
    assert_eq!(pseudo_axis.compare(&pseudo), Ordering::Equal);
    assert_eq!(pseudo.compare(&unlabeled), Ordering::Greater);
    assert_eq!(unlabeled.compare(&uppercase), Ordering::Less);
}

#[test]
fn rule4b_reference_descriptors_use_first_equivalent_descriptor_level() {
    let majority_r = LigandTree {
        priority: node_priority(6, 0, 0),
        children: vec![
            LigandTree {
                priority: node_priority_with_descriptor(StereoDescriptor::R),
                children: Vec::new(),
            },
            LigandTree {
                priority: node_priority_with_descriptor(StereoDescriptor::M),
                children: Vec::new(),
            },
            LigandTree {
                priority: node_priority_with_descriptor(StereoDescriptor::S),
                children: Vec::new(),
            },
        ],
    };
    let tied = LigandTree {
        priority: node_priority(6, 0, 0),
        children: vec![
            LigandTree {
                priority: node_priority_with_descriptor(StereoDescriptor::R),
                children: Vec::new(),
            },
            LigandTree {
                priority: node_priority_with_descriptor(StereoDescriptor::P),
                children: Vec::new(),
            },
        ],
    };

    assert_eq!(
        majority_r.rule4b_reference_descriptors(),
        vec![DescriptorRef::R]
    );
    assert_eq!(
        tied.rule4b_reference_descriptors(),
        vec![DescriptorRef::R, DescriptorRef::S]
    );
}

#[test]
fn rule4b_fixed_reference_prefers_like_descriptor_families() {
    let r_ligand = LigandTree {
        priority: node_priority_with_descriptor(StereoDescriptor::R),
        children: Vec::new(),
    };
    let s_ligand = LigandTree {
        priority: node_priority_with_descriptor(StereoDescriptor::S),
        children: Vec::new(),
    };

    assert_eq!(
        r_ligand.compare_with_reference(&s_ligand, DescriptorRef::R),
        Ordering::Greater
    );
    assert_eq!(
        r_ligand.compare_with_reference(&s_ligand, DescriptorRef::S),
        Ordering::Less
    );

    let seq_cis = LigandTree {
        priority: node_priority_with_descriptor(StereoDescriptor::SeqCis),
        children: Vec::new(),
    };
    let seq_trans = LigandTree {
        priority: node_priority_with_descriptor(StereoDescriptor::SeqTrans),
        children: Vec::new(),
    };

    assert_eq!(
        seq_cis.compare_with_reference(&seq_trans, DescriptorRef::R),
        Ordering::Greater
    );
    assert_eq!(
        seq_cis.compare_with_reference(&seq_trans, DescriptorRef::S),
        Ordering::Less
    );
}

#[test]
fn rule4c_prefers_lower_r_and_lower_m_over_lower_s_and_lower_p() {
    let lower_r = signature(LigandTree {
        priority: node_priority_with_descriptor(StereoDescriptor::LowerR),
        children: Vec::new(),
    });
    let lower_s = signature(LigandTree {
        priority: node_priority_with_descriptor(StereoDescriptor::LowerS),
        children: Vec::new(),
    });
    let lower_m = signature(LigandTree {
        priority: node_priority_with_descriptor(StereoDescriptor::LowerM),
        children: Vec::new(),
    });
    let lower_p = signature(LigandTree {
        priority: node_priority_with_descriptor(StereoDescriptor::LowerP),
        children: Vec::new(),
    });

    assert_eq!(lower_r.compare(&lower_s), Ordering::Greater);
    assert_eq!(lower_s.compare(&lower_r), Ordering::Less);
    assert_eq!(lower_m.compare(&lower_p), Ordering::Greater);
    assert_eq!(lower_p.compare(&lower_m), Ordering::Less);
    assert_eq!(lower_m.compare(&lower_r), Ordering::Equal);
    assert_eq!(lower_p.compare(&lower_s), Ordering::Equal);
}

#[test]
fn rule5_descriptor_pairing_prefers_like_pairs_and_marks_pseudo_asymmetric_ordering() {
    let r_ligand = signature(LigandTree {
        priority: node_priority_with_descriptor(StereoDescriptor::R),
        children: Vec::new(),
    });
    let s_ligand = signature(LigandTree {
        priority: node_priority_with_descriptor(StereoDescriptor::S),
        children: Vec::new(),
    });

    let comparison = r_ligand.compare_with_flags(&s_ligand);

    assert_eq!(comparison.ordering, Ordering::Greater);
    assert!(comparison.pseudo_asymmetric);

    let comparison = s_ligand.compare_with_flags(&r_ligand);

    assert_eq!(comparison.ordering, Ordering::Less);
    assert!(comparison.pseudo_asymmetric);
}

#[test]
fn rule6_prefers_nodes_matching_the_selected_reference_atom() {
    let reference = AtomIndex::new(7);
    let reference_ligand = signature(LigandTree {
        priority: node_priority_with_rule6_atom(6, reference),
        children: Vec::new(),
    });
    let other_ligand = signature(LigandTree {
        priority: node_priority_with_rule6_atom(6, AtomIndex::new(8)),
        children: Vec::new(),
    });

    let comparison = reference_ligand.compare_with_rule6_reference(&other_ligand, Some(reference));

    assert_eq!(comparison.ordering, Ordering::Greater);
    // RDKit 2026.03.6 / centres def7380 marks Rule 6 preferences as
    // pseudo-asymmetric comparisons, even when an even number later cancel.
    assert!(comparison.pseudo_asymmetric);
    assert_eq!(reference_ligand.compare(&other_ligand), Ordering::Equal);
}

#[test]
fn rule6_tetrahedral_retry_resolves_two_equivalent_partitions() {
    let carrier_a = AtomIndex::new(0);
    let carrier_b = AtomIndex::new(1);
    let carrier_c = AtomIndex::new(2);
    let carrier_d = AtomIndex::new(3);
    let reference_child = LigandTree {
        priority: node_priority_with_rule6_atom(1, carrier_b),
        children: Vec::new(),
    };
    let other_child = LigandTree {
        priority: node_priority_with_rule6_atom(1, AtomIndex::new(99)),
        children: Vec::new(),
    };
    let signatures = vec![
        (
            StereoCarrier::Atom(carrier_a),
            signature(LigandTree {
                priority: node_priority_with_rule6_atom(8, carrier_a),
                children: Vec::new(),
            }),
        ),
        (
            StereoCarrier::Atom(carrier_b),
            signature(LigandTree {
                priority: node_priority_with_rule6_atom(8, carrier_b),
                children: Vec::new(),
            }),
        ),
        (
            StereoCarrier::Atom(carrier_c),
            signature(LigandTree {
                priority: node_priority_with_rule6_atom(6, carrier_c),
                children: vec![reference_child],
            }),
        ),
        (
            StereoCarrier::Atom(carrier_d),
            signature(LigandTree {
                priority: node_priority_with_rule6_atom(6, carrier_d),
                children: vec![other_child],
            }),
        ),
    ];

    let ranked = rank_tetrahedral_signatures_with_rule6(StereoElementId::new(0), &signatures)
        .expect("Rule 6 should resolve paired partitions");

    assert_eq!(
        ranked.carriers,
        vec![
            StereoCarrier::Atom(carrier_b),
            StereoCarrier::Atom(carrier_a),
            StereoCarrier::Atom(carrier_c),
            StereoCarrier::Atom(carrier_d),
        ]
    );
    assert!(!ranked.pseudo_asymmetric_ordering);
}

#[test]
fn rule6_tetrahedral_retry_rejects_parity_unstable_two_partition_rankings() {
    let carrier_a = AtomIndex::new(0);
    let carrier_b = AtomIndex::new(1);
    let carrier_c = AtomIndex::new(2);
    let carrier_d = AtomIndex::new(3);
    let signatures = vec![
        (
            StereoCarrier::Atom(carrier_a),
            signature(LigandTree {
                priority: node_priority_with_rule6_atom(8, carrier_a),
                children: Vec::new(),
            }),
        ),
        (
            StereoCarrier::Atom(carrier_b),
            signature(LigandTree {
                priority: node_priority_with_rule6_atom(8, carrier_b),
                children: Vec::new(),
            }),
        ),
        (
            StereoCarrier::Atom(carrier_c),
            signature(LigandTree {
                priority: node_priority_with_rule6_atom(7, carrier_c),
                children: Vec::new(),
            }),
        ),
        (
            StereoCarrier::Atom(carrier_d),
            signature(LigandTree {
                priority: node_priority_with_rule6_atom(6, carrier_d),
                children: Vec::new(),
            }),
        ),
    ];
    let element = StereoElementId::new(0);

    let issue = rank_tetrahedral_signatures_with_rule6(element, &signatures)
        .expect_err("odd successful reference permutations must remain unresolved");

    assert_eq!(issue, CipAssignmentFailure::UnresolvedPriority { element });
}

fn s4_rule6_signatures(
    child_reference_counts: [[usize; 4]; 4],
) -> Vec<(StereoCarrier, LigandSignature)> {
    let carriers = [
        AtomIndex::new(0),
        AtomIndex::new(1),
        AtomIndex::new(2),
        AtomIndex::new(3),
    ];
    carriers
        .iter()
        .copied()
        .enumerate()
        .map(|(carrier_index, carrier)| {
            let mut children = Vec::new();
            for (reference_index, reference) in carriers.iter().copied().enumerate() {
                for _ in 0..child_reference_counts[carrier_index][reference_index] {
                    children.push(LigandTree {
                        priority: node_priority_with_rule6_atom(1, reference),
                        children: Vec::new(),
                    });
                }
            }
            (
                StereoCarrier::Atom(carrier),
                signature(LigandTree {
                    priority: node_priority_with_rule6_atom(6, carrier),
                    children,
                }),
            )
        })
        .collect()
}

#[test]
fn rule6_s4_retry_accepts_parity_stable_reference_rankings() {
    let signatures = s4_rule6_signatures([[0, 2, 0, 2], [2, 0, 2, 0], [1, 0, 2, 1], [0, 1, 1, 2]]);

    let ranked = rank_tetrahedral_signatures_with_rule6(StereoElementId::new(0), &signatures)
        .expect("Rule 6 should accept parity-stable S4 rankings");

    assert_eq!(
        ranked.carriers,
        vec![
            StereoCarrier::Atom(AtomIndex::new(0)),
            StereoCarrier::Atom(AtomIndex::new(1)),
            StereoCarrier::Atom(AtomIndex::new(2)),
            StereoCarrier::Atom(AtomIndex::new(3)),
        ]
    );
    assert!(!ranked.pseudo_asymmetric_ordering);
}

#[test]
fn rule6_s4_retry_rejects_parity_unstable_reference_rankings() {
    let element = StereoElementId::new(0);
    let signatures = s4_rule6_signatures([[0, 2, 1, 1], [2, 0, 0, 2], [1, 1, 2, 0], [0, 0, 2, 2]]);

    let issue = rank_tetrahedral_signatures_with_rule6(element, &signatures)
        .expect_err("odd reference permutations must remain unresolved");

    assert_eq!(issue, CipAssignmentFailure::UnresolvedPriority { element });
}

#[test]
fn ligand_tree_compares_highest_priority_branch_before_lower_siblings() {
    let oxygen_to_carbon = LigandTree {
        priority: node_priority(8, 0, 0),
        children: vec![one_node_signature(0, 0)],
    };
    let oxygen_to_hydrogen = LigandTree {
        priority: node_priority(8, 0, 0),
        children: vec![LigandTree {
            priority: node_priority(1, 0, 0),
            children: Vec::new(),
        }],
    };
    let carbon_to_nitrogen = LigandTree {
        priority: node_priority(6, 0, 0),
        children: vec![LigandTree {
            priority: node_priority(7, 0, 0),
            children: Vec::new(),
        }],
    };
    let carbon_to_oxygen = LigandTree {
        priority: node_priority(6, 0, 0),
        children: vec![LigandTree {
            priority: node_priority(8, 0, 0),
            children: Vec::new(),
        }],
    };

    let left = signature(LigandTree {
        priority: node_priority(6, 0, 0),
        children: vec![oxygen_to_carbon, carbon_to_oxygen],
    });
    let right = signature(LigandTree {
        priority: node_priority(6, 0, 0),
        children: vec![oxygen_to_hydrogen, carbon_to_nitrogen],
    });

    assert_eq!(left.compare(&right), Ordering::Greater);
}

#[test]
fn ligand_tree_compares_immediate_sibling_list_before_recursing() {
    let oxygen_to_hydrogen = LigandTree {
        priority: node_priority(8, 0, 0),
        children: vec![LigandTree {
            priority: node_priority(1, 0, 0),
            children: Vec::new(),
        }],
    };
    let oxygen_to_phosphorus = LigandTree {
        priority: node_priority(8, 0, 0),
        children: vec![LigandTree {
            priority: node_priority(15, 0, 0),
            children: Vec::new(),
        }],
    };
    let carbon = one_node_signature(0, 0);
    let hydrogen = LigandTree {
        priority: node_priority(1, 0, 0),
        children: Vec::new(),
    };

    let left = signature(LigandTree {
        priority: node_priority(6, 0, 0),
        children: vec![oxygen_to_hydrogen, carbon],
    });
    let right = signature(LigandTree {
        priority: node_priority(6, 0, 0),
        children: vec![oxygen_to_phosphorus, hydrogen],
    });

    assert_eq!(left.compare(&right), Ordering::Greater);
}

#[test]
fn duplicate_nodes_have_no_isotope_priority() {
    let mut mol = crate::topology::TopologyEditor::new();
    let mut isotope = Atom::new(Element::from_symbol("C").expect("carbon"));
    isotope.isotope = NonZeroU16::new(13);
    let atom = mol.add_atom(isotope).expect("atom identifier capacity");

    let normal = LigandNode::Atom {
        atom,
        previous: None,
        path: vec![atom],
        duplicate: None,
        terminal: false,
    };
    let duplicate = LigandNode::Atom {
        atom,
        previous: None,
        path: Vec::new(),
        duplicate: Some(DuplicateNode::Bond {
            atomic_number: None,
        }),
        terminal: true,
    };

    let mol = mol.into_unchecked();
    assert_eq!(normal.rule2_mass(&mol), Rule2Mass::isotope(6, 13));
    assert_eq!(duplicate.rule2_mass(&mol), Rule2Mass::ZERO);
}

#[test]
fn rule1a_uses_mancude_fractional_atomic_numbers_for_bond_duplicates() {
    let mut mol = crate::topology::TopologyEditor::new();
    let atoms = (0..6)
        .map(|index| {
            let symbol = if index == 3 { "N" } else { "C" };
            mol.add_atom(Atom::new(Element::from_symbol(symbol).expect("element")))
                .expect("atom identifier capacity")
        })
        .collect::<Vec<_>>();
    for (left, right, order) in [
        (0, 1, BondOrder::Double),
        (1, 2, BondOrder::Single),
        (2, 3, BondOrder::Double),
        (3, 4, BondOrder::Single),
        (4, 5, BondOrder::Double),
        (5, 0, BondOrder::Single),
    ] {
        mol.add_bond(atoms[left], atoms[right], order)
            .expect("ring bond");
    }
    let mol = mol.into_unchecked();
    let mut perception = Perception::empty(&mol);
    for (index, atom) in atoms.iter().copied().enumerate() {
        perception.set_inferred_hydrogens(atom, if index == 3 { 0 } else { 1 });
    }
    let view = Perceived::unchecked(&mol, &perception);

    let fractions = cip_mancude_atoms(view);
    let duplicate =
        |index: usize| fractions[atoms[index].index()].map(|atom| atom.duplicate_atomic_number);

    assert_eq!(duplicate(2), Some(AtomicNumberFraction::new(13, 2)));
    assert_eq!(duplicate(3), Some(AtomicNumberFraction::new(6, 1)));
    assert_eq!(duplicate(4), Some(AtomicNumberFraction::new(13, 2)));
    assert_eq!(duplicate(0), Some(AtomicNumberFraction::new(6, 1)));

    let node = LigandNode::Atom {
        atom: atoms[2],
        previous: Some(atoms[1]),
        path: vec![atoms[1], atoms[2]],
        duplicate: None,
        terminal: false,
    };
    let mut next = Vec::new();
    node.extend(view, &fractions, false, &mut next);

    let normal_nitrogen = next
        .iter()
        .find(|child| {
            matches!(
                child,
                LigandNode::Atom {
                    atom,
                    duplicate: None,
                    ..
                } if *atom == atoms[3]
            )
        })
        .expect("normal nitrogen child");
    let duplicate_nitrogen = next
        .iter()
        .find(|child| {
            matches!(
                child,
                LigandNode::Atom {
                    atom,
                    duplicate: Some(DuplicateNode::Bond { .. }),
                    ..
                } if *atom == atoms[3]
            )
        })
        .expect("duplicate nitrogen child");
    let element = StereoElementId::new(0);
    let descriptor_context = DescriptorContext::new(element);
    let build_context = LigandBuildContext {
        mol: view,
        descriptor_context: &descriptor_context,
        options: CipAssignmentOptions::default(),
        mancude_atoms: &fractions,
        atropisomer_mode: false,
    };

    assert_eq!(
        normal_nitrogen.priority(&build_context).atomic_number,
        AtomicNumberFraction::element(7)
    );
    assert_eq!(
        duplicate_nitrogen.priority(&build_context).atomic_number,
        AtomicNumberFraction::new(13, 2)
    );
}

#[test]
fn higher_order_bond_expansion_creates_terminal_duplicate_nodes() {
    let mut mol = crate::topology::TopologyEditor::new();
    let root = mol
        .add_atom(Atom::new(Element::from_symbol("C").expect("carbon")))
        .expect("atom identifier capacity");
    let carbon = mol
        .add_atom(Atom::new(Element::from_symbol("C").expect("carbon")))
        .expect("atom identifier capacity");
    let oxygen = mol
        .add_atom(Atom::new(Element::from_symbol("O").expect("oxygen")))
        .expect("atom identifier capacity");
    mol.add_bond(root, carbon, BondOrder::Single)
        .expect("root bond");
    mol.add_bond(carbon, oxygen, BondOrder::Double)
        .expect("double bond");

    let node = LigandNode::Atom {
        atom: carbon,
        previous: Some(root),
        path: vec![root, carbon],
        duplicate: None,
        terminal: false,
    };
    let mut next = Vec::new();
    let mol = mol.into_unchecked();
    let perception = Perception::empty(&mol);
    let view = Perceived::unchecked(&mol, &perception);
    let fractions = cip_mancude_atoms(view);
    node.extend(view, &fractions, false, &mut next);

    assert_eq!(next.len(), 2);
    assert!(next.contains(&LigandNode::Atom {
        atom: oxygen,
        previous: Some(carbon),
        path: vec![root, carbon, oxygen],
        duplicate: None,
        terminal: false,
    }));
    assert!(next.contains(&LigandNode::Atom {
        atom: oxygen,
        previous: Some(carbon),
        path: Vec::new(),
        duplicate: Some(DuplicateNode::Bond {
            atomic_number: None,
        }),
        terminal: true,
    }));
}

#[test]
fn atropisomer_digraph_retains_multiple_bond_duplicates_at_original_root() {
    let mut molecule = TopologyEditor::new();
    let root = molecule
        .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
        .unwrap();
    let neighbor = molecule
        .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
        .unwrap();
    molecule
        .add_bond(root, neighbor, BondOrder::Double)
        .unwrap();
    let molecule = molecule.into_unchecked();
    let perception = Perception::empty(&molecule);
    let view = Perceived::unchecked(&molecule, &perception);
    for atropisomer_mode in [false, true] {
        let fractions = cip_mancude_atoms(view);
        for (atom, previous, path) in [
            (root, None, vec![root]),
            (neighbor, Some(root), vec![root, neighbor]),
        ] {
            let node = LigandNode::Atom {
                atom,
                previous,
                path,
                duplicate: None,
                terminal: false,
            };
            let mut children = Vec::new();
            node.extend(view, &fractions, atropisomer_mode, &mut children);
            let duplicates = children
                .iter()
                .filter(|child| {
                    matches!(
                        child,
                        LigandNode::Atom {
                            duplicate: Some(DuplicateNode::Bond { .. }),
                            ..
                        }
                    )
                })
                .count();
            assert_eq!(duplicates, usize::from(atropisomer_mode));
        }
    }
}

#[test]
fn axial_auxiliary_labels_are_derived_from_the_local_digraph() {
    for (orientation, expected) in [
        (AxisOrientation::Clockwise, StereoDescriptor::P),
        (AxisOrientation::CounterClockwise, StereoDescriptor::M),
    ] {
        let mut molecule = TopologyEditor::new();
        let atoms = ["C", "C", "C", "F", "Cl", "Br"].map(|symbol| {
            molecule
                .add_atom(Atom::new(Element::from_symbol(symbol).unwrap()))
                .unwrap()
        });
        let [root, left, right, fluorine, chlorine, bromine] = atoms;
        let axis = molecule.add_bond(left, right, BondOrder::Single).unwrap();
        for (a, b) in [
            (root, left),
            (left, fluorine),
            (right, chlorine),
            (right, bromine),
        ] {
            molecule.add_bond(a, b, BondOrder::Single).unwrap();
        }
        let element = molecule
            .add_stereo_element(StereoElement::new(StereoElementKind::Axis(AxisStereo {
                axis,
                carriers: [StereoCarrier::Atom(fluorine), StereoCarrier::Atom(bromine)],
                orientation: Some(orientation),
            })))
            .unwrap();
        let primary = StereoElementId::new(element.raw() + 1);
        let molecule = molecule.into_unchecked();
        let perception = Perception::empty(&molecule);
        let view = Perceived::unchecked(&molecule, &perception);
        let fractions = cip_mancude_atoms(view);
        let options = CipAssignmentOptions::default();
        let graph = build_auxiliary_graph(view, root, options, &fractions, false).unwrap();
        let mut descriptors = DescriptorContext::new(primary);
        precompute_auxiliary_descriptors(
            view,
            &mut descriptors,
            &graph,
            options,
            &fractions,
            false,
        );
        assert_eq!(
            descriptors.aux_labels.get(&AuxDescriptorKey {
                element,
                path: vec![root, left]
            }),
            Some(&expected)
        );
        assert!(perception.cip().is_none());
    }
}

#[test]
fn charged_mancude_atom_has_one_duplicate() {
    // Cyclopentadienide with the charge at C3. Every ring atom shares one
    // pi-bond duplicate of Z = 24/5, the charged one too, whichever way the
    // digraph enters it.
    let mut mol = TopologyEditor::new();
    let atoms = (0..5)
        .map(|index| {
            let mut atom = Atom::new(Element::from_symbol("C").expect("carbon"));
            if index == 2 {
                atom.formal_charge = -1;
            }
            mol.add_atom(atom).expect("atom identifier capacity")
        })
        .collect::<Vec<_>>();
    for (left, right, order) in [
        (0, 1, BondOrder::Double),
        (1, 2, BondOrder::Single),
        (2, 3, BondOrder::Single),
        (3, 4, BondOrder::Double),
        (4, 0, BondOrder::Single),
    ] {
        mol.add_bond(atoms[left], atoms[right], order)
            .expect("ring bond");
    }
    let mol = mol.into_unchecked();
    let mut perception = Perception::empty(&mol);
    for atom in &atoms {
        perception.set_inferred_hydrogens(*atom, 1);
    }
    let view = Perceived::unchecked(&mol, &perception);
    let fractions = cip_mancude_atoms(view);

    for (atom, entered_from) in [(2, 1), (2, 3), (0, 4), (1, 2)] {
        let node = LigandNode::Atom {
            atom: atoms[atom],
            previous: Some(atoms[entered_from]),
            path: vec![atoms[entered_from], atoms[atom]],
            duplicate: None,
            terminal: false,
        };
        let mut next = Vec::new();
        node.extend(view, &fractions, false, &mut next);
        let duplicates = next
            .iter()
            .filter_map(|child| match child {
                LigandNode::Atom {
                    duplicate: Some(DuplicateNode::Bond { atomic_number }),
                    terminal: true,
                    ..
                } => Some(*atomic_number),
                _ => None,
            })
            .collect::<Vec<_>>();
        assert_eq!(
            duplicates,
            vec![Some(AtomicNumberFraction::new(24, 5))],
            "atom {atom} entered from {entered_from}"
        );
        assert_eq!(next.len(), 3, "H, ring neighbour, duplicate");
    }
}

#[test]
fn a_ranking_rests_on_unranked_elements_without_auxiliary_descriptors() {
    // The amine's center ranks its ligands by the fluorinated centers in
    // them. The center between each pair of those is nonstereogenic, so its
    // stated configuration has no descriptor in any digraph.
    let mut editor =
        crate::smiles::to_topology("N[C@H](C([C@H](F)C)[C@H](F)C)C([C@@H](F)C)[C@@H](F)C")
            .unwrap()
            .into_editor();
    for [center, first, second] in [[2, 3, 6], [9, 10, 13]] {
        let atom = |index| StereoCarrier::Atom(AtomIndex::new(index));
        editor
            .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
                TetrahedralStereo {
                    center: AtomIndex::new(center),
                    carriers: [
                        atom(1),
                        StereoCarrier::ImplicitHydrogen,
                        atom(first),
                        atom(second),
                    ],
                    orientation: Some(TetrahedralOrientation::Clockwise),
                },
            )))
            .unwrap();
    }
    let molecule = editor.finish().unwrap().0;
    let mut perception = Perception::of(&molecule).unwrap();
    let options = CipAssignmentOptions::default();
    let report = assign_cip_descriptors(&molecule, &mut perception, options).unwrap();
    let view = Perceived::unchecked(&molecule, &perception);
    let [inner, _] = report.skipped() else {
        panic!("two nonstereogenic centers: {report:?}");
    };
    let amine = report.assigned()[0].element();
    let fluorinated = report.assigned()[1].element();
    let rests =
        |element, unranked| ranking_rests_on(view, element, options, &HashSet::from([unranked]));

    assert!(rests(amine, inner.element()));
    // A descriptor worked out in the amine's own digraph is known.
    assert!(!rests(amine, fluorinated));
    // Constitution ranks a fluorinated center whatever the others are.
    assert!(!rests(fluorinated, inner.element()));

    // Were the inner center unranked, the amine would lose its descriptor and
    // the fluorinated centers keep theirs.
    let mut partial = report.clone();
    let failure = CipAssignmentFailure::UnresolvedPriority {
        element: inner.element(),
    };
    partial.skipped.remove(0);
    partial.unranked.push(failure);
    withdraw_dependent_results(view, options, &mut partial);
    assert!(partial
        .unranked()
        .contains(&CipAssignmentFailure::UnresolvedPriority { element: amine }));
    assert!(partial
        .assigned()
        .iter()
        .all(|assigned| assigned.element() != amine));
    assert!(partial
        .assigned()
        .iter()
        .any(|assigned| assigned.element() == fluorinated));
}
