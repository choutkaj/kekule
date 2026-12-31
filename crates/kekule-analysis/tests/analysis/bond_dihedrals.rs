use kekule_chem::diagnostics::ChemistryErrorKind;
use kekule_core::diagnostics::{GeometryErrorKind, TopologyMismatch};
use kekule_core::diagnostics::{LimitExceeded, Resource};
use std::sync::Arc;

use kekule_core::{
    math::{PeriodicCell, Point3, Vector3},
    molecule::{Atom, BondOrder, Element},
    stereo::{StereoDescriptor, StereoElementKind},
    structure::measure::ConnectivityCheck,
    structure::{Geometry, Positions, Structure, StructureSet},
    topology::{AtomIndex, BondIndex, TopologyEditor},
};

use kekule_chem::{
    perception::Perception,
    smiles,
    stereo::cip::{assign_cip_descriptors, CipAssignmentOptions},
    structure::measure::BondDihedral,
};

use crate::errors::{assert_geometry_error, geometry_kind, ranking_failure};

/// The structure of `smiles` with its default perception, or with an empty
/// one when `perceive` is false.
fn make_structure(smiles: &str, perceive: bool) -> (Structure, Perception) {
    let molecule = smiles::read(smiles, &Default::default()).unwrap().topology;
    let perception = if perceive {
        Perception::of(&molecule).unwrap()
    } else {
        Perception::empty(&molecule)
    };
    let points = molecule
        .atom_ids()
        .enumerate()
        .map(|(i, _)| {
            let t = i as f64;
            Point3::new(t, t * t, t * t * t)
        })
        .collect::<Vec<_>>();
    let structure = Structure::new(molecule, Positions::from_nm(points).unwrap()).unwrap();
    (structure, perception)
}

fn bond(structure: &Structure, b: usize, c: usize) -> BondIndex {
    let ids = structure.topology().atom_ids().collect::<Vec<_>>();
    structure.topology().bond_between(ids[b], ids[c]).unwrap()
}

fn definition(structure: &Structure, perception: &Perception, b: usize, c: usize) -> BondDihedral {
    BondDihedral::new(
        structure.shared_topology(),
        perception,
        bond(structure, b, c),
        Default::default(),
    )
    .unwrap()
}

#[test]
fn references_follow_cip_elements_isotopes_deep_ligands_and_rings() {
    for (smiles, b, c, a, d) in [
        ("FC(Cl)C(Br)I", 1, 3, 2, 5),
        ("[12CH3]C([13CH3])CC", 1, 3, 2, 4),
        ("CC(CO)CC", 1, 4, 2, 5),
        ("CC(C=O)CC", 1, 4, 2, 5),
        ("CC(C1CC1)CC", 1, 5, 2, 6),
        ("CC(c1ccccc1)CC", 1, 8, 2, 9),
        ("[H]C([2H])CC", 1, 3, 2, 4),
    ] {
        let (structure, perception) = make_structure(smiles, true);
        let topology = structure.shared_topology();
        let selected = definition(&structure, &perception, b, c);
        let ids = structure.topology().atom_ids().collect::<Vec<_>>();
        assert_eq!(
            selected.atoms(),
            Some([ids[a], ids[b], ids[c], ids[d]]),
            "{smiles}"
        );
        assert_eq!(
            selected.measure(structure.as_structure_view()).unwrap(),
            Some(
                kekule_core::structure::measure::dihedral(
                    structure.as_structure_view(),
                    ids[a],
                    ids[b],
                    ids[c],
                    ids[d],
                    ConnectivityCheck::Unrestricted
                )
                .unwrap()
            )
        );
        assert!(Arc::ptr_eq(&topology, &structure.shared_topology()));
    }
}

#[test]
fn tied_references_are_smallest_ids_and_do_not_follow_coordinates() {
    let (mut structure, perception) = make_structure("CC(C)C(C)C", true);
    let selected = definition(&structure, &perception, 1, 3);
    let ids = structure.topology().atom_ids().collect::<Vec<_>>();
    assert_eq!(selected.atoms(), Some([ids[0], ids[1], ids[3], ids[4]]));
    // The alternative methyl reference stays off axis, while the chosen one
    // becomes collinear. It must not be substituted just to obtain an angle.
    for (id, point) in [
        (ids[0], Point3::new(0.0, -1.0, 0.0)),
        (ids[1], Point3::origin()),
        (ids[3], Point3::new(0.0, 1.0, 0.0)),
        (ids[4], Point3::new(0.0, 1.0, 1.0)),
    ] {
        structure.set_position(id, point).unwrap();
    }
    assert!(kekule_core::structure::measure::dihedral(
        structure.as_structure_view(),
        ids[2],
        ids[1],
        ids[3],
        ids[4],
        ConnectivityCheck::Unrestricted
    )
    .is_ok());
    assert_eq!(
        selected.measure(structure.as_structure_view()).unwrap(),
        None
    );
    assert_eq!(
        definition(&structure, &perception, 1, 3).atoms(),
        selected.atoms()
    );
    assert_eq!(
        kekule_chem::structure::measure::bond_dihedral(
            structure.as_structure_view(),
            &perception,
            selected.bond()
        )
        .unwrap(),
        None
    );
    structure
        .set_position(ids[0], Point3::new(1.0, 0.0, 0.0))
        .unwrap();
    let angle = selected
        .measure(structure.as_structure_view())
        .unwrap()
        .unwrap()
        .as_degrees();
    assert!((angle + 90.0).abs() < 1e-10);
}

#[test]
fn id_ties_ignore_bond_insertion_order_and_endpoint_orientation() {
    let mut editor = TopologyEditor::new();
    let atoms = (0..6)
        .map(|_| {
            editor
                .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
                .unwrap()
        })
        .collect::<Vec<_>>();
    // Higher-ID alternatives are inserted first, and the axis is stored C-B.
    for (a, b) in [(2, 1), (5, 3), (3, 1), (4, 3), (0, 1)] {
        editor
            .add_bond(atoms[a], atoms[b], BondOrder::Single)
            .unwrap();
    }
    let (molecule, _) = editor.finish().unwrap();
    let perception = Perception::of(&molecule).unwrap();
    let structure = Structure::new(molecule, Positions::zeros(6)).unwrap();
    let ids = structure.topology().atom_ids().collect::<Vec<_>>();
    assert_eq!(
        definition(&structure, &perception, 1, 3).atoms(),
        Some([ids[0], ids[1], ids[3], ids[4]])
    );
}

#[test]
fn iterator_retains_all_bonds_and_none_is_not_a_rotatability_filter() {
    for (smiles, expected) in [
        ("CCCC", vec![false, true, false]),
        ("CC=CC", vec![false, true, false]),
        ("CC", vec![false]),
        ("C1CC1", vec![false; 3]),
    ] {
        let (structure, perception) = make_structure(smiles, true);
        let iter = kekule_chem::structure::measure::bond_dihedrals(
            structure.as_structure_view(),
            &perception,
        );
        assert_eq!(iter.len(), structure.topology().bond_count());
        let values = iter.collect::<Vec<_>>();
        assert_eq!(
            values.iter().map(|(id, _)| *id).collect::<Vec<_>>(),
            structure.topology().bond_ids().collect::<Vec<_>>()
        );
        assert_eq!(
            values
                .into_iter()
                .map(|(_, result)| result.unwrap().is_some())
                .collect::<Vec<_>>(),
            expected,
            "{smiles}"
        );
    }
    let (structure, perception) = make_structure("[He]", true);
    assert_eq!(
        kekule_chem::structure::measure::bond_dihedrals(structure.as_structure_view(), &perception)
            .len(),
        0
    );
}

#[test]
fn geometry_absence_is_distinct_from_overflow_and_foreign_topologies() {
    let (mut structure, perception) = make_structure("CCCC", true);
    let selected = definition(&structure, &perception, 1, 2);
    let ids = structure.topology().atom_ids().collect::<Vec<_>>();
    structure
        .set_position(ids[0], Point3::new(f64::MAX, 0.0, 0.0))
        .unwrap();
    structure
        .set_position(ids[1], Point3::new(-f64::MAX, 0.0, 0.0))
        .unwrap();
    assert_geometry_error(
        selected.measure(structure.as_structure_view()),
        GeometryErrorKind::NumericalFailure,
        "The coordinates exceed the numerical range or precision.",
    );
    for &id in &ids {
        structure.set_position(id, Point3::origin()).unwrap();
    }
    assert_eq!(
        selected.measure(structure.as_structure_view()).unwrap(),
        None
    );
    let (foreign, _) = make_structure("CCCC", true);
    assert_eq!(
        geometry_kind(selected.measure(foreign.as_structure_view())),
        GeometryErrorKind::TopologyMismatch(TopologyMismatch::Structure)
    );
    let absent = definition(&structure, &perception, 0, 1);
    assert_eq!(absent.atoms(), None);
    assert_eq!(
        geometry_kind(absent.measure(foreign.as_structure_view())),
        GeometryErrorKind::TopologyMismatch(TopologyMismatch::Structure)
    );
    {
        let invalid = BondIndex::new(99);
        assert!(
            matches!(geometry_kind(BondDihedral::new(structure.shared_topology(), &perception, invalid, Default::default())), GeometryErrorKind::MissingBond(id) if id == invalid)
        );
    }
}

#[test]
fn losing_reference_ties_do_not_exhaust_ranking_bounds() {
    // The ethyl reference wins after one shell, regardless of its position
    // among the two tied methyl references.
    for (smiles, b, a) in [
        ("CC(C)(CC)CO", 1, 3),
        ("CC(CC)(C)CO", 1, 2),
        ("CCC(C)(C)CO", 2, 1),
    ] {
        let (structure, perception) = make_structure(smiles, true);
        let ids = structure.topology().atom_ids().collect::<Vec<_>>();
        for options in [
            CipAssignmentOptions {
                max_depth: 1,
                ..CipAssignmentOptions::default()
            },
            CipAssignmentOptions {
                max_nodes: 4,
                ..CipAssignmentOptions::default()
            },
        ] {
            let selected = BondDihedral::new(
                structure.shared_topology(),
                &perception,
                bond(&structure, b, 5),
                options,
            )
            .unwrap();
            assert_eq!(selected.atoms(), Some([ids[a], ids[b], ids[5], ids[6]]));
        }
    }
    // Losing branches may also extend beyond the default depth limit.
    let chain = "C".repeat(70);
    let (structure, perception) = make_structure(&format!("C({chain})({chain})(C(F)F)CO"), true);
    let ids = structure.topology().atom_ids().collect::<Vec<_>>();
    assert_eq!(
        definition(&structure, &perception, 0, 144).atoms(),
        Some([ids[141], ids[0], ids[144], ids[145]])
    );
}

#[test]
fn only_possible_maxima_consume_further_ranking_budget() {
    // The tert-butyl reference loses to both fluorinated references at shell 1.
    // Its next shell would exceed seven nodes, while the tied maxima complete
    // within that budget and must use the smaller atom ID.
    let (structure, perception) = make_structure("C(C(C)(C)C)(C(F)C)(C(F)C)CO", true);
    let axis = bond(&structure, 0, 11);
    let ids = structure.topology().atom_ids().collect::<Vec<_>>();
    let selected = BondDihedral::new(
        structure.shared_topology(),
        &perception,
        axis,
        CipAssignmentOptions {
            max_depth: 2,
            max_nodes: 7,
        },
    )
    .unwrap();
    assert_eq!(selected.atoms(), Some([ids[5], ids[0], ids[11], ids[12]]));
    // Discarding a loser must not turn an unfinished tie among winners into
    // an atom-ID tie, for either kind of resource bound.
    for (options, expected) in [
        (
            CipAssignmentOptions {
                max_depth: 1,
                max_nodes: 7,
            },
            LimitExceeded::first_beyond(Resource::DigraphDepth, 1),
        ),
        (
            CipAssignmentOptions {
                max_depth: 2,
                max_nodes: 4,
            },
            LimitExceeded::first_beyond(Resource::DigraphNodes, 4),
        ),
    ] {
        let error = ranking_failure(
            BondDihedral::new(structure.shared_topology(), &perception, axis, options),
            axis,
        );
        assert_eq!(error.kind(), &ChemistryErrorKind::Limit(expected));
        assert_eq!(
            error.to_string(),
            format!("CIP ranking exceeded its {}.", expected.describe())
        );
    }
}

#[test]
fn incomplete_ranking_is_an_error_not_an_atom_id_tie() {
    let (structure, perception) = make_structure("CC(CO)CC", true);
    let axis = bond(&structure, 1, 4);
    for (options, expected) in [
        (
            CipAssignmentOptions {
                max_depth: 0,
                max_nodes: 100_000,
            },
            LimitExceeded::first_beyond(Resource::DigraphDepth, 0),
        ),
        (
            CipAssignmentOptions {
                max_depth: 64,
                max_nodes: 1,
            },
            LimitExceeded::first_beyond(Resource::DigraphNodes, 1),
        ),
    ] {
        let error = ranking_failure(
            BondDihedral::new(structure.shared_topology(), &perception, axis, options),
            axis,
        );
        assert_eq!(error.kind(), &ChemistryErrorKind::Limit(expected));
        assert_eq!(
            error.to_string(),
            format!("CIP ranking exceeded its {}.", expected.describe())
        );
    }
    let (unperceived, unperceived_perception) = make_structure("CC(CO)CC", false);
    assert!(matches!(
        ranking_failure(
            BondDihedral::new(
                unperceived.shared_topology(),
                &unperceived_perception,
                bond(&unperceived, 1, 4),
                Default::default()
            ),
            bond(&unperceived, 1, 4)
        )
        .kind(),
        ChemistryErrorKind::UnknownHydrogenCount(_)
    ));
    // A proved element ordering needs no complete digraph or deep exploration.
    let (structure, perception) = make_structure("FC(Cl)C(Br)I", true);
    let tiny = BondDihedral::new(
        structure.shared_topology(),
        &perception,
        bond(&structure, 1, 3),
        CipAssignmentOptions {
            max_depth: 0,
            max_nodes: 1,
        },
    )
    .unwrap();
    assert_eq!(
        tiny.atoms(),
        definition(&structure, &perception, 1, 3).atoms()
    );
    let (unperceived_elements, unperceived_elements_perception) =
        make_structure("FC(Cl)C(Br)I", false);
    assert_eq!(
        definition(
            &unperceived_elements,
            &unperceived_elements_perception,
            1,
            3
        )
        .atoms(),
        tiny.atoms()
    );
    let (tied, tied_perception) = make_structure("CC(C)C(C)C", true);
    assert!(matches!(
        ranking_failure(
            BondDihedral::new(
                tied.shared_topology(),
                &tied_perception,
                bond(&tied, 1, 3),
                CipAssignmentOptions {
                    max_depth: 0,
                    max_nodes: 100_000
                }
            ),
            bond(&tied, 1, 3)
        )
        .kind(),
        ChemistryErrorKind::Limit(limit) if limit.resource() == Resource::DigraphDepth
    ));
    assert!(kekule_chem::structure::measure::bond_dihedrals(
        unperceived.as_structure_view(),
        &unperceived_perception
    )
    .any(|(_, result)| matches!(
        result.map_err(|error| error.kind().clone()),
        Err(GeometryErrorKind::Ranking { .. })
    )));
}

#[test]
fn references_stay_in_their_molecule_and_work_on_ensemble_views() {
    let (source, _) = make_structure("CCCC", true);
    let mut editor = TopologyEditor::new();
    for _ in 0..2 {
        editor.append(source.topology()).unwrap();
    }
    let (topology, _) = editor.finish().unwrap();
    let perception = Perception::of(&topology).unwrap();
    let points = [source.positions().values(), source.positions().values()].concat();
    let structure = Structure::new(topology, Positions::from_nm(points).unwrap()).unwrap();
    let [first, second] =
        <[_; 2]>::try_from(structure.topology().molecules().collect::<Vec<_>>()).unwrap();
    let axis = second.bonds()[1];
    let selected = BondDihedral::new(
        structure.shared_topology(),
        &perception,
        axis,
        Default::default(),
    )
    .unwrap();
    assert_eq!(selected.atoms().unwrap(), [4, 5, 6, 7].map(AtomIndex::new));
    assert_eq!(second.atoms(), [4, 5, 6, 7].map(AtomIndex::new));
    assert_ne!(first.atoms(), second.atoms());
    let expected = selected.measure(structure.as_structure_view()).unwrap();
    let member = Geometry::new(structure.positions().clone())
        .with_cell(PeriodicCell::orthorhombic(Vector3::new(1.0, 1.0, 1.0), [true; 3]).unwrap());
    let ensemble = StructureSet::from_geometries(structure.shared_topology(), [member]).unwrap();
    assert_eq!(
        selected.measure(ensemble.get(0).unwrap()).unwrap(),
        expected
    );
}

#[test]
fn represented_remote_stereo_distinguishes_constitutionally_tied_ligands() {
    // Changing only the configuration of both terminal centers swaps their
    // relative CIP preference without changing any atom identifiers.
    for (left_smiles, right_smiles, c, other_reference) in [
        ("C[C@H](F)C(CC)[C@H](F)C", "C[C@@H](F)C(CC)[C@@H](F)C", 4, 6),
        // A third, lower-priority methyl reference must stay discarded when
        // the tied maxima are reranked with auxiliary stereo descriptors.
        (
            "C[C@H](F)C(C)(CC)[C@H](F)C",
            "C[C@@H](F)C(C)(CC)[C@@H](F)C",
            5,
            7,
        ),
    ] {
        let (left, left_perception) = make_structure(left_smiles, true);
        let (right, right_perception) = make_structure(right_smiles, true);
        let left_atoms = definition(&left, &left_perception, 3, c).atoms().unwrap();
        let right_atoms = definition(&right, &right_perception, 3, c).atoms().unwrap();
        assert!([1, other_reference].contains(&left_atoms[0].raw()));
        assert!([1, other_reference].contains(&right_atoms[0].raw()));
        assert_ne!(left_atoms[0], right_atoms[0]);
        // For this simple enantiomorphic pair Rule 5 prefers R to S. Check the
        // direction as well as sensitivity to stereo, without installing labels
        // on either source structure.
        for (structure, perception, atoms) in [
            (&left, &left_perception, left_atoms),
            (&right, &right_perception, right_atoms),
        ] {
            let mut labelled = perception.clone();
            assign_cip_descriptors(structure.topology(), &mut labelled, Default::default())
                .unwrap();
            let (id, _) = structure.topology().stereo_elements().find(|(_, element)| matches!(&element.kind, StereoElementKind::Tetrahedral(stereo) if stereo.center == atoms[0])).unwrap();
            assert_eq!(
                labelled.cip().and_then(|cip| cip.cip_descriptor(id)),
                Some(StereoDescriptor::R)
            );
        }
    }
}

#[test]
fn embedded_alkene_stereo_uses_sequence_priority_before_atom_ids() {
    for (smiles, expected_reference) in [(r"C/C=C/C(CC)/C=C\C", 6), (r"C/C=C\C(CC)/C=C/C", 2)] {
        let (structure, perception) = make_structure(smiles, true);
        let atoms = definition(&structure, &perception, 3, 4).atoms().unwrap();
        assert_eq!(
            atoms[0],
            structure
                .topology()
                .atom_ids()
                .nth(expected_reference)
                .unwrap(),
            "{smiles}"
        );
    }
}
