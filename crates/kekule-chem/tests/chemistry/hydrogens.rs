use kekule_chem::descriptors::molecular_formula;
use kekule_chem::diagnostics::ChemistryErrorKind;
use kekule_chem::perception::{Perception, PerceptionStep};
use kekule_chem::smiles;
use kekule_core::molecule::{BondOrder, ImplicitHydrogens};
use kekule_core::topology::{AtomIndex, Topology, TopologyEditor};

/// The kind and message of a hydrogen transform that lacks valence
/// perception.
fn missing_valence() -> (ChemistryErrorKind, String) {
    (
        ChemistryErrorKind::MissingPerception(PerceptionStep::Valence),
        "Hydrogen counts are not perceived. Perceive valence first.".to_owned(),
    )
}

fn parse(source: &str) -> Topology {
    smiles::read(source).unwrap()
}

fn carbon(molecule: &Topology) -> AtomIndex {
    molecule
        .atoms()
        .find(|(_, a)| a.element().symbol() == "C")
        .unwrap()
        .0
}

#[test]
fn counts_describe_representation_independently_of_how_implicit_h_were_specified() {
    for (source, explicit, implicit) in [
        ("C", 0, 4),
        ("[CH4]", 0, 4),
        ("[H]C([H])([H])[H]", 4, 0),
        ("[H][CH3]", 1, 3),
        ("[2H][CH3]", 1, 3),
    ] {
        let molecule = parse(source);
        let p = Perception::perceive(&molecule).unwrap();
        let c = carbon(&molecule);
        assert_eq!(
            molecule.explicit_hydrogens(c).unwrap(),
            explicit,
            "{source}"
        );
        assert_eq!(p.implicit_hydrogens(c), Some(implicit), "{source}");
        assert_eq!(p.total_hydrogens(c), Some(4), "{source}");
        let formula = molecular_formula(&molecule, &p).unwrap();
        assert_eq!(
            formula.count(kekule_core::molecule::Element::from_symbol("H").unwrap()),
            4
        );
    }
}

#[test]
fn fixed_counts_are_known_without_perception_and_unknown_is_not_zero() {
    for (source, expected) in [
        ("C", None),
        ("[C]", Some(0)),
        ("[CH3]", Some(3)),
        ("[NH4+]", Some(4)),
    ] {
        let molecule = parse(source);
        let p = Perception::empty(&molecule);
        let atom = molecule.atom_indices().next().unwrap();
        assert_eq!(p.implicit_hydrogens(atom), expected, "{source}");
        assert_eq!(p.total_hydrogens(atom), expected, "{source}");
        assert_eq!(molecule.explicit_hydrogens(atom).unwrap(), 0);
    }
    let molecule = parse("C");
    let p = Perception::empty(&molecule);
    let invalid = AtomIndex::new(999);
    assert!(molecule.explicit_hydrogens(invalid).is_none());
    assert!(p.implicit_hydrogens(invalid).is_none());
    assert!(p.total_hydrogens(invalid).is_none());
}

#[test]
fn edits_invalidate_inference_and_preserve_fixed_counts() {
    for (source, after_edit, after_perception) in [("CC", None, 2), ("[CH3]C", Some(2), 2)] {
        let molecule = parse(source);
        let c = carbon(&molecule);
        let bond = molecule.bond_indices().next().unwrap();
        let mut editor = molecule.into_editor();
        editor.set_bond_order(bond, BondOrder::Double).unwrap();
        assert_eq!(editor.explicit_hydrogens(c).unwrap(), 0);
        let (molecule, _) = editor.finish().unwrap();
        // Before perception of the edited molecule, only a fixed count is known.
        let unperceived = Perception::empty(&molecule);
        assert_eq!(unperceived.implicit_hydrogens(c), after_edit);
        assert_eq!(unperceived.total_hydrogens(c), after_edit);
        if source.starts_with('[') {
            // The fixed count stays fixed and settles: the carbon gives up the
            // hydrogen whose valence the double bond takes.
            assert_eq!(
                molecule.atom(c).unwrap().hydrogens(),
                ImplicitHydrogens::Fixed(2)
            );
        }
        let p = Perception::perceive(&molecule).unwrap();
        assert_eq!(p.implicit_hydrogens(c), Some(after_perception));
    }
}

#[test]
fn topology_counts_follow_each_equal_molecule_and_reject_foreign_atoms() {
    let molecule = parse("[H][CH3]");
    let c = carbon(&molecule);
    let local = molecule.molecule(0).unwrap().local_index(c).unwrap();
    let mut editor = TopologyEditor::new();
    editor.append(&molecule).unwrap();
    editor.append(&molecule).unwrap();
    let (topology, _) = editor.finish().unwrap();
    let p = Perception::perceive(&topology).unwrap();
    assert_eq!(topology.unique_molecules().len(), 1);
    for member in topology.molecules() {
        let atom = member.atom_indices()[local];
        assert_eq!(topology.explicit_hydrogens(atom), Some(1));
        assert_eq!(p.implicit_hydrogens(atom), Some(3));
        assert_eq!(p.total_hydrogens(atom), Some(4));
    }
    let invalid = AtomIndex::new(999);
    assert!(topology.atom(invalid).is_none());
    assert!(p.total_hydrogens(invalid).is_none());
}

#[test]
fn conversion_preserves_composition_and_reports_explicit_and_implicit_counts() {
    for source in ["C", "[CH4]", "[H][CH3]", "[2H][CH3]", "[H:7][CH3]"] {
        let mut molecule = parse(source);
        let p = Perception::perceive(&molecule).unwrap();
        let c = carbon(&molecule);
        let formula = molecular_formula(&molecule, &p).unwrap();
        let original_implicit = p.implicit_hydrogens(c).unwrap();
        let rewrite = kekule_chem::hydrogens::add_hydrogens(&molecule, &p).unwrap();
        molecule = rewrite.topology;
        assert_eq!(rewrite.report.added.len(), original_implicit);
        let p = Perception::perceive(&molecule).unwrap();
        assert_eq!(molecule.explicit_hydrogens(c).unwrap(), 4);
        assert_eq!(p.implicit_hydrogens(c), Some(0));
        let rewrite = kekule_chem::hydrogens::remove_hydrogens(&molecule, &p).unwrap();
        molecule = rewrite.topology;
        let report = rewrite.report;
        let retained = usize::from(source.contains("2H") || source.contains(":7"));
        assert_eq!(report.retained.len(), retained);
        assert_eq!(report.adjustments[0].explicit_hydrogens, retained);
        assert_eq!(report.adjustments[0].implicit_hydrogens, 4 - retained);
        // Removal renumbers atoms that followed a removed hydrogen.
        let c = rewrite.edit_map.atom(c).unwrap();
        let p = Perception::perceive(&molecule).unwrap();
        assert_eq!(p.total_hydrogens(c), Some(4));
        assert_eq!(molecular_formula(&molecule, &p).unwrap(), formula);
    }
}

#[test]
fn fixed_counts_materialize_without_perception_but_unresolved_counts_fail() {
    let fixed = parse("[CH4]");
    let unperceived = Perception::empty(&fixed);
    let rewrite = kekule_chem::hydrogens::add_hydrogens(&fixed, &unperceived).unwrap();
    assert_eq!(rewrite.report.added.len(), 4);
    let inferred = parse("C");
    let unperceived = Perception::empty(&inferred);
    assert_eq!(
        kekule_chem::hydrogens::add_hydrogens(&inferred, &unperceived)
            .map(|rewrite| rewrite.report)
            .map_err(|error| (error.kind().clone(), error.to_string())),
        Err(missing_valence())
    );
}

#[test]
fn stereo_and_smiles_round_trips_use_complete_implicit_counts() {
    for source in ["[C]", "[CH3]", "[NH4+]", "c1cc[nH]c1", "F[C@H](Cl)Br"] {
        let mut molecule = parse(source);
        let mut p = Perception::perceive(&molecule).unwrap();
        let formula = molecular_formula(&molecule, &p).unwrap();
        let cip = kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut p)
            .unwrap()
            .assigned
            .to_vec();
        molecule = kekule_chem::hydrogens::add_hydrogens(&molecule, &p)
            .unwrap()
            .topology;
        let p = Perception::perceive(&molecule).unwrap();
        molecule = kekule_chem::hydrogens::remove_hydrogens(&molecule, &p)
            .unwrap()
            .topology;
        let mut p = Perception::perceive(&molecule).unwrap();
        assert_eq!(
            kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut p)
                .unwrap()
                .assigned,
            cip
        );
        for options in [
            smiles::SmilesWriteOptions::isomeric(),
            smiles::SmilesWriteOptions::canonical(),
        ] {
            let text = smiles::write_with((&molecule, &p), &options).unwrap();
            let restored = parse(&text);
            let restored_perception = Perception::perceive(&restored).unwrap();
            assert_eq!(
                molecular_formula(&restored, &restored_perception).unwrap(),
                formula,
                "{source} -> {text}"
            );
        }
    }
}

#[test]
fn hydrogens_on_zero_order_and_dative_bonds_are_not_counted() {
    // Valence counts neither bond, so neither do the hydrogen counts.
    for order in [BondOrder::Zero, BondOrder::Dative, BondOrder::Single] {
        let mut editor = kekule_core::topology::TopologyEditor::new();
        let iron = editor
            .add_atom(kekule_core::molecule::Atom::new(
                kekule_core::molecule::Element::from_symbol("Fe").unwrap(),
            ))
            .unwrap();
        let hydrogen = editor
            .add_atom(kekule_core::molecule::Atom::new(
                kekule_core::molecule::Element::from_symbol("H").unwrap(),
            ))
            .unwrap();
        editor.add_bond(iron, hydrogen, order).unwrap();
        let expected = usize::from(order == BondOrder::Single);
        assert_eq!(editor.explicit_hydrogens(iron), Some(expected), "{order:?}");
        let (molecule, _) = editor.finish().unwrap();
        let p = Perception::perceive(&molecule).unwrap();
        assert_eq!(
            molecule.explicit_hydrogens(iron),
            Some(expected),
            "{order:?}"
        );
        assert_eq!(p.total_hydrogens(iron), Some(expected), "{order:?}");
        // The hydride takes no hydrogen of its own either way.
        assert_eq!(p.total_hydrogens(hydrogen), Some(0), "{order:?}");
        assert_eq!(
            molecular_formula(&molecule, &p).unwrap().to_string(),
            "FeH",
            "{order:?}"
        );
    }
}

#[test]
fn valence_infers_no_hydrides_on_main_group_metals() {
    // RDKit gives a lone neutral Na one hydrogen and Mg two; a missing
    // charge is far likelier than a hydride, so none is inferred.
    for (symbol, expected_inferred_hydrogens) in [
        ("Li", 0),
        ("Be", 0),
        ("Na", 0),
        ("Mg", 0),
        ("K", 0),
        ("Ca", 0),
        ("Rb", 0),
        ("Sr", 0),
        ("Cs", 0),
        ("Ba", 0),
        ("Fr", 0),
        ("Ra", 0),
        ("Al", 0),
        ("Ga", 0),
        ("In", 0),
        ("Sn", 0),
        ("Pb", 0),
        ("Bi", 0),
        ("Po", 0),
        ("Te", 2),
        ("B", 3),
        ("Si", 4),
    ] {
        let mut editor = kekule_core::topology::TopologyEditor::new();
        let atom = editor
            .add_atom(kekule_core::molecule::Atom::new(
                kekule_core::molecule::Element::from_symbol(symbol).unwrap(),
            ))
            .unwrap();
        let (molecule, _) = editor.finish().unwrap();
        let p = Perception::perceive(&molecule)
            .unwrap_or_else(|error| panic!("neutral {symbol} perceives: {error}"));
        assert_eq!(
            p.total_hydrogens(atom),
            Some(expected_inferred_hydrogens),
            "neutral {symbol} implicit hydrogens"
        );
    }
}

/// Reads `input` without perceiving it.
fn unperceived(input: &str) -> Topology {
    smiles::read(input).unwrap()
}

#[test]
fn remove_and_add_hydrogens_round_trip_graph_methane() {
    let mut molecule = unperceived("[H]C([H])([H])[H]");
    let p = Perception::perceive(&molecule).unwrap();
    let carbon = carbon(&molecule);

    let rewrite =
        kekule_chem::hydrogens::remove_hydrogens(&molecule, &p).expect("collapse graph methane");
    molecule = rewrite.topology;
    let removed = rewrite.report;
    assert_eq!(removed.removed.len(), 4);
    let carbon = rewrite.edit_map.atom(carbon).expect("carbon survives");
    assert_eq!(carbon, AtomIndex::new(0));
    assert_eq!(
        molecule.atom(carbon).expect("carbon").hydrogens(),
        ImplicitHydrogens::Inferred
    );

    let p = Perception::perceive(&molecule).expect("collapsed methane perceives");
    let rewrite =
        kekule_chem::hydrogens::add_hydrogens(&molecule, &p).expect("methane materializes");
    molecule = rewrite.topology;
    let added = rewrite.report;
    assert_eq!(added.added.len(), 4);
    assert_eq!(added.hydrogens_of(carbon).len(), 4);
    assert_eq!(added.hydrogens_of(AtomIndex::new(1)).len(), 0);
    assert_eq!(molecule.atom_count(), 5);
    assert_eq!(molecule.bond_count(), 4);
    assert_eq!(
        molecule.atom(carbon).expect("carbon").hydrogens(),
        ImplicitHydrogens::Inferred
    );
}

#[test]
fn hydrogen_collapse_requires_only_the_affected_parent_counts() {
    let mut fixed = unperceived("[H][CH2]C");
    let perception = Perception::empty(&fixed);
    let rewrite = kekule_chem::hydrogens::remove_hydrogens(&fixed, &perception).unwrap();
    fixed = rewrite.topology;
    let report = rewrite.report;
    assert_eq!(report.removed.len(), 1);
    let parent = rewrite.edit_map.atom(report.removed[0].parent).unwrap();
    assert_eq!(
        fixed.atom(parent).unwrap().hydrogens(),
        ImplicitHydrogens::Fixed(3)
    );
    let unknown = unperceived("[H]C");
    let perception = Perception::empty(&unknown);
    assert_eq!(
        kekule_chem::hydrogens::remove_hydrogens(&unknown, &perception)
            .map(|rewrite| rewrite.report)
            .map_err(|error| (error.kind().clone(), error.to_string())),
        Err(missing_valence())
    );
    let input = unperceived("[H][H]");
    let perception = Perception::empty(&input);
    let rewrite = kekule_chem::hydrogens::remove_hydrogens(&input, &perception).unwrap();
    assert!(rewrite.report.removed.is_empty());
    assert_eq!(rewrite.topology, input);
    assert!(rewrite.topology.shares_layout(&input));
}
