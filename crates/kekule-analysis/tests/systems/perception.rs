use kekule_chem::diagnostics::{ChemistryError, ChemistryErrorKind};
use kekule_core::diagnostics::{EditErrorKind, TopologyMismatch};

use std::sync::Arc;

use kekule_chem::perception::{Perception, PerceptionOptions};
use kekule_chem::{perception, smiles};
use kekule_core::molecule::{Atom, BondOrder, Element, ImplicitHydrogens};
use kekule_core::properties::{PropertyColumn, PropertyKey, PropertyValue};
use kekule_core::structure::Structure;
use kekule_core::topology::{AtomIndex, AtomSelection, BondIndex, Topology, TopologyEditor};

/// The molecule a perception failure names, as its message writes it.
fn failed_molecule(error: &ChemistryError) -> Option<usize> {
    let message = error.to_string();
    let (_, rest) = message.split_once(" in molecule ")?;
    let digits = rest
        .chars()
        .take_while(char::is_ascii_digit)
        .collect::<String>();
    digits.parse().ok()
}

fn key() -> PropertyKey {
    PropertyKey::new("perception_regression").unwrap()
}

fn assert_default_perception(topology: &Topology, perception: &Perception) {
    let expected = Perception::of(topology).unwrap();
    assert_eq!(perception, &expected);
    assert!(perception.valence().is_some());
    assert!(perception.rings().is_some());
    assert!(perception.aromaticity().is_some());
    assert!(perception.conjugation().is_some());
    assert!(perception.resonance().is_some());
    assert!(perception.cip().is_none());
}

/// A perceivable stereo molecule beside a carbon with five fixed hydrogens,
/// which publication permits but the default valence model rejects.
fn failing_topology() -> Arc<Topology> {
    let good = smiles::read("c1ccccc1[C@H](F)Cl", &Default::default())
        .unwrap()
        .topology;
    let mut good_perception = Perception::of(&good).unwrap();
    kekule_chem::stereo::cip::assign_cip_descriptors(
        &good,
        &mut good_perception,
        Default::default(),
    )
    .unwrap();
    assert!(good_perception
        .cip()
        .is_some_and(|cip| cip.cip_descriptors().len() != 0));
    assert!(good_perception.resonance().is_some());

    let mut editor = TopologyEditor::new();
    editor.append(&good).unwrap();
    let carbon =
        Atom::new(Element::from_symbol("C").unwrap()).with_hydrogens(ImplicitHydrogens::Fixed(5));
    editor.add_atom(carbon).unwrap();
    let (topology, _) = editor.finish().unwrap();
    Arc::new(topology)
}

#[test]
fn perception_of_appended_copies_follows_their_edited_indices() {
    let mut editor = TopologyEditor::new();
    let carbon = editor
        .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
        .unwrap();
    let deleted = editor
        .add_atom(Atom::new(Element::from_symbol("H").unwrap()))
        .unwrap();
    let oxygen = editor
        .add_atom(Atom::new(Element::from_symbol("O").unwrap()))
        .unwrap();
    editor.delete_atom(deleted).unwrap();
    let deleted_bond = editor.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
    editor.delete_bond(deleted_bond).unwrap();
    let bond = editor.add_bond(carbon, oxygen, BondOrder::Double).unwrap();
    let (mut molecule, ids) = editor.finish().unwrap();
    // Publication renumbers the surviving atoms and bond densely.
    let (carbon, oxygen, bond) = (
        ids.atom(carbon).unwrap(),
        ids.atom(oxygen).unwrap(),
        ids.bond(bond).unwrap(),
    );
    assert_eq!((carbon, oxygen), (AtomIndex::new(0), AtomIndex::new(1)));
    assert_eq!(bond, BondIndex::new(0));
    molecule
        .properties_mut()
        .atoms_mut()
        .set_value(key(), carbon, Some(PropertyValue::Int(2)))
        .unwrap();
    molecule
        .properties_mut()
        .bonds_mut()
        .set_value(key(), bond, Some(PropertyValue::Int(3)))
        .unwrap();

    // Two copies of the molecule in one residue.
    let mut editor = TopologyEditor::new();
    let copies = [
        editor.append(&molecule).unwrap(),
        editor.append(&molecule).unwrap(),
    ];
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor
        .add_residue(chain, "LIG", Some(1), None, None)
        .unwrap();
    for copy in &copies {
        for atom in [carbon, oxygen] {
            editor
                .set_atom_residue(copy.atom(atom).unwrap(), Some(residue))
                .unwrap();
        }
    }
    editor
        .properties_mut()
        .owner_mut()
        .insert(key(), PropertyValue::Int(4))
        .unwrap();
    editor
        .properties_mut()
        .atoms_mut()
        .insert(key(), PropertyColumn::Int(vec![Some(5); 4]))
        .unwrap();
    let source = editor.finish().unwrap().0;
    let perception = Perception::of(&source).unwrap();

    assert_eq!(
        source.properties().bonds().get(&key()),
        Some(&PropertyColumn::Int(vec![Some(3); 2]))
    );
    assert_eq!(source.unique_molecules().len(), 1);
    assert_eq!(source.molecule_count(), 2);
    for copy in source.molecules() {
        let (copied, _) = copy.to_topology();
        assert_eq!(
            copied
                .atoms()
                .map(|(_, atom)| atom.clone())
                .collect::<Vec<_>>(),
            molecule
                .atoms()
                .map(|(_, atom)| atom.clone())
                .collect::<Vec<_>>()
        );
        assert_eq!(
            copied
                .bonds()
                .map(|(_, bond)| bond.clone())
                .collect::<Vec<_>>(),
            molecule
                .bonds()
                .map(|(_, bond)| bond.clone())
                .collect::<Vec<_>>()
        );
        let carbon = copy.atoms()[carbon.index()];
        assert_eq!(
            perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(carbon)),
            Some(2)
        );
    }
    assert_default_perception(&source, &perception);
}

#[test]
fn failure_names_the_failing_molecule_step_and_violations() {
    let topology = failing_topology();
    let error = Perception::of(&topology).unwrap_err();
    assert_eq!(failed_molecule(&error), Some(1));
    assert!(
        error.to_string().starts_with("Cannot perceive valence"),
        "{error}"
    );
    let ChemistryErrorKind::InvalidValence(violations) = error.kind() else {
        panic!("{error:?}");
    };
    assert!(error.to_string().contains("molecule 1"), "{error}");
    assert!(!violations.is_empty());
}

#[test]
fn publications_create_new_layouts_and_selections_bind_to_one() {
    use kekule_chem::substructure::{PreparedTopologyTarget, SubstructureMatchOptions};

    let source = Arc::new(
        smiles::read("c1ccccc1.[Na+]", &Default::default())
            .unwrap()
            .topology,
    );
    let perception = Perception::of(&source).unwrap();

    // Publication always creates a new layout, even with equal contents.
    let rebuilt = Arc::new(
        smiles::read("c1ccccc1.[Na+]", &Default::default())
            .unwrap()
            .topology,
    );
    assert!(*rebuilt == *source && !rebuilt.shares_layout(&source));
    let mut editor = TopologyEditor::new();
    editor.append(&source).unwrap();
    let (republished, _) = editor.finish().unwrap();
    assert_eq!(republished, *source);
    assert!(!republished.shares_layout(&source));
    let (unchanged, _) = source.edit().finish().unwrap();
    assert!(unchanged.shares_layout(&source));
    let mut editor = source.edit();
    let sodium = AtomIndex::new(6);
    editor.delete_atom(sodium).unwrap();
    assert!(!editor.finish().unwrap().0.shares_layout(&source));

    // Selections of one layout combine and subset it.
    let ring = AtomSelection::from_atoms(Arc::clone(&source), source.atom_ids().take(6)).unwrap();
    let ion = AtomSelection::from_atoms(Arc::clone(&source), [sodium]).unwrap();
    assert_eq!(
        ring.union(&ion).unwrap(),
        AtomSelection::all(Arc::clone(&source))
    );
    let (subset, _) = source.subset(&ring).unwrap();
    assert_eq!(subset.atom_count(), 6);
    assert_eq!(
        ring.union(&AtomSelection::all(Arc::clone(&rebuilt)))
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::TopologyMismatch(TopologyMismatch::Selection))
    );

    // Perception-dependent matches keep their exact topology and select atoms
    // by layout.
    let query = kekule_chem::smarts::parse_str("c", Default::default()).unwrap();
    let matches = PreparedTopologyTarget::new(&source, &perception)
        .unwrap()
        .all(&query, SubstructureMatchOptions::default())
        .unwrap();
    assert_eq!(matches.len(), 6);
    assert!(matches
        .iter()
        .all(|m| Arc::ptr_eq(&m.shared_topology(), &source)));
    assert_eq!(
        kekule_chem::substructure::selection_of_topology_matches(Arc::clone(&source), &matches)
            .unwrap(),
        ring
    );
    assert_eq!(
        kekule_chem::substructure::selection_of_topology_matches(Arc::clone(&rebuilt), &matches)
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::TopologyMismatch(TopologyMismatch::Selection))
    );
}

/// Adenylate kinase without its glycines: its chains cut into fragments,
/// each a unique molecule to perceive, beside the shared unique molecules of
/// its waters and ligands.
fn glycine_free_adenylate_kinase() -> Structure {
    let structure = kekule_io::mmcif::parse_str(
        include_str!("../../../kekule/tests/fixtures/mmcif/1AKE.cif"),
        Default::default(),
    )
    .unwrap()
    .interpret(Default::default())
    .unwrap()
    .into_structure();
    let topology = structure.topology();
    let glycines = topology
        .atom_ids()
        .filter(|&atom| {
            topology
                .residue_of(atom)
                .is_some_and(|residue| residue.name() == "GLY")
        })
        .collect::<Vec<_>>();
    let mut editor = topology.edit();
    editor.delete_atoms(glycines).unwrap();
    let (edited, map) = editor.finish().unwrap();
    structure.edited(edited, &map, &[]).unwrap()
}

/// Twelve distinct one-atom molecules. The 6th and the 10th fail valence
/// perception.
fn twelve_ions_two_failing() -> Topology {
    let overfull = |symbol: &str, hydrogens: u8| {
        Atom::new(Element::from_symbol(symbol).unwrap())
            .with_hydrogens(ImplicitHydrogens::Fixed(hydrogens))
    };
    let ions = smiles::read(
        "C.N.O.S.[Na+].[K+].[Cl-].[Br-].[Li+].[F-]",
        &Default::default(),
    )
    .unwrap()
    .topology;
    let mut atoms = ions
        .atoms()
        .map(|(_, atom)| atom.clone())
        .collect::<Vec<_>>();
    atoms.insert(5, overfull("C", 5));
    atoms.insert(9, overfull("N", 4));
    let mut editor = TopologyEditor::new();
    for atom in atoms {
        editor.add_atom(atom).unwrap();
    }
    let (topology, _) = editor.finish().unwrap();
    assert_eq!(topology.molecule_count(), 12);
    assert_eq!(topology.unique_molecules().len(), 12);
    topology
}

/// `work` on a rayon pool of `threads` threads.
fn on_threads<R: Send>(threads: usize, work: impl FnOnce() -> R + Send) -> R {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap()
        .install(work)
}

/// Perception on several threads gives what one thread gives: the same
/// chemistry, perception and properties, and the first failing molecule.
#[test]
fn perception_on_several_threads_equals_one_thread() {
    let topology = glycine_free_adenylate_kinase().shared_topology();
    let unique = topology.unique_molecules().len();
    assert!(unique > 20, "{unique} unique molecules to perceive");
    assert!(unique < topology.molecule_count());
    let options = PerceptionOptions::default();
    let serial = on_threads(1, || Perception::new(&topology, &options).unwrap());
    let parallel = on_threads(4, || Perception::new(&topology, &options).unwrap());
    assert_eq!(parallel, serial);
    assert_default_perception(&topology, &parallel);

    let topology = twelve_ions_two_failing();
    let serial = on_threads(1, || Perception::of(&topology).unwrap_err());
    assert_eq!(failed_molecule(&serial), Some(5));
    for threads in 2..=6 {
        let error = on_threads(threads, || Perception::of(&topology).unwrap_err());
        assert_eq!(error, serial, "{threads} threads");
    }
}

#[test]
fn a_perception_rejects_a_same_size_topology_of_another_layout() {
    use kekule_chem::perception::Perceived;
    use kekule_chem::substructure::PreparedTopologyTarget;

    let smiles = "C[C@H](N)C(=O)O";
    let topology = smiles::read(smiles, &Default::default()).unwrap().topology;
    let perception = Perception::of(&topology).unwrap();
    // A clone keeps the layout, so the perception still fits it.
    let clone = topology.clone();
    assert!(perception.fits(&clone));
    assert!(Perceived::new(&clone, &perception).is_ok());

    // The same SMILES read again has the same atoms, bonds and content, but
    // another layout.
    let foreign = smiles::read(smiles, &Default::default()).unwrap().topology;
    assert_eq!(foreign, topology);
    assert_eq!(foreign.atom_count(), topology.atom_count());
    assert_eq!(foreign.bond_count(), topology.bond_count());
    assert!(!perception.fits(&foreign));
    assert_eq!(
        Perceived::new(&foreign, &perception).unwrap_err(),
        TopologyMismatch::Perception
    );

    let mut stale = perception.clone();
    let error = perception::conjugation::perceive_conjugation(&foreign, &mut stale).unwrap_err();
    assert!(
        error.to_string().starts_with("Cannot perceive conjugation"),
        "{error}"
    );
    assert_eq!(
        error.kind(),
        &ChemistryErrorKind::TopologyMismatch(TopologyMismatch::Perception)
    );
    assert_eq!(
        error.to_string(),
        "Cannot perceive conjugation. The perception describes a different topology."
    );
    assert_eq!(stale, perception);

    let mut edited = foreign.clone();
    assert!(matches!(
        kekule_chem::hydrogens::add_hydrogens(&mut edited, &perception, Default::default())
            .map_err(|error| error.kind().clone()),
        Err(ChemistryErrorKind::TopologyMismatch(
            TopologyMismatch::Perception
        ))
    ));
    assert!(matches!(
        kekule_chem::hydrogens::remove_hydrogens(&mut edited, &perception)
            .map_err(|error| error.kind().clone()),
        Err(ChemistryErrorKind::TopologyMismatch(
            TopologyMismatch::Perception
        ))
    ));
    assert_eq!(edited, foreign);

    assert!(matches!(
        kekule_chem::stereo::cip::assign_cip_descriptors(&foreign, &mut stale, Default::default())
            .map_err(|error| error.kind().clone()),
        Err(ChemistryErrorKind::TopologyMismatch(
            TopologyMismatch::Perception
        ))
    ));

    assert!(matches!(
        kekule_chem::stereo::cleanup::detect_stereo_candidates(
            &foreign,
            kekule_chem::stereo::cleanup::StereoDetectionOptions {
                perception: Some(&perception),
                ..Default::default()
            }
        )
        .map_err(|error| error.kind().clone()),
        Err(ChemistryErrorKind::TopologyMismatch(
            TopologyMismatch::Perception
        ))
    ));
    let rotatable = kekule_chem::descriptors::RotatableBondOptions {
        perception: Some(&perception),
        ..Default::default()
    };
    assert_eq!(
        kekule_chem::descriptors::rotatable_bonds(&foreign, rotatable)
            .unwrap_err()
            .kind(),
        &ChemistryErrorKind::TopologyMismatch(TopologyMismatch::Perception)
    );

    let foreign = Arc::new(foreign);
    assert_eq!(
        PreparedTopologyTarget::new(&foreign, &perception).unwrap_err(),
        TopologyMismatch::Perception
    );
    assert_eq!(
        kekule_analysis::interactions::InteractionFeatures::new(foreign, Some(&perception))
            .unwrap_err(),
        TopologyMismatch::Perception
    );
}

#[test]
fn analyses_given_a_perception_equal_those_that_perceive_their_own() {
    use kekule_analysis::interactions::InteractionFeatures;
    use kekule_chem::descriptors::{rotatable_bonds, RotatableBondOptions};
    use kekule_chem::stereo::cleanup::{detect_stereo_candidates, StereoDetectionOptions};

    // Stereocenters, a stereogenic double bond, an amide, an ester, aromatic
    // rings, a charged group and a halogen.
    for smiles in [
        "C[C@H](N)C(=O)O",
        "CC(=O)Nc1ccc(O)cc1",
        "C/C=C/C(=O)OC[C@@H](Cl)c1ccncc1",
        "OC(=O)[C@@H]1CCCN1C(=O)c1ccc(Br)cc1.[Na+]",
    ] {
        let topology = Arc::new(smiles::read(smiles, &Default::default()).unwrap().topology);
        let perception = Perception::of(&topology).unwrap();

        let given = StereoDetectionOptions {
            perception: Some(&perception),
            ..StereoDetectionOptions::default()
        };
        assert_eq!(
            detect_stereo_candidates(&topology, given).unwrap(),
            detect_stereo_candidates(&topology, Default::default()).unwrap(),
            "{smiles}"
        );

        for options in [RotatableBondOptions::STRICT, RotatableBondOptions::GENERAL] {
            assert_eq!(
                rotatable_bonds(
                    &topology,
                    RotatableBondOptions {
                        perception: Some(&perception),
                        ..options
                    }
                )
                .unwrap(),
                rotatable_bonds(&topology, options).unwrap(),
                "{smiles}"
            );
        }

        let given = InteractionFeatures::new(Arc::clone(&topology), Some(&perception)).unwrap();
        let own = InteractionFeatures::new(Arc::clone(&topology), None).unwrap();
        let all = |features: &InteractionFeatures| {
            format!(
                "{:?} {:?} {:?} {:?} {:?} {:?} {:?}",
                features.donors().collect::<Vec<_>>(),
                features.acceptors(),
                features.charged_groups().collect::<Vec<_>>(),
                features.aromatic_rings().collect::<Vec<_>>(),
                features.halogen_donors().collect::<Vec<_>>(),
                features.hydrophobic_atoms(),
                features.unperceived_molecules(),
            )
        };
        assert_eq!(all(&given), all(&own), "{smiles}");
    }
}
