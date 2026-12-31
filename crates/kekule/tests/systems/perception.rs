use kekule::diagnostics::{ChemistryError, ChemistryErrorKind, EditErrorKind, TopologyMismatch};

use std::sync::Arc;

use kekule::parallel::Run;
use kekule::properties::{PropertyColumn, PropertyKey, PropertyValue};
use kekule::structure::Structure;
use kekule::topology::{AtomIndex, AtomSelection, BondIndex, Topology, TopologyEditor};
use kekule::{
    molecule::{Atom, BondOrder, Element, ImplicitHydrogens},
    perception::{Perception, PerceptionOptions},
};
use kekule::{perception, smiles, stereo};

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

/// Whether the run's cancellation stopped the perception.
fn is_cancelled(error: &ChemistryError) -> bool {
    matches!(error.kind(), ChemistryErrorKind::Cancelled)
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
    stereo::cip::assign_cip_descriptors(&good, &mut good_perception, Default::default()).unwrap();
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
    use kekule::substructure::{PreparedTopologyTarget, SubstructureMatchOptions};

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
    let query = kekule::smarts::parse_str("c", Default::default()).unwrap();
    let matches = PreparedTopologyTarget::new(&source, &perception)
        .unwrap()
        .all(&query, SubstructureMatchOptions::default())
        .unwrap();
    assert_eq!(matches.len(), 6);
    assert!(matches
        .iter()
        .all(|m| Arc::ptr_eq(&m.shared_topology(), &source)));
    assert_eq!(
        AtomSelection::from_topology_query_matches(Arc::clone(&source), &matches).unwrap(),
        ring
    );
    assert_eq!(
        AtomSelection::from_topology_query_matches(Arc::clone(&rebuilt), &matches)
            .map_err(|error| error.kind().clone()),
        Err(EditErrorKind::TopologyMismatch(TopologyMismatch::Selection))
    );
}

/// A cancellation requested from the `after`th poll on, counting every poll.
fn requested_after(
    after: usize,
) -> (
    kekule::diagnostics::Cancellation,
    Arc<std::sync::atomic::AtomicUsize>,
) {
    use std::sync::atomic::{AtomicUsize, Ordering};
    let polls = Arc::new(AtomicUsize::new(0));
    let counter = Arc::clone(&polls);
    let cancellation = kekule::diagnostics::Cancellation::new(move || {
        counter.fetch_add(1, Ordering::Relaxed) + 1 >= after
    });
    (cancellation, polls)
}

#[test]
fn cancellable_perception_stops_once_cancellation_is_requested() {
    use std::sync::atomic::Ordering;

    let document = kekule::mmcif::parse_str(
        include_str!("../fixtures/mmcif/1AKE.cif"),
        Default::default(),
    )
    .unwrap();
    let structure = document
        .interpret(Default::default())
        .unwrap()
        .into_structure();
    let ensemble = document
        .interpret_structure_set(Default::default())
        .unwrap()
        .into_structure_set();
    let expected = Perception::of(structure.topology()).unwrap();

    // A check that never turns true changes nothing.
    let (never, polls) = requested_after(usize::MAX);
    let perceived = Perception::of_with(
        structure.topology(),
        &PerceptionOptions::default(),
        Run::new().with_cancellation(&never),
    )
    .unwrap();
    assert_eq!(perceived, expected);
    let polls = polls.load(Ordering::Relaxed);
    assert!(
        polls > structure.topology().unique_molecules().len(),
        "perception polled only {polls} times"
    );

    // A check that turns true partway stops perception.
    for after in [1, polls / 2, polls] {
        let (cancellation, _) = requested_after(after);
        let error = Perception::of_with(
            structure.topology(),
            &PerceptionOptions::default(),
            Run::new().with_cancellation(&cancellation),
        )
        .unwrap_err();
        assert!(is_cancelled(&error), "poll {after}: {error}");

        let (cancellation, _) = requested_after(after);
        let error = Perception::of_with(
            ensemble.topology(),
            &PerceptionOptions::default(),
            Run::new().with_cancellation(&cancellation),
        )
        .unwrap_err();
        assert!(is_cancelled(&error));
    }
    let (never, _) = requested_after(usize::MAX);
    let perceived = Perception::of_with(
        ensemble.topology(),
        &PerceptionOptions::default(),
        Run::new().with_cancellation(&never),
    )
    .unwrap();
    assert_default_perception(ensemble.topology(), &perceived);
}

/// Adenylate kinase without its glycines: its chains cut into fragments,
/// each a unique molecule to perceive, beside the shared unique molecules of
/// its waters and ligands.
fn glycine_free_adenylate_kinase() -> Structure {
    let structure = kekule::mmcif::parse_str(
        include_str!("../fixtures/mmcif/1AKE.cif"),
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

/// Runs work items one at a time on the calling thread, all in order or all
/// in reverse, so which failure comes first never depends on timing.
struct OneAtATime {
    reverse: bool,
}

impl kekule::parallel::Executor for OneAtATime {
    fn parallelism(&self) -> std::num::NonZeroUsize {
        std::num::NonZeroUsize::new(16).unwrap()
    }

    fn run(&self, count: usize, body: &(dyn Fn(usize) + Sync)) {
        if self.reverse {
            (0..count).rev().for_each(body);
        } else {
            (0..count).for_each(body);
        }
    }
}

/// Progress counts recorded one call at a time.
#[derive(Default)]
struct Counts(std::sync::Mutex<Vec<u64>>);

impl Counts {
    /// A progress callback that records the counts.
    fn recorder(&self) -> impl Fn(kekule::parallel::Progress) + Sync + '_ {
        move |progress| self.0.lock().unwrap().push(progress.completed())
    }

    /// The counts, after checking that they never fall.
    fn checked(&self) -> Vec<u64> {
        let counts = self.0.lock().unwrap().clone();
        assert!(
            counts.windows(2).all(|pair| pair[0] <= pair[1]),
            "{counts:?}"
        );
        counts
    }
}

/// Perception on several threads gives what one thread gives: the same
/// chemistry, perception and properties, progress counts that never fall,
/// and the first failing molecule.
#[test]
fn perception_on_several_threads_equals_one_thread() {
    use kekule::parallel::ScopedThreads;
    use std::num::NonZeroUsize;

    let topology = glycine_free_adenylate_kinase().shared_topology();
    let unique = topology.unique_molecules().len();
    assert!(unique > 20, "{unique} unique molecules to perceive");
    assert!(unique < topology.molecule_count());
    let serial = Perception::of(&topology).unwrap();
    for threads in [2, 3, 8] {
        let executor = ScopedThreads::new(NonZeroUsize::new(threads).unwrap());
        let counts = Counts::default();
        let record = counts.recorder();
        let parallel = Perception::of_with(
            &topology,
            &PerceptionOptions::default(),
            Run::new().with_executor(&executor).with_progress(&record),
        )
        .unwrap();
        assert_eq!(parallel, serial);
        assert_default_perception(&topology, &parallel);
        let counts = counts.checked();
        assert_eq!(counts.first(), Some(&0));
        assert_eq!(counts.last(), Some(&(unique as u64)));
    }

    let topology = twelve_ions_two_failing();
    let serial = Perception::of(&topology).unwrap_err();
    assert_eq!(failed_molecule(&serial), Some(5));
    for threads in 1..=6 {
        let executor = ScopedThreads::new(NonZeroUsize::new(threads).unwrap());
        let error = Perception::of_with(
            &topology,
            &PerceptionOptions::default(),
            Run::new().with_executor(&executor),
        )
        .unwrap_err();
        assert_eq!(error, serial, "{threads} threads");
    }
}

/// The error is the first failing molecule, whichever failure comes first.
/// In order, no molecule after it finishes; in reverse, every other one does.
#[test]
fn perception_fails_with_the_first_failing_molecule_in_any_order() {
    let topology = twelve_ions_two_failing();
    let serial = Perception::of(&topology).unwrap_err();
    assert_eq!(failed_molecule(&serial), Some(5));
    for (reverse, finished) in [(false, 5), (true, 10)] {
        let counts = Counts::default();
        let record = counts.recorder();
        let executor = OneAtATime { reverse };
        let error = Perception::of_with(
            &topology,
            &PerceptionOptions::default(),
            Run::new().with_executor(&executor).with_progress(&record),
        )
        .unwrap_err();
        assert_eq!(error, serial, "reverse {reverse}");
        assert_eq!(
            counts.checked().last(),
            Some(&finished),
            "reverse {reverse}"
        );
    }
}

/// A panic while perceiving a molecule is the outcome only when no earlier
/// molecule fails, as on one thread.
#[test]
fn a_panic_after_the_first_failing_molecule_is_not_the_outcome() {
    use std::panic::{catch_unwind, AssertUnwindSafe};
    use std::sync::atomic::{AtomicBool, Ordering};

    // A check that panics the first time it runs, in the first molecule
    // perceived.
    let panics_once = || {
        let first = AtomicBool::new(true);
        kekule::diagnostics::Cancellation::new(move || {
            assert!(!first.swap(false, Ordering::Relaxed), "the check panicked");
            false
        })
    };
    let topology = twelve_ions_two_failing();
    let serial = Perception::of(&topology).unwrap_err();

    // In reverse, the last molecule panics before the 6th fails.
    let check = panics_once();
    let executor = OneAtATime { reverse: true };
    let error = Perception::of_with(
        &topology,
        &PerceptionOptions::default(),
        Run::new()
            .with_executor(&executor)
            .with_cancellation(&check),
    )
    .unwrap_err();
    assert_eq!(error, serial);

    // In order, the first molecule panics, and so does perception.
    let check = panics_once();
    let executor = OneAtATime { reverse: false };
    let panic = catch_unwind(AssertUnwindSafe(|| {
        Perception::of_with(
            &topology,
            &PerceptionOptions::default(),
            Run::new()
                .with_executor(&executor)
                .with_cancellation(&check),
        )
    }))
    .unwrap_err();
    let message = panic
        .downcast_ref::<&str>()
        .map(|message| message.to_string())
        .or_else(|| panic.downcast_ref::<String>().cloned());
    assert_eq!(message.as_deref(), Some("the check panicked"));
}

/// Cancelled partway on four threads, perception fails as cancelled and
/// counts progress that never falls.
#[test]
fn perception_on_several_threads_stops_once_cancellation_is_requested() {
    use kekule::parallel::ScopedThreads;
    use std::num::NonZeroUsize;
    use std::sync::atomic::Ordering;

    let structure = glycine_free_adenylate_kinase();
    let threads = ScopedThreads::new(NonZeroUsize::new(4).unwrap());
    let (never, polls) = requested_after(usize::MAX);
    let perceived = Perception::of_with(
        structure.topology(),
        &PerceptionOptions::default(),
        Run::new().with_executor(&threads).with_cancellation(&never),
    )
    .unwrap();
    assert_default_perception(structure.topology(), &perceived);
    let polls = polls.load(Ordering::Relaxed);
    let unique = structure.topology().unique_molecules().len() as u64;
    assert!(
        polls as u64 > unique,
        "perception polled only {polls} times"
    );
    for after in [1, polls / 2, polls] {
        let (cancellation, _) = requested_after(after);
        let counts = Counts::default();
        let record = counts.recorder();
        let error = Perception::of_with(
            structure.topology(),
            &PerceptionOptions::default(),
            Run::new()
                .with_executor(&threads)
                .with_cancellation(&cancellation)
                .with_progress(&record),
        )
        .unwrap_err();
        assert!(is_cancelled(&error), "poll {after}: {error}");
        let counts = counts.checked();
        assert!(counts.last() < Some(&unique), "poll {after}: {counts:?}");
    }
}

#[test]
fn a_perception_rejects_a_same_size_topology_of_another_layout() {
    use kekule::perception::Perceived;
    use kekule::substructure::PreparedTopologyTarget;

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
        edited
            .add_hydrogens(&perception, Default::default())
            .map_err(|error| error.kind().clone()),
        Err(ChemistryErrorKind::TopologyMismatch(
            TopologyMismatch::Perception
        ))
    ));
    assert!(matches!(
        edited
            .remove_hydrogens(&perception)
            .map_err(|error| error.kind().clone()),
        Err(ChemistryErrorKind::TopologyMismatch(
            TopologyMismatch::Perception
        ))
    ));
    assert_eq!(edited, foreign);

    assert!(matches!(
        stereo::cip::assign_cip_descriptors(&foreign, &mut stale, Default::default())
            .map_err(|error| error.kind().clone()),
        Err(ChemistryErrorKind::TopologyMismatch(
            TopologyMismatch::Perception
        ))
    ));

    assert!(matches!(
        stereo::cleanup::detect_stereo_candidates(
            &foreign,
            stereo::cleanup::StereoDetectionOptions {
                perception: Some(&perception),
                ..Default::default()
            }
        )
        .map_err(|error| error.kind().clone()),
        Err(ChemistryErrorKind::TopologyMismatch(
            TopologyMismatch::Perception
        ))
    ));
    let rotatable = kekule::descriptors::RotatableBondOptions {
        perception: Some(&perception),
        ..Default::default()
    };
    assert_eq!(
        kekule::descriptors::rotatable_bonds(&foreign, rotatable)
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
        kekule::interactions::InteractionFeatures::new(foreign, Some(&perception)).unwrap_err(),
        TopologyMismatch::Perception
    );
}

#[test]
fn analyses_given_a_perception_equal_those_that_perceive_their_own() {
    use kekule::descriptors::{rotatable_bonds, RotatableBondOptions};
    use kekule::interactions::InteractionFeatures;
    use kekule::stereo::cleanup::{detect_stereo_candidates, StereoDetectionOptions};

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
