use kekule::diagnostics::TopologyMismatch;

use crate::support::hierarchy_record;
use std::sync::{Arc, Weak};

use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::parallel::Run;
use kekule::properties::{PropertyColumn, PropertyKey, PropertyValue};
use kekule::structure::{Geometry, Positions, Structure, StructureSet};
use kekule::topology::{
    AtomIndex, AtomSelection, BondIndex, SelectionError, Topology, TopologyEditor,
};
use kekule::{
    molecule::{Atom, BondOrder, Element, ImplicitHydrogens},
    perception::Perception,
};
use kekule::{perception, smiles, stereo};

fn key() -> PropertyKey {
    PropertyKey::new("perception_regression").unwrap()
}

fn assert_default_perception(topology: &Topology) {
    let mut expected = topology.clone();
    expected.clear_perception();
    expected.perceive().unwrap();
    let perception = topology.perception();
    assert_eq!(perception, expected.perception());
    assert!(perception.valence().is_some());
    assert!(perception.rings().is_some());
    assert!(perception.aromaticity().is_some());
    assert!(perception.conjugation().is_some());
    assert!(perception.resonance().is_some());
    assert!(perception.cip().is_none());
}

/// A perceivable stereo molecule beside a carbon with five fixed hydrogens,
/// which publication permits but the default valence model rejects. The
/// topology has ring membership installed.
fn failing_topology() -> Arc<Topology> {
    let mut good = smiles::to_topology("c1ccccc1[C@H](F)Cl").unwrap();
    good.perceive().unwrap();
    stereo::cip::assign_cip_descriptors(&mut good, Default::default()).unwrap();
    assert!(good
        .perception()
        .cip()
        .is_some_and(|cip| cip.cip_descriptors().len() != 0));
    assert!(good.perception().resonance().is_some());

    let mut editor = TopologyEditor::new();
    editor.append(&good).unwrap();
    let carbon =
        Atom::new(Element::from_symbol("C").unwrap()).with_hydrogens(ImplicitHydrogens::Fixed(5));
    editor.add_atom(carbon).unwrap();
    let (mut topology, _) = editor.finish().unwrap();
    perception::rings::perceive_rings(
        &mut topology,
        perception::rings::RingPerceptionOptions::membership_only(),
    )
    .expect("membership perception cannot fail");
    assert!(topology.perception().rings().is_some());
    Arc::new(topology)
}

fn installed(topology: &Topology) -> Perception {
    topology.perception().clone()
}

#[test]
fn perceived_topology_preserves_edited_indices_hierarchy_and_annotations() {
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
    let source = Arc::new(editor.finish().unwrap().0);
    let target = Arc::new(source.perceived().unwrap());

    assert!(source.shares_layout(&target));
    assert!(target.shares_layout(&source));
    assert!(!Arc::ptr_eq(&source, &target));
    assert_eq!(*target, *source);
    assert_eq!(
        target.atom_ids().collect::<Vec<_>>(),
        source.atom_ids().collect::<Vec<_>>()
    );
    assert_eq!(
        target.bond_ids().collect::<Vec<_>>(),
        source.bond_ids().collect::<Vec<_>>()
    );
    assert_eq!(hierarchy_record(&target), hierarchy_record(&source));
    assert_eq!(target.properties(), source.properties());
    assert_eq!(
        target.properties().bonds().get(&key()),
        Some(&PropertyColumn::Int(vec![Some(3); 2]))
    );
    assert_eq!(target.unique_molecules().len(), 1);
    assert_eq!(target.molecule_count(), 2);
    for copy in target.molecules() {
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
            target
                .perception()
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(carbon)),
            Some(2)
        );
    }
    assert_eq!(source.perception(), &Perception::default());
    assert_default_perception(&target);
}

#[test]
fn structure_perception_changes_snapshot_preserving_geometry_and_existing_bindings() {
    let topology = Arc::new(smiles::to_topology("c1ccccc1").unwrap());
    let selection = AtomSelection::from_atoms(Arc::clone(&topology), [AtomIndex::new(0)]).unwrap();
    let positions = Positions::from_nm(
        (0..6)
            .map(|i| Point3::new(f64::from(i), 1.0, 2.0))
            .collect::<Vec<_>>(),
    )
    .unwrap();
    let mut structure = Structure::new(Arc::clone(&topology), positions).unwrap();
    let mut geometry = structure.geometry_mut();
    let mut properties = geometry.properties_mut();
    properties
        .owner_mut()
        .insert(key(), PropertyValue::Int(7))
        .unwrap();
    properties
        .atoms_mut()
        .set_value(key(), AtomIndex::new(0), Some(PropertyValue::Int(8)))
        .unwrap();
    properties
        .bonds_mut()
        .set_value(key(), BondIndex::new(0), Some(PropertyValue::Int(9)))
        .unwrap();
    structure.geometry_mut().set_cell(Some(
        PeriodicCell::orthorhombic(Vector3::new(10.0, 10.0, 10.0), [true; 3]).unwrap(),
    ));
    let original = structure.clone();
    let positions_ptr = structure.positions().values().as_ptr();
    structure.perceive().unwrap();

    assert_default_perception(structure.topology());
    assert!(topology.shares_layout(structure.topology()));
    assert!(!Arc::ptr_eq(&topology, &structure.shared_topology()));
    assert!(Arc::ptr_eq(&topology, &original.shared_topology()));
    assert_eq!(structure.positions(), original.positions());
    assert_eq!(positions_ptr, structure.positions().values().as_ptr());
    assert_eq!(structure.cell(), original.cell());
    assert_eq!(structure.properties(), original.properties());
    // The new snapshot keeps the layout, so bindings made before perception
    // remain usable with the perceived structure.
    assert!(structure.topology().shares_layout(&topology));
    selection
        .ensure_compatible(&structure.shared_topology())
        .unwrap();
    selection
        .ensure_compatible(&original.shared_topology())
        .unwrap();
    let sliced = structure.subset(&selection).unwrap();
    assert_eq!(sliced.atom_count(), 1);
    let independent = smiles::to_topology("c1ccccc1").unwrap();
    assert_eq!(
        selection.ensure_compatible(&independent),
        Err(SelectionError::TopologyMismatch(
            TopologyMismatch::Selection
        ))
    );
    assert_eq!(installed(&topology), Perception::default());
}

#[test]
fn reperception_replaces_even_a_uniquely_owned_snapshot_and_clears_cip() {
    let mut molecule = smiles::to_topology("c1ccccc1[C@H](F)Cl").unwrap();
    molecule.perceive().unwrap();
    stereo::cip::assign_cip_descriptors(&mut molecule, Default::default()).unwrap();
    assert!(molecule.perception().cip().is_some());
    let mut structure =
        Structure::new(molecule.clone(), Positions::zeros(molecule.atom_count())).unwrap();
    let old = Arc::downgrade(&structure.shared_topology());
    assert_eq!(old.strong_count(), 1);
    structure.perceive().unwrap();
    assert!(!Weak::ptr_eq(
        &old,
        &Arc::downgrade(&structure.shared_topology())
    ));
    assert_default_perception(structure.topology());
    assert_eq!(structure.topology(), &molecule);
}

#[test]
fn structure_set_perception_preserves_geometries_and_set_properties() {
    let topology = Arc::new(smiles::to_topology("c1ccccc1").unwrap());
    let mut member = Geometry::new(Positions::zeros(6));
    member.set_cell(Some(
        PeriodicCell::orthorhombic(Vector3::new(10.0, 10.0, 10.0), [true; 3]).unwrap(),
    ));
    let mut properties = member.properties_mut();
    properties
        .owner_mut()
        .insert(key(), PropertyValue::Int(10))
        .unwrap();
    properties
        .atoms_mut()
        .set_value(key(), AtomIndex::new(0), Some(PropertyValue::Int(11)))
        .unwrap();
    let second = Geometry::new(Positions::zeros(6));
    let mut set = StructureSet::from_geometries(Arc::clone(&topology), [member, second]).unwrap();
    // Bond rows exist once the member is bound to the set's topology.
    set.get_mut(0)
        .unwrap()
        .properties_mut()
        .bonds_mut()
        .insert(key(), PropertyColumn::Int(vec![Some(12); 6]))
        .unwrap();
    set.properties_mut()
        .insert(key(), PropertyValue::Int(13))
        .unwrap();
    let before = set.clone();
    let pointers = set
        .iter()
        .map(|m| m.positions().values().as_ptr())
        .collect::<Vec<_>>();
    set.perceive().unwrap();

    assert_default_perception(set.topology());
    assert!(topology.shares_layout(set.topology()));
    assert!(!Arc::ptr_eq(&topology, &set.shared_topology()));
    assert!(Arc::ptr_eq(&topology, &before.shared_topology()));
    assert_eq!(set.properties(), before.properties());
    for ((member, original), pointer) in set.iter().zip(before.iter()).zip(pointers) {
        assert!(Arc::ptr_eq(
            &member.shared_topology(),
            &set.shared_topology()
        ));
        assert_eq!(member.positions(), original.positions());
        assert_eq!(member.positions().values().as_ptr(), pointer);
        assert_eq!(member.cell(), original.cell());
        assert_eq!(member.properties(), original.properties());
    }
    let mut empty = StructureSet::new(topology);
    empty.perceive().unwrap();
    assert_default_perception(empty.topology());
    assert_eq!(empty.iter().len(), 0);
}

#[test]
fn topology_structure_and_structure_set_failure_preserve_complete_previous_state() {
    let topology = failing_topology();
    let previous = installed(&topology);
    let error = topology.perceived().unwrap_err();
    assert_eq!(error.molecule(), Some(1));
    assert_eq!(error.step(), perception::PerceptionStep::Valence);
    assert_eq!(
        error.kind(),
        perception::PerceptionErrorKind::InvalidValence
    );
    assert!(error.to_string().contains("molecule 1"), "{error}");
    assert!(!error.violations().is_empty());
    assert_eq!(installed(&topology), previous);

    let mut structure = Structure::new(
        Arc::clone(&topology),
        Positions::zeros(topology.atom_count()),
    )
    .unwrap();
    structure
        .geometry_mut()
        .properties_mut()
        .owner_mut()
        .insert(key(), PropertyValue::Int(14))
        .unwrap();
    let before = structure.clone();
    assert_eq!(structure.perceive(), Err(error.clone()));
    assert_eq!(structure, before);
    assert_eq!(installed(structure.topology()), previous);

    let mut set = StructureSet::from_geometries(
        Arc::clone(&topology),
        [Geometry::new(Positions::zeros(topology.atom_count()))],
    )
    .unwrap();
    set.properties_mut()
        .insert(key(), PropertyValue::Int(15))
        .unwrap();
    let before = set.clone();
    assert_eq!(set.perceive(), Err(error));
    assert!(Arc::ptr_eq(&topology, &set.shared_topology()));
    assert_eq!(set.properties(), before.properties());
    assert_eq!(
        set.get(0).unwrap().to_structure(),
        before.get(0).unwrap().to_structure()
    );
    assert_eq!(installed(set.topology()), previous);
}

#[test]
fn perceived_snapshots_share_one_layout_and_publications_create_new_ones() {
    use kekule::substructure::{PreparedTopologyTarget, SubstructureMatchOptions};

    let source = Arc::new(smiles::to_topology("c1ccccc1.[Na+]").unwrap());
    let perceived = Arc::new(source.perceived().unwrap());
    let again = Arc::new(perceived.perceived().unwrap());
    assert!(perceived.shares_layout(&source) && again.shares_layout(&source));
    assert_eq!(perceived.properties(), source.properties());

    // Publication always creates a new layout, even with equal contents.
    let rebuilt = Arc::new(smiles::to_topology("c1ccccc1.[Na+]").unwrap());
    assert!(*rebuilt == *source && !rebuilt.shares_layout(&source));
    let mut editor = TopologyEditor::new();
    editor.append(&source).unwrap();
    let (republished, _) = editor.finish().unwrap();
    assert_eq!(republished, *source);
    assert!(!republished.shares_layout(&source));
    let (unchanged, _) = perceived.edit().finish().unwrap();
    assert!(unchanged.shares_layout(&perceived));
    let mut editor = perceived.edit();
    let sodium = AtomIndex::new(6);
    editor.delete_atom(sodium).unwrap();
    assert!(!editor.finish().unwrap().0.shares_layout(&source));

    // Selections from either snapshot combine, compare equal, and subset both.
    let ring = AtomSelection::from_atoms(Arc::clone(&source), source.atom_ids().take(6)).unwrap();
    let ion = AtomSelection::from_atoms(Arc::clone(&perceived), [sodium]).unwrap();
    assert_eq!(
        ring.union(&ion).unwrap(),
        AtomSelection::all(Arc::clone(&perceived))
    );
    assert_eq!(
        AtomSelection::all(Arc::clone(&source)),
        AtomSelection::all(Arc::clone(&perceived))
    );
    let (subset, _) = perceived.subset(&ring).unwrap();
    assert_eq!(subset.atom_count(), 6);
    assert_eq!(
        ring.union(&AtomSelection::all(Arc::clone(&rebuilt))),
        Err(SelectionError::TopologyMismatch(
            TopologyMismatch::Selection
        ))
    );

    // Perception-dependent matches keep their exact snapshot but select atoms
    // by layout.
    let query = kekule::smarts::parse_str("c", Default::default()).unwrap();
    let matches = PreparedTopologyTarget::new(&perceived)
        .all(&query, SubstructureMatchOptions::default())
        .unwrap();
    assert_eq!(matches.len(), 6);
    assert!(matches
        .iter()
        .all(|m| Arc::ptr_eq(&m.shared_topology(), &perceived)));
    assert_eq!(
        AtomSelection::from_topology_query_matches(Arc::clone(&source), &matches).unwrap(),
        ring
    );
    assert_eq!(
        AtomSelection::from_topology_query_matches(Arc::clone(&rebuilt), &matches),
        Err(SelectionError::TopologyMismatch(
            TopologyMismatch::Selection
        ))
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

fn assert_unperceived(topology: &Topology) {
    assert!(topology.perception().rings().is_none());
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
    assert_unperceived(structure.topology());
    let mut expected = structure.clone();
    expected.perceive().unwrap();

    // A check that never turns true changes nothing.
    let (never, polls) = requested_after(usize::MAX);
    let mut perceived = structure.clone();
    perceived
        .perceive_with(Run::new().with_cancellation(&never))
        .unwrap();
    assert!(perceived.topology().shares_layout(structure.topology()));
    assert_eq!(
        perceived.topology().perception(),
        expected.topology().perception()
    );
    let polls = polls.load(Ordering::Relaxed);
    assert!(
        polls > structure.topology().unique_molecules().len(),
        "perception polled only {polls} times"
    );

    // A check that turns true partway stops perception and keeps the owner.
    for after in [1, polls / 2, polls] {
        let (cancellation, _) = requested_after(after);
        let mut cancelled = structure.clone();
        let error = cancelled
            .perceive_with(Run::new().with_cancellation(&cancellation))
            .unwrap_err();
        assert!(error.is_cancelled(), "poll {after}: {error}");
        assert!(Arc::ptr_eq(
            &cancelled.shared_topology(),
            &structure.shared_topology()
        ));
        assert_unperceived(cancelled.topology());

        let (cancellation, _) = requested_after(after);
        let mut cancelled = ensemble.clone();
        let error = cancelled
            .perceive_with(Run::new().with_cancellation(&cancellation))
            .unwrap_err();
        assert!(error.is_cancelled());
        assert_unperceived(cancelled.topology());
    }
    let (never, _) = requested_after(usize::MAX);
    let mut perceived = ensemble.clone();
    perceived
        .perceive_with(Run::new().with_cancellation(&never))
        .unwrap();
    assert_default_perception(perceived.topology());
}

/// Adenylate kinase without its glycines: its chains cut into fragments,
/// each a unique molecule to perceive, beside the shared unique molecules of
/// its waters and ligands. The edit drops the perception.
fn glycine_free_adenylate_kinase() -> Structure {
    let mut structure = kekule::mmcif::parse_str(
        include_str!("../fixtures/mmcif/1AKE.cif"),
        Default::default(),
    )
    .unwrap()
    .interpret(Default::default())
    .unwrap()
    .into_structure();
    structure.perceive().unwrap();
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
    let ions = smiles::to_topology("C.N.O.S.[Na+].[K+].[Cl-].[Br-].[Li+].[F-]").unwrap();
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
    assert_unperceived(&topology);
    let unique = topology.unique_molecules().len();
    assert!(unique > 20, "{unique} unique molecules to perceive");
    assert!(unique < topology.molecule_count());
    let serial = topology.perceived().unwrap();
    for threads in [2, 3, 8] {
        let executor = ScopedThreads::new(NonZeroUsize::new(threads).unwrap());
        let counts = Counts::default();
        let record = counts.recorder();
        let parallel = topology
            .perceived_with(Run::new().with_executor(&executor).with_progress(&record))
            .unwrap();
        assert!(parallel.shares_layout(&topology));
        assert_eq!(parallel, serial);
        assert_eq!(parallel.perception(), serial.perception());
        assert_eq!(parallel.properties(), serial.properties());
        assert_default_perception(&parallel);
        let counts = counts.checked();
        assert_eq!(counts.first(), Some(&0));
        assert_eq!(counts.last(), Some(&(unique as u64)));
    }

    let topology = twelve_ions_two_failing();
    let serial = topology.perceived().unwrap_err();
    assert_eq!(serial.molecule(), Some(5));
    for threads in 1..=6 {
        let executor = ScopedThreads::new(NonZeroUsize::new(threads).unwrap());
        let error = topology
            .perceived_with(Run::new().with_executor(&executor))
            .unwrap_err();
        assert_eq!(error, serial, "{threads} threads");
    }
}

/// The error is the first failing molecule, whichever failure comes first.
/// In order, no molecule after it finishes; in reverse, every other one does.
#[test]
fn perception_fails_with_the_first_failing_molecule_in_any_order() {
    let topology = twelve_ions_two_failing();
    let serial = topology.perceived().unwrap_err();
    assert_eq!(serial.molecule(), Some(5));
    for (reverse, finished) in [(false, 5), (true, 10)] {
        let counts = Counts::default();
        let record = counts.recorder();
        let executor = OneAtATime { reverse };
        let error = topology
            .perceived_with(Run::new().with_executor(&executor).with_progress(&record))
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
    let serial = topology.perceived().unwrap_err();

    // In reverse, the last molecule panics before the 6th fails.
    let check = panics_once();
    let executor = OneAtATime { reverse: true };
    let error = topology
        .perceived_with(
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
        topology.perceived_with(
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

/// Cancelled partway on four threads, perception fails as cancelled, leaves
/// the structure as it was, and counts progress that never falls.
#[test]
fn perception_on_several_threads_stops_once_cancellation_is_requested() {
    use kekule::parallel::ScopedThreads;
    use std::num::NonZeroUsize;
    use std::sync::atomic::Ordering;

    let structure = glycine_free_adenylate_kinase();
    let threads = ScopedThreads::new(NonZeroUsize::new(4).unwrap());
    let (never, polls) = requested_after(usize::MAX);
    let mut perceived = structure.clone();
    perceived
        .perceive_with(Run::new().with_executor(&threads).with_cancellation(&never))
        .unwrap();
    assert_default_perception(perceived.topology());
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
        let mut cancelled = structure.clone();
        let error = cancelled
            .perceive_with(
                Run::new()
                    .with_executor(&threads)
                    .with_cancellation(&cancellation)
                    .with_progress(&record),
            )
            .unwrap_err();
        assert!(error.is_cancelled(), "poll {after}: {error}");
        assert!(Arc::ptr_eq(
            &cancelled.shared_topology(),
            &structure.shared_topology()
        ));
        let counts = counts.checked();
        assert!(counts.last() < Some(&unique), "poll {after}: {counts:?}");
    }
}
