//! Edits of large systems copy only what they change, and report edit maps
//! from the source's atoms, bonds, residues, and chains to the published
//! ones.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use kekule_analysis::build::placement::{self, AttachmentSite, Placement};
use kekule_chem::perception::Perception;
use kekule_core::math::{Point3, Vector3};
use kekule_core::molecule::{Atom, Bond, BondOrder, Element};
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::{
    AtomIndex, BondIndex, ChainIndex, EditMap, ResidueIndex, Topology, TopologyEditor,
};
use kekule_core::units::{Area, Length};

/// Ethanol, benzene, two waters and a sodium ion, each a residue; the first
/// three in chain A, the rest in chain B. Atoms are named `X` and their
/// index in their molecule.
fn system() -> Arc<Topology> {
    let names = ["EOH", "BNZ", "HOH", "HOH", "NA"];
    let molecules = kekule_chem::smiles::read("CCO.c1ccccc1.O.O.[Na+]", &Default::default())
        .unwrap()
        .topology;
    let mut editor = TopologyEditor::new();
    let map = editor.append(&molecules).unwrap();
    let chains = [
        editor.add_chain("A", None).unwrap(),
        editor.add_chain("B", None).unwrap(),
    ];
    for (index, (molecule, name)) in molecules.molecules().zip(names).enumerate() {
        let chain = chains[usize::from(index >= 3)];
        let residue = editor
            .add_residue(chain, name, Some(index as i32 + 1), None, None)
            .unwrap();
        for (local, &atom) in molecule.atoms().iter().enumerate() {
            let atom = map.atom(atom).unwrap();
            editor.set_atom_residue(atom, Some(residue)).unwrap();
            editor
                .set_label_atom_name(atom, Some(&format!("X{local}")))
                .unwrap();
        }
    }
    Arc::new(editor.finish().unwrap().0)
}

/// Checks the edit map of `source` to `published`: surviving source atoms
/// keep their order and come first, each the same atom with the same name
/// and residue; the map and its inverse agree; every published bond is the
/// image of one draft bond, and surviving source bonds join the images of
/// their atoms; surviving residues and chains keep their labels.
fn assert_maps_agree(source: &Topology, published: &Topology, map: &EditMap) {
    assert_eq!(map.source_atom_count(), source.atom_count());
    assert!(map.atoms().len() >= source.atom_count());
    assert_eq!(map.atom_count(), published.atom_count());
    let survivors = source
        .atom_ids()
        .filter_map(|atom| map.atom(atom))
        .collect::<Vec<_>>();
    let dense = (0..survivors.len() as u32)
        .map(AtomIndex::new)
        .collect::<Vec<_>>();
    assert_eq!(survivors, dense, "surviving source atoms keep their order");
    for atom in source.atom_ids() {
        let Some(target) = map.atom(atom) else {
            continue;
        };
        assert_eq!(published.atom(target), source.atom(atom));
        assert_eq!(
            published.label_atom_name(target),
            source.label_atom_name(atom)
        );
        assert_eq!(
            published.residue_of(target).map(|residue| residue.name()),
            source.residue_of(atom).map(|residue| residue.name())
        );
    }
    let inverse = map
        .inverse_atoms()
        .into_iter()
        .map(Option::unwrap)
        .collect::<Vec<_>>();
    assert_eq!(inverse.len(), published.atom_count());
    for (new, &old) in inverse.iter().enumerate() {
        assert_eq!(map.atom(old), Some(AtomIndex::new(new as u32)));
    }
    let added = map.atoms()[map.source_atom_count()..]
        .iter()
        .flatten()
        .count();
    assert_eq!(map.added_atom_count(), added);
    assert_eq!(survivors.len() + added, published.atom_count());

    assert!(map.bonds().len() >= source.bond_count());
    let mut images = map.bonds().iter().flatten().copied().collect::<Vec<_>>();
    images.sort_unstable();
    let all = (0..published.bond_count() as u32)
        .map(BondIndex::new)
        .collect::<Vec<_>>();
    assert_eq!(images, all, "every published bond has one draft bond");
    for (id, bond) in source.bonds() {
        let Some(target) = map.bond(id) else {
            continue;
        };
        let after = published.bond(target).unwrap();
        assert_eq!(after.order(), bond.order());
        let mut ends = [after.a(), after.b()];
        let mut mapped = [map.atom(bond.a()).unwrap(), map.atom(bond.b()).unwrap()];
        ends.sort_unstable();
        mapped.sort_unstable();
        assert_eq!(ends, mapped);
    }

    assert!(map.residues().len() >= source.residue_count());
    for residue in source.residues() {
        if let Some(target) = map.residue(residue.index()) {
            let after = published.residue(target).unwrap();
            assert_eq!(after.name(), residue.name());
            assert_eq!(after.label_seq_id(), residue.label_seq_id());
        }
    }
    let residues = map.residues().iter().flatten().count();
    assert_eq!(residues, published.residue_count());
    assert!(map.chains().len() >= source.chain_count());
    for chain in source.chains() {
        if let Some(target) = map.chain(chain.index()) {
            assert_eq!(
                published.chain(target).unwrap().label_id(),
                chain.label_id()
            );
        }
    }
    let chains = map.chains().iter().flatten().count();
    assert_eq!(chains, published.chain_count());
}

fn carbon() -> Atom {
    Atom::new(Element::from_symbol("C").unwrap())
}

#[test]
fn edit_maps_agree_with_the_published_topology_through_structural_edits() {
    let source = system();
    let atom = |index: u32| AtomIndex::new(index);
    type Edit = fn(&mut TopologyEditor, &dyn Fn(u32) -> AtomIndex);
    let edits: [(&str, Edit); 6] = [
        ("delete a terminal atom", |editor, atom| {
            editor.delete_atom(atom(2)).unwrap();
        }),
        (
            "delete a bridging atom, splitting ethanol",
            |editor, atom| {
                editor.delete_atom(atom(1)).unwrap();
            },
        ),
        ("add an atom bonded to benzene", |editor, atom| {
            let added = editor.add_atom(carbon()).unwrap();
            editor.add_bond(atom(3), added, BondOrder::Single).unwrap();
        }),
        ("merge two waters and add a molecule", |editor, atom| {
            editor
                .add_bond(atom(9), atom(10), BondOrder::Single)
                .unwrap();
            editor
                .append(
                    &kekule_chem::smiles::read("CC", &Default::default())
                        .unwrap()
                        .topology,
                )
                .unwrap();
        }),
        ("delete the ion, emptying its residue", |editor, atom| {
            editor.delete_atom(atom(11)).unwrap();
        }),
        ("delete a whole chain's molecules", |editor, atom| {
            for index in 9..12 {
                editor.delete_atom(atom(index)).unwrap();
            }
        }),
    ];
    for (name, edit) in edits {
        let mut editor = source.edit();
        edit(&mut editor, &atom);
        let (published, map) = editor.finish().unwrap();
        assert!(!published.shares_layout(&source), "{name}");
        assert_maps_agree(&source, &published, &map);
    }
}

#[test]
fn edit_maps_name_deleted_residues_and_chains() {
    let source = system();
    let mut editor = source.edit();
    for index in 10..12 {
        editor.delete_atom(AtomIndex::new(index)).unwrap();
    }
    let (published, map) = editor.finish().unwrap();
    assert_maps_agree(&source, &published, &map);
    // Chain B held only the second water and the ion.
    assert_eq!(
        map.residues(),
        [
            Some(ResidueIndex::new(0)),
            Some(ResidueIndex::new(1)),
            Some(ResidueIndex::new(2)),
            None,
            None
        ]
    );
    assert_eq!(published.residue_count(), 3);
    assert_eq!(map.chains(), [Some(ChainIndex::new(0)), None]);
}

#[test]
fn unedited_and_sourceless_drafts_report_identity_and_added_maps() {
    let source = system();
    let (published, map) = source.edit().finish().unwrap();
    assert!(published.shares_layout(&source));
    assert_maps_agree(&source, &published, &map);
    assert!(map.is_identity());
    let identity = (0..source.atom_count() as u32)
        .map(|index| Some(AtomIndex::new(index)))
        .collect::<Vec<_>>();
    assert_eq!(map.atoms(), identity);
    assert_eq!(
        map.inverse_atoms(),
        identity
            .iter()
            .flatten()
            .copied()
            .map(Some)
            .collect::<Vec<_>>()
    );

    // A draft without a source maps only the atoms it added.
    let mut editor = TopologyEditor::new();
    editor
        .append(
            &kekule_chem::smiles::read("CO", &Default::default())
                .unwrap()
                .topology,
        )
        .unwrap();
    let (published, map) = editor.finish().unwrap();
    assert_eq!(map.source_atom_count(), 0);
    assert_eq!(map.added_atom_count(), 2);
    assert_eq!(
        map.atoms(),
        [Some(AtomIndex::new(0)), Some(AtomIndex::new(1))]
    );
    assert_eq!(map.bonds().len(), published.bond_count());

    // A cleared draft keeps its source but none of its entities.
    let mut editor = source.edit();
    editor.clear();
    let added = editor.add_atom(carbon()).unwrap();
    let (published, map) = editor.finish().unwrap();
    assert_eq!(published.atom_count(), 1);
    assert_eq!(map.source_atom_count(), source.atom_count());
    assert_eq!(
        &map.atoms()[..source.atom_count()],
        vec![None; source.atom_count()]
    );
    assert_eq!(map.atom(added), Some(AtomIndex::new(0)));
    assert_eq!(map.inverse_atoms(), [Some(added)]);
}

#[test]
fn structure_edits_remap_columns_through_the_edit_map() {
    let source = system();
    let positions = Positions::from_angstrom(
        (0..source.atom_count())
            .map(|index| Point3::new(index as f64, 0.0, 0.0))
            .collect::<Vec<_>>(),
    )
    .unwrap();
    let structure = Structure::new(Arc::clone(&source), positions).unwrap();
    let mut editor = source.edit();
    editor.delete_atom(AtomIndex::new(3)).unwrap();
    let nitrogen = editor
        .add_atom(Atom::new(Element::from_symbol("N").unwrap()))
        .unwrap();
    editor
        .add_bond(AtomIndex::new(0), nitrogen, BondOrder::Single)
        .unwrap();
    let (topology, map) = editor.finish().unwrap();
    let placed = Point3::new(-1.0, 0.0, 0.0).scaled(Length::from_angstrom(1.0).as_nm());
    let published = structure.edited(topology, &map, &[placed]).unwrap();
    // Each published atom's position is its source atom's, read by index.
    for (index, source_index) in map
        .inverse_atoms()
        .into_iter()
        .map(Option::unwrap)
        .enumerate()
    {
        let position = published.position(AtomIndex::new(index as u32)).unwrap();
        let expected = if source_index.index() < map.source_atom_count() {
            structure.position(source_index).unwrap()
        } else {
            placed
        };
        let (got, want) = (
            position.scaled(Length::from_nm(1.0).as_angstrom()),
            expected.scaled(Length::from_nm(1.0).as_angstrom()),
        );
        assert!((got - want).norm() < 1e-12);
    }
    assert_eq!(map.atom(AtomIndex::new(3)), None);
}

/// Checks that the perception of `topology` equals perceiving each of its
/// molecules alone: aromaticity, ring membership, and implicit hydrogens of
/// every atom, and aromaticity of every bond.
fn assert_perceived_as_molecules(topology: &Topology, perception: &Perception, context: &str) {
    let rings = perception.rings().unwrap().membership();
    for molecule in topology.molecules() {
        let (alone, map) = molecule.to_topology();
        let alone_perception = Perception::of(&alone).unwrap();
        let alone_rings = alone_perception.rings().unwrap().membership();
        for &atom in molecule.atoms() {
            let local = map.atom(atom).unwrap();
            assert_eq!(
                perception.atom_is_aromatic(atom),
                alone_perception.atom_is_aromatic(local),
                "{context}: aromaticity of {atom}"
            );
            assert_eq!(
                rings.atom_in_ring(atom),
                alone_rings.atom_in_ring(local),
                "{context}: ring membership of {atom}"
            );
            assert_eq!(
                perception.implicit_hydrogens(topology, atom),
                alone_perception.implicit_hydrogens(&alone, local),
                "{context}: hydrogens of {atom}"
            );
        }
        for &bond in molecule.bonds() {
            let local = map.bond(bond).unwrap();
            assert_eq!(
                perception.bond_is_aromatic(bond),
                alone_perception.bond_is_aromatic(local),
                "{context}: aromaticity of {bond}"
            );
        }
    }
}

#[test]
fn perception_after_an_edit_equals_perceiving_each_molecule_alone() {
    let system = Arc::new(system());
    let perception = Perception::of(&system).unwrap();
    assert_perceived_as_molecules(&system, &perception, "the system");

    let mut editor = system.edit();
    let added = editor.add_atom(carbon()).unwrap();
    editor
        .add_bond(AtomIndex::new(3), added, BondOrder::Single)
        .unwrap();
    let (edited, _) = editor.finish().unwrap();
    let reperceived = Perception::of(&edited).unwrap();
    // Toluene among the others, as each perceives alone.
    assert_perceived_as_molecules(&edited, &reperceived, "the edited system");
    let toluene = edited.molecule(1).unwrap();
    assert_eq!(toluene.atom_count(), 7);
    assert!(toluene
        .atoms()
        .iter()
        .take(6)
        .all(|&atom| reperceived.atom_is_aromatic(atom) == Some(true)));
}

#[test]
fn untouched_residues_keep_their_source_atoms_in_a_draft() {
    // Ethanol named C1, C2, O3 in one residue: placement names the next
    // carbon after its source atoms before any edit touches the residue.
    let mut editor = TopologyEditor::new();
    let map = editor
        .append(
            &kekule_chem::smiles::read("CCO", &Default::default())
                .unwrap()
                .topology,
        )
        .unwrap();
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor
        .add_residue(chain, "EOH", Some(1), None, None)
        .unwrap();
    for (atom, name) in map.atoms().iter().flatten().zip(["C1", "C2", "O3"]) {
        editor.set_atom_residue(*atom, Some(residue)).unwrap();
        editor.set_label_atom_name(*atom, Some(name)).unwrap();
    }
    let (topology, _) = editor.finish().unwrap();
    let residue = topology.residues().next().unwrap().index();
    let structure = Structure::new(topology, Positions::zeros(3)).unwrap();
    let (mut editor, mut positions) = placement::start(&structure);
    let placement = Placement::new(&mut editor, &mut positions).unwrap();
    let carbon = Element::from_symbol("C").unwrap();
    assert_eq!(placement.next_atom_name(residue, carbon).unwrap(), "C3");
    let oxygen = Element::from_symbol("O").unwrap();
    assert_eq!(placement.next_atom_name(residue, oxygen).unwrap(), "O4");
}

/// A deep description of a structure read through its public views, so that a
/// change anywhere in its shared state shows.
fn describe(structure: &Structure) -> String {
    use std::fmt::Write;
    let topology = structure.topology();
    let view = structure.as_structure_view();
    let mut text = String::new();
    for (id, atom) in topology.atoms() {
        writeln!(
            text,
            "atom {id} {atom:?} {:?} occupancy {:?} b {:?} names {:?} {:?}",
            structure
                .position(id)
                .map(|p| p.scaled(Length::from_nm(1.0).as_angstrom())),
            view.occupancy(id),
            view.b_factor(id).map(|b| b.as_angstrom2()),
            topology.label_atom_name(id),
            topology.author_atom_name(id),
        )
        .unwrap();
    }
    for (id, bond) in topology.bonds() {
        writeln!(text, "bond {id:?} {bond:?}").unwrap();
    }
    for molecule in topology.molecules() {
        writeln!(text, "molecule {} {:?}", molecule.index(), molecule.class()).unwrap();
    }
    for chain in topology.chains() {
        writeln!(text, "chain {:?} {:?}", chain.label_id(), chain.author_id()).unwrap();
    }
    for residue in topology.residues() {
        writeln!(
            text,
            "residue {} {:?} {:?} {:?} {:?}",
            residue.name(),
            residue.class(),
            residue.label_comp_id(),
            residue.label_seq_id(),
            residue.atoms(),
        )
        .unwrap();
    }
    text
}

#[test]
fn edits_through_shared_state_leave_the_source_structure_unchanged() {
    let source = system();
    let positions = Positions::from_angstrom(
        (0..source.atom_count())
            .map(|index| Point3::new(index as f64, 1.0, 2.0))
            .collect::<Vec<_>>(),
    )
    .unwrap();
    let mut structure = Structure::new(Arc::clone(&source), positions).unwrap();
    for atom in source.atom_ids() {
        structure
            .geometry_mut()
            .set_occupancy(atom, Some(0.5))
            .unwrap();
        structure
            .geometry_mut()
            .set_b_factor(atom, Some(Area::from_angstrom2(20.0)))
            .unwrap();
    }
    let before = describe(&structure);
    let atom = AtomIndex::new;
    // Topology edits, each returning the positions of the atoms it adds.
    type Edit = fn(&mut TopologyEditor) -> Vec<Point3>;
    let edits: [(&str, Edit); 11] = [
        ("delete an atom", |editor| {
            editor.delete_atom(AtomIndex::new(2)).unwrap();
            Vec::new()
        }),
        ("attach an atom", |editor| {
            let added = editor.add_atom(carbon()).unwrap();
            editor
                .add_bond(AtomIndex::new(4), added, BondOrder::Single)
                .unwrap();
            vec![Point3::new(9.0, 9.0, 9.0).scaled(Length::from_angstrom(1.0).as_nm())]
        }),
        ("change an element", |editor| {
            let nitrogen = Element::from_symbol("N").unwrap();
            editor
                .atom_mut(AtomIndex::new(0))
                .unwrap()
                .set_element(nitrogen);
            Vec::new()
        }),
        ("change a charge", |editor| {
            let changed = editor
                .atom(AtomIndex::new(9))
                .unwrap()
                .clone()
                .with_formal_charge(-1);
            editor.replace_atom(AtomIndex::new(9), changed).unwrap();
            Vec::new()
        }),
        ("merge two molecules", |editor| {
            editor
                .add_bond(AtomIndex::new(2), AtomIndex::new(9), BondOrder::Single)
                .unwrap();
            Vec::new()
        }),
        ("split a molecule", |editor| {
            editor.delete_bond(BondIndex::new(0)).unwrap();
            Vec::new()
        }),
        ("rename a residue's component", |editor| {
            editor
                .set_residue_component_ids(ResidueIndex::new(1), Some("TOL".into()), None)
                .unwrap();
            Vec::new()
        }),
        ("rename an atom", |editor| {
            editor
                .set_label_atom_name(AtomIndex::new(1), Some("Q"))
                .unwrap();
            Vec::new()
        }),
        ("delete a residue", |editor| {
            editor.delete_residue(ResidueIndex::new(2)).unwrap();
            Vec::new()
        }),
        ("delete a chain", |editor| {
            editor.delete_chain(ChainIndex::new(1)).unwrap();
            Vec::new()
        }),
        ("add hierarchy", |editor| {
            let chain = editor.add_chain("C", None).unwrap();
            let residue = editor
                .add_residue(chain, "ION", Some(1), None, None)
                .unwrap();
            editor
                .set_atom_residue(AtomIndex::new(11), Some(residue))
                .unwrap();
            Vec::new()
        }),
    ];
    for (name, edit) in edits {
        let mut editor = structure.topology().edit();
        let added = edit(&mut editor);
        assert_eq!(
            describe(&structure),
            before,
            "{name}: the draft changed its source"
        );
        let (topology, map) = editor.finish().unwrap();
        let published = structure.edited(topology, &map, &added).unwrap();
        assert_ne!(
            describe(&published),
            before,
            "{name}: the edit changed nothing"
        );
        assert_eq!(
            describe(&structure),
            before,
            "{name}: publication changed its source"
        );
    }
    // A geometry edit of a copy: move an atom and change its annotations.
    let mut moved = structure.clone();
    let mut geometry = moved.geometry_mut();
    geometry
        .set_position_at(
            atom(5),
            Point3::new(-5.0, 0.0, 0.0).scaled(Length::from_angstrom(1.0).as_nm()),
        )
        .unwrap();
    geometry.set_occupancy(atom(5), None).unwrap();
    geometry
        .set_b_factor(atom(5), Some(Area::from_angstrom2(1.0)))
        .unwrap();
    assert_ne!(describe(&moved), before, "the move changed nothing");
    assert_eq!(describe(&structure), before, "the move changed its source");
}

#[test]
fn chained_edits_keep_every_snapshot_and_their_labels() {
    // Each edit starts from the previous publication, as an undo history
    // does; every snapshot keeps its own atom names and residue labels.
    let atoms = system().atom_count();
    let mut history = vec![Structure::new(system(), Positions::zeros(atoms)).unwrap()];
    for round in 0..40 {
        let last = history.last().unwrap();
        let mut editor = last.topology().edit();
        editor
            .set_label_atom_name(
                AtomIndex::new((round % atoms) as u32),
                Some(&format!("R{round}")),
            )
            .unwrap();
        editor
            .set_residue_component_ids(
                ResidueIndex::new(round as u32 % 5),
                Some(format!("L{round}")),
                None,
            )
            .unwrap();
        let (topology, map) = editor.finish().unwrap();
        let next = last.edited(topology, &map, &[]).unwrap();
        history.push(next);
    }
    let atom_name = |structure: &Structure, atom: usize| {
        structure
            .topology()
            .label_atom_name(AtomIndex::new(atom as u32))
            .map(str::to_owned)
    };
    for round in 0..40 {
        let (before, after) = (&history[round], &history[round + 1]);
        let atom = round % atoms;
        assert_eq!(atom_name(after, atom), Some(format!("R{round}")));
        let earlier = (round >= atoms).then(|| format!("R{}", round - atoms));
        assert_eq!(
            atom_name(before, atom),
            earlier.or_else(|| atom_name(&history[0], atom))
        );
        let residue = after
            .topology()
            .residue(ResidueIndex::new(round as u32 % 5))
            .unwrap();
        assert_eq!(residue.label_comp_id(), Some(format!("L{round}").as_str()));
    }
    assert_eq!(atom_name(&history[0], 0).as_deref(), Some("X0"));
}

/// Deleting every glycine cuts the chains of adenylate kinase into fragments.
/// Each fragment publishes as the molecule the same deletion gives when the
/// rest of its chain goes too, which leaves the chain one molecule.
#[test]
fn split_fragments_equal_the_molecules_they_publish_as_alone() {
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
        .residues()
        .filter(|residue| residue.name() == "GLY")
        .flat_map(|residue| residue.atoms().iter().copied())
        .collect::<BTreeSet<_>>();
    let deleted = |atoms: &BTreeSet<AtomIndex>| {
        let mut editor = topology.edit();
        editor.delete_atoms(atoms.iter().copied()).unwrap();
        let (edited, map) = editor.finish().unwrap();
        // The source atoms of each published molecule.
        let mut sources = BTreeMap::<usize, Vec<AtomIndex>>::new();
        for atom in topology.atom_ids() {
            if let Some(published) = map.atom(atom) {
                let molecule = edited.molecule_of(published).unwrap().index();
                sources.entry(molecule).or_default().push(atom);
            }
        }
        (edited, sources)
    };
    let (split, fragments) = deleted(&glycines);
    let mut compared = BTreeMap::<usize, usize>::new();
    for (&published, atoms) in &fragments {
        let source = topology.molecule_of(atoms[0]).unwrap();
        if !glycines.iter().any(|&atom| source.contains(atom)) {
            continue;
        }
        let rest = source
            .atoms()
            .iter()
            .copied()
            .filter(|atom| !atoms.contains(atom));
        let (alone, molecules) = deleted(&rest.chain(glycines.iter().copied()).collect());
        let (&molecule, _) = molecules
            .iter()
            .find(|(_, sources)| *sources == atoms)
            .expect("the fragment is one molecule alone");
        assert_eq!(
            split.molecule(published).unwrap().to_topology().0,
            alone.molecule(molecule).unwrap().to_topology().0,
        );
        *compared.entry(source.index()).or_default() += 1;
    }
    // Both chains split into many fragments.
    assert_eq!(compared.len(), 2, "{compared:?}");
    assert!(
        compared.values().all(|&fragments| fragments > 10),
        "{compared:?}"
    );
}

/// Deleting a sulfur and a hydrogen cuts a molecule in two. Each fragment
/// equals a molecule built by hand: the atoms with the hydrogens their cut
/// bonds give them, the bonds, both stereocenters, the one whose explicit
/// hydrogen went with that hydrogen as its implicit one, the stereo group
/// split between them, and the atom properties.
#[test]
fn split_fragments_equal_hand_built_molecules() {
    use kekule_core::molecule::ImplicitHydrogens;
    use kekule_core::properties::{PropertyKey, PropertyValue};
    use kekule_core::stereo::{StereoCarrier, StereoElement, StereoElementKind, StereoGroup};
    use kekule_core::stereo::{StereoGroupKind, TetrahedralStereo};
    use std::collections::HashMap;

    // Atoms by SMILES position: H0 C1 F2 Cl3 C4 S5 C6 C7 H8 Br9 O10.
    let parsed =
        kekule_chem::smiles::read("[H][C@](F)(Cl)[CH2]SC[C@@]([H])(Br)O", &Default::default())
            .unwrap()
            .topology;
    let atoms = parsed.atom_ids().collect::<Vec<_>>();
    assert_eq!(atoms.len(), 11);
    let hydrogens = |index: usize| parsed.atom(atoms[index]).unwrap().hydrogens();
    assert_eq!(hydrogens(4), ImplicitHydrogens::Fixed(2));
    assert_eq!(hydrogens(7), ImplicitHydrogens::Fixed(0));
    let tag = PropertyKey::new("tag").unwrap();
    let mut editor = parsed.edit();
    for (index, &atom) in atoms.iter().enumerate() {
        editor
            .properties_mut()
            .atoms_mut()
            .set_value(tag.clone(), atom, Some(PropertyValue::Int(index as i64)))
            .unwrap();
    }
    let centers = editor.stereo_element_ids().collect::<Vec<_>>();
    assert_eq!(centers.len(), 2);
    editor
        .add_stereo_group(StereoGroup::new(StereoGroupKind::Absolute, centers))
        .unwrap();
    let (source, _) = editor.finish().unwrap();
    let index_of = |atom| atoms.iter().position(|&id| id == atom).unwrap();

    // The fragments by hand, atoms in source order.
    let expected = [&[0, 1, 2, 3, 4][..], &[6, 7, 9, 10]].map(|members| {
        let mut editor = TopologyEditor::new();
        let mut local = HashMap::new();
        for &index in members {
            let atom = source.atom(atoms[index]).unwrap().clone();
            // C4 loses its bond to S5 and C7 its bond to H8: each fixed
            // count takes the valence lost.
            let atom = match index {
                4 => atom.with_hydrogens(ImplicitHydrogens::Fixed(3)),
                7 => atom.with_hydrogens(ImplicitHydrogens::Fixed(1)),
                _ => atom,
            };
            let added = editor.add_atom(atom).unwrap();
            editor
                .properties_mut()
                .atoms_mut()
                .set_value(tag.clone(), added, Some(PropertyValue::Int(index as i64)))
                .unwrap();
            local.insert(index, added);
        }
        for (_, bond) in source.bonds() {
            let ends = (
                local.get(&index_of(bond.a())),
                local.get(&index_of(bond.b())),
            );
            if let (Some(&a), Some(&b)) = ends {
                editor.add_bond(a, b, bond.order()).unwrap();
            }
        }
        let mut members = Vec::new();
        for (_, element) in source.stereo_elements() {
            let StereoElementKind::Tetrahedral(stereo) = &element.kind else {
                panic!("only tetrahedral centers");
            };
            let Some(&center) = local.get(&index_of(stereo.center)) else {
                continue;
            };
            let carriers = stereo.carriers.map(|carrier| match carrier {
                StereoCarrier::Atom(atom) if index_of(atom) == 8 => StereoCarrier::ImplicitHydrogen,
                StereoCarrier::Atom(atom) => StereoCarrier::Atom(local[&index_of(atom)]),
                other => other,
            });
            let kind = StereoElementKind::Tetrahedral(TetrahedralStereo::new(
                center,
                carriers,
                stereo.orientation,
            ));
            members.push(editor.add_stereo_element(StereoElement::new(kind)).unwrap());
        }
        assert_eq!(members.len(), 1);
        editor
            .add_stereo_group(StereoGroup::new(StereoGroupKind::Absolute, members))
            .unwrap();
        editor.finish().unwrap().0
    });

    let mut editor = source.edit();
    for (index, symbol) in [(5, "S"), (8, "H")] {
        assert_eq!(
            editor.atom(atoms[index]).unwrap().element().symbol(),
            symbol
        );
    }
    editor.delete_atoms([atoms[5], atoms[8]]).unwrap();
    let (split, _) = editor.finish().unwrap();
    let published = split
        .molecules()
        .map(|molecule| molecule.to_topology().0)
        .collect::<Vec<_>>();
    assert_eq!(published.len(), 2);
    for expected in &expected {
        let molecule = published
            .iter()
            .find(|molecule| molecule.atom_count() == expected.atom_count())
            .unwrap();
        assert_eq!(molecule, expected);
        assert_eq!(molecule.stereo_groups().count(), 1);
        assert_eq!(molecule.properties(), expected.properties());
    }
}

/// KRas G12C with GDP, Mg2+, its inhibitor and waters (PDB 9UOH), which
/// perceives as a host perceives an import.
fn perceived_kras() -> Structure {
    let structure = kekule_io::mmcif::parse_str(
        include_str!("../../../kekule/tests/fixtures/mmcif/9UOH.cif"),
        Default::default(),
    )
    .unwrap()
    .interpret(Default::default())
    .unwrap()
    .into_structure();
    Perception::of(structure.topology()).unwrap();
    structure
}

/// A placement draft of a structure: the topology draft and the position of
/// every draft atom.
struct Draft {
    editor: TopologyEditor,
    positions: Vec<Point3>,
}

impl Draft {
    fn new(structure: &Structure) -> Self {
        let (editor, positions) = placement::start(structure);
        Self { editor, positions }
    }

    fn placement(&mut self) -> Placement<'_> {
        Placement::new(&mut self.editor, &mut self.positions).unwrap()
    }

    /// Adds `atom` at `point`, in nm, without a residue.
    fn add_atom(&mut self, atom: Atom, point: Point3) -> AtomIndex {
        let added = self.editor.add_atom(atom).unwrap();
        assert_eq!(added.index(), self.positions.len());
        self.positions.push(point);
        added
    }
}

/// The publication order of a draft's atoms by the rule the editor
/// documents: the surviving source atoms in order, then the added atoms in
/// the order they were added.
fn documented_order(editor: &TopologyEditor, source_atoms: usize) -> Vec<AtomIndex> {
    let (source, added): (Vec<_>, Vec<_>) = editor
        .atom_ids()
        .partition(|atom| atom.index() < source_atoms);
    source.into_iter().chain(added).collect()
}

/// What a published atom should be, read from the draft: the atom, its
/// position, and its chain, residue and names.
fn drafted_atom(draft: &Draft, atom: AtomIndex) -> String {
    let editor = &draft.editor;
    let residue = editor.atom_residue(atom).map(|residue| {
        let chain = editor.residue_chain(residue).unwrap();
        format!(
            "{} {}",
            editor.chain_label_id(chain).unwrap(),
            editor.residue_name(residue).unwrap(),
        )
    });
    let names = (editor.label_atom_name(atom), editor.author_atom_name(atom));
    let position = draft.positions[atom.index()].scaled(Length::from_nm(1.0).as_angstrom());
    format!(
        "{:?} {position:?} {residue:?} {names:?}",
        editor.atom(atom).unwrap()
    )
}

/// The same description of a published atom.
fn published_atom(structure: &Structure, index: usize) -> String {
    let topology = structure.topology();
    let atom = AtomIndex::new(index as u32);
    let residue = topology
        .residue_of(atom)
        .map(|residue| format!("{} {}", residue.chain().label_id(), residue.name()));
    let names = (
        topology.label_atom_name(atom),
        topology.author_atom_name(atom),
    );
    let position = structure
        .position(atom)
        .unwrap()
        .scaled(Length::from_nm(1.0).as_angstrom());
    format!(
        "{:?} {position:?} {residue:?} {names:?}",
        topology.atom(atom).unwrap()
    )
}

/// Publishes `draft`, a draft of `source`, checking the result against the
/// draft: atoms in the documented order, each with its draft atom, position,
/// residue and names, bonds between the atoms their draft bonds join, an
/// edit map that agrees with the draft, and perception equal to perceiving
/// each molecule alone.
fn publish_checked(source: &Structure, draft: Draft, edit: &str) -> Structure {
    let order = documented_order(&draft.editor, source.atom_count());
    let expected = order
        .iter()
        .map(|&atom| drafted_atom(&draft, atom))
        .collect::<Vec<_>>();
    let bonds = draft
        .editor
        .bonds()
        .map(|(id, bond)| (id, bond.clone()))
        .collect::<Vec<(BondIndex, Bond)>>();
    let live = draft.editor.atom_ids().collect::<BTreeSet<_>>();
    let slots = draft.positions.len();
    let (published, map) = placement::finish(source, draft.editor, &draft.positions).unwrap();
    let published_order = order
        .iter()
        .map(|&atom| map.atom(atom).map(|index| index.index()))
        .collect::<Vec<_>>();
    let dense = (0..order.len()).map(Some).collect::<Vec<_>>();
    assert_eq!(published_order, dense, "{edit}: the publication order");
    for (dense, expected) in expected.iter().enumerate() {
        assert_eq!(
            &published_atom(&published, dense),
            expected,
            "{edit}: atom {dense}"
        );
    }
    let topology = published.topology();
    assert_eq!(topology.bond_count(), bonds.len(), "{edit}: bonds");
    for (id, bond) in bonds {
        let published_bond = map.bond(id).unwrap();
        let view = topology.bond(published_bond).unwrap();
        let mut ends = [view.a().index(), view.b().index()];
        let mut drafted = [
            map.atom(bond.a()).unwrap().index(),
            map.atom(bond.b()).unwrap().index(),
        ];
        ends.sort_unstable();
        drafted.sort_unstable();
        assert_eq!(ends, drafted, "{edit}: bond ends");
        assert_eq!(view.order(), bond.order(), "{edit}: bond order");
    }
    // The map names every draft slot, live ones only, and agrees with its
    // inverse.
    assert_eq!(map.atoms().len(), slots, "{edit}: atom map");
    for (slot, target) in map.atoms().iter().enumerate() {
        let atom = AtomIndex::new(slot as u32);
        assert_eq!(
            target.is_some(),
            live.contains(&atom),
            "{edit}: slot {slot}"
        );
    }
    for (new, old) in map
        .inverse_atoms()
        .into_iter()
        .map(Option::unwrap)
        .enumerate()
    {
        assert_eq!(
            map.atom(old),
            Some(AtomIndex::new(new as u32)),
            "{edit}: atom map back"
        );
    }
    assert_eq!(map.atom_count(), topology.atom_count(), "{edit}: atom maps");
    assert_eq!(
        map.bonds().iter().flatten().count(),
        topology.bond_count(),
        "{edit}: bond map"
    );
    let perception = Perception::of(topology).unwrap();
    assert_perceived_as_molecules(topology, &perception, edit);
    published
}

/// Bonds a carbon to `parent` at its free position nearest a direction, as a
/// drag in a sketch does; the carbon joins the residue of `parent`.
fn attach_carbon(draft: &mut Draft, parent: AtomIndex) -> AtomIndex {
    let direction = AttachmentSite::Toward(Vector3::new(1.0, 0.0, 0.0));
    draft
        .placement()
        .attach_atom(parent, carbon(), BondOrder::Single, direction)
        .unwrap()
        .atom
}

/// Adds a carbon at `x` Å as a molecule and residue of its own.
fn place_carbon(draft: &mut Draft, x: f64) -> AtomIndex {
    let point = (Point3::new(x, 50.0, 50.0)).scaled(Length::from_angstrom(1.0).as_nm());
    draft.placement().place_atom(carbon(), point).unwrap()
}

/// The residue of an atom that has one.
fn residue_of(draft: &Draft, atom: AtomIndex) -> ResidueIndex {
    draft.editor.atom_residue(atom).unwrap()
}

const N_END: usize = 0;
const C_END: usize = 1;
const LIGAND_RING: usize = 2;
const PHE_RING: usize = 3;
const LIGAND_END: usize = 4;
const CYS_SG: usize = 5;
const WATER: usize = 6;
const CA_40: usize = 7;
const C_40: usize = 8;
const O_41: usize = 9;
const CB_41: usize = 10;
const N_END_CA: usize = 11;

/// The atoms the edits below start from, by the indices above: both ends of
/// chain A, ring atoms of the inhibitor and of a phenylalanine, the
/// inhibitor's end, a cysteine's sulfur, a water, atoms inside the chain,
/// and the first residue's alpha carbon.
fn kras_atoms(topology: &Topology) -> [AtomIndex; 12] {
    let perception = Perception::of(topology).unwrap();
    let find =
        |test: &dyn Fn(AtomIndex) -> bool| topology.atom_ids().find(|&atom| test(atom)).unwrap();
    let chain_a = topology
        .residues()
        .filter(|residue| residue.chain().label_id() == "A")
        .filter_map(|residue| residue.label_seq_id())
        .collect::<Vec<_>>();
    let site = |seq: i32, name: &str| {
        find(&|atom| {
            topology.residue_of(atom).is_some_and(|residue| {
                residue.chain().label_id() == "A" && residue.label_seq_id() == Some(seq)
            }) && topology.label_atom_name(atom) == Some(name)
        })
    };
    let named = |residue: &str, name: &str| {
        find(&|atom| {
            topology
                .residue_of(atom)
                .is_some_and(|found| found.name() == residue)
                && topology.label_atom_name(atom) == Some(name)
        })
    };
    let inhibitor = |test: &dyn Fn(AtomIndex) -> bool| {
        find(&|atom| {
            topology
                .residue_of(atom)
                .is_some_and(|residue| residue.name() == "A1L9E")
                && test(atom)
        })
    };
    [
        site(chain_a[0], "N"),
        site(*chain_a.last().unwrap(), "CA"),
        inhibitor(&|atom| {
            perception.atom_is_aromatic(atom) == Some(true)
                && perception.implicit_hydrogens(topology, atom).unwrap_or(0) > 0
        }),
        named("PHE", "CZ"),
        inhibitor(&|atom| topology.neighbors(atom).unwrap().count() == 1),
        named("CYS", "SG"),
        named("HOH", "O"),
        site(40, "CA"),
        site(40, "C"),
        site(41, "O"),
        site(41, "CB"),
        site(chain_a[0], "CA"),
    ]
}

type KrasEdit = fn(&mut Draft, &[AtomIndex; 12]);

/// Edits of every kind: moves, deletions, additions, element and charge
/// changes, bond changes, and attachments at chain ends, on rings and
/// across residues.
const KRAS_EDITS: [(&str, KrasEdit); 17] = [
    ("move an atom", |draft, atoms| {
        let point = (Point3::new(1.0, 2.0, 3.0)).scaled(Length::from_angstrom(1.0).as_nm());
        draft.positions[atoms[PHE_RING].index()] = point;
    }),
    ("delete the inhibitor's end", |draft, atoms| {
        draft.editor.delete_atom(atoms[LIGAND_END]).unwrap();
    }),
    ("delete an atom inside a chain", |draft, atoms| {
        draft.editor.delete_atom(atoms[CA_40]).unwrap();
    }),
    ("add an atom without a residue", |draft, atoms| {
        let point = (Point3::new(9.0, 9.0, 9.0)).scaled(Length::from_angstrom(1.0).as_nm());
        let added = draft.add_atom(carbon(), point);
        draft
            .editor
            .add_bond(atoms[LIGAND_RING], added, BondOrder::Single)
            .unwrap();
    }),
    ("change an element", |draft, atoms| {
        let atom = draft.editor.atom(atoms[PHE_RING]).unwrap().clone();
        let nitrogen = atom.with_element(Element::from_symbol("N").unwrap());
        draft
            .editor
            .replace_atom(atoms[PHE_RING], nitrogen)
            .unwrap();
    }),
    ("change a charge", |draft, atoms| {
        let atom = draft.editor.atom(atoms[WATER]).unwrap().clone();
        draft
            .editor
            .replace_atom(atoms[WATER], atom.with_formal_charge(-1))
            .unwrap();
    }),
    ("bond the inhibitor to a cysteine", |draft, atoms| {
        draft
            .editor
            .add_bond(atoms[LIGAND_END], atoms[CYS_SG], BondOrder::Single)
            .unwrap();
    }),
    ("cut a chain and change a bond order", |draft, atoms| {
        let editor = &mut draft.editor;
        let cut = editor.bond_between(atoms[CA_40], atoms[C_40]).unwrap();
        let carbonyl = editor
            .incident_bonds(atoms[O_41])
            .unwrap()
            .next()
            .unwrap()
            .0;
        editor.delete_bond(cut).unwrap();
        editor.set_bond_order(carbonyl, BondOrder::Single).unwrap();
    }),
    ("attach at both ends of a chain", |draft, atoms| {
        attach_carbon(draft, atoms[N_END]);
        attach_carbon(draft, atoms[C_END]);
    }),
    ("attach to rings", |draft, atoms| {
        attach_carbon(draft, atoms[LIGAND_RING]);
        attach_carbon(draft, atoms[PHE_RING]);
    }),
    ("attach across residues in turn", |draft, atoms| {
        // Residues gain atoms out of creation order, and a new residue's
        // atom anchors the atoms attached to it.
        let added = attach_carbon(draft, atoms[N_END]);
        attach_carbon(draft, atoms[WATER]);
        attach_carbon(draft, added);
        let placed = place_carbon(draft, 30.0);
        attach_carbon(draft, atoms[CB_41]);
        attach_carbon(draft, placed);
        attach_carbon(draft, atoms[N_END]);
        attach_carbon(draft, placed);
    }),
    (
        "attach after moving an atom to an earlier residue",
        |draft, atoms| {
            // The moved atom joins the earlier residue, which loses its own
            // last atom.
            let residue = residue_of(draft, atoms[CA_40]);
            draft
                .editor
                .set_atom_residue(atoms[CB_41], Some(residue))
                .unwrap();
            let own = draft
                .editor
                .atom_ids()
                .rfind(|&atom| {
                    atom != atoms[CB_41] && draft.editor.atom_residue(atom) == Some(residue)
                })
                .unwrap();
            draft.editor.delete_atom(own).unwrap();
            attach_carbon(draft, atoms[CA_40]);
            attach_carbon(draft, atoms[CB_41]);
        },
    ),
    ("attach to a placed atom, then delete it", |draft, atoms| {
        let placed = place_carbon(draft, 30.0);
        attach_carbon(draft, placed);
        attach_carbon(draft, atoms[LIGAND_RING]);
        attach_carbon(draft, placed);
        draft.editor.delete_atom(placed).unwrap();
    }),
    (
        "attach, then move the atom to another residue",
        |draft, atoms| {
            let added = attach_carbon(draft, atoms[N_END]);
            attach_carbon(draft, atoms[WATER]);
            let residue = residue_of(draft, atoms[WATER]);
            draft.editor.set_atom_residue(added, Some(residue)).unwrap();
        },
    ),
    ("attach after deleting the first atom", |draft, atoms| {
        draft.editor.delete_atom(atoms[N_END]).unwrap();
        attach_carbon(draft, atoms[N_END_CA]);
    }),
    ("attach and settle the hydrogens", |draft, atoms| {
        let added = attach_carbon(draft, atoms[LIGAND_RING]);
        draft
            .placement()
            .settle_atoms([added, atoms[LIGAND_RING]])
            .unwrap();
    }),
    ("attach after clearing the draft", |draft, _| {
        draft.editor.clear();
        let (first, second) = (place_carbon(draft, 0.0), place_carbon(draft, 9.0));
        attach_carbon(draft, first);
        attach_carbon(draft, second);
        attach_carbon(draft, first);
    }),
];

#[test]
fn publication_keeps_the_documented_atom_order_through_every_kind_of_edit() {
    let kras = perceived_kras();
    let atoms = kras_atoms(kras.topology());
    for (name, edit) in KRAS_EDITS {
        let mut draft = Draft::new(&kras);
        edit(&mut draft, &atoms);
        let published = publish_checked(&kras, draft, name);
        // The next edit starts from the published order.
        let mut again = Draft::new(&published);
        let first = again.editor.atom_ids().next().unwrap();
        again.editor.delete_atom(first).unwrap();
        let next = again.editor.atom_ids().next().unwrap();
        attach_carbon(&mut again, next);
        publish_checked(&published, again, name);
    }
}

#[test]
fn a_draft_without_a_source_publishes_in_the_documented_order() {
    let kras = perceived_kras();
    let empty = Structure::new(Topology::default(), Positions::zeros(0)).unwrap();
    let mut draft = Draft::new(&empty);
    let map = draft.editor.append(kras.topology()).unwrap();
    draft.positions = map
        .atoms()
        .iter()
        .enumerate()
        .map(|(atom, draft_atom)| {
            assert_eq!(draft_atom.unwrap().index(), atom);
            kras.position(AtomIndex::new(atom as u32)).unwrap()
        })
        .collect();
    let placed = [place_carbon(&mut draft, 0.0), place_carbon(&mut draft, 9.0)];
    let first = draft.editor.atom_ids().next().unwrap();
    for parent in [placed[0], first, placed[1], placed[0]] {
        attach_carbon(&mut draft, parent);
    }
    publish_checked(&empty, draft, "a draft without a source");
}

/// The rings and resonance groups of `topology` that lie in `molecule`, on
/// the atoms of its copy by `local`, each sorted.
fn local_groups(
    rings: &[Vec<AtomIndex>],
    groups: &[Vec<AtomIndex>],
    local: impl Fn(AtomIndex) -> Option<AtomIndex>,
) -> [BTreeSet<Vec<AtomIndex>>; 2] {
    [rings, groups].map(|sets| {
        sets.iter()
            .filter_map(|set| {
                let mut local = set
                    .iter()
                    .map(|&atom| local(atom))
                    .collect::<Option<Vec<_>>>()?;
                local.sort_unstable();
                Some(local)
            })
            .collect()
    })
}

fn ring_and_resonance_atoms(perception: &Perception) -> [Vec<Vec<AtomIndex>>; 2] {
    let rings = perception.rings().unwrap().basis().unwrap().ring_set();
    let resonance = perception.resonance().unwrap();
    [
        rings
            .rings()
            .iter()
            .map(|ring| ring.atoms().to_vec())
            .collect(),
        resonance
            .groups()
            .iter()
            .map(|group| group.atoms().to_vec())
            .collect(),
    ]
}

#[test]
fn a_member_with_rewired_neighbor_lists_perceives_as_it_does_alone() {
    // Two phenols; the second's hydroxyl bond and a ring bond each leave
    // and come back, which appends them to their atoms' neighbors. The
    // molecules stay one class, and the rewired member perceives as its own
    // copy does.
    let source = Arc::new(
        kekule_chem::smiles::read("Oc1ccccc1.Oc1ccccc1", &Default::default())
            .unwrap()
            .topology,
    );
    let mut editor = source.edit();
    let atom = AtomIndex::new;
    for (bond, [a, b], away) in [(7, [7, 8], 9), (8, [8, 9], 11)] {
        let bond = BondIndex::new(bond);
        editor
            .set_bond_endpoints(bond, atom(a), atom(away))
            .unwrap();
        editor.set_bond_endpoints(bond, atom(a), atom(b)).unwrap();
    }
    let rewired = editor.neighbors(atom(8)).unwrap().collect::<Vec<_>>();
    assert_eq!(
        rewired.last(),
        Some(&atom(9)),
        "the ring bond came back last"
    );
    let (topology, _) = editor.finish().unwrap();
    let published = topology.neighbors(atom(8)).unwrap().collect::<Vec<_>>();
    assert_eq!(published, rewired, "publication keeps adjacency order");
    assert_eq!(topology.unique_molecules().classes().len(), 1);
    let perception = Perception::of(&topology).unwrap();
    assert_perceived_as_molecules(&topology, &perception, "rewired phenols");
    let [rings, groups] = ring_and_resonance_atoms(&perception);
    for molecule in topology.molecules() {
        let (alone, map) = molecule.to_topology();
        let alone = Perception::of(&alone).unwrap();
        let [alone_rings, alone_groups] = ring_and_resonance_atoms(&alone);
        assert_eq!(
            local_groups(&rings, &groups, |atom| map.atom(atom)),
            local_groups(&alone_rings, &alone_groups, Some),
            "molecule {}",
            molecule.index()
        );
    }
}
