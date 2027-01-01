use kekule_core::molecule::{Atom, Element};
use kekule_core::topology::ResidueLabels;
use kekule_core::topology::{
    AtomIndex, ChainIndex, ChainView, HierarchyIdKind, MoleculeClass, ResidueClass, ResidueIndex,
    ResidueView, TopologyEditor,
};

fn atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).unwrap())
}

#[test]
fn hierarchy_views_read_what_the_editor_staged() {
    let mut editor = TopologyEditor::new();
    let carbon = editor.add_atom(atom("C")).unwrap();
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor
        .add_residue(chain, ResidueLabels::new("GLY").with_label_seq_id(1))
        .unwrap();
    editor.set_atom_residue(carbon, Some(residue)).unwrap();
    assert_eq!(
        (
            editor.chain_indices().count(),
            editor.residue_indices().count(),
            editor.residue_atoms(residue),
        ),
        (1, 1, vec![carbon])
    );
    assert_eq!(editor.atom_residue(carbon), Some(residue));
    let (topology, map) = editor.finish().unwrap();
    let carbon = map.atom(carbon).unwrap();
    let chain: ChainIndex = map.chain(chain).unwrap();
    let residue: ResidueIndex = map.residue(residue).unwrap();
    assert_eq!(topology.chains().next().unwrap().index(), chain);
    assert_eq!(topology.residues().next().unwrap().index(), residue);

    let chain_view: ChainView<'_> = topology.chain(chain).unwrap();
    let residue_view: ResidueView<'_> = topology.residue(residue).unwrap();
    assert_eq!(
        chain_view.residues().map(|r| r.index()).collect::<Vec<_>>(),
        [residue]
    );
    assert_eq!(residue_view.atom_indices(), [carbon]);
    assert_eq!(topology.residue_of(carbon).unwrap().index(), residue);
    assert_eq!(topology.chain_of(carbon).unwrap().index(), chain);
    assert_eq!(residue_view.chain().index(), chain);
    // Every hierarchy iterator knows its length.
    assert_eq!(topology.chains().len(), 1);
    assert_eq!(topology.residues().len(), 1);
    assert_eq!((topology.chain_count(), topology.residue_count()), (1, 1));

    assert!(topology.chain(ChainIndex::new(99)).is_none());
    assert!(topology.residue_of(AtomIndex::new(99)).is_none());
    assert_eq!(HierarchyIdKind::Atom.to_string(), "atom");
}

#[test]
fn editor_hierarchy_membership_stays_aligned_during_bulk_assembly_and_membership_edits() {
    let mut editor = kekule_chem::smiles::read("O").unwrap().into_editor();
    editor.clear();
    let chain = editor.add_chain("A", None).unwrap();
    let mut residues = Vec::new();
    let mut atoms = Vec::new();
    for _ in 0..512 {
        let oxygen = editor.add_atom(atom("O")).unwrap();
        let residue = editor.add_residue(chain, "HOH").unwrap();
        editor.set_atom_residue(oxygen, Some(residue)).unwrap();
        atoms.push(oxygen);
        residues.push(residue);
    }
    // Moving the only atom out of a residue leaves it empty until `finish`
    // removes it.
    editor
        .set_atom_residue(atoms[0], Some(residues[1]))
        .unwrap();
    assert!(editor.residue_atoms(residues[0]).is_empty());
    editor.set_atom_residue(atoms[1], None).unwrap();
    assert_eq!(editor.residue_atoms(residues[1]), [atoms[0]]);
    for &atom in atoms.iter().skip(2).step_by(2) {
        editor.set_atom_residue(atom, None).unwrap();
    }
    editor.validate().unwrap();
    let mut cleared = editor.clone();
    let (topology, map) = editor.finish().unwrap();
    assert_eq!(map.residue(residues[0]), None);
    assert!(map.residue(residues[1]).is_some());
    assert_eq!(topology.atom_count(), 512);
    let placed = |topology: &kekule_core::topology::Topology| {
        topology
            .atom_indices()
            .filter(|&atom| topology.residue_of(atom).is_some())
            .count()
    };
    assert_eq!(placed(&topology), 256);
    assert_eq!(topology.residues().count(), 256);
    // Every oxygen is a water by its atoms alone; those still placed are
    // also waters by their residue.
    assert_eq!(
        topology
            .molecules()
            .filter(|m| m.class() == MoleculeClass::Water)
            .count(),
        512
    );
    assert_eq!(
        topology
            .residues()
            .filter(|residue| residue.class() == ResidueClass::Water)
            .count(),
        256
    );
    let mut imported = topology.edit();
    let first_placed = topology
        .atom_indices()
        .find(|&atom| topology.residue_of(atom).is_some())
        .unwrap();
    imported.set_atom_residue(first_placed, None).unwrap();
    let (imported, _) = imported.finish().unwrap();
    assert_eq!(placed(&imported), 255);
    assert_eq!(imported.residues().count(), 255);
    cleared.clear();
    cleared.add_atom(atom("C")).unwrap();
    let (cleared, _) = cleared.finish().unwrap();
    assert_eq!((cleared.chains().len(), cleared.residues().len()), (0, 0));
    assert_eq!(placed(&cleared), 0);
}

#[test]
#[ignore = "timing of hierarchy walks over 1M atoms; run in release with --ignored"]
fn hierarchy_walks_over_a_million_atoms_cost_what_they_return() {
    // 256 copies of 1AKE with its waters and ligands: 973,824 atoms in
    // 206,848 residues.
    let text = std::fs::read_to_string(super::support::fixture("mmcif/1AKE.cif")).unwrap();
    let mut topology = kekule_io::mmcif::parse(&text)
        .unwrap()
        .interpret()
        .unwrap()
        .into_structure()
        .topology()
        .clone();
    for _ in 0..8 {
        let mut editor = topology.edit();
        editor.append(&topology).unwrap();
        topology = editor.finish().unwrap().0;
    }
    let topology = &topology;
    let time = |run: &dyn Fn() -> usize| {
        let mut best = std::time::Duration::MAX;
        let mut count = 0;
        for _ in 0..5 {
            let start = std::time::Instant::now();
            count = std::hint::black_box(run());
            best = best.min(start.elapsed());
        }
        (best, count)
    };
    let walks: [(&str, &dyn Fn() -> usize); 6] = [
        ("atoms of every molecule", &|| {
            topology.molecules().map(|m| m.atom_count()).sum()
        }),
        ("atoms of every residue", &|| {
            topology.residues().map(|r| r.atom_indices().len()).sum()
        }),
        ("atoms with a residue", &|| {
            topology
                .atom_indices()
                .filter(|&atom| topology.residue_of(atom).is_some())
                .count()
        }),
        ("residue of every residue's atoms", &|| {
            topology
                .residues()
                .map(|r| r.atom_indices().len() * r.index().index())
                .sum()
        }),
        ("residue of every atom", &|| {
            topology
                .atom_indices()
                .filter_map(|atom| topology.residue_of(atom))
                .map(|residue| residue.index().index())
                .sum()
        }),
        ("chain of every residue", &|| {
            topology.residues().map(|r| r.chain().index().index()).sum()
        }),
    ];
    eprintln!("{} atoms", topology.atom_count());
    let results = walks.map(|(name, walk)| {
        let (best, count) = time(walk);
        eprintln!("{name}: {best:?} ({count})");
        (best, count)
    });
    // Residue views and per-atom lookups walk the same hierarchy.
    assert_eq!(results[0].1, topology.atom_count());
    assert_eq!(results[1].1, results[2].1);
    assert_eq!(results[3].1, results[4].1);
    if !cfg!(debug_assertions) {
        for (best, _) in &results {
            assert!(
                *best < std::time::Duration::from_millis(50),
                "took {best:?}"
            );
        }
    }
    let (best, _) = time(&|| {
        let (rebuilt, _) = topology.edit().finish().unwrap();
        rebuilt.atom_count()
    });
    eprintln!("republication: {best:?}");
}
