use kekule::molecule::{Atom, Element};
use kekule::topology::TopologyEditor;
use kekule::topology::{
    edit::TopologyEditor, AtomSiteId, AtomSiteMetadata, AtomSiteView, ChainIndex, ChainView,
    HierarchyIdKind, AtomIndex, MoleculeClass, ResidueIndex, ResidueView, AtomIndex,
};

fn atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).unwrap())
}

#[test]
fn hierarchy_views_read_what_the_editor_staged() {
    let mut editor = TopologyEditor::new();
    let atom = editor
        .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
        .unwrap();
    let molecule = editor.finish().unwrap();

    let mut editor = TopologyEditor::new();
    let added = editor.add_molecule(molecule).unwrap();
    let chain = editor.add_chain("A", None).unwrap();
    let residue = editor
        .add_residue(chain, "GLY", Some(1), None, None)
        .unwrap();
    editor
        .add_atom_site(residue, added.atoms()[&atom], AtomSiteMetadata::default())
        .unwrap();
    assert_eq!(
        (
            editor.chains().len(),
            editor.residues().len(),
            editor.atom_sites().len()
        ),
        (1, 1, 1)
    );
    let (topology, ids) = editor.finish_with_correspondence().unwrap();
    let instance = ids.atom(added.atoms()[&atom]).unwrap().0.instance();
    let chain: ChainIndex = topology.chains().next().unwrap().id();
    let residue: ResidueIndex = topology.residues().next().unwrap().id();
    let site: AtomSiteId = topology.atom_sites().next().unwrap().id();

    let chain_view: ChainView<'_> = topology.chain(chain).unwrap();
    let residue_view: ResidueView<'_> = topology.residue(residue).unwrap();
    let site_view: AtomSiteView<'_> = topology.atom_site(site).unwrap();
    assert_eq!(
        chain_view.residues().map(|r| r.id()).collect::<Vec<_>>(),
        [residue]
    );
    assert_eq!(
        residue_view
            .atom_sites()
            .map(|s| s.id())
            .collect::<Vec<_>>(),
        [site]
    );
    assert_eq!(site_view.atom().id(), AtomIndex::new(instance, atom));
    assert_eq!(site_view.residue().chain().id(), chain);
    // Every hierarchy iterator knows its length.
    assert_eq!(topology.chains().len(), 1);
    assert_eq!(topology.residues().len(), 1);
    assert_eq!(topology.atom_sites().len(), 1);
    let occurrence = topology.instance(instance).unwrap();
    assert_eq!(
        (
            occurrence.chains().len(),
            occurrence.residues().len(),
            occurrence.atom_sites().len()
        ),
        (1, 1, 1)
    );

    assert!(topology.chain(ChainIndex::new(99)).is_none());
    assert_eq!(HierarchyIdKind::AtomSite.to_string(), "atom site");
}

#[test]
fn editor_hierarchy_membership_stays_aligned_during_bulk_assembly_and_site_edits() {
    let mut editor = TopologyEditor::from_topology(kekule::smiles::to_topology("O").unwrap());
    editor.clear();
    let chain = editor.add_chain("A", None).unwrap();
    let mut residues = Vec::new();
    let mut sites = Vec::new();
    for _ in 0..512 {
        let atom = editor.add_atom(atom("O")).unwrap();
        let residue = editor.add_residue(chain, "HOH", None, None, None).unwrap();
        sites.push(
            editor
                .add_atom_site(residue, atom, AtomSiteMetadata::default())
                .unwrap(),
        );
        residues.push(residue);
    }
    editor.set_atom_site_residue(sites[0], residues[1]).unwrap();
    assert!(editor.residue(residues[0]).is_none());
    editor.delete_atom_site(sites[1]).unwrap();
    assert!(editor.residue(residues[1]).is_some());
    for &site in sites.iter().skip(2).step_by(2) {
        editor.delete_atom_site(site).unwrap();
    }
    editor.validate().unwrap();
    let mut cleared = editor.clone();
    let topology = editor.finish().unwrap();
    assert_eq!(topology.atom_count(), 512);
    assert_eq!(topology.atom_sites().len(), 256);
    assert_eq!(topology.residues().count(), 256);
    assert_eq!(
        topology
            .instances()
            .filter(|m| m.class() == MoleculeClass::Water)
            .count(),
        256
    );
    let mut imported = topology.to_editor();
    let site = imported.atom_sites().next().unwrap().0;
    imported.delete_atom_site(site).unwrap();
    assert_eq!(imported.finish().unwrap().atom_sites().len(), 255);
    cleared.clear();
    cleared.add_atom(atom("C")).unwrap();
    let cleared = cleared.finish().unwrap();
    assert_eq!(
        (
            cleared.chains().len(),
            cleared.residues().len(),
            cleared.atom_sites().len()
        ),
        (0, 0, 0)
    );
}

#[test]
#[ignore = "timing of hierarchy walks over 1M atoms; run in release with --ignored"]
fn hierarchy_walks_over_a_million_atoms_cost_what_they_return() {
    // 256 copies of 1AKE with its waters and ligands: 973,824 atoms in
    // 206,848 residues.
    let text = std::fs::read_to_string(super::support::fixture("mmcif/1AKE.cif")).unwrap();
    let mut structure = kekule::mmcif::parse_str(&text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
        .into_structure();
    for _ in 0..8 {
        let mut editor = structure.to_editor();
        editor.append_structure(&structure).unwrap();
        structure = editor.finish().unwrap();
    }
    let topology = structure.topology();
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
    let walks: [(&str, &dyn Fn() -> usize); 7] = [
        ("residues of every molecule", &|| {
            topology.instances().map(|i| i.residues().len()).sum()
        }),
        ("atom sites of every molecule", &|| {
            topology.instances().map(|i| i.atom_sites().len()).sum()
        }),
        ("chains of every molecule", &|| {
            topology.instances().map(|i| i.chains().len()).sum()
        }),
        ("atoms of every residue's sites", &|| {
            topology
                .residues()
                .flat_map(ResidueView::atom_sites)
                .map(|site| site.atom().index().index())
                .sum()
        }),
        ("dense indices of every residue's sites", &|| {
            topology
                .residues()
                .flat_map(ResidueView::atom_sites)
                .map(|site| site.atom_index().index())
                .sum()
        }),
        ("residue of every atom", &|| {
            topology
                .atoms()
                .filter_map(|atom| atom.residue())
                .map(|residue| residue.id().index())
                .sum()
        }),
        ("residue of every dense index", &|| {
            (0..topology.atom_count())
                .filter_map(|index| topology.atom_site_at(AtomIndex::new(index as u32)))
                .map(|site| site.residue().id().index())
                .sum()
        }),
    ];
    eprintln!("{} atoms", topology.atom_count());
    let results = walks.map(|(name, walk)| {
        let (best, count) = time(walk);
        eprintln!("{name}: {best:?} ({count})");
        (best, count)
    });
    // Views and dense-index lookups walk the same hierarchy.
    assert_eq!(results[3].1, results[4].1);
    assert_eq!(results[5].1, results[6].1);
    if !cfg!(debug_assertions) {
        for (best, _) in &results {
            assert!(
                *best < std::time::Duration::from_millis(50),
                "took {best:?}"
            );
        }
    }
    let (best, _) = time(&|| {
        let rebuilt = topology.to_editor().finish().unwrap();
        rebuilt.atom_count()
    });
    eprintln!("republication: {best:?}");
}
