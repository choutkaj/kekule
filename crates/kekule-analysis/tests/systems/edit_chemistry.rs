//! Edits keep represented chemistry: hydrogen counts follow lost and gained
//! bond valence, and stereo carriers follow deleted hydrogens.
use kekule_analysis::build::placement::{self, AttachmentSite, Placement};
use kekule_chem::perception::valence::open_valences;
use kekule_chem::perception::{Perceived, Perception};
use kekule_chem::stereo::cleanup::prune_ineligible_stereo;
use kekule_core::math::{Point3, Vector3};
use kekule_core::molecule::{Atom, AtomRadical, Bond, BondOrder, Element, ImplicitHydrogens};
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::{
    AtomIndex, AtomSelection, BondIndex, PrunedStereo, Topology, TopologyEditor,
};
use std::sync::Arc;

fn molecule(text: &str) -> Topology {
    kekule_chem::smiles::read(text, &Default::default())
        .unwrap()
        .topology
}

fn topology(text: &str) -> Arc<Topology> {
    Arc::new(molecule(text))
}

fn handle(editor: &TopologyEditor, index: usize) -> AtomIndex {
    editor.atom_ids().nth(index).unwrap()
}

fn hydrogens(topology: &Topology, index: u32) -> ImplicitHydrogens {
    topology.atom(AtomIndex::new(index)).unwrap().hydrogens()
}

#[test]
fn deleting_a_substituent_gives_its_fixed_neighbor_a_hydrogen() {
    // Toluene with every count fixed, as a structure file states it: the
    // ring carbon that loses the methyl becomes a CH, so the result is benzene.
    let source = topology("[CH3][C]1=[CH][CH]=[CH][CH]=[CH]1");
    let mut editor = source.edit();
    editor.delete_atom(handle(&editor, 0)).unwrap();
    let edited = editor.finish().unwrap().0;
    let perception = Perception::of(&edited).unwrap();
    assert_eq!(hydrogens(&edited, 0), ImplicitHydrogens::Fixed(1));
    for index in 0..6 {
        let atom = AtomIndex::new(index);
        assert_eq!(perception.total_hydrogens(&edited, atom), Some(1));
    }
}

#[test]
fn deleting_an_explicit_hydrogen_keeps_the_count_of_a_fixed_parent() {
    // Water from an XYZ file fixes the oxygen at zero implicit hydrogens.
    let xyz = "3\nwater\nO 0.000 0.000 0.000\nH 0.957 0.000 0.000\nH -0.240 0.927 0.000\n";
    let structure = kekule_io::xyz::read(xyz, &Default::default())
        .unwrap()
        .structure;
    assert_eq!(
        hydrogens(structure.topology(), 0),
        ImplicitHydrogens::Fixed(0)
    );
    let mut editor = structure.topology().edit();
    let hydrogen = editor.atom_ids().nth(1).unwrap();
    editor.delete_atom(hydrogen).unwrap();
    let (edited, map) = editor.finish().unwrap();
    let edited = structure.edited(edited, &map, &[]).unwrap();
    let oxygen = AtomIndex::new(0);
    assert_eq!(hydrogens(edited.topology(), 0), ImplicitHydrogens::Fixed(1));
    assert_eq!(
        Perception::empty(edited.topology()).total_hydrogens(edited.topology(), oxygen),
        Some(2)
    );
}

#[test]
fn lowering_an_order_and_deleting_a_bond_raise_fixed_counts() {
    let source = topology("[CH2]=[CH2]");
    let mut editor = source.edit();
    let bond = editor.bond_ids().next().unwrap();
    editor.set_bond_order(bond, BondOrder::Single).unwrap();
    assert_eq!(
        editor.atom(handle(&editor, 0)).unwrap().hydrogens(),
        ImplicitHydrogens::Fixed(3)
    );
    editor.delete_bond(bond).unwrap();
    let edited = editor.finish().unwrap().0;
    assert_eq!(edited.molecule_count(), 2);
    assert_eq!(hydrogens(&edited, 0), ImplicitHydrogens::Fixed(4));
    assert_eq!(hydrogens(&edited, 1), ImplicitHydrogens::Fixed(4));
}

#[test]
fn adding_a_bond_takes_hydrogens_from_fixed_counts() {
    let source = topology("[CH4].[CH4]");
    let mut editor = source.edit();
    let (a, b) = (handle(&editor, 0), handle(&editor, 1));
    let bond = editor.add_bond(a, b, BondOrder::Single).unwrap();
    assert_eq!(
        editor.atom(a).unwrap().hydrogens(),
        ImplicitHydrogens::Fixed(3)
    );
    editor.set_bond_order(bond, BondOrder::Double).unwrap();
    assert_eq!(
        editor.atom(b).unwrap().hydrogens(),
        ImplicitHydrogens::Fixed(2)
    );
    // Deleting the bond undoes both edits.
    editor.delete_bond(bond).unwrap();
    assert_eq!(
        editor.atom(a).unwrap().hydrogens(),
        ImplicitHydrogens::Fixed(4)
    );
    let edited = editor.finish().unwrap().0;
    assert_eq!(hydrogens(&edited, 1), ImplicitHydrogens::Fixed(4));
}

#[test]
fn rewiring_a_bond_moves_the_hydrogen_it_took() {
    let source = topology("[CH3][CH3].[CH4]");
    let mut editor = source.edit();
    let bond = editor.bond_ids().next().unwrap();
    let (a, c) = (handle(&editor, 0), handle(&editor, 2));
    editor.set_bond_endpoints(bond, a, c).unwrap();
    let edited = editor.finish().unwrap().0;
    assert_eq!(hydrogens(&edited, 0), ImplicitHydrogens::Fixed(3));
    assert_eq!(hydrogens(&edited, 1), ImplicitHydrogens::Fixed(4));
    assert_eq!(hydrogens(&edited, 2), ImplicitHydrogens::Fixed(3));
}

#[test]
fn a_subset_caps_fixed_atoms_at_its_cuts() {
    let source = topology("[CH3][CH2][OH]");
    let selection =
        AtomSelection::from_atoms(Arc::clone(&source), [0, 1].map(AtomIndex::new)).unwrap();
    let (subset, _) = source.subset(&selection).unwrap();
    assert_eq!(hydrogens(&subset, 1), ImplicitHydrogens::Fixed(3));
}

#[test]
fn open_valences_name_fixed_atoms_short_of_their_valence() {
    // Atoms a draft adds keep their declared counts, so a carbon stated
    // with two hydrogens and one neighbor has an open valence.
    let mut editor = TopologyEditor::new();
    let carbon = Element::from_symbol("C").unwrap();
    let methyl = editor
        .add_atom(Atom::new(carbon).with_hydrogens(ImplicitHydrogens::Fixed(3)))
        .unwrap();
    let methylene = editor
        .add_atom(Atom::new(carbon).with_hydrogens(ImplicitHydrogens::Fixed(2)))
        .unwrap();
    editor
        .add_bond(methyl, methylene, BondOrder::Single)
        .unwrap();
    let radical = editor.finish().unwrap().0;
    let open = open_valences(&radical);
    assert_eq!(open.len(), 1);
    assert_eq!(open[0].atom, AtomIndex::new(1));
    assert_eq!(open[0].missing, 1);
    // A declared radical accounts for the missing valence.
    let declared = molecule("[CH3][CH2]");
    assert_eq!(open_valences(&declared), Vec::new());
    // Inferred counts never leave an open valence.
    assert!(open_valences(&molecule("CC")).is_empty());
}

fn canonical(molecule: &Topology) -> String {
    kekule_chem::smiles::write(
        molecule,
        kekule_chem::smiles::SmilesWriteOptions::canonical(),
    )
    .map(|(text, _)| text)
    .unwrap()
}

/// The canonical SMILES of `molecule` with its default perception.
fn canonical_perceived(molecule: &Topology) -> String {
    let perception = Perception::of(molecule).unwrap();
    let perceived = Perceived::new(molecule, &perception).unwrap();
    kekule_chem::smiles::write(
        perceived,
        kekule_chem::smiles::SmilesWriteOptions::canonical(),
    )
    .map(|(text, _)| text)
    .unwrap()
}

/// The molecule of `text` with explicit hydrogen `hydrogen` deleted by a
/// topology edit, and the same molecule with its hydrogens collapsed.
fn deleted_and_collapsed(text: &str, hydrogen: usize) -> (Topology, Topology) {
    let source = topology(text);
    let mut editor = source.edit();
    editor.delete_atom(handle(&editor, hydrogen)).unwrap();
    let edited = editor.finish().unwrap().0;
    let deleted = edited;
    let mut collapsed = molecule(text);
    let perception = Perception::of(&collapsed).unwrap();
    kekule_chem::hydrogens::remove_hydrogens(&mut collapsed, &perception).unwrap();
    (deleted, collapsed)
}

#[test]
fn deleting_a_hydrogen_carrier_keeps_tetrahedral_stereo() {
    let (deleted, collapsed) = deleted_and_collapsed("[H][C@](F)(Cl)Br", 0);
    assert_eq!(deleted.stereo_elements().count(), 1);
    assert_eq!(canonical(&deleted), canonical(&collapsed));
}

#[test]
fn deleting_a_hydrogen_carrier_keeps_double_bond_stereo() {
    let (deleted, collapsed) = deleted_and_collapsed("F/C=C(/[H])Cl", 3);
    assert_eq!(deleted.stereo_elements().count(), 1);
    assert_eq!(canonical(&deleted), canonical(&collapsed));
}

#[test]
fn closing_a_ring_at_a_center_puts_the_new_neighbor_where_its_hydrogen_was() {
    let source = topology("F[C@@H](Cl)C(C)CC");
    let mut editor = source.edit();
    let (center, end) = (handle(&editor, 1), handle(&editor, 6));
    editor.add_bond(center, end, BondOrder::Single).unwrap();
    let edited = editor.finish().unwrap().0;
    let ring = edited;
    assert_eq!(ring.stereo_elements().count(), 1);
    let expected = molecule("F[C@@]1(Cl)C(C)CC1");
    assert_eq!(canonical_perceived(&ring), canonical_perceived(&expected));
}

fn fixed_counts(topology: &Topology) -> Vec<ImplicitHydrogens> {
    (0..topology.atom_count() as u32)
        .map(|index| hydrogens(topology, index))
        .collect()
}

/// The published draft, which must perceive.
fn published(editor: TopologyEditor) -> Topology {
    let topology = editor.finish().unwrap().0;
    Perception::of(&topology).unwrap();
    topology
}

/// The bond between atoms `a` and `b` of `editor`.
fn bond_of(editor: &TopologyEditor, a: usize, b: usize) -> BondIndex {
    let (a, b) = (handle(editor, a), handle(editor, b));
    editor
        .bonds()
        .find(|(_, bond)| (bond.a() == a && bond.b() == b) || (bond.a() == b && bond.b() == a))
        .unwrap()
        .0
}

/// Cisplatin with every count fixed: Pt 0, Cl 0, N 3, the ammines dative.
fn cisplatin() -> Arc<Topology> {
    let mut editor = topology("[Cl][Pt]([Cl])([NH3])[NH3]").edit();
    for nitrogen in [3, 4] {
        let bond = bond_of(&editor, 1, nitrogen);
        editor.set_bond_order(bond, BondOrder::Dative).unwrap();
    }
    Arc::new(published(editor))
}

#[test]
fn a_dative_bond_to_a_metal_keeps_hydrogen_counts() {
    // The ammines coordinate platinum through dative bonds, which trade no
    // hydrogen. The chlorides' bonds are single: a chloride cut off takes a
    // hydrogen.
    let source = cisplatin();
    let ammine = [ImplicitHydrogens::Fixed(3); 2];
    assert_eq!(fixed_counts(&source)[3..], ammine);
    let mut editor = source.edit();
    editor.delete_bond(bond_of(&editor, 0, 1)).unwrap();
    let edited = published(editor);
    assert_eq!(hydrogens(&edited, 0), ImplicitHydrogens::Fixed(1));
    assert_eq!(hydrogens(&edited, 1), ImplicitHydrogens::Fixed(0));
    let ligands = [
        ImplicitHydrogens::Fixed(1),
        ImplicitHydrogens::Fixed(1),
        ImplicitHydrogens::Fixed(3),
        ImplicitHydrogens::Fixed(3),
    ];
    let mut editor = source.edit();
    editor.delete_atom(handle(&editor, 1)).unwrap();
    assert_eq!(fixed_counts(&published(editor)), ligands);
    let without_metal = AtomSelection::from_predicate(Arc::clone(&source), |_, _, atom| {
        atom.element().symbol() != "Pt"
    });
    let (subset, _) = source.subset(&without_metal).unwrap();
    assert_eq!(fixed_counts(&subset), ligands);
    Perception::of(&subset).unwrap();
}

#[test]
fn a_single_bond_to_a_metal_trades_a_hydrogen() {
    // A Grignard reagent, sodium methoxide, and a platinum amide: each
    // single bond to the metal takes a hydrogen from the non-metal, and the
    // metal's count stays.
    for (text, [non_metal, metal], counts) in [
        (
            "[CH4].[Mg][Br]",
            [0, 1],
            [3, 0, 0].map(ImplicitHydrogens::Fixed).to_vec(),
        ),
        (
            "[CH3][OH].[Na]",
            [1, 2],
            [3, 0, 0].map(ImplicitHydrogens::Fixed).to_vec(),
        ),
        (
            "[NH3].[Pt]",
            [0, 1],
            [2, 0].map(ImplicitHydrogens::Fixed).to_vec(),
        ),
    ] {
        let mut editor = topology(text).edit();
        let (a, b) = (handle(&editor, non_metal), handle(&editor, metal));
        let bond = editor.add_bond(a, b, BondOrder::Single).unwrap();
        let bonded = editor.clone();
        assert_eq!(fixed_counts(&published(bonded)), counts, "{text}");
        // Deleting the bond gives the hydrogen back.
        editor.delete_bond(bond).unwrap();
        assert_eq!(
            fixed_counts(&published(editor)),
            fixed_counts(&topology(text)),
            "{text}"
        );
    }
    // A dative bond, as an ammine's, takes none.
    let mut editor = topology("[NH3].[Pt]").edit();
    let (a, b) = (handle(&editor, 0), handle(&editor, 1));
    editor.add_bond(a, b, BondOrder::Dative).unwrap();
    assert_eq!(
        hydrogens(&published(editor), 0),
        ImplicitHydrogens::Fixed(3)
    );
}

/// `atom` alone at the origin, as a structure a later draft attaches to.
fn placed(atom: Atom) -> Structure {
    let mut editor = TopologyEditor::new();
    editor.add_atom(atom).unwrap();
    let (topology, _) = editor.finish().unwrap();
    Structure::new(topology, Positions::from_nm([Point3::origin()]).unwrap()).unwrap()
}

#[test]
fn attaching_lithium_to_ethane_gives_ethyllithium() {
    let carbon = Element::from_symbol("C").unwrap();
    let methyl = |count| Atom::new(carbon).with_hydrogens(ImplicitHydrogens::Fixed(count));
    let methane = placed(methyl(4));
    let (mut editor, mut points) = placement::start(&methane);
    let first = AtomIndex::new(0);
    let toward = |x| AttachmentSite::Toward(Vector3::new(x, 0.0, 0.0));
    let mut placement = Placement::new(&mut editor, &mut points).unwrap();
    placement
        .attach_atom(first, methyl(3), BondOrder::Single, toward(1.0))
        .unwrap();
    let lithium =
        Atom::new(Element::from_symbol("Li").unwrap()).with_hydrogens(ImplicitHydrogens::Fixed(0));
    placement
        .attach_atom(first, lithium, BondOrder::Single, toward(-1.0))
        .unwrap();
    let (ethyllithium, _) = placement::finish(&methane, editor, &points).unwrap();
    let topology = ethyllithium.topology().clone();
    Perception::of(&topology).unwrap();
    assert_eq!(
        fixed_counts(&topology),
        [2, 3, 0].map(ImplicitHydrogens::Fixed)
    );
    let mut editor = topology.edit();
    editor.delete_atom(handle(&editor, 2)).unwrap();
    assert_eq!(
        fixed_counts(&published(editor)),
        [ImplicitHydrogens::Fixed(3); 2]
    );
}

#[test]
fn a_carbon_cut_from_lithium_takes_a_hydrogen() {
    let source = topology("[CH3][Li]");
    let mut editor = source.edit();
    editor.delete_atom(handle(&editor, 1)).unwrap();
    assert_eq!(
        fixed_counts(&published(editor)),
        [ImplicitHydrogens::Fixed(4)]
    );
}

#[test]
fn a_lost_bond_fills_only_to_the_smallest_valence_left() {
    // Each case deletes atom `deleted` and expects the count of atom `atom`
    // of what remains.
    for (text, deleted, atom, count) in [
        // Dimethyl sulfoxide less its oxygen is dimethyl sulfide.
        ("[CH3][S](=[O])[CH3]", 2, 1, 0),
        // Trimethylphosphine oxide less its oxygen is trimethylphosphine.
        ("[O]=[P]([CH3])([CH3])[CH3]", 0, 0, 0),
        // Methyl phosphate less its double-bonded oxygen is a phosphite.
        ("[CH3][O][P](=[O])([OH])[OH]", 3, 2, 0),
        // An H-phosphonate keeps its P-H as an implicit hydrogen.
        ("[H][P](=[O])([O][CH3])[O][CH3]", 0, 0, 1),
        // A thiol less its carbon is hydrogen sulfide.
        ("[CH3][SH]", 0, 0, 2),
        // Methylammonium less its carbon is ammonium.
        ("[CH3][NH3+]", 0, 0, 4),
        // Ethane less a carbon is methane.
        ("[CH3][CH3]", 0, 0, 4),
    ] {
        let mut editor = topology(text).edit();
        editor.delete_atom(handle(&editor, deleted)).unwrap();
        let edited = published(editor);
        assert_eq!(
            hydrogens(&edited, atom),
            ImplicitHydrogens::Fixed(count),
            "{text}"
        );
    }
}

#[test]
fn deleting_atoms_and_taking_the_rest_as_a_subset_agree() {
    for (text, deleted) in [
        // A chloride-bridged platinum dimer less one platinum.
        ("[Cl][Pt]1([Cl])[Cl][Pt]([Cl])([Cl])[Cl]1", vec![1]),
        // Sulfur hexafluoride less three fluorines is SF3H.
        ("[S]([F])([F])([F])([F])([F])[F]", vec![1, 2, 3]),
        ("[CH3][S](=[O])[CH3]", vec![0, 2]),
        ("[CH3][C]1=[CH][CH]=[CH][CH]=[CH]1", vec![0]),
        ("[CH3][CH2][OH]", vec![2]),
        ("[CH3][O][P](=[O])([OH])[OH]", vec![0, 3]),
    ] {
        let source = topology(text);
        let mut editor = source.edit();
        let handles = deleted.iter().map(|&index| handle(&editor, index));
        editor.delete_atoms(handles.collect::<Vec<_>>()).unwrap();
        let edited = published(editor);
        let kept = (0..source.atom_count() as u32)
            .filter(|index| !deleted.contains(&(*index as usize)))
            .map(AtomIndex::new);
        let selection = AtomSelection::from_atoms(Arc::clone(&source), kept).unwrap();
        let (subset, _) = source.subset(&selection).unwrap();
        Perception::of(&subset).unwrap();
        let counts = |topology: &Topology| {
            let mut counts = topology
                .atoms()
                .map(|(_, atom)| (atom.element().atomic_number(), atom.hydrogens()))
                .collect::<Vec<_>>();
            counts.sort_by_key(|&(number, hydrogens)| (number, format!("{hydrogens:?}")));
            counts
        };
        assert_eq!(counts(&edited), counts(&subset), "{text}");
    }
    let mut editor = topology("[S]([F])([F])([F])([F])([F])[F]").edit();
    let fluorines = (1..4)
        .map(|index| handle(&editor, index))
        .collect::<Vec<_>>();
    editor.delete_atoms(fluorines).unwrap();
    assert_eq!(
        hydrogens(&published(editor), 0),
        ImplicitHydrogens::Fixed(1)
    );
}

#[test]
fn replacing_a_bond_settles_its_endpoints_once() {
    // Ethene's double bond becomes a single bond from one of its carbons to
    // methanol's oxygen: methane and dimethyl ether.
    let source = topology("[CH2]=[CH2].[CH3][OH]");
    let mut editor = source.edit();
    let double = bond_of(&editor, 0, 1);
    let (carbon, oxygen) = (handle(&editor, 0), handle(&editor, 3));
    editor
        .replace_bond(double, Bond::new(carbon, oxygen, BondOrder::Single))
        .unwrap();
    let edited = published(editor);
    assert_eq!(
        fixed_counts(&edited),
        [3, 4, 3, 0].map(ImplicitHydrogens::Fixed)
    );
}

/// Seeded xorshift.
struct Random(u64);

impl Random {
    fn below(&mut self, bound: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 % bound as u64) as usize
    }
}

#[test]
fn random_edits_of_molecules_with_metals_publish_only_what_perceives() {
    let sources = [
        "[CH3][Li]",
        "[CH3][Mg][Br].[CH4]",
        "[CH3][OH].[Na].[Cl]",
        "[NH3].[Pt]([Cl])[Cl].[CH3][CH2][SH]",
        "[CH3][S](=[O])[CH3].[Zn]",
        "[O]=[P]([CH3])([CH3])[CH3].[K]",
        "[CH2]=[CH][CH]=[CH2].[Fe]",
    ];
    let orders = [
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Dative,
        BondOrder::Zero,
    ];
    let mut random = Random(0x9e37_79b9_7f4a_7c15);
    let mut published_count = 0;
    for text in sources {
        let source = topology(text);
        for _ in 0..60 {
            let mut editor = source.edit();
            for _ in 0..1 + random.below(4) {
                let atoms = editor.atom_ids().collect::<Vec<_>>();
                let bonds = editor.bonds().map(|(id, _)| id).collect::<Vec<_>>();
                if atoms.len() < 2 {
                    break;
                }
                let atom = |random: &mut Random| atoms[random.below(atoms.len())];
                let order = orders[random.below(orders.len())];
                // Edits the editor refuses, such as a duplicate bond, leave
                // the draft as it was.
                let _ = match random.below(5) {
                    0 => editor.delete_atom(atom(&mut random)).map(|_| ()),
                    1 if !bonds.is_empty() => editor
                        .delete_bond(bonds[random.below(bonds.len())])
                        .map(|_| ()),
                    2 => {
                        let (a, b) = (atom(&mut random), atom(&mut random));
                        editor.add_bond(a, b, order).map(|_| ())
                    }
                    3 if !bonds.is_empty() => {
                        editor.set_bond_order(bonds[random.below(bonds.len())], order)
                    }
                    4 if !bonds.is_empty() => {
                        let bond = bonds[random.below(bonds.len())];
                        let (a, b) = (atom(&mut random), atom(&mut random));
                        editor
                            .replace_bond(bond, Bond::new(a, b, order))
                            .map(|_| ())
                    }
                    _ => Ok(()),
                };
            }
            if let Ok((topology, _)) = editor.finish() {
                published_count += 1;
                if let Err(error) = Perception::of(&topology) {
                    panic!("{text}: {error}");
                }
            }
        }
    }
    assert!(published_count > 100, "{published_count}");
}

#[test]
fn a_kekule_swap_keeps_every_count_in_any_order() {
    // Doubling the single bonds first leaves the substituted carbon owing a
    // hydrogen until a double bond becomes single.
    let source = topology("[CH3][C]1=[CH][CH]=[CH][CH]=[CH]1");
    let before = fixed_counts(&source);
    let mut editor = source.edit();
    let ring = editor
        .bonds()
        .filter(|(_, bond)| bond.a() != handle(&editor, 0) && bond.b() != handle(&editor, 0))
        .map(|(id, bond)| (id, bond.order()))
        .collect::<Vec<_>>();
    assert_eq!(ring.len(), 6);
    for &(id, order) in &ring {
        if order == BondOrder::Single {
            editor.set_bond_order(id, BondOrder::Double).unwrap();
        }
    }
    for &(id, order) in &ring {
        if order == BondOrder::Double {
            editor.set_bond_order(id, BondOrder::Single).unwrap();
        }
    }
    let edited = editor.finish().unwrap().0;
    assert_eq!(fixed_counts(&edited), before);
}

#[test]
fn a_bond_past_the_last_hydrogen_fails_publication() {
    let source = topology("[O]=[C]=[O]");
    let mut editor = source.edit();
    let (left, right) = (handle(&editor, 0), handle(&editor, 2));
    editor.add_bond(left, right, BondOrder::Single).unwrap();
    let error = editor.finish().unwrap_err();
    assert!(error.to_string().contains("bond valence"), "{error}");
}

#[test]
fn a_radical_neighbor_takes_the_hydrogen_its_valence_has_room_for() {
    // Propyl radical without its middle carbon: methane and a methyl
    // radical.
    let source = topology("[CH3][CH2][CH2]");
    let radical = source.atom(AtomIndex::new(2)).unwrap();
    assert!(radical.radical().is_some());
    let mut editor = source.edit();
    editor.delete_atom(handle(&editor, 1)).unwrap();
    let edited = editor.finish().unwrap().0;
    assert_eq!(hydrogens(&edited, 0), ImplicitHydrogens::Fixed(4));
    assert_eq!(hydrogens(&edited, 1), ImplicitHydrogens::Fixed(3));
    let methyl = edited.atom(AtomIndex::new(1)).unwrap();
    assert_eq!(methyl.radical(), AtomRadical::new(1, None));
}

#[test]
fn a_bond_between_radicals_takes_their_electrons() {
    let source = topology("[CH3].[CH3]");
    let mut editor = source.edit();
    let (left, right) = (handle(&editor, 0), handle(&editor, 1));
    editor.add_bond(left, right, BondOrder::Single).unwrap();
    let edited = editor.finish().unwrap().0;
    assert_eq!(fixed_counts(&edited), [ImplicitHydrogens::Fixed(3); 2]);
    assert!(edited.atoms().all(|(_, atom)| atom.radical().is_none()));
}

#[test]
fn a_declared_radical_keeps_its_hydrogen_count_when_a_hydrogen_goes() {
    // Methane with one explicit hydrogen, made a methyl radical by declaring
    // the radical and then deleting that hydrogen.
    let source = topology("[H][CH3]");
    let mut editor = source.edit();
    let carbon = handle(&editor, 1);
    let radical = editor
        .atom(carbon)
        .unwrap()
        .clone()
        .with_radical(AtomRadical::new(1, None));
    editor.replace_atom(carbon, radical).unwrap();
    editor.delete_atom(handle(&editor, 0)).unwrap();
    let edited = editor.finish().unwrap().0;
    assert_eq!(fixed_counts(&edited), [ImplicitHydrogens::Fixed(3)]);
    let methyl = edited.atom(AtomIndex::new(0)).unwrap();
    assert!(methyl.radical().is_some());
}

#[test]
fn a_replaced_atom_owes_what_its_new_state_still_lacks() {
    // Methylating pyridine's nitrogen gives it a fourth bond, which only
    // a +1 charge allows; a new isotope does not.
    let source = topology("[CH]1=[CH][CH]=[N][CH]=[CH]1.[CH4]");
    let methylated = |charge: i8, isotope: Option<u16>| {
        let mut editor = source.edit();
        let (nitrogen, carbon) = (handle(&editor, 3), handle(&editor, 6));
        editor
            .add_bond(nitrogen, carbon, BondOrder::Single)
            .unwrap();
        let mut atom = editor
            .atom(nitrogen)
            .unwrap()
            .clone()
            .with_formal_charge(charge);
        if let Some(mass) = isotope {
            atom = atom.with_isotope(Some(std::num::NonZeroU16::new(mass).unwrap()));
        }
        editor.replace_atom(nitrogen, atom).unwrap();
        editor.finish()
    };
    let error = methylated(0, Some(15)).unwrap_err();
    assert!(error.to_string().contains("charge"), "{error}");
    let (pyridinium, _) = methylated(1, None).unwrap();
    assert_eq!(hydrogens(&pyridinium, 3), ImplicitHydrogens::Fixed(0));
    assert_eq!(hydrogens(&pyridinium, 6), ImplicitHydrogens::Fixed(3));
}

#[test]
fn attaching_to_a_radical_takes_its_electron() {
    let element = Element::from_symbol("C").unwrap();
    let methyl = Atom::new(element)
        .with_hydrogens(ImplicitHydrogens::Fixed(3))
        .with_radical(AtomRadical::new(1, None));
    let radical = placed(methyl);
    let (mut editor, mut points) = placement::start(&radical);
    let parent = AtomIndex::new(0);
    Placement::new(&mut editor, &mut points)
        .unwrap()
        .attach_atom(
            parent,
            Atom::new(element).with_hydrogens(ImplicitHydrogens::Fixed(3)),
            BondOrder::Single,
            AttachmentSite::Toward(Vector3::new(1.0, 0.0, 0.0)),
        )
        .unwrap();
    let (ethane, _) = placement::finish(&radical, editor, &points).unwrap();
    assert_eq!(
        fixed_counts(ethane.topology()),
        [ImplicitHydrogens::Fixed(3); 2]
    );
    assert!(ethane
        .topology()
        .atoms()
        .all(|(_, atom)| atom.radical().is_none()));
}

#[test]
fn deleting_a_deuterium_carrier_drops_the_stereo_it_told_apart() {
    // An implicit protium in the deuterium's place would give the centre two
    // protium atoms, so the stereo goes.
    let source = topology("[2H][C@]([H])(F)Cl");
    let mut editor = source.edit();
    editor.delete_atom(handle(&editor, 0)).unwrap();
    prune_ineligible_stereo(&mut editor);
    let edited = editor.finish().unwrap().0;
    assert_eq!(edited.molecule_count(), 1);
    assert_eq!(edited.stereo_elements().count(), 0);
}

#[test]
fn a_deleted_hydrogen_carrier_leaves_its_parent_count_as_settled() {
    // An inferred parent stays inferred and perceives the hydrogen that
    // takes the stereo place.
    let mut editor = topology("[H][C@](F)(Cl)Br").edit();
    let carbon = handle(&editor, 1);
    let inferred = editor
        .atom(carbon)
        .unwrap()
        .clone()
        .with_hydrogens(ImplicitHydrogens::Inferred);
    editor.replace_atom(carbon, inferred).unwrap();
    prune_ineligible_stereo(&mut editor);
    let source = Arc::new(published(editor));
    let mut editor = source.edit();
    editor.delete_atom(handle(&editor, 0)).unwrap();
    prune_ineligible_stereo(&mut editor);
    let edited = published(editor);
    assert_eq!(hydrogens(&edited, 0), ImplicitHydrogens::Inferred);
    let perception = Perception::of(&edited).unwrap();
    assert_eq!(
        perception.total_hydrogens(&edited, AtomIndex::new(0)),
        Some(1)
    );
    assert_eq!(edited.stereo_elements().count(), 1);

    // A fixed radical centre gains no hydrogen, so the stereo the deleted
    // hydrogen told apart goes.
    let mut editor = topology("[H][C@](F)(Cl)Br").edit();
    let carbon = handle(&editor, 1);
    let radical = editor
        .atom(carbon)
        .unwrap()
        .clone()
        .with_radical(AtomRadical::new(1, None));
    editor.replace_atom(carbon, radical).unwrap();
    editor.delete_atom(handle(&editor, 0)).unwrap();
    prune_ineligible_stereo(&mut editor);
    let edited = published(editor);
    assert_eq!(hydrogens(&edited, 0), ImplicitHydrogens::Fixed(0));
    assert_eq!(edited.stereo_elements().count(), 0);
}

#[test]
fn an_alcohol_made_a_ketone_loses_its_center() {
    // (R)-butan-2-ol with the center's hydrogen fixed, as a Molfile fixes
    // every count: the C-O bond made double takes the hydrogen, and the
    // carbonyl carbon is no center.
    let mut editor = topology("C[C@@H](O)CC").edit();
    let center = handle(&editor, 1);
    editor
        .set_bond_order(bond_of(&editor, 1, 2), BondOrder::Double)
        .unwrap();
    prune_ineligible_stereo(&mut editor);
    assert_eq!(
        editor.take_pruned_stereo(),
        [PrunedStereo::Tetrahedral { center }]
    );
    prune_ineligible_stereo(&mut editor);
    let ketone = published(editor);
    assert_eq!(hydrogens(&ketone, 1), ImplicitHydrogens::Fixed(0));
    assert_eq!(ketone.stereo_elements().count(), 0);
    let expected = molecule("CCC(C)=O");
    assert_eq!(canonical_perceived(&ketone), canonical_perceived(&expected));
}

#[test]
fn a_center_made_nitrogen_loses_its_implicit_hydrogen_stereo() {
    // The center of (R)-butan-2-ol made an amine nitrogen with no hydrogen
    // left: an acyclic amine inverts, and nothing is left for the
    // implicit-hydrogen carrier.
    let mut editor = topology("C[C@@H](O)CC").edit();
    let center = handle(&editor, 1);
    editor
        .replace_atom(
            center,
            Atom::new(Element::from_symbol("N").unwrap())
                .with_hydrogens(ImplicitHydrogens::Fixed(0)),
        )
        .unwrap();
    prune_ineligible_stereo(&mut editor);
    assert_eq!(
        editor.take_pruned_stereo(),
        [PrunedStereo::Tetrahedral { center }]
    );
    prune_ineligible_stereo(&mut editor);
    let amine = published(editor);
    assert_eq!(amine.stereo_elements().count(), 0);
}

/// `text` as a structure with explicit hydrogens, its heavy atoms at
/// `points` (nm), as a 3D model shows them.
fn explicit_structure(text: &str, points: &[[f64; 3]]) -> Structure {
    let topology = kekule_chem::smiles::read(text, &Default::default())
        .unwrap()
        .topology;
    let positions = Positions::from_nm(
        points
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect::<Vec<_>>(),
    )
    .unwrap();
    let heavy = Structure::new(topology, positions).unwrap();
    let (mut editor, mut points) = placement::start(&heavy);
    let atoms = editor.atom_ids().collect::<Vec<_>>();
    Placement::new(&mut editor, &mut points)
        .unwrap()
        .add_hydrogens(
            atoms,
            kekule_chem::hydrogens::AddHydrogensOptions::default(),
        )
        .unwrap();
    placement::finish(&heavy, editor, &points).unwrap().0
}

/// One published edit as an interactive editor makes it: `change` of the
/// draft and its positions, then the changed bonds take their lengths and
/// the changed atoms the hydrogens their element and charge take.
fn published_step(
    structure: &Structure,
    change: impl FnOnce(
        &mut TopologyEditor,
        &mut Vec<Point3>,
        &[AtomIndex],
    ) -> (Vec<BondIndex>, Vec<AtomIndex>),
) -> Structure {
    let (mut editor, mut points) = placement::start(structure);
    let handles = editor.atom_ids().collect::<Vec<_>>();
    let (bonds, atoms) = change(&mut editor, &mut points, &handles);
    let mut placement = Placement::new(&mut editor, &mut points).unwrap();
    placement.settle_bonds(bonds).unwrap();
    placement.settle_atoms(atoms).unwrap();
    placement::finish(structure, editor, &points).unwrap().0
}

/// The canonical SMILES of the only molecule of `structure`, hydrogens
/// collapsed.
fn collapsed(structure: &Structure) -> String {
    assert_eq!(structure.topology().molecule_count(), 1);
    let mut molecule = structure.topology().clone();
    let perception = Perception::of(&molecule).unwrap();
    kekule_chem::hydrogens::remove_hydrogens(&mut molecule, &perception).unwrap();
    canonical_perceived(&molecule)
}

#[test]
fn a_sulfoxide_made_a_sulfonium_oxide_in_published_steps_keeps_its_stereo() {
    // S at the origin, C, O and C around it with the lone pair along -z.
    let source = explicit_structure(
        "C[S@](=O)CC",
        &[
            [-0.15, 0.08, 0.05],
            [0.0, 0.0, 0.0],
            [0.0, -0.13, 0.08],
            [0.15, 0.08, 0.05],
            [0.28, 0.0, 0.1],
        ],
    );
    let config = collapsed(&source);
    let single = published_step(&source, |editor, _, atoms| {
        let bond = editor.bond_between(atoms[1], atoms[2]).unwrap();
        editor.set_bond_order(bond, BondOrder::Single).unwrap();
        (vec![bond], vec![atoms[1], atoms[2]])
    });
    let charge = |structure: &Structure, index: usize, charge: i8| {
        published_step(structure, |editor, _, atoms| {
            let old = editor.atom(atoms[index]).unwrap().clone();
            editor
                .replace_atom(atoms[index], old.with_formal_charge(charge))
                .unwrap();
            (Vec::new(), vec![atoms[index]])
        })
    };
    let cation = charge(&single, 1, 1);
    let zwitterion = charge(&cation, 2, -1);
    for (step, structure) in [
        ("single", &single),
        ("cation", &cation),
        ("zwitterion", &zwitterion),
    ] {
        let topology = structure.topology();
        assert_eq!(topology.molecule_count(), 1, "{step}");
        assert_eq!(topology.stereo_elements().count(), 1, "{step}");
    }
    // The sulfonium oxide is the sulfoxide drawn with charges.
    let expected = molecule("C[S@+]([O-])CC");
    assert_eq!(config, collapsed(&source));
    assert_eq!(collapsed(&zwitterion), canonical_perceived(&expected));
}

#[test]
fn a_sulfoxide_with_implicit_hydrogens_made_a_sulfonium_oxide_in_published_steps_keeps_its_stereo()
{
    // Hydrogens that are not atoms are not settled: a fixed count follows
    // the bonds, and a charge sets it as it must.
    let step = |topology: Arc<Topology>, edit: &dyn Fn(&mut TopologyEditor)| {
        let mut editor = topology.edit();
        edit(&mut editor);
        prune_ineligible_stereo(&mut editor);
        let pruned = editor.take_pruned_stereo().len();
        prune_ineligible_stereo(&mut editor);
        (Arc::new(published(editor)), pruned)
    };
    let charge = |index: usize, charge: i8, count: Option<u8>| {
        move |editor: &mut TopologyEditor| {
            let atom = handle(editor, index);
            let mut new = editor
                .atom(atom)
                .unwrap()
                .clone()
                .with_formal_charge(charge);
            if let Some(count) = count {
                new = new.with_hydrogens(ImplicitHydrogens::Fixed(count));
            }
            editor.replace_atom(atom, new).unwrap();
        }
    };
    // The single bond gives the sulfur a hydrogen in its lone pair's place.
    let (single, pruned) = step(topology("C[S@](=O)CC"), &|editor| {
        let bond = bond_of(editor, 1, 2);
        editor.set_bond_order(bond, BondOrder::Single).unwrap();
    });
    assert_eq!(pruned, 0);
    // A charge that keeps that hydrogen leaves a four-valent S+.
    let (_, pruned) = step(Arc::clone(&single), &charge(1, 1, None));
    assert_eq!(pruned, 1);
    let (cation, pruned) = step(single, &charge(1, 1, Some(0)));
    assert_eq!(pruned, 0);
    let (zwitterion, pruned) = step(cation, &charge(2, -1, Some(0)));
    assert_eq!(pruned, 0);
    let expected = molecule("C[S@+]([O-])CC");
    assert_eq!(zwitterion.molecule_count(), 1);
    assert_eq!(
        canonical_perceived(&zwitterion),
        canonical_perceived(&expected)
    );
}

#[test]
fn a_quaternary_carbon_made_an_ammonium_in_one_command_keeps_its_stereo() {
    let source = topology("C[C@](CC)(CCC)CCCC");
    let center = 1;
    let command = |atom: Atom| {
        let mut editor = source.edit();
        let handle = handle(&editor, center);
        editor.replace_atom(handle, atom).unwrap();
        prune_ineligible_stereo(&mut editor);
        let pruned = editor.take_pruned_stereo();
        prune_ineligible_stereo(&mut editor);
        (editor.finish().unwrap().0, pruned)
    };
    let nitrogen = Atom::new(Element::from_symbol("N").unwrap());
    let (ammonium, pruned) = command(nitrogen.clone().with_formal_charge(1));
    assert_eq!(pruned, []);
    let expected = molecule("C[N@+](CC)(CCC)CCCC");
    let molecule = ammonium;
    assert_eq!(
        canonical_perceived(&molecule),
        canonical_perceived(&expected)
    );
    // A neutral nitrogen with four bonds is in no valence state nitrogen
    // allows, so a command that publishes it drops the stereo.
    let (neutral, pruned) = command(nitrogen);
    assert_eq!(pruned.len(), 1);
    assert_eq!(neutral.stereo_elements().count(), 0);
}

#[test]
fn an_atom_attached_at_a_lone_pair_takes_its_place() {
    // CC[N@]1CC1(C)C drawn flat and settled, then made an ammonium and given
    // a neighbor toward its lone pair in one draft: the neighbor stands where
    // the lone pair was, with retention. Published between the two, the
    // three-valent N+ or the four-valent neutral N would lose the center.
    let points = [
        [-0.22, 0.127, 0.0],
        [-0.147, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [0.127, 0.0735, 0.0],
        [0.127, -0.0735, 0.0],
        [0.2, -0.2, 0.0],
        [0.27, -0.06, 0.0],
    ];
    for (text, symbol, charge, expected) in [
        ("CC[N@]1CC1(C)C", "C", 0, "CC[N@@+]1(C)CC1(C)C"),
        ("CC[N@@]1CC1(C)C", "C", 0, "CC[N@+]1(C)CC1(C)C"),
        ("CC[N@]1CC1(C)C", "O", -1, "CC[N@@+]1([O-])CC1(C)C"),
        ("CC[N@@]1CC1(C)C", "O", -1, "CC[N@+]1([O-])CC1(C)C"),
    ] {
        let topology = kekule_chem::smiles::read(text, &Default::default())
            .unwrap()
            .topology;
        let positions = Positions::from_nm(
            points
                .iter()
                .map(|&[x, y, z]| Point3::new(x, y, z))
                .collect::<Vec<_>>(),
        )
        .unwrap();
        let source = Structure::new(topology, positions).unwrap();
        let settled = published_step(&source, |_, _, atoms| (Vec::new(), vec![atoms[2]]));
        let attached = published_step(&settled, |editor, points, atoms| {
            let old = editor.atom(atoms[2]).unwrap().clone();
            editor
                .replace_atom(atoms[2], old.with_formal_charge(1))
                .unwrap();
            let mut placement = Placement::new(editor, points).unwrap();
            let point = |atom: AtomIndex| placement.position(atom).unwrap();
            let center = point(atoms[2]);
            let mut lone_pair = Vector3::zero();
            for neighbor in placement.topology().neighbors(atoms[2]).unwrap() {
                let away = point(neighbor) - center;
                lone_pair -= away / away.norm();
            }
            let atom = Atom::new(Element::from_symbol(symbol).unwrap()).with_formal_charge(charge);
            let attached = placement
                .attach_atom(
                    atoms[2],
                    atom,
                    BondOrder::Single,
                    AttachmentSite::Toward(lone_pair),
                )
                .unwrap();
            (vec![attached.bond], Vec::new())
        });
        let expected = molecule(expected);
        assert_eq!(
            collapsed(&attached),
            canonical_perceived(&expected),
            "{text} {symbol}"
        );
        assert_eq!(
            crate::placement::coordinate_disagreements(&attached),
            0,
            "{text} {symbol}"
        );
    }
}

#[test]
fn a_deleted_substituent_leaves_its_place_to_the_hydrogen_it_leaves() {
    // The methyl of F[C@](C)(Cl)CC deleted: the hydrogen the center gains,
    // by its fixed count or on perception, stands in its place.
    let expected = molecule("F[C@H](Cl)CC");
    let fixed = topology("F[C@](C)(Cl)CC");
    let inferred = {
        let mut editor = fixed.edit();
        let center = handle(&editor, 1);
        let atom = editor
            .atom(center)
            .unwrap()
            .clone()
            .with_hydrogens(ImplicitHydrogens::Inferred);
        editor.replace_atom(center, atom).unwrap();
        Arc::new(published(editor))
    };
    for (name, source) in [("fixed", fixed), ("inferred", inferred)] {
        let mut editor = source.edit();
        editor.delete_atom(handle(&editor, 2)).unwrap();
        assert_eq!(editor.take_pruned_stereo(), [], "{name}");
        let edited = published(editor);
        assert_eq!(
            canonical_perceived(&edited),
            canonical_perceived(&expected),
            "{name}"
        );
    }
}

#[test]
fn topology_edits_prune_a_center_their_symmetry_removes() {
    // The deuterium of [2H]C[C@H](C)O deleted, or made protium: two methyls.
    for replace in [false, true] {
        let mut editor = topology("[2H]C[C@H](C)O").edit();
        let deuterium = handle(&editor, 0);
        let center = handle(&editor, 2);
        if replace {
            editor
                .replace_atom(
                    deuterium,
                    Atom::new(Element::from_symbol("H").unwrap())
                        .with_hydrogens(ImplicitHydrogens::Fixed(0)),
                )
                .unwrap();
        } else {
            editor.delete_atom(deuterium).unwrap();
        }
        prune_ineligible_stereo(&mut editor);
        assert_eq!(
            editor.take_pruned_stereo(),
            [PrunedStereo::Tetrahedral { center }],
            "replace {replace}"
        );
        prune_ineligible_stereo(&mut editor);
        let edited = editor.finish().unwrap().0;
        assert_eq!(edited.stereo_elements().count(), 0, "replace {replace}");
    }
}

#[test]
fn remote_topology_edits_keep_bridgehead_nitrogen_stereo() {
    // Troger's base: a methyl added to the far aryl methyl.
    let source = topology("CC1=CC2=C(C=C1)[N@]3CC4=C(C=CC(=C4)C)[N@@](C2)C3");
    let count = source.stereo_elements().count();
    assert_eq!(count, 2);
    let mut editor = source.edit();
    let methyl = handle(&editor, 0);
    let carbon = editor
        .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
        .unwrap();
    editor.add_bond(methyl, carbon, BondOrder::Single).unwrap();
    assert_eq!(editor.take_pruned_stereo(), []);
    let edited = editor.finish().unwrap().0;
    assert_eq!(edited.stereo_elements().count(), count);
}

#[test]
fn a_recheck_beside_another_molecule_prunes_stereo_its_edit_broke() {
    // A second carbon hydrogen breaks the center; the water beside it makes
    // the recheck perceive the molecule as a copy, which keeps the broken
    // element so the recheck can prune it.
    for text in ["F[C@H](Cl)Br", "F[C@H](Cl)Br.O"] {
        let source = topology(text);
        let mut editor = source.edit();
        editor
            .atom_mut(AtomIndex::new(1))
            .unwrap()
            .set_hydrogens(ImplicitHydrogens::Fixed(2));
        editor.validate().unwrap();
        let (published, _) = editor.finish().unwrap();
        assert_eq!(published.stereo_elements().count(), 0, "{text}");
    }
}

#[test]
fn losing_bonds_one_at_a_time_or_together_settles_the_same_count() {
    // The dimethyl sulfoxide sulfur keeps its oxygen, and the
    // pentachlorophosphorane phosphorus three chlorines: what remains
    // decides the count, not how the bonds went.
    for (text, deleted, atom, expected) in [
        ("C[S](=O)C", [0, 3], 1, 0),
        ("Cl[P](Cl)(Cl)(Cl)Cl", [0, 2], 1, 0),
    ] {
        let source = topology(text);
        let deleted = deleted.map(AtomIndex::new);
        let mut together = source.edit();
        together.delete_atoms(deleted).unwrap();
        let mut apart = source.edit();
        for atom in deleted {
            apart.delete_atom(atom).unwrap();
        }
        // Only the first deleted atom precedes the kept one.
        let settled = AtomIndex::new(atom - 1);
        for editor in [together, apart] {
            assert_eq!(
                published(editor).atom(settled).unwrap().hydrogens(),
                ImplicitHydrogens::Fixed(expected),
                "{text}"
            );
        }
    }
}

#[test]
fn an_added_bond_makes_an_edit_map_no_identity() {
    let source = topology("C.C");
    assert!(source.edit().finish().unwrap().1.is_identity());
    let mut editor = source.edit();
    editor
        .add_bond(AtomIndex::new(0), AtomIndex::new(1), BondOrder::Single)
        .unwrap();
    let (_, map) = editor.finish().unwrap();
    assert!(map
        .atoms()
        .iter()
        .enumerate()
        .all(|(old, new)| { *new == Some(AtomIndex::new(old as u32)) }));
    assert!(!map.is_identity());
}

#[test]
fn finish_keeps_a_center_an_edit_made_degenerate_and_the_chemistry_step_prunes_it() {
    // The deuterium of [2H]C[C@H](C)O made protium leaves two methyls on the
    // center. The editor decides only what the topology can carry, so
    // `finish` keeps the element; whether it is stereogenic is chemistry,
    // which the cleanup step decides and reports.
    let source = molecule("[2H]C[C@H](C)O");
    let deuterium = AtomIndex::new(0);
    let center = AtomIndex::new(2);
    let protium = |editor: &mut TopologyEditor| {
        editor.atom_mut(deuterium).unwrap().set_isotope(None);
    };

    let mut editor = source.edit();
    protium(&mut editor);
    assert!(editor.stereo_recheck().is_some());
    assert_eq!(editor.take_pruned_stereo(), []);
    let (kept, _) = editor.finish().unwrap();
    assert_eq!(kept.stereo_elements().count(), 1);

    let mut editor = source.edit();
    protium(&mut editor);
    assert_eq!(
        prune_ineligible_stereo(&mut editor),
        [PrunedStereo::Tetrahedral { center }]
    );
    assert!(editor.stereo_recheck().is_none());
    assert_eq!(
        editor.pruned_stereo(),
        [PrunedStereo::Tetrahedral { center }]
    );
    let (pruned, _) = editor.finish().unwrap();
    assert_eq!(pruned.stereo_elements().count(), 0);
}

#[test]
fn a_stereo_recheck_compares_the_draft_with_its_source() {
    let source = molecule("[2H]C[C@H](C)O");
    let mut editor = source.edit();
    assert!(editor.stereo_recheck().is_none());
    editor
        .atom_mut(AtomIndex::new(0))
        .unwrap()
        .set_isotope(None);
    let recheck = editor.stereo_recheck().unwrap();
    assert_eq!(recheck.elements.len(), 1);
    assert_eq!(recheck.before_elements.len(), 1);
    assert!(recheck.before_elements[0].is_some());
    assert_eq!(
        recheck.before.atom(AtomIndex::new(0)).unwrap().isotope(),
        source.atom(AtomIndex::new(0)).unwrap().isotope()
    );
    assert_eq!(
        recheck.after.atom(AtomIndex::new(0)).unwrap().isotope(),
        None
    );
    // Completing it with no removals keeps the carriable element.
    assert_eq!(editor.complete_stereo_recheck(&[]).unwrap(), []);
    assert!(editor.stereo_recheck().is_none());
    // A removal must name a live element.
    let mut editor = source.edit();
    editor
        .atom_mut(AtomIndex::new(0))
        .unwrap()
        .set_isotope(None);
    let missing = kekule_core::stereo::StereoElementId::new(7);
    assert!(matches!(
        editor.complete_stereo_recheck(&[missing]).unwrap_err().kind(),
        kekule_core::diagnostics::EditErrorKind::MissingStereoElement(id) if *id == missing
    ));
    assert!(editor.stereo_recheck().is_some());
}
