//! Residues inserted, renamed, and capped in read structures, and what the
//! writers and readers make of them.
use kekule_analysis::build::placement;
use kekule_core::diagnostics::UnrepresentablePolicy;
use kekule_core::math::Point3;
use kekule_core::molecule::{Atom, BondOrder, Element, ImplicitHydrogens};
use kekule_core::structure::Structure;
use kekule_core::topology::{AtomIndex, ResidueIndex, Topology, TopologyEditor};
use kekule_core::units::Length;
use kekule_io::formats::StructureInterpretation;
use kekule_io::mmcif::{self, MmcifBlockSource, MmcifWriteOptions};
use kekule_io::pdb::{self, PdbSource, PdbWriteOptions};
use kekule_io::provenance::SequenceSource;

const EMA: &str = include_str!("../../../kekule/tests/fixtures/mmcif/1EMA.cif");

/// Chain A of PDB entry 3J5P around its one-residue gap: ALA 719, one
/// residue that is not modelled, and UNK 752 and 753.
const TRPV1_GAP: &str = "\
ATOM   4602  N   ALA A 719     -45.636   1.363   9.115  1.00 30.00           N
ATOM   4603  CA  ALA A 719     -45.604   2.682   9.736  1.00 30.00           C
ATOM   4604  C   ALA A 719     -46.898   2.973  10.486  1.00 30.00           C
ATOM   4605  O   ALA A 719     -47.131   2.440  11.572  1.00 30.00           O
ATOM   4606  CB  ALA A 719     -45.340   3.754   8.692  1.00 20.00           C
ATOM   4607  N   UNK A 752     -42.656  -0.865  16.230  1.00 30.00           N
ATOM   4608  CA  UNK A 752     -41.736  -1.777  16.916  1.00 30.00           C
ATOM   4609  C   UNK A 752     -40.503  -2.100  16.057  1.00 30.00           C
ATOM   4610  O   UNK A 752     -40.630  -2.483  14.893  1.00 30.00           O
ATOM   4611  CB  UNK A 752     -42.455  -3.054  17.316  1.00 30.00           C
ATOM   4612  N   UNK A 753     -39.325  -1.927  16.656  1.00 30.00           N
ATOM   4613  CA  UNK A 753     -38.032  -2.353  16.132  1.00 30.00           C
ATOM   4614  C   UNK A 753     -37.434  -2.998  17.388  1.00 30.00           C
ATOM   4615  O   UNK A 753     -37.851  -2.688  18.503  1.00 30.00           O
ATOM   4616  CB  UNK A 753     -37.194  -1.206  15.586  1.00 20.00           C
";

/// Selenomethionine 15 of chains A and B of PDB entry 3S6E at alternate
/// location A, with its neighbours in the sequence the chains share.
pub(super) const COPIES: &str = "\
data_3S6E
loop_
_entity.id
_entity.type
1 polymer
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 14 ASN
1 15 MSE
1 16 PHE
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
HETATM 106 N N . MSE A 1 15 ? 25.354 23.726 11.836 1.00 7.46 ? 431 MSE A N 1
HETATM 107 C CA A MSE A 1 15 ? 24.273 24.499 12.474 0.80 7.48 ? 431 MSE A CA 1
HETATM 109 C C . MSE A 1 15 ? 23.639 25.531 11.547 1.00 8.53 ? 431 MSE A C 1
HETATM 110 O O . MSE A 1 15 ? 22.605 26.111 11.883 1.00 9.61 ? 431 MSE A O 1
HETATM 111 C CB A MSE A 1 15 ? 24.782 25.198 13.739 0.80 7.43 ? 431 MSE A CB 1
HETATM 113 C CG A MSE A 1 15 ? 25.116 24.219 14.829 0.80 8.61 ? 431 MSE A CG 1
HETATM 115 SE SE A MSE A 1 15 ? 23.532 23.475 15.700 0.60 10.42 ? 431 MSE A SE 1
HETATM 117 C CE A MSE A 1 15 ? 22.943 25.017 16.638 0.80 12.87 ? 431 MSE A CE 1
HETATM 1104 N N . MSE B 1 15 ? 4.141 23.826 14.335 1.00 8.39 ? 431 MSE B N 1
HETATM 1105 C CA A MSE B 1 15 ? 4.347 22.837 13.298 0.50 9.30 ? 431 MSE B CA 1
HETATM 1107 C C . MSE B 1 15 ? 5.369 21.764 13.704 1.00 9.98 ? 431 MSE B C 1
HETATM 1108 O O . MSE B 1 15 ? 5.461 20.739 13.027 1.00 11.76 ? 431 MSE B O 1
HETATM 1109 C CB A MSE B 1 15 ? 4.828 23.511 11.982 0.50 9.41 ? 431 MSE B CB 1
HETATM 1111 C CG A MSE B 1 15 ? 3.736 24.328 11.220 0.50 10.91 ? 431 MSE B CG 1
HETATM 1113 SE SE A MSE B 1 15 ? 2.408 23.208 10.274 0.38 14.62 ? 431 MSE B SE 1
HETATM 1115 C CE A MSE B 1 15 ? 3.503 22.480 8.905 0.50 15.08 ? 431 MSE B CE 1
";

fn read_pdb(text: &str) -> StructureInterpretation {
    pdb::parse_str(text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
}

fn read_mmcif(text: &str) -> StructureInterpretation {
    mmcif::parse_str(text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
}

/// The gap with the sequence that names the residue between.
fn gap() -> StructureInterpretation {
    let sequence = "SEQRES   1 A    4  ALA UNK UNK UNK\n";
    let read = read_pdb(&format!("{sequence}{TRPV1_GAP}END\n"));
    let places = read.structure().topology().residues();
    let places = places
        .map(|residue| residue.label_seq_id())
        .collect::<Vec<_>>();
    assert_eq!(places, [Some(1), Some(3), Some(4)]);
    read
}

/// An edit of a structure: the draft of its topology and the positions of
/// the draft's atoms, in nm.
struct Draft {
    editor: TopologyEditor,
    positions: Vec<Point3>,
}

impl Draft {
    fn of(structure: &Structure) -> Self {
        let (editor, positions) = placement::start(structure);
        Self { editor, positions }
    }

    fn finish(self, source: &Structure) -> (Structure, kekule_core::topology::EditMap) {
        placement::finish(source, self.editor, &self.positions).unwrap()
    }
}

/// The residue numbered `author`; a draft of `topology` numbers its
/// residues as it does.
fn residue(topology: &Topology, author: &str) -> ResidueIndex {
    let residues = topology.residues();
    residues
        .filter(|residue| residue.author_seq_id() == Some(author))
        .map(|residue| residue.index())
        .next()
        .unwrap()
}

/// The atoms of `residue` with their label names, else author names.
fn atoms(editor: &TopologyEditor, residue: ResidueIndex) -> Vec<(AtomIndex, String)> {
    editor
        .residue_atoms(residue)
        .into_iter()
        .map(|atom| {
            let name = editor
                .label_atom_name(atom)
                .or(editor.author_atom_name(atom));
            (atom, name.unwrap().to_owned())
        })
        .collect()
}

fn atom(editor: &TopologyEditor, residue: ResidueIndex, name: &str) -> AtomIndex {
    let mut atoms = atoms(editor, residue).into_iter();
    atoms.find(|(_, found)| found == name).unwrap().0
}

fn names(structure: &Structure) -> Vec<(String, Option<i32>, Option<String>)> {
    let residues = structure.topology().residues();
    residues
        .map(|residue| {
            (
                residue.name().to_owned(),
                residue.label_seq_id(),
                residue.author_seq_id().map(str::to_owned),
            )
        })
        .collect()
}

/// Adds the atoms of a cap, by name and position in Å, to `cap`, bonded in a
/// chain of single bonds but for `C=O`, the first atom to `anchor`, whose
/// hydrogens the reader fixed as those of a gap and which the cap completes.
fn fill_cap(draft: &mut Draft, cap: ResidueIndex, anchor: AtomIndex, atoms: &[(&str, [f64; 3])]) {
    let editor = &mut draft.editor;
    let inferred = editor.atom(anchor).unwrap().clone();
    let inferred = inferred.with_hydrogens(ImplicitHydrogens::Inferred);
    editor.replace_atom(anchor, inferred).unwrap();
    let mut first = None;
    for &(name, [x, y, z]) in atoms {
        let element = Element::from_symbol(&name[..1]).unwrap();
        let position = (Point3::new(x, y, z)).scaled(Length::from_angstrom(1.0).as_nm());
        let added = editor.add_atom(Atom::new(element)).unwrap();
        draft.positions.push(position);
        let order = if name == "O" {
            BondOrder::Double
        } else {
            BondOrder::Single
        };
        editor
            .add_bond(first.unwrap_or(anchor), added, order)
            .unwrap();
        first.get_or_insert(added);
        editor.set_atom_residue(added, Some(cap)).unwrap();
        editor.set_label_atom_name(added, Some(name)).unwrap();
        editor.set_author_atom_name(added, Some(name)).unwrap();
    }
}

/// The gap with an N-methyl cap after ALA 719 and an acetyl cap before
/// UNK 752, neither with a place in the sequence.
fn capped() -> (
    StructureInterpretation,
    Structure,
    kekule_io::provenance::StructureProvenance,
) {
    let source = gap();
    let mut draft = Draft::of(source.structure());
    let (left, right) = (
        residue(source.topology(), "719"),
        residue(source.topology(), "752"),
    );
    let amide = draft
        .editor
        .add_residue_after(left, "NME", None, Some("720".to_owned()), None)
        .unwrap();
    let acetyl = draft
        .editor
        .add_residue_before(right, "ACE", None, Some("751".to_owned()), None)
        .unwrap();
    let anchor = atom(&draft.editor, right, "N");
    fill_cap(
        &mut draft,
        acetyl,
        anchor,
        &[
            ("C", [-43.950, -1.123, 16.440]),
            ("O", [-44.360, -2.061, 17.130]),
            ("CH3", [-44.950, -0.181, 15.790]),
        ],
    );
    let anchor = atom(&draft.editor, left, "C");
    fill_cap(
        &mut draft,
        amide,
        anchor,
        &[
            ("N", [-47.730, 3.836, 9.910]),
            ("C", [-49.000, 4.200, 10.520]),
        ],
    );
    let (edited, correspondence) = draft.finish(source.structure());
    let provenance =
        source
            .provenance()
            .follow_edit(source.topology(), edited.topology(), &correspondence);
    (source, edited, provenance)
}

#[test]
fn inserted_residues_take_their_place_among_the_chains_residues_and_atoms() {
    let (_, edited, _) = capped();
    let order = names(&edited)
        .into_iter()
        .map(|(name, ..)| name)
        .collect::<Vec<_>>();
    assert_eq!(order, ["ALA", "NME", "ACE", "UNK", "UNK"]);
    // Atoms keep their order, and the added ones follow in the order added.
    let topology = edited.topology();
    let atoms = topology
        .atom_ids()
        .map(|atom| topology.residue_of(atom).unwrap().name().to_owned());
    let mut runs = atoms.collect::<Vec<_>>();
    runs.dedup();
    assert_eq!(runs, ["ALA", "UNK", "ACE", "NME"]);
}

#[test]
fn two_caps_at_a_one_residue_gap_write_and_read_back_in_both_formats() {
    let (_, edited, provenance) = capped();
    let provenance = std::slice::from_ref(&provenance);
    let bonds = edited.topology().bonds().len();

    let mut block = MmcifBlockSource::structure(&edited);
    block.entities = mmcif::MmcifEntities::Provenance(provenance);
    let (text, report) = mmcif::write([block], MmcifWriteOptions::default()).unwrap();
    assert!(report.omissions.is_empty(), "{:?}", report.omissions);
    let read = read_mmcif(&text);
    assert_eq!(read.structure().topology().bonds().len(), bonds, "{text}");
    let mut read = names(read.structure());
    read.sort_by_key(|(.., author)| author.clone());
    let place = |name: &str, place, author: &str| (name.to_owned(), place, Some(author.to_owned()));
    assert_eq!(
        read,
        [
            place("ALA", Some(1), "719"),
            place("NME", None, "720"),
            place("ACE", None, "751"),
            place("UNK", Some(3), "752"),
            place("UNK", Some(4), "753"),
        ]
    );

    let mut pdb_source = PdbSource::structure(&edited);
    pdb_source.provenance = Some(provenance);
    let (text, _) = pdb::write(pdb_source, PdbWriteOptions::default()).unwrap();
    let read = read_pdb(&text);
    assert_eq!(read.structure().topology().bonds().len(), bonds, "{text}");
    // The entry lists atoms in topology order, the caps' added atoms last.
    let authors = names(read.structure()).into_iter();
    assert_eq!(
        authors
            .filter_map(|(.., author)| author)
            .collect::<Vec<_>>(),
        ["719", "752", "753", "751", "720"]
    );
}

/// `edited` with its atoms in hierarchy order, and its provenance.
fn in_hierarchy_order(
    edited: &Structure,
    provenance: &kekule_io::provenance::StructureProvenance,
) -> (Structure, kekule_io::provenance::StructureProvenance) {
    let (topology, map) = edited.topology().in_hierarchy_order();
    let ordered = edited.edited(topology, &map, &[]).unwrap();
    let provenance = provenance.follow_edit(edited.topology(), ordered.topology(), &map);
    (ordered, provenance)
}

#[test]
fn a_residue_inserted_into_a_gap_reads_back_in_chain_order_in_hierarchy_order() {
    let source = gap();
    let mut draft = Draft::of(source.structure());
    let left = residue(source.topology(), "719");
    let filled = draft
        .editor
        .add_residue_after(left, "UNK", Some(2), Some("720".to_owned()), None)
        .unwrap();
    let anchor = atom(&draft.editor, left, "C");
    fill_cap(&mut draft, filled, anchor, &[("N", [-46.0, 2.6, 11.4])]);
    let (edited, correspondence) = draft.finish(source.structure());
    let provenance =
        source
            .provenance()
            .follow_edit(source.topology(), edited.topology(), &correspondence);
    let authors = |structure: &Structure| {
        names(structure)
            .into_iter()
            .map(|(name, _, author)| (name, author.unwrap()))
            .collect::<Vec<_>>()
    };
    let in_chain_order = [
        ("ALA", "719"),
        ("UNK", "720"),
        ("UNK", "752"),
        ("UNK", "753"),
    ]
    .map(|(name, author)| (name.to_owned(), author.to_owned()));
    assert_eq!(authors(&edited), in_chain_order);
    // The added atom is the last, so atom order puts its residue last.
    let last = edited.topology().atom_ids().last().unwrap();
    let residue_of = |structure: &Structure, atom| {
        let residue = structure.topology().residue_of(atom).unwrap();
        residue.author_seq_id().unwrap().to_owned()
    };
    assert_eq!(residue_of(&edited, last), "720");

    let (ordered, provenance) = in_hierarchy_order(&edited, &provenance);
    assert_eq!(authors(&ordered), in_chain_order);
    let topology = ordered.topology();
    let runs = topology.atom_ids().map(|atom| residue_of(&ordered, atom));
    let mut runs = runs.collect::<Vec<_>>();
    runs.dedup();
    assert_eq!(runs, ["719", "720", "752", "753"]);
    assert_eq!(topology.bonds().len(), edited.topology().bonds().len());

    let mut pdb_source = PdbSource::structure(&ordered);
    pdb_source.provenance = Some(std::slice::from_ref(&provenance));
    let (text, _) = pdb::write(pdb_source, PdbWriteOptions::default()).unwrap();
    let read = read_pdb(&text);
    // The sequence leaves no residue out, so the entry states no places.
    assert_eq!(authors(read.structure()), in_chain_order, "{text}");
    assert_eq!(
        read.structure().topology().bonds().len(),
        topology.bonds().len()
    );
}

#[test]
fn a_residue_whose_atoms_another_residue_interleaves_fails_in_pdb_until_ordered() {
    let source = gap();
    let mut draft = Draft::of(source.structure());
    let first = residue(source.topology(), "719");
    let anchor = atom(&draft.editor, first, "CB");
    // An atom added to the first residue follows the other residues' atoms.
    fill_cap(&mut draft, first, anchor, &[("CG", [-45.0, 5.0, 8.0])]);
    let (edited, correspondence) = draft.finish(source.structure());
    let provenance =
        source
            .provenance()
            .follow_edit(source.topology(), edited.topology(), &correspondence);
    let added = edited.topology().atom_ids().last().unwrap();

    let mut pdb_source = PdbSource::structure(&edited);
    pdb_source.provenance = Some(std::slice::from_ref(&provenance));
    let error = pdb::write(pdb_source, PdbWriteOptions::default()).unwrap_err();
    assert_eq!(
        error.format_detail::<pdb::PdbWriteErrorKind>(),
        Some(&pdb::PdbWriteErrorKind::NonContiguousResidue { atom: added }),
        "{error}"
    );
    assert!(
        error
            .to_string()
            .contains(&format!("Atom {} resumes its residue after atoms of another residue. Order the atoms by residue first.", added.index())),
        "{error}"
    );

    let (ordered, provenance) = in_hierarchy_order(&edited, &provenance);
    // `CG` is no atom of the alanine template, so readers do not fix the
    // count of its carbonyl carbon.
    let mut pdb_source2 = PdbSource::structure(&ordered);
    pdb_source2.provenance = Some(std::slice::from_ref(&provenance));
    let (text, _) = pdb::write(
        pdb_source2,
        PdbWriteOptions {
            implicit_hydrogens: UnrepresentablePolicy::Omit,
            ..PdbWriteOptions::default()
        },
    )
    .unwrap();
    let read = read_pdb(&text);
    let topology = read.structure().topology();
    assert_eq!(topology.atom_count(), edited.topology().atom_count());
    assert_eq!(topology.bonds().len(), edited.topology().bonds().len());
    let names = topology.residues().map(|residue| residue.atoms().len());
    assert_eq!(names.collect::<Vec<_>>(), [6, 5, 5], "{text}");
}

#[test]
fn an_inserted_residue_keeps_its_place_when_its_neighbour_is_deleted() {
    let source = gap();
    let topology = source.topology();
    let mut draft = Draft::of(source.structure());
    let last = residue(topology, "753");
    let before = draft
        .editor
        .add_residue_before(last, "GLY", None, None, None)
        .unwrap();
    let anchor = atom(&draft.editor, last, "CB");
    fill_cap(&mut draft, before, anchor, &[("CA", [-36.0, -1.0, 15.0])]);
    let first = draft
        .editor
        .add_residue_before(residue(topology, "719"), "SER", None, None, None)
        .unwrap();
    let anchor = atom(&draft.editor, residue(topology, "719"), "CB");
    fill_cap(&mut draft, first, anchor, &[("CA", [-45.0, 5.0, 8.0])]);
    for (atom, _) in atoms(&draft.editor, residue(topology, "752")) {
        draft.editor.delete_atom(atom).unwrap();
    }
    let (edited, _) = draft.finish(source.structure());
    let order = names(&edited).into_iter().map(|(name, ..)| name);
    assert_eq!(order.collect::<Vec<_>>(), ["SER", "ALA", "GLY", "UNK"]);
}

/// `source` with its first residue `author` renamed to methionine, its selenium a sulfur
/// `SD`, as published with its provenance.
fn methionine(
    source: &StructureInterpretation,
    author: &str,
) -> (Structure, kekule_io::provenance::StructureProvenance) {
    let mut editor = source.topology().edit();
    let id = residue(source.topology(), author);
    let selenium = atom(&editor, id, "SE");
    let sulfur = Element::from_symbol("S").unwrap();
    editor.atom_mut(selenium).unwrap().set_element(sulfur);
    editor.set_label_atom_name(selenium, Some("SD")).unwrap();
    editor.set_author_atom_name(selenium, Some("SD")).unwrap();
    editor.set_residue_name(id, "MET").unwrap();
    let (topology, correspondence) = editor.finish().unwrap();
    let edited = source
        .structure()
        .edited(topology, &correspondence, &[])
        .unwrap();
    let provenance =
        source
            .provenance()
            .follow_edit(source.topology(), edited.topology(), &correspondence);
    (edited, provenance)
}

#[test]
fn a_renamed_residue_changes_its_labels_and_its_monomer() {
    let source = read_mmcif(EMA);
    let (edited, provenance) = methionine(&source, "78");
    let topology = edited.topology();
    let renamed = topology
        .residues()
        .find(|residue| residue.author_seq_id() == Some("78"))
        .unwrap();
    assert_eq!(
        (
            renamed.name(),
            renamed.label_comp_id(),
            renamed.author_comp_id()
        ),
        ("MET", Some("MET"), Some("MET"))
    );
    let number = renamed.label_seq_id().unwrap();

    let before = &source.provenance().polymer_entities()[0];
    let after = &provenance.polymer_entities()[0];
    for (old, new) in before.monomers().iter().zip(after.monomers()) {
        let expected = if old.number() == number {
            "MET"
        } else {
            old.component_id()
        };
        assert_eq!(new.component_id(), expected);
        assert!(new.alternatives().is_empty());
    }
    // Both components have the letter `M`.
    assert_eq!(after.sequence(), before.sequence());
    assert_eq!(after.sequence_source(), SequenceSource::Stated);
    let place = after
        .monomers()
        .iter()
        .position(|monomer| monomer.number() == number);
    let instance = &after.instances()[0];
    assert_eq!(instance.chain(), Some(renamed.chain().index()));
    assert_eq!(
        instance.positions()[place.unwrap()].residue(),
        Some(renamed.index())
    );

    let mut block = MmcifBlockSource::structure(&edited);
    block.entities = mmcif::MmcifEntities::Provenance(std::slice::from_ref(&provenance));
    let (text, _) = mmcif::write(
        [block],
        MmcifWriteOptions {
            implicit_hydrogens: UnrepresentablePolicy::Omit,
            chemistry: UnrepresentablePolicy::Omit,
            ..MmcifWriteOptions::default()
        },
    )
    .unwrap();
    let read = read_mmcif(&text);
    let monomer = &read.provenance().polymer_entities()[0].monomers()[place.unwrap()];
    assert_eq!((monomer.number(), monomer.component_id()), (number, "MET"));
}

#[test]
fn a_monomer_renamed_in_one_of_two_chains_keeps_the_other_as_an_alternative() {
    let source = read_mmcif(COPIES);
    let (edited, followed) = methionine(&source, "431");
    let monomer = &followed.polymer_entities()[0].monomers()[1];
    assert_eq!(monomer.component_id(), "MET");
    assert_eq!(monomer.alternatives(), ["MSE"]);

    let mut block = MmcifBlockSource::structure(&edited);
    block.entities = mmcif::MmcifEntities::Provenance(std::slice::from_ref(&followed));
    let (written, _) = mmcif::write(
        [block],
        MmcifWriteOptions {
            implicit_hydrogens: UnrepresentablePolicy::Omit,
            chemistry: UnrepresentablePolicy::Omit,
            ..MmcifWriteOptions::default()
        },
    )
    .unwrap();
    let read = read_mmcif(&written);
    let mut monomers = read.provenance().polymer_entities()[0].monomers().iter();
    let monomer = monomers.find(|monomer| monomer.number() == 15).unwrap();
    assert_eq!(monomer.component_id(), "MET");
    assert_eq!(monomer.alternatives(), ["MSE"]);
}
