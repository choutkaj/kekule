//! Residues inserted, renamed, and capped in read structures, and what the
//! writers and readers make of them.
use kekule::diagnostics::UnrepresentablePolicy;
use kekule::macromolecular::{SequenceSource, StructureInterpretation};
use kekule::math::Point3;
use kekule::mmcif::{self, MmcifBlockSource, MmcifWriteOptions};
use kekule::molecule::{Atom, BondOrder, Element, ImplicitHydrogens};
use kekule::pdb::{self, PdbSource, PdbWriteOptions};
use kekule::structure::{Structure, StructureEditor};
use kekule::topology::edit::{EditAtomId, EditResidueId};
use kekule::topology::AtomSiteMetadata;
use kekule::units::{Quantity, ANGSTROM};

const EMA: &str = include_str!("../fixtures/mmcif/1EMA.cif");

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

fn residue(editor: &StructureEditor, author: &str) -> EditResidueId {
    let residues = editor.topology().residues();
    residues
        .filter(|(_, residue)| residue.author_seq_id() == Some(author))
        .map(|(id, _)| id)
        .next()
        .unwrap()
}

/// The atoms of `residue` with their label names, else author names.
fn atoms(editor: &StructureEditor, residue: EditResidueId) -> Vec<(EditAtomId, String)> {
    editor
        .topology()
        .atom_sites()
        .filter(|(_, site)| site.residue() == residue)
        .map(|(_, site)| {
            let metadata = site.metadata();
            let name = metadata.label_atom_id().or(metadata.auth_atom_id());
            (site.atom(), name.unwrap().to_owned())
        })
        .collect()
}

fn atom(editor: &StructureEditor, residue: EditResidueId, name: &str) -> EditAtomId {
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
fn fill_cap(
    editor: &mut StructureEditor,
    cap: EditResidueId,
    anchor: EditAtomId,
    atoms: &[(&str, [f64; 3])],
) {
    let inferred = editor.topology().atom(anchor).unwrap().clone();
    let inferred = inferred.with_hydrogens(ImplicitHydrogens::Inferred);
    editor.replace_atom(anchor, inferred).unwrap();
    let mut first = None;
    for &(name, [x, y, z]) in atoms {
        let element = Element::from_symbol(&name[..1]).unwrap();
        let position = Quantity::new(Point3::new(x, y, z), ANGSTROM);
        let added = editor.add_atom(Atom::new(element), position).unwrap();
        let order = if name == "O" {
            BondOrder::Double
        } else {
            BondOrder::Single
        };
        editor
            .add_bond(first.unwrap_or(anchor), added, order)
            .unwrap();
        first.get_or_insert(added);
        let metadata = AtomSiteMetadata::default()
            .with_label_atom_id(Some(name.to_owned()))
            .with_auth_atom_id(Some(name.to_owned()))
            .with_auth_asym_id(Some("A".to_owned()));
        editor.add_atom_site(cap, added, metadata).unwrap();
    }
}

/// The gap with an N-methyl cap after ALA 719 and an acetyl cap before
/// UNK 752, neither with a place in the sequence.
fn capped() -> (
    StructureInterpretation,
    Structure,
    kekule::macromolecular::StructureProvenance,
) {
    let source = gap();
    let mut editor = source.structure().to_editor();
    let (left, right) = (residue(&editor, "719"), residue(&editor, "752"));
    let amide = editor
        .add_residue_after(left, "NME", None, Some("720".to_owned()), None)
        .unwrap();
    let acetyl = editor
        .add_residue_before(right, "ACE", None, Some("751".to_owned()), None)
        .unwrap();
    let anchor = atom(&editor, right, "N");
    fill_cap(
        &mut editor,
        acetyl,
        anchor,
        &[
            ("C", [-43.950, -1.123, 16.440]),
            ("O", [-44.360, -2.061, 17.130]),
            ("CH3", [-44.950, -0.181, 15.790]),
        ],
    );
    let anchor = atom(&editor, left, "C");
    fill_cap(
        &mut editor,
        amide,
        anchor,
        &[
            ("N", [-47.730, 3.836, 9.910]),
            ("C", [-49.000, 4.200, 10.520]),
        ],
    );
    let (edited, correspondence) = editor.finish_with_correspondence().unwrap();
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
    let topology = edited.topology();
    let atoms = topology.atoms().map(|atom| {
        let site = atom.atom_site().unwrap();
        site.residue().name().to_owned()
    });
    let mut runs = atoms.collect::<Vec<_>>();
    runs.dedup();
    assert_eq!(runs, ["ALA", "NME", "ACE", "UNK"]);
}

#[test]
fn two_caps_at_a_one_residue_gap_write_and_read_back_in_both_formats() {
    let (_, edited, provenance) = capped();
    let provenance = std::slice::from_ref(&provenance);
    let bonds = edited.topology().bonds().len();

    let (text, report) = mmcif::write(
        [MmcifBlockSource::structure(&edited).with_provenance(provenance)],
        MmcifWriteOptions::default(),
    )
    .unwrap();
    assert!(report.omissions().is_empty(), "{:?}", report.omissions());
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

    let (text, _) = pdb::write(
        PdbSource::structure(&edited).with_provenance(provenance),
        PdbWriteOptions::default(),
    )
    .unwrap();
    let read = read_pdb(&text);
    assert_eq!(read.structure().topology().bonds().len(), bonds, "{text}");
    let authors = names(read.structure()).into_iter();
    assert_eq!(
        authors
            .filter_map(|(.., author)| author)
            .collect::<Vec<_>>(),
        ["719", "720", "751", "752", "753"]
    );
}

#[test]
fn an_inserted_residue_keeps_its_place_when_its_neighbour_is_deleted() {
    let source = gap();
    let mut editor = source.structure().to_editor();
    let last = residue(&editor, "753");
    let before = editor
        .add_residue_before(last, "GLY", None, None, None)
        .unwrap();
    let anchor = atom(&editor, last, "CB");
    fill_cap(&mut editor, before, anchor, &[("CA", [-36.0, -1.0, 15.0])]);
    let first = editor
        .add_residue_before(residue(&editor, "719"), "SER", None, None, None)
        .unwrap();
    let anchor = atom(&editor, residue(&editor, "719"), "CB");
    fill_cap(&mut editor, first, anchor, &[("CA", [-45.0, 5.0, 8.0])]);
    for (atom, _) in atoms(&editor, residue(&editor, "752")) {
        editor.delete_atom(atom).unwrap();
    }
    let edited = editor.finish().unwrap();
    let order = names(&edited).into_iter().map(|(name, ..)| name);
    assert_eq!(order.collect::<Vec<_>>(), ["SER", "ALA", "GLY", "UNK"]);
}

/// 1EMA with residue `author` renamed to methionine, its selenium a sulfur
/// `SD`, as published with its provenance.
fn methionine(
    source: &StructureInterpretation,
    author: &str,
) -> (Structure, kekule::macromolecular::StructureProvenance) {
    let mut editor = source.structure().to_editor();
    let id = residue(&editor, author);
    let selenium = atom(&editor, id, "SE");
    let current = editor.topology().atom(selenium).unwrap().clone();
    let sulfur = current.with_element(Element::from_symbol("S").unwrap());
    editor.replace_atom(selenium, sulfur).unwrap();
    let site = editor
        .topology()
        .atom_site_for_atom(selenium)
        .unwrap()
        .unwrap();
    let metadata = editor
        .topology()
        .atom_site(site)
        .unwrap()
        .metadata()
        .clone();
    let metadata = metadata
        .with_label_atom_id(Some("SD".to_owned()))
        .with_auth_atom_id(Some("SD".to_owned()))
        .with_type_symbol(Some("S".to_owned()));
    editor.set_atom_site_metadata(site, metadata).unwrap();
    editor.set_residue_name(id, "MET").unwrap();
    let (edited, correspondence) = editor.finish_with_correspondence().unwrap();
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
    assert_eq!(instance.chain(), Some(renamed.chain().id()));
    assert_eq!(
        instance.positions()[place.unwrap()].residue(),
        Some(renamed.id())
    );

    let (text, _) = mmcif::write(
        [MmcifBlockSource::structure(&edited).with_provenance(std::slice::from_ref(&provenance))],
        MmcifWriteOptions::default()
            .with_implicit_hydrogens(UnrepresentablePolicy::Omit)
            .with_chemistry(UnrepresentablePolicy::Omit),
    )
    .unwrap();
    let read = read_mmcif(&text);
    let monomer = &read.provenance().polymer_entities()[0].monomers()[place.unwrap()];
    assert_eq!((monomer.number(), monomer.component_id()), (number, "MET"));
}

#[test]
fn a_monomer_renamed_in_one_of_two_chains_keeps_the_other_as_an_alternative() {
    // Two chains of one entity, each two atoms of a selenomethionine after a
    // glycine.
    let mut text = String::from(
        "data_copies\nloop_\n_entity.id\n_entity.type\n1 polymer\n\
         loop_\n_entity_poly_seq.entity_id\n_entity_poly_seq.num\n_entity_poly_seq.mon_id\n\
         1 1 GLY\n1 2 MSE\nloop_\n_atom_site.group_PDB\n_atom_site.id\n\
         _atom_site.type_symbol\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n\
         _atom_site.label_asym_id\n_atom_site.label_entity_id\n_atom_site.label_seq_id\n\
         _atom_site.auth_seq_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n",
    );
    let mut serial = 0;
    for (chain, y) in [("A", 0.0), ("B", 30.0)] {
        for (element, name, component, number, x) in [
            ("C", "CA", "GLY", 1, 0.0),
            ("C", "CA", "MSE", 2, 3.8),
            ("C", "CB", "MSE", 2, 5.3),
        ] {
            serial += 1;
            text += &format!(
                "ATOM {serial} {element} {name} {component} {chain} 1 {number} {number} {x} {y} 0\n"
            );
        }
    }
    let source = read_mmcif(&text);
    let mut editor = source.structure().to_editor();
    let first = residue(&editor, "2");
    editor.set_residue_name(first, "MET").unwrap();
    let (edited, correspondence) = editor.finish_with_correspondence().unwrap();
    let followed =
        source
            .provenance()
            .follow_edit(source.topology(), edited.topology(), &correspondence);
    let monomer = &followed.polymer_entities()[0].monomers()[1];
    assert_eq!(monomer.component_id(), "MET");
    assert_eq!(monomer.alternatives(), ["MSE"]);

    let (written, _) = mmcif::write(
        [MmcifBlockSource::structure(&edited).with_provenance(std::slice::from_ref(&followed))],
        MmcifWriteOptions::default().with_implicit_hydrogens(UnrepresentablePolicy::Omit),
    )
    .unwrap();
    let read = read_mmcif(&written);
    let monomer = &read.provenance().polymer_entities()[0].monomers()[1];
    assert_eq!(monomer.component_id(), "MET");
    assert_eq!(monomer.alternatives(), ["MSE"]);
}
