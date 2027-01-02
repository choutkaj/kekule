//! Residues that an edit adds at positions of a polymer sequence the source
//! does not observe, in the provenance that follows the edit, and a
//! structure joined with its provenance again.
//!
//! The entries are deposited ones (see `fixtures/mmcif/provenance.toml`):
//! staphylococcal nuclease 2OXP, whose model lacks Lys 45 to Gly 50 inside
//! chain A, adenylate kinase 1AKE, whose chains A and B are one entity, and
//! the selenomethionine 15 of the two chains of 3S6E, an excerpt.
//! An added residue is a backbone at a place the test picks: the sequence
//! mapping reads no coordinates.
use kekule_analysis::build::placement;
use kekule_core::diagnostics::EditErrorKind;
use kekule_core::math::Point3;
use kekule_core::molecule::{Atom, BondOrder, Element, ImplicitHydrogens};
use kekule_core::structure::Structure;
use kekule_core::topology::ResidueLabels;
use kekule_core::topology::{AtomIndex, ResidueIndex, Topology, TopologyEditor};
use kekule_core::units::Length;
use kekule_io::interpretation::StructureInterpretation;
use kekule_io::mmcif;
use kekule_io::provenance::{PolymerEntity, SourcedStructure, StructureProvenance};

const OXP: &str = include_str!("../../../kekule/tests/fixtures/mmcif/2OXP.cif");
const AKE: &str = include_str!("../../../kekule/tests/fixtures/mmcif/1AKE.cif");
use super::edited_residues::COPIES;

/// The residues the model of 2OXP lacks inside chain A, by label sequence
/// number.
const LOOP: [(i32, &str); 6] = [
    (45, "LYS"),
    (46, "HIS"),
    (47, "PRO"),
    (48, "LYS"),
    (49, "LYS"),
    (50, "GLY"),
];

fn read(text: &str) -> StructureInterpretation {
    mmcif::parse(text).unwrap().interpret().unwrap()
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
}

/// The residue of the chain labelled `chain` with label sequence number
/// `number`; a draft of `topology` numbers its residues as it does.
fn residue(topology: &Topology, chain: &str, number: i32) -> ResidueIndex {
    let mut residues = topology.residues();
    let found = residues.find(|residue| {
        residue.label_seq_id() == Some(number) && residue.chain().label_id() == chain
    });
    found.unwrap().index()
}

/// The atoms of `residue`.
fn atoms(editor: &TopologyEditor, residue: ResidueIndex) -> Vec<(AtomIndex, String)> {
    let atoms = editor.residue_atoms(residue).into_iter();
    atoms
        .map(|atom| {
            let name = editor.label_atom_name(atom).unwrap().to_owned();
            (atom, name)
        })
        .collect()
}

fn atom(editor: &TopologyEditor, residue: ResidueIndex, name: &str) -> AtomIndex {
    let mut atoms = atoms(editor, residue).into_iter();
    atoms.find(|(_, found)| found == name).unwrap().0
}

/// Lets `atom` take the hydrogens its bonds leave it, where the reader
/// fixed those of a chain end.
fn free_hydrogens(editor: &mut TopologyEditor, atom: AtomIndex) {
    editor
        .atom_mut(atom)
        .unwrap()
        .set_hydrogens(ImplicitHydrogens::Inferred);
}

/// A new residue after `previous` in its chain.
struct Added<'a> {
    previous: ResidueIndex,
    name: &'a str,
    label: Option<i32>,
    author: &'a str,
    insertion: Option<&'a str>,
    /// Where its `N` lies, in Å; the other atoms follow along x.
    place: [f64; 3],
}

/// Adds the residue with its backbone, `N`, `CA`, `C` and `O`, and returns
/// it with its `N` and `C`.
fn add_backbone(draft: &mut Draft, added: Added<'_>) -> (ResidueIndex, AtomIndex, AtomIndex) {
    let editor = &mut draft.editor;
    let residue = editor
        .add_residue_after(
            added.previous,
            ResidueLabels {
                label_seq_id: added.label,
                author_seq_id: Some(Into::into(added.author.to_owned())),
                insertion_code: added.insertion.map(str::to_owned).map(Into::into),
                ..ResidueLabels::new(added.name)
            },
        )
        .unwrap();
    let [x, y, z] = added.place;
    let mut backbone = Vec::<AtomIndex>::new();
    for (name, step) in ["N", "CA", "C", "O"].into_iter().zip(0..) {
        let element = Element::from_symbol(&name[..1]).unwrap();
        let position = Point3::new(x + 1.4 * f64::from(step), y, z);
        let position = position.scaled(Length::from_angstrom(1.0).as_nm());
        let atom = editor.add_atom(Atom::new(element)).unwrap();
        draft.positions.push(position);
        if let Some(&bonded) = backbone.last() {
            let order = if name == "O" {
                BondOrder::Double
            } else {
                BondOrder::Single
            };
            editor.add_bond(bonded, atom, order).unwrap();
        }
        backbone.push(atom);
        editor.set_atom_residue(atom, Some(residue)).unwrap();
        editor.set_label_atom_name(atom, Some(name)).unwrap();
        editor.set_author_atom_name(atom, Some(name)).unwrap();
    }
    (residue, backbone[0], backbone[2])
}

/// A residue of 2OXP's chain A after `previous`, numbered `number` by label
/// and author.
fn add_numbered(
    draft: &mut Draft,
    previous: ResidueIndex,
    name: &str,
    number: i32,
) -> ResidueIndex {
    let author = number.to_string();
    let added = Added {
        previous,
        name,
        label: Some(number),
        author: &author,
        insertion: None,
        place: [12.0 + f64::from(number - 45), 6.0, 16.0],
    };
    add_backbone(draft, added).0
}

/// Publishes the edit of `source` with the provenance that follows it.
fn publish(source: &StructureInterpretation, draft: Draft) -> (Structure, StructureProvenance) {
    let (edited, correspondence) =
        placement::finish(source.structure(), draft.editor, &draft.positions).unwrap();
    let provenance =
        source
            .provenance()
            .follow_edit(source.topology(), edited.topology(), &correspondence);
    (edited, provenance)
}

/// The residue at each position of the entity's instance `instance`.
fn placed(entity: &PolymerEntity, instance: usize) -> Vec<Option<ResidueIndex>> {
    let positions = entity.instances()[instance].positions().iter();
    positions.map(|position| position.residue()).collect()
}

fn observed(entity: &PolymerEntity, instance: usize) -> usize {
    placed(entity, instance).into_iter().flatten().count()
}

/// The residue of the chain labelled `chain` with label sequence number
/// `number` that is `occurrence` further ones along the chain.
fn numbered(topology: &Topology, chain: &str, number: i32, occurrence: usize) -> ResidueIndex {
    let residues = topology.residues().filter(|residue| {
        residue.label_seq_id() == Some(number) && residue.chain().label_id() == chain
    });
    residues
        .map(|residue| residue.index())
        .nth(occurrence)
        .unwrap()
}

/// The place of the monomer numbered `number` among the entity's monomers.
fn place(entity: &PolymerEntity, number: i32) -> usize {
    let mut monomers = entity.monomers().iter();
    monomers
        .position(|monomer| monomer.number() == number)
        .unwrap()
}

/// 2OXP with the six residues of its gap built and bonded into chain A.
fn built() -> (StructureInterpretation, Structure, StructureProvenance) {
    let source = read(OXP);
    let mut draft = Draft::of(source.structure());
    let mut previous = residue(source.topology(), "A", 44);
    let mut carbonyl = atom(&draft.editor, previous, "C");
    free_hydrogens(&mut draft.editor, carbonyl);
    for (number, name) in LOOP {
        let author = number.to_string();
        let added = Added {
            previous,
            name,
            label: Some(number),
            author: &author,
            insertion: None,
            place: [12.0 + f64::from(number - 45), 6.0, 16.0],
        };
        let (added, nitrogen, carbon) = add_backbone(&mut draft, added);
        draft
            .editor
            .add_bond(carbonyl, nitrogen, BondOrder::Single)
            .unwrap();
        (previous, carbonyl) = (added, carbon);
    }
    let nitrogen = atom(&draft.editor, residue(source.topology(), "A", 51), "N");
    free_hydrogens(&mut draft.editor, nitrogen);
    draft
        .editor
        .add_bond(carbonyl, nitrogen, BondOrder::Single)
        .unwrap();
    let (edited, provenance) = publish(&source, draft);
    (source, edited, provenance)
}

#[test]
fn residues_built_into_a_gap_take_their_positions_in_the_sequence() {
    let (source, edited, followed) = built();
    let before = &source.provenance().polymer_entities()[0];
    assert_eq!(before.monomers().len(), 149);
    assert_eq!(observed(before, 0), 129);
    for (number, _) in LOOP {
        assert_eq!(placed(before, 0)[place(before, number)], None);
    }

    let after = &followed.polymer_entities()[0];
    assert_eq!(observed(after, 0), 135);
    let topology = edited.topology();
    let instance = &after.instances()[0];
    for (number, name) in LOOP {
        let built = numbered(topology, "A", number, 0);
        assert_eq!(topology.residue(built).unwrap().name(), name);
        let position = &instance.positions()[place(after, number)];
        assert_eq!(position.residue(), Some(built));
        // The entry numbers its unobserved residues too.
        assert_eq!(position.author_seq_id(), Some(number.to_string().as_str()));
    }
    // Every observed position is a residue of the chain with its number.
    let chain = topology.chain(instance.chain().unwrap()).unwrap();
    assert_eq!(chain.label_id(), "A");
    for (monomer, position) in after.monomers().iter().zip(instance.positions()) {
        if let Some(residue) = position.residue() {
            let residue = topology.residue(residue).unwrap();
            assert_eq!(residue.chain().index(), chain.index());
            assert_eq!(residue.label_seq_id(), Some(monomer.number()));
        }
    }
    // The built residues are the chain's, in its order, and one molecule
    // with it.
    let numbers = chain.residues().map(|residue| residue.label_seq_id());
    assert_eq!(
        numbers.collect::<Vec<_>>(),
        (7..=141).map(Some).collect::<Vec<_>>()
    );

    // What the sequence states of the entity is as the source states it.
    assert_eq!(after.monomers(), before.monomers());
    assert_eq!(after.sequence(), before.sequence());
    assert_eq!(after.sequence_source(), before.sequence_source());
    // The rest of the provenance follows as it did.
    let provenance = source.provenance();
    assert!(followed.crystal().is_some());
    assert_eq!(followed.crystal(), provenance.crystal());
    assert_eq!(
        followed.coordination().len(),
        provenance.coordination().len()
    );
    assert_eq!(
        followed.symmetry_links().len(),
        provenance.symmetry_links().len()
    );
    assert_eq!(followed.assemblies(), provenance.assemblies());
    // Added atoms have no source identity.
    let sourced = |provenance: &StructureProvenance| provenance.atoms().iter().flatten().count();
    assert_eq!(sourced(&followed), sourced(provenance));
    assert_eq!(edited.atom_count(), source.structure().atom_count() + 24);

    // A second edit that changes nothing keeps the built residues.
    let (again, correspondence) = edited.topology().edit().finish().unwrap();
    let again = followed.follow_edit(edited.topology(), &again, &correspondence);
    assert_eq!(again.polymer_entities(), followed.polymer_entities());
}

#[test]
fn a_residue_of_another_name_or_without_the_positions_number_fills_no_position() {
    let source = read(OXP);
    let mut draft = Draft::of(source.structure());
    let previous = residue(source.topology(), "A", 44);
    // An alanine where the sequence has Lys 45.
    let alanine = add_numbered(&mut draft, previous, "ALA", 45);
    // His 46 with an insertion code the entry does not give the position.
    let inserted = Added {
        previous: alanine,
        name: "HIS",
        label: Some(46),
        author: "46",
        insertion: Some("A"),
        place: [13.0, 8.0, 16.0],
    };
    let (inserted, ..) = add_backbone(&mut draft, inserted);
    // Pro 47 by its author number alone.
    let unnumbered = Added {
        previous: inserted,
        name: "PRO",
        label: None,
        author: "47",
        insertion: None,
        place: [14.0, 8.0, 16.0],
    };
    let (unnumbered, ..) = add_backbone(&mut draft, unnumbered);
    add_numbered(&mut draft, unnumbered, "LYS", 48);
    let (edited, followed) = publish(&source, draft);

    let entity = &followed.polymer_entities()[0];
    let positions = placed(entity, 0);
    for number in [45, 46, 47, 49, 50] {
        assert_eq!(positions[place(entity, number)], None, "{number}");
    }
    assert_eq!(
        positions[place(entity, 48)],
        Some(numbered(edited.topology(), "A", 48, 0))
    );
    assert_eq!(observed(entity, 0), 130);
    assert_eq!(
        entity.monomers(),
        source.provenance().polymer_entities()[0].monomers()
    );
}

#[test]
fn the_first_of_two_added_residues_of_one_number_fills_its_position() {
    let source = read(OXP);
    let mut draft = Draft::of(source.structure());
    let previous = residue(source.topology(), "A", 44);
    // The second call puts its residue before the first one's in the chain.
    add_numbered(&mut draft, previous, "LYS", 45);
    add_numbered(&mut draft, previous, "LYS", 45);
    let (edited, followed) = publish(&source, draft);

    let topology = edited.topology();
    let (first, second) = (
        numbered(topology, "A", 45, 0),
        numbered(topology, "A", 45, 1),
    );
    let chain = topology.residue(first).unwrap().chain();
    let order = chain.residues().map(|residue| residue.index());
    let order = order
        .filter(|id| [first, second].contains(id))
        .collect::<Vec<_>>();
    assert_eq!(order, [first, second]);
    let entity = &followed.polymer_entities()[0];
    let positions = placed(entity, 0);
    assert_eq!(positions[place(entity, 45)], Some(first));
    assert!(!positions.contains(&Some(second)));
    assert_eq!(observed(entity, 0), 130);
}

#[test]
fn a_deleted_residue_leaves_its_position_unobserved_until_another_replaces_it() {
    let source = read(OXP);
    let threonine = residue(source.topology(), "A", 44);
    let delete = |draft: &mut Draft| {
        let deleted = atoms(&draft.editor, threonine).into_iter();
        let deleted = deleted.map(|(atom, _)| atom).collect::<Vec<_>>();
        draft.editor.remove_atoms(deleted).unwrap();
    };

    let mut draft = Draft::of(source.structure());
    delete(&mut draft);
    let (_, followed) = publish(&source, draft);
    let entity = &followed.polymer_entities()[0];
    assert_eq!(placed(entity, 0)[place(entity, 44)], None);
    assert_eq!(observed(entity, 0), 128);

    let mut draft = Draft::of(source.structure());
    delete(&mut draft);
    let previous = residue(source.topology(), "A", 43);
    add_numbered(&mut draft, previous, "THR", 44);
    let (edited, followed) = publish(&source, draft);
    let entity = &followed.polymer_entities()[0];
    assert_eq!(
        placed(entity, 0)[place(entity, 44)],
        Some(numbered(edited.topology(), "A", 44, 0))
    );
    assert_eq!(observed(entity, 0), 129);
}

/// 1AKE with a methionine of chain A renamed to selenomethionine, its sulfur
/// a selenium `SE`, and the same residue of chain B deleted and built again
/// as residues of the names `rebuilt`, in that order along the chain; with
/// the label sequence number of them all.
fn selenomethionine(rebuilt: &[&str]) -> (Structure, StructureProvenance, i32) {
    let source = read(AKE);
    let mut residues = source.topology().residues();
    let methionine = residues
        .find(|residue| residue.name() == "MET" && residue.label_seq_id() > Some(1))
        .unwrap();
    let number = methionine.label_seq_id().unwrap();
    let entity = &source.provenance().polymer_entities()[0];
    assert_eq!(entity.instances().len(), 2);
    assert_eq!(
        entity.monomers()[place(entity, number)].component_id(),
        "MET"
    );

    let mut draft = Draft::of(source.structure());
    let editor = &mut draft.editor;
    let renamed = residue(source.topology(), "A", number);
    let sulfur = atom(editor, renamed, "SD");
    let selenium = Element::from_symbol("Se").unwrap();
    editor.atom_mut(sulfur).unwrap().set_element(selenium);
    editor.set_label_atom_name(sulfur, Some("SE")).unwrap();
    editor.set_author_atom_name(sulfur, Some("SE")).unwrap();
    editor.set_residue_name(renamed, "MSE").unwrap();

    let other = residue(source.topology(), "B", number);
    let author = source.topology().residue(other).unwrap();
    let author = author.author_seq_id().unwrap().to_owned();
    let nitrogen = draft.positions[atom(editor, other, "N").index()];
    let nitrogen = nitrogen.scaled(Length::from_nm(1.0).as_angstrom());
    let deleted = atoms(editor, other).into_iter().map(|(atom, _)| atom);
    let deleted = deleted.collect::<Vec<_>>();
    editor.remove_atoms(deleted).unwrap();
    let mut previous = residue(source.topology(), "B", number - 1);
    for (name, shift) in rebuilt.iter().zip(0..) {
        let added = Added {
            previous,
            name,
            label: Some(number),
            author: &author,
            insertion: None,
            place: [nitrogen.x, nitrogen.y + 3.0 * f64::from(shift), nitrogen.z],
        };
        (previous, ..) = add_backbone(&mut draft, added);
    }
    let (edited, followed) = publish(&source, draft);
    (edited, followed, number)
}

#[test]
fn a_residue_added_under_the_name_an_edit_gives_its_monomer_fills_its_position() {
    let (edited, followed, number) = selenomethionine(&["MSE"]);
    let entity = &followed.polymer_entities()[0];
    let monomer = &entity.monomers()[place(entity, number)];
    assert_eq!(monomer.component_id(), "MSE");
    assert!(monomer.alternatives().is_empty());
    let topology = edited.topology();
    for (instance, chain) in ["A", "B"].into_iter().enumerate() {
        let residue = numbered(topology, chain, number, 0);
        assert_eq!(topology.residue(residue).unwrap().name(), "MSE");
        assert_eq!(
            placed(entity, instance)[place(entity, number)],
            Some(residue),
            "{chain}"
        );
    }
}

#[test]
fn a_residue_added_under_the_sources_name_keeps_it_beside_a_renamed_monomer() {
    let (edited, followed, number) = selenomethionine(&["MET"]);
    let entity = &followed.polymer_entities()[0];
    let monomer = &entity.monomers()[place(entity, number)];
    assert_eq!(monomer.component_id(), "MSE");
    assert_eq!(monomer.alternatives(), ["MET"]);
    let topology = edited.topology();
    for (instance, (chain, name)) in [("A", "MSE"), ("B", "MET")].into_iter().enumerate() {
        let residue = numbered(topology, chain, number, 0);
        assert_eq!(topology.residue(residue).unwrap().name(), name);
        assert_eq!(
            placed(entity, instance)[place(entity, number)],
            Some(residue),
            "{chain}"
        );
    }
}

#[test]
fn the_first_added_residue_fills_a_position_under_either_name_of_its_monomer() {
    // Chain B's residue built twice: under the name the edit gives chain
    // A's, then under the source's, and the other way round.
    for (rebuilt, alternatives) in [(["MSE", "MET"], &[][..]), (["MET", "MSE"], &["MET"][..])] {
        let (edited, followed, number) = selenomethionine(&rebuilt);
        let entity = &followed.polymer_entities()[0];
        let monomer = &entity.monomers()[place(entity, number)];
        assert_eq!(monomer.component_id(), "MSE");
        assert_eq!(monomer.alternatives(), alternatives, "{rebuilt:?}");
        let topology = edited.topology();
        let (first, second) = (
            numbered(topology, "B", number, 0),
            numbered(topology, "B", number, 1),
        );
        assert_eq!(topology.residue(first).unwrap().name(), rebuilt[0]);
        assert_eq!(topology.residue(second).unwrap().name(), rebuilt[1]);
        let positions = placed(entity, 1);
        assert_eq!(positions[place(entity, number)], Some(first), "{rebuilt:?}");
        assert!(!positions.contains(&Some(second)), "{rebuilt:?}");
    }
}

#[test]
fn a_chain_built_anew_stays_its_instances_chain() {
    let source = read(COPIES);
    let entity = &source.provenance().polymer_entities()[0];
    assert_eq!(entity.instances().len(), 2);
    assert_eq!([observed(entity, 0), observed(entity, 1)], [1, 1]);

    // Every atom of chain B, which is one residue, is deleted, and the
    // residue added again.
    let mut draft = Draft::of(source.structure());
    let old = residue(source.topology(), "B", 15);
    let added = Added {
        previous: old,
        name: "MSE",
        label: Some(15),
        author: "431",
        insertion: None,
        place: [4.1, 23.8, 14.3],
    };
    add_backbone(&mut draft, added);
    let deleted = atoms(&draft.editor, old).into_iter().map(|(atom, _)| atom);
    let deleted = deleted.collect::<Vec<_>>();
    draft.editor.remove_atoms(deleted).unwrap();
    let (edited, followed) = publish(&source, draft);

    let topology = edited.topology();
    let rebuilt = numbered(topology, "B", 15, 0);
    assert_eq!(topology.residue(rebuilt).unwrap().atom_indices().len(), 4);
    let entity = &followed.polymer_entities()[0];
    let instance = &entity.instances()[1];
    assert_eq!(
        instance.chain(),
        Some(topology.residue(rebuilt).unwrap().chain().index())
    );
    assert_eq!(placed(entity, 1)[place(entity, 15)], Some(rebuilt));
    assert_eq!([observed(entity, 0), observed(entity, 1)], [1, 1]);

    // A chain the edit removes leaves its instance without one.
    let mut draft = Draft::of(source.structure());
    let old = residue(source.topology(), "B", 15);
    let deleted = atoms(&draft.editor, old).into_iter().map(|(atom, _)| atom);
    let deleted = deleted.collect::<Vec<_>>();
    draft.editor.remove_atoms(deleted).unwrap();
    let (_, followed) = publish(&source, draft);
    let entity = &followed.polymer_entities()[0];
    assert_eq!(entity.instances()[1].chain(), None);
    assert_eq!([observed(entity, 0), observed(entity, 1)], [1, 0]);
}

#[test]
fn residues_added_to_an_appended_chain_take_their_positions_in_its_sequence() {
    let source = read(OXP);
    let target = read(AKE);
    let mut draft = Draft::of(target.structure());
    let append = draft.editor.append(source.topology()).unwrap();
    draft
        .positions
        .extend(source.structure().positions().values());
    // 1AKE has its own chain A, with residues 45 to 50.
    let chain = source.provenance().polymer_entities()[0].instances()[0].chain();
    let label = source.topology().chain(chain.unwrap()).unwrap().label_id();
    assert!(target
        .topology()
        .chains()
        .any(|taken| taken.label_id() == label));
    let appended = |number: i32| {
        let mut residues = source.topology().residues();
        let residue = residues.find(|residue| residue.label_seq_id() == Some(number));
        append.residue(residue.unwrap().index()).unwrap()
    };
    let mut previous = appended(44);
    for (number, name) in LOOP {
        previous = add_numbered(&mut draft, previous, name, number);
    }
    let (edited, correspondence) =
        placement::finish(target.structure(), draft.editor, &draft.positions).unwrap();
    let followed = source.provenance().follow_append(
        source.topology(),
        edited.topology(),
        &append,
        &correspondence,
    );

    let entity = &followed.polymer_entities()[0];
    assert_eq!(observed(entity, 0), 135);
    let topology = edited.topology();
    let chain = entity.instances()[0].chain().unwrap();
    for (number, name) in LOOP {
        let residue = placed(entity, 0)[place(entity, number)].unwrap();
        let residue = topology.residue(residue).unwrap();
        assert_eq!(
            (
                residue.name(),
                residue.label_seq_id(),
                residue.chain().index()
            ),
            (name, Some(number), chain)
        );
    }
    // The residues of 1AKE's chain A are no part of it.
    let own = numbered(topology, "A", 45, 0);
    assert_ne!(topology.residue(own).unwrap().chain().index(), chain);
    assert!(!placed(entity, 0).contains(&Some(own)));
}

#[test]
fn a_structure_and_its_provenance_join_again() {
    let read = read(OXP).into_sourced();
    let (structure, provenance) = read.clone().into_parts();
    assert_eq!(
        SourcedStructure::from_parts(structure, provenance),
        Ok(read)
    );

    let (_, edited, followed) = built();
    let joined = SourcedStructure::from_parts(edited.clone(), followed.clone()).unwrap();
    assert_eq!(joined.structure(), &edited);
    assert_eq!(joined.provenance(), &followed);
    assert_eq!(joined.into_parts(), (edited, followed));
}

#[test]
fn a_provenance_that_names_what_a_structure_lacks_does_not_join_it() {
    let source = read(OXP);
    let topology = source.topology();
    let provenance = source.provenance();

    // Without its last molecule, a water.
    let water = topology.molecules().last().unwrap();
    assert_eq!(water.class(), kekule_core::topology::MoleculeClass::Water);
    let fewer = edited(source.structure(), |editor| {
        editor
            .remove_atoms(water.atom_indices().iter().copied())
            .unwrap();
    });
    let error = SourcedStructure::from_parts(fewer, provenance.clone()).unwrap_err();
    assert_eq!(
        error.kind(),
        &EditErrorKind::MissingAtom(water.atom_indices()[0])
    );
    assert_eq!(
        error.to_string(),
        format!(
            "The provenance names {}. The structure has no such atom.",
            water.atom_indices()[0]
        )
    );

    // With every atom, and the residues of chain A alone, but for its last.
    let chain = provenance.polymer_entities()[0].instances()[0].chain();
    let chain = topology.chain(chain.unwrap()).unwrap();
    let last = chain.residues().last().unwrap().index();
    let kept = residue(topology, "A", 7);
    let kept = topology.residue(kept).unwrap().chain().index();
    let dropped = residue(topology, "A", 141);
    let shorter = edited(source.structure(), |editor| {
        for atom in topology.atom_indices() {
            let Some(residue) = topology.residue_of(atom) else {
                continue;
            };
            if residue.index() == dropped || residue.chain().index() != kept {
                editor.set_atom_residue(atom, None).unwrap();
            }
        }
    });
    assert_eq!(shorter.atom_count(), source.structure().atom_count());
    let error = SourcedStructure::from_parts(shorter, provenance.clone()).unwrap_err();
    assert_eq!(error.kind(), &EditErrorKind::MissingResidue(last));
    assert_eq!(
        error.to_string(),
        format!("The provenance names {last}. The structure has no such residue.")
    );

    // With every atom, and no chain.
    let bare = edited(source.structure(), |editor| {
        for atom in topology.atom_indices() {
            editor.set_atom_residue(atom, None).unwrap();
        }
    });
    assert_eq!(bare.atom_count(), source.structure().atom_count());
    let error = SourcedStructure::from_parts(bare, provenance.clone()).unwrap_err();
    assert_eq!(error.kind(), &EditErrorKind::MissingChain(chain.index()));
    assert_eq!(
        error.to_string(),
        format!(
            "The provenance names {}. The structure has no such chain.",
            chain.index()
        )
    );
}

/// `structure` with its topology edited by `edit`.
fn edited(structure: &Structure, edit: impl FnOnce(&mut TopologyEditor)) -> Structure {
    let mut editor = structure.topology().edit();
    edit(&mut editor);
    let (topology, map) = editor.finish().unwrap();
    structure.edited(topology, &map, &[]).unwrap()
}
