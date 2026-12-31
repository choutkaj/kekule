//! Structures edited after reading keep their hierarchy identifiers, atom
//! order, and connection records consistent for the writers.
use kekule_analysis::build::placement::{self, Placement};
use kekule_chem::hydrogens::AddHydrogensOptions;
use kekule_chem::perception::Perception;
use kekule_core::diagnostics::UnrepresentablePolicy;
use kekule_core::math::Point3;
use kekule_core::properties::{PropertyColumn, PropertyKey};
use kekule_core::structure::Structure;
use kekule_core::topology::{polymer, AtomIndex, TopologyEditor};
use kekule_core::units::Length;
use kekule_io::formats::StructureInterpretation;
use kekule_io::mmcif;
use kekule_io::pdb::{self, PdbSource, PdbWriteErrorKind, PdbWriteOptions};

/// A `HETATM` record of atom `name` of residue `residue` `sequence` of chain
/// `chain` at `x` Å.
fn hetatm(serial: usize, name: &str, residue: &str, chain: char, sequence: i32, x: f64) -> String {
    let element = name.trim_end_matches(char::is_numeric);
    let name = if element.len() == 2 {
        format!("{name:<4}")
    } else {
        format!(" {name:<3}")
    };
    format!(
        "HETATM{serial:>5} {name} {residue:>3} {chain}{sequence:>4}    {x:>8.3}{:>8.3}{:>8.3}  1.00 20.00          {element:>2}",
        0.0, 0.0
    )
}

fn entry(records: &[String]) -> String {
    let mut lines = records.to_vec();
    lines.push("END".to_owned());
    lines.join("\n") + "\n"
}

fn read(text: &str) -> StructureInterpretation {
    pdb::parse_str(text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
}

fn records<'a>(text: &'a str, name: &str) -> Vec<&'a str> {
    text.lines().filter(|line| line.starts_with(name)).collect()
}

fn atom(editor: &TopologyEditor, index: usize) -> AtomIndex {
    editor.atom_ids().nth(index).unwrap()
}

/// `structure` with hydrogens added to `atoms`, with the map from its atoms.
fn hydrogens_added(
    structure: &Structure,
    atoms: &[AtomIndex],
) -> (Structure, kekule_core::topology::EditMap) {
    let (mut editor, mut positions) = placement::start(structure);
    let added = Placement::new(&mut editor, &mut positions)
        .unwrap()
        .add_hydrogens(atoms.iter().copied(), AddHydrogensOptions::default())
        .unwrap();
    assert!(!added.added.is_empty());
    placement::finish(structure, editor, &positions).unwrap()
}

/// `structure` with its topology edited by `edit`, and the map of the edit.
fn edited(
    structure: &Structure,
    edit: impl FnOnce(&mut TopologyEditor),
) -> (Structure, kekule_core::topology::EditMap) {
    let mut editor = structure.topology().edit();
    edit(&mut editor);
    let (topology, map) = editor.finish().unwrap();
    (structure.edited(topology, &map, &[]).unwrap(), map)
}

fn omit_hydrogens() -> PdbWriteOptions {
    PdbWriteOptions {
        implicit_hydrogens: UnrepresentablePolicy::Omit,
        ..PdbWriteOptions::default()
    }
}

#[test]
fn added_hydrogens_join_their_residue_in_hierarchy_order() {
    let source = read(&entry(&[
        hetatm(1, "O", "HOH", 'A', 1, 0.0),
        hetatm(2, "O", "HOH", 'A', 2, 3.0),
    ]))
    .into_structure();
    let oxygen = atom(&source.topology().edit(), 0);
    let (edited, _) = hydrogens_added(&source, &[oxygen]);
    // The hydrogens follow the second water in atom order.
    let error = pdb::write(&edited, omit_hydrogens()).unwrap_err();
    assert!(
        matches!(
            error.format_detail::<PdbWriteErrorKind>(),
            Some(PdbWriteErrorKind::NonContiguousResidue { .. })
        ),
        "{error}"
    );
    let (ordered, map) = edited.topology().in_hierarchy_order();
    let edited = edited.edited(ordered, &map, &[]).unwrap();
    let (written, _) = pdb::write(&edited, omit_hydrogens()).unwrap();
    let residues = records(&written, "HETATM")
        .iter()
        .map(|line| line[22..26].trim().to_owned())
        .collect::<Vec<_>>();
    assert_eq!(residues, ["1", "1", "1", "2"]);
}

#[test]
fn a_renamed_chain_is_written_under_its_new_identifiers() {
    let source = read(&entry(&[hetatm(1, "O", "HOH", 'A', 1, 0.0)])).into_structure();
    let chain = source.topology().chains().next().unwrap().index();
    let (edited, _) = edited(&source, |editor| {
        editor
            .set_chain_identifiers(chain, "B", Some("B".to_owned()))
            .unwrap();
    });
    let first = edited.topology().atom_ids().next().unwrap();
    assert_eq!(
        edited.topology().chain_of(first).unwrap().author_id(),
        Some("B")
    );
    let (written, _) = pdb::write(&edited, omit_hydrogens()).unwrap();
    assert_eq!(&records(&written, "HETATM")[0][21..22], "B");
}

#[test]
fn a_site_moved_to_another_chain_takes_its_identifiers() {
    let source = read(&entry(&[
        hetatm(1, "NA", "NA", 'A', 1, 0.0),
        hetatm(2, "CL", "CL", 'B', 1, 5.0),
    ]))
    .into_structure();
    let (edited, _) = edited(&source, |editor| {
        let (sodium, chloride) = (atom(editor, 0), atom(editor, 1));
        let target = editor.atom_residue(chloride);
        editor.set_atom_residue(sodium, target).unwrap();
    });
    let topology = edited.topology();
    for atom in topology.atom_ids() {
        let chain = topology.chain_of(atom).unwrap();
        assert_eq!(chain.author_id(), Some("B"));
        assert_eq!(chain.label_id(), "B");
    }
}

/// Zinc ions 1 and 3 coordinate the waters 2 and 5; water 4 is free.
fn zinc_entry() -> String {
    let link = |zinc: i32, water: i32| {
        let gap = " ".repeat(15);
        format!("LINK        ZN    ZN A{zinc:>4} {gap} O   HOH A{water:>4}     1555   1555  2.10")
    };
    entry(&[
        link(1, 2),
        link(3, 5),
        hetatm(1, "ZN", "ZN", 'A', 1, 0.0),
        hetatm(2, "O", "HOH", 'A', 2, 2.1),
        hetatm(3, "ZN", "ZN", 'A', 3, 10.0),
        hetatm(4, "O", "HOH", 'A', 4, 20.0),
        hetatm(5, "O", "HOH", 'A', 5, 12.1),
    ])
}

#[test]
fn coordination_follows_its_atoms_through_edits() {
    let source = read(&zinc_entry());
    assert_eq!(source.provenance().coordination().len(), 2);
    let (edited, map) = edited(source.structure(), |editor| {
        let first = [atom(editor, 0), atom(editor, 1)];
        editor.delete_atoms(first).unwrap();
    });
    let followed = source
        .provenance()
        .follow_edit(source.topology(), edited.topology(), &map);
    let mut pdb_source = PdbSource::structure(&edited);
    pdb_source.provenance = Some(std::slice::from_ref(&followed));
    let (written, _) = pdb::write(pdb_source, omit_hydrogens()).unwrap();
    let links = records(&written, "LINK");
    assert_eq!(links.len(), 1, "{written}");
    assert_eq!(&links[0][22..26], "   3");
    assert_eq!(&links[0][52..56], "   5");
}

#[test]
fn appending_a_chain_under_a_taken_identifier_is_reported() {
    let water = read(&entry(&[hetatm(1, "O", "HOH", 'A', 1, 0.0)])).into_structure();
    let ion = read(&entry(&[
        hetatm(1, "NA", "NA", 'A', 1, 5.0),
        hetatm(2, "CL", "CL", 'C', 2, 9.0),
    ]))
    .into_structure();
    let mut editor = water.topology().edit();
    let appended = editor.append(ion.topology()).unwrap();
    let (topology, published) = editor.finish().unwrap();
    // The appended chain keeps the identifier the draft already has.
    let colliding = ion
        .topology()
        .chains()
        .filter(|chain| {
            let chain = published
                .chain(appended.chain(chain.index()).unwrap())
                .unwrap();
            let label = topology.chain(chain).unwrap().label_id();
            water
                .topology()
                .chains()
                .any(|taken| taken.label_id() == label)
        })
        .map(|chain| chain.index())
        .collect::<Vec<_>>();
    assert_eq!(colliding.len(), 1);
    let chain = ion.topology().chain(colliding[0]).unwrap();
    assert_eq!(chain.label_id(), "A");
}

fn two_waters() -> Structure {
    read(&entry(&[
        hetatm(1, "O", "HOH", 'A', 1, 0.0),
        hetatm(2, "O", "HOH", 'A', 2, 3.0),
    ]))
    .into_structure()
}

#[test]
fn a_column_in_editor_order_follows_its_atoms_through_publication() {
    let source = two_waters();
    let (mut editor, mut positions) = placement::start(&source);
    let oxygen = atom(&editor, 0);
    Placement::new(&mut editor, &mut positions)
        .unwrap()
        .add_hydrogens([oxygen], AddHydrogensOptions::default())
        .unwrap();
    let numbers = editor
        .atoms()
        .map(|(_, atom)| Some(i64::from(atom.element().atomic_number())))
        .collect::<Vec<_>>();
    let key = PropertyKey::new("element").unwrap();
    editor
        .properties_mut()
        .atoms_mut()
        .insert(key.clone(), PropertyColumn::Int(numbers))
        .unwrap();
    let (edited, _) = placement::finish(&source, editor, &positions).unwrap();
    let column = edited
        .topology()
        .properties()
        .atoms()
        .get(&key)
        .unwrap()
        .clone();
    let expected = edited
        .topology()
        .atoms()
        .map(|(_, atom)| Some(i64::from(atom.element().atomic_number())))
        .collect::<Vec<_>>();
    assert_eq!(column, PropertyColumn::Int(expected));
}

#[test]
fn positions_keep_handle_order_when_an_added_atom_joins_a_residue() {
    let source = two_waters();
    let (mut editor, mut positions) = placement::start(&source);
    let before = positions.clone();
    let oxygen = atom(&editor, 0);
    Placement::new(&mut editor, &mut positions)
        .unwrap()
        .add_hydrogens([oxygen], AddHydrogensOptions::default())
        .unwrap();
    let mut points = before.clone();
    points.extend([Point3::new(0.09, 0.0, 0.0), Point3::new(-0.02, 0.09, 0.0)]);
    assert_eq!(points.len(), positions.len());
    let second = atom(&editor, 1);
    let (edited, map) = placement::finish(&source, editor, &points).unwrap();
    let at = edited.position(map.atom(second).unwrap()).unwrap();
    assert_eq!(at, before[1]);
}

#[test]
fn a_followed_report_keeps_coordination_through_a_chain_rename() {
    let source = read(&zinc_entry());
    let chain = source.topology().chains().next().unwrap().index();
    let (edited, correspondence) = edited(source.structure(), |editor| {
        editor
            .set_chain_identifiers(chain, "B", Some("B".to_owned()))
            .unwrap();
    });
    let followed =
        source
            .provenance()
            .follow_edit(source.topology(), edited.topology(), &correspondence);
    let mut pdb_source = PdbSource::structure(&edited);
    pdb_source.provenance = Some(std::slice::from_ref(&followed));
    let (written, _) = pdb::write(pdb_source, omit_hydrogens()).unwrap();
    let links = records(&written, "LINK");
    assert_eq!(links.len(), 2, "{written}");
    assert!(links.iter().all(|link| &link[21..22] == "B"), "{written}");
}

/// A `HETATM` record of residue `sequence` with a blank chain and segment
/// `segment`.
fn segment_hetatm(
    serial: usize,
    name: &str,
    residue: &str,
    segment: &str,
    sequence: i32,
    x: f64,
) -> String {
    let record = hetatm(serial, name, residue, ' ', sequence, x);
    format!("{}{segment:<4}{}", &record[..72], &record[76..])
}

#[test]
fn coordination_in_segments_that_share_residue_numbers_is_written() {
    // Each segment holds zinc 1, coordinated by the oxygen of water 2.
    let source = read(&entry(&[
        segment_hetatm(1, "ZN", "ZN", "PROA", 1, 0.0),
        segment_hetatm(2, "O", "HOH", "PROA", 2, 2.1),
        segment_hetatm(3, "ZN", "ZN", "PROB", 1, 10.0),
        segment_hetatm(4, "O", "HOH", "PROB", 2, 12.1),
        "CONECT    1    2".to_owned(),
        "CONECT    3    4".to_owned(),
    ]));
    assert_eq!(source.provenance().coordination().len(), 2);
    let (written, report) = mmcif::write([&source], Default::default()).unwrap();
    assert!(report.omissions.is_empty(), "{:?}", report.omissions);
    assert_eq!(written.matches(" metalc ").count(), 2, "{written}");
}

#[test]
fn a_report_follows_its_structure_through_an_append() {
    let water = read(&entry(&[hetatm(1, "O", "HOH", 'W', 1, 30.0)])).into_structure();
    let zinc = read(&zinc_entry());
    let (mut editor, mut positions) = placement::start(&water);
    let appended = editor.append(zinc.topology()).unwrap();
    positions.extend(zinc.structure().positions().values());
    let (edited, published) = placement::finish(&water, editor, &positions).unwrap();
    let followed =
        zinc.provenance()
            .follow_append(zinc.topology(), edited.topology(), &appended, &published);
    let mut pdb_source = PdbSource::structure(&edited);
    pdb_source.provenance = Some(std::slice::from_ref(&followed));
    let (written, _) = pdb::write(pdb_source, omit_hydrogens()).unwrap();
    assert_eq!(records(&written, "LINK").len(), 2, "{written}");
}

/// An atom by author chain, component, author sequence number, and name.
type AtomKey = (String, String, String, String);

/// Each atom's element, formal charge, hydrogen count, and bonded atoms.
type AtomChemistry = (String, i8, Option<usize>, Vec<AtomKey>);

fn atom_key(structure: &Structure, atom: AtomIndex) -> AtomKey {
    let topology = structure.topology();
    let residue = topology.residue_of(atom).unwrap();
    let chain = residue.chain();
    (
        chain.author_id().unwrap_or(chain.label_id()).to_owned(),
        residue.name().to_owned(),
        residue.author_seq_id().unwrap_or_default().to_owned(),
        polymer::atom_name(topology, atom)
            .unwrap_or_default()
            .to_owned(),
    )
}

/// The chemistry of every atom by its key, without perception: inferred
/// hydrogen counts are unknown.
fn atom_chemistry(structure: &Structure) -> std::collections::BTreeMap<AtomKey, AtomChemistry> {
    let topology = structure.topology();
    let perception = Perception::empty(topology);
    topology
        .atoms()
        .map(|(index, atom)| {
            let mut neighbors = topology
                .neighbors(index)
                .unwrap()
                .map(|neighbor| atom_key(structure, neighbor))
                .collect::<Vec<_>>();
            neighbors.sort();
            (
                atom_key(structure, index),
                (
                    atom.element().symbol().to_owned(),
                    atom.formal_charge(),
                    perception.total_hydrogens(topology, index),
                    neighbors,
                ),
            )
        })
        .collect()
}

/// The keys of the atoms whose chemistry differs between `left` and `right`,
/// with both sides.
fn chemistry_changes(
    left: &Structure,
    right: &Structure,
) -> Vec<(AtomKey, Option<AtomChemistry>, Option<AtomChemistry>)> {
    let (left, right) = (atom_chemistry(left), atom_chemistry(right));
    left.keys()
        .chain(right.keys())
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .filter(|key| left.get(*key) != right.get(*key))
        .map(|key| (key.clone(), left.get(key).cloned(), right.get(key).cloned()))
        .collect()
}

fn pdb_fixture(text: &str) -> StructureInterpretation {
    pdb::parse_str(text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
}

/// A source with hydrogens added to every atom, and its provenance followed
/// through the edit.
fn with_hydrogens(
    source: &StructureInterpretation,
) -> (Structure, kekule_io::provenance::StructureProvenance) {
    let atoms = source.topology().atom_ids().collect::<Vec<_>>();
    let (edited, correspondence) = hydrogens_added(source.structure(), &atoms);
    let followed =
        source
            .provenance()
            .follow_edit(source.topology(), edited.topology(), &correspondence);
    (edited, followed)
}

fn reread(written: &str) -> StructureInterpretation {
    mmcif::parse_str(written, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
}

#[test]
fn followed_provenance_writes_mmcif_with_added_hydrogens() {
    // Rubredoxin's iron is coordinated by four cysteines; its waters have
    // no hydrogens.
    let (edited, followed) = with_hydrogens(&pdb_fixture(include_str!(
        "../../../kekule/tests/fixtures/pdb/1IRO.pdb"
    )));
    let mut block = mmcif::MmcifBlockSource::structure(&edited);
    block.entities = mmcif::MmcifEntities::Provenance(std::slice::from_ref(&followed));
    let (written, report) = mmcif::write([block], Default::default()).unwrap();
    assert!(report.omissions.is_empty(), "{:?}", report.omissions);
    assert_eq!(written.matches(" metalc ").count(), 4, "{written}");
    let reread = reread(&written);
    assert_eq!(reread.provenance().coordination().len(), 4);
    let changes = chemistry_changes(&edited, reread.structure());
    assert!(
        changes.is_empty(),
        "{:#?}",
        &changes[..changes.len().min(4)]
    );
}

#[test]
fn added_hydrogens_keep_their_bonds_through_mmcif() {
    // Added hydrogens take their templates' names, never one a template
    // places on another atom, as `H2` on a peptide's `N`.
    for text in [
        include_str!("../../../kekule/tests/fixtures/pdb/1IRO.pdb"),
        include_str!("../../../kekule/tests/fixtures/pdb/1AKE.pdb"),
    ] {
        let (edited, _) = with_hydrogens(&pdb_fixture(text));
        let (written, _) = mmcif::write([&edited], Default::default()).unwrap();
        let reread = reread(&written);
        let changes = chemistry_changes(&edited, reread.structure());
        assert!(
            changes.is_empty(),
            "{:#?}",
            &changes[..changes.len().min(4)]
        );
    }
}

#[test]
fn followed_provenance_writes_mmcif_with_a_molecule_added_outside_the_hierarchy() {
    let source = read(&zinc_entry());
    let (mut editor, mut positions) = placement::start(source.structure());
    editor
        .add_atom(
            kekule_core::molecule::Atom::new(
                kekule_core::molecule::Element::from_symbol("Na").unwrap(),
            )
            .with_formal_charge(1),
        )
        .unwrap();
    positions.push(Point3::origin());
    let (edited, correspondence) =
        placement::finish(source.structure(), editor, &positions).unwrap();
    let followed =
        source
            .provenance()
            .follow_edit(source.topology(), edited.topology(), &correspondence);
    let mut block = mmcif::MmcifBlockSource::structure(&edited);
    block.entities = mmcif::MmcifEntities::Provenance(std::slice::from_ref(&followed));
    let (written, _) = mmcif::write([block], Default::default()).unwrap();
    // The zincs keep their coordination; the sodium is an asym of its own.
    assert_eq!(written.matches(" metalc ").count(), 2, "{written}");
    let reread = mmcif::parse_str(&written, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap();
    assert_eq!(reread.provenance().coordination().len(), 2);
    assert_eq!(reread.structure().atom_count(), edited.atom_count());
    let chains = reread
        .structure()
        .topology()
        .chains()
        .map(|chain| chain.label_id().to_owned())
        .collect::<Vec<_>>();
    assert!(chains.last().unwrap().starts_with('M'), "{written}");
}

/// Reads back the block written from 1IRO with hydrogens whose second `HA`
/// is renamed `H2`, placed `between` its `CA` and the `N` the template bonds
/// an `H2` to, or left in place; returns its issues on `H2` and whether the
/// read changed any atom's chemistry.
/// The hydrogen and its bond count of an issue that says a hydrogen has
/// several bonds: `Hydrogen "H2" of <residue> has 2 bonds.`
fn hydrogen_with_several_bonds(message: &str) -> Option<(String, usize)> {
    let (atom_name, rest) = message.strip_prefix("Hydrogen \"")?.split_once('"')?;
    let (_, bonds) = rest.strip_suffix(" bonds.")?.rsplit_once(" has ")?;
    Some((atom_name.to_owned(), bonds.parse().ok()?))
}

/// The hydrogen and the atom its template bonds it to of an issue that says
/// the hydrogen lies beyond bonding distance of that atom.
fn hydrogen_beyond_template_bond(message: &str) -> Option<(String, String)> {
    let (atom_name, rest) = message.strip_prefix("Hydrogen \"")?.split_once('"')?;
    let (_, anchor) = rest.split_once(" lies beyond bonding distance of \"")?;
    let anchor = anchor.strip_suffix("\". The bond between them is left out.")?;
    Some((atom_name.to_owned(), anchor.to_owned()))
}

/// Gives `atom` the label and author name `name`.
fn rename(editor: &mut TopologyEditor, atom: AtomIndex, name: &str) {
    editor.set_label_atom_name(atom, Some(name)).unwrap();
    editor.set_author_atom_name(atom, Some(name)).unwrap();
}

fn reread_ha_as_h2(between: bool) -> (Vec<String>, bool) {
    let (edited, _) = with_hydrogens(&pdb_fixture(include_str!(
        "../../../kekule/tests/fixtures/pdb/1IRO.pdb"
    )));
    let (mut editor, mut positions) = placement::start(&edited);
    let (hydrogen, residue) = editor
        .atom_ids()
        .filter(|&atom| editor.author_atom_name(atom) == Some("HA"))
        .map(|atom| (atom, editor.atom_residue(atom)))
        .nth(1)
        .unwrap();
    rename(&mut editor, hydrogen, "H2");
    if between {
        let point = |editor: &TopologyEditor, name: &str| {
            let atom = editor
                .atom_ids()
                .find(|&atom| {
                    editor.atom_residue(atom) == residue
                        && editor.author_atom_name(atom) == Some(name)
                })
                .unwrap();
            positions[atom.index()].scaled(Length::from_nm(1.0).as_angstrom())
        };
        let (nitrogen, carbon, at) = (
            point(&editor, "N"),
            point(&editor, "CA"),
            point(&editor, "H2"),
        );
        // 1.0 Å from both: 0.68 Å off the middle of the N-CA bond, towards
        // where the hydrogen was.
        let middle = [
            (nitrogen.x + carbon.x) / 2.0,
            (nitrogen.y + carbon.y) / 2.0,
            (nitrogen.z + carbon.z) / 2.0,
        ];
        let axis = [
            carbon.x - nitrogen.x,
            carbon.y - nitrogen.y,
            carbon.z - nitrogen.z,
        ];
        let toward = [at.x - middle[0], at.y - middle[1], at.z - middle[2]];
        let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let along = dot(toward, axis) / dot(axis, axis);
        let off = [0, 1, 2].map(|index| toward[index] - along * axis[index]);
        let length = dot(off, off).sqrt();
        let half = dot(axis, axis).sqrt() / 2.0;
        let reach = (1.0 - half * half).sqrt();
        let moved = [0, 1, 2].map(|index| middle[index] + off[index] / length * reach);
        positions[hydrogen.index()] =
            (Point3::new(moved[0], moved[1], moved[2])).scaled(Length::from_angstrom(1.0).as_nm());
    }
    let (renamed, _) = placement::finish(&edited, editor, &positions).unwrap();
    let (written, _) = mmcif::write([&renamed], Default::default()).unwrap();
    let reread = reread(&written);
    let issues = reread
        .report()
        .issues
        .iter()
        .filter_map(|issue| {
            let message = issue.message();
            if let Some((atom_name, bonds)) = hydrogen_with_several_bonds(message) {
                Some(format!("{atom_name} has {bonds} bonds"))
            } else {
                hydrogen_beyond_template_bond(message).map(|(atom_name, anchor_name)| {
                    format!("{atom_name} is far from {anchor_name}")
                })
            }
        })
        .collect();
    let changed = !chemistry_changes(&renamed, reread.structure()).is_empty();
    (issues, changed)
}

#[test]
fn a_hydrogen_named_after_another_atom_reads_back_reported() {
    // An `HA` renamed `H2` keeps its bond to `CA`; the template bonds an
    // `H2` to `N`, 2.1 Å away, which is left out.
    assert_eq!(
        reread_ha_as_h2(false),
        (vec!["H2 is far from N".to_owned()], false)
    );
    // Within bonding distance of `N` as well, it takes both bonds.
    assert_eq!(
        reread_ha_as_h2(true),
        (vec!["H2 has 2 bonds".to_owned()], true)
    );
}

#[test]
fn added_hydrogens_on_a_residue_after_a_gap_write_without_a_report() {
    // KRas starts at residue 14, whose N has one fixed hydrogen for the gap
    // before it; an added hydrogen takes its place.
    let source = mmcif::parse_str(
        include_str!("../../../kekule/tests/fixtures/mmcif/6OIM.cif"),
        Default::default(),
    )
    .unwrap()
    .interpret(Default::default())
    .unwrap();
    let (edited, _) = with_hydrogens(&source);
    let (written, report) = mmcif::write([&edited], Default::default()).unwrap();
    assert!(report.omissions.is_empty(), "{:?}", report.omissions);
    let changes = chemistry_changes(&edited, reread(&written).structure());
    assert!(
        changes.is_empty(),
        "{:#?}",
        &changes[..changes.len().min(4)]
    );
}

#[test]
fn a_hydrogen_added_beside_one_under_an_older_name_takes_the_other_name() {
    // A leucine's CB carries `1HB`, the older name of `HB2`; the hydrogen
    // added beside it is `HB3`, so the two read back as two template atoms.
    let (edited, _) = with_hydrogens(&pdb_fixture(include_str!(
        "../../../kekule/tests/fixtures/pdb/1AKE.pdb"
    )));
    let (mut editor, mut positions) = placement::start(&edited);
    let leucine = |editor: &TopologyEditor, name: &str| {
        let residue = editor
            .atom_ids()
            .filter_map(|atom| editor.atom_residue(atom))
            .find(|&residue| editor.residue_name(residue) == Some("LEU"))
            .unwrap();
        editor
            .atom_ids()
            .find(|&atom| {
                editor.atom_residue(atom) == Some(residue)
                    && editor.author_atom_name(atom) == Some(name)
            })
            .unwrap()
    };
    let hydrogen = leucine(&editor, "HB2");
    rename(&mut editor, hydrogen, "1HB");
    let hydrogen = leucine(&editor, "HB3");
    editor.delete_atoms([hydrogen]).unwrap();
    let carbon = leucine(&editor, "CB");
    Placement::new(&mut editor, &mut positions)
        .unwrap()
        .add_hydrogens([carbon], AddHydrogensOptions::default())
        .unwrap();
    // The new hydrogen is `HB3`.
    leucine(&editor, "HB3");
    let (renamed, _) = placement::finish(&edited, editor, &positions).unwrap();
    let (written, _) = mmcif::write([&renamed], Default::default()).unwrap();
    let changes = chemistry_changes(&renamed, reread(&written).structure());
    assert!(
        changes.is_empty(),
        "{:#?}",
        &changes[..changes.len().min(4)]
    );
}

#[test]
fn a_hydrogen_far_from_the_atom_its_name_places_it_on_keeps_its_place() {
    // An isoleucine's `HG12` renamed `H2`, which its template bonds to `N`
    // 3.9 Å away, stays on `CG1`, and `N` keeps its charge.
    let (edited, _) = with_hydrogens(&pdb_fixture(include_str!(
        "../../../kekule/tests/fixtures/pdb/1AKE.pdb"
    )));
    let topology = edited.topology();
    let hydrogen = topology
        .atom_ids()
        .find(|&atom| {
            topology.residue_of(atom).unwrap().name() == "ILE"
                && topology.author_atom_name(atom) == Some("HG12")
        })
        .unwrap();
    let (renamed, _) = self::edited(&edited, |editor| rename(editor, hydrogen, "H2"));
    let (written, _) = mmcif::write([&renamed], Default::default()).unwrap();
    let reread = reread(&written);
    let changes = chemistry_changes(&renamed, reread.structure());
    assert!(
        changes.is_empty(),
        "{:#?}",
        &changes[..changes.len().min(4)]
    );
    let far = reread
        .report()
        .issues
        .iter()
        .filter_map(|issue| hydrogen_beyond_template_bond(issue.message()))
        .collect::<Vec<_>>();
    assert_eq!(far, [("H2".to_owned(), "N".to_owned())]);
}

/// Crambin without the peptide bond from residue 10 to 11 and the
/// disulfide between cysteines 3 and 40; the atoms stay where they were,
/// within bonding distance.
fn crambin_with_links_deleted() -> Structure {
    let source = pdb_fixture(include_str!("../../../kekule/tests/fixtures/pdb/1CRN.pdb"));
    let topology = source.topology();
    let find = |sequence: &str, name: &str| {
        topology
            .atom_ids()
            .find(|&atom| {
                let residue = topology.residue_of(atom).unwrap();
                residue.author_seq_id().map(str::trim) == Some(sequence)
                    && topology.author_atom_name(atom) == Some(name)
            })
            .unwrap()
    };
    edited(source.structure(), |editor| {
        for [(left, left_name), (right, right_name)] in
            [[("10", "C"), ("11", "N")], [("3", "SG"), ("40", "SG")]]
        {
            let (left, right) = (find(left, left_name), find(right, right_name));
            let bond = editor.bond_between(left, right).unwrap();
            editor.delete_bond(bond).unwrap();
        }
    })
    .0
}

#[test]
fn atoms_left_unbonded_that_readers_bond_are_reported() {
    use kekule_core::diagnostics::WriteOmission;
    use kekule_io::mmcif::{MmcifWriteErrorKind, MmcifWriteOptions};

    let edited = crambin_with_links_deleted();
    // No record keeps the atoms apart, so writing fails by default.
    let error = pdb::write(&edited, PdbWriteOptions::default()).unwrap_err();
    assert!(
        matches!(
            error.format_detail::<kekule_io::pdb::PdbWriteErrorKind>(),
            Some(PdbWriteErrorKind::InferredBond { .. })
        ),
        "{error}"
    );
    assert!(
        error
            .to_string()
            .ends_with("are not bonded, but a reader bonds them from their distance."),
        "{error}"
    );
    let error = mmcif::write([&edited], MmcifWriteOptions::default()).unwrap_err();
    assert!(
        matches!(
            error.format_detail::<kekule_io::mmcif::MmcifWriteErrorKind>(),
            Some(MmcifWriteErrorKind::InferredBond { .. })
        ),
        "{error}"
    );
    // Omitted, they are reported, and readers bond exactly those atoms.
    let key = |residue: &str, number: &str, name: &str| {
        (
            "A".to_owned(),
            residue.to_owned(),
            number.to_owned(),
            name.to_owned(),
        )
    };
    let bonded = [
        key("ARG", "10", "C"),
        key("SER", "11", "N"),
        key("CYS", "3", "SG"),
        key("CYS", "40", "SG"),
    ];
    let changed = |reread: &Structure| {
        let mut keys = chemistry_changes(&edited, reread)
            .into_iter()
            .map(|(key, _, _)| key)
            .collect::<Vec<_>>();
        keys.sort();
        keys
    };
    let mut expected = bonded.to_vec();
    expected.sort();
    let (written, report) = pdb::write(
        &edited,
        PdbWriteOptions {
            chemistry: UnrepresentablePolicy::Omit,
            ..PdbWriteOptions::default()
        },
    )
    .unwrap();
    assert_eq!(
        report.omissions,
        [WriteOmission::InferredBonds { bonds: 2 }]
    );
    assert_eq!(changed(pdb_fixture(&written).structure()), expected);
    let (written, report) = mmcif::write(
        [&edited],
        MmcifWriteOptions {
            chemistry: UnrepresentablePolicy::Omit,
            ..MmcifWriteOptions::default()
        },
    )
    .unwrap();
    assert_eq!(
        report.omissions,
        [WriteOmission::InferredBonds { bonds: 2 }]
    );
    assert_eq!(changed(reread(&written).structure()), expected);
    // Crambin as read keeps both bonds, so nothing is left out.
    let source = pdb_fixture(include_str!("../../../kekule/tests/fixtures/pdb/1CRN.pdb"));
    let (_, report) = pdb::write(source.structure(), PdbWriteOptions::default()).unwrap();
    assert!(report.omissions.is_empty(), "{:?}", report.omissions);
    let (_, report) = mmcif::write([source.structure()], MmcifWriteOptions::default()).unwrap();
    assert!(report.omissions.is_empty(), "{:?}", report.omissions);
}
