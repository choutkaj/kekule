//! What the PDB and mmCIF writers leave to readers: they state what the
//! readers' own rules would not give back, or say that they cannot.

use std::collections::BTreeSet;

use kekule_core::diagnostics::{UnrepresentablePolicy, WriteOmission};
use kekule_core::math::Point3;
use kekule_core::molecule::BondOrder;
use kekule_core::structure::Structure;
use kekule_core::topology::{AtomIndex, Topology};
use kekule_core::units::Length;
use kekule_io::mmcif::{self, MmcifWriteErrorKind};
use kekule_io::pdb::{self, PdbWriteErrorKind};

use super::protonation::{
    glycine_pair, heavy, hydrogen, pdb_text, point, read, read_mmcif, read_pdb, read_sequenced,
    residue_sites, separate_residues, seqres, sites, state_at, without, zinc,
};

/// Every bond, by dense atom indices, with its order.
fn bonds(structure: &Structure) -> BTreeSet<(usize, usize, String)> {
    structure
        .topology()
        .bonds()
        .map(|(_, bond)| {
            let [a, b] = [bond.a().index(), bond.b().index()];
            (a.min(b), a.max(b), format!("{:?}", bond.order()))
        })
        .collect()
}

fn charges(structure: &Structure) -> Vec<i8> {
    structure
        .topology()
        .atoms()
        .map(|(_, atom)| atom.formal_charge())
        .collect()
}

/// The structure written with default options and read back, through PDB and
/// through mmCIF.
fn round_trips(structure: &Structure) -> [Structure; 2] {
    let (pdb, _) = pdb::write(structure, Default::default()).unwrap();
    let (mmcif, _) = mmcif::write([structure], Default::default()).unwrap();
    [
        read_pdb(&pdb).into_structure(),
        read_mmcif(&mmcif).into_structure(),
    ]
}

/// The one charge both writers say a reader gives differently, as the
/// written and the read charge.
fn unread_charge(structure: &Structure) -> [(i8, i8); 2] {
    let error = pdb::write(structure, Default::default()).unwrap_err();
    let pdb = match error.format_detail::<PdbWriteErrorKind>() {
        Some(&PdbWriteErrorKind::ChargeNotReadBack { charge, read, .. }) => (charge, read),
        _ => panic!("{error:?}"),
    };
    let error = mmcif::write([structure], Default::default()).unwrap_err();
    let mmcif = match error.format_detail::<MmcifWriteErrorKind>() {
        Some(&MmcifWriteErrorKind::ChargeNotReadBack { charge, read, .. }) => (charge, read),
        _ => panic!("{error:?}"),
    };
    [pdb, mmcif]
}

/// The atom named `name` of the only residue of chain `asym`.
fn atom(topology: &Topology, asym: &str, name: &str) -> AtomIndex {
    topology
        .atom_ids()
        .find(|&atom| {
            let residue = topology.residue_of(atom).unwrap();
            residue.chain().label_id() == asym && topology.label_atom_name(atom) == Some(name)
        })
        .unwrap()
}

fn position(structure: &Structure, atom: AtomIndex) -> Point3 {
    structure
        .position(atom)
        .unwrap()
        .scaled(Length::from_nm(1.0).as_angstrom())
}

#[test]
fn a_bond_across_a_sequence_gap_is_stated() {
    // Residues 3 and 5 are bonded as neighbours would be, but a reader links
    // only residues at consecutive places of the sequence.
    let mut rows = without(heavy(glycine_pair()), &["OXT"]);
    for row in &mut rows {
        row.sequence = if row.sequence == 2 { 3 } else { 5 };
    }
    for (order, listings) in [("sing", 1), ("doub", 2)] {
        let source = read(
            &rows,
            &format!(
                "loop_\n_struct_conn.id\n_struct_conn.conn_type_id\n\
                 _struct_conn.pdbx_value_order\n_struct_conn.ptnr1_label_asym_id\n\
                 _struct_conn.ptnr1_label_atom_id\n_struct_conn.ptnr1_label_seq_id\n\
                 _struct_conn.ptnr2_label_asym_id\n_struct_conn.ptnr2_label_atom_id\n\
                 _struct_conn.ptnr2_label_seq_id\n\
                 c1 covale {order} A C 3 A N 5\n"
            ),
        )
        .into_structure();
        let (text, _) = pdb::write(&source, Default::default()).unwrap();
        assert_eq!(
            text.lines()
                .filter(|line| line.starts_with("CONECT"))
                .flat_map(|line| line.split_whitespace().skip(2))
                .count(),
            2 * listings,
            "{text}"
        );
        for reread in round_trips(&source) {
            assert_eq!(bonds(&reread), bonds(&source), "{order}");
        }
    }
}

#[test]
fn a_link_of_another_order_than_a_reader_makes_is_refused() {
    // A reader links the residues of a peptide with a single bond and rejects
    // records of another order between the same atoms.
    let rows = without(heavy(glycine_pair()), &["OXT"]);
    let source = read(&rows, "").into_structure();
    let topology = source.topology();
    let bond = topology
        .bond_ids()
        .find(|&bond| {
            let ends: [_; 2] = topology.bond(bond).unwrap().endpoints().into();
            let residues = ends.map(|atom| topology.residue_of(atom).unwrap().index());
            residues[0] != residues[1]
        })
        .unwrap();
    let mut editor = topology.edit();
    editor.set_bond_order(bond, BondOrder::Double).unwrap();
    let (topology, map) = editor.finish().unwrap();
    let double = source.edited(topology, &map, &[]).unwrap();
    assert!(matches!(
        pdb::write(&double, Default::default())
            .unwrap_err()
            .format_detail::<PdbWriteErrorKind>(),
        Some(PdbWriteErrorKind::UnsupportedBondOrder {
            order: BondOrder::Double,
            ..
        })
    ));
    assert!(matches!(
        mmcif::write([&double], Default::default())
            .unwrap_err()
            .format_detail::<MmcifWriteErrorKind>(),
        Some(MmcifWriteErrorKind::UnsupportedBondOrder {
            order: BondOrder::Double,
            ..
        })
    ));

    // Left out, the link reads back as the single bond a reader makes.
    let omit = UnrepresentablePolicy::Omit;
    let (pdb, report) = pdb::write(
        &double,
        pdb::PdbWriteOptions {
            chemistry: omit,
            implicit_hydrogens: omit,
            ..pdb::PdbWriteOptions::default()
        },
    )
    .unwrap();
    let bond = WriteOmission::Bonds { bonds: 1 };
    assert!(report.omissions.contains(&bond), "{report:?}");
    let (mmcif, report) = mmcif::write(
        [&double],
        mmcif::MmcifWriteOptions {
            chemistry: omit,
            implicit_hydrogens: omit,
            ..mmcif::MmcifWriteOptions::default()
        },
    )
    .unwrap();
    assert!(report.omissions.contains(&bond), "{report:?}");
    let single = bonds(read(&rows, "").structure());
    assert_eq!(bonds(read_pdb(&pdb).structure()), single);
    assert_eq!(bonds(read_mmcif(&mmcif).structure()), single);
}

#[test]
fn a_dative_bond_between_residues_counts_as_coordination() {
    // A reader records the bond as coordination, which deprotonates the
    // thiol.
    let mut rows = heavy(sites("CYS"));
    rows.push(zinc("Z", point(&rows, "SG")));
    let source = read(&rows, "").into_structure();
    let (sulfur, metal) = (
        atom(source.topology(), "A", "SG"),
        atom(source.topology(), "Z", "ZN"),
    );
    let mut editor = source.topology().edit();
    editor.add_bond(sulfur, metal, BondOrder::Dative).unwrap();
    let (topology, map) = editor.finish().unwrap();
    let thiol = source.edited(topology, &map, &[]).unwrap();
    assert_eq!(unread_charge(&thiol), [(0, -1); 2]);

    let sulfur = atom(thiol.topology(), "A", "SG");
    let thiolate = thiol
        .topology()
        .atom(sulfur)
        .unwrap()
        .clone()
        .with_formal_charge(-1);
    let mut editor = thiol.topology().edit();
    editor.replace_atom(sulfur, thiolate).unwrap();
    let (topology, map) = editor.finish().unwrap();
    let thiolate = thiol.edited(topology, &map, &[]).unwrap();
    for reread in round_trips(&thiolate) {
        assert_eq!(charges(&reread), charges(&thiolate));
    }
    let (_, report) = pdb::write(&thiolate, Default::default()).unwrap();
    assert!(report
        .omissions
        .contains(&WriteOmission::CoordinationBonds { bonds: 1 }));
}

#[test]
fn a_hydrogen_beside_another_atom_keeps_its_bond() {
    // HA2 lies on OXT, so a reader bonds it there unless a record says
    // otherwise.
    let mut moved = read(&sites("GLY"), "").into_structure();
    let [hydrogen, anchor, other] =
        ["HA2", "CA", "OXT"].map(|name| atom(moved.topology(), "A", name));
    let (from, to) = (position(&moved, anchor), position(&moved, other));
    let point = to + (to - from) / (to - from).norm() * 0.97;
    moved
        .set_position(hydrogen, point.scaled(Length::from_angstrom(1.0).as_nm()))
        .unwrap();
    for reread in round_trips(&moved) {
        assert_eq!(bonds(&reread), bonds(&moved));
        assert_eq!(charges(&reread), charges(&moved));
    }
}

#[test]
fn an_open_end_beside_terminal_hydrogens_is_written() {
    // Alanine 1 has the hydrogens H1 to H3, which its template does not
    // name, and its C bonds across a gap, so it has no implicit hydrogen.
    let mut rows = without(sites("ALA"), &["H", "H2", "OXT", "HXT"]);
    let nitrogen = point(&rows, "N");
    for (axis, name) in ["H1", "H2", "H3"].into_iter().enumerate() {
        let mut row = hydrogen(&rows, name, "N", "CA");
        row.point = nitrogen;
        row.point[axis] += 0.97;
        rows.push(row);
    }
    rows.extend(heavy(residue_sites("ALA", "A", 2, [12.0, 0.0, 0.0])));
    let source = read_sequenced(&rows, &["ALA", "ALA"]);
    assert_eq!(state_at(&source, "A", 1, "C"), (0, 0));
    let (text, _) = mmcif::write([&source], Default::default()).unwrap();
    let reread = read_mmcif(&text);
    assert_eq!(state_at(&reread, "A", 1, "C"), (0, 0));
    assert_eq!(state_at(&reread, "A", 1, "N"), (1, 3));
    assert_eq!(bonds(reread.structure()), bonds(source.structure()));
}

#[test]
fn hydrogens_a_reader_drops_support_no_charge() {
    let mut source = read(&sites("HIS"), "").into_structure();
    let atoms = source.topology().atom_ids().collect::<Vec<_>>();
    let hydrogen = atom(source.topology(), "A", "HD1");
    let mut geometry = source.geometry_mut();
    for atom in atoms {
        geometry.set_occupancy(atom, Some(1.0)).unwrap();
    }
    geometry.set_occupancy(hydrogen, Some(0.0)).unwrap();
    // Without HD1, the ring is a neutral histidine.
    assert_eq!(unread_charge(&source), [(1, 0); 2]);
}

#[test]
fn a_gap_after_residue_9999_is_a_sequence_gap() {
    // Residues 10001, 10002 and 10004, whose hybrid-36 numbers are `A001`,
    // `A002` and `A004`.
    let names = ["ALA", "GLY", "SER", "VAL"];
    let rows = separate_residues(&names, 1)
        .into_iter()
        .filter(|row| row.sequence != 3)
        .collect::<Vec<_>>();
    let mut text = seqres('A', &names);
    for line in pdb_text(&rows, 'A', &[4]).lines() {
        let mut line = line.to_owned();
        if line.starts_with("ATOM") {
            line.replace_range(22..25, "A00");
        }
        text.push_str(&line);
        text.push('\n');
    }
    let source = read_pdb(&text);
    let (written, _) = pdb::write(&source, Default::default()).unwrap();
    assert!(
        written.starts_with("SEQRES   1 A    4  ALA GLY SER VAL\n"),
        "{written}"
    );
    let reread = read_pdb(&written);
    assert_eq!(charges(reread.structure()), charges(source.structure()));
    assert_eq!(bonds(reread.structure()), bonds(source.structure()));
}
