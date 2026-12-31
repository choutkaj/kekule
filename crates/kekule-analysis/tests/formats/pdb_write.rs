use kekule_chem::perception::{Perceived, Perception};
use kekule_core::diagnostics::Countable;
use kekule_core::diagnostics::LengthMismatch;
use std::collections::BTreeSet;
use std::sync::Arc;

use kekule_analysis::build::{self, BoxShape, BoxSizing, SolventOptions};
use kekule_chem::smiles;
use kekule_core::diagnostics::{
    AtomField, CellReason, DiagnosticKind, FormatErrorDetail, GeometryField, UnrepresentablePolicy,
    WriteOmission,
};
use kekule_core::math::{PeriodicCell, Point3, Vector3};
use kekule_core::molecule::BondOrder;
use kekule_core::structure::{Geometry, Positions, Structure, StructureSet, Velocities};
use kekule_core::topology::{AtomIndex, MoleculeClass, Topology, TopologyEditor};
use kekule_core::units::{Length, Time};
use kekule_io::formats::{ModelSelection, StructureInterpretOptions, StructureInterpretation};
use kekule_io::mmcif;
use kekule_io::pdb::{self, PdbChainIdPolicy, PdbSource, PdbWriteErrorKind, PdbWriteOptions};
use kekule_io::provenance::{AtomProvenance, StructureProvenance};

const CRAMBIN: &str = include_str!("../../../kekule/tests/fixtures/pdb/1CRN.pdb");
const ADENYLATE_KINASE: &str = include_str!("../../../kekule/tests/fixtures/pdb/1AKE.pdb");
const RUBREDOXIN: &str = include_str!("../../../kekule/tests/fixtures/pdb/1IRO.pdb");
const KRAS: &str = include_str!("../../../kekule/tests/fixtures/mmcif/9UOH.cif");

fn interpret(text: &str) -> Structure {
    pdb::parse_str(text, Default::default())
        .unwrap()
        .interpret(StructureInterpretOptions {
            model_selection: ModelSelection::First,
            ..StructureInterpretOptions::default()
        })
        .unwrap()
        .into_structure()
}

fn bonds(topology: &Topology) -> BTreeSet<(usize, usize, String)> {
    topology
        .bonds()
        .map(|(_, bond)| {
            let (left, right) = (bond.a().index(), bond.b().index());
            (
                left.min(right),
                left.max(right),
                format!("{:?}", bond.order()),
            )
        })
        .collect()
}

fn issue(error: &kekule_core::diagnostics::FormatError) -> &PdbWriteErrorKind {
    match error.format_detail::<PdbWriteErrorKind>() {
        Some(issue) => issue,
        None => panic!("not a PDB write issue: {error:?}"),
    }
}

#[test]
fn deposited_entries_round_trip_through_the_writer() {
    for (name, text) in [("1CRN", CRAMBIN), ("1AKE", ADENYLATE_KINASE)] {
        let structure = interpret(text);
        let written = pdb::write(&structure, Default::default())
            .map(|(text, _)| text)
            .unwrap();
        let reread = interpret(&written);
        let (left, right) = (reread.topology(), structure.topology());
        assert_eq!(left.atom_count(), right.atom_count(), "{name}");
        assert_eq!(bonds(left), bonds(right), "{name}");
        assert_eq!(left.molecule_count(), right.molecule_count(), "{name}");
        for (a, b) in left.residues().zip(right.residues()) {
            assert_eq!(
                (a.name(), a.author_seq_id(), a.insertion_code()),
                (b.name(), b.author_seq_id(), b.insertion_code()),
                "{name}"
            );
            assert_eq!(a.chain().author_id(), b.chain().author_id(), "{name}");
        }
        assert_eq!(reread.cell(), structure.cell(), "{name}");
        // PDB -> structure -> PDB is a fixed point.
        assert_eq!(
            pdb::write(&reread, Default::default())
                .map(|(text, _)| text)
                .unwrap(),
            written,
            "{name}"
        );
        // Disulfides and ligand bonds are CONECT records; polymer bonds are not.
        assert!(
            written.lines().any(|line| line.starts_with("CONECT")),
            "{name}"
        );
        assert!(
            written.lines().any(|line| line.starts_with("TER")),
            "{name}"
        );
    }
    // 1CRN's P 1 21 1 cell is not the structure's cell, so no CRYST1 is
    // written.
    let crambin = pdb::write(&interpret(CRAMBIN), Default::default())
        .map(|(text, _)| text)
        .unwrap();
    assert!(interpret(CRAMBIN).cell().is_none());
    assert!(!crambin.contains("CRYST1"));
    // Three disulfides, each listed from both atoms.
    assert_eq!(
        crambin
            .lines()
            .filter(|line| line.starts_with("CONECT"))
            .count(),
        6
    );
}

/// An entry's text with its chains named by segment, as CHARMM and NAMD
/// name them: chain `A` blank in the chain column and `PROA` in columns
/// 73-76.
fn named_by_segment(text: &str) -> String {
    let mut segmented = String::new();
    for line in text.lines() {
        let mut bytes = line.as_bytes().to_vec();
        if line.starts_with("ATOM") || line.starts_with("HETATM") {
            let chain = bytes[21];
            bytes[21] = b' ';
            bytes[72..76].copy_from_slice(&[b'P', b'R', b'O', chain]);
        } else if line.starts_with("TER") {
            bytes[21] = b' ';
        }
        segmented.push_str(std::str::from_utf8(&bytes).unwrap());
        segmented.push('\n');
    }
    segmented
}

#[test]
fn chains_named_by_segment_round_trip_under_the_segment_policy() {
    let structure = interpret(ADENYLATE_KINASE);
    let (named, _) = pdb::write(&structure, Default::default()).unwrap();
    let segmented = named_by_segment(&named);
    let reread = interpret(&segmented);
    let chains = reread
        .topology()
        .chains()
        .map(|chain| chain.author_id().unwrap_or(chain.label_id()).to_owned())
        .collect::<BTreeSet<_>>();
    assert_eq!(chains, ["PROA", "PROB"].map(str::to_owned).into());

    // The chains fail by default, and are written back as segments.
    let error = pdb::write(&reread, Default::default()).unwrap_err();
    assert!(matches!(
        issue(&error),
        PdbWriteErrorKind::InvalidChainId { chain_id, .. } if chain_id == "PROA"
    ));
    assert!(error.message().contains("does not fit PDB's chain columns"));
    let options = PdbWriteOptions {
        chain_ids: PdbChainIdPolicy::SegmentId,
        ..PdbWriteOptions::default()
    };
    let (written, report) = pdb::write(&reread, options.clone()).unwrap();
    assert_eq!(written, segmented);
    assert_eq!(report.omissions, [WriteOmission::ChainIds { chains: 2 }]);
    // Each chain's polymer still ends in its own TER record.
    let ters = |text: &str| text.lines().filter(|line| line.starts_with("TER")).count();
    assert_eq!(ters(&written), 2);
    assert_eq!(ters(&written), ters(&named));
    // One-character chains are written as before under the policy.
    let (written, report) = pdb::write(&structure, options).unwrap();
    assert_eq!(written, named);
    assert!(report.is_empty());
}

/// Methane solvated in a 1.5 nm padded cube of water at 0.15 M salt.
fn solvated() -> Structure {
    let mut structure = Structure::new(
        smiles::read("C", &Default::default()).unwrap().topology,
        Positions::zeros(1),
    )
    .unwrap();
    build::add_periodic_box(
        &mut structure,
        &BoxSizing::Padding {
            padding: Length::from_nm(1.5),
            shape: BoxShape::Cube,
        },
    )
    .unwrap();
    build::solvate(
        &mut structure,
        &SolventOptions {
            ionic_strength: 0.15,
            ..SolventOptions::default()
        },
    )
    .unwrap();
    structure
}

#[test]
fn solvated_systems_export_their_solvent_chains_through_every_writer() {
    let structure = solvated();
    let solvent = structure
        .topology()
        .chains()
        .map(|chain| chain.label_id().to_owned())
        .collect::<Vec<_>>();
    assert_eq!(solvent, ["SOL1", "ION1", "ION2"]);
    // Solvent counts no implicit hydrogen, as PDB and mmCIF readers infer:
    // its counts are inferred, so valence perception gives them.
    let perception = Perception::of(structure.topology()).unwrap();
    let topology = Perceived::new(structure.topology(), &perception).unwrap();
    for molecule in topology.molecules().skip(1) {
        for &atom in molecule.atoms() {
            assert_eq!(topology.implicit_hydrogens(atom), Some(0));
        }
    }
    // By default PDB refuses the chain identifiers, and nothing else.
    let error = pdb::write(&structure, Default::default()).unwrap_err();
    assert!(matches!(
        issue(&error),
        PdbWriteErrorKind::InvalidChainId { chain_id, .. } if chain_id == "SOL1"
    ));

    // PDB writes the solvent chains as segments, which read back as chains.
    let options = PdbWriteOptions {
        chain_ids: PdbChainIdPolicy::SegmentId,
        ..PdbWriteOptions::default()
    };
    let (text, report) = pdb::write(&structure, options.clone()).unwrap();
    assert!(report.omissions.contains(&WriteOmission::ChainIds {
        chains: solvent.len()
    }));
    for line in text.lines().filter(|line| line.starts_with("HETATM")) {
        if &line[17..20] == "HOH" {
            assert_eq!((&line[21..22], &line[72..76]), (" ", "SOL1"), "{line}");
        }
    }
    let reread = interpret(&text);
    assert_eq!(
        reread.topology().atom_count(),
        structure.topology().atom_count()
    );
    let chains = reread
        .topology()
        .chains()
        .map(|chain| chain.author_id().unwrap_or(chain.label_id()).to_owned())
        .collect::<BTreeSet<_>>();
    assert!(
        solvent.iter().all(|chain| chains.contains(chain)),
        "{chains:?}"
    );
    assert_eq!(pdb::write(&reread, options).unwrap().0, text);

    // mmCIF names the chains as they are.
    let (cif, _) = mmcif::write(
        [mmcif::MmcifBlockSource::structure(&structure)],
        Default::default(),
    )
    .unwrap();
    let reread = mmcif::parse_str(&cif, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
        .into_structure();
    assert_eq!(
        reread.topology().atom_count(),
        structure.topology().atom_count()
    );
    let chains = reread
        .topology()
        .chains()
        .map(|chain| chain.author_id().unwrap_or(chain.label_id()).to_owned())
        .collect::<BTreeSet<_>>();
    assert!(
        solvent.iter().all(|chain| chains.contains(chain)),
        "{chains:?}"
    );
}

#[test]
fn chain_ids_longer_than_a_segment_fail_under_the_segment_policy() {
    let source = solvated();
    let mut editor = source.topology().edit();
    let solvent = editor.chain_indices().next().unwrap();
    editor
        .set_chain_identifiers(solvent, "SOLVENT", None)
        .unwrap();
    let (topology, map) = editor.finish().unwrap();
    let renamed = source.edited(topology, &map, &[]).unwrap();
    let options = PdbWriteOptions {
        chain_ids: PdbChainIdPolicy::SegmentId,
        ..PdbWriteOptions::default()
    };
    let error = pdb::write(&renamed, options).unwrap_err();
    assert!(matches!(
        issue(&error),
        PdbWriteErrorKind::InvalidChainId { chain_id, .. } if chain_id == "SOLVENT"
    ));
}

#[test]
fn bonds_without_a_template_are_conect_listings_by_order() {
    // Bracket atoms fix their implicit hydrogen counts, which PDB cannot
    // carry; here the counts are those a reader infers.
    let topology = smiles::read("CC(=O)[O-].[Na+]", &Default::default())
        .unwrap()
        .topology;
    let points = (0..5)
        .map(|index| Point3::new(f64::from(index) * 1.4, 0.0, 0.0))
        .collect::<Vec<_>>();
    let structure = Structure::new(topology, Positions::from_angstrom(points).unwrap()).unwrap();
    let omit = PdbWriteOptions {
        implicit_hydrogens: UnrepresentablePolicy::Omit,
        ..PdbWriteOptions::default()
    };
    let (written, report) = pdb::write(&structure, omit).unwrap();
    // [O-] and [Na+] fix their counts.
    assert_eq!(
        report.omissions,
        [WriteOmission::ImplicitHydrogens { atoms: 2 }]
    );
    let lines = written.lines().collect::<Vec<_>>();
    assert_eq!(
        lines[0],
        "HETATM    1  C1  MOL     1       0.000   0.000   0.000                       C"
    );
    assert_eq!(
        lines[3],
        "HETATM    4  O4  MOL     1       4.200   0.000   0.000                       O1-"
    );
    assert_eq!(
        lines[4],
        "HETATM    5 NA1  MOL     2       5.600   0.000   0.000                      NA1+"
    );
    // The double bond is listed twice from each atom.
    assert!(lines.contains(&"CONECT    2    1    3    3    4"));
    assert!(lines.contains(&"CONECT    3    2    2"));
    let reread = interpret(&written);
    assert_eq!(bonds(reread.topology()), bonds(structure.topology()));
}

#[test]
fn large_residue_numbers_use_hybrid_36() {
    let text = "\
HETATM    1  O   HOH A9999       0.000   0.000   0.000  1.00  0.00           O
HETATM    2  O   HOH AA000       3.000   0.000   0.000  1.00  0.00           O
END
";
    let structure = interpret(text);
    let written = pdb::write(&structure, Default::default())
        .map(|(text, _)| text)
        .unwrap();
    assert_eq!(written, text);
    let numbers = structure
        .topology()
        .residues()
        .map(|residue| residue.author_seq_id().unwrap().to_owned())
        .collect::<Vec<_>>();
    assert_eq!(numbers, ["9999", "10000"]);
}

#[test]
fn identifiers_pdb_cannot_hold_fail_explicitly() {
    let cif = |chain: &str, component: &str| {
        format!(
            "data_x
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
HETATM 1 O O {component} {chain} 1 . 0.000 0.000 0.000 1 {chain} 1
"
        )
    };
    let structure = |text: &str| {
        mmcif::parse_str(text, Default::default())
            .unwrap()
            .interpret(Default::default())
            .unwrap()
            .into_structure()
    };
    let error = pdb::write(&structure(&cif("AB", "HOH")), Default::default())
        .map(|(text, _)| text)
        .unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Unsupported);
    assert!(matches!(
        issue(&error),
        PdbWriteErrorKind::InvalidChainId { chain_id, .. } if chain_id == "AB"
    ));
    let error = pdb::write(&structure(&cif("A", "LONG")), Default::default())
        .map(|(text, _)| text)
        .unwrap_err();
    assert!(matches!(
        issue(&error),
        PdbWriteErrorKind::InvalidResidueName { name, .. } if name == "LONG"
    ));
    // Omitting chemistry does not relax identifiers.
    let options = PdbWriteOptions {
        chemistry: UnrepresentablePolicy::Omit,
        ..PdbWriteOptions::default()
    };
    assert!(pdb::write(&structure(&cif("AB", "HOH")), options)
        .map(|(text, _)| text)
        .is_err());
}

#[test]
fn chemistry_pdb_cannot_carry_fails_unless_omitted() {
    // A bracket atom fixes its implicit hydrogen count.
    let topology = smiles::read("[CH4]", &Default::default()).unwrap().topology;
    let structure = Structure::new(topology, Positions::zeros(1)).unwrap();
    let error = pdb::write(&structure, Default::default())
        .map(|(text, _)| text)
        .unwrap_err();
    assert!(matches!(
        issue(&error),
        PdbWriteErrorKind::UnsupportedAtomField {
            field: AtomField::Hydrogens,
            ..
        }
    ));
    // The chemistry policy no longer covers implicit hydrogens.
    let chemistry = PdbWriteOptions {
        chemistry: UnrepresentablePolicy::Omit,
        ..PdbWriteOptions::default()
    };
    assert!(pdb::write(&structure, chemistry.clone()).is_err());
    let hydrogens = PdbWriteOptions {
        implicit_hydrogens: UnrepresentablePolicy::Omit,
        ..PdbWriteOptions::default()
    };
    let (_, report) = pdb::write(&structure, hydrogens.clone()).unwrap();
    assert_eq!(
        report.omissions,
        [WriteOmission::ImplicitHydrogens { atoms: 1 }]
    );

    let topology = smiles::read("C$C", &Default::default()).unwrap().topology;
    let structure = Structure::new(topology, Positions::zeros(2)).unwrap();
    let error = pdb::write(&structure, Default::default())
        .map(|(text, _)| text)
        .unwrap_err();
    assert!(matches!(
        issue(&error),
        PdbWriteErrorKind::UnsupportedBondOrder {
            order: BondOrder::Quadruple,
            ..
        }
    ));
    // Omitting implicit hydrogens does not omit other chemistry.
    assert!(pdb::write(&structure, hydrogens).is_err());
    let (written, report) = pdb::write(&structure, chemistry).unwrap();
    assert!(!written.contains("CONECT"));
    assert_eq!(report.omissions, [WriteOmission::Bonds { bonds: 1 }]);
}

#[test]
fn interleaved_molecules_fail_until_put_in_hierarchy_order() {
    // Two methanols, the second's hydroxyl hydrogen between the first's
    // atoms: SMILES keeps the written atom order across its components.
    let topology = smiles::read("[H]1.[H]2.O1C.O2C", &Default::default())
        .unwrap()
        .topology;
    let molecules = topology
        .molecules()
        .map(|molecule| {
            molecule
                .atoms()
                .iter()
                .map(|atom| atom.index())
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    assert_eq!(molecules, [vec![0, 2, 3], vec![1, 4, 5]]);
    let points = [
        Point3::new(0.96, 0.0, 0.0),
        Point3::new(10.96, 0.0, 0.0),
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(-0.48, 1.35, 0.0),
        Point3::new(10.0, 0.0, 0.0),
        Point3::new(9.52, 1.35, 0.0),
    ];
    let structure =
        Structure::new(topology, Positions::from_angstrom(points.to_vec()).unwrap()).unwrap();
    let omit = PdbWriteOptions {
        implicit_hydrogens: UnrepresentablePolicy::Omit,
        ..PdbWriteOptions::default()
    };
    let error = pdb::write(&structure, omit.clone()).unwrap_err();
    assert_eq!(
        error.format_detail::<PdbWriteErrorKind>(),
        Some(&PdbWriteErrorKind::NonContiguousResidue {
            atom: AtomIndex::new(2)
        })
    );
    let (ordered, map) = structure.topology().in_hierarchy_order();
    let ordered = structure.edited(ordered, &map, &[]).unwrap();
    let (written, _) = pdb::write(&ordered, omit).unwrap();
    let reread = interpret(&written);
    let topology = reread.topology();
    // Each methanol's atoms in atom order, the methanols in molecule order.
    let order = [0, 2, 3, 1, 4, 5];
    let read = topology
        .atom_ids()
        .map(|atom| {
            let residue = topology.residue_of(atom).unwrap();
            (
                residue.index(),
                residue.name().to_owned(),
                residue.author_seq_id().unwrap().to_owned(),
                topology.author_atom_name(atom).unwrap().to_owned(),
            )
        })
        .collect::<Vec<_>>();
    assert_eq!(read.len(), order.len());
    let residues = read
        .iter()
        .map(|(residue, ..)| *residue)
        .collect::<Vec<_>>();
    assert_eq!(residues[0], residues[1]);
    assert_eq!(residues[0], residues[2]);
    assert_eq!(residues[3], residues[4]);
    assert_eq!(residues[3], residues[5]);
    assert_ne!(residues[0], residues[3]);
    assert_eq!(topology.residues().count(), 2);
    let labels = read
        .iter()
        .map(|(_, name, number, atom)| (name.as_str(), number.as_str(), atom.as_str()))
        .collect::<Vec<_>>();
    assert_eq!(
        labels,
        [
            ("MOL", "1", "H1"),
            ("MOL", "1", "O2"),
            ("MOL", "1", "C3"),
            ("MOL", "2", "H1"),
            ("MOL", "2", "O2"),
            ("MOL", "2", "C3"),
        ]
    );
    // `CONECT` names each bond's atoms by their records.
    let single = |left: usize, right: usize| (left, right, "Single".to_owned());
    assert_eq!(
        bonds(topology),
        BTreeSet::from([single(0, 1), single(1, 2), single(3, 4), single(4, 5)])
    );
    let read_atoms = topology.atom_ids().collect::<Vec<_>>();
    let source_atoms = structure.topology().atom_ids().collect::<Vec<_>>();
    for (atom, &source) in order.iter().enumerate() {
        let [read_point, source_point] = [
            reread.positions().get(atom),
            structure.positions().get(source),
        ]
        .map(|point| point.unwrap().scaled(Length::from_nm(1.0).as_angstrom()));
        assert!(
            (read_point - source_point).norm() < 1e-9,
            "atom {atom}: {read_point:?} {source_point:?}"
        );
        assert_eq!(
            topology.atom(read_atoms[atom]).unwrap().element(),
            structure
                .topology()
                .atom(source_atoms[source])
                .unwrap()
                .element()
        );
    }
}

/// Geometries of `positions` on `topology`, unordered.
fn geometries(
    topology: Arc<Topology>,
    positions: impl IntoIterator<Item = Positions>,
) -> StructureSet {
    StructureSet::from_geometries(topology, positions.into_iter().map(Geometry::new)).unwrap()
}

#[test]
fn structure_sets_write_one_model_per_geometry() {
    let topology = Arc::new(smiles::read("C", &Default::default()).unwrap().topology);
    let positions = |x: f64| Positions::from_angstrom(vec![Point3::new(x, 0.0, 0.0)]).unwrap();
    let set = geometries(Arc::clone(&topology), [positions(0.0), positions(1.0)]);
    let written = pdb::write(&set, Default::default())
        .map(|(text, _)| text)
        .unwrap();
    assert_eq!(written.matches("MODEL ").count(), 2);
    assert_eq!(written.matches("ENDMDL").count(), 2);
    assert_eq!(
        written,
        "MODEL        1\n\
         HETATM    1  C1  MOL     1       0.000   0.000   0.000                       C0\n\
         ENDMDL\n\
         MODEL        2\n\
         HETATM    1  C1  MOL     1       1.000   0.000   0.000                       C0\n\
         ENDMDL\n\
         END\n"
    );
    let reread = pdb::parse_str(&written, Default::default())
        .unwrap()
        .interpret_structure_set(Default::default())
        .unwrap();
    assert_eq!(reread.structure_set().len(), 2);
    assert!(reread
        .structure_set()
        .iter()
        .all(|geometry| geometry.time().is_none() && geometry.step().is_none()));
    for (geometry, source) in reread.structure_set().iter().zip(&set) {
        assert_eq!(geometry.positions(), source.positions());
    }
    assert_eq!(
        pdb::write(reread.structure_set(), Default::default())
            .map(|(text, _)| text)
            .unwrap(),
        written
    );
}

#[test]
fn timed_structure_sets_write_models_and_their_times_fail_unless_omitted() {
    let topology = Arc::new(smiles::read("C", &Default::default()).unwrap().topology);
    let positions = |x: f64| Positions::from_angstrom(vec![Point3::new(x, 0.0, 0.0)]).unwrap();
    let scan = StructureSet::from_geometries(
        Arc::clone(&topology),
        (0..3).map(|index| {
            let mut geometry = Geometry::new(positions(f64::from(index)));
            geometry
                .set_time(Some(Time::from_ps(120.0 * f64::from(index))))
                .unwrap();
            geometry
        }),
    )
    .unwrap();
    let error = pdb::write(&scan, Default::default()).unwrap_err();
    assert!(matches!(
        issue(&error),
        PdbWriteErrorKind::UnrepresentableGeometry {
            geometry: 1,
            field: GeometryField::Time
        }
    ));
    assert_eq!(
        error.to_string(),
        "Cannot write the PDB output. The time of geometry 1 has no PDB representation."
    );
    let options = PdbWriteOptions {
        geometry_metadata: UnrepresentablePolicy::Omit,
        ..PdbWriteOptions::default()
    };
    let (written, report) = pdb::write(&scan, options.clone()).unwrap();
    assert_eq!(
        report.omissions,
        [WriteOmission::GeometryState {
            field: GeometryField::Time,
            geometries: 3
        }]
    );
    assert_eq!(written.matches("MODEL ").count(), 3);
    assert_eq!(written.matches("ENDMDL").count(), 3);
    assert_eq!(
        written
            .lines()
            .filter(|line| line.starts_with("HETATM"))
            .collect::<Vec<_>>(),
        [0.0, 1.0, 2.0].map(|x| format!(
            "HETATM    1  C1  MOL     1    {x:>8.3}   0.000   0.000                       C0"
        ))
    );
    // The models read back as a set of the geometries' positions, without
    // times.
    let reread = pdb::parse_str(&written, Default::default())
        .unwrap()
        .interpret_structure_set(Default::default())
        .unwrap();
    assert_eq!(reread.reports().len(), 3);
    let read = reread.structure_set();
    assert_eq!(read.len(), 3);
    assert!(read
        .iter()
        .all(|geometry| geometry.time().is_none() && geometry.step().is_none()));
    for (geometry, source) in read.iter().zip(&scan) {
        assert_eq!(geometry.positions(), source.positions());
    }

    // An MD step fails, and a lone geometry fails on its own.
    let mut step = Geometry::new(positions(0.0));
    step.set_step(Some(3));
    let history = StructureSet::from_geometries(topology, [step]).unwrap();
    let error = pdb::write(&history, Default::default()).unwrap_err();
    assert!(matches!(
        issue(&error),
        PdbWriteErrorKind::UnrepresentableGeometry {
            geometry: 1,
            field: GeometryField::Step
        }
    ));
    let lone = history.get(0).unwrap();
    let error = pdb::write(pdb::PdbSource::structure(&lone), Default::default()).unwrap_err();
    assert_eq!(
        error.detail(),
        Some(&FormatErrorDetail::UnrepresentableState(
            GeometryField::Step
        ))
    );
    assert_eq!(
        error.to_string(),
        "Cannot write the PDB output. The MD step of the structure has no PDB representation."
    );
    let (_, report) = pdb::write(pdb::PdbSource::structure(&lone), options.clone()).unwrap();
    assert_eq!(
        report.omissions,
        [WriteOmission::GeometryState {
            field: GeometryField::Step,
            geometries: 1
        }]
    );

    // Plural state is named with a plural verb.
    let mut moving =
        StructureSet::from_geometries(history.shared_topology(), [Geometry::new(positions(0.0))])
            .unwrap();
    moving
        .get_mut(0)
        .unwrap()
        .set_velocities(Some(Velocities::zeros(1)))
        .unwrap();
    let error = pdb::write(&moving, Default::default()).unwrap_err();
    assert_eq!(
        error.to_string(),
        "Cannot write the PDB output. The velocities of geometry 1 have no PDB representation."
    );
    let lone = moving.get(0).unwrap();
    let error = pdb::write(pdb::PdbSource::structure(&lone), Default::default()).unwrap_err();
    assert_eq!(
        error.to_string(),
        "Cannot write the PDB output. The velocities of the structure have no PDB representation."
    );

    // An empty structure set is no entry.
    let empty = StructureSet::new(smiles::read("C", &Default::default()).unwrap().topology);
    let error = pdb::write(&empty, options).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Inconsistent);
    assert!(matches!(
        issue(&error),
        PdbWriteErrorKind::EmptyStructureSet
    ));
}

#[test]
fn cells_crystal_records_cannot_carry_fail_unless_omitted() {
    let topology = Arc::new(smiles::read("C", &Default::default()).unwrap().topology);
    let cell = |lengths: Vector3, periodic: [bool; 3]| {
        PeriodicCell::orthorhombic(lengths * Length::from_angstrom(1.0).as_nm(), periodic).unwrap()
    };
    let structure = |cell| {
        Structure::new(Arc::clone(&topology), Positions::zeros(1))
            .unwrap()
            .with_cell(cell)
    };
    let written = pdb::write(
        &structure(cell(Vector3::new(10.0, 20.0, 30.0), [true; 3])),
        Default::default(),
    )
    .map(|(text, _)| text)
    .unwrap();
    assert!(written
        .starts_with("CRYST1   10.000   20.000   30.000  90.00  90.00  90.00 P 1           1\n"));
    for (lengths, periodic, reason) in [
        (
            Vector3::new(10.0, 20.0, 30.0),
            [true, true, false],
            CellReason::PartiallyPeriodic,
        ),
        (
            Vector3::new(1.0, 1.0, 1.0),
            [true; 3],
            CellReason::Placeholder,
        ),
    ] {
        let source = structure(cell(lengths, periodic));
        let error = pdb::write(&source, Default::default())
            .map(|(text, _)| text)
            .unwrap_err();
        assert_eq!(
            issue(&error),
            &PdbWriteErrorKind::UnrepresentableCell { reason },
            "{reason:?}"
        );
        let options = PdbWriteOptions {
            cell: UnrepresentablePolicy::Omit,
            ..PdbWriteOptions::default()
        };
        let (text, report) = pdb::write(&source, options).unwrap();
        assert!(!text.contains("CRYST1"));
        assert_eq!(report.omissions, [WriteOmission::Cell { structures: 1 }]);
    }
}

#[test]
fn a_placed_cell_writes_from_the_coordinate_origin_and_is_reported() {
    let topology = Arc::new(smiles::read("C", &Default::default()).unwrap().topology);
    let cell = PeriodicCell::orthorhombic(
        (Vector3::new(10.0, 20.0, 30.0)) * Length::from_angstrom(1.0).as_nm(),
        [true; 3],
    )
    .unwrap();
    let structure = |cell| {
        Structure::new(Arc::clone(&topology), Positions::zeros(1))
            .unwrap()
            .with_cell(cell)
    };
    let origin = WriteOmission::GeometryState {
        field: GeometryField::CellOrigin,
        geometries: 1,
    };
    let (expected, report) = pdb::write(&structure(cell), Default::default()).unwrap();
    assert!(!report.omissions.contains(&origin));
    let placed = cell
        .with_origin((Point3::new(1.0, 2.0, 3.0)).scaled(Length::from_angstrom(1.0).as_nm()))
        .unwrap();
    let (text, report) = pdb::write(&structure(placed), Default::default()).unwrap();
    assert_eq!(text, expected);
    assert!(report.omissions.contains(&origin), "{report:?}");

    // Geometries whose cells differ only in origin share one CRYST1.
    let set = StructureSet::from_structures([structure(cell), structure(placed)]).unwrap();
    let (text, report) = pdb::write(&set, Default::default()).unwrap();
    assert_eq!(text.matches("CRYST1").count(), 1);
    assert!(report.omissions.contains(&origin), "{report:?}");
    let mmcif = mmcif::write([&set], Default::default());
    assert!(mmcif.is_ok(), "{mmcif:?}");
}

#[test]
fn sink_failures_are_io_errors_after_validation() {
    struct Failing;
    impl std::io::Write for Failing {
        fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
            Err(std::io::Error::other("full"))
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let structure = interpret(CRAMBIN);
    let error = pdb::write_to(&mut Failing, &structure, Default::default()).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Io);
    let mut sink = Vec::new();
    pdb::write_to(&mut sink, &structure, Default::default()).unwrap();
    assert_eq!(
        String::from_utf8(sink).unwrap(),
        pdb::write(&structure, Default::default())
            .map(|(text, _)| text)
            .unwrap()
    );
}

/// One partner of a coordination record: its author chain, residue number,
/// component, and atom name.
type Partner = (String, String, String, String);

/// The coordination a source states, each pair of partners once and in
/// sorted order.
fn coordination(topology: &Topology, provenance: &StructureProvenance) -> BTreeSet<[Partner; 2]> {
    let partner = |atom| {
        let source = provenance.atom(atom).unwrap();
        (
            source.auth_asym_id().unwrap_or(source.asym_id()).to_owned(),
            source.author_sequence_id().unwrap_or_default().to_owned(),
            source
                .auth_component_id()
                .unwrap_or(source.component_id())
                .to_owned(),
            topology
                .author_atom_name(atom)
                .unwrap_or(source.atom_name())
                .to_owned(),
        )
    };
    provenance
        .coordination()
        .iter()
        .map(|record| {
            let mut pair = record.map(partner);
            pair.sort();
            pair
        })
        .collect()
}

/// The coordination an interpretation's source states; see [`coordination`].
fn coordination_of(result: &StructureInterpretation) -> BTreeSet<[Partner; 2]> {
    coordination(result.topology(), result.provenance())
}

/// The first atom whose source identity `holds`.
fn source_atom(
    result: &StructureInterpretation,
    holds: impl Fn(&AtomProvenance) -> bool,
) -> AtomIndex {
    result
        .topology()
        .atom_ids()
        .find(|&atom| holds(result.provenance().atom(atom).unwrap()))
        .unwrap()
}

fn interpretation(text: &str) -> StructureInterpretation {
    pdb::parse_str(text, Default::default())
        .unwrap()
        .interpret(StructureInterpretOptions {
            model_selection: ModelSelection::First,
            ..StructureInterpretOptions::default()
        })
        .unwrap()
}

fn records<'a>(text: &'a str, name: &str) -> Vec<&'a str> {
    text.lines()
        .filter(|line| line.split_whitespace().next() == Some(name))
        .collect()
}

#[test]
fn metal_coordination_round_trips_as_link_records() {
    // Rubredoxin's iron is bound to four cysteines by LINK records.
    let source = interpretation(RUBREDOXIN);
    let iron = coordination_of(&source);
    assert_eq!(iron.len(), 4);
    // The reader records each pair once, though LINK and CONECT both list it.
    assert_eq!(source.provenance().coordination().len(), 4);
    assert!(iron.iter().all(|pair| {
        pair.iter().any(|partner| partner.3 == "SG") && pair.iter().any(|partner| partner.2 == "FE")
    }));

    let (written, report) = pdb::write(&source, Default::default()).unwrap();
    assert!(report.omissions.is_empty());
    // The written records are the deposited ones, in the format's columns.
    let deposited = records(RUBREDOXIN, "LINK")
        .into_iter()
        .map(str::trim_end)
        .collect::<Vec<_>>();
    assert_eq!(records(&written, "LINK"), deposited);
    // They follow the `SEQRES` records, which state the residue 54 the
    // model lacks, and come before the coordinates.
    assert_eq!(
        records(&written, "SEQRES"),
        records(RUBREDOXIN, "SEQRES")
            .into_iter()
            .map(str::trim_end)
            .collect::<Vec<_>>()
    );
    assert!(written.find("LINK") < written.find("ATOM"));
    assert!(written.find("SEQRES") < written.find("LINK"));
    let reread = interpretation(&written);
    assert_eq!(coordination_of(&reread), iron);
    // PDB -> interpretation -> PDB is a fixed point.
    assert_eq!(pdb::write(&reread, Default::default()).unwrap().0, written);

    // Without provenance the entry states no coordination and no sequence.
    let (bare, report) = pdb::write(source.structure(), Default::default()).unwrap();
    assert!(report.omissions.is_empty());
    assert!(records(&bare, "LINK").is_empty());
    assert!(coordination_of(&interpretation(&bare)).is_empty());
    assert_eq!(
        written
            .lines()
            .filter(|line| !line.starts_with("LINK") && !line.starts_with("SEQRES"))
            .collect::<Vec<_>>(),
        bare.lines().collect::<Vec<_>>()
    );
}

#[test]
fn mmcif_metal_coordination_round_trips_through_pdb() {
    // KRas G12C: Ser17 OG and GDP O2B coordinate Mg2+ (`metalc`).
    let source = mmcif::parse_str(KRAS, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap();
    let stated = coordination_of(&source);
    assert_eq!(stated.len(), 2);
    // PDB's three residue-name columns cannot hold the inhibitor's code,
    // A1L9E, so it is written as the unknown ligand UNL.
    let inhibitor = source_atom(&source, |atom| atom.component_id() == "A1L9E");
    let topology = source.topology();
    let residue = topology.residue_of(inhibitor).unwrap();
    let label = residue.label_comp_id().map(str::to_owned);
    let mut editor = topology.edit();
    editor
        .set_residue_component_ids(residue.index(), label, Some("UNL".to_owned()))
        .unwrap();
    let (topology, map) = editor.finish().unwrap();
    let structure = source.structure().edited(topology, &map, &[]).unwrap();
    let mut edited = PdbSource::structure(&structure);
    edited.provenance = Some(std::slice::from_ref(source.provenance()));
    let (written, report) = pdb::write(edited, Default::default()).unwrap();
    assert!(report.omissions.is_empty(), "{:?}", report.omissions);
    assert_eq!(records(&written, "LINK").len(), 2);
    assert_eq!(coordination_of(&interpretation(&written)), stated);
}

#[test]
fn coordination_the_entry_cannot_state_is_reported() {
    let source = interpretation(RUBREDOXIN);
    let provenance = std::slice::from_ref(source.provenance());
    let iron = source_atom(&source, |atom| atom.atom_name() == "FE");
    let cysteine_6 = source_atom(&source, |atom| {
        atom.atom_name() == "SG" && atom.author_sequence_id() == Some("6")
    });
    let edited = |edit: &dyn Fn(&mut TopologyEditor)| {
        let mut editor = source.topology().edit();
        edit(&mut editor);
        let (topology, map) = editor.finish().unwrap();
        source.structure().edited(topology, &map, &[]).unwrap()
    };

    // A partner the structure no longer has.
    let without_iron = edited(&|editor| {
        editor.delete_atom(iron).unwrap();
    });
    let mut pdb_source = PdbSource::structure(&without_iron);
    pdb_source.provenance = Some(provenance);
    let (written, report) = pdb::write(pdb_source, Default::default()).unwrap();
    assert!(records(&written, "LINK").is_empty());
    assert_eq!(
        report.omissions,
        [WriteOmission::Coordination { records: 4 }]
    );

    // A partner whose atom site the report does not name so.
    let renamed = edited(&|editor| {
        editor.set_author_atom_name(cysteine_6, Some("SX")).unwrap();
    });
    let mut pdb_source2 = PdbSource::structure(&renamed);
    pdb_source2.provenance = Some(provenance);
    let (written, report) = pdb::write(pdb_source2, Default::default()).unwrap();
    assert_eq!(records(&written, "LINK").len(), 3);
    assert!(!written.contains("LINK         SG  CYS A   6"));
    assert_eq!(
        report.omissions,
        [WriteOmission::Coordination { records: 1 }]
    );

    // A chain written as a segment identifier, which LINK cannot name.
    let segmented = edited(&|editor| {
        for chain in source.topology().chains() {
            editor
                .set_chain_identifiers(chain.index(), chain.label_id(), Some("RUBR".to_owned()))
                .unwrap();
        }
    });
    let options = PdbWriteOptions {
        chain_ids: PdbChainIdPolicy::SegmentId,
        ..PdbWriteOptions::default()
    };
    let mut pdb_source3 = PdbSource::structure(&segmented);
    pdb_source3.provenance = Some(provenance);
    let (written, report) = pdb::write(pdb_source3, options).unwrap();
    assert!(records(&written, "LINK").is_empty());
    assert_eq!(
        report.omissions,
        [
            WriteOmission::ChainIds { chains: 1 },
            WriteOmission::Coordination { records: 4 }
        ]
    );

    // Coordination between two metal ions, which a LINK would make a bond.
    let ions = mmcif::parse_str(
        "data_ions
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
HETATM 1 ZN ZN ZN A 1 . 0.000 0.000 0.000 1 A 1
HETATM 2 ZN ZN ZN B 1 . 2.600 0.000 0.000 2 A 1
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_atom_id
metalc1 metalc A ZN ZN B ZN ZN
",
        Default::default(),
    )
    .unwrap()
    .interpret(Default::default())
    .unwrap();
    assert_eq!(ions.provenance().coordination().len(), 1);
    let (written, report) = pdb::write(&ions, Default::default()).unwrap();
    assert!(records(&written, "LINK").is_empty());
    assert_eq!(
        report.omissions,
        [WriteOmission::Coordination { records: 1 }]
    );
    assert_eq!(interpretation(&written).topology().molecule_count(), 2);

    // One report per structure.
    let mut pdb_source4 = PdbSource::structure(source.structure());
    pdb_source4.provenance = Some(&[]);
    let error = pdb::write(pdb_source4, Default::default()).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Inconsistent);
    assert_eq!(
        issue(&error),
        &PdbWriteErrorKind::ProvenanceCountMismatch(LengthMismatch::new(
            Countable::Provenance,
            1,
            0
        ))
    );
    assert_eq!(
        error.message(),
        "There are 0 provenance records instead of 1."
    );
}

#[test]
fn coordination_link_records_would_not_select_is_reported() {
    // CONECT names atoms by serial number, so it can state coordination to
    // water 10 beside water 10A. A LINK with a blank insertion code names
    // both, so readers would resolve neither.
    let record = |serial: u32, name: &str, residue: &str, sequence: &str, x: f64, element: &str| {
        format!(
            "HETATM{serial:>5} {name:<4} {residue:>3} A{sequence:>5}   {x:>8.3}{:>8.3}{:>8.3}  1.00  0.00          {element:>2}\n",
            0.0, 0.0
        )
    };
    let text = [
        record(1, "ZN", "ZN", "1 ", 0.0, "ZN"),
        record(2, " O", "HOH", "10 ", 2.1, "O"),
        record(3, " O", "HOH", "10A", 9.0, "O"),
        "CONECT    1    2\nCONECT    2    1\nEND\n".to_owned(),
    ]
    .concat();
    let source = interpretation(&text);
    assert_eq!(source.provenance().coordination().len(), 1);
    let (written, report) = pdb::write(&source, Default::default()).unwrap();
    assert!(records(&written, "LINK").is_empty());
    assert_eq!(
        report.omissions,
        [WriteOmission::Coordination { records: 1 }]
    );

    // Without water 10A the record selects its water alone.
    let text = text
        .lines()
        .filter(|line| !line.contains("10A"))
        .map(|line| format!("{line}\n"))
        .collect::<String>();
    let source = interpretation(&text);
    let (written, report) = pdb::write(&source, Default::default()).unwrap();
    assert_eq!(records(&written, "LINK").len(), 1);
    assert!(report.omissions.is_empty());
    assert_eq!(
        coordination_of(&interpretation(&written)),
        coordination_of(&source)
    );
}

#[test]
fn structure_sets_state_the_coordination_every_geometry_states() {
    // The same entry without its first LINK record and its CONECT records,
    // which list the coordination again, states three of the four
    // iron-sulfur records.
    let full = interpretation(RUBREDOXIN);
    let first_link = RUBREDOXIN
        .lines()
        .position(|line| line.starts_with("LINK"))
        .unwrap();
    let partial = interpretation(
        &RUBREDOXIN
            .lines()
            .enumerate()
            .filter(|&(index, line)| index != first_link && !line.starts_with("CONECT"))
            .map(|(_, line)| format!("{line}\n"))
            .collect::<String>(),
    );
    assert_eq!(coordination_of(&partial).len(), 3);
    assert_eq!(
        partial.structure().atom_count(),
        full.structure().atom_count()
    );

    let set = geometries(
        full.structure().shared_topology(),
        [full.structure(), partial.structure()]
            .map(|structure| structure.as_structure_view().positions().clone()),
    );
    let options = PdbWriteOptions::default();

    // LINK records belong to the entry, so geometries that agree keep them all.
    let agreeing = [full.provenance().clone(), full.provenance().clone()];
    let mut pdb_source = PdbSource::structure_set(&set);
    pdb_source.provenance = Some(&agreeing);
    let (written, report) = pdb::write(pdb_source, options.clone()).unwrap();
    assert_eq!(records(&written, "LINK").len(), 4);
    // They are the entry's own four records.
    let source_links = RUBREDOXIN
        .lines()
        .filter(|line| line.starts_with("LINK"))
        .map(str::trim_end)
        .collect::<Vec<_>>();
    assert_eq!(records(&written, "LINK"), source_links);
    assert_eq!(records(&written, "MODEL").len(), 2);
    assert!(written.find("LINK") < written.find("MODEL"));
    assert!(!report
        .omissions
        .iter()
        .any(|omission| matches!(omission, WriteOmission::Coordination { .. })));

    // A record one geometry does not state is left out of the entry.
    let differing = [full.provenance().clone(), partial.provenance().clone()];
    let mut pdb_source2 = PdbSource::structure_set(&set);
    pdb_source2.provenance = Some(&differing);
    let (written, report) = pdb::write(pdb_source2, options.clone()).unwrap();
    assert_eq!(records(&written, "LINK").len(), 3);
    assert_eq!(records(&written, "LINK"), source_links[1..]);
    let differing_written = written.clone();
    assert!(report
        .omissions
        .contains(&WriteOmission::Coordination { records: 1 }));
    let reread = pdb::parse_str(&written, Default::default())
        .unwrap()
        .interpret_structure_set(Default::default())
        .unwrap();
    assert_eq!(reread.structure_set().len(), 2);
    for (geometry, source) in reread.structure_set().iter().zip(&set) {
        assert_eq!(geometry.positions(), source.positions());
    }
    for provenance in reread.provenance() {
        assert_eq!(
            coordination(reread.structure_set().topology(), provenance),
            coordination_of(&partial)
        );
    }
    // The order of the provenance does not matter.
    let reversed = [partial.provenance().clone(), full.provenance().clone()];
    let mut pdb_source3 = PdbSource::structure_set(&set);
    pdb_source3.provenance = Some(&reversed);
    let written = pdb::write(pdb_source3, options.clone()).unwrap().0;
    assert_eq!(records(&written, "LINK").len(), 3);
    assert_eq!(written, differing_written);

    let mut pdb_source4 = PdbSource::structure_set(&set);
    pdb_source4.provenance = Some(std::slice::from_ref(full.provenance()));
    let error = pdb::write(pdb_source4, options).unwrap_err();
    assert_eq!(
        issue(&error),
        &PdbWriteErrorKind::ProvenanceCountMismatch(LengthMismatch::new(
            Countable::Provenance,
            2,
            1
        ))
    );
}

#[test]
fn writing_grows_linearly_with_a_molecule_s_atoms() {
    // A per-atom pass over the atom's whole molecule makes four times the
    // atoms cost sixteen times the time; linear writing costs four. The
    // chain is one molecule of four-carbon residues, and the best of five
    // runs keeps scheduling noise out of the ratio.
    let best = |carbons: usize| {
        let mut text = String::new();
        for index in 0..carbons {
            let name = format!(" C{}", index % 4 + 1);
            text += &format!(
                "HETATM{:>5} {name:<4} UNL A{:>4}    {:>8.3}{:>8.3}{:>8.3}  1.00  0.00           C\n",
                index + 1,
                index / 4 + 1,
                (index % 1000) as f64 * 1.5,
                (index / 1000) as f64 * 1.5,
                0.0,
            );
        }
        for index in 1..carbons {
            text += &format!("CONECT{index:>5}{:>5}\n", index + 1);
        }
        let read = pdb::parse_str(&text, Default::default())
            .unwrap()
            .interpret(Default::default())
            .unwrap();
        assert_eq!(read.structure().topology().molecule_count(), 1);
        let options = PdbWriteOptions {
            implicit_hydrogens: UnrepresentablePolicy::Omit,
            ..PdbWriteOptions::default()
        };
        (0..5)
            .map(|_| {
                let start = std::time::Instant::now();
                pdb::write(read.structure(), options.clone()).unwrap();
                start.elapsed()
            })
            .min()
            .unwrap()
    };
    let (small, large) = (best(1_000), best(4_000));
    let ratio = large.as_secs_f64() / small.as_secs_f64();
    assert!(
        ratio < 10.0,
        "{small:?} for 1,000 atoms, {large:?} for 4,000"
    );
}

#[test]
fn waters_built_from_smiles_take_the_names_of_the_water_template() {
    let topology = smiles::read("[H]O[H].[H]O[H]", &Default::default())
        .unwrap()
        .topology;
    let points = [
        Point3::new(0.96, 0.0, 0.0),
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(-0.24, 0.93, 0.0),
        Point3::new(5.96, 0.0, 0.0),
        Point3::new(5.0, 0.0, 0.0),
        Point3::new(4.76, 0.93, 0.0),
    ];
    let structure = Structure::new(topology, Positions::from_angstrom(points).unwrap()).unwrap();
    let options = PdbWriteOptions {
        implicit_hydrogens: UnrepresentablePolicy::Omit,
        ..PdbWriteOptions::default()
    };
    let (text, _) = pdb::write(&structure, options).unwrap();
    let names = text
        .lines()
        .filter(|line| line.starts_with("HETATM"))
        .map(|line| (line[12..16].trim(), &line[17..20]))
        .collect::<Vec<_>>();
    let water = [("H1", "HOH"), ("O", "HOH"), ("H2", "HOH")];
    assert_eq!(names, [water, water].concat());

    let read = interpret(&text);
    let topology = read.topology();
    assert_eq!(topology.bonds().len(), 4, "{text}");
    let classes = topology.molecules().map(|molecule| molecule.class());
    assert_eq!(classes.collect::<Vec<_>>(), [MoleculeClass::Water; 2]);
}
