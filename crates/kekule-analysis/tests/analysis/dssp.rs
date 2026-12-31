use kekule_analysis::diagnostics::{AnalysisError, AnalysisErrorKind};
use kekule_analysis::dssp::{
    self, DsspChainBreak, DsspLimits, DsspOptions, DsspSecondaryStructure,
};
use kekule_core::diagnostics::{LimitExceeded, Resource, TopologyMismatch};
use kekule_core::topology::{AtomIndex, ResidueIndex};
use kekule_io::formats::{ModelSelection, StructureInterpretOptions};
use kekule_io::mmcif;

use crate::errors::{analysis_kind, assert_analysis_error};
use crate::support::on_threads;

const CRAMBIN_MMCIF: &str = include_str!("../../../kekule/tests/fixtures/mmcif/1CRN.cif");

fn crambin_structure() -> kekule_core::structure::Structure {
    let document = mmcif::parse_str(CRAMBIN_MMCIF, Default::default())
        .expect("checked-in RCSB 1CRN fixture parses");
    document
        .interpret(StructureInterpretOptions {
            model_selection: ModelSelection::First,
            ..StructureInterpretOptions::default()
        })
        .expect("checked-in RCSB 1CRN fixture interprets")
        .into_structure()
}

#[test]
fn dssp_matches_biopython_mkdssp_4_6_1_for_crambin() {
    let structure = crambin_structure();
    let result = dssp::assign(&structure, DsspOptions::default())
        .expect("crambin has an analyzable protein backbone");
    let residues = result.residues().collect::<Vec<_>>();
    let codes = residues
        .iter()
        .map(|residue| residue.secondary_structure.code())
        .collect::<String>();

    assert_eq!(residues.len(), 46);
    let first_key: ResidueIndex = residues[0].key;
    assert!(result.get(first_key).is_some());
    assert_eq!(codes, " EE SSHHHHHHHHHHHTTT  HHHHHHHHS EE SSS   GGG  ");
    assert_eq!(residues[0].chain_break, DsspChainBreak::NewChain);
    assert_eq!(
        residues[1].secondary_structure,
        DsspSecondaryStructure::ExtendedStrand
    );
    assert!((residues[1].phi.expect("defined phi").as_degrees() - -107.8).abs() < 0.15);
    assert!((residues[1].psi.expect("defined psi").as_degrees() - 144.3).abs() < 0.15);

    let residue_three = residues[2];
    let strongest_acceptor = residue_three.acceptors[0].expect("reference acceptor");
    let strongest_donor = residue_three.donors[0].expect("reference donor");
    assert_eq!(
        result
            .get(strongest_acceptor.partner)
            .expect("acceptor partner is in the result")
            .source
            .label_sequence_id,
        Some(33)
    );
    assert!((strongest_acceptor.energy.as_kcal_per_mol() - -2.4).abs() < 0.05);
    assert_eq!(
        result
            .get(strongest_donor.partner)
            .expect("donor partner is in the result")
            .source
            .label_sequence_id,
        Some(33)
    );
    assert!((strongest_donor.energy.as_kcal_per_mol() - -2.8).abs() < 0.05);
}

#[test]
fn dssp_is_a_coordinate_snapshot_and_does_not_mutate_the_structure() {
    let mut structure = crambin_structure();
    let before = structure.clone();
    let assigned = dssp::assign(&structure, DsspOptions::default()).expect("initial assignment");
    assert_eq!(structure, before);

    let first_atom = AtomIndex::new(0);
    let mut position = structure.position(first_atom).expect("first position");
    position.x += 0.25;
    structure
        .set_position(first_atom, position)
        .expect("finite coordinate update");

    assert_eq!(assigned.residues().count(), 46);
    assert_ne!(structure, before);
}

#[test]
fn dssp_rejects_invalid_options_and_residue_limits() {
    let structure = crambin_structure();
    assert_analysis_error(
        dssp::assign(
            &structure,
            DsspOptions {
                min_polyproline_stretch: 4,
                ..DsspOptions::default()
            },
        ),
        AnalysisErrorKind::InvalidOption,
        "The polyproline-II stretch is 4. Use 2 or 3.",
    );

    let options = DsspOptions {
        limits: DsspLimits {
            max_residues: 2,
            ..DsspLimits::default()
        },
        ..DsspOptions::default()
    };
    let limit = LimitExceeded::first_beyond(Resource::Residues, 2);
    assert_analysis_error(
        dssp::assign(&structure, options),
        AnalysisErrorKind::Limit(limit),
        &format!("DSSP exceeded its {}.", limit.describe()),
    );

    let options = DsspOptions {
        limits: DsspLimits {
            max_candidate_pairs: 0,
            ..DsspLimits::default()
        },
        ..DsspOptions::default()
    };
    let limit = LimitExceeded::first_beyond(Resource::CandidatePairs, 0);
    assert_analysis_error(
        dssp::assign(&structure, options),
        AnalysisErrorKind::Limit(limit),
        &format!("DSSP exceeded its {}.", limit.describe()),
    );

    let options = DsspOptions {
        limits: DsspLimits {
            max_ladders: 0,
            ..DsspLimits::default()
        },
        ..DsspOptions::default()
    };
    let limit = LimitExceeded::first_beyond(Resource::Ladders, 0);
    assert_analysis_error(
        dssp::assign(&structure, options),
        AnalysisErrorKind::Limit(limit),
        &format!("DSSP exceeded its {}.", limit.describe()),
    );
}

#[test]
fn dssp_rejects_coordinates_outside_its_spatial_index_range_without_panicking() {
    let mut structure = crambin_structure();
    let first_atom = AtomIndex::new(0);
    let mut position = structure.position(first_atom).expect("first position");
    position.x = f32::MAX as f64;
    structure
        .set_position(first_atom, position)
        .expect("coordinate remains finite in the structure");

    assert!(matches!(
        analysis_kind(dssp::assign(&structure, DsspOptions::default())),
        AnalysisErrorKind::CoordinateOutOfRange { .. }
    ));
}

#[test]
fn dssp_codes_cover_the_complete_dssp4_alphabet() {
    let codes = DsspSecondaryStructure::ALL.map(DsspSecondaryStructure::code);
    assert_eq!(codes, [' ', 'H', 'B', 'E', 'G', 'I', 'P', 'T', 'S']);
    for code in codes {
        assert_eq!(DsspSecondaryStructure::try_from(code).unwrap().code(), code);
    }
    assert_eq!(
        DsspSecondaryStructure::try_from('-').unwrap(),
        DsspSecondaryStructure::Loop
    );
    assert_eq!(
        analysis_kind(DsspSecondaryStructure::try_from('X')),
        AnalysisErrorKind::InvalidCode { code: 'X' }
    );
}

#[test]
fn dssp_analyzes_canonical_amino_acids_without_label_sequence_numbers() {
    let reference = dssp::assign(&crambin_structure(), DsspOptions::default()).unwrap();
    let source = CRAMBIN_MMCIF.replace("_atom_site.label_seq_id", "_atom_site.audit_sequence");
    let document = mmcif::parse_str(&source, Default::default()).unwrap();
    let structure = document
        .interpret(StructureInterpretOptions {
            model_selection: ModelSelection::First,
            ..StructureInterpretOptions::default()
        })
        .unwrap()
        .into_structure();
    assert!(structure
        .topology()
        .residues()
        .all(|residue| residue.label_seq_id().is_none()));
    let assigned = dssp::assign(&structure, DsspOptions::default()).unwrap();
    assert_eq!(assigned.statistics(), reference.statistics());
    for (actual, expected) in assigned.residues().zip(reference.residues()) {
        assert_eq!(
            actual.source.author_sequence_id,
            expected.source.author_sequence_id
        );
        assert_eq!(actual.secondary_structure, expected.secondary_structure);
        assert_eq!(actual.phi, expected.phi);
        assert_eq!(actual.psi, expected.psi);
        assert_eq!(actual.kappa, expected.kappa);
    }
}

#[test]
fn dssp_molecule_membership_handles_many_solvent_molecules() {
    use kekule_core::math::Point3;

    let crambin = crambin_structure();
    let count = 10_000;
    let waters = kekule_chem::smiles::read(&vec!["O"; count].join("."), &Default::default())
        .unwrap()
        .topology;
    let mut editor = crambin.topology().edit();
    let appended = editor.append(&waters).unwrap();
    let chain = editor.add_chain("water", None).unwrap();
    let mut ignored = Vec::new();
    for index in 0..count {
        let oxygen = appended.atom(AtomIndex::new(index as u32)).unwrap();
        if index % 11 == 0 {
            ignored.push(oxygen);
        } else {
            let residue = editor.add_residue(chain, "HOH", None, None, None).unwrap();
            editor.set_atom_residue(oxygen, Some(residue)).unwrap();
        }
    }
    let (topology, map) = editor.finish().unwrap();
    let ignored = ignored
        .into_iter()
        .map(|oxygen| {
            topology
                .molecule_of(map.atom(oxygen).unwrap())
                .unwrap()
                .index()
        })
        .collect::<Vec<_>>();
    let structure = crambin
        .edited(topology, &map, &vec![Point3::new(10., 10., 10.); count])
        .unwrap();
    let result = dssp::assign(&structure, DsspOptions::default()).unwrap();
    assert_eq!(result.report().molecules_without_residues, ignored);
    assert_eq!(result.statistics().analyzed_residues, 46);
    assert_eq!(result.report().non_peptide_residues, count - ignored.len());
}

#[test]
fn dssp_numbering_fallback_is_independent_of_unlabeled_solvent_in_the_chain() {
    use kekule_core::math::Point3;
    use kekule_core::structure::{Positions, Structure};

    for (labels, authors) in [(true, false), (false, true), (false, false)] {
        // Two glycine backbones, then a water, all in chain A.
        let source = kekule_chem::smiles::read("NCC=O.NCC=O.O", &Default::default())
            .unwrap()
            .topology;
        let mut editor = source.edit();
        let chain = editor.add_chain("A", None).unwrap();
        let mut points = Vec::new();
        // The first atom of each residue, which names it once published.
        let mut keys = Vec::new();
        for (copy, sequence) in [2, 1].into_iter().enumerate() {
            let residue = editor
                .add_residue(
                    chain,
                    "GLY",
                    labels.then_some(sequence),
                    authors.then(|| sequence.to_string()),
                    None,
                )
                .unwrap();
            let atoms = (4 * copy..4 * copy + 4).map(|atom| AtomIndex::new(atom as u32));
            keys.push(AtomIndex::new(4 * copy as u32));
            for (atom, name) in atoms.zip(["N", "CA", "C", "O"]) {
                editor.set_atom_residue(atom, Some(residue)).unwrap();
                editor.set_label_atom_name(atom, Some(name)).unwrap();
            }
            let shift = f64::from(sequence - 1) * 3.;
            points.extend(
                [(0., 0.), (1.4, 0.), (2., 1.2), (3.1, 1.3)]
                    .map(|(x, y)| Point3::new(x + shift, y, 0.)),
            );
        }
        let residue = editor.add_residue(chain, "HOH", None, None, None).unwrap();
        editor
            .set_atom_residue(AtomIndex::new(8), Some(residue))
            .unwrap();
        points.push(Point3::new(100., 0., 0.));
        let (topology, map) = editor.finish().unwrap();
        let mut keys = keys
            .into_iter()
            .map(|atom| {
                topology
                    .residue_of(map.atom(atom).unwrap())
                    .unwrap()
                    .index()
            })
            .collect::<Vec<_>>();
        let structure =
            Structure::new(topology, Positions::from_angstrom(points).unwrap()).unwrap();
        let result = dssp::assign(&structure, DsspOptions::default()).unwrap();
        if labels || authors {
            keys.reverse();
        }
        assert_eq!(
            result
                .residues()
                .map(|residue| residue.key)
                .collect::<Vec<_>>(),
            keys
        );
        assert_eq!(result.report().non_peptide_residues, 1);
    }
}

const ADENYLATE_KINASE_MMCIF: &str = include_str!("../../../kekule/tests/fixtures/mmcif/1AKE.cif");

fn adenylate_kinase_structure() -> kekule_core::structure::Structure {
    mmcif::parse_str(ADENYLATE_KINASE_MMCIF, Default::default())
        .expect("checked-in RCSB 1AKE fixture parses")
        .interpret(StructureInterpretOptions {
            model_selection: ModelSelection::First,
            ..StructureInterpretOptions::default()
        })
        .expect("checked-in RCSB 1AKE fixture interprets")
        .into_structure()
}

/// `copies` copies of `structure` on a cubic lattice whose spacing is the
/// structure's largest extent, so neighboring copies touch: residues of
/// different copies become hydrogen-bond candidates, and copies repeat chain
/// labels.
fn tiled(
    structure: &kekule_core::structure::Structure,
    copies: usize,
) -> kekule_core::structure::Structure {
    use kekule_core::math::Point3;
    let positions = structure.positions().values();
    let points = positions;
    let (low, high) = points.iter().fold(
        (
            Point3::new(f64::MAX, f64::MAX, f64::MAX),
            Point3::new(f64::MIN, f64::MIN, f64::MIN),
        ),
        |(low, high), point| {
            (
                Point3::new(low.x.min(point.x), low.y.min(point.y), low.z.min(point.z)),
                Point3::new(
                    high.x.max(point.x),
                    high.y.max(point.y),
                    high.z.max(point.z),
                ),
            )
        },
    );
    let spacing = (high.x - low.x).max(high.y - low.y).max(high.z - low.z);
    let side = (copies as f64).cbrt().ceil() as usize;
    let mut editor = kekule_core::topology::TopologyEditor::new();
    let mut points = Vec::with_capacity(positions.len() * copies);
    for copy in 0..copies {
        let [x, y, z] =
            [copy % side, copy / side % side, copy / side / side].map(|step| step as f64 * spacing);
        editor
            .append(structure.topology())
            .expect("copies fit in one topology");
        points.extend(
            positions
                .iter()
                .map(|point| Point3::new(point.x + x, point.y + y, point.z + z)),
        );
    }
    let (topology, _) = editor.finish().expect("appended copies form a topology");
    let positions = kekule_core::structure::Positions::from_nm(points)
        .expect("translated positions stay finite");
    kekule_core::structure::Structure::new(topology, positions).expect("one position per atom")
}

/// Assigns `structure` on a rayon pool of `threads` threads.
fn assign_on_threads(
    structure: &kekule_core::structure::Structure,
    options: DsspOptions,
    threads: usize,
) -> Result<kekule_analysis::dssp::DsspResult, AnalysisError> {
    on_threads(threads, || dssp::assign(structure, options))
}

/// One backbone atom of the analyzed residue at `index`.
fn backbone_atom(
    structure: &kekule_core::structure::Structure,
    index: usize,
    atom: &str,
) -> kekule_core::topology::AtomIndex {
    let residue = dssp::assign(structure, DsspOptions::default())
        .expect("unmodified structure is analyzable")
        .residues()
        .nth(index)
        .expect("residue index within the result")
        .key;
    structure
        .topology()
        .residue(residue)
        .expect("analyzed residue is in the hierarchy")
        .atom_by_label_name(atom)
        .expect("analyzed residues have every backbone atom")
}

#[test]
fn dssp_threads_return_the_serial_result() {
    for structure in [
        tiled(&crambin_structure(), 27),
        tiled(&adenylate_kinase_structure(), 8),
    ] {
        let serial = assign_on_threads(&structure, DsspOptions::default(), 1)
            .expect("tiled structure analyzes");
        // Enough residues for every stage to split across the threads.
        assert!(serial.residues().len() > 1000);
        for threads in [2, 3, 5, 8, 16] {
            let parallel = assign_on_threads(&structure, DsspOptions::default(), threads)
                .expect("tiled structure analyzes");
            assert_eq!(parallel, serial, "{threads} threads");
        }
    }
}

#[test]
fn dssp_threads_report_the_serial_error() {
    let structure = tiled(&adenylate_kinase_structure(), 8);
    let serial = dssp::assign(&structure, DsspOptions::default()).unwrap();
    let pairs = serial.report().candidate_hydrogen_bond_pairs;
    let ladders = serial.report().generated_ladders;
    let residues = serial.statistics().analyzed_residues;
    for limits in [
        DsspLimits {
            max_residues: residues - 1,
            ..DsspLimits::default()
        },
        DsspLimits {
            max_candidate_pairs: 0,
            ..DsspLimits::default()
        },
        DsspLimits {
            max_candidate_pairs: pairs / 2,
            ..DsspLimits::default()
        },
        DsspLimits {
            max_candidate_pairs: pairs - 1,
            ..DsspLimits::default()
        },
        DsspLimits {
            max_ladders: ladders / 2,
            ..DsspLimits::default()
        },
        // Bounds that are met exactly succeed.
        DsspLimits {
            max_residues: residues,
            max_candidate_pairs: pairs,
            max_ladders: ladders,
        },
    ] {
        let options = DsspOptions {
            limits,
            ..DsspOptions::default()
        };
        let expected = assign_on_threads(&structure, options, 1);
        for threads in [2, 7] {
            assert_eq!(assign_on_threads(&structure, options, threads), expected);
        }
    }

    // A degenerate carbonyl early in the table and a coordinate DSSP cannot
    // index later: extraction fails first, as serially.
    let (oxygen, carbon, far) = (
        backbone_atom(&structure, 100, "O"),
        backbone_atom(&structure, 100, "C"),
        backbone_atom(&structure, 3000, "O"),
    );
    let mut carbonyl = structure.clone();
    carbonyl
        .set_position(oxygen, structure.position(carbon).unwrap())
        .unwrap();
    let mut broken = carbonyl.clone();
    let mut position = broken.position(far).unwrap();
    position.x = f32::MAX as f64;
    broken.set_position(far, position).unwrap();
    for (structure, expected) in [(&carbonyl, "degenerate"), (&broken, "out of range")] {
        let serial = assign_on_threads(structure, DsspOptions::default(), 1);
        match (serial.as_ref().map_err(AnalysisError::kind), expected) {
            (Err(AnalysisErrorKind::DegenerateBackboneGeometry { .. }), "degenerate")
            | (Err(AnalysisErrorKind::CoordinateOutOfRange { .. }), "out of range") => {}
            _ => panic!("{expected}: {serial:?}"),
        }
        for threads in [2, 7] {
            assert_eq!(
                assign_on_threads(structure, DsspOptions::default(), threads),
                serial
            );
        }
    }
}

/// The structure with the backbone atom `atom` of analyzed residue `index`
/// moved by `offset` angstroms along x.
fn moved(
    structure: &kekule_core::structure::Structure,
    index: usize,
    atom: &str,
    offset: f64,
) -> kekule_core::structure::Structure {
    let atom = backbone_atom(structure, index, atom);
    let mut moved = structure.clone();
    let mut position = moved.position(atom).unwrap();
    position.x += offset / 10.0;
    moved.set_position(atom, position).unwrap();
    moved
}

#[test]
fn dssp_plan_assigns_every_structure_of_its_layout_as_assign_does() {
    use kekule_analysis::dssp::DsspPlan;

    let structure = tiled(&adenylate_kinase_structure(), 8);
    let serial = dssp::assign(&structure, DsspOptions::default()).unwrap();
    let mut carbonyl = structure.clone();
    carbonyl
        .set_position(
            backbone_atom(&structure, 100, "O"),
            structure
                .position(backbone_atom(&structure, 100, "C"))
                .unwrap(),
        )
        .unwrap();
    // Structures of the plan's layout: the structure, one whose chain breaks
    // where it did not, one with a degenerate carbonyl, and one with a
    // coordinate DSSP cannot index.
    let frames = [
        structure.clone(),
        moved(&structure, 50, "N", 30.0),
        carbonyl,
        moved(&structure, 3000, "O", f32::MAX as f64),
    ];
    let options = [
        DsspOptions::default(),
        DsspOptions {
            min_polyproline_stretch: 2,
            ..DsspOptions::default()
        },
        DsspOptions {
            limits: DsspLimits {
                max_candidate_pairs: serial.report().candidate_hydrogen_bond_pairs / 2,
                ..DsspLimits::default()
            },
            ..DsspOptions::default()
        },
        DsspOptions {
            limits: DsspLimits {
                max_residues: serial.statistics().analyzed_residues / 2,
                ..DsspLimits::default()
            },
            ..DsspOptions::default()
        },
    ];
    for options in options {
        let plan = on_threads(1, || DsspPlan::new(structure.shared_topology(), options));
        assert_eq!(plan.options(), options);
        assert!(plan.topology().shares_layout(structure.topology()));
        // A plan prepared on several threads assigns as the serial plan does.
        let parallel = on_threads(4, || DsspPlan::new(structure.shared_topology(), options));
        assert_eq!(parallel.options(), options);
        assert!(parallel.topology().shares_layout(structure.topology()));
        for (index, frame) in frames.iter().enumerate() {
            let expected = on_threads(1, || dssp::assign(frame, options));
            assert_eq!(
                on_threads(1, || plan.assign(frame)),
                expected,
                "frame {index}, {options:?}"
            );
            assert_eq!(
                on_threads(4, || parallel.assign(frame)),
                expected,
                "frame {index}, {options:?}, prepared and assigned on 4 threads"
            );
            assert_eq!(
                on_threads(4, || plan.assign(frame)),
                expected,
                "frame {index}, {options:?}, 4 threads"
            );
        }
    }
    assert_ne!(dssp::assign(&frames[1], DsspOptions::default()), Ok(serial));
}

#[test]
fn dssp_plan_rejects_structures_of_another_layout() {
    use kekule_analysis::dssp::DsspPlan;

    let structure = adenylate_kinase_structure();
    let plan = DsspPlan::new(structure.shared_topology(), DsspOptions::default());
    // An independently read copy has equal contents but not the same layout.
    let copy = adenylate_kinase_structure();
    assert_eq!(copy.topology(), structure.topology());
    assert!(!copy.topology().shares_layout(structure.topology()));
    for other in [copy, crambin_structure()] {
        assert_analysis_error(
            plan.assign(&other),
            AnalysisErrorKind::TopologyMismatch(TopologyMismatch::Structure),
            "The structure has a different topology layout.",
        );
    }
}

#[test]
#[ignore = "timing of DSSP and DSSP plans on 100k and 1M atoms; run in release with --ignored --nocapture"]
fn dssp_threads_timing_on_a_hundred_thousand_and_a_million_atoms() {
    let base = adenylate_kinase_structure();
    let available = std::thread::available_parallelism().map_or(1, std::num::NonZeroUsize::get);
    for (atoms, runs) in [(100_000_usize, 30), (1_000_000, 5)] {
        let structure = tiled(&base, atoms.div_ceil(base.atom_count()));
        let serial = dssp::assign(&structure, DsspOptions::default()).unwrap();
        let mut report = format!(
            "{} atoms, {} residues:",
            structure.atom_count(),
            serial.residues().len()
        );
        for threads in [1, 2, 4, 6, 8, available] {
            let options = DsspOptions::default();
            let plan = on_threads(threads, || {
                kekule_analysis::dssp::DsspPlan::new(structure.shared_topology(), options)
            });
            for (name, assign) in [
                (
                    "",
                    &(|| dssp::assign(&structure, options)) as &(dyn Fn() -> _ + Sync),
                ),
                (" plan", &|| plan.assign(&structure)),
            ] {
                let mut times = (0..runs)
                    .map(|_| {
                        let start = std::time::Instant::now();
                        let result = on_threads(threads, assign).unwrap();
                        let elapsed = start.elapsed();
                        assert_eq!(result, serial, "{threads} threads{name}");
                        elapsed
                    })
                    .collect::<Vec<_>>();
                times.sort();
                report += &format!(
                    " {threads}{name}: {:.1?} (median {:.1?})",
                    times[0],
                    times[runs / 2]
                );
            }
        }
        eprintln!("{report}");
    }
}
