use kekule::diagnostics::{
    AnalysisError, AnalysisErrorKind, LimitExceeded, Resource, TopologyMismatch,
};
use kekule::dssp::{self, DsspChainBreak, DsspLimits, DsspOptions, DsspSecondaryStructure};
use kekule::formats::{ModelSelection, StructureInterpretOptions};
use kekule::mmcif;
use kekule::parallel::Run;
use kekule::topology::{AtomIndex, ResidueIndex};

use crate::errors::{analysis_kind, assert_analysis_error};
use crate::support::{Interleaved, Reversed};

const CRAMBIN_MMCIF: &str = include_str!("../fixtures/mmcif/1CRN.cif");

fn crambin_structure() -> kekule::structure::Structure {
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
    use kekule::math::Point3;

    let crambin = crambin_structure();
    let count = 10_000;
    let waters = kekule::smiles::read(&vec!["O"; count].join("."), &Default::default())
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
    use kekule::math::Point3;
    use kekule::structure::{Positions, Structure};

    for (labels, authors) in [(true, false), (false, true), (false, false)] {
        // Two glycine backbones, then a water, all in chain A.
        let source = kekule::smiles::read("NCC=O.NCC=O.O", &Default::default())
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

const ADENYLATE_KINASE_MMCIF: &str = include_str!("../fixtures/mmcif/1AKE.cif");

fn adenylate_kinase_structure() -> kekule::structure::Structure {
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
fn tiled(structure: &kekule::structure::Structure, copies: usize) -> kekule::structure::Structure {
    use kekule::math::Point3;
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
    let mut editor = kekule::topology::TopologyEditor::new();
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
    let positions =
        kekule::structure::Positions::from_nm(points).expect("translated positions stay finite");
    kekule::structure::Structure::new(topology, positions).expect("one position per atom")
}

/// Assigns `structure` on `threads` scoped threads.
fn assign_on_threads(
    structure: &kekule::structure::Structure,
    options: DsspOptions,
    threads: usize,
) -> Result<kekule::dssp::DsspResult, AnalysisError> {
    let executor = kekule::parallel::ScopedThreads::new(
        std::num::NonZeroUsize::new(threads).expect("nonzero thread count"),
    );
    dssp::assign_with(structure, options, Run::new().with_executor(&executor))
}

/// One backbone atom of the analyzed residue at `index`.
fn backbone_atom(
    structure: &kekule::structure::Structure,
    index: usize,
    atom: &str,
) -> kekule::topology::AtomIndex {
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
        let serial =
            dssp::assign(&structure, DsspOptions::default()).expect("tiled structure analyzes");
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
        let expected = dssp::assign(&structure, options);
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
        let serial = dssp::assign(structure, DsspOptions::default());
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
    structure: &kekule::structure::Structure,
    index: usize,
    atom: &str,
    offset: f64,
) -> kekule::structure::Structure {
    let atom = backbone_atom(structure, index, atom);
    let mut moved = structure.clone();
    let mut position = moved.position(atom).unwrap();
    position.x += offset / 10.0;
    moved.set_position(atom, position).unwrap();
    moved
}

#[test]
fn dssp_plan_assigns_every_structure_of_its_layout_as_assign_does() {
    use kekule::dssp::DsspPlan;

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
    let threads = kekule::parallel::ScopedThreads::new(std::num::NonZeroUsize::new(3).unwrap());
    for options in options {
        let plan = DsspPlan::new(structure.shared_topology(), options);
        assert_eq!(plan.options(), options);
        assert!(plan.topology().shares_layout(structure.topology()));
        // Plans prepared on other executors assign as the serial plan does.
        let prepared_on = |executor: &dyn kekule::parallel::Executor| {
            let run = Run::new().with_executor(executor);
            DsspPlan::new_with(structure.shared_topology(), options, run).unwrap()
        };
        let parallel_plans = [prepared_on(&Reversed(4)), prepared_on(&threads)];
        for (index, frame) in frames.iter().enumerate() {
            let expected = dssp::assign(frame, options);
            assert_eq!(plan.assign(frame), expected, "frame {index}, {options:?}");
            for parallel in &parallel_plans {
                assert_eq!(parallel.options(), options);
                assert!(parallel.topology().shares_layout(structure.topology()));
                assert_eq!(
                    parallel.assign_with(frame, Run::new().with_executor(&threads)),
                    expected,
                    "frame {index}, {options:?}, prepared on several threads"
                );
            }
            assert_eq!(
                plan.assign_with(frame, Run::new().with_executor(&Reversed(4))),
                expected,
                "frame {index}, {options:?}"
            );
            assert_eq!(
                plan.assign_with(frame, Run::new().with_executor(&threads)),
                expected,
                "frame {index}, {options:?}, 3 threads"
            );
        }
    }
    assert_ne!(dssp::assign(&frames[1], DsspOptions::default()), Ok(serial));

    let reversed = DsspPlan::new(structure.shared_topology(), DsspOptions::default());
    assert_eq!(
        reversed.assign_with(&structure, Run::new().with_executor(&Reversed(5))),
        dssp::assign(&structure, DsspOptions::default())
    );
}

#[test]
fn dssp_runs_report_their_stages_and_stop_when_cancelled() {
    use kekule::diagnostics::{Cancellation, Cancelled};
    use kekule::dssp::DsspPlan;
    use kekule::parallel::Progress;
    use std::sync::Mutex;

    let structure = adenylate_kinase_structure();
    let serial = dssp::assign(&structure, DsspOptions::default());
    let reports = Mutex::new(Vec::new());
    let progress = |progress: Progress| reports.lock().unwrap().push(progress);
    let run = Run::new()
        .with_executor(&Reversed(3))
        .with_progress(&progress);
    assert_eq!(
        dssp::assign_with(&structure, DsspOptions::default(), run),
        serial
    );
    let stages = std::mem::take(&mut *reports.lock().unwrap());
    assert_eq!(
        stages,
        (0..=5)
            .map(|done| Progress::new(done, 5))
            .collect::<Vec<_>>()
    );

    let cancellation = Cancellation::new(|| true);
    let cancelled = Run::new().with_cancellation(&cancellation);
    let error = dssp::assign_with(&structure, DsspOptions::default(), cancelled).unwrap_err();
    assert_eq!(error.kind(), &AnalysisErrorKind::Cancelled, "{error:?}");
    assert_eq!(error.to_string(), "DSSP assignment stopped.");
    assert!(std::error::Error::source(&error).is_some_and(|source| source.is::<Cancelled>()));
    let plan = DsspPlan::new(structure.shared_topology(), DsspOptions::default());
    assert!(matches!(
        analysis_kind(plan.assign_with(&structure, cancelled)),
        AnalysisErrorKind::Cancelled
    ));
    assert!(DsspPlan::new_with(
        structure.shared_topology(),
        DsspOptions::default(),
        cancelled
    )
    .is_err());

    // Requested after the first poll, before preparing reads the topology:
    // only a poll inside preparation stops it, on every executor.
    let threads = kekule::parallel::ScopedThreads::new(std::num::NonZeroUsize::new(3).unwrap());
    let executors: [&dyn kekule::parallel::Executor; 2] = [&Reversed(3), &threads];
    for executor in executors {
        let polls = std::sync::atomic::AtomicUsize::new(0);
        let cancellation = Cancellation::new(move || {
            polls.fetch_add(1, std::sync::atomic::Ordering::Relaxed) >= 1
        });
        let run = Run::new()
            .with_executor(executor)
            .with_cancellation(&cancellation);
        assert!(
            DsspPlan::new_with(structure.shared_topology(), DsspOptions::default(), run).is_err()
        );
    }
}

#[test]
fn dssp_stops_inside_the_bond_and_sheet_stages_once_cancelled() {
    use kekule::diagnostics::Cancellation;
    use kekule::parallel::{Progress, ScopedThreads};
    use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
    use std::sync::Arc;

    let structure = tiled(&adenylate_kinase_structure(), 8);
    let threads = ScopedThreads::new(std::num::NonZeroUsize::new(4).unwrap());
    let executors: [&dyn kekule::parallel::Executor; 3] = [
        &ScopedThreads::new(std::num::NonZeroUsize::MIN),
        &Reversed(3),
        &threads,
    ];
    // Stage 1 done starts the hydrogen bonds; stage 2 done, the sheets.
    for stage in [1, 2] {
        for executor in executors {
            let done = Arc::new(AtomicU64::new(0));
            let progress = {
                let done = Arc::clone(&done);
                move |progress: Progress| done.store(progress.completed(), Ordering::Relaxed)
            };
            // Requested at the second poll after `stage` is reported: the
            // stage's own poll passes, so only a poll inside the next stage's
            // kernel stops it, before it reports.
            let polls = Arc::new(AtomicUsize::new(0));
            let cancellation = {
                let done = Arc::clone(&done);
                Cancellation::new(move || {
                    done.load(Ordering::Relaxed) == stage
                        && polls.fetch_add(1, Ordering::Relaxed) >= 1
                })
            };
            let run = Run::new()
                .with_executor(executor)
                .with_cancellation(&cancellation)
                .with_progress(&progress);
            assert!(matches!(
                analysis_kind(dssp::assign_with(&structure, DsspOptions::default(), run)),
                AnalysisErrorKind::Cancelled
            ));
            assert_eq!(done.load(Ordering::Relaxed), stage);
        }
    }
}

#[test]
fn dssp_plan_rejects_structures_of_another_layout() {
    use kekule::dssp::DsspPlan;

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
            let executor = kekule::parallel::ScopedThreads::new(
                std::num::NonZeroUsize::new(threads).expect("nonzero thread count"),
            );
            let run = Run::new().with_executor(&executor);
            let plan = kekule::dssp::DsspPlan::new_with(structure.shared_topology(), options, run)
                .unwrap();
            for (name, assign) in [
                (
                    "",
                    &(|| dssp::assign_with(&structure, options, run)) as &dyn Fn() -> _,
                ),
                (" plan", &|| plan.assign_with(&structure, run)),
            ] {
                let mut times = (0..runs)
                    .map(|_| {
                        let start = std::time::Instant::now();
                        let result = assign().unwrap();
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

#[test]
fn dssp_executors_return_the_serial_result_in_any_work_order() {
    let structure = tiled(&adenylate_kinase_structure(), 8);
    let serial = dssp::assign(&structure, DsspOptions::default()).unwrap();
    let limited = DsspOptions {
        limits: DsspLimits {
            max_candidate_pairs: serial.report().candidate_hydrogen_bond_pairs / 2,
            ..DsspLimits::default()
        },
        ..DsspOptions::default()
    };
    let executors: [&dyn kekule::parallel::Executor; 3] =
        [&Reversed(3), &Reversed(16), &Interleaved];
    for executor in executors {
        let run = Run::new().with_executor(executor);
        assert_eq!(
            dssp::assign_with(&structure, DsspOptions::default(), run).unwrap(),
            serial
        );
        assert_eq!(
            dssp::assign_with(&structure, limited, run),
            dssp::assign(&structure, limited)
        );
    }
}

#[test]
fn scoped_threads_pass_a_work_item_panic_to_the_caller() {
    use kekule::parallel::{Executor, ScopedThreads};
    use std::sync::atomic::{AtomicUsize, Ordering};

    for threads in [1, 2, 4, 16] {
        let executor = ScopedThreads::new(std::num::NonZeroUsize::new(threads).unwrap());
        // Item 0 runs on the calling thread; item 5 on a spawned one when
        // there are several.
        for failing in [0, 5] {
            let ran = AtomicUsize::new(0);
            let panic = std::panic::catch_unwind(|| {
                executor.run(8, &|index| {
                    ran.fetch_add(1, Ordering::Relaxed);
                    assert_ne!(index, failing, "work item {index} fails");
                });
            })
            .expect_err("the work item panic reaches the caller");
            let message = panic
                .downcast_ref::<String>()
                .expect("formatted panic message");
            assert!(
                message.contains(&format!("work item {failing} fails")),
                "{message}"
            );
            assert!(ran.into_inner() >= 1);
        }
        let ran = AtomicUsize::new(0);
        executor.run(8, &|_| {
            ran.fetch_add(1, Ordering::Relaxed);
        });
        assert_eq!(ran.into_inner(), 8, "{threads} threads run every item once");
    }
}
