//! Cooperative cancellation of macromolecular interpretation.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

use kekule_core::diagnostics::{Cancellation, DiagnosticKind, FormatError};
use kekule_core::structure::Structure;
use kekule_io::formats::{
    StructureInterpretOptions, StructureInterpretation, StructureSetInterpretOptions,
    StructureSetInterpretation,
};
use kekule_io::{mmcif, pdb};

const ADENYLATE_KINASE_CIF: &str = include_str!("../../../kekule/tests/fixtures/mmcif/1AKE.cif");
const ADENYLATE_KINASE_PDB: &str = include_str!("../../../kekule/tests/fixtures/pdb/1AKE.pdb");

/// A cancellation requested from the `after`th poll on, counting every poll.
fn requested_after(after: usize) -> (Cancellation, Arc<AtomicUsize>) {
    let polls = Arc::new(AtomicUsize::new(0));
    let counter = Arc::clone(&polls);
    let cancellation =
        Cancellation::new(move || counter.fetch_add(1, Ordering::Relaxed) + 1 >= after);
    (cancellation, polls)
}

/// Whether two independently interpreted structures are equal: every
/// structure is published with its own layout token, so the topologies are
/// compared by content.
fn same_structure(left: &Structure, right: &Structure) -> bool {
    let (left_view, right_view) = (left.as_structure_view(), right.as_structure_view());
    left.topology() == right.topology()
        && left_view.positions() == right_view.positions()
        && left_view.cell() == right_view.cell()
        && left_view.occupancies() == right_view.occupancies()
        && left_view.b_factors() == right_view.b_factors()
}

fn same_interpretation(left: &StructureInterpretation, right: &StructureInterpretation) -> bool {
    left.report() == right.report() && same_structure(left.structure(), right.structure())
}

fn same_structure_set(
    left: &StructureSetInterpretation,
    right: &StructureSetInterpretation,
) -> bool {
    left.reports() == right.reports()
        && left.topology() == right.topology()
        && left.structure_set().len() == right.structure_set().len()
        && left
            .structure_set()
            .iter()
            .zip(right.structure_set().iter())
            .all(|(left, right)| left.payload() == right.payload())
}

/// Asserts that the structure set interpretation of a one-model entry is
/// that model's structure interpretation as its one geometry.
fn assert_one_model_set(set: &StructureSetInterpretation, structure: &StructureInterpretation) {
    assert_eq!(set.structure_set().len(), 1);
    assert_eq!(set.reports(), std::slice::from_ref(structure.report()));
    assert!(same_structure(
        &set.structure_set().get(0).unwrap().to_structure(),
        structure.structure()
    ));
}

/// Runs `interpret` with a check that never turns true, which must not change
/// the result, then with checks that turn true at the first, a middle, and
/// the last poll, each of which must fail with a cancelled error.
fn assert_cancellable<T>(
    interpret: impl Fn(Option<Cancellation>) -> Result<T, FormatError>,
    same: impl Fn(&T, &T) -> bool,
) {
    let expected = interpret(None).unwrap();
    let (never, polls) = requested_after(usize::MAX);
    assert!(same(&interpret(Some(never)).unwrap(), &expected));
    let polls = polls.load(Ordering::Relaxed);
    assert!(polls > 100, "interpretation polled only {polls} times");
    for after in [1, polls / 3, polls / 2, polls] {
        let (cancellation, _) = requested_after(after);
        let Err(error) = interpret(Some(cancellation)) else {
            panic!("poll {after}: interpretation completed after cancellation");
        };
        assert_eq!(
            error.kind(),
            DiagnosticKind::Cancelled,
            "poll {after}: {error}"
        );
        assert!(
            std::error::Error::source(&error)
                .is_some_and(|source| source.is::<kekule_core::diagnostics::Cancelled>()),
            "poll {after}"
        );
    }
}

#[test]
fn mmcif_interpretation_stops_once_cancellation_is_requested() {
    let document = mmcif::parse_str(ADENYLATE_KINASE_CIF, Default::default()).unwrap();
    assert_cancellable(
        |cancellation| {
            document.interpret(StructureInterpretOptions {
                cancellation,
                ..StructureInterpretOptions::default()
            })
        },
        same_interpretation,
    );
    assert_cancellable(
        |cancellation| {
            document.blocks()[0].interpret(StructureInterpretOptions {
                cancellation,
                ..StructureInterpretOptions::default()
            })
        },
        same_interpretation,
    );
}

#[test]
fn mmcif_structure_set_interpretation_stops_once_cancellation_is_requested() {
    let document = mmcif::parse_str(ADENYLATE_KINASE_CIF, Default::default()).unwrap();
    // The one-model entry is a set of its one structure, document and block
    // alike.
    let structure = document.interpret(Default::default()).unwrap();
    for interpretation in [
        document.interpret_structure_set(Default::default()),
        document.blocks()[0].interpret_structure_set(Default::default()),
    ] {
        assert_one_model_set(&interpretation.unwrap(), &structure);
    }
    assert_cancellable(
        |cancellation| {
            document.interpret_structure_set(StructureSetInterpretOptions {
                cancellation,
                ..StructureSetInterpretOptions::default()
            })
        },
        same_structure_set,
    );
    assert_cancellable(
        |cancellation| {
            document.blocks()[0].interpret_structure_set(StructureSetInterpretOptions {
                cancellation,
                ..StructureSetInterpretOptions::default()
            })
        },
        same_structure_set,
    );
}

#[test]
fn pdb_interpretation_stops_once_cancellation_is_requested() {
    let document = pdb::parse_str(ADENYLATE_KINASE_PDB, Default::default()).unwrap();
    assert_cancellable(
        |cancellation| {
            document.interpret(StructureInterpretOptions {
                cancellation,
                ..StructureInterpretOptions::default()
            })
        },
        same_interpretation,
    );
    assert_cancellable(
        |cancellation| {
            document.interpret_structure_set(StructureSetInterpretOptions {
                cancellation,
                ..StructureSetInterpretOptions::default()
            })
        },
        same_structure_set,
    );
    assert_one_model_set(
        &document
            .interpret_structure_set(Default::default())
            .unwrap(),
        &document.interpret(Default::default()).unwrap(),
    );
    let (cancellation, _) = requested_after(1);
    let error = document
        .interpret(StructureInterpretOptions {
            cancellation: Some(cancellation),
            ..StructureInterpretOptions::default()
        })
        .unwrap_err();
    assert_eq!(error.format(), kekule_core::diagnostics::Format::Pdb);
}

#[test]
fn distance_inference_within_one_residue_polls_per_site() {
    // One untemplated residue: inferring its bonds scans every pair of its
    // sites, which must stay interruptible.
    const SITES: usize = 400;
    let mut text = String::from(
        "data_chain
loop_
_entity.id
_entity.type
1 non-polymer
loop_
         _atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
         _atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.auth_seq_id
         _atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
",
    );
    for site in 0..SITES {
        text.push_str(&format!(
            "C C{site} ZQ9 A 1 1 {:.1} 0.0 0.0
",
            site as f64 * 1.5
        ));
    }
    let document = mmcif::parse_str(&text, Default::default()).unwrap();
    let (never, polls) = requested_after(usize::MAX);
    document
        .interpret(StructureInterpretOptions {
            cancellation: Some(never),
            ..StructureInterpretOptions::default()
        })
        .unwrap();
    let polls = polls.load(Ordering::Relaxed);
    assert!(polls >= SITES, "interpretation polled only {polls} times");
    assert_cancellable(
        |cancellation| {
            document.interpret(StructureInterpretOptions {
                cancellation,
                ..StructureInterpretOptions::default()
            })
        },
        same_interpretation,
    );
}

#[test]
fn options_with_a_cancellation_keep_their_auto_traits() {
    fn assert_auto_traits<
        T: Send + Sync + std::panic::UnwindSafe + std::panic::RefUnwindSafe + Unpin,
    >() {
    }
    assert_auto_traits::<Cancellation>();
    assert_auto_traits::<StructureInterpretOptions>();
    assert_auto_traits::<StructureSetInterpretOptions>();
}

#[test]
fn cancellation_is_an_identity_option() {
    let (cancellation, _) = requested_after(usize::MAX);
    let options = StructureInterpretOptions {
        cancellation: Some(cancellation.clone()),
        ..StructureInterpretOptions::default()
    };
    assert_eq!(options.cancellation.as_ref(), Some(&cancellation));
    assert_eq!(
        options,
        StructureInterpretOptions {
            cancellation: Some(cancellation),
            ..StructureInterpretOptions::default()
        }
    );
    let (other, _) = requested_after(usize::MAX);
    assert_ne!(
        options,
        StructureInterpretOptions {
            cancellation: Some(other),
            ..StructureInterpretOptions::default()
        }
    );
    assert_eq!(StructureInterpretOptions::default().cancellation, None);
    assert_eq!(StructureSetInterpretOptions::default().cancellation, None);
}
