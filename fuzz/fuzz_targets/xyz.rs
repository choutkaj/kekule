#![no_main]

use std::io::Cursor;

use kekule::diagnostics::{FormatErrorDetail, UnsupportedContent};
use kekule::structure::Geometry;
use kekule::xyz::{read_record_with, XyzFrameSelection, XyzReadOptions};
use kekule_traj::io::xyz::{XyzReadOptions as XyzStreamOptions, XyzReader};
use kekule_traj::TrajectoryReader;
use libfuzzer_sys::fuzz_target;

/// The most frames read one by one, by index and from the stream.
const MAX_FRAMES: usize = 8;

fuzz_target!(|data: &[u8]| {
    let Ok(input) = std::str::from_utf8(data) else {
        return;
    };
    let options = |frame| XyzReadOptions {
        frame,
        lenient: true,
        max_input_bytes: 64 * 1024,
        max_atom_records: 4 * 1024,
        ..XyzReadOptions::default()
    };
    let Ok(first) = read_record_with(input, &options(XyzFrameSelection::First)) else {
        return;
    };
    let topology = first.structure.shared_topology();
    assert_eq!(topology.atom_count(), first.structure.positions().len());
    assert_eq!(topology.bond_count(), first.inferred_bonds.len());

    // The input parsed, so frame selection alone decides what else reads:
    // the only frame reads as the first does.
    let second = read_record_with(input, &options(XyzFrameSelection::Index(1)));
    let single = matches!(
        &second,
        Err(error) if matches!(error.detail(), Some(FormatErrorDetail::UnknownRequestedModel { .. }))
    );
    let required = read_record_with(input, &options(XyzFrameSelection::RequireSingle));
    assert_eq!(required.is_ok(), single);
    if let Ok(required) = required {
        // Each read builds its own topology, and structures of two
        // topologies are never equal, so the reads compare by content.
        assert_eq!(required.structure.topology(), first.structure.topology());
        assert_eq!(*required.structure, *first.structure);
        assert_eq!(
            (required.frame, &required.comment, &required.inferred_bonds),
            (first.frame, &first.comment, &first.inferred_bonds)
        );
        assert_eq!(
            (&required.bond_orders, &required.issues),
            (&first.bond_orders, &first.issues)
        );
    }

    // The frames stream against the first frame's topology with the same
    // grammar.
    let Ok(mut reader) = XyzReader::new_with(
        Cursor::new(data),
        topology,
        &XyzStreamOptions {
            extra_columns: UnsupportedContent::Report,
            ..XyzStreamOptions::default()
        }
        .into(),
    ) else {
        return;
    };
    let mut frame = Geometry::default();
    for index in 0..MAX_FRAMES {
        match reader.read_next(&mut frame) {
            Ok(true) => {
                assert_eq!(frame.positions().len(), first.structure.positions().len());
                if let Ok(read) = read_record_with(input, &options(XyzFrameSelection::Index(index)))
                {
                    assert_eq!(read.frame, index);
                    assert_eq!(read.structure.positions().len(), frame.positions().len());
                }
            }
            Ok(false) | Err(_) => break,
        }
    }
});
