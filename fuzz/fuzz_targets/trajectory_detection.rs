#![no_main]

use std::io::{Cursor, Seek};

use kekule_traj::io::{detect_trajectory_format, TrajectoryFormatHint, TrajectoryIoLimits};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let limits = TrajectoryIoLimits {
        max_detection_bytes: 512,
        max_scratch_bytes: 512,
        ..TrajectoryIoLimits::default()
    };
    let mut cursor = Cursor::new(data);
    let start = cursor.position();
    let _ = detect_trajectory_format(
        &mut cursor,
        "fuzz-input",
        TrajectoryFormatHint::Auto,
        &limits,
    );
    assert_eq!(cursor.stream_position().expect("cursor seek"), start);
});
