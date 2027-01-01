//! The newest fixture generation covers every header kind.

use crate::native::NativeKind;
use crate::test_fixtures::provenance::newest_generation;

#[test]
fn the_newest_generation_has_files_of_every_kind() {
    let directory = newest_generation();
    // The kind code is the header's thirteenth byte.
    let stored = std::fs::read_dir(&directory)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| {
            path.extension()
                .is_some_and(|extension| extension == "kekule")
        })
        .map(|path| std::fs::read(path).unwrap()[12])
        .collect::<Vec<_>>();
    for kind in (0..=u8::MAX).filter_map(NativeKind::from_code) {
        assert!(
            stored.contains(&kind.code()),
            "{} has no file of kind {}, {kind}",
            directory.display(),
            kind.code()
        );
    }
}
