//! Hidden plumbing only shrinks: the `#[doc(hidden)]` attributes in each
//! workspace crate's sources stay at or below a checked-in count.
//!
//! Only normal builds count: an attribute on an item that exists only with
//! the `test-support` feature, for the workspace's tests, is not plumbing of
//! the library.
//!
//! `SPEC.md` ("Crates") states the rule. A change that hides fewer items
//! lowers its crate's count here in the same change; no change raises one.

use std::collections::BTreeMap;
use std::path::Path;

/// The most `#[doc(hidden)]` attributes each crate's `src` tree may hold.
const HIDDEN_ITEMS: [(&str, usize); 12] = [
    ("kekule", 5),
    ("kekule-analysis", 4),
    ("kekule-chem", 78),
    ("kekule-core", 212),
    ("kekule-io", 94),
    ("kekule-mm", 0),
    ("kekule-nagl", 0),
    ("kekule-native", 0),
    ("kekule-openff-ash", 0),
    ("kekule-potentials", 0),
    ("kekule-solvation", 0),
    ("kekule-traj", 0),
];

/// Every crate of the workspace has a count, and none holds more hidden
/// items than its count allows.
#[test]
fn hidden_items_do_not_grow() {
    let crates = Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
    let mut counts = BTreeMap::new();
    for entry in std::fs::read_dir(&crates).unwrap() {
        let path = entry.unwrap().path();
        if path.join("Cargo.toml").is_file() {
            let name = path.file_name().unwrap().to_string_lossy().into_owned();
            counts.insert(name, hidden_attributes(&path.join("src")));
        }
    }
    let allowed = BTreeMap::from(HIDDEN_ITEMS.map(|(name, count)| (name.to_owned(), count)));
    let uncounted = (counts.keys())
        .filter(|name| !allowed.contains_key(*name))
        .collect::<Vec<_>>();
    assert!(
        uncounted.is_empty(),
        "crates without a count: {uncounted:?}"
    );
    let grown = (counts.iter())
        .filter(|(name, &count)| count > allowed[*name])
        .map(|(name, count)| format!("{name}: {count} > {}", allowed[name]))
        .collect::<Vec<_>>();
    assert!(grown.is_empty(), "hidden items grew:\n{}", grown.join("\n"));
}

/// The `#[doc(hidden)]` and `#![doc(hidden)]` attributes outside comments in
/// the Rust files under `dir`, except those of items gated by the
/// `test-support` feature: an attribute whose run of attributes and doc
/// comments names it.
fn hidden_attributes(dir: &Path) -> usize {
    let mut count = 0;
    let mut pending = vec![dir.to_path_buf()];
    while let Some(dir) = pending.pop() {
        let Ok(entries) = std::fs::read_dir(&dir) else {
            continue;
        };
        for entry in entries {
            let path = entry.unwrap().path();
            if path.is_dir() {
                pending.push(path);
            } else if path.extension().is_some_and(|extension| extension == "rs") {
                let text = std::fs::read_to_string(&path).unwrap();
                let lines = text.lines().collect::<Vec<_>>();
                for (index, line) in lines.iter().enumerate() {
                    let code = line.split("//").next().unwrap_or_default();
                    let hidden = code.matches("#[doc(hidden)]").count()
                        + code.matches("#![doc(hidden)]").count();
                    if hidden > 0 && !test_support_only(&lines, index) {
                        count += hidden;
                    }
                }
            }
        }
    }
    count
}

/// Whether the run of attribute and doc-comment lines around line `index`
/// gates its item on the `test-support` feature.
fn test_support_only(lines: &[&str], index: usize) -> bool {
    let attribute = |line: &str| {
        let line = line.trim_start();
        ["#[", "#![", "///", "$(#["]
            .iter()
            .any(|start| line.starts_with(start))
    };
    let mut first = index;
    while first > 0 && attribute(lines[first - 1]) {
        first -= 1;
    }
    let mut last = index;
    while last + 1 < lines.len() && attribute(lines[last + 1]) {
        last += 1;
    }
    lines[first..=last]
        .iter()
        .any(|line| line.contains("feature = \"test-support\""))
}
