//! Hidden plumbing only shrinks: the `#[doc(hidden)]` attributes in each
//! workspace crate's sources stay at or below a checked-in count.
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
    ("kekule-core", 284),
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
/// the Rust files under `dir`.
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
                count += text
                    .lines()
                    .map(|line| line.split("//").next().unwrap_or_default())
                    .map(|code| {
                        code.matches("#[doc(hidden)]").count()
                            + code.matches("#![doc(hidden)]").count()
                    })
                    .sum::<usize>();
            }
        }
    }
    count
}
