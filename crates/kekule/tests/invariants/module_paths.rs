//! Code lives at its public path: a public module is the directory that
//! implements it, never a file of re-exports over a private tree elsewhere in
//! the crate.
//!
//! The test reads the sources of the five library crates: it follows the
//! `pub mod` declarations from each `lib.rs` and lists every public `use` of a
//! public module file that reaches outside the module (`crate::`, `super::`,
//! or another crate of the workspace) or is a glob. `kekule` itself is the
//! one crate that re-exports the others.
//! `#[cfg(test)]` and `#[cfg(doc)]` items, which a library build does not
//! have, are not counted.

use std::path::{Path, PathBuf};

/// Files that may repeat items defined elsewhere in the crate: the crate root
/// and the prelude.
const REPEATING_FILES: [&str; 2] = ["lib.rs", "prelude.rs"];

/// The library crates `kekule` re-exports.
const CRATES: [&str; 5] = [
    "kekule-core",
    "kekule-chem",
    "kekule-io",
    "kekule-analysis",
    "kekule-native",
];

/// A public module re-exports only items its own directory defines, and no
/// public `use` is a glob.
///
/// `SPEC.md` ("API rules", "Layout and names") states the rule. The test
/// follows the `pub mod` declarations from `lib.rs`, inline ones included.
#[test]
fn public_modules_reexport_only_their_own_items() {
    let mut items = Vec::new();
    for crate_name in CRATES {
        let source = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("..")
            .join(crate_name)
            .join("src");
        let mut pending = vec![(source.join("lib.rs"), Vec::new())];
        while let Some((file, module)) = pending.pop() {
            let text = std::fs::read_to_string(&file).unwrap();
            let module_file = ModuleFile::text(&text, &module);
            let name = file.strip_prefix(&source).unwrap().display().to_string();
            let name = name.replace('\\', "/");
            items.extend(
                (module_file.reexports.iter())
                    .filter(|(_, path)| {
                        !REPEATING_FILES.contains(&name.as_str()) || path.starts_with("kekule_")
                    })
                    .map(|(line, path)| {
                        format!("{crate_name}/src/{name}:{line}: `pub use {path}`")
                    }),
            );
            pending.extend(child_files(&file, &module, module_file.children));
        }
    }
    assert!(
        items.is_empty(),
        "{} public re-exports reach outside their module:\n{}",
        items.len(),
        items.join("\n")
    );
}

/// The public modules a module file declares and its public re-exports that
/// reach outside it.
#[derive(Debug, Default)]
struct ModuleFile {
    /// Module paths of the `pub mod name;` declarations.
    children: Vec<Vec<String>>,
    /// The line and the path of every public `use` that starts at `crate` or
    /// `super`, or ends in a glob.
    reexports: Vec<(usize, String)>,
}

impl ModuleFile {
    fn text(text: &str, module: &[String]) -> Self {
        let tokens = without_unbuilt_items(tokens(text));
        let mut module_file = Self::default();
        module_file.read(&tokens, 0, tokens.len(), module);
        module_file
    }

    /// Reads the items of `tokens[at..end]`, the body of the public module
    /// `module`.
    fn read(&mut self, tokens: &[Token], mut at: usize, end: usize, module: &[String]) {
        let kind = |at: usize| tokens.get(at).map(|token| &token.kind);
        let word = |at: usize| match kind(at) {
            Some(Kind::Word(word)) => Some(word.as_str()),
            _ => None,
        };
        let group_end = |open: usize| {
            let mut depth = 0;
            (open..tokens.len())
                .find(|&at| {
                    match tokens[at].kind {
                        Kind::Punctuation('(' | '[' | '{') => depth += 1,
                        Kind::Punctuation(')' | ']' | '}') => depth -= 1,
                        _ => {}
                    }
                    depth == 0
                })
                .expect("groups are closed")
                + 1
        };
        while at < end {
            if kind(at) == Some(&Kind::Punctuation('#')) {
                at += 1;
                if kind(at) == Some(&Kind::Punctuation('!')) {
                    at += 1;
                }
                at = group_end(at);
                continue;
            }
            let start = at;
            let mut public = false;
            if word(at) == Some("pub") {
                at += 1;
                public = kind(at) != Some(&Kind::Punctuation('('));
                if !public {
                    at = group_end(at);
                }
            }
            match (word(at), word(at + 1), kind(at + 2)) {
                (Some("use"), ..) => {
                    at += 1;
                    let path_start = at;
                    while kind(at) != Some(&Kind::Punctuation(';')) {
                        at += 1;
                    }
                    let path = &tokens[path_start..at];
                    at += 1;
                    if public && reaches_outside(path) {
                        self.reexports.push((tokens[start].line, spelled(path)));
                    }
                    continue;
                }
                (Some("mod"), Some(name), Some(Kind::Punctuation(';'))) => {
                    if public {
                        let mut child = module.to_vec();
                        child.push(name.to_owned());
                        self.children.push(child);
                    }
                    at += 3;
                    continue;
                }
                (Some("mod"), Some(name), Some(Kind::Punctuation('{'))) if public => {
                    let mut child = module.to_vec();
                    child.push(name.to_owned());
                    let close = group_end(at + 2);
                    self.read(tokens, at + 3, close - 1, &child);
                    at = close;
                    continue;
                }
                _ => {}
            }
            while at < end {
                let braced = kind(at) == Some(&Kind::Punctuation('{'));
                let ends = kind(at) == Some(&Kind::Punctuation(';'));
                at = match tokens[at].kind {
                    Kind::Punctuation('(' | '[' | '{') => group_end(at),
                    _ => at + 1,
                };
                if ends || (braced && kind(at) != Some(&Kind::Punctuation(';'))) {
                    break;
                }
            }
        }
    }
}

/// Whether a `use` path starts outside the module or holds a glob.
fn reaches_outside(path: &[Token]) -> bool {
    let first = path.iter().find(|token| token.kind != Kind::PathSeparator);
    let outside = matches!(
        first.map(|token| &token.kind),
        Some(Kind::Word(word)) if word == "crate" || word == "super" || word.starts_with("kekule_")
    );
    outside
        || path
            .iter()
            .any(|token| token.kind == Kind::Punctuation('*'))
}

/// A `use` path as text.
fn spelled(path: &[Token]) -> String {
    (path.iter())
        .map(|token| match &token.kind {
            Kind::Word(word) => word.clone(),
            Kind::PathSeparator => "::".to_owned(),
            Kind::Punctuation(c) => c.to_string(),
            Kind::Literal => "_".to_owned(),
        })
        .collect()
}

/// The files of the modules declared in `file`, with their module paths.
fn child_files(
    file: &Path,
    module: &[String],
    children: Vec<Vec<String>>,
) -> Vec<(PathBuf, Vec<String>)> {
    let stem = file.file_stem().unwrap();
    let directory = match stem.to_str() {
        Some("lib" | "mod") => file.parent().unwrap().to_owned(),
        _ => file.with_extension(""),
    };
    (children.into_iter())
        .map(|child| {
            let inner = child[module.len()..].iter().collect::<PathBuf>();
            let base = directory.join(inner);
            let candidates = [base.with_extension("rs"), base.join("mod.rs")];
            let found = candidates.iter().find(|path| path.is_file());
            let path = found.unwrap_or_else(|| panic!("no file for module {child:?}"));
            (path.clone(), child)
        })
        .collect()
}

#[derive(Debug, Clone, PartialEq, Eq)]
enum Kind {
    Word(String),
    PathSeparator,
    Punctuation(char),
    Literal,
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct Token {
    line: usize,
    kind: Kind,
}

/// Splits Rust source into tokens, without its comments.
fn tokens(text: &str) -> Vec<Token> {
    let text = text.chars().collect::<Vec<_>>();
    let is_word = |c: char| c.is_alphanumeric() || c == '_';
    let peek = |at: usize| text.get(at).copied().unwrap_or('\0');
    let mut tokens = Vec::new();
    let mut line = 1;
    let mut at = 0;
    while at < text.len() {
        let start = at;
        let kind = match text[at] {
            c if c.is_whitespace() => {
                at += 1;
                None
            }
            '/' if peek(at + 1) == '/' => {
                while at < text.len() && text[at] != '\n' {
                    at += 1;
                }
                None
            }
            '/' if peek(at + 1) == '*' => {
                let mut depth = 0;
                loop {
                    match (peek(at), peek(at + 1)) {
                        ('/', '*') => (depth, at) = (depth + 1, at + 2),
                        ('*', '/') => (depth, at) = (depth - 1, at + 2),
                        _ => at += 1,
                    }
                    if depth == 0 || at >= text.len() {
                        break;
                    }
                }
                None
            }
            ':' if peek(at + 1) == ':' => {
                at += 2;
                Some(Kind::PathSeparator)
            }
            '"' => {
                at = string_end(&text, at);
                Some(Kind::Literal)
            }
            // A character, unless it is the start of a lifetime.
            '\'' if peek(at + 1) == '\\' || peek(at + 2) == '\'' => {
                at += if peek(at + 1) == '\\' { 3 } else { 2 };
                while text[at] != '\'' {
                    at += 1;
                }
                at += 1;
                Some(Kind::Literal)
            }
            '\'' => {
                at += 1;
                while is_word(peek(at)) {
                    at += 1;
                }
                None
            }
            c if is_word(c) => {
                while is_word(peek(at)) {
                    at += 1;
                }
                let word = text[start..at].iter().collect::<String>();
                let hashes = (at..).take_while(|&at| peek(at) == '#').count();
                match (word.as_str(), peek(at + hashes)) {
                    ("r" | "br" | "cr", '"') => {
                        at = raw_string_end(&text, at + hashes, hashes);
                        Some(Kind::Literal)
                    }
                    // The prefix of a string or character that follows.
                    ("b" | "c", '"' | '\'') if hashes == 0 => None,
                    ("r", _) if hashes == 1 => {
                        at += 1;
                        None
                    }
                    _ if c.is_ascii_digit() => Some(Kind::Literal),
                    _ => Some(Kind::Word(word)),
                }
            }
            c => {
                at += 1;
                Some(Kind::Punctuation(c))
            }
        };
        tokens.extend(kind.map(|kind| Token { line, kind }));
        line += (text[start..at].iter()).filter(|&&c| c == '\n').count();
    }
    tokens
}

/// The position after the string that opens at `open`.
fn string_end(text: &[char], open: usize) -> usize {
    let mut at = open + 1;
    while text[at] != '"' {
        at += if text[at] == '\\' { 2 } else { 1 };
    }
    at + 1
}

/// The position after the raw string that opens at `open` behind `hashes`
/// number signs.
fn raw_string_end(text: &[char], open: usize, hashes: usize) -> usize {
    let mut at = open + 1;
    while text[at] != '"' || text[at + 1..].iter().take(hashes).any(|&c| c != '#') {
        at += 1;
    }
    at + 1 + hashes
}

/// Removes every item, field, and statement that only a test or a
/// documentation build has.
fn without_unbuilt_items(tokens: Vec<Token>) -> Vec<Token> {
    let is = |at: usize, c: char| {
        (tokens.get(at)).is_some_and(|token| token.kind == Kind::Punctuation(c))
    };
    let group_end = |open: usize| {
        let mut depth = 0;
        (open..tokens.len())
            .find(|&at| {
                match tokens[at].kind {
                    Kind::Punctuation('(' | '[' | '{') => depth += 1,
                    Kind::Punctuation(')' | ']' | '}') => depth -= 1,
                    _ => {}
                }
                depth == 0
            })
            .expect("groups are closed")
            + 1
    };
    let mut kept = Vec::new();
    let mut at = 0;
    while at < tokens.len() {
        if !(is(at, '#') && is(at + 1, '[')) {
            kept.push(tokens[at].clone());
            at += 1;
            continue;
        }
        let end = group_end(at + 1);
        if !is_unbuilt(&tokens[at + 2..end - 1]) {
            kept.extend_from_slice(&tokens[at..end]);
            at = end;
            continue;
        }
        at = end;
        while is(at, '#') {
            at = group_end(at + 1);
        }
        while at < tokens.len() && !is(at, '}') {
            let braced = is(at, '{');
            let ends = is(at, ';') || is(at, ',');
            at = match tokens[at].kind {
                Kind::Punctuation('(' | '[' | '{') => group_end(at),
                _ => at + 1,
            };
            if ends || (braced && !is(at, ';') && !is(at, ',')) {
                break;
            }
        }
    }
    kept
}

/// Whether an attribute is a `cfg` that needs `test` or `doc`.
fn is_unbuilt(attribute: &[Token]) -> bool {
    let words = (attribute.iter())
        .filter_map(|token| match &token.kind {
            Kind::Word(word) => Some(word.as_str()),
            _ => None,
        })
        .collect::<Vec<_>>();
    match words.as_slice() {
        ["cfg", "test" | "doc" | "doctest"] => true,
        ["cfg", "all", conditions @ ..] => {
            !conditions.contains(&"not")
                && !conditions.contains(&"any")
                && conditions.contains(&"test")
        }
        _ => false,
    }
}

#[test]
fn the_scan_names_outside_reexports_and_follows_public_modules() {
    let module = ["topology".to_owned()];
    let text = r#"
        //! Docs with pub use crate::x in them.
        #![allow(clippy::all)]
        mod private;
        pub mod public;
        pub(crate) mod restricted;
        #[cfg(test)]
        mod tests;
        pub use private::{Item, Other};
        pub use self::private::Third;
        pub(crate) use crate::helper;
        use super::Internal;
        pub use crate::other::Elsewhere;
        /// A public inline module is scanned too.
        pub mod inline {
            pub use super::private::Inner;
            pub mod nested;
        }
        pub use private::*;
        #[cfg(test)]
        pub use crate::only_tests::Fixture;
    "#;
    let module_file = ModuleFile::text(text, &module);
    assert_eq!(
        module_file.children,
        [
            vec!["topology", "public"],
            vec!["topology", "inline", "nested"]
        ]
    );
    let reexports = (module_file.reexports.iter())
        .map(|(line, path)| (*line, path.as_str()))
        .collect::<Vec<_>>();
    assert_eq!(
        reexports,
        [
            (13, "crate::other::Elsewhere"),
            (16, "super::private::Inner"),
            (19, "private::*"),
        ]
    );
}
