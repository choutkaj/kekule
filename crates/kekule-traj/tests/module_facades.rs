//! The public modules of `kekule-traj` are facades over private
//! implementation modules, as kekule's are.
//!
//! The test reads the crate's own sources: it follows the `pub mod`
//! declarations from `lib.rs` and lists every item of a public module file
//! other than docs, `mod` declarations, and `use` lists. `#[cfg(test)]` and
//! `#[cfg(doc)]` items, which a library build does not have, are not counted.

use std::path::{Path, PathBuf};

/// A public module's file holds only its docs, `mod` declarations and
/// re-export lists; its implementation lives in private modules.
///
/// `SPEC.md` ("API rules", "Layout and names") states the rule. The test
/// follows the `pub mod` declarations from `lib.rs`, inline ones included.
#[test]
fn public_module_files_hold_only_declarations() {
    let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
    let mut items = Vec::new();
    let mut pending = vec![(source.join("lib.rs"), Vec::new())];
    while let Some((file, module)) = pending.pop() {
        let text = std::fs::read_to_string(&file).unwrap();
        let facade = Facade::text(&text, &module);
        let name = file.strip_prefix(&source).unwrap().display().to_string();
        items.extend((facade.items.iter()).map(|(line, item)| format!("{name}:{line}: `{item}`")));
        pending.extend(child_files(&file, &module, facade.children));
    }
    assert!(
        items.is_empty(),
        "{} items are in public module files:\n{}",
        items.len(),
        items.join("\n")
    );
}

/// What a public module file holds besides docs, `mod` declarations and
/// `use` lists, and the public modules it declares.
#[derive(Debug, Default)]
struct Facade {
    /// Module paths of the `pub mod name;` declarations.
    children: Vec<Vec<String>>,
    /// The line and the leading words of every other item.
    items: Vec<(usize, String)>,
}

impl Facade {
    fn text(text: &str, module: &[String]) -> Self {
        let tokens = without_unbuilt_items(tokens(text));
        let mut facade = Self::default();
        facade.read(&tokens, 0, tokens.len(), module);
        facade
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
                    while kind(at) != Some(&Kind::Punctuation(';')) {
                        at += 1;
                    }
                    at += 1;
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
            let words = (at..at + 2).filter_map(word).collect::<Vec<_>>();
            self.items.push((tokens[start].line, words.join(" ")));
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
fn the_facade_scan_names_items_and_follows_public_modules() {
    let module = ["topology".to_owned()];
    let text = r#"
        //! Docs with fn and struct in them.
        #![allow(clippy::all)]
        mod private;
        pub mod public;
        pub(crate) mod restricted;
        #[cfg(test)]
        mod tests;
        pub use private::{Item, Other};
        pub(crate) use private::helper;
        /// A public inline module is a facade too.
        pub mod inline {
            pub use super::private::Inner;
            pub mod nested;
            fn implementation() {}
        }
        mod sealed { pub trait Sealed {} }
        pub fn entry(value: [u8; 2]) -> u8 { value[0] }
        impl Item {}
        pub const LIMIT: usize = 3;
        #[cfg(test)]
        fn only_tests() {}
    "#;
    let facade = Facade::text(text, &module);
    assert_eq!(
        facade.children,
        [
            vec!["topology", "public"],
            vec!["topology", "inline", "nested"]
        ]
    );
    let items = (facade.items.iter())
        .map(|(line, item)| (*line, item.as_str()))
        .collect::<Vec<_>>();
    assert_eq!(
        items,
        [
            (15, "fn implementation"),
            (17, "mod sealed"),
            (18, "fn entry"),
            (19, "impl Item"),
            (20, "const LIMIT"),
        ]
    );
}
