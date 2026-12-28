//! The modules of `kekule` form layers, and no module uses one above it.
//!
//! The test reads the crate's own sources: it follows the `mod` declarations
//! from `lib.rs` and collects every path that names another top-level module.
//! Comments, `#[cfg(test)]` code, and `#[cfg(doc)]` imports, which exist only
//! for documentation links, are not dependencies.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::path::{Path, PathBuf};

/// Every top-level module of the crate, lowest layer first. A module may use
/// the modules of lower layers only, never one of its own layer or above.
///
/// `SPEC.md` ("Publication and module layout") says what the layers are for.
const LAYERS: &[&[&str]] = &[
    // Foundations.
    &["crc32", "draft", "failure", "units"],
    &[
        "fixed_u32_id",
        "math",
        "named_enum",
        "parallel",
        "properties",
    ],
    // Molecules and what is derived from one.
    &["molecule"],
    &["algorithms", "query"],
    &["descriptors", "hydrogens", "perception", "topology"],
    // Diagnostics of formats, and what reads text without a structure.
    &["diagnostics", "substructure"],
    &["cif", "smarts"],
    &["ccd"],
    // Structures and their analysis.
    &["sequence", "structure"],
    &[
        "alignment",
        "assembly",
        "bond_orders",
        "charges",
        "crystal",
        "dssp",
        "selection_language",
        "stereo",
    ],
    &[
        "build",
        "clustering",
        "interactions",
        "provenance",
        "select",
    ],
    // Formats, and what reads or writes through them.
    &["io"],
    &[
        "components",
        "formats",
        "macromolecular",
        "mmcif",
        "molfile",
        "native",
        "pdb",
        "prelude",
        "sdf",
        "smiles",
        "standardization",
        "tautomers",
        "traj",
        "xyz",
    ],
];

#[test]
fn modules_use_only_lower_layers() {
    let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
    let sources = Crate::read(&source);
    let mut layers = BTreeMap::new();
    for (layer, modules) in LAYERS.iter().enumerate() {
        for &module in *modules {
            let earlier = layers.insert(module, layer);
            assert_eq!(earlier, None, "`{module}` is listed twice in LAYERS");
        }
    }
    let listed = layers.keys().copied().collect::<BTreeSet<_>>();
    let declared = sources.modules.iter().map(String::as_str).collect();
    assert_eq!(listed, declared, "LAYERS lists every top-level module once");

    let upward = (sources.references.iter())
        .filter(|reference| layers[&*reference.to] >= layers[&*reference.from])
        .map(ToString::to_string)
        .collect::<Vec<_>>();
    assert!(
        upward.is_empty(),
        "{} references do not point to a lower layer:\n{}",
        upward.len(),
        upward.join("\n")
    );
}

/// A public module's file holds only its docs, `mod` declarations and
/// re-export lists; its implementation lives in private modules.
///
/// `SPEC.md` ("Publication and module layout") states the rule. The test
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

/// A path in the module `from` that names the module `to`.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Reference {
    file: PathBuf,
    line: usize,
    from: String,
    to: String,
}

impl fmt::Display for Reference {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        let Self {
            file,
            line,
            from,
            to,
        } = self;
        write!(formatter, "{}:{line}: `{from}` uses `{to}`", file.display())
    }
}

/// The top-level modules of a crate and the references between them.
#[derive(Debug, Default)]
struct Crate {
    modules: BTreeSet<String>,
    references: Vec<Reference>,
}

impl Crate {
    fn read(source: &Path) -> Self {
        let root = source.join("lib.rs");
        let scan = Scan::file(&root, &[]);
        let modules = (scan.children.iter())
            .map(|child| child[0].clone())
            .collect::<BTreeSet<_>>();
        // `crate::Item` names the module that the root re-exports it from.
        let reexports = (scan.uses.iter())
            .filter(|path| path.segments.len() > 1)
            .map(|path| (path.name().to_owned(), path.segments[0].clone()))
            .collect::<BTreeMap<_, _>>();

        let mut references = Vec::new();
        let mut pending = child_files(&root, &[], scan.children);
        while let Some((file, module)) = pending.pop() {
            let scan = Scan::file(&file, &module);
            for path in scan.paths {
                let named = &path.segments[0];
                let to = reexports.get(named).unwrap_or(named);
                assert!(
                    modules.contains(to),
                    "{}:{}: `crate::{named}` names no top-level module",
                    file.display(),
                    path.line
                );
                if *to != module[0] {
                    references.push(Reference {
                        file: file.strip_prefix(source).unwrap().to_owned(),
                        line: path.line,
                        from: module[0].clone(),
                        to: to.clone(),
                    });
                }
            }
            pending.extend(child_files(&file, &module, scan.children));
        }
        references.sort_by(|a, b| (&a.file, a.line).cmp(&(&b.file, b.line)));
        Self {
            modules,
            references,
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

/// One path of a source file, from the crate root.
#[derive(Debug, Clone, PartialEq, Eq)]
struct SourcePath {
    line: usize,
    segments: Vec<String>,
    alias: Option<String>,
}

impl SourcePath {
    fn name(&self) -> &str {
        self.alias
            .as_ref()
            .or(self.segments.last())
            .expect("a path has a segment")
    }
}

/// What one source file declares and names.
#[derive(Debug, Default)]
struct Scan {
    /// Module paths of the `mod name;` declarations.
    children: Vec<Vec<String>>,
    /// Every path written from `crate`, `self`, or `super`, one per leaf of a
    /// braced group.
    paths: Vec<SourcePath>,
    /// Every `use` path written from a name in scope.
    uses: Vec<SourcePath>,
}

impl Scan {
    fn file(path: &Path, module: &[String]) -> Self {
        let text = std::fs::read_to_string(path).unwrap();
        Self::text(&text, module)
    }

    fn text(text: &str, module: &[String]) -> Self {
        let tokens = without_unbuilt_items(tokens(text));
        let mut scan = Self::default();
        let mut module = module.to_vec();
        // The brace depth at which each open inline module started.
        let mut inline = Vec::new();
        let mut depth = 0;
        let mut at = 0;
        while at < tokens.len() {
            let next = tokens.get(at + 1).map(|token| &token.kind);
            let after = tokens.get(at + 2).map(|token| &token.kind);
            let continues = at > 0 && tokens[at - 1].kind == Kind::PathSeparator;
            match &tokens[at].kind {
                Kind::Punctuation('{') => depth += 1,
                Kind::Punctuation('}') => {
                    depth -= 1;
                    if inline.last() == Some(&depth) {
                        inline.pop();
                        module.pop();
                    }
                }
                Kind::Word(word) if word == "mod" => match (next, after) {
                    (Some(Kind::Word(name)), Some(Kind::Punctuation(';'))) => {
                        let mut child = module.clone();
                        child.push(name.clone());
                        scan.children.push(child);
                    }
                    (Some(Kind::Word(name)), Some(Kind::Punctuation('{'))) => {
                        module.push(name.clone());
                        inline.push(depth);
                        at += 1;
                    }
                    _ => {}
                },
                Kind::Word(word)
                    if !continues
                        && next == Some(&Kind::PathSeparator)
                        && matches!(word.as_str(), "crate" | "self" | "super") =>
                {
                    let mut tree = PathTree::new(&tokens, &module);
                    at = tree.read(at, &[]);
                    scan.paths.append(&mut tree.leaves);
                    continue;
                }
                Kind::Word(word) if word == "use" => {
                    let rooted = matches!(next, Some(Kind::Word(name))
                        if matches!(name.as_str(), "crate" | "self" | "super"));
                    if !rooted {
                        let mut tree = PathTree::new(&tokens, &module);
                        tree.read(at + 1, &[]);
                        scan.uses.append(&mut tree.leaves);
                    }
                }
                // The crate's textual macros have the names of their modules.
                Kind::Word(word)
                    if matches!(word.as_str(), "fixed_u32_id" | "named_enum")
                        && next == Some(&Kind::Punctuation('!')) =>
                {
                    scan.paths.push(SourcePath {
                        line: tokens[at].line,
                        segments: vec![word.clone()],
                        alias: None,
                    });
                }
                _ => {}
            }
            at += 1;
        }
        scan
    }
}

/// Reads one path with its nested braced groups.
struct PathTree<'a> {
    tokens: &'a [Token],
    module: &'a [String],
    leaves: Vec<SourcePath>,
}

impl<'a> PathTree<'a> {
    fn new(tokens: &'a [Token], module: &'a [String]) -> Self {
        Self {
            tokens,
            module,
            leaves: Vec::new(),
        }
    }

    fn kind(&self, at: usize) -> Option<&'a Kind> {
        self.tokens.get(at).map(|token| &token.kind)
    }

    /// Reads the path at `at` below `prefix` and returns the position after
    /// it.
    fn read(&mut self, mut at: usize, prefix: &[String]) -> usize {
        let line = self.tokens[at].line;
        let mut segments = prefix.to_vec();
        let mut first = true;
        loop {
            match self.kind(at) {
                Some(Kind::Word(word)) => match word.as_str() {
                    "crate" => segments.clear(),
                    "self" if first && prefix.is_empty() => segments = self.module.to_vec(),
                    "self" => {}
                    "super" => {
                        if first && prefix.is_empty() {
                            segments = self.module.to_vec();
                        }
                        segments.pop();
                    }
                    name => segments.push(name.to_owned()),
                },
                Some(Kind::Punctuation('*')) => segments.push("*".to_owned()),
                Some(Kind::Punctuation('{')) => {
                    at += 1;
                    while self.kind(at) != Some(&Kind::Punctuation('}')) {
                        at = self.read(at, &segments);
                        if self.kind(at) == Some(&Kind::Punctuation(',')) {
                            at += 1;
                        }
                    }
                    return at + 1;
                }
                other => panic!("line {line}: a path continues with {other:?}"),
            }
            first = false;
            at += 1;
            // `path::<T>` ends the path; its arguments are read on their own.
            if self.kind(at) != Some(&Kind::PathSeparator)
                || self.kind(at + 1) == Some(&Kind::Punctuation('<'))
            {
                break;
            }
            at += 1;
        }
        let alias = match (self.kind(at), self.kind(at + 1)) {
            (Some(Kind::Word(word)), Some(Kind::Word(alias))) if word == "as" => {
                at += 2;
                Some(alias.clone())
            }
            _ => None,
        };
        if !segments.is_empty() {
            self.leaves.push(SourcePath {
                line,
                segments,
                alias,
            });
        }
        at
    }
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
fn the_scan_reads_every_form_of_path() {
    let module = ["structure".to_owned(), "editor".to_owned()];
    let text = r##"
        //! Uses crate::comment::Item.
        use crate::{
            alpha::{One, inner::{Two, Three as Four}},
            beta,
        };
        use super::super::gamma::Five;
        use super::{owned::Six, super::delta::Seven};
        use std::fmt;
        pub(crate) fn run<'a>(x: &'a crate::epsilon::Eight) -> char {
            /* crate::comment::Item, /* nested */ still */
            let text = "crate::text::Item \" crate::text::Item";
            let raw = r#"crate::text::Item " crate::text::Item"#;
            let quote = ('"', b'\'', '\u{41}');
            super::super::zeta::run::<crate::eta::Nine>(text)
        }
        mod nested {
            use super::Local;
            use super::super::super::theta::Ten;
        }
        self::local();
        #[cfg(not(test))]
        use crate::iota::Eleven;
        #[cfg(test)]
        #[allow(dead_code)]
        fn only_tests() -> crate::test::Item { crate::test::Item {} }
        #[cfg(test)]
        use crate::{test::Item};
        #[cfg(all(test, unix))]
        mod tests;
        struct Counted {
            #[cfg(test)]
            count: crate::test::Count,
            kept: crate::kappa::Twelve,
        }
        mod child;
        fixed_u32_id!(Id);
        named_enum! { Order, "order", { One => "one" } }
    "##;
    let scan = Scan::text(text, &module);
    let found = (scan.paths.iter())
        .map(|path| (path.line, path.segments.join("::")))
        .collect::<Vec<_>>();
    let expected = [
        (4, "alpha::One"),
        (4, "alpha::inner::Two"),
        (4, "alpha::inner::Three"),
        (5, "beta"),
        (7, "gamma::Five"),
        (8, "structure::owned::Six"),
        (8, "delta::Seven"),
        (10, "epsilon::Eight"),
        (15, "zeta::run"),
        (15, "eta::Nine"),
        (18, "structure::editor::Local"),
        (19, "theta::Ten"),
        (21, "structure::editor::local"),
        (23, "iota::Eleven"),
        (34, "kappa::Twelve"),
        (37, "fixed_u32_id"),
        (38, "named_enum"),
    ]
    .map(|(line, path)| (line, path.to_owned()));
    assert_eq!(found, expected);
    assert_eq!(scan.children, [["structure", "editor", "child"]]);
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

#[test]
fn an_upward_reference_names_its_file_line_and_modules() {
    let reference = Reference {
        file: PathBuf::from("molecule.rs"),
        line: 12,
        from: "molecule".to_owned(),
        to: "topology".to_owned(),
    };
    assert_eq!(
        reference.to_string(),
        "molecule.rs:12: `molecule` uses `topology`"
    );
}
