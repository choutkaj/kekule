//! Fixtures shared by unit tests in several modules: readers of test input,
//! small molecules, perception helpers, and source-backed molblocks.
//!
//! Tests import what they use by name; nothing here is glob-imported.

pub(crate) mod provenance;

/// `error` and every error of its `source()` chain as consecutive sentences,
/// as an application writes them: empty texts and a cause whose text repeats
/// the previous one are skipped, and each sentence starts upper case and ends
/// with a full stop.
pub(crate) fn error_chain(error: &(dyn std::error::Error + 'static)) -> String {
    let mut chain = String::new();
    let mut previous: Option<String> = None;
    let mut next = Some(error);
    while let Some(error) = next {
        next = error.source();
        let text = error.to_string();
        let text = text.trim();
        if text.is_empty() || previous.as_deref() == Some(text) {
            continue;
        }
        if previous.is_some() {
            chain.push(' ');
        }
        let mut characters = text.chars();
        if let Some(first) = characters.next() {
            chain.extend(first.to_uppercase());
            chain.push_str(characters.as_str());
        }
        if !text.ends_with(['.', '!', '?']) {
            chain.push('.');
        }
        previous = Some(text.to_owned());
    }
    chain
}

// Test-only re-encoding of focused source fixtures. No chemistry is generated.
