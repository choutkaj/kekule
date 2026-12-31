//! The items or loop of one category of a data block, borrowed as parsed.
use super::{structure_error, MmcifBlock, MmcifEntry, MmcifItem, MmcifLoopTable, MmcifValue};
use kekule_core::diagnostics::{DiagnosticKind, FormatError};

/// A category stated as single items, as one row, or as one loop.
pub(crate) enum MmcifCategory<'a> {
    Scalars(Vec<MmcifItem<'a>>),
    Loop(MmcifLoopTable<'a>),
}

pub(super) fn in_category(tag: &str, category: &str) -> bool {
    tag.split_once('.')
        .is_some_and(|(prefix, _)| prefix.eq_ignore_ascii_case(category))
}

impl MmcifBlock {
    /// Whether an item or loop column of the block is in `category`, whatever
    /// columns it has, so that malformed data reaches validation instead of
    /// being skipped when blocks are selected.
    pub(crate) fn has_category(&self, category: &str) -> bool {
        self.entries().any(|entry| match entry {
            MmcifEntry::Item(item) => in_category(item.tag(), category),
            MmcifEntry::Loop(table) => table.tags().iter().any(|tag| in_category(tag, category)),
        })
    }

    /// The category, or `None` when the block does not state it. A category
    /// that shares a loop, spans several loops, or mixes items and a loop
    /// fails.
    pub(crate) fn category(
        &self,
        category: &str,
    ) -> Result<Option<MmcifCategory<'_>>, FormatError> {
        let mut scalars = Vec::new();
        let mut table = None;
        for entry in self.entries() {
            match entry {
                MmcifEntry::Item(item) if in_category(item.tag(), category) => scalars.push(item),
                MmcifEntry::Loop(candidate)
                    if candidate
                        .tags()
                        .iter()
                        .any(|tag| in_category(tag, category)) =>
                {
                    let line = candidate.value_at(0, 0).map(|value| value.line());
                    if candidate
                        .tags()
                        .iter()
                        .any(|tag| !in_category(tag, category))
                    {
                        return Err(structure_error(
                            DiagnosticKind::Inconsistent,
                            line,
                            format!("Category {category} shares a loop with another category."),
                        ));
                    }
                    if table.replace(candidate).is_some() {
                        return Err(structure_error(
                            DiagnosticKind::Inconsistent,
                            line,
                            format!("Category {category} is split across several loops."),
                        ));
                    }
                }
                _ => {}
            }
        }
        match (table, scalars.is_empty()) {
            (Some(_), false) => Err(structure_error(
                DiagnosticKind::Inconsistent,
                Some(scalars[0].value().line()),
                format!("Category {category} mixes single items and a loop."),
            )),
            (Some(table), true) => Ok(Some(MmcifCategory::Loop(table))),
            (None, false) => Ok(Some(MmcifCategory::Scalars(scalars))),
            (None, true) => Ok(None),
        }
    }
}

impl<'a> MmcifCategory<'a> {
    pub(crate) fn row_count(&self) -> usize {
        match self {
            Self::Scalars(_) => 1,
            Self::Loop(table) => table.row_count(),
        }
    }

    /// Resolves a tag once, case-insensitively, for repeated cell reads with
    /// [`Self::value_at`].
    pub(crate) fn column(&self, tag: &str) -> Option<usize> {
        match self {
            Self::Scalars(items) => items
                .iter()
                .position(|item| item.tag().eq_ignore_ascii_case(tag)),
            Self::Loop(table) => table.column_index(tag),
        }
    }

    pub(crate) fn value_at(&self, row: usize, column: usize) -> Option<MmcifValue<'a>> {
        match self {
            Self::Scalars(items) if row == 0 => items.get(column).map(MmcifItem::value),
            Self::Scalars(_) => None,
            Self::Loop(table) => table.value_at(row, column),
        }
    }

    pub(crate) fn value(&self, row: usize, tag: &str) -> Option<MmcifValue<'a>> {
        self.value_at(row, self.column(tag)?)
    }

    pub(crate) fn row_line(&self, row: usize) -> Option<usize> {
        self.value_at(row, 0).map(|value| value.line())
    }
}
