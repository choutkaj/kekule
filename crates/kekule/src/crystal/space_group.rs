//! Space groups: the bundled table of settings, names, and operator lists.

use std::collections::{HashMap, HashSet};
use std::sync::{Arc, OnceLock};

use crate::diagnostics::GeometryError;

use super::{SymmetryCopy, SymmetryOperation};

/// The settings of the 230 space groups; `tools/space-groups` generates the
/// table and records where it comes from.
const TABLE: &str = include_str!("../../data/space_groups/settings.tsv");

/// The most operations a stated list may hold. The largest space groups have
/// 192; a longer list is not a space group, and closure costs its square.
const MAX_OPERATIONS: usize = 192;

/// One row of the table.
struct Setting {
    number: u16,
    name: &'static str,
    hall_symbol: &'static str,
    operations: Arc<[SymmetryOperation]>,
    /// The operations within the cell, sorted: what equal groups share.
    key: Vec<SymmetryOperation>,
}

struct Table {
    settings: Vec<Setting>,
    /// Every name without spaces and in lower case, to its setting.
    names: HashMap<String, usize>,
}

fn table() -> &'static Table {
    static PARSED: OnceLock<Table> = OnceLock::new();
    PARSED.get_or_init(|| {
        let mut settings = Vec::new();
        let mut names = HashMap::new();
        for line in TABLE.lines().filter(|line| !line.starts_with('#')) {
            let mut fields = line.split('\t');
            let mut field = || fields.next().expect("a setting has five fields");
            let number = field().parse().expect("a setting has a number");
            let name = field().trim_end_matches('*');
            let hall_symbol = field();
            let others = field();
            let operations = field()
                .split(';')
                .map(|text| text.parse().expect("the table's operations are valid"))
                .collect::<Arc<[SymmetryOperation]>>();
            for name in
                std::iter::once(name).chain(others.split('|').filter(|name| !name.is_empty()))
            {
                names.insert(compact(name), settings.len());
            }
            settings.push(Setting {
                number,
                name,
                hall_symbol,
                key: key(&operations),
                operations,
            });
        }
        Table { settings, names }
    })
}

/// A name as the table keys it: without spaces, parentheses or underscores,
/// in lower case, so that `P 21 21 21`, `P212121` and `P2(1)2(1)2(1)` are
/// one name.
fn compact(name: &str) -> String {
    name.chars()
        .filter(|character| !character.is_whitespace() && !matches!(character, '(' | ')' | '_'))
        .map(|character| character.to_ascii_lowercase())
        .collect()
}

/// The operations within the cell, sorted.
fn key(operations: &[SymmetryOperation]) -> Vec<SymmetryOperation> {
    let mut key = operations
        .iter()
        .map(SymmetryOperation::within_cell)
        .collect::<Vec<_>>();
    key.sort_unstable();
    key
}

/// A space group in one setting: its symmetry operations in a fixed order,
/// centring translations included, and, when it is a tabulated setting, its
/// number and symbols.
///
/// [`Self::from_name`] reads the names of `CRYST1` records and
/// `_symmetry.space_group_name_H-M`, and the Hermann-Mauguin symbols of every
/// tabulated setting ([the names](crate::crystal#space-group-names)).
/// [`Self::from_operations`] takes a list a source states. Operations are
/// numbered from one in the notation `n_klm`
/// ([`SymmetryCopy`](super::SymmetryCopy)), for an archive setting in the
/// order of its `REMARK 290` records.
///
/// ```
/// use kekule::crystal::SpaceGroup;
///
/// let group = SpaceGroup::from_name("P 21 21 21")?;
/// assert_eq!(group.number(), Some(19));
/// assert_eq!(group.hall_symbol(), Some("P 2ac 2ab"));
/// let operations = group.operations().iter().map(ToString::to_string).collect::<Vec<_>>();
/// assert_eq!(operations, ["x,y,z", "-x+1/2,-y,z+1/2", "-x,y+1/2,-z+1/2", "x+1/2,-y+1/2,-z"]);
/// assert!(group.is_sohncke());
/// assert_eq!(SpaceGroup::from_name("p212121")?, group);
/// assert_eq!(SpaceGroup::from_operations(group.operations().iter().copied())?, group);
/// # Ok::<(), kekule::diagnostics::GeometryError>(())
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SpaceGroup {
    tabulated: Option<Tabulated>,
    operations: Arc<[SymmetryOperation]>,
}

/// What the table states of a setting.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Tabulated {
    number: u16,
    name: &'static str,
    hall_symbol: &'static str,
}

impl SpaceGroup {
    /// The setting `name` states, with its operations in the table's order.
    ///
    /// Spaces, letter case, parentheses and underscores do not matter, and a
    /// bar written after its digit, as in `P 1-`, is read before it.
    ///
    /// # Errors
    ///
    /// A [`GeometryError`] of kind
    /// [`UnknownSpaceGroup`](Kind::UnknownSpaceGroup) when no setting has the
    /// name.
    pub fn from_name(name: &str) -> Result<Self, GeometryError> {
        let table = table();
        let compact = compact(name);
        let found = table.names.get(&compact).or_else(|| {
            // `P 1-` and `R 3-` for `P -1` and `R -3`.
            let bytes = compact.as_bytes();
            let bar = (1..bytes.len()).find(|&index| {
                bytes[index] == b'-'
                    && bytes[index - 1].is_ascii_digit()
                    && (index < 2 || !bytes[index - 2].is_ascii_digit())
            })?;
            let mut moved = compact.clone().into_bytes();
            moved.swap(bar - 1, bar);
            table.names.get(std::str::from_utf8(&moved).ok()?)
        });
        let setting = &table.settings[*found.ok_or_else(|| {
            GeometryError::unknown_space_group(&name.chars().take(64).collect::<String>())
        })?];
        Ok(Self {
            tabulated: Some(Tabulated {
                number: setting.number,
                name: setting.name,
                hall_symbol: setting.hall_symbol,
            }),
            operations: Arc::clone(&setting.operations),
        })
    }

    /// The group of `operations`, in their order. When they are the
    /// operations of a tabulated setting, in any order and with any whole
    /// cells added, the group has its number and symbols.
    ///
    /// # Errors
    ///
    /// A [`GeometryError`] of kind [`NotAGroup`](Kind::NotAGroup) when the
    /// list is empty or longer than 192,
    /// repeats an operation, lacks the identity, or lacks the product of two
    /// of its operations, each up to whole cells.
    pub fn from_operations(
        operations: impl IntoIterator<Item = SymmetryOperation>,
    ) -> Result<Self, GeometryError> {
        let operations = operations
            .into_iter()
            .take(MAX_OPERATIONS + 1)
            .collect::<Vec<_>>();
        let not_a_group = GeometryError::not_a_group(operations.len());
        if operations.is_empty() || operations.len() > MAX_OPERATIONS {
            return Err(not_a_group);
        }
        let within = operations
            .iter()
            .map(SymmetryOperation::within_cell)
            .collect::<HashSet<_>>();
        let closed = within.len() == operations.len()
            && within.contains(&SymmetryOperation::identity())
            && operations.iter().all(|a| {
                operations
                    .iter()
                    .all(|b| within.contains(&a.compose(*b).within_cell()))
            });
        if !closed {
            return Err(not_a_group);
        }
        let key = key(&operations);
        let tabulated = table()
            .settings
            .iter()
            .find(|setting| setting.key == key)
            .map(|setting| Tabulated {
                number: setting.number,
                name: setting.name,
                hall_symbol: setting.hall_symbol,
            });
        Ok(Self {
            tabulated,
            operations: operations.into(),
        })
    }

    /// The copy that leaves a structure where it is: the identity among the
    /// operations, with whole cells undoing any translation it is listed
    /// with. It is `1_555` for every tabulated setting; a list given to
    /// [`SpaceGroup::from_operations`] may have the identity elsewhere.
    pub fn identity_copy(&self) -> SymmetryCopy {
        self.operations
            .iter()
            .enumerate()
            .find(|(_, operation)| {
                operation.is_translation() && operation.within_cell().translation_parts() == [0; 3]
            })
            .map(|(index, operation)| {
                SymmetryCopy::new(index, operation.whole_cells().map(|cells| -cells))
            })
            .expect("a space group has the identity")
    }

    /// The group's number in International Tables A, 1 to 230; `None` when
    /// the operations are no tabulated setting.
    pub fn number(&self) -> Option<u16> {
        self.tabulated.map(|tabulated| tabulated.number)
    }

    /// The setting's Hermann-Mauguin symbol, with the axes or origin choice
    /// after a colon where the symbol alone leaves them open: `P 1 21 1`,
    /// `R 3 :H`, `F d -3 m :2`. A setting only the archive uses has the
    /// archive's name, such as `P 21 21 2 A`. `None` when the operations
    /// are no tabulated setting.
    pub fn name(&self) -> Option<&str> {
        self.tabulated.map(|tabulated| tabulated.name)
    }

    /// The setting's Hall symbol, such as `P 2ac 2ab`, with a change of
    /// basis in parentheses for a setting only the archive uses. `None` when
    /// the operations are no tabulated setting.
    pub fn hall_symbol(&self) -> Option<&str> {
        self.tabulated.map(|tabulated| tabulated.hall_symbol)
    }

    /// The symmetry operations, the identity and centring translations
    /// included, in the order that numbers them.
    pub fn operations(&self) -> &[SymmetryOperation] {
        &self.operations
    }

    /// Whether every operation keeps handedness, as in the 65 Sohncke groups
    /// that crystals of one enantiomer take.
    pub fn is_sohncke(&self) -> bool {
        self.operations.iter().all(SymmetryOperation::is_proper)
    }

    /// Whether `other` has the same operations, in any order and up to whole
    /// cells.
    pub fn has_operations_of(&self, other: &Self) -> bool {
        key(&self.operations) == key(&other.operations)
    }

    /// The setting on hexagonal axes of a group named on rhombohedral axes,
    /// as `R 3 :H` of `R 3 :R`.
    #[doc(hidden)]
    pub fn on_hexagonal_axes(&self) -> Option<Self> {
        let name = self.name()?.strip_suffix(":R")?;
        Self::from_name(&format!("{name}:H")).ok()
    }

    /// Every tabulated setting, in the table's order.
    #[cfg(test)]
    pub(crate) fn tabulated_settings() -> impl Iterator<Item = Self> {
        table().settings.iter().map(|setting| Self {
            tabulated: Some(Tabulated {
                number: setting.number,
                name: setting.name,
                hall_symbol: setting.hall_symbol,
            }),
            operations: Arc::clone(&setting.operations),
        })
    }

    /// Every name the table reads, without spaces and in lower case, with
    /// the name of its setting.
    #[cfg(test)]
    pub(crate) fn tabulated_names() -> impl Iterator<Item = (&'static str, &'static str)> {
        let table = table();
        table
            .names
            .iter()
            .map(|(name, &setting)| (name.as_str(), table.settings[setting].name))
    }
}

#[cfg(doc)]
use crate::diagnostics::GeometryErrorKind as Kind;
