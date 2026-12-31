//! Opens component dictionary files and reads their entries on demand.

use std::collections::HashMap;
use std::fmt;
use std::fs::File;
use std::io::{ErrorKind, Read, Seek, SeekFrom};
use std::path::Path;
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};

use super::decode::Decoder;
use super::{
    ComponentDictionaryEntry, COMPONENT_DICTIONARY_VERSION, END_MAGIC, HEADER_BYTES, MAGIC,
    MAX_DIRECTORY_BYTES, TRAILER_BYTES,
};
use crate::components::{bundled, ComponentLibrary};
use kekule_core::diagnostics::{DiagnosticKind, Format, FormatError};
use crc32fast::Hasher as Crc32;

/// Entries each of the cache's two generations holds.
const CACHED_ENTRIES: usize = 512;

/// The templates of a whole chemical component dictionary, in a file read
/// one component at a time.
///
/// Opening a file reads its directory, about 1 MB for the 52,000 components
/// of the wwPDB dictionary. [`get`](Self::get) then finds, checks, and
/// decodes single entries, and keeps those used recently in memory. One
/// dictionary serves any number of threads: share it in an [`Arc`].
///
/// Readers and writers take a dictionary beside the caller's own
/// [`ComponentLibrary`], as
/// [`ConnectivityOptions::dictionary`](crate::formats::ConnectivityOptions::dictionary)
/// describes. `tools/components` builds the file from the wwPDB's, and
/// [`ComponentDictionaryWriter`](super::ComponentDictionaryWriter) from any
/// templates.
///
/// Two dictionaries are equal when their files hold the same entries.
///
/// ```no_run
/// use std::sync::Arc;
/// use kekule::components::ComponentDictionary;
/// use kekule::formats::{ConnectivityOptions, StructureInterpretOptions};
///
/// let dictionary = Arc::new(ComponentDictionary::open("components.kekccd")?);
/// let imatinib = dictionary.get("STI")?.expect("the dictionary defines STI");
/// assert_eq!(imatinib.component().name().len(), 72);
///
/// let options = StructureInterpretOptions {
///     connectivity: ConnectivityOptions {
///         dictionary: Some(dictionary),
///         ..ConnectivityOptions::default()
///     },
///     ..StructureInterpretOptions::default()
/// };
/// # Ok::<(), kekule::diagnostics::FormatError>(())
/// ```
pub struct ComponentDictionary {
    source: Mutex<Box<dyn Source>>,
    release: String,
    symbols: Vec<Box<str>>,
    records: Vec<Record>,
    /// The checksum of the header and directory, which holds every record's.
    checksum: u32,
    cache: Mutex<Cache>,
}

trait Source: Read + Seek + Send {}
impl<T: Read + Seek + Send> Source for T {}

struct Record {
    id: Box<str>,
    offset: u64,
    length: usize,
    crc: u32,
}

/// The entries read recently: when the young ones reach their limit, they
/// replace the old ones, which are dropped.
#[derive(Default)]
struct Cache {
    young: HashMap<usize, Arc<ComponentDictionaryEntry>>,
    old: HashMap<usize, Arc<ComponentDictionaryEntry>>,
}

impl Cache {
    fn get(&mut self, index: usize) -> Option<Arc<ComponentDictionaryEntry>> {
        if let Some(entry) = self.young.get(&index) {
            return Some(Arc::clone(entry));
        }
        let entry = self.old.remove(&index)?;
        self.insert(index, Arc::clone(&entry));
        Some(entry)
    }

    fn insert(&mut self, index: usize, entry: Arc<ComponentDictionaryEntry>) {
        if self.young.len() >= CACHED_ENTRIES {
            self.old = std::mem::take(&mut self.young);
        }
        self.young.insert(index, entry);
    }
}

fn parse_error(kind: DiagnosticKind, offset: u64, message: impl Into<String>) -> FormatError {
    FormatError::parse(Format::ComponentDictionary, kind, message).at_byte(offset)
}

fn read_error(offset: u64, error: std::io::Error) -> FormatError {
    if error.kind() == ErrorKind::UnexpectedEof {
        parse_error(DiagnosticKind::Syntax, offset, "The input ends early.")
    } else {
        parse_error(DiagnosticKind::Io, offset, "").with_source(error)
    }
}

fn damaged(offset: u64, what: impl fmt::Display) -> FormatError {
    parse_error(
        DiagnosticKind::Inconsistent,
        offset,
        format!("{what} is damaged. Its checksum does not match."),
    )
}

/// Reads `length` bytes at `offset`, reserving storage only as they arrive.
fn read_at(source: &mut dyn Source, offset: u64, length: usize) -> Result<Vec<u8>, FormatError> {
    source
        .seek(SeekFrom::Start(offset))
        .map_err(|error| read_error(offset, error))?;
    let mut bytes = Vec::new();
    source
        .take(length as u64)
        .read_to_end(&mut bytes)
        .map_err(|error| read_error(offset, error))?;
    if bytes.len() < length {
        return Err(read_error(
            offset + bytes.len() as u64,
            ErrorKind::UnexpectedEof.into(),
        ));
    }
    Ok(bytes)
}

impl ComponentDictionary {
    /// Opens a dictionary file and reads its directory. The file stays open.
    ///
    /// # Errors
    ///
    /// A parse [`FormatError`] of format
    /// [`Format::ComponentDictionary`], with a
    /// [`byte_offset`](FormatError::byte_offset) where one is at fault:
    /// [`Io`](DiagnosticKind::Io) when the file cannot be read,
    /// [`Syntax`](DiagnosticKind::Syntax) when it is no dictionary or is cut
    /// short, [`Unsupported`](DiagnosticKind::Unsupported) when a newer
    /// Kekule wrote it, and [`Inconsistent`](DiagnosticKind::Inconsistent)
    /// or [`InvalidValue`](DiagnosticKind::InvalidValue) when its directory
    /// is damaged.
    pub fn open(path: impl AsRef<Path>) -> Result<Self, FormatError> {
        let file = File::open(path).map_err(|error| {
            FormatError::parse(Format::ComponentDictionary, DiagnosticKind::Io, "")
                .with_source(error)
        })?;
        Self::from_reader(file)
    }

    /// Reads a dictionary from any seekable source, such as a
    /// [`Cursor`](std::io::Cursor) over a file built into the program.
    ///
    /// # Errors
    ///
    /// As [`Self::open`].
    pub fn from_reader(mut source: impl Read + Seek + Send + 'static) -> Result<Self, FormatError> {
        let end = source
            .seek(SeekFrom::End(0))
            .map_err(|error| read_error(0, error))?;
        let header = read_at(&mut source, 0, HEADER_BYTES)?;
        let (magic, version) = header.split_at(MAGIC.len());
        if magic != MAGIC {
            return Err(parse_error(
                DiagnosticKind::Syntax,
                0,
                "The input is not a component dictionary.",
            ));
        }
        let version = u32::from_le_bytes(version.try_into().expect("four bytes follow the magic"));
        if version != COMPONENT_DICTIONARY_VERSION {
            return Err(if version > COMPONENT_DICTIONARY_VERSION {
                parse_error(
                    DiagnosticKind::Unsupported,
                    MAGIC.len() as u64,
                    format!(
                        "The input is in version {version}, written by a newer Kekule. Update Kekule to read it."
                    ),
                )
            } else {
                parse_error(
                    DiagnosticKind::InvalidValue,
                    MAGIC.len() as u64,
                    format!("Version {version} does not exist."),
                )
            });
        }
        let cut_short = |offset| read_error(offset, ErrorKind::UnexpectedEof.into());
        let trailer_offset = end
            .checked_sub(TRAILER_BYTES as u64)
            .filter(|&offset| offset >= HEADER_BYTES as u64)
            .ok_or_else(|| cut_short(end))?;
        let trailer = read_at(&mut source, trailer_offset, TRAILER_BYTES)?;
        let word = |at: usize| {
            u64::from_le_bytes(
                trailer[at..at + 8]
                    .try_into()
                    .expect("the trailer has two words"),
            )
        };
        let [offset, length] = [word(0), word(8)];
        let stored = u32::from_le_bytes(trailer[16..20].try_into().expect("a checksum follows"));
        if trailer[20..] != END_MAGIC {
            return Err(cut_short(end));
        }
        let length = usize::try_from(length)
            .ok()
            .filter(|&length| {
                length <= MAX_DIRECTORY_BYTES
                    && offset.checked_add(length as u64) == Some(trailer_offset)
                    && offset >= HEADER_BYTES as u64
            })
            .ok_or_else(|| {
                parse_error(
                    DiagnosticKind::Inconsistent,
                    trailer_offset,
                    "The directory does not end where the file does.",
                )
            })?;
        let bytes = read_at(&mut source, offset, length)?;
        let mut crc = Crc32::new();
        crc.update(&header);
        crc.update(&bytes);
        let checksum = crc.finalize();
        if checksum != stored {
            return Err(damaged(offset, "The directory"));
        }
        let directory = Decoder::new(&bytes, offset).directory()?;
        let mut next = HEADER_BYTES as u64;
        let records = directory
            .rows
            .into_iter()
            .map(|row| {
                let record = Record {
                    id: row.id,
                    offset: next,
                    length: row.length,
                    crc: row.crc,
                };
                next += row.length as u64;
                record
            })
            .collect();
        if next != offset {
            return Err(parse_error(
                DiagnosticKind::Inconsistent,
                offset,
                format!("The records end at byte {next}, not at the directory."),
            ));
        }
        Ok(Self {
            source: Mutex::new(Box::new(source)),
            release: directory.release,
            symbols: directory.symbols,
            records,
            checksum,
            cache: Mutex::default(),
        })
    }

    /// The entry of component `id`, compared case-insensitively; `None` when
    /// the dictionary does not define it.
    ///
    /// # Errors
    ///
    /// A parse [`FormatError`] as of [`Self::open`] when the entry cannot be
    /// read or is damaged.
    pub fn get(&self, id: &str) -> Result<Option<Arc<ComponentDictionaryEntry>>, FormatError> {
        let Some(index) = self.position(id) else {
            return Ok(None);
        };
        if let Some(entry) = self.cache().get(index) {
            return Ok(Some(entry));
        }
        let entry = Arc::new(self.read(index)?);
        self.cache().insert(index, Arc::clone(&entry));
        Ok(Some(entry))
    }

    /// Whether the dictionary defines component `id`, compared
    /// case-insensitively. It reads nothing.
    pub fn contains(&self, id: &str) -> bool {
        self.position(id).is_some()
    }

    /// The component identifiers in order.
    pub fn ids(&self) -> impl ExactSizeIterator<Item = &str> {
        self.records.iter().map(|record| &*record.id)
    }

    /// Reads every entry, in identifier order, one at a time. It keeps none
    /// in memory, and one that cannot be read does not end it.
    ///
    /// # Errors
    ///
    /// Each entry's are those of [`Self::get`].
    pub fn entries(
        &self,
    ) -> impl ExactSizeIterator<Item = Result<ComponentDictionaryEntry, FormatError>> + '_ {
        (0..self.records.len()).map(|index| self.read(index))
    }

    /// The templates of the components `ids` names, without those the
    /// dictionary does not define. `HIS`, `ASP`, and `GLU` come with the
    /// protonation variants of
    /// [`ComponentLibrary::bundled`]; the variants of the companion
    /// dictionary, which are partly fragments, are left out.
    ///
    /// # Errors
    ///
    /// Those of [`Self::get`].
    pub fn library<S: AsRef<str>>(
        &self,
        ids: impl IntoIterator<Item = S>,
    ) -> Result<ComponentLibrary, FormatError> {
        let mut library = ComponentLibrary::new();
        for id in ids {
            let id = id.as_ref();
            if library.get(id).is_some() {
                continue;
            }
            if let Some(entry) = self.get(id)? {
                let variants = bundled::derived_variants(entry.component());
                library.insert_shared(entry.shared_component(), variants);
            }
        }
        Ok(library)
    }

    /// The release of the dictionary: the latest date of its entries'
    /// changes, such as `2026-12-18`; empty when they state none.
    pub fn release(&self) -> &str {
        &self.release
    }

    /// The number of components, not counting variants.
    pub fn len(&self) -> usize {
        self.records.len()
    }

    /// Whether the dictionary has no components.
    pub fn is_empty(&self) -> bool {
        self.records.is_empty()
    }

    fn position(&self, id: &str) -> Option<usize> {
        let upper = |byte: u8| byte.to_ascii_uppercase();
        self.records
            .binary_search_by(|record| record.id.bytes().cmp(id.bytes().map(upper)))
            .ok()
    }

    fn read(&self, index: usize) -> Result<ComponentDictionaryEntry, FormatError> {
        let record = &self.records[index];
        let bytes = {
            let mut source = self.source.lock().unwrap_or_else(PoisonError::into_inner);
            read_at(&mut **source, record.offset, record.length)?
        };
        let mut crc = Crc32::new();
        crc.update(&bytes);
        if crc.finalize() != record.crc {
            return Err(damaged(
                record.offset,
                format_args!("The record of component {:?}", record.id),
            ));
        }
        Decoder::new(&bytes, record.offset).entry(&self.symbols, &record.id)
    }

    fn cache(&self) -> MutexGuard<'_, Cache> {
        self.cache.lock().unwrap_or_else(PoisonError::into_inner)
    }
}

impl PartialEq for ComponentDictionary {
    fn eq(&self, other: &Self) -> bool {
        let rows = |dictionary: &Self| dictionary.records.len();
        self.checksum == other.checksum
            && self.release == other.release
            && rows(self) == rows(other)
            && self
                .records
                .iter()
                .zip(&other.records)
                .all(|(a, b)| a.crc == b.crc && a.length == b.length && a.id == b.id)
    }
}

impl Eq for ComponentDictionary {}

impl fmt::Debug for ComponentDictionary {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("ComponentDictionary")
            .field("release", &self.release)
            .field("components", &self.records.len())
            .finish_non_exhaustive()
    }
}
