//! Reading or writing a structure file in one call, in the format its name
//! or content shows.
//!
//! [`read_structure`] and [`write_structure`] take the format from
//! [`detect_structure_format`] and hand the file to that format's module,
//! the native one included. A failure is a [`StructureFileError`].
use std::fmt;
use std::path::Path;
use std::sync::Arc;

use kekule_core::diagnostics::{FormatError, WriteReport};
use kekule_core::structure::Structure;

use kekule_io::formats::{detect_structure_format, StructureFormat};

/// What went wrong reading or writing a structure file.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StructureFileErrorKind {
    /// The file could not be opened, read, or written; the source is the
    /// I/O error.
    Io,
    /// Neither the file's name nor its content shows a structure format.
    UnknownFormat,
    /// The format holds no structure with coordinates (SMILES, a chemical
    /// component), or cannot be written here; the payload names it.
    Unsupported(StructureFormat),
    /// The format's reader or writer failed; the source is its
    /// [`FormatError`].
    Format(StructureFormat),
}

/// A failure of [`read_structure`] or [`write_structure`]: its
/// [`kind`](Self::kind), the file, and the underlying error as the
/// [`source`](std::error::Error::source).
#[derive(Debug, Clone)]
pub struct StructureFileError {
    kind: StructureFileErrorKind,
    path: String,
    source: Option<Arc<dyn std::error::Error + Send + Sync>>,
}

impl StructureFileError {
    fn new(kind: StructureFileErrorKind, path: &Path) -> Self {
        Self {
            kind,
            path: path.display().to_string(),
            source: None,
        }
    }

    fn with_source(mut self, source: impl std::error::Error + Send + Sync + 'static) -> Self {
        self.source = Some(Arc::new(source));
        self
    }

    fn format(format: StructureFormat, path: &Path) -> impl FnOnce(FormatError) -> Self + '_ {
        move |error| Self::new(StructureFileErrorKind::Format(format), path).with_source(error)
    }

    /// What went wrong.
    pub fn kind(&self) -> StructureFileErrorKind {
        self.kind
    }

    /// The path of the file, as given.
    pub fn path(&self) -> &str {
        &self.path
    }

    /// The reader's or writer's error, for a [`StructureFileErrorKind::Format`]
    /// failure.
    pub fn format_error(&self) -> Option<&FormatError> {
        self.source.as_deref()?.downcast_ref()
    }
}

impl fmt::Display for StructureFileError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        let path = &self.path;
        match self.kind {
            StructureFileErrorKind::Io => write!(formatter, "Cannot access {path:?}."),
            StructureFileErrorKind::UnknownFormat => write!(
                formatter,
                "Cannot tell the structure format of {path:?} from its name or content. \
                 Give it an extension such as .pdb, .cif, .sdf, .mol or .xyz."
            ),
            StructureFileErrorKind::Unsupported(format) => write!(
                formatter,
                "{path:?} is {}, which holds no structure with coordinates to read or write \
                 here.",
                article(format)
            ),
            StructureFileErrorKind::Format(format) => {
                write!(
                    formatter,
                    "Cannot read or write {path:?} as {}.",
                    format.name()
                )
            }
        }
    }
}

impl std::error::Error for StructureFileError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        self.source
            .as_deref()
            .map(|source| source as &(dyn std::error::Error + 'static))
    }
}

/// The format's name with its article, such as "a SMILES file".
fn article(format: StructureFormat) -> String {
    match format {
        StructureFormat::Component => "a chemical component entry".to_owned(),
        format => format!("a {} file", format.name()),
    }
}

/// Reads the structure in the file at `path`, in the format its extension
/// or content shows ([`detect_structure_format`]): the first record of an
/// SD file, the first model of a PDB or mmCIF entry, the first frame of an
/// XYZ file, or a native structure. Each format's module reads the rest
/// and takes options.
///
/// ```no_run
/// let structure = kekule::formats::read_structure("1ake.cif")?;
/// let ligand = kekule::formats::read_structure("ligand.sdf")?;
/// # Ok::<(), kekule::formats::StructureFileError>(())
/// ```
///
/// # Errors
///
/// [`StructureFileErrorKind::Io`] when the file cannot be read,
/// [`StructureFileErrorKind::UnknownFormat`] when no format is detected,
/// [`StructureFileErrorKind::Unsupported`] for SMILES and chemical
/// components, which hold no coordinates, and
/// [`StructureFileErrorKind::Format`] when the format's reader fails.
pub fn read_structure(path: impl AsRef<Path>) -> Result<Structure, StructureFileError> {
    let path = path.as_ref();
    let bytes = std::fs::read(path).map_err(|error| {
        StructureFileError::new(StructureFileErrorKind::Io, path).with_source(error)
    })?;
    let name = path.to_string_lossy();
    let format = detect_structure_format(&name, &bytes)
        .ok_or_else(|| StructureFileError::new(StructureFileErrorKind::UnknownFormat, path))?;
    let failed = StructureFileError::format(format, path);
    if format == StructureFormat::Native {
        return crate::native::read(bytes.as_slice())
            .and_then(crate::native::NativeObject::into_structure)
            .map_err(failed);
    }
    let text = match String::from_utf8(bytes) {
        Ok(text) => text,
        Err(error) => {
            return Err(
                StructureFileError::new(StructureFileErrorKind::Format(format), path)
                    .with_source(error),
            )
        }
    };
    match format {
        StructureFormat::Molfile => kekule_io::molfile::read(&text),
        StructureFormat::Sdf => kekule_io::sdf::read(&text),
        StructureFormat::Mmcif => kekule_io::mmcif::read(&text),
        StructureFormat::Pdb => kekule_io::pdb::read(&text),
        StructureFormat::Xyz => kekule_io::xyz::read(&text),
        StructureFormat::Smiles | StructureFormat::Component | StructureFormat::Native => {
            return Err(StructureFileError::new(
                StructureFileErrorKind::Unsupported(format),
                path,
            ))
        }
    }
    .map_err(failed)
}

/// Writes `structure` to the file at `path`, in the format its extension
/// names (`.pdb`, `.cif`, `.sdf`, `.mol`, `.xyz`, or the native extension),
/// and returns the [`WriteReport`] of what the format left out. The native
/// format leaves nothing out. Each format's module takes options.
///
/// ```no_run
/// # fn example(structure: &kekule::structure::Structure) -> Result<(), kekule::formats::StructureFileError> {
/// let report = kekule::formats::write_structure("pocket.pdb", structure)?;
/// assert!(report.is_empty(), "left out: {report:?}");
/// # Ok(())
/// # }
/// ```
///
/// # Errors
///
/// [`StructureFileErrorKind::UnknownFormat`] when the extension names no
/// structure format, [`StructureFileErrorKind::Unsupported`] for SMILES and
/// chemical components, [`StructureFileErrorKind::Format`] when the format's
/// writer refuses the structure, and [`StructureFileErrorKind::Io`] when the
/// file cannot be written. Nothing is written unless the writer succeeds.
pub fn write_structure(
    path: impl AsRef<Path>,
    structure: &Structure,
) -> Result<WriteReport, StructureFileError> {
    let path = path.as_ref();
    let name = path.to_string_lossy();
    let format = detect_structure_format(&name, b"")
        .ok_or_else(|| StructureFileError::new(StructureFileErrorKind::UnknownFormat, path))?;
    let failed = StructureFileError::format(format, path);
    let (bytes, report) = match format {
        StructureFormat::Molfile => kekule_io::molfile::write(structure).map(text_bytes),
        StructureFormat::Sdf => kekule_io::sdf::write(structure).map(text_bytes),
        StructureFormat::Mmcif => kekule_io::mmcif::write(structure).map(text_bytes),
        StructureFormat::Pdb => kekule_io::pdb::write(structure).map(text_bytes),
        StructureFormat::Xyz => kekule_io::xyz::write(structure).map(text_bytes),
        StructureFormat::Native => {
            crate::native::write(structure).map(|bytes| (bytes, WriteReport::empty()))
        }
        StructureFormat::Smiles | StructureFormat::Component => {
            return Err(StructureFileError::new(
                StructureFileErrorKind::Unsupported(format),
                path,
            ))
        }
    }
    .map_err(failed)?;
    std::fs::write(path, bytes).map_err(|error| {
        StructureFileError::new(StructureFileErrorKind::Io, path).with_source(error)
    })?;
    Ok(report)
}

fn text_bytes((text, report): (String, WriteReport)) -> (Vec<u8>, WriteReport) {
    (text.into_bytes(), report)
}
