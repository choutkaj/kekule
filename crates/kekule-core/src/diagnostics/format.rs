use std::any::Any;
use std::fmt;
use std::sync::Arc;

use super::LimitExceeded;

/// A position in the original input text.
///
/// Lines are 1-based and count every line terminator of the original input
/// (`\n`, `\r\n`, or `\r`). Columns, when known, are 1-based byte offsets within
/// the line.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct SourceLocation {
    line: usize,
    column: Option<usize>,
}

impl SourceLocation {
    /// A location identified by its line alone.
    pub const fn at_line(line: usize) -> Self {
        Self { line, column: None }
    }

    /// A location identified by line and byte column.
    pub const fn at_column(line: usize, column: usize) -> Self {
        Self {
            line,
            column: Some(column),
        }
    }

    /// The 1-based line number.
    pub const fn line(&self) -> usize {
        self.line
    }

    /// The 1-based byte column within the line, or `None` when only the line
    /// is known.
    pub const fn column(&self) -> Option<usize> {
        self.column
    }
}

impl fmt::Display for SourceLocation {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.column {
            Some(column) => write!(formatter, "line {}, column {column}", self.line),
            None => write!(formatter, "line {}", self.line),
        }
    }
}

/// What kind of problem a parse or interpretation diagnostic reports.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DiagnosticKind {
    /// Reading the input failed, or it is not valid UTF-8.
    Io,
    /// The input exceeds a configured resource limit.
    Limit,
    /// The text does not follow the format grammar.
    Syntax,
    /// A well-formed field holds a value outside its domain, such as an unknown
    /// element symbol or a malformed number.
    InvalidValue,
    /// A field refers to something that does not exist, such as a bond
    /// endpoint outside the atom block.
    InvalidReference,
    /// Valid source content that Kekule does not support.
    Unsupported,
    /// Fields or records contradict each other, or a requested selection does
    /// not match the source.
    Inconsistent,
    /// The represented chemistry cannot be constructed or published.
    Chemistry,
    /// A writer needs a perception the source was not given;
    /// perceive it and retry.
    MissingPerception,
    /// The caller's [`Cancellation`](super::Cancellation) stopped the
    /// operation; the error carries [`Cancelled`](super::Cancelled) as its
    /// source and no partial result.
    Cancelled,
}

impl fmt::Display for DiagnosticKind {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::Io => "input or output error",
            Self::Limit => "resource limit",
            Self::Syntax => "syntax error",
            Self::InvalidValue => "invalid value",
            Self::InvalidReference => "invalid reference",
            Self::Unsupported => "unsupported content",
            Self::Inconsistent => "inconsistent content",
            Self::Chemistry => "chemistry error",
            Self::MissingPerception => "missing perception",
            Self::Cancelled => "cancelled",
        })
    }
}

/// The format a [`FormatError`] concerns.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Format {
    /// SMILES and CXSMILES.
    Smiles,
    /// SMARTS queries.
    Smarts,
    /// V2000 and V3000 Molfiles.
    Molfile,
    /// SD files.
    Sdf,
    /// CIF/mmCIF, including chemical component dictionaries.
    Mmcif,
    /// PDB.
    Pdb,
    /// Kekule's native binary serialization.
    Native,
    /// Kekule's atom selection language.
    Selection,
    /// XYZ coordinate files.
    Xyz,
    /// Kekule's indexed file of component templates.
    ComponentDictionary,
}

impl fmt::Display for Format {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::Smiles => "SMILES",
            Self::Smarts => "SMARTS",
            Self::Molfile => "Molfile",
            Self::Sdf => "SDF",
            Self::Mmcif => "mmCIF",
            Self::Pdb => "PDB",
            Self::Native => "native",
            Self::Selection => "selection",
            Self::Xyz => "XYZ",
            Self::ComponentDictionary => "component dictionary",
        })
    }
}

/// The stage of format processing at which a [`FormatError`] occurred.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum FormatStage {
    /// Reading text into a typed document, without assigning chemical meaning.
    Parse,
    /// Assigning canonical meaning to a parsed document: molecules,
    /// topologies, structures and structure sets.
    Interpret,
    /// Encoding canonical values as text, including writing to the sink.
    Write,
}

impl fmt::Display for FormatStage {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::Parse => "parse",
            Self::Interpret => "interpretation",
            Self::Write => "write",
        })
    }
}

/// Typed detail of a [`FormatError`] beyond its kind, shared by formats, for
/// the failures callers can act on.
///
/// Most failures carry no detail. A failure that only one format has carries
/// that format's own detail instead, which [`FormatError::format_detail`]
/// returns.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FormatErrorDetail {
    /// A single-molecule accessor of a SMILES interpretation found `actual`
    /// connected components instead of one.
    ComponentCount {
        /// The number of components the interpretation holds.
        actual: usize,
    },
    /// The input contains no coordinate models.
    NoCoordinateModels,
    /// An explicit coordinate-model selection is empty.
    EmptyModelSelection,
    /// An explicit conformation selection is empty.
    EmptyConformationSelection,
    /// Document-level interpretation found atom-site data in more than one
    /// data block.
    MultipleAtomSiteBlocks,
    /// A coordinate model was requested more than once.
    DuplicateRequestedModel {
        /// The requested model ID.
        model_id: String,
    },
    /// A requested coordinate model is not present.
    UnknownRequestedModel {
        /// The requested model ID.
        model_id: String,
    },
    /// Interpreting this coordinate model failed; the error's kind, location
    /// and message describe the failure within it.
    Model {
        /// The model ID.
        model_id: String,
    },
    /// Interpreting the zero-based caller-supplied conformation selection
    /// `selection` failed; the error's kind, location and message describe
    /// the failure within it.
    Conformation {
        /// The zero-based selection index.
        selection: usize,
    },
    /// This coordinate model has a molecule partition, chemistry,
    /// connectivity or hierarchy inconsistent with the first one.
    InconsistentTopology {
        /// The model ID.
        model_id: String,
    },
    /// This coordinate model has an atom identity set inconsistent with the
    /// first one.
    InconsistentAtomSet {
        /// The model ID.
        model_id: String,
    },
    /// This coordinate model orders its atom identities differently from the
    /// first one.
    InconsistentDenseAtomOrder {
        /// The model ID.
        model_id: String,
    },
    /// A record title or name cannot be written: an SDF or Molfile title, or
    /// a SMILES record name.
    Title,
    /// An SDF data field cannot be written, or holds an invalid value.
    DataField {
        /// The field name.
        name: String,
    },
    /// The written structure, geometry, or trajectory frame has this state,
    /// which the format cannot carry, and the writer's policy for it is
    /// [`UnrepresentablePolicy::Fail`](super::UnrepresentablePolicy::Fail).
    UnrepresentableState(GeometryField),
    /// A configured or built-in resource limit was exceeded; the kind is
    /// [`DiagnosticKind::Limit`].
    LimitExceeded(LimitExceeded),
}

/// Geometry, structure set, or trajectory frame state named by
/// [`FormatErrorDetail::UnrepresentableState`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum GeometryField {
    /// A geometry's or frame's periodic cell.
    Cell,
    /// The origin of a geometry's or frame's periodic cell, the corner its
    /// vectors start from, where it is not the coordinate origin.
    CellOrigin,
    /// A geometry's or frame's time.
    Time,
    /// A geometry's or frame's MD step.
    Step,
    /// A geometry's or frame's velocities.
    Velocities,
    /// A geometry's or frame's forces.
    Forces,
    /// A geometry's or frame's per-atom properties.
    AtomProperties,
    /// A geometry's or frame's own properties.
    Properties,
    /// A structure set's own properties.
    SetProperties,
    /// The properties of a written topology: its own, and those of its
    /// atoms, bonds, residues, and chains.
    TopologyProperties,
    /// A structure's crystallographic occupancies.
    Occupancies,
    /// A structure's crystallographic B factors.
    BFactors,
}

impl GeometryField {
    /// The verb for the field as the subject: "have" for a plural field,
    /// "has" otherwise.
    #[doc(hidden)]
    pub const fn verb(self) -> &'static str {
        match self {
            GeometryField::Velocities
            | GeometryField::Forces
            | GeometryField::AtomProperties
            | GeometryField::Properties
            | GeometryField::SetProperties
            | GeometryField::TopologyProperties
            | GeometryField::Occupancies
            | GeometryField::BFactors => "have",
            _ => "has",
        }
    }
}

impl fmt::Display for GeometryField {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::Cell => "periodic cell",
            Self::CellOrigin => "cell origin",
            Self::Time => "time",
            Self::Step => "MD step",
            Self::Velocities => "velocities",
            Self::Forces => "forces",
            Self::AtomProperties => "per-atom geometry properties",
            Self::Properties => "geometry properties",
            Self::SetProperties => "structure set properties",
            Self::TopologyProperties => "topology properties",
            Self::Occupancies => "occupancies",
            Self::BFactors => "B factors",
        })
    }
}

/// Atom state named by a PDB or mmCIF writer error.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum AtomField {
    /// The atom's isotope; PDB writes deuterium (`D`) and tritium (`T`)
    /// alone.
    Isotope,
    /// The atom's radical electrons.
    Radical,
    /// The atom's fixed implicit hydrogen count; readers infer implicit
    /// hydrogens from valence.
    Hydrogens,
    /// The atom's atom-map number.
    AtomMap,
    /// mmCIF `_atom_site.label_asym_id`.
    LabelAsymId,
    /// The source `asym_id` recorded in mmCIF provenance.
    SourceAsymId,
    /// mmCIF `_atom_site.type_symbol`.
    TypeSymbol,
}

impl AtomField {
    /// The verb for the field as the subject: "have" for a plural field,
    /// "has" otherwise.
    #[doc(hidden)]
    pub const fn verb(self) -> &'static str {
        match self {
            Self::Radical => "have",
            _ => "has",
        }
    }
}

impl fmt::Display for AtomField {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::Isotope => "isotope",
            Self::Radical => "radical electrons",
            Self::Hydrogens => "fixed implicit hydrogen count",
            Self::AtomMap => "atom-map number",
            Self::LabelAsymId => "label_asym_id",
            Self::SourceAsymId => "source asym_id",
            Self::TypeSymbol => "type_symbol",
        })
    }
}

/// Why a PDB or mmCIF writer cannot write a periodic cell as the structure's
/// cell.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CellReason {
    /// The geometries have different cells; an entry or block has one cell.
    GeometryCellsDiffer,
    /// The cell is not periodic along all three axes.
    PartiallyPeriodic,
    /// The cell does not have `a` along x and `b` in the xy plane, as the
    /// coordinates assume.
    NonstandardOrientation,
    /// The written parameters are PDB's 1 Å placeholder cube, which readers
    /// take to mean no crystal lattice.
    Placeholder,
    /// A length or angle does not fit its PDB `CRYST1` columns.
    ParametersOutOfRange,
}

/// Writes the reason as a sentence, such as `The cell is not periodic along
/// all three axes.`
impl fmt::Display for CellReason {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::GeometryCellsDiffer => "The geometries have different cells.",
            Self::PartiallyPeriodic => "The cell is not periodic along all three axes.",
            Self::NonstandardOrientation => {
                "Cell vector a is not along x, or b is not in the xy plane."
            }
            Self::Placeholder => "The cell is PDB's 1 Å placeholder cube.",
            Self::ParametersOutOfRange => "A cell parameter does not fit its CRYST1 columns.",
        })
    }
}

/// A failure to parse, interpret or write a format, SMARTS included.
///
/// [`kind`](Self::kind) is the stable classification callers match on;
/// [`detail`](Self::detail) adds typed data for the failures that have it. The
/// [message](Self::message) is human-readable detail, not an API contract. When
/// another error caused this one, [`source`](std::error::Error::source) returns
/// it and `Display` does not repeat it.
#[derive(Debug, Clone)]
pub struct FormatError(Box<FormatErrorData>);

#[derive(Debug, Clone)]
struct FormatErrorData {
    format: Format,
    stage: FormatStage,
    kind: DiagnosticKind,
    location: Option<SourceLocation>,
    byte_offset: Option<u64>,
    span: Option<std::ops::Range<usize>>,
    record: Option<usize>,
    message: String,
    detail: Option<FormatErrorDetail>,
    format_detail: Option<Arc<dyn FormatDetail>>,
    source: Option<Arc<dyn std::error::Error + Send + Sync>>,
}

/// A detail that only one format's failures carry, such as
/// [`MmcifWriteErrorKind`](kekule_io::mmcif::MmcifWriteErrorKind), reached by
/// its type through [`FormatError::format_detail`].
trait FormatDetail: Any + fmt::Debug + Send + Sync {}

impl<T: Any + fmt::Debug + Send + Sync> FormatDetail for T {}

/// Constructors of write-stage [`FormatError`]s for one format, following the
/// writer failure taxonomy: cannot encode, missing perception, limit,
/// inconsistent source, and sink.
#[derive(Debug, Clone, Copy)]
#[doc(hidden)]
pub struct WriteErrors(Format);

impl WriteErrors {
    /// The constructors for `format`.
    pub const fn new(format: Format) -> Self {
        Self(format)
    }

    /// The format, or the requested format version, cannot encode valid
    /// source content without losing or changing it.
    pub fn unsupported(self, message: impl Into<String>) -> FormatError {
        FormatError::write(self.0, DiagnosticKind::Unsupported, message)
    }

    /// The source lacks perception the writer requires.
    pub fn missing_perception(self, message: impl Into<String>) -> FormatError {
        FormatError::write(self.0, DiagnosticKind::MissingPerception, message)
    }

    /// A bounded writer calculation could not complete within `limit`;
    /// `subject` starts the sentence, such as `Canonical labeling`.
    pub fn resource_limit(self, subject: &str, limit: LimitExceeded) -> FormatError {
        FormatError::write(
            self.0,
            DiagnosticKind::Limit,
            format!("{subject} exceeded its {}.", limit.describe()),
        )
        .exceeding(limit)
    }

    /// The source is internally inconsistent or incomplete, for example a
    /// structure without positions for every atom.
    pub fn invalid_structure(self, message: impl Into<String>) -> FormatError {
        FormatError::write(self.0, DiagnosticKind::Inconsistent, message)
    }

    /// The output sink failed.
    pub fn io(self, error: std::io::Error) -> FormatError {
        FormatError::sink(self.0, error)
    }
}

impl FormatError {
    fn new(
        format: Format,
        stage: FormatStage,
        kind: DiagnosticKind,
        message: impl Into<String>,
    ) -> Self {
        Self(Box::new(FormatErrorData {
            format,
            stage,
            kind,
            location: None,
            byte_offset: None,
            span: None,
            record: None,
            message: message.into(),
            detail: None,
            format_detail: None,
            source: None,
        }))
    }

    #[doc(hidden)]
    pub fn parse(format: Format, kind: DiagnosticKind, message: impl Into<String>) -> Self {
        Self::new(format, FormatStage::Parse, kind, message)
    }

    #[doc(hidden)]
    pub fn interpret(format: Format, kind: DiagnosticKind, message: impl Into<String>) -> Self {
        Self::new(format, FormatStage::Interpret, kind, message)
    }

    #[doc(hidden)]
    pub fn write(format: Format, kind: DiagnosticKind, message: impl Into<String>) -> Self {
        Self::new(format, FormatStage::Write, kind, message)
    }

    /// A failure of the output sink, keeping `error` as the source.
    #[doc(hidden)]
    pub fn sink(format: Format, error: std::io::Error) -> Self {
        Self::write(format, DiagnosticKind::Io, "").with_source(error)
    }

    #[must_use]
    #[doc(hidden)]
    pub fn at(mut self, location: SourceLocation) -> Self {
        self.0.location = Some(location);
        self
    }

    #[must_use]
    #[doc(hidden)]
    pub fn with_location(mut self, location: Option<SourceLocation>) -> Self {
        self.0.location = location;
        self
    }

    /// Moves the location to `line`, keeping its column.
    #[must_use]
    #[doc(hidden)]
    pub fn on_line(mut self, line: usize) -> Self {
        self.0.location = Some(match self.0.location.and_then(|location| location.column) {
            Some(column) => SourceLocation::at_column(line, column),
            None => SourceLocation::at_line(line),
        });
        self
    }

    /// Shifts the column by `offset` bytes, for an error located within a
    /// nested part of its record.
    #[must_use]
    #[doc(hidden)]
    pub fn shift_column(mut self, offset: usize) -> Self {
        if let Some(SourceLocation {
            line,
            column: Some(column),
        }) = self.0.location
        {
            self.0.location = Some(SourceLocation::at_column(line, column + offset));
        }
        self
    }

    /// Locates the failure at a byte offset of binary input.
    #[must_use]
    #[doc(hidden)]
    pub fn at_byte(mut self, offset: u64) -> Self {
        self.0.byte_offset = Some(offset);
        self
    }

    /// Records the byte range of the input the failure concerns.
    #[must_use]
    #[doc(hidden)]
    pub fn with_span(mut self, span: std::ops::Range<usize>) -> Self {
        self.0.span = Some(span);
        self
    }

    #[must_use]
    #[doc(hidden)]
    pub fn in_record(mut self, record: usize) -> Self {
        self.0.record = Some(record);
        self
    }

    #[must_use]
    #[doc(hidden)]
    pub fn in_format(mut self, format: Format) -> Self {
        self.0.format = format;
        self
    }

    #[must_use]
    #[doc(hidden)]
    pub fn with_detail(mut self, detail: FormatErrorDetail) -> Self {
        self.0.detail = Some(detail);
        self
    }

    /// Attaches the detail that only this format's failures have, such as
    /// a writer's `*WriteErrorKind`.
    #[must_use]
    #[doc(hidden)]
    pub fn with_format_detail(mut self, detail: impl Any + fmt::Debug + Send + Sync) -> Self {
        self.0.format_detail = Some(Arc::new(detail));
        self
    }

    /// Marks the error as exhaustion of `limit`.
    #[must_use]
    #[doc(hidden)]
    pub fn exceeding(self, limit: LimitExceeded) -> Self {
        self.with_detail(FormatErrorDetail::LimitExceeded(limit))
    }

    /// The exceeded limit, for a [`DiagnosticKind::Limit`] failure that
    /// counts one.
    pub fn limit_exceeded(&self) -> Option<LimitExceeded> {
        match self.detail() {
            Some(FormatErrorDetail::LimitExceeded(limit)) => Some(*limit),
            _ => None,
        }
    }

    #[must_use]
    #[doc(hidden)]
    pub fn with_source(mut self, source: impl std::error::Error + Send + Sync + 'static) -> Self {
        self.0.source = Some(Arc::new(source));
        self
    }

    /// The format processed when the failure occurred.
    pub fn format(&self) -> Format {
        self.0.format
    }

    /// Whether parsing, interpretation or writing failed.
    pub fn stage(&self) -> FormatStage {
        self.0.stage
    }

    /// The stable classification of the failure.
    pub fn kind(&self) -> DiagnosticKind {
        self.0.kind
    }

    /// The input location the failure concerns, when it concerns specific
    /// source text. SMILES and SMARTS locations carry the byte column within
    /// the record; other formats locate a line.
    pub fn location(&self) -> Option<SourceLocation> {
        self.0.location
    }

    /// The 0-based byte offset of binary input the failure concerns, for
    /// the native format and component dictionaries, whose input has no
    /// lines.
    pub fn byte_offset(&self) -> Option<u64> {
        self.0.byte_offset
    }

    /// The byte range of the input the failure concerns, for inputs parsed
    /// as one expression, such as selection-language text; the location
    /// gives its start.
    pub fn span(&self) -> Option<std::ops::Range<usize>> {
        self.0.span.clone()
    }

    /// The 1-based number of the record the failure concerns, for
    /// record-oriented input and output such as SDF.
    pub fn record(&self) -> Option<usize> {
        self.0.record
    }

    /// Typed detail of the failure, when it has any.
    pub fn detail(&self) -> Option<&FormatErrorDetail> {
        self.0.detail.as_ref()
    }

    /// The detail that only this failure's format has, when it is of type
    /// `T`: `kekule::mmcif::MmcifWriteErrorKind`,
    /// `kekule::pdb::PdbWriteErrorKind`, or
    /// `kekule::native::NativeReadErrorKind`.
    ///
    /// ```
    /// use kekule::native::{NativeReadErrorKind, NativeReadOptions};
    ///
    /// let error = kekule::native::read(&b"not native"[..])
    ///     .unwrap_err();
    /// assert_eq!(
    ///     error.format_detail::<NativeReadErrorKind>(),
    ///     Some(&NativeReadErrorKind::Magic)
    /// );
    /// ```
    pub fn format_detail<T: Any>(&self) -> Option<&T> {
        let detail: &dyn Any = self.0.format_detail.as_deref()?;
        detail.downcast_ref()
    }

    /// What went wrong, in one or two sentences, without the format, stage,
    /// location, record or source; empty when the source says it all.
    pub fn message(&self) -> &str {
        &self.0.message
    }
}

/// Writes the stage that failed, the format and the place, such as `Cannot
/// parse the SDF input in record 3 at line 12.`, followed by the message.
impl fmt::Display for FormatError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        let format = self.0.format;
        match self.0.stage {
            FormatStage::Parse => write!(formatter, "Cannot parse the {format} input")?,
            FormatStage::Interpret => write!(formatter, "Cannot interpret the {format} input")?,
            FormatStage::Write => write!(formatter, "Cannot write the {format} output")?,
        }
        if let Some(record) = self.0.record {
            write!(formatter, " in record {record}")?;
        }
        if let Some(location) = self.0.location {
            write!(formatter, " at {location}")?;
        }
        if let Some(offset) = self.0.byte_offset {
            write!(formatter, " at byte {offset}")?;
        }
        formatter.write_str(".")?;
        if !self.0.message.is_empty() {
            write!(formatter, " {}", self.0.message)?;
        }
        Ok(())
    }
}

impl std::error::Error for FormatError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        self.0
            .source
            .as_deref()
            .map(|source| source as &(dyn std::error::Error + 'static))
    }
}

/// How interpretation treats source content it does not support.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub enum UnsupportedContent {
    /// Fail with a [`DiagnosticKind::Unsupported`] error.
    #[default]
    Reject,
    /// Omit the content and record a typed report entry naming it.
    Report,
}
