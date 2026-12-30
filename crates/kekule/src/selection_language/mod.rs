//! The selection language: text expressions that evaluate to atom
//! selections. The grammar is documented in `docs/selection-language.md` and
//! on [`crate::select`].
use crate::molecule::Perception;

mod ast;
mod eval;
mod grid;
mod print;
mod syntax;

use std::fmt;
use std::ops::Range;
use std::sync::{Arc, Mutex, PoisonError};

use crate::diagnostics::{Cancelled, DiagnosticKind, Format, FormatError};
use crate::math::Point3;
use crate::parallel::Run;
use crate::properties::PropertyKey;
use crate::structure::{AsStructureView, Positions, StructureView};
use crate::substructure::{SubstructureMatchError, SubstructureMatchOptions};
use crate::topology::{AtomSelection, Topology};

pub use ast::HostTermKind;

/// Default [`SelectParseOptions::max_input_bytes`]: 64 KiB.
const DEFAULT_SELECT_MAX_INPUT_BYTES: usize = 64 * 1024;
/// Default [`SelectParseOptions::max_depth`].
const DEFAULT_SELECT_MAX_DEPTH: usize = 256;
/// Default maximum SMARTS matches a `smarts` term visits; see
/// [`SelectEvaluateOptions::with_smarts`].
const DEFAULT_SELECT_MAX_SMARTS_MATCHES: usize = 1_000_000;

/// A parsed selection expression.
///
/// [`Display`](fmt::Display) prints the canonical text: parsing it gives an
/// equal expression. Equality compares structure, not source spelling, so
/// `elem C` equals `element C`.
#[derive(Debug, Clone, PartialEq)]
pub struct SelectionExpr {
    root: ast::Node,
}

impl fmt::Display for SelectionExpr {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        print::node(formatter, &self.root, 0)
    }
}

/// Displays one node canonically, for naming a failing term.
struct NodeDisplay<'a>(&'a ast::Node);

impl fmt::Display for NodeDisplay<'_> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        print::node(formatter, self.0, 0)
    }
}

/// Parses selection text. SMARTS patterns inside it are checked now, so
/// evaluation fails only on the evaluated structure, never on the text.
///
/// # Errors
///
/// A [`FormatError`] of format
/// [`Format::Selection`](crate::diagnostics::Format::Selection) with the
/// byte [`span`](FormatError::span) of the offending text:
/// [`DiagnosticKind::Syntax`](crate::diagnostics::DiagnosticKind::Syntax)
/// for text outside the grammar,
/// [`DiagnosticKind::InvalidValue`](crate::diagnostics::DiagnosticKind::InvalidValue)
/// for a value a keyword cannot take, and
/// [`DiagnosticKind::Limit`](crate::diagnostics::DiagnosticKind::Limit)
/// when `options` is exceeded.
pub fn parse(text: &str, options: SelectParseOptions) -> Result<SelectionExpr, FormatError> {
    SelectionExpr::parse(text, &options)
}

impl SelectionExpr {
    pub(crate) fn parse(text: &str, options: &SelectParseOptions) -> Result<Self, FormatError> {
        syntax::parse(text, options).map(|root| Self { root })
    }

    /// Evaluates the expression against a topology alone.
    ///
    /// # Errors
    ///
    /// [`SelectEvaluateError::RequiresStructure`] for terms that read
    /// coordinates or site values (`within`, `bfactor`, `occupancy`), and the
    /// other [`SelectEvaluateError`] cases.
    pub fn evaluate(
        &self,
        topology: impl Into<Arc<Topology>>,
        options: SelectEvaluateOptions<'_>,
    ) -> Result<AtomSelection, SelectEvaluateError> {
        self.evaluate_with(topology, options, Run::default())
    }

    /// [`Self::evaluate`] under a [`Run`], polling its cancellation before
    /// each term and periodically while a term matches SMARTS.
    ///
    /// # Errors
    ///
    /// As [`Self::evaluate`], and [`SelectEvaluateError::Cancelled`] once
    /// `run`'s cancellation is requested.
    pub fn evaluate_with(
        &self,
        topology: impl Into<Arc<Topology>>,
        options: SelectEvaluateOptions<'_>,
        run: Run<'_>,
    ) -> Result<AtomSelection, SelectEvaluateError> {
        let topology = topology.into();
        eval::Evaluator::new(self, &topology, None, &options, run).run()
    }

    /// Evaluates the expression against one structure view: a structure, a geometry of
    /// a set, a trajectory frame, or any other [`AsStructureView`]. The result
    /// binds to the structure's topology.
    ///
    /// # Errors
    ///
    /// The [`SelectEvaluateError`] cases other than
    /// [`RequiresStructure`](SelectEvaluateError::RequiresStructure).
    pub fn evaluate_structure(
        &self,
        structure: &impl AsStructureView,
        options: SelectEvaluateOptions<'_>,
    ) -> Result<AtomSelection, SelectEvaluateError> {
        self.evaluate_structure_with(structure, options, Run::default())
    }

    /// [`Self::evaluate_structure`] under a [`Run`]: `within` over many
    /// atoms measures ranges of them as work items on its executor, and its
    /// cancellation is polled before each term and periodically inside
    /// `within` and SMARTS matching. Every executor selects the same atoms.
    ///
    /// # Errors
    ///
    /// As [`Self::evaluate_structure`], and
    /// [`SelectEvaluateError::Cancelled`] once `run`'s cancellation is
    /// requested.
    pub fn evaluate_structure_with(
        &self,
        structure: &impl AsStructureView,
        options: SelectEvaluateOptions<'_>,
        run: Run<'_>,
    ) -> Result<AtomSelection, SelectEvaluateError> {
        let view = structure.as_structure_view();
        let topology = view.shared_topology();
        eval::Evaluator::new(self, &topology, Some(view), &options, run).run()
    }

    /// The host terms of the expression in text order, for applications that
    /// check references before evaluating.
    pub fn host_terms(&self) -> Vec<HostTerm<'_>> {
        fn visit<'a>(node: &'a ast::Node, terms: &mut Vec<HostTerm<'a>>) {
            match &node.kind {
                ast::NodeKind::Host(kind, text) => terms.push(HostTerm { kind: *kind, text }),
                ast::NodeKind::And(operands) | ast::NodeKind::Or(operands) => {
                    for operand in operands {
                        visit(operand, terms);
                    }
                }
                ast::NodeKind::Not(inner)
                | ast::NodeKind::Bonded(inner)
                | ast::NodeKind::Expand { inner, .. } => visit(inner, terms),
                ast::NodeKind::Within { reference, .. } => visit(&reference.root, terms),
                _ => {}
            }
        }
        let mut terms = Vec::new();
        visit(&self.root, &mut terms);
        terms
    }
}

/// Parse options and resource limits of the selection language.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SelectParseOptions {
    max_input_bytes: usize,
    max_depth: usize,
    host_keywords: Vec<String>,
}

impl Default for SelectParseOptions {
    fn default() -> Self {
        Self {
            max_input_bytes: DEFAULT_SELECT_MAX_INPUT_BYTES,
            max_depth: DEFAULT_SELECT_MAX_DEPTH,
            host_keywords: Vec::new(),
        }
    }
}

fn option_error(message: impl Into<String>) -> FormatError {
    FormatError::parse(Format::Selection, DiagnosticKind::InvalidValue, message)
}

impl SelectParseOptions {
    /// Maximum UTF-8 byte length of the text; 64 KiB (65,536) by default.
    pub const fn max_input_bytes(&self) -> usize {
        self.max_input_bytes
    }

    /// Sets [`Self::max_input_bytes`].
    ///
    /// # Errors
    ///
    /// [`DiagnosticKind::InvalidValue`] when the bound is zero.
    pub fn with_max_input_bytes(mut self, max_input_bytes: usize) -> Result<Self, FormatError> {
        if max_input_bytes == 0 {
            return Err(option_error(
                "The input size limit is 0. Set a positive limit.",
            ));
        }
        self.max_input_bytes = max_input_bytes;
        Ok(self)
    }

    /// Maximum nesting of parentheses and prefix operators; 256 by default.
    pub const fn max_depth(&self) -> usize {
        self.max_depth
    }

    /// Sets [`Self::max_depth`].
    ///
    /// # Errors
    ///
    /// [`DiagnosticKind::InvalidValue`] when the bound is zero.
    pub fn with_max_depth(mut self, max_depth: usize) -> Result<Self, FormatError> {
        if max_depth == 0 {
            return Err(option_error(
                "The nesting depth limit is 0. Set a positive limit.",
            ));
        }
        self.max_depth = max_depth;
        Ok(self)
    }

    /// Bare keywords that parse as [`HostTermKind::Keyword`] host terms.
    pub fn host_keywords(&self) -> &[String] {
        &self.host_keywords
    }

    /// Sets [`Self::host_keywords`], such as `displayed` and `selected`.
    ///
    /// # Errors
    ///
    /// [`DiagnosticKind::InvalidValue`] when a keyword is not a lower-case
    /// word (ASCII `a` to `z` and `_`) or is a built-in keyword. Canonical
    /// text quotes values of that form, so they never read as keywords.
    pub fn with_host_keywords(
        mut self,
        keywords: impl IntoIterator<Item = impl Into<String>>,
    ) -> Result<Self, FormatError> {
        let keywords = keywords.into_iter().map(Into::into).collect::<Vec<_>>();
        for keyword in &keywords {
            let word = !keyword.is_empty()
                && keyword
                    .chars()
                    .all(|character| character.is_ascii_lowercase() || character == '_');
            if !word || syntax::KEYWORDS.contains(&keyword.as_str()) {
                return Err(option_error(format!(
                    "The host keyword {keyword:?} is not a lower-case word, or is a selection keyword."
                )));
            }
        }
        self.host_keywords = keywords;
        Ok(self)
    }

    fn is_host_keyword(&self, word: &str) -> bool {
        self.host_keywords.iter().any(|keyword| keyword == word)
    }
}

/// Evaluation options: the host resolver and SMARTS matching bounds.
#[derive(Clone, Copy)]
pub struct SelectEvaluateOptions<'a> {
    resolver: Option<&'a dyn SelectionResolver>,
    perception: Option<&'a Perception>,
    smarts: SubstructureMatchOptions,
}

impl fmt::Debug for SelectEvaluateOptions<'_> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("SelectEvaluateOptions")
            .field("resolver", &self.resolver.is_some())
            .field("perception", &self.perception.is_some())
            .field("smarts", &self.smarts)
            .finish()
    }
}

impl Default for SelectEvaluateOptions<'_> {
    fn default() -> Self {
        Self {
            resolver: None,
            perception: None,
            smarts: SubstructureMatchOptions::default()
                .with_max_matches(DEFAULT_SELECT_MAX_SMARTS_MATCHES)
                .expect("the default SMARTS match bound is positive"),
        }
    }
}

impl<'a> SelectEvaluateOptions<'a> {
    /// The resolver of host terms, if any.
    pub fn resolver(&self) -> Option<&'a dyn SelectionResolver> {
        self.resolver
    }

    /// Sets [`Self::resolver`].
    #[must_use]
    pub fn with_resolver(mut self, resolver: &'a dyn SelectionResolver) -> Self {
        self.resolver = Some(resolver);
        self
    }

    /// The perception `aromatic`, `ring` and `smarts` terms read, if any.
    pub fn perception(&self) -> Option<&'a Perception> {
        self.perception
    }

    /// Sets [`Self::perception`]. A perception of another topology layout
    /// ([`Perception::fits`]) counts as none.
    #[must_use]
    pub fn with_perception(mut self, perception: &'a Perception) -> Self {
        self.perception = Some(perception);
        self
    }

    /// Bounds of `smarts` terms. The default allows 1,000,000 matches;
    /// exceeding a bound is an error, never a partial selection.
    pub const fn smarts(&self) -> SubstructureMatchOptions {
        self.smarts
    }

    /// Sets [`Self::smarts`].
    #[must_use]
    pub const fn with_smarts(mut self, smarts: SubstructureMatchOptions) -> Self {
        self.smarts = smarts;
        self
    }
}

/// One host term of an expression: `#3` is a [`HostTermKind::Reference`]
/// with text `3`, `$site` a [`HostTermKind::Named`] with text `site`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct HostTerm<'a> {
    kind: HostTermKind,
    text: &'a str,
}

impl<'a> HostTerm<'a> {
    /// The term's syntax.
    pub const fn kind(&self) -> HostTermKind {
        self.kind
    }

    /// The text after the sigil, or the keyword.
    pub const fn text(&self) -> &'a str {
        self.text
    }
}

/// Where a host term appears, and so what it may resolve to.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum HostRole {
    /// A term selecting atoms of the evaluated topology.
    Atoms,
    /// The reference of `within`: atoms of the evaluated topology, or points
    /// such as another object's coordinates.
    Reference,
}

/// What a resolver is asked to resolve against.
#[derive(Debug, Clone, Copy)]
pub struct HostRequest<'a> {
    topology: &'a Arc<Topology>,
    structure: Option<StructureView<'a>>,
    role: HostRole,
}

impl<'a> HostRequest<'a> {
    /// The evaluated topology; returned atoms must share its layout.
    pub fn topology(&self) -> &'a Topology {
        self.topology
    }

    /// The evaluated topology, shared.
    pub fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(self.topology)
    }

    /// The evaluated structure, when evaluation has one.
    pub const fn structure(&self) -> Option<StructureView<'a>> {
        self.structure
    }

    /// Where the term appears.
    pub const fn role(&self) -> HostRole {
        self.role
    }
}

/// A resolved host term.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum HostValue {
    /// Atoms of the evaluated topology.
    Atoms(AtomSelection),
    /// Points, accepted only for [`HostRole::Reference`].
    Points(ReferencePoints),
}

/// Points a host supplies to the reference of `within`, Cartesian, in the
/// evaluated structure's frame; no imaging is applied.
///
/// The points are indexed for neighbor search on first use, once for each
/// cutoff they are measured with, and clones share the points and their
/// indexes. A host that evaluates one selection over many structures builds
/// the reference points once and returns a clone for each structure, so
/// `within` costs time in the evaluated atoms plus the reference points
/// rather than in their product. The points may include atoms the reference
/// also selects in the evaluated structure, so one set serves every
/// structure of an evaluation; repeated points do not change a result.
#[derive(Clone, Default)]
pub struct ReferencePoints {
    shared: Arc<SharedPoints>,
}

#[derive(Default)]
struct SharedPoints {
    positions: Positions,
    /// Grids built so far, keyed by the bits of their cutoff.
    grids: Mutex<Vec<(u64, Arc<grid::Grid>)>>,
}

impl ReferencePoints {
    /// Wraps points for sharing; they are indexed when first measured.
    pub fn new(positions: Positions) -> Self {
        Self {
            shared: Arc::new(SharedPoints {
                positions,
                grids: Mutex::default(),
            }),
        }
    }

    /// The points, in nm.
    pub fn positions(&self) -> &Positions {
        &self.shared.positions
    }

    /// The number of points.
    pub fn len(&self) -> usize {
        self.points().len()
    }

    /// Whether there are no points.
    pub fn is_empty(&self) -> bool {
        self.points().is_empty()
    }

    fn points(&self) -> &[Point3] {
        self.shared.positions.values()
    }

    /// The grid of the points for `cutoff` (in nm), built on
    /// first use.
    pub(crate) fn grid(&self, cutoff: f64) -> Arc<grid::Grid> {
        let key = cutoff.to_bits();
        // A poisoned lock holds only complete grids.
        let mut grids = self
            .shared
            .grids
            .lock()
            .unwrap_or_else(PoisonError::into_inner);
        match grids.iter().find(|(bits, _)| *bits == key) {
            Some((_, grid)) => Arc::clone(grid),
            None => {
                let grid = Arc::new(grid::Grid::new(self.points(), cutoff, 0));
                grids.push((key, Arc::clone(&grid)));
                grid
            }
        }
    }
}

impl From<Positions> for ReferencePoints {
    fn from(positions: Positions) -> Self {
        Self::new(positions)
    }
}

impl fmt::Debug for ReferencePoints {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("ReferencePoints")
            .field("len", &self.len())
            .finish_non_exhaustive()
    }
}

/// A host's failure to resolve a term.
#[derive(Debug, Clone)]
pub struct HostTermError {
    message: String,
    source: Option<Arc<dyn std::error::Error + Send + Sync>>,
}

impl HostTermError {
    /// A failure described by `message`: one or two sentences, each with a
    /// capital letter and a full stop, that do not repeat a source attached
    /// with [`Self::with_source`].
    pub fn new(message: impl Into<String>) -> Self {
        Self {
            message: message.into(),
            source: None,
        }
    }

    /// Attaches the underlying cause.
    #[must_use]
    pub fn with_source(mut self, source: impl std::error::Error + Send + Sync + 'static) -> Self {
        self.source = Some(Arc::new(source));
        self
    }

    /// The host's description of the failure.
    pub fn message(&self) -> &str {
        &self.message
    }
}

impl fmt::Display for HostTermError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(&self.message)
    }
}

impl std::error::Error for HostTermError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        self.source
            .as_deref()
            .map(|source| source as &(dyn std::error::Error + 'static))
    }
}

/// Resolves host terms (`#...` references, `$name` named selections, and
/// registered host keywords) and may add points to the references of
/// `within`.
///
/// This is an extension point. An implementation must be deterministic for
/// one request, must return [`HostValue::Atoms`] bound to a snapshot sharing
/// the request's topology layout, and may return [`HostValue::Points`] only
/// when the request's role is [`HostRole::Reference`]. Points, from either
/// method, are Cartesian, in the evaluated structure's frame; no imaging is
/// applied.
///
/// Evaluation reads one structure. Other structures, such as a ligand kept
/// apart from its receptor, enter it only as points the resolver supplies
/// for a `within` reference: [`Self::resolve`] answers a reference that is a
/// host term (`within 5 of #2`), and [`Self::reference_points`] adds points
/// to any other reference (`within 5 of ligand`).
///
/// A host that evaluates one selection over many structures answers a
/// reference with the same [`ReferencePoints`] for each of them, built once
/// per evaluation: clones share one spatial index, so the cost of `within`
/// grows with the atoms plus the reference points, not their product.
pub trait SelectionResolver {
    /// Resolves one term.
    ///
    /// # Errors
    ///
    /// A [`HostTermError`] when the host does not know the term or cannot
    /// resolve it for this request.
    fn resolve(
        &self,
        term: &HostTerm<'_>,
        request: HostRequest<'_>,
    ) -> Result<HostValue, HostTermError>;

    /// Points to add to a `within` reference that is not a host term, such as
    /// `ligand` in `within 5 of ligand`.
    ///
    /// `within` measures against these points together with the atoms the
    /// reference selects in the evaluated structure. A host holding other
    /// structures in the same frame evaluates `reference` on them with
    /// [`SelectionExpr::evaluate_structure`] and returns the positions of the
    /// atoms it selects there. The points may also include the atoms the
    /// reference selects in the evaluated structure, which change nothing, so
    /// one [`ReferencePoints`] of every structure can answer for each of them.
    /// That evaluation takes whatever resolver the host passes, so references
    /// and host terms nested in `reference` resolve as in any evaluation; each
    /// nested reference is a strictly smaller part of `reference`.
    ///
    /// `reference` is part of the evaluated expression: it displays as
    /// canonical text, and spans in its evaluation errors index the text the
    /// whole expression was parsed from. `request` carries the evaluated
    /// structure and the role [`HostRole::Reference`]. A reference that is a
    /// host term goes to [`Self::resolve`] instead.
    ///
    /// The default adds no points, so a reference reads the evaluated
    /// structure alone.
    ///
    /// # Errors
    ///
    /// A [`HostTermError`] when the host cannot supply the points; evaluation
    /// then fails with [`SelectEvaluateError::Host`] naming the reference.
    fn reference_points(
        &self,
        reference: &SelectionExpr,
        request: HostRequest<'_>,
    ) -> Result<ReferencePoints, HostTermError> {
        let _ = (reference, request);
        Ok(ReferencePoints::default())
    }
}

/// A failure to evaluate a selection expression.
///
/// Every case names the failing term in canonical form and its byte span in
/// the parsed text.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum SelectEvaluateError {
    /// The term reads coordinates or site values, and evaluation has only a
    /// topology.
    RequiresStructure {
        /// The term.
        term: String,
        /// Its span.
        span: Range<usize>,
    },
    /// The term reads perception that the options do not supply.
    MissingPerception {
        /// The term.
        term: String,
        /// Its span.
        span: Range<usize>,
    },
    /// Neither the structure nor the topology holds the atom property.
    UnknownProperty {
        /// The key.
        key: PropertyKey,
        /// The term's span.
        span: Range<usize>,
    },
    /// Both the evaluated structure and its topology hold the atom property.
    AmbiguousProperty {
        /// The key.
        key: PropertyKey,
        /// The term's span.
        span: Range<usize>,
    },
    /// A value does not apply to the property column's type or unit.
    PropertyType {
        /// The key.
        key: PropertyKey,
        /// The term.
        term: String,
        /// Its span.
        span: Range<usize>,
    },
    /// The SMARTS pattern did not parse.
    InvalidSmarts {
        /// The term.
        term: String,
        /// Its span.
        span: Range<usize>,
        /// The parse failure.
        source: FormatError,
    },
    /// SMARTS matching failed, for example on missing perception or an
    /// exceeded bound.
    Smarts {
        /// The term.
        term: String,
        /// Its span.
        span: Range<usize>,
        /// The matching failure.
        source: SubstructureMatchError,
    },
    /// The expression has a host term and the options have no resolver.
    NoResolver {
        /// The term.
        term: String,
        /// Its span.
        span: Range<usize>,
    },
    /// The resolver failed to resolve a host term or to supply the points of
    /// a `within` reference.
    Host {
        /// The term.
        term: String,
        /// Its span.
        span: Range<usize>,
        /// The resolver's failure.
        source: HostTermError,
    },
    /// The resolver returned atoms of a topology that does not share the
    /// evaluated layout.
    HostTopologyMismatch {
        /// The term.
        term: String,
        /// Its span.
        span: Range<usize>,
    },
    /// The resolver returned points where atoms are required.
    HostPoints {
        /// The term.
        term: String,
        /// Its span.
        span: Range<usize>,
    },
    /// The run's [`Cancellation`](crate::diagnostics::Cancellation) stopped
    /// [`SelectionExpr::evaluate_with`] or
    /// [`SelectionExpr::evaluate_structure_with`] before or while it
    /// evaluated this term.
    Cancelled {
        /// The term.
        term: String,
        /// Its span.
        span: Range<usize>,
        /// The cancellation.
        source: Cancelled,
    },
}

impl SelectEvaluateError {
    /// The byte span of the failing term in the parsed text.
    pub fn span(&self) -> Range<usize> {
        match self {
            Self::RequiresStructure { span, .. }
            | Self::MissingPerception { span, .. }
            | Self::UnknownProperty { span, .. }
            | Self::AmbiguousProperty { span, .. }
            | Self::PropertyType { span, .. }
            | Self::InvalidSmarts { span, .. }
            | Self::Smarts { span, .. }
            | Self::NoResolver { span, .. }
            | Self::Host { span, .. }
            | Self::HostTopologyMismatch { span, .. }
            | Self::HostPoints { span, .. }
            | Self::Cancelled { span, .. } => span.clone(),
        }
    }
}

impl fmt::Display for SelectEvaluateError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::RequiresStructure { term, .. } => write!(
                formatter,
                "The term {term:?} needs coordinates. Evaluate it on a structure."
            ),
            Self::MissingPerception { term, .. } => write!(
                formatter,
                "The term {term:?} needs perception. Supply the topology's perception in the options."
            ),
            Self::UnknownProperty { key, .. } => {
                write!(formatter, "No atom property {key:?} is defined.")
            }
            Self::AmbiguousProperty { key, .. } => write!(
                formatter,
                "Both the structure and the topology define the atom property {key:?}."
            ),
            Self::PropertyType { key, term, .. } => write!(
                formatter,
                "The value in the term {term:?} does not fit the property {key:?}."
            ),
            Self::InvalidSmarts { term, .. } => {
                write!(formatter, "The term {term:?} is not valid SMARTS.")
            }
            Self::Smarts { term, .. } => write!(formatter, "Cannot match the term {term:?}."),
            Self::NoResolver { term, .. } => write!(
                formatter,
                "The term {term:?} needs a host resolver. None is set."
            ),
            Self::Host { term, .. } => write!(formatter, "Cannot resolve the term {term:?}."),
            Self::HostTopologyMismatch { term, .. } => write!(
                formatter,
                "The term {term:?} resolved to atoms of another topology layout."
            ),
            Self::HostPoints { term, .. } => write!(
                formatter,
                "The term {term:?} resolved to points. Use points only as a \"within\" reference."
            ),
            Self::Cancelled { term, .. } => {
                write!(formatter, "Evaluation stopped at the term {term:?}.")
            }
        }
    }
}

impl std::error::Error for SelectEvaluateError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::InvalidSmarts { source, .. } => Some(source),
            Self::Smarts { source, .. } => Some(source),
            Self::Host { source, .. } => Some(source),
            Self::Cancelled { source, .. } => Some(source),
            _ => None,
        }
    }
}
