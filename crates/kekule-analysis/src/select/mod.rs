//! The atom selection language: text such as `protein and name CA` or
//! `not water and within 5 of resname LIG`, evaluated to an
//! [`AtomSelection`].
//!
//! The keyword grammar follows VMD, PyMOL and MDAnalysis where they agree:
//! `and`, `or`, `not`, parentheses, value lists (`resname ALA GLY`), ranges
//! (`resid 10-50`), comparisons (`bfactor > 50`), quoted values, `within`
//! distances in ångströms unless a unit follows, expansion (`byres`, `bychain`,
//! `bymolecule`, `bonded to`), and macros such as `protein`, `water`, `ligand`,
//! `backbone`, and `sidechain`. Chain, residue, and atom identifiers are author
//! identifiers, falling back to label identifiers; `label_name`, `label_resid`
//! and `label_chain` match label identifiers only. The full grammar is in
//! `docs/selection-language.md`.
//!
//! [`select::parse`](crate::select::parse) returns a
//! [`select::SelectionExpr`](crate::select::SelectionExpr) whose `Display` is
//! its canonical text.
//! [`select::SelectionExpr::evaluate`](crate::select::SelectionExpr::evaluate)
//! evaluates topology terms against a topology;
//! [`select::SelectionExpr::evaluate_structure`](crate::select::SelectionExpr::evaluate_structure)
//! also evaluates spatial and site terms against a structure, geometry, or
//! trajectory frame. Chemistry terms read the perception the options supply;
//! [`select::atoms`](crate::select::atoms) perceives the topology itself when a
//! term needs it. Applications add `#...`, `$name`, and keyword terms through a
//! [`select::SelectionResolver`](crate::select::SelectionResolver), which may
//! answer spatial references with another object's points and add such points
//! to any `within` reference, as in `within 5 of ligand`.
//!
//! ```
//! use kekule::select::{self, SelectEvaluateOptions, SelectParseOptions};
//! use kekule::smiles;
//!
//! let topology = smiles::read("c1ccccc1O.[OH2]")?;
//! let perception = kekule::perception::Perception::perceive(&topology)?;
//! let expression = select::parse("aromatic or (element O and not water)")?;
//! assert_eq!(expression.to_string(), "aromatic or element O and not water");
//! let options = SelectEvaluateOptions {
//!     perception: Some(&perception),
//!     ..SelectEvaluateOptions::default()
//! };
//! let atoms = expression.evaluate_with(topology, &options)?;
//! assert_eq!(atoms.len(), 7);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
// The selection language: text expressions that evaluate to atom
// selections. The grammar is documented in `docs/selection-language.md` and
// on [`crate::select`].
use kekule_chem::perception::Perception;

mod ast;
mod eval;
mod grid;
mod print;
mod syntax;

use std::fmt;
use std::sync::{Arc, Mutex, PoisonError};

use crate::diagnostics::AnalysisError;
use kekule_chem::substructure::SubstructureMatchOptions;
use kekule_core::diagnostics::{DiagnosticKind, Format, FormatError};
use kekule_core::math::Point3;
use kekule_core::structure::{AsStructureView, Positions, StructureView};
use kekule_core::topology::{AtomSelection, Topology};

pub use ast::HostTermKind;

use crate::diagnostics::AnalysisErrorKind;

/// What [`atoms`] selects in: a topology, whose terms read only it, or a
/// structure, a geometry of a set, or a trajectory frame, whose spatial and
/// site terms read its coordinates too.
pub trait SelectionSource: sealed::Sealed {}

impl SelectionSource for Topology {}
impl SelectionSource for Arc<Topology> {}
impl SelectionSource for kekule_core::structure::Structure {}
impl SelectionSource for StructureView<'_> {}

mod sealed {
    use kekule_core::structure::{Structure, StructureView};
    use kekule_core::topology::Topology;
    use std::sync::Arc;

    /// The topology a source selects in, and its coordinates when it has them.
    pub trait Sealed {
        fn selection_target(&self) -> (&Topology, Option<StructureView<'_>>);
    }

    impl Sealed for Topology {
        fn selection_target(&self) -> (&Topology, Option<StructureView<'_>>) {
            (self, None)
        }
    }

    impl Sealed for Arc<Topology> {
        fn selection_target(&self) -> (&Topology, Option<StructureView<'_>>) {
            (self, None)
        }
    }

    impl Sealed for Structure {
        fn selection_target(&self) -> (&Topology, Option<StructureView<'_>>) {
            (self.topology(), Some(self.as_structure_view()))
        }
    }

    impl Sealed for StructureView<'_> {
        fn selection_target(&self) -> (&Topology, Option<StructureView<'_>>) {
            (self.topology(), Some(*self))
        }
    }
}

/// The atoms of `source` that `text` selects, in one call: it parses the
/// text, perceives the topology when a term reads chemistry (`aromatic`,
/// `ring`, `smarts`), and evaluates. `source` is a topology, or a structure
/// or other view for terms that read coordinates (`within`, `bfactor`,
/// `occupancy`).
///
/// [`parse`] and [`SelectionExpr::evaluate_with`] do the same in steps, for
/// text evaluated many times, host terms, or a perception the caller keeps.
///
/// ```
/// use kekule::select;
/// let topology = kekule::smiles::read("c1ccccc1CO.O")?;
/// let ring = select::atoms(&topology, "aromatic and not water")?;
/// assert_eq!(ring.len(), 6);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// [`AnalysisErrorKind::SelectionText`] when the text does not parse, with
/// the parse error as the source; [`AnalysisErrorKind::Perception`] when the
/// text reads chemistry and perceiving the topology fails; and the errors of
/// [`SelectionExpr::evaluate_structure`], including
/// [`AnalysisErrorKind::RequiresStructure`] for a coordinate term on a
/// topology.
pub fn atoms(
    source: &(impl SelectionSource + ?Sized),
    text: &str,
) -> Result<AtomSelection, AnalysisError> {
    let expression = parse(text).map_err(|error| {
        AnalysisError::new(
            AnalysisErrorKind::SelectionText,
            "Cannot read the selection text.",
        )
        .with_source(error)
    })?;
    let (topology, view) = sealed::Sealed::selection_target(source);
    let perception = if expression.reads_chemistry() {
        Some(Perception::perceive(topology).map_err(|error| {
            AnalysisError::new(
                AnalysisErrorKind::Perception,
                "Cannot perceive the chemistry the selection reads.",
            )
            .with_source(error)
        })?)
    } else {
        None
    };
    let options = SelectEvaluateOptions {
        perception: perception.as_ref(),
        ..SelectEvaluateOptions::default()
    };
    match view {
        Some(view) => expression.evaluate_structure_with(&view, &options),
        None => expression.evaluate_with(topology, &options),
    }
}

/// Default [`SelectParseOptions::max_input_bytes`]: 64 KiB.
const DEFAULT_SELECT_MAX_INPUT_BYTES: usize = 64 * 1024;
/// Default [`SelectParseOptions::max_depth`].
const DEFAULT_SELECT_MAX_DEPTH: usize = 256;
/// Default maximum SMARTS matches a `smarts` term visits; see
/// [`SelectEvaluateOptions::smarts`].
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
/// Uses the default options; [`parse_with()`] takes others.
///
/// # Errors
///
/// A [`FormatError`] of format [`Format::Selection`] with the byte
/// [`span`](FormatError::span) of the offending text:
/// [`DiagnosticKind::Syntax`] for text outside the grammar,
/// [`DiagnosticKind::InvalidValue`] for a value a keyword cannot take, and
/// [`DiagnosticKind::Limit`] when a limit of the options is exceeded.
/// [`DiagnosticKind::InvalidValue`] also when a bound of the options is zero or
/// a host keyword is not a lower-case word or is a selection keyword.
pub fn parse(text: &str) -> Result<SelectionExpr, FormatError> {
    parse_with(text, &Default::default())
}

/// [`parse()`] under `options`.
///
/// # Errors
///
/// As [`parse()`].
pub fn parse_with(text: &str, options: &SelectParseOptions) -> Result<SelectionExpr, FormatError> {
    SelectionExpr::parse(text, options)
}

impl SelectionExpr {
    pub(crate) fn parse(text: &str, options: &SelectParseOptions) -> Result<Self, FormatError> {
        options.check()?;
        syntax::parse(text, options).map(|root| Self { root })
    }

    /// Evaluates the expression against a topology alone.
    ///
    /// Uses the default options; [`Self::evaluate_with`] takes others.
    ///
    /// # Errors
    ///
    /// [`AnalysisErrorKind::RequiresStructure`] for terms that read
    /// coordinates or site values (`within`, `bfactor`, `occupancy`), and the
    /// other [`AnalysisError`] cases.
    pub fn evaluate(
        &self,
        topology: impl Into<Arc<Topology>>,
    ) -> Result<AtomSelection, AnalysisError> {
        self.evaluate_with(topology, &Default::default())
    }

    /// [`Self::evaluate`] under `options`.
    ///
    /// # Errors
    ///
    /// As [`Self::evaluate`].
    pub fn evaluate_with(
        &self,
        topology: impl Into<Arc<Topology>>,
        options: &SelectEvaluateOptions<'_>,
    ) -> Result<AtomSelection, AnalysisError> {
        let topology = topology.into();
        eval::Evaluator::new(self, &topology, None, options).run()
    }

    /// Evaluates the expression against one structure view: a structure, a
    /// geometry of a set, a trajectory frame, or any other [`AsStructureView`].
    /// The result binds to the structure's topology.
    ///
    /// Uses the default options; [`Self::evaluate_structure_with`] takes others.
    ///
    /// # Errors
    ///
    /// The [`AnalysisError`] cases other than
    /// [`RequiresStructure`](AnalysisErrorKind::RequiresStructure).
    ///
    /// With the `parallel` feature, `within` over many atoms measures ranges
    /// of them on rayon; the selection equals the single-threaded one.
    pub fn evaluate_structure(
        &self,
        structure: &impl AsStructureView,
    ) -> Result<AtomSelection, AnalysisError> {
        self.evaluate_structure_with(structure, &Default::default())
    }

    /// [`Self::evaluate_structure`] under `options`.
    ///
    /// # Errors
    ///
    /// As [`Self::evaluate_structure`].
    pub fn evaluate_structure_with(
        &self,
        structure: &impl AsStructureView,
        options: &SelectEvaluateOptions<'_>,
    ) -> Result<AtomSelection, AnalysisError> {
        let view = structure.as_structure_view();
        let topology = view.shared_topology();
        eval::Evaluator::new(self, &topology, Some(view), options).run()
    }

    /// Whether a term reads perceived chemistry: `aromatic`, `ring`, or
    /// `smarts`.
    fn reads_chemistry(&self) -> bool {
        fn visit(node: &ast::Node) -> bool {
            match &node.kind {
                ast::NodeKind::Flag(flag) => matches!(flag, ast::Flag::Aromatic | ast::Flag::Ring),
                ast::NodeKind::Smarts(_) => true,
                ast::NodeKind::And(operands) | ast::NodeKind::Or(operands) => {
                    operands.iter().any(visit)
                }
                ast::NodeKind::Not(inner)
                | ast::NodeKind::Bonded(inner)
                | ast::NodeKind::Expand { inner, .. } => visit(inner),
                ast::NodeKind::Within { reference, .. } => visit(&reference.root),
                _ => false,
            }
        }
        visit(&self.root)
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
///
/// [`parse`] checks the options when it runs.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SelectParseOptions {
    /// Maximum UTF-8 byte length of the text; 64 KiB (65,536) by default.
    /// Must be positive.
    pub max_input_bytes: usize,
    /// Maximum nesting of parentheses and prefix operators; 256 by default.
    /// Must be positive.
    pub max_depth: usize,
    /// Bare keywords that parse as [`HostTermKind::Keyword`] host terms, such
    /// as `displayed` and `selected`. Each must be a lower-case word (ASCII
    /// `a` to `z` and `_`) and not a built-in keyword. Canonical text quotes
    /// values of that form, so they never read as keywords.
    pub host_keywords: Vec<String>,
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
    /// Fails on a zero bound or a host keyword that could read as another
    /// term.
    fn check(&self) -> Result<(), FormatError> {
        if self.max_input_bytes == 0 {
            return Err(option_error(
                "The input size limit is 0. Set a positive limit.",
            ));
        }
        if self.max_depth == 0 {
            return Err(option_error(
                "The nesting depth limit is 0. Set a positive limit.",
            ));
        }
        for keyword in &self.host_keywords {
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
        Ok(())
    }

    fn is_host_keyword(&self, word: &str) -> bool {
        self.host_keywords.iter().any(|keyword| keyword == word)
    }
}

/// Evaluation options: the host resolver and SMARTS matching bounds.
#[derive(Clone, Copy)]
pub struct SelectEvaluateOptions<'a> {
    /// The resolver of host terms, if any.
    pub resolver: Option<&'a dyn SelectionResolver>,
    /// The perception `aromatic`, `ring` and `smarts` terms read, if any. A
    /// perception of another topology layout ([`Perception::fits`]) counts as
    /// none.
    pub perception: Option<&'a Perception>,
    /// Bounds of `smarts` terms. The default allows 1,000,000 matches;
    /// exceeding a bound is an error, never a partial selection.
    pub smarts: SubstructureMatchOptions,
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
            smarts: SubstructureMatchOptions {
                max_matches: DEFAULT_SELECT_MAX_SMARTS_MATCHES,
                ..SubstructureMatchOptions::default()
            },
        }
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
///
/// A resolver is `Send + Sync`, so that one can serve several threads.
pub trait SelectionResolver: Send + Sync {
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
    /// then fails with [`AnalysisErrorKind::Host`] naming the reference.
    fn reference_points(
        &self,
        reference: &SelectionExpr,
        request: HostRequest<'_>,
    ) -> Result<ReferencePoints, HostTermError> {
        let _ = (reference, request);
        Ok(ReferencePoints::default())
    }
}
