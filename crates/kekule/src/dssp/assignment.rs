//! Secondary-structure assignment: the entry points, the reusable plan, its
//! options and limits, and the per-residue result, report, and error types.

use crate::diagnostics::{Cancelled, LimitExceeded, TopologyMismatch};
use std::collections::BTreeMap;
use std::fmt;

use crate::parallel::Run;
use std::sync::Arc;

use crate::structure::AsStructureView;
use crate::topology::polymer::BackboneRole;
use crate::topology::{ResidueIndex, Topology};
use crate::units::{Angle, MolarEnergy};

/// Assigns DSSP secondary structure to the protein residues in `structure`.
///
/// Amino-acid residues, and unclassified residues with a complete backbone,
/// are eligible without source sequence labels. Each chain uses label
/// numbering when complete, otherwise numeric author numbering when complete,
/// otherwise its topology hierarchy order. Insertion codes break numbered ties.
///
/// `structure` is any structure view: a [`Structure`](crate::structure::Structure), a
/// geometry of a structure set, a trajectory frame, or a borrowed
/// [`StructureView`](crate::structure::StructureView).
///
/// # Errors
///
/// - [`DsspError::NoAnalyzableProteinResidues`] when no residue has a complete
///   `N`/`CA`/`C`/`O` backbone.
/// - [`DsspError::AmbiguousBackboneAtom`] when a residue repeats a backbone
///   atom name.
/// - [`DsspError::CoordinateOutOfRange`], [`DsspError::DegenerateBackboneGeometry`]
///   or [`DsspError::NonFiniteGeometry`] for backbone geometry DSSP cannot
///   evaluate.
/// - [`DsspError::LimitExceeded`] when the work exceeds a bound of
///   [`DsspOptions::limits`].
/// - [`DsspError::InvalidPolyprolineStretch`] when
///   [`DsspOptions::min_polyproline_stretch`] is neither 2 nor 3.
pub fn assign(
    structure: &(impl AsStructureView + ?Sized),
    options: DsspOptions,
) -> Result<DsspResult, DsspError> {
    assign_with(structure, options, Run::default())
}

/// [`assign`] under a [`Run`]. Each stage splits its atoms or residues
/// into contiguous ranges on the run's executor; only the short steps
/// between stages, placing residues in chain segments and assembling beta
/// ladders and sheets, run on the calling thread. Progress counts the
/// stages done, of five.
///
/// ```
/// use kekule::dssp::{self, DsspOptions};
/// use kekule::parallel::{Executor, Run};
/// use std::num::NonZeroUsize;
///
/// /// Runs every work item on the calling thread, last first.
/// struct Reversed;
///
/// impl Executor for Reversed {
///     fn parallelism(&self) -> NonZeroUsize {
///         NonZeroUsize::new(4).unwrap()
///     }
///
///     fn run(&self, count: usize, body: &(dyn Fn(usize) + Sync)) {
///         (0..count).rev().for_each(body);
///     }
/// }
///
/// let text = std::fs::read_to_string(concat!(
///     env!("CARGO_MANIFEST_DIR"),
///     "/tests/fixtures/mmcif/1AKE.cif"
/// ))?;
/// let structure = kekule::mmcif::parse_str(&text, Default::default())?
///     .interpret(Default::default())?
///     .into_structure();
/// let options = DsspOptions::default();
/// assert_eq!(
///     dssp::assign_with(&structure, options, Run::new().with_executor(&Reversed)),
///     dssp::assign(&structure, options)
/// );
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// As [`assign`], and [`DsspError::Cancelled`] once `run`'s cancellation is
/// requested.
pub fn assign_with(
    structure: &(impl AsStructureView + ?Sized),
    options: DsspOptions,
    run: Run<'_>,
) -> Result<DsspResult, DsspError> {
    options.check()?;
    let structure = structure.as_structure_view();
    run.check().map_err(DsspError::Cancelled)?;
    let prepared =
        super::kernel::Prepared::new(structure.topology(), run.executor(), run.cancellation())
            .map_err(DsspError::Cancelled)?;
    super::kernel::assign(&prepared, structure, options, run)
}

/// DSSP assignment prepared once for every structure of one topology
/// layout, such as each frame of a trajectory.
///
/// Preparing reads everything assignment needs from the topology: which
/// molecules the hierarchy leaves out, the chains and residues in DSSP
/// order, each residue's backbone atoms, and its source labels. Each
/// [`Self::assign`] then reads only backbone coordinates and returns what
/// [`assign`] returns, errors included, for any structure whose topology
/// [shares the layout](Topology::shares_layout).
///
/// ```
/// use kekule::dssp::{self, DsspOptions, DsspPlan};
///
/// let text = std::fs::read_to_string(concat!(
///     env!("CARGO_MANIFEST_DIR"),
///     "/tests/fixtures/mmcif/1AKE.cif"
/// ))?;
/// let structure = kekule::mmcif::parse_str(&text, Default::default())?
///     .interpret(Default::default())?
///     .into_structure();
/// let plan = DsspPlan::new(structure.shared_topology(), DsspOptions::default());
/// assert_eq!(plan.assign(&structure), dssp::assign(&structure, DsspOptions::default()));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone)]
pub struct DsspPlan {
    topology: Arc<Topology>,
    options: DsspOptions,
    prepared: super::kernel::Prepared,
}

impl fmt::Debug for DsspPlan {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("DsspPlan")
            .field("atom_count", &self.topology.atom_count())
            .field("peptide_residues", &self.prepared.peptide_residues())
            .field("options", &self.options)
            .finish_non_exhaustive()
    }
}

impl DsspPlan {
    /// Prepares assignment of `topology`'s structures with `options`, on
    /// the calling thread.
    pub fn new(topology: impl Into<Arc<Topology>>, options: DsspOptions) -> Self {
        let topology = topology.into();
        let prepared = super::kernel::Prepared::new(&topology, Run::new().executor(), None)
            .expect("preparing without a cancellation never stops");
        Self {
            topology,
            options,
            prepared,
        }
    }

    /// [`Self::new`] under a [`Run`]. Preparing splits the chains into
    /// ranges of near-equal atom counts on the run's executor, and returns the
    /// plan [`Self::new`] returns on any executor. It polls the cancellation
    /// as it reads atoms and residues, and reports no progress.
    ///
    /// ```
    /// use kekule::dssp::{DsspOptions, DsspPlan};
    /// use kekule::parallel::{Run, ScopedThreads};
    /// use std::num::NonZeroUsize;
    ///
    /// let text = std::fs::read_to_string(concat!(
    ///     env!("CARGO_MANIFEST_DIR"),
    ///     "/tests/fixtures/mmcif/1AKE.cif"
    /// ))?;
    /// let structure = kekule::mmcif::parse_str(&text, Default::default())?
    ///     .interpret(Default::default())?
    ///     .into_structure();
    /// let threads = ScopedThreads::new(NonZeroUsize::new(4).unwrap());
    /// let run = Run::new().with_executor(&threads);
    /// let plan = DsspPlan::new_with(structure.shared_topology(), DsspOptions::default(), run)?;
    /// let serial = DsspPlan::new(structure.shared_topology(), DsspOptions::default());
    /// assert_eq!(plan.assign_with(&structure, run), serial.assign(&structure));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// [`Cancelled`] once `run`'s cancellation is requested.
    pub fn new_with(
        topology: impl Into<Arc<Topology>>,
        options: DsspOptions,
        run: Run<'_>,
    ) -> Result<Self, Cancelled> {
        run.check()?;
        let topology = topology.into();
        let prepared = super::kernel::Prepared::new(&topology, run.executor(), run.cancellation())?;
        Ok(Self {
            topology,
            options,
            prepared,
        })
    }

    /// The topology whose layout every assigned structure must share.
    pub fn topology(&self) -> &Topology {
        &self.topology
    }

    /// The options every assignment uses.
    pub const fn options(&self) -> DsspOptions {
        self.options
    }

    /// Assigns `structure`, as [`assign`] does.
    ///
    /// # Errors
    ///
    /// [`DsspError::InvalidPolyprolineStretch`] when the plan's
    /// [`DsspOptions::min_polyproline_stretch`] is neither 2 nor 3,
    /// [`DsspError::TopologyMismatch`] when `structure`'s topology does not
    /// share the plan's layout, otherwise the errors of [`assign`].
    pub fn assign(
        &self,
        structure: &(impl AsStructureView + ?Sized),
    ) -> Result<DsspResult, DsspError> {
        self.assign_with(structure, Run::default())
    }

    /// [`Self::assign`] under a [`Run`], as [`assign_with`] runs.
    ///
    /// # Errors
    ///
    /// As [`Self::assign`], and [`DsspError::Cancelled`] once `run`'s
    /// cancellation is requested.
    pub fn assign_with(
        &self,
        structure: &(impl AsStructureView + ?Sized),
        run: Run<'_>,
    ) -> Result<DsspResult, DsspError> {
        self.options.check()?;
        let structure = structure.as_structure_view();
        if !structure.topology().shares_layout(&self.topology) {
            return Err(DsspError::TopologyMismatch(TopologyMismatch::Structure));
        }
        run.check().map_err(DsspError::Cancelled)?;
        super::kernel::assign(&self.prepared, structure, self.options, run)
    }
}

/// DSSP 4 summary assignment.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum DsspSecondaryStructure {
    /// No assigned structure, code `' '`.
    Loop,
    /// Alpha helix, `H`.
    AlphaHelix,
    /// Isolated beta bridge, `B`.
    BetaBridge,
    /// Extended strand in a beta ladder, `E`.
    ExtendedStrand,
    /// 3-10 helix, `G`.
    Helix3_10,
    /// Pi helix, `I`.
    PiHelix,
    /// Polyproline-II helix, `P`.
    PolyprolineIIHelix,
    /// Hydrogen-bonded turn, `T`.
    Turn,
    /// Bend, `S`.
    Bend,
}

impl DsspSecondaryStructure {
    /// Every assignment, in declaration order.
    pub const ALL: [Self; 9] = [
        Self::Loop,
        Self::AlphaHelix,
        Self::BetaBridge,
        Self::ExtendedStrand,
        Self::Helix3_10,
        Self::PiHelix,
        Self::PolyprolineIIHelix,
        Self::Turn,
        Self::Bend,
    ];

    /// Return the canonical one-character DSSP 4 code.
    pub const fn code(self) -> char {
        match self {
            Self::Loop => ' ',
            Self::AlphaHelix => 'H',
            Self::BetaBridge => 'B',
            Self::ExtendedStrand => 'E',
            Self::Helix3_10 => 'G',
            Self::PiHelix => 'I',
            Self::PolyprolineIIHelix => 'P',
            Self::Turn => 'T',
            Self::Bend => 'S',
        }
    }
}

/// Parses a one-character DSSP 4 code; `'-'` is accepted as an alias of
/// [`DsspSecondaryStructure::Loop`]. Any other character fails with
/// [`DsspError::InvalidCode`].
impl TryFrom<char> for DsspSecondaryStructure {
    type Error = DsspError;

    fn try_from(value: char) -> Result<Self, Self::Error> {
        match value {
            ' ' | '-' => Ok(Self::Loop),
            'H' => Ok(Self::AlphaHelix),
            'B' => Ok(Self::BetaBridge),
            'E' => Ok(Self::ExtendedStrand),
            'G' => Ok(Self::Helix3_10),
            'I' => Ok(Self::PiHelix),
            'P' => Ok(Self::PolyprolineIIHelix),
            'T' => Ok(Self::Turn),
            'S' => Ok(Self::Bend),
            code => Err(DsspError::InvalidCode { code }),
        }
    }
}

/// Source hierarchy labels retained as metadata, not result identity.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DsspResidueSource {
    /// Residue (component) name, such as `ALA`.
    pub residue_name: String,
    /// Label chain identifier of the residue's hierarchy chain.
    pub chain_label_id: String,
    /// Author chain identifier; `None` when the hierarchy carries none.
    pub chain_author_id: Option<String>,
    /// Label sequence number; `None` when the hierarchy carries none, as for
    /// PDB input.
    pub label_sequence_id: Option<i32>,
    /// Author sequence number as written; `None` when the hierarchy carries
    /// none.
    pub author_sequence_id: Option<String>,
    /// Insertion code; `None` when the residue has none.
    pub insertion_code: Option<String>,
}

/// Whether a residue starts a chain segment in the analyzed snapshot.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DsspChainBreak {
    /// The residue continues the segment of the preceding analyzed residue.
    None,
    /// The residue is the first analyzed residue of its chain.
    NewChain,
    /// The residue starts a new segment within its chain: the preceding
    /// residue's `C` is more than 2.5 Å from this residue's `N`, or a skipped
    /// or non-peptide residue lies between them.
    Gap,
}

/// Position of a residue inside one DSSP helix pattern.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DsspHelixPosition {
    /// The residue is not part of this helix pattern (DSSP blank).
    None,
    /// The residue starts the pattern (DSSP `>`).
    Start,
    /// The residue ends the pattern (DSSP `<`).
    End,
    /// The residue ends one occurrence and starts another (DSSP `X`).
    StartAndEnd,
    /// The residue lies inside the pattern (DSSP digit).
    Middle,
}

/// One of the two strongest DSSP electrostatic partners.
///
/// DSSP retains the two strongest negative interactions for reporting even
/// when they do not satisfy the strict `energy < -0.5 kcal/mol` assignment
/// cutoff.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DsspHydrogenBond {
    /// The partner residue; it is always present in the same [`DsspResult`].
    pub partner: ResidueIndex,
    /// DSSP electrostatic energy.
    pub energy: MolarEnergy,
}

/// Whether a beta bridge pairs strands running the same way or opposite ways.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DsspBridgeDirection {
    /// Both strands run in the same direction.
    Parallel,
    /// The strands run in opposite directions.
    Antiparallel,
}

/// One beta partner produced by DSSP bridge/ladder construction.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DsspBetaPartner {
    /// The bridge partner residue; it is always present in the same
    /// [`DsspResult`].
    pub partner: ResidueIndex,
    /// Zero-based deterministic ladder identifier.
    pub ladder: usize,
    /// Whether the bridge is parallel or antiparallel.
    pub direction: DsspBridgeDirection,
}

/// DSSP values for one analyzed residue.
#[derive(Debug, Clone, PartialEq)]
pub struct DsspResidue {
    /// The analyzed hierarchy residue of the input structure.
    pub key: ResidueIndex,
    /// Source hierarchy labels of the residue.
    pub source: DsspResidueSource,
    /// DSSP 4 summary assignment.
    pub secondary_structure: DsspSecondaryStructure,
    /// Whether the residue starts a chain or a new segment after a gap.
    pub chain_break: DsspChainBreak,
    /// Backbone torsion `C(i-1)-N-CA-C`, within (-180°, 180°].
    ///
    /// `None` for the first residue of a segment or when the torsion is
    /// geometrically undefined.
    pub phi: Option<Angle>,
    /// Backbone torsion `N-CA-C-N(i+1)`.
    ///
    /// `None` for the last residue of a segment or when the torsion is
    /// geometrically undefined.
    pub psi: Option<Angle>,
    /// Peptide torsion `CA-C-N(i+1)-CA(i+1)`.
    ///
    /// `None` for the last residue of a segment or when the torsion is
    /// geometrically undefined.
    pub omega: Option<Angle>,
    /// Virtual torsion `CA(i-1)-CA(i)-CA(i+1)-CA(i+2)`.
    ///
    /// `None` unless the residue has one preceding and two following
    /// residues in its segment, or when the torsion is geometrically
    /// undefined.
    pub alpha: Option<Angle>,
    /// Virtual bend angle between `CA(i-2)->CA(i)` and `CA(i)->CA(i+2)`,
    /// within [0°, 180°].
    ///
    /// `None` unless the residue has two residues on each side in its
    /// segment whose label sequence numbers, when both are known, span
    /// exactly four.
    pub kappa: Option<Angle>,
    /// Cosine of the angle between this residue's and the preceding residue's
    /// `C->O` carbonyl vectors, in [-1, 1].
    ///
    /// `None` for the first residue of a segment or a zero-length carbonyl.
    pub tco: Option<f64>,
    /// Up to two strongest acceptors for this residue's N-H donor.
    pub acceptors: [Option<DsspHydrogenBond>; 2],
    /// Up to two strongest N-H donors to this residue's carbonyl oxygen.
    pub donors: [Option<DsspHydrogenBond>; 2],
    /// Up to two beta-bridge partners, in DSSP's ladder order.
    pub beta_partners: [Option<DsspBetaPartner>; 2],
    /// One-based sheet identifier, matching DSSP's sheet construction; `None`
    /// when the residue is in no ladder.
    pub sheet: Option<usize>,
    /// One-based deterministic strand identifier; `None` when the residue is
    /// in no ladder.
    pub strand: Option<usize>,
    /// Positions in the 3-10 (`i+3`), alpha (`i+4`), pi (`i+5`), and
    /// polyproline-II patterns, in that order.
    pub helix_positions: [DsspHelixPosition; 4],
}

/// Aggregate counts for one DSSP assignment.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DsspStatistics {
    /// Number of residues in [`DsspResult::residues`].
    pub analyzed_residues: usize,
    /// Number of continuous backbone segments, counting every
    /// [`DsspChainBreak::NewChain`] and [`DsspChainBreak::Gap`] start.
    pub chain_segments: usize,
    /// Number of donor hydrogen bonds below DSSP's -0.5 kcal/mol cutoff.
    pub hydrogen_bonds: usize,
    /// Number of beta bridges before ladder merging.
    pub beta_bridges: usize,
    /// Number of beta bridges between residues of one chain.
    pub intra_chain_beta_bridges: usize,
    /// Number of beta bridges between residues of different chains.
    pub inter_chain_beta_bridges: usize,
    /// Residue counts for every [`DsspSecondaryStructure::ALL`] entry,
    /// including zero counts.
    pub secondary_structure_counts: BTreeMap<DsspSecondaryStructure, usize>,
}

impl DsspStatistics {
    /// Number of analyzed residues with this summary assignment; zero when
    /// none has it.
    pub fn secondary_structure_count(&self, structure: DsspSecondaryStructure) -> usize {
        self.secondary_structure_counts
            .get(&structure)
            .copied()
            .unwrap_or_default()
    }
}

/// Reason an otherwise hierarchy-visible residue was not analyzed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum DsspSkipReason {
    /// The residue lacks these backbone atoms.
    MissingBackboneAtoms {
        /// The missing atoms, in DSSP's order: `N`, `CA`, `C`, `O`.
        missing: Vec<BackboneRole>,
    },
}

/// A peptide residue that was not analyzed; it also breaks its chain segment.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DsspSkippedResidue {
    /// The skipped hierarchy residue of the input structure.
    pub key: ResidueIndex,
    /// Source hierarchy labels of the residue.
    pub source: DsspResidueSource,
    /// Why the residue was skipped.
    pub reason: DsspSkipReason,
}

/// Non-fatal extraction and work accounting for one assignment.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DsspReport {
    /// The molecules, by position in
    /// [`Topology::molecules`](crate::topology::Topology::molecules), with no
    /// atom in a residue, in order; their atoms are not analyzed.
    pub molecules_without_residues: Vec<usize>,
    /// Hierarchy residues ignored as non-peptide: residues classified as
    /// neither amino acid nor other, and unclassified residues without any
    /// backbone atom.
    pub non_peptide_residues: usize,
    /// Peptide residues skipped for an incomplete backbone, in analysis order.
    pub skipped_residues: Vec<DsspSkippedResidue>,
    /// Number of residues marked [`DsspChainBreak::Gap`].
    pub detected_gaps: usize,
    /// Number of amide hydrogens placed from the preceding residue's carbonyl;
    /// prolines and the first analyzed residue get none.
    pub reconstructed_amide_hydrogens: usize,
    /// Number of residue pairs with `CA` atoms within 9 Å, the pairs whose
    /// hydrogen-bond energies were evaluated.
    pub candidate_hydrogen_bond_pairs: usize,
    /// Number of provisional ladders before DSSP bulge merging.
    pub generated_ladders: usize,
}

/// Bounded work limits for DSSP analysis.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DsspLimits {
    /// Maximum residues with a complete backbone analyzed in one run.
    pub max_residues: usize,
    /// Maximum residue pairs with `CA` atoms within 9 Å evaluated for
    /// hydrogen bonds; see [`DsspReport::candidate_hydrogen_bond_pairs`].
    pub max_candidate_pairs: usize,
    /// Maximum provisional ladders retained before DSSP bulge merging.
    pub max_ladders: usize,
}

impl DsspLimits {
    /// The [`Default`] bound of [`Self::max_residues`].
    pub const DEFAULT_MAX_RESIDUES: usize = 1_000_000;
    /// The [`Default`] bound of [`Self::max_candidate_pairs`].
    pub const DEFAULT_MAX_CANDIDATE_PAIRS: usize = 50_000_000;
    /// The [`Default`] bound of [`Self::max_ladders`].
    pub const DEFAULT_MAX_LADDERS: usize = 1_000_000;
}

impl Default for DsspLimits {
    fn default() -> Self {
        Self {
            max_residues: Self::DEFAULT_MAX_RESIDUES,
            max_candidate_pairs: Self::DEFAULT_MAX_CANDIDATE_PAIRS,
            max_ladders: Self::DEFAULT_MAX_LADDERS,
        }
    }
}

/// DSSP 4 assignment options.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DsspOptions {
    /// The fewest consecutive qualifying residues of a polyproline-II helix:
    /// 2 or 3, as DSSP 4 accepts, and 3 by default.
    pub min_polyproline_stretch: usize,
    /// Work bounds; exceeding one fails with [`DsspError::LimitExceeded`].
    pub limits: DsspLimits,
}

impl DsspOptions {
    /// Checks the options an assignment runs with.
    fn check(self) -> Result<(), DsspError> {
        if !matches!(self.min_polyproline_stretch, 2 | 3) {
            return Err(DsspError::InvalidPolyprolineStretch {
                value: self.min_polyproline_stretch,
            });
        }
        Ok(())
    }
}

impl Default for DsspOptions {
    fn default() -> Self {
        Self {
            min_polyproline_stretch: 3,
            limits: DsspLimits::default(),
        }
    }
}

/// Why DSSP assignment failed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum DsspError {
    /// A character is not a DSSP secondary-structure code.
    InvalidCode {
        /// The rejected character.
        code: char,
    },
    /// [`DsspOptions::min_polyproline_stretch`] is neither 2 nor 3.
    InvalidPolyprolineStretch {
        /// The configured value.
        value: usize,
    },
    /// A residue has more than one atom with this backbone name.
    AmbiguousBackboneAtom {
        /// The residue.
        residue: ResidueIndex,
        /// The repeated backbone atom.
        atom: BackboneRole,
    },
    /// The residue's preceding carbonyl bond is degenerate, so its amide
    /// hydrogen cannot be placed.
    DegenerateBackboneGeometry {
        /// The residue.
        residue: ResidueIndex,
    },
    /// A hydrogen-bond energy involving this donor residue is not finite.
    NonFiniteGeometry {
        /// The donor residue.
        residue: ResidueIndex,
    },
    /// A backbone coordinate of the residue is outside DSSP's numeric range.
    CoordinateOutOfRange {
        /// The residue.
        residue: ResidueIndex,
    },
    /// No residue has a complete N/CA/C/O backbone.
    NoAnalyzableProteinResidues,
    /// The structure exceeds a bound of [`DsspLimits`].
    LimitExceeded(LimitExceeded),
    /// The structure does not share the layout of the topology a
    /// [`DsspPlan`] was prepared for ([`TopologyMismatch::Structure`]).
    TopologyMismatch(TopologyMismatch),
    /// The run's [`Cancellation`](crate::diagnostics::Cancellation) stopped
    /// [`assign_with`] or [`DsspPlan::assign_with`].
    Cancelled(Cancelled),
}

impl fmt::Display for DsspError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidCode { code } => write!(
                f,
                "The character \"{}\" is not a DSSP secondary-structure code.",
                code.escape_debug()
            ),
            Self::InvalidPolyprolineStretch { value } => write!(
                f,
                "The polyproline-II stretch is {value}. Use 2 or 3."
            ),
            Self::AmbiguousBackboneAtom { residue, atom } => write!(
                f,
                "{} has more than one {atom} atom.",
                crate::diagnostics::Capitalized(residue)
            ),
            Self::DegenerateBackboneGeometry { residue } => write!(
                f,
                "The preceding carbonyl bond of {residue} is degenerate. Its amide hydrogen cannot be placed."
            ),
            Self::NonFiniteGeometry { residue } => write!(
                f,
                "A hydrogen-bond energy of donor {residue} is not finite."
            ),
            Self::CoordinateOutOfRange { residue } => write!(
                f,
                "A backbone coordinate of {residue} is outside the DSSP range."
            ),
            Self::NoAnalyzableProteinResidues => {
                f.write_str("No residue has a complete N, CA, C and O backbone.")
            }
            Self::LimitExceeded(limit) => {
                write!(f, "DSSP exceeded its {}.", limit.describe())
            }
            Self::TopologyMismatch(mismatch) => mismatch.fmt(f),
            Self::Cancelled(_) => f.write_str("DSSP assignment stopped."),
        }
    }
}

impl std::error::Error for DsspError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Cancelled(cancelled) => Some(cancelled),
            _ => None,
        }
    }
}

/// The DSSP result for one coordinate snapshot.
#[derive(Debug, Clone, PartialEq)]
pub struct DsspResult {
    pub(super) residues: Vec<DsspResidue>,
    /// Each residue's key and position in `residues`, by key.
    pub(super) lookup: Vec<(ResidueIndex, usize)>,
    pub(super) statistics: DsspStatistics,
    pub(super) report: DsspReport,
}

impl DsspResult {
    /// Analyzed residues in DSSP order: chains by label identifier (shorter
    /// first), residues in the chain order described on [`assign`].
    pub fn residues(&self) -> impl ExactSizeIterator<Item = &DsspResidue> {
        self.residues.iter()
    }

    /// The values of one analyzed residue; `None` when `key` was not analyzed
    /// (non-peptide, skipped, or not in the structure).
    pub fn get(&self, key: ResidueIndex) -> Option<&DsspResidue> {
        self.lookup
            .binary_search_by_key(&key, |&(key, _)| key)
            .ok()
            .map(|found| &self.residues[self.lookup[found].1])
    }

    /// Aggregate counts of the assignment.
    pub fn statistics(&self) -> &DsspStatistics {
        &self.statistics
    }

    /// Non-fatal extraction issues and work counts.
    pub fn report(&self) -> &DsspReport {
        &self.report
    }
}
