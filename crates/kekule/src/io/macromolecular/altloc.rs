//! Alternate locations are source alternatives, not additional coordinate models.
//!
//! Selection keeps unlabelled shared atoms and chooses whole residues (or explicit
//! groups). Occupancy ranking is a deterministic representative-selection heuristic,
//! not a joint probability or a guarantee of compatibility between unrelated groups.

mod select;
pub(super) mod source;

use std::collections::BTreeMap;

use super::atom_site::AtomRow;

pub(super) use select::{inventory, select_alt_locations};

/// Policy for reducing source alternate locations to one coordinate set.
///
/// The default ranks complete residue alternatives by their mean labelled-atom
/// occupancy. Missing occupancies contribute zero and are reported; shared atoms
/// do not affect ranking. Explicit groups use the mean of their residue scores.
/// Ties choose the lexicographically smallest label and are reported.
/// Different chemical components at one residue position are mutually exclusive.
///
/// An alternative that lacks atoms another alternative of the same component has
/// is incomplete. It is excluded and reported while a complete one meets the
/// policy. Where none does, as where the deposited alternatives cover different
/// atoms, the one that lacks the fewest heavy atoms is kept, and among those the
/// preferred and the highest occupied one as above. The residue then has that
/// alternative's atoms and the unlabelled ones, never atoms of another label,
/// and an issue names the atoms it lacks.
///
/// A ligand, ion, or water all of whose atoms carry one label is an
/// alternative as a whole: an inhibitor modelled at the place of a sulfate, a
/// water at the place of a side chain's other conformation. It is read unless
/// atoms of another label that are kept lie at its place, within 2.2 Å of one
/// of its atoms. Of several such residues at one place, those of one label
/// stay: the preferred label, then the most occupied, then the first by label.
/// The others are left out, and an issue names each.
/// A residue that an [`AltLocSelection`] names by an override or a group is
/// read as the selection says, the residues of another label at its place
/// give way to it, and
/// [`AltLocSelection::with_overlapping_residues_kept`] reads them all. Residues without labels are never left out,
/// however near they lie: two partly occupied waters that the source does not
/// label as alternatives are both read.
///
/// Supplied `_atom_sites_alt_gen` configurations constrain selection across the
/// structure. Only declared combinations are considered, without enumeration or
/// occupancy-derived ensemble weights. In their absence, residues are independent
/// unless grouped explicitly. Source coordinate models are always separate scopes.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum AltLocPolicy {
    /// Rank alternatives by occupancy as described above; the default.
    HighestOccupancy,
    /// Require this label at every residue with alternatives, complete or not;
    /// retain shared atoms.
    SelectLabel(String),
    /// Prefer this label, falling back to occupancy ranking where unavailable.
    PreferLabel(String),
    /// Reject any labelled alternate site, even when only one label is present.
    ErrorOnAlternateLocations,
    /// Apply an [`AltLocSelection`]: a default preference, exact per-residue
    /// overrides, and residue groups.
    Configured(AltLocSelection),
}

/// Default choice for residues not covered by an exact override.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum AltLocPreference {
    #[default]
    /// Rank alternatives by occupancy, as [`AltLocPolicy::HighestOccupancy`].
    HighestOccupancy,
    /// Require this label, as [`AltLocPolicy::SelectLabel`].
    SelectLabel(String),
    /// Prefer this label, as [`AltLocPolicy::PreferLabel`].
    PreferLabel(String),
    /// Reject labelled alternate sites, as
    /// [`AltLocPolicy::ErrorOnAlternateLocations`].
    ErrorOnAlternateLocations,
}

/// Exact choices and optional correlation constraints for one source block.
///
/// Obtain source identities from [`crate::mmcif::MmcifBlock::alternate_locations`].
/// Overrides take precedence over the default preference. Every override and group member must
/// identify a residue with alternatives. Unknown identities and conflicting group
/// choices are errors, including those in unselected source coordinate models.
///
/// ```
/// use kekule::diagnostics::FormatError;
/// use kekule::macromolecular::{AltLocPolicy, AltLocPreference, AltLocSelection, ///     StructureInterpretOptions, StructureInterpretation};
/// use kekule::mmcif::MmcifBlock;
/// # fn choose(block: &MmcifBlock) -> Result<StructureInterpretation, FormatError> {
/// let mut selection =
///     AltLocSelection::default().with_default_preference(AltLocPreference::PreferLabel("A".into()));
/// // Override one source residue, using its exact block-scoped identity.
/// if let Some(residue) = block.alternate_locations()?.into_iter()
///     .find(|residue| residue.labels().iter().any(|label| label == "B"))
/// {
///     selection = selection.with_override(residue.residue().clone(), "B");
/// }
/// block.interpret(
///     StructureInterpretOptions::default()
///         .with_altloc_policy(AltLocPolicy::Configured(selection)),
/// )
/// # }
/// ```
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct AltLocSelection {
    pub(crate) default: AltLocPreference,
    pub(crate) overrides: BTreeMap<SourceResidueId, String>,
    pub(crate) groups: Vec<Vec<SourceResidueId>>,
    pub(crate) source_conformation: Option<String>,
    pub(crate) overlapping_residues_kept: bool,
}

impl AltLocSelection {
    /// The preference for residues without an override.
    pub fn default_preference(&self) -> &AltLocPreference {
        &self.default
    }

    /// Sets [`Self::default_preference`].
    #[must_use]
    pub fn with_default_preference(mut self, default: AltLocPreference) -> Self {
        self.default = default;
        self
    }

    /// Exact label choices that take precedence over the default preference.
    pub fn overrides(&self) -> &BTreeMap<SourceResidueId, String> {
        &self.overrides
    }

    /// Chooses `label` for one source residue, replacing an earlier override.
    #[must_use]
    pub fn with_override(mut self, residue: SourceResidueId, label: impl Into<String>) -> Self {
        self.overrides.insert(residue, label.into());
        self
    }

    /// Replaces every override.
    #[must_use]
    pub fn with_overrides(mut self, overrides: BTreeMap<SourceResidueId, String>) -> Self {
        self.overrides = overrides;
        self
    }

    /// Residues constrained to use the same label. Groups must contain at least
    /// two distinct residues in one source model; overlapping groups are united.
    pub fn groups(&self) -> &[Vec<SourceResidueId>] {
        &self.groups
    }

    /// Sets [`Self::groups`].
    #[must_use]
    pub fn with_groups(mut self, groups: Vec<Vec<SourceResidueId>>) -> Self {
        self.groups = groups;
        self
    }

    /// Select one `_atom_sites_alt_gen.ens_id` combination explicitly.
    /// This identifier does not create or select a geometry of a structure set.
    pub fn source_conformation(&self) -> Option<&str> {
        self.source_conformation.as_deref()
    }

    /// Sets [`Self::source_conformation`].
    #[must_use]
    pub fn with_source_conformation(mut self, source_conformation: Option<String>) -> Self {
        self.source_conformation = source_conformation;
        self
    }

    /// Whether a ligand, ion, or water that carries one label on every atom
    /// is read even where kept atoms of another label lie at its place;
    /// `false` by default, which leaves it out as [`AltLocPolicy`] describes.
    pub fn overlapping_residues_kept(&self) -> bool {
        self.overlapping_residues_kept
    }

    /// Sets [`Self::overlapping_residues_kept`].
    #[must_use]
    pub fn with_overlapping_residues_kept(mut self, kept: bool) -> Self {
        self.overlapping_residues_kept = kept;
        self
    }
}

/// A source-scoped residue identity, independent of selected chemistry and rows.
///
/// `asym_id` uses the label namespace, falling back to author only when absent;
/// a PDB entry has only the author namespace. Position similarly prefers label
/// sequence, then author sequence, then source occurrence. Insertion codes and
/// source coordinate models remain significant.
///
/// A residue keyed in the label namespace also carries its author name, the
/// chain and number its authors give it. Messages show that name; it is not
/// part of the identity, so equality and order ignore it.
#[derive(Debug, Clone)]
pub struct SourceResidueId {
    pub(crate) model_id: String,
    pub(crate) asym_id: String,
    pub(crate) position: SourceResiduePosition,
    pub(crate) insertion_code: Option<String>,
    pub(crate) author_name: Option<(String, String)>,
}

impl SourceResidueId {
    fn identity(&self) -> (&str, &str, &SourceResiduePosition, Option<&str>) {
        (
            &self.model_id,
            &self.asym_id,
            &self.position,
            self.insertion_code.as_deref(),
        )
    }
}

impl PartialEq for SourceResidueId {
    fn eq(&self, other: &Self) -> bool {
        self.identity() == other.identity()
    }
}

impl Eq for SourceResidueId {}

impl PartialOrd for SourceResidueId {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for SourceResidueId {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.identity().cmp(&other.identity())
    }
}

impl SourceResidueId {
    /// A residue identity from its source-scoped parts, for example to name
    /// an [`AltLocSelection`] override without reading the block first.
    pub fn from_parts(
        model_id: impl Into<String>,
        asym_id: impl Into<String>,
        position: SourceResiduePosition,
        insertion_code: Option<String>,
    ) -> Self {
        Self {
            model_id: model_id.into(),
            asym_id: asym_id.into(),
            position,
            insertion_code,
            author_name: None,
        }
    }

    /// The same residue with the chain and number its authors give it, as
    /// `_atom_site.auth_asym_id` and `auth_seq_id` state them. Messages name
    /// the residue by them; the identity stays.
    #[must_use]
    pub fn with_author_name(mut self, chain: impl Into<String>, number: impl Into<String>) -> Self {
        self.author_name = Some((chain.into(), number.into()));
        self
    }

    /// The chain and number the residue's authors give it, when its identity
    /// is in the label namespace and the source states both.
    pub fn author_name(&self) -> Option<(&str, &str)> {
        self.author_name
            .as_ref()
            .map(|(chain, number)| (chain.as_str(), number.as_str()))
    }

    /// The ID of the residue's source coordinate model.
    pub fn model_id(&self) -> &str {
        &self.model_id
    }

    /// The residue's structural instance: `label_asym_id`, else
    /// `auth_asym_id`; the chain (or segment) of a PDB entry.
    pub fn asym_id(&self) -> &str {
        &self.asym_id
    }

    /// The residue's position within its structural instance.
    pub fn position(&self) -> &SourceResiduePosition {
        &self.position
    }

    /// The residue's insertion code, if any.
    pub fn insertion_code(&self) -> Option<&str> {
        self.insertion_code.as_deref()
    }
}

/// Writes the residue as a noun phrase, such as `residue 12 insertion code
/// "A" of chain "B" in model "1"`, or by its author name when it has one:
/// `author residue "113" of chain "A" in model "1"`.
impl std::fmt::Display for SourceResidueId {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let chain = match &self.author_name {
            Some((chain, number)) => {
                write!(formatter, "author residue {number:?}")?;
                chain
            }
            None => {
                self.position_phrase(formatter)?;
                &self.asym_id
            }
        };
        if let Some(code) = &self.insertion_code {
            write!(formatter, " insertion code {code:?}")?;
        }
        write!(
            formatter,
            " of chain {chain:?} in model {:?}",
            self.model_id
        )
    }
}

impl SourceResidueId {
    /// Writes the position: `residue 12`, `author residue "12"`.
    fn position_phrase(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match &self.position {
            SourceResiduePosition::Label(sequence) => write!(formatter, "residue {sequence}")?,
            SourceResiduePosition::Author(sequence) => {
                write!(formatter, "author residue {sequence:?}")?
            }
            SourceResiduePosition::RepeatedAuthor { sequence, repeat } => write!(
                formatter,
                "author residue {sequence:?} (occurrence {})",
                repeat.saturating_add(1)
            )?,
            SourceResiduePosition::Occurrence {
                component_id,
                index,
            } => write!(
                formatter,
                "{component_id:?} residue number {}",
                index.saturating_add(1)
            )?,
        }
        Ok(())
    }
}

/// The position part of a [`SourceResidueId`], in the first namespace the
/// source provides.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
#[non_exhaustive]
pub enum SourceResiduePosition {
    /// The label sequence number, `_atom_site.label_seq_id`.
    Label(i32),
    /// The author sequence number as text: `_atom_site.auth_seq_id`, or the
    /// residue sequence number of a PDB entry.
    Author(String),
    /// An author sequence number that an earlier, separate residue of the same
    /// chain already uses, as in PDB files whose numbering wraps around;
    /// `repeat` counts the earlier residues with this number.
    RepeatedAuthor {
        /// The author sequence number.
        sequence: String,
        /// The number of earlier residues with this number.
        repeat: usize,
    },
    /// Zero-based source occurrence when neither sequence namespace is available.
    Occurrence {
        /// The residue's component ID.
        component_id: String,
        /// The zero-based occurrence of this component in its structural instance.
        index: usize,
    },
}

impl SourceResidueId {
    /// Whether `row` belongs to this residue: [`Self::of`] the row equals it.
    pub(super) fn matches(&self, row: &AtomRow) -> bool {
        let position = match (&self.position, row.label_seq_id) {
            (SourceResiduePosition::Label(sequence), Some(row_sequence)) => {
                *sequence == row_sequence
            }
            (_, Some(_)) | (SourceResiduePosition::Label(_), None) => false,
            (SourceResiduePosition::Author(sequence), None) => {
                row.occurrence.is_none() && row.auth_seq_id.as_deref() == Some(sequence.as_str())
            }
            (SourceResiduePosition::RepeatedAuthor { sequence, repeat }, None) => {
                row.occurrence == Some(*repeat)
                    && row.auth_seq_id.as_deref() == Some(sequence.as_str())
            }
            (
                SourceResiduePosition::Occurrence {
                    component_id,
                    index,
                },
                None,
            ) => {
                row.auth_seq_id.is_none()
                    && row.occurrence.unwrap_or_default() == *index
                    && row.comp_id == *component_id
            }
        };
        position
            && self.model_id == row.model_id
            && self.asym_id == row.asym_id
            && self.insertion_code.as_deref() == row.insertion_code.as_deref()
    }

    pub(super) fn of(row: &AtomRow) -> Self {
        Self::new(
            &row.model_id,
            &row.asym_id,
            Self::naming_chain(
                row.label_asym_id.as_deref(),
                row.label_seq_id,
                row.auth_asym_id.as_deref(),
            ),
            row.label_seq_id,
            row.auth_seq_id.as_deref(),
            row.insertion_code.as_deref(),
            row.occurrence,
            &row.comp_id,
        )
    }

    /// The author chain that names a residue keyed in the label namespace:
    /// by an mmCIF label chain, or by a label number, as a PDB residue that
    /// `SEQRES` places. A residue keyed by its author fields needs none.
    pub(in crate::io) fn naming_chain<'a>(
        label_asym_id: Option<&str>,
        label_sequence_id: Option<i32>,
        author_asym_id: Option<&'a str>,
    ) -> Option<&'a str> {
        author_asym_id.filter(|_| label_asym_id.is_some() || label_sequence_id.is_some())
    }

    /// The identity of a residue from its source fields. An occurrence counts
    /// repeats of an author number, or residues when no number is available.
    /// `author_asym_id` is the [`Self::naming_chain`] of the residue; with
    /// an author number, it names the residue.
    #[allow(clippy::too_many_arguments)]
    pub(in crate::io) fn new(
        model_id: &str,
        asym_id: &str,
        author_asym_id: Option<&str>,
        label_sequence_id: Option<i32>,
        author_sequence_id: Option<&str>,
        insertion_code: Option<&str>,
        occurrence: Option<usize>,
        component_id: &str,
    ) -> Self {
        let position = match (label_sequence_id, author_sequence_id, occurrence) {
            (Some(sequence), _, _) => SourceResiduePosition::Label(sequence),
            (None, Some(sequence), None) => SourceResiduePosition::Author(sequence.to_owned()),
            (None, Some(sequence), Some(repeat)) => SourceResiduePosition::RepeatedAuthor {
                sequence: sequence.to_owned(),
                repeat,
            },
            (None, None, occurrence) => SourceResiduePosition::Occurrence {
                component_id: component_id.to_owned(),
                index: occurrence.unwrap_or_default(),
            },
        };
        Self {
            model_id: model_id.to_owned(),
            asym_id: asym_id.to_owned(),
            position,
            insertion_code: insertion_code.map(str::to_owned),
            author_name: author_asym_id
                .zip(author_sequence_id)
                .map(|(chain, number)| (chain.to_owned(), number.to_owned())),
        }
    }
}

/// Source alternatives available at a residue before any coordinate selection.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AltLocResidue {
    pub(crate) residue: SourceResidueId,
    pub(crate) labels: Vec<String>,
}

impl AltLocResidue {
    /// The residue.
    pub fn residue(&self) -> &SourceResidueId {
        &self.residue
    }

    /// Labels in lexical order. Shared unlabelled atoms are not a separate choice.
    pub fn labels(&self) -> &[String] {
        &self.labels
    }
}

/// Why an alternate configuration was selected for a residue.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum AltLocSelectionReason {
    /// Occupancy ranking chose the alternative.
    HighestOccupancy,
    /// An override or a required label chose it.
    ExactSelection,
    /// The preferred label was available and chosen.
    PreferredLabel,
    /// The preferred label was unavailable, so occupancy ranking chose.
    PreferredLabelUnavailable,
    /// The source declared a combination containing the selected labels.
    SourceConformation {
        /// The `_atom_sites_alt_gen.ens_id` of the combination.
        id: String,
    },
    /// The residue as a whole is an alternative that was not kept: none of
    /// it is read, because kept atoms of another alternate location lie at
    /// its place. An issue of the report says so too.
    ResidueOmitted {
        /// The residue of the kept atoms at its place.
        kept: SourceResidueId,
        /// That residue's component.
        kept_component_id: String,
        /// The alternate-location label of the kept atoms.
        kept_label: String,
    },
}

/// Why a residue all of whose atoms carry one alternate-location label was
/// left out.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub(crate) enum ResidueAlternativeReason {
    /// Atoms of another alternate location that were kept lie at its place.
    PlaceTaken {
        /// The residue of those atoms.
        residue: SourceResidueId,
        /// That residue's component.
        component_id: String,
        /// Their alternate-location label.
        alternative: String,
    },
}

/// Source correspondence for one residue's alternate-location decision.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AltLocDecision {
    pub(crate) residue: SourceResidueId,
    pub(crate) component_id: String,
    pub(crate) available_labels: Vec<String>,
    pub(crate) selected_labels: Vec<String>,
    pub(crate) reason: AltLocSelectionReason,
    pub(crate) missing_atoms: Vec<String>,
    pub(crate) selected_source_lines: Vec<usize>,
    pub(crate) omitted_source_lines: Vec<usize>,
}

impl AltLocDecision {
    /// The residue.
    pub fn residue(&self) -> &SourceResidueId {
        &self.residue
    }

    /// The residue's component: that of its selected rows, or of its rows
    /// for a residue left out as a whole. A residue with alternative
    /// components names the selected one.
    pub fn component_id(&self) -> &str {
        &self.component_id
    }

    /// Every label the residue has, in lexical order.
    pub fn available_labels(&self) -> &[String] {
        &self.available_labels
    }

    /// Usually one label; source-declared combinations may include several
    /// non-overlapping labelled subsets of one residue. Empty for a residue
    /// that was left out as a whole ([`AltLocSelectionReason::ResidueOmitted`]).
    pub fn selected_labels(&self) -> &[String] {
        &self.selected_labels
    }

    /// How the selected labels were chosen.
    pub fn reason(&self) -> &AltLocSelectionReason {
        &self.reason
    }

    /// Names of the atoms that other alternatives of the same component have
    /// and the selected one lacks; empty for a complete alternative.
    pub fn missing_atoms(&self) -> &[String] {
        &self.missing_atoms
    }

    /// One-based source lines, including retained unlabelled shared atoms.
    pub fn selected_source_lines(&self) -> &[usize] {
        &self.selected_source_lines
    }

    /// One-based source lines of the rows not kept.
    pub fn omitted_source_lines(&self) -> &[usize] {
        &self.omitted_source_lines
    }
}
