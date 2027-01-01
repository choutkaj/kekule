//! Converting implicit hydrogens to explicit atoms and back.
//!
//! Explicit hydrogens are atoms; an atom's implicit hydrogens are a fixed
//! count or inferred by valence perception. Adding needs current inference
//! for inferred counts, unless [`AddHydrogensScope::FixedOnly`] is chosen.
//! Removing keeps a parent's count inferred only when inference reproduces
//! it, and fixes it otherwise. Neither changes protonation. Both read
//! inferred counts from a perception of the topology they are given, and
//! return a new topology, which that perception does not describe.
//!
//! These edit a topology and give new hydrogens no coordinates. To add
//! hydrogens to a structure and place them, use `kekule::build::add_hydrogens`
//! (in `kekule-analysis`).
//!
//! ```
//! use kekule::hydrogens::{add_hydrogens, remove_hydrogens};
//! use kekule::{perception::Perception, smiles};
//!
//! let ethanol = smiles::read("CCO")?;
//! let perception = Perception::perceive(&ethanol)?;
//! let explicit = add_hydrogens(&ethanol, &perception)?;
//! assert_eq!(explicit.report.added.len(), 6);
//! assert_eq!(explicit.topology.atom_count(), 9);
//!
//! let perception = Perception::perceive(&explicit.topology)?;
//! let implicit = remove_hydrogens(&explicit.topology, &perception)?;
//! assert_eq!(implicit.report.removed.len(), 6);
//! assert_eq!(implicit.topology.atom_count(), 3);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
use crate::diagnostics::{ChemistryError, ChemistryErrorKind};
use kekule_core::diagnostics::{LimitExceeded, Resource, TopologyMismatch};
use std::collections::{BTreeMap, BTreeSet};

use crate::perception::{Perception, PerceptionStep};
use kekule_core::diagnostics::{EditError, EditErrorKind};
use kekule_core::hydrogens::{
    removable_hydrogen, stereo_hydrogen_is_collapsible, stereo_hydrogen_parents,
    AddedHydrogenOrigin, RemoveHydrogensReport, RemovedHydrogen, RetainedHydrogen,
    RetainedHydrogenReason,
};
use kekule_core::topology::{AtomIndex, BondIndex, EditMap, Rewrite, Topology};
use kekule_core::{
    molecule::ImplicitHydrogens,
    stereo::{AlleneStereo, DoubleBondStereo, StereoCarrier, StereoElementId, StereoElementKind},
};

/// Which implicit hydrogen counts [`add_hydrogens`] materializes.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum AddHydrogensScope {
    /// Fixed and inferred counts; inferred counts are read from the perception.
    #[default]
    All,
    /// Only fixed counts, leaving inferred counts implicit; this needs no
    /// perception.
    FixedOnly,
}

/// Controls which encoded hydrogens are materialized and bounds graph growth.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AddHydrogensOptions {
    /// Which implicit counts are materialized.
    pub scope: AddHydrogensScope,
    /// The most hydrogens that may be added.
    pub max_added_hydrogens: usize,
}

impl AddHydrogensOptions {
    const fn fixed_only(&self) -> bool {
        match self.scope {
            AddHydrogensScope::All => false,
            AddHydrogensScope::FixedOnly => true,
        }
    }
}

impl AddHydrogensOptions {
    /// The [`Default`] bound of [`Self::max_added_hydrogens`].
    pub const DEFAULT_MAX_ADDED_HYDROGENS: usize = 1_000_000;
}

impl Default for AddHydrogensOptions {
    fn default() -> Self {
        Self {
            scope: AddHydrogensScope::All,
            max_added_hydrogens: Self::DEFAULT_MAX_ADDED_HYDROGENS,
        }
    }
}

/// One materialized hydrogen and its parent.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AddedHydrogen {
    /// The new hydrogen atom.
    pub hydrogen: AtomIndex,
    /// The atom whose implicit hydrogen it materializes; its index is the
    /// same before and after addition.
    pub parent: AtomIndex,
    /// Whether the materialized hydrogen came from a fixed or inferred count.
    pub origin: AddedHydrogenOrigin,
}

/// What a hydrogen addition did.
///
/// Addition deletes nothing: existing atom indices are unchanged, and the
/// added hydrogens follow them, listed in the order they were created,
/// parent by parent, so each parent's hydrogens are adjacent.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AddHydrogensReport {
    /// Every added hydrogen.
    pub added: Vec<AddedHydrogen>,
}

impl AddHydrogensReport {
    /// The hydrogens added to `parent`, in the order they were created.
    pub fn hydrogens_of(&self, parent: AtomIndex) -> impl ExactSizeIterator<Item = AtomIndex> + '_ {
        // Each parent's hydrogens are added together, so they are one run.
        let start = self
            .added
            .iter()
            .position(|added| added.parent == parent)
            .unwrap_or(self.added.len());
        let count = self.added[start..]
            .iter()
            .take_while(|added| added.parent == parent)
            .count();
        self.added[start..start + count]
            .iter()
            .map(|added| added.hydrogen)
    }
}

/// Inferred hydrogen counts are needed but the perception has no valence.
fn missing_valence() -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::MissingPerception(PerceptionStep::Valence),
        "Hydrogen counts are not perceived. Perceive valence first.",
    )
}

/// The transform would add more hydrogens than its limit allows.
fn too_many_hydrogens(limit: LimitExceeded) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::Limit(limit),
        format!("Adding hydrogens exceeded its {}.", limit.describe()),
    )
}

/// `atom` would carry `count` hydrogens, more than its count can encode.
fn hydrogen_count_overflow(atom: AtomIndex, count: usize) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::HydrogenCountOverflow { atom, count },
        format!(
            "Atom {} needs {count} hydrogens. That count is too large to store.",
            atom.index()
        ),
    )
}

/// The stereo `element` names an implicit hydrogen on `atom` that its count
/// does not hold.
fn inconsistent_stereo_hydrogen(element: StereoElementId, atom: AtomIndex) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::InconsistentStereoHydrogen { element, atom },
        format!(
            "Stereo element {} names an implicit hydrogen on {atom}. The hydrogen count of \
             {atom} does not match.",
            element.index()
        ),
    )
}

/// The axis `element` cannot materialize its implicit-hydrogen carrier.
fn unsupported_axis_hydrogen(element: StereoElementId) -> ChemistryError {
    ChemistryError::new(
        ChemistryErrorKind::UnsupportedImplicitAxisHydrogen { element },
        format!("Cannot make the implicit hydrogen carrier of the axis {element} explicit."),
    )
}

/// Editing or publishing the transformed topology failed with `error`.
fn collapse_failed(error: EditError) -> ChemistryError {
    match *error.kind() {
        EditErrorKind::HydrogenCountOverflow { atom, count } => {
            hydrogen_count_overflow(atom, count)
        }
        _ => edit_failed(error),
    }
}

fn edit_failed(error: impl std::error::Error + Send + Sync + 'static) -> ChemistryError {
    ChemistryError::new(ChemistryErrorKind::Edit, "Cannot edit the topology.").with_source(error)
}

/// Convert resolved implicit hydrogens into explicit graph atoms under the
/// count and growth policy of the options. Each added hydrogen joins its
/// parent's residue. Fixed counts require no perception; inferred counts
/// are read from `perception`'s valence. The composition is the same. The new
/// topology has its own layout, so `perception` does not fit it. Atoms keep
/// their indices, and the added hydrogens follow them.
///
/// Uses the default options; [`add_hydrogens_with()`] takes others.
///
/// # Errors
///
/// A [`ChemistryError`]: of kind
/// [`TopologyMismatch`](ChemistryErrorKind::TopologyMismatch) when
/// `perception` was computed for another topology layout,
/// [`MissingPerception`](ChemistryErrorKind::MissingPerception) when an
/// inferred count needs valence that is not perceived,
/// [`HydrogenCountOverflow`](ChemistryErrorKind::HydrogenCountOverflow),
/// [`InconsistentStereoHydrogen`](ChemistryErrorKind::InconsistentStereoHydrogen),
/// [`UnsupportedImplicitAxisHydrogen`](ChemistryErrorKind::UnsupportedImplicitAxisHydrogen),
/// [`Edit`](ChemistryErrorKind::Edit), and for adding,
/// [`Limit`](ChemistryErrorKind::Limit).
pub fn add_hydrogens(
    topology: &Topology,
    perception: &Perception,
) -> Result<Rewrite<AddHydrogensReport>, ChemistryError> {
    add_hydrogens_with(topology, perception, &Default::default())
}

/// [`add_hydrogens()`] under `options`.
///
/// # Errors
///
/// As [`add_hydrogens()`].
pub fn add_hydrogens_with(
    topology: &Topology,
    perception: &Perception,
    options: &AddHydrogensOptions,
) -> Result<Rewrite<AddHydrogensReport>, ChemistryError> {
    if !perception.fits(topology) {
        return Err(ChemistryError::topology_mismatch(
            TopologyMismatch::Perception,
        ));
    }
    let plan = topology
        .atoms()
        .map(|(parent, atom)| {
            let (count, origin) = match atom.hydrogens() {
                ImplicitHydrogens::Fixed(count) => (usize::from(count), AddedHydrogenOrigin::Fixed),
                ImplicitHydrogens::Inferred if options.fixed_only() => {
                    (0, AddedHydrogenOrigin::Inferred)
                }
                ImplicitHydrogens::Inferred => (
                    perception
                        .implicit_hydrogens(parent)
                        .ok_or_else(missing_valence)?,
                    AddedHydrogenOrigin::Inferred,
                ),
            };
            Ok((parent, count, origin))
        })
        .collect::<Result<Vec<_>, ChemistryError>>()?;
    let requested_hydrogens = plan.iter().map(|(_, count, _)| count).sum::<usize>();
    if requested_hydrogens > options.max_added_hydrogens {
        return Err(too_many_hydrogens(LimitExceeded::new(
            Resource::Hydrogens,
            options.max_added_hydrogens,
            requested_hydrogens,
        )));
    }

    validate_materialized_stereo_hydrogens(topology, &plan, options.fixed_only())?;

    let mut editor = topology.edit();
    let origins = plan
        .iter()
        .map(|&(parent, _, origin)| (parent, origin))
        .collect::<BTreeMap<_, _>>();
    let report = AddHydrogensReport {
        added: editor
            .add_hydrogens_from_counts(&plan)
            .map_err(edit_failed)?
            .into_iter()
            .map(|(hydrogen, parent)| AddedHydrogen {
                hydrogen,
                parent,
                origin: origins[&parent],
            })
            .collect(),
    };
    let (published, edit_map) = crate::normalization::finish_draft(editor).map_err(edit_failed)?;
    Ok(Rewrite {
        topology: published,
        edit_map,
        report,
    })
}

/// Collapse ordinary graph hydrogens and report retained protected atoms.
/// Parents that permit inference read their count from `perception`'s
/// valence; fixed declarations need no perception. A topology with nothing
/// removable comes back as it was given, with its layout. Otherwise atoms after
/// a removed hydrogen are renumbered; [`Rewrite::edit_map`] translates the
/// input indices.
///
/// # Errors
///
/// A [`ChemistryError`]: of kind
/// [`TopologyMismatch`](ChemistryErrorKind::TopologyMismatch) when
/// `perception` was computed for another topology layout,
/// [`MissingPerception`](ChemistryErrorKind::MissingPerception) when an
/// inferred count needs valence that is not perceived,
/// [`HydrogenCountOverflow`](ChemistryErrorKind::HydrogenCountOverflow),
/// [`InconsistentStereoHydrogen`](ChemistryErrorKind::InconsistentStereoHydrogen),
/// [`UnsupportedImplicitAxisHydrogen`](ChemistryErrorKind::UnsupportedImplicitAxisHydrogen),
/// [`Edit`](ChemistryErrorKind::Edit), and for adding,
/// [`Limit`](ChemistryErrorKind::Limit).
pub fn remove_hydrogens(
    topology: &Topology,
    perception: &Perception,
) -> Result<Rewrite<RemoveHydrogensReport>, ChemistryError> {
    remove_hydrogens_keeping(topology, perception, &BTreeSet::new())
}

/// Removes hydrogens as [`hydrogens::remove_hydrogens`] does, but retains
/// those in `keep` (reported as [`RetainedHydrogenReason::UnsupportedStereoRole`]).
pub(crate) fn remove_hydrogens_keeping(
    molecule: &Topology,
    perception: &Perception,
    keep: &BTreeSet<AtomIndex>,
) -> Result<Rewrite<RemoveHydrogensReport>, ChemistryError> {
    if !perception.fits(molecule) {
        return Err(ChemistryError::topology_mismatch(
            TopologyMismatch::Perception,
        ));
    }
    let mut report = RemoveHydrogensReport {
        removed: Vec::new(),
        retained: Vec::new(),
        adjustments: Vec::new(),
    };
    let mut candidates = Vec::<(AtomIndex, AtomIndex, BondIndex)>::new();
    for (hydrogen, _atom) in molecule
        .atoms()
        .filter(|(_, atom)| atom.element().atomic_number() == 1)
    {
        if keep.contains(&hydrogen) {
            report.retained.push(RetainedHydrogen {
                hydrogen,
                reason: RetainedHydrogenReason::UnsupportedStereoRole,
            });
            continue;
        }
        match removable_hydrogen(molecule, hydrogen).map_err(edit_failed)? {
            Ok((parent, bond)) => candidates.push((hydrogen, parent, bond)),
            Err(reason) => report.retained.push(RetainedHydrogen { hydrogen, reason }),
        }
    }

    let candidate_ids = candidates
        .iter()
        .map(|(hydrogen, _, _)| *hydrogen)
        .collect::<BTreeSet<_>>();
    let mut removable = BTreeSet::new();
    for (hydrogen, parent, _) in &candidates {
        let stereo_is_collapsible = stereo_hydrogen_is_collapsible(
            molecule,
            &|atom| perception.implicit_hydrogens(atom),
            *hydrogen,
            *parent,
            &candidate_ids,
        );
        if stereo_is_collapsible {
            removable.insert(*hydrogen);
        } else {
            report.retained.push(RetainedHydrogen {
                hydrogen: *hydrogen,
                reason: RetainedHydrogenReason::UnsupportedStereoRole,
            });
        }
    }

    let mut by_parent = BTreeMap::<AtomIndex, Vec<AtomIndex>>::new();
    for (hydrogen, parent, _) in candidates {
        if removable.contains(&hydrogen) {
            by_parent.entry(parent).or_default().push(hydrogen);
        }
    }

    if by_parent.is_empty() {
        report.retained.sort_by_key(|entry| entry.hydrogen);
        return Ok(Rewrite {
            topology: molecule.clone(),
            edit_map: EditMap::identity(
                molecule.atom_count(),
                molecule.bond_count(),
                molecule.chain_count(),
                molecule.residue_count(),
            ),
            report,
        });
    }

    let mut expected_totals = BTreeMap::<AtomIndex, usize>::new();
    for (parent, hydrogens) in &by_parent {
        let implicit = perception
            .implicit_hydrogens(*parent)
            .ok_or_else(missing_valence)?;
        expected_totals.insert(*parent, implicit + hydrogens.len());
    }

    let mut fixed_count_parents = stereo_hydrogen_parents(molecule, &removable);
    fixed_count_parents.extend(by_parent.keys().copied().filter(|parent| {
        molecule.atom(*parent).is_some_and(|atom| {
            atom.element().symbol() == "N"
                && atom.formal_charge() == 0
                && perception
                    .aromaticity()
                    .map(|aromaticity| aromaticity.atom_is_aromatic(*parent))
                    == Some(true)
        })
    }));
    let collapsed = by_parent
        .iter()
        .flat_map(|(&parent, hydrogens)| hydrogens.iter().map(move |&hydrogen| (hydrogen, parent)))
        .collect::<Vec<_>>();
    let mut editor = molecule.edit();
    report.adjustments = editor
        .collapse_hydrogens_into_counts(&collapsed, &expected_totals, &fixed_count_parents)
        .map_err(collapse_failed)?;
    report.removed = collapsed
        .into_iter()
        .map(|(hydrogen, parent)| RemovedHydrogen { hydrogen, parent })
        .collect();
    report.removed.sort_by_key(|entry| entry.hydrogen);
    report.retained.sort_by_key(|entry| entry.hydrogen);
    report.adjustments.sort_by_key(|entry| entry.parent);
    let (published, edit_map) = crate::normalization::finish_draft(editor).map_err(edit_failed)?;
    Ok(Rewrite {
        topology: published,
        edit_map,
        report,
    })
}

fn validate_materialized_stereo_hydrogens(
    molecule: &Topology,
    plan: &[(AtomIndex, usize, AddedHydrogenOrigin)],
    fixed_only: bool,
) -> Result<(), ChemistryError> {
    let totals = plan
        .iter()
        .map(|(atom, count, _)| (*atom, *count))
        .collect::<BTreeMap<_, _>>();
    for (element_id, element) in molecule.stereo_elements() {
        match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => {
                let implicit = stereo
                    .carriers
                    .iter()
                    .filter(|carrier| matches!(carrier, StereoCarrier::ImplicitHydrogen))
                    .count();
                validate_implicit_stereo_count(
                    element_id,
                    stereo.center,
                    implicit,
                    totals.get(&stereo.center).copied().unwrap_or(0),
                    fixed_only,
                )?;
            }
            StereoElementKind::DoubleBond(DoubleBondStereo {
                left,
                right,
                left_carrier,
                right_carrier,
                ..
            })
            | StereoElementKind::Allene(AlleneStereo {
                left,
                right,
                left_carrier,
                right_carrier,
                ..
            }) => {
                for (parent, carrier) in [(*left, *left_carrier), (*right, *right_carrier)] {
                    let implicit = usize::from(matches!(carrier, StereoCarrier::ImplicitHydrogen));
                    validate_implicit_stereo_count(
                        element_id,
                        parent,
                        implicit,
                        totals.get(&parent).copied().unwrap_or(0),
                        fixed_only,
                    )?;
                }
            }
            StereoElementKind::Axis(stereo) => {
                if stereo
                    .carriers
                    .iter()
                    .any(|carrier| matches!(carrier, StereoCarrier::ImplicitHydrogen))
                {
                    return Err(unsupported_axis_hydrogen(element_id));
                }
            }
        }
    }
    Ok(())
}

fn validate_implicit_stereo_count(
    element: StereoElementId,
    atom: AtomIndex,
    implicit_carriers: usize,
    added_hydrogens: usize,
    fixed_only: bool,
) -> Result<(), ChemistryError> {
    if implicit_carriers > 1
        || (implicit_carriers == 1
            && ((!fixed_only && added_hydrogens != 1) || (fixed_only && added_hydrogens > 1)))
    {
        return Err(inconsistent_stereo_hydrogen(element, atom));
    }
    Ok(())
}

#[cfg(test)]
mod tests;
