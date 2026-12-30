//! Represented stereo restated from coordinates: stored configurations that
//! the coordinates contradict follow them, a relative group's members
//! together, and the foci the molecule leaves unasserted take the
//! configurations the coordinates give.
use super::{
    add_inferred, infer_coordinate_stereo, publish_stereo_edit, CoordinateStereoOptions,
    MoleculePositions, StereoError,
};
use crate::algorithms::coordinates_contradict;
use crate::molecule::*;
use crate::structure::Positions;
use crate::topology::{EditMap, Topology};

/// What [`state_coordinate_stereo`] changed: inverted elements and
/// contradicted groups by their IDs in the source molecule, created elements
/// by their IDs in the new topology.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CoordinateStereoStatement {
    pub(crate) inverted_elements: Vec<StereoElementId>,
    pub(crate) created_elements: Vec<StereoElementId>,
    pub(crate) contradicted_groups: Vec<StereoGroupId>,
}

impl CoordinateStereoStatement {
    /// The stored elements inverted to follow the coordinates, in element
    /// order: each ungrouped or absolute element the coordinates contradict,
    /// and every member of a relative group whose configured members the
    /// coordinates all contradict.
    pub fn inverted_elements(&self) -> &[StereoElementId] {
        &self.inverted_elements
    }

    /// The elements added, ungrouped and so absolute, for the centers,
    /// double bonds, cumulenes and (when enabled) axes the molecule left
    /// unasserted and the coordinates define, in creation order.
    ///
    /// [`materialize_coordinate_stereo`](super::materialize_coordinate_stereo)
    /// documents which of them the new topology keeps.
    pub fn created_elements(&self) -> &[StereoElementId] {
        &self.created_elements
    }

    /// The relative groups (AND, OR, relative, racemic) whose relationship
    /// the coordinates contradict: they contradict some configured members
    /// and agree with others, so they show another diastereomer. Their
    /// members stay as stored.
    pub fn contradicted_groups(&self) -> &[StereoGroupId] {
        &self.contradicted_groups
    }
}

/// Restates the represented stereo of `molecule` as the coordinates show it,
/// in a new topology returned with its [`EditMap`] from `molecule`,
/// keeping every assertion and enhanced stereo group:
///
/// - A specified element the coordinates contradict is inverted when it is
///   ungrouped or in an absolute group.
/// - A relative group (AND, OR, relative, racemic) states only how its
///   members' configurations relate, so its members invert together: all of
///   them when the coordinates contradict every member whose configuration
///   they define, none when they contradict none. When they contradict some
///   and agree with others, the coordinates show another relationship; the
///   group stays as stored and is listed in
///   [`CoordinateStereoStatement::contradicted_groups`].
/// - Then, as
///   [`materialize_coordinate_stereo`](super::materialize_coordinate_stereo)
///   does, each focus the
///   molecule leaves unasserted and the coordinates define gets an
///   ungrouped, absolute element.
///
/// Unknown configurations, and configurations the coordinates leave
/// undefined (flat or degenerate geometry), stay as stored.
///
/// `positions` must be dense and follow `molecule`'s atom iteration order.
///
/// # Errors
///
/// The errors of [`infer_coordinate_stereo`] and
/// [`materialize_coordinate_stereo`](super::materialize_coordinate_stereo).
pub fn state_coordinate_stereo(
    molecule: &Topology,
    positions: &Positions,
    options: CoordinateStereoOptions,
) -> Result<(Topology, EditMap, CoordinateStereoStatement), StereoError> {
    let snapshot = molecule;
    // Validates the molecule and the positions.
    let inferred = infer_coordinate_stereo(&snapshot, positions, options)?;
    let source = MoleculePositions::new(&snapshot, positions);
    let contradicted = |kind: &StereoElementKind| coordinates_contradict(&snapshot, &source, kind);

    let mut inverted = Vec::new();
    let mut contradicted_groups = Vec::new();
    // Ungrouped and absolute elements follow the coordinates one by one.
    for &id in inferred.disagreements() {
        let relative = snapshot
            .stereo_element(id)
            .and_then(|element| element.group)
            .and_then(|group| snapshot.stereo_group(group))
            .is_some_and(|group| group.kind != StereoGroupKind::Absolute);
        if !relative {
            inverted.push(id);
        }
    }
    // A relative group's members follow them together, or not at all.
    for (group_id, group) in snapshot.stereo_groups() {
        if group.kind == StereoGroupKind::Absolute {
            continue;
        }
        let (mut against, mut along) = (0, 0);
        for &member in &group.members {
            let Some(element) = snapshot.stereo_element(member) else {
                continue;
            };
            if contradicted(&element.kind) {
                against += 1;
            } else if inverted_kind(&element.kind).is_some_and(|kind| contradicted(&kind)) {
                along += 1;
            }
        }
        match (against, along) {
            (0, _) => {}
            (_, 0) => inverted.extend(group.members.iter().copied().filter(|member| {
                snapshot
                    .stereo_element(*member)
                    .is_some_and(|element| inverted_kind(&element.kind).is_some())
            })),
            _ => contradicted_groups.push(group_id),
        }
    }
    inverted.sort_unstable();
    inverted.dedup();

    let mut staged = molecule.edit();
    for &id in &inverted {
        let mut element = staged
            .stereo_element(id)
            .expect("a live stereo element")
            .clone();
        element.kind = inverted_kind(&element.kind).expect("a specified element");
        staged
            .replace_stereo_element(id, element)
            .map_err(|error| StereoError::CouldNotCreateElement(Box::new(error)))?;
    }
    // The inverted configurations decide which configurations the others
    // fix, so the new foci are inferred for the restated molecule.
    let (restated, _) = staged.snapshot();
    let inferred = infer_coordinate_stereo(&restated, positions, options)?;
    let created_elements = add_inferred(&mut staged, inferred.elements)?;
    staged.validate_stereo()?;
    let (published, map, ids) = publish_stereo_edit(staged)?;
    Ok((
        published,
        map,
        CoordinateStereoStatement {
            inverted_elements: inverted,
            created_elements: created_elements.into_iter().filter_map(ids).collect(),
            contradicted_groups,
        },
    ))
}

/// `kind` with the opposite configuration; `None` when it has none.
fn inverted_kind(kind: &StereoElementKind) -> Option<StereoElementKind> {
    let mut kind = kind.clone();
    match &mut kind {
        StereoElementKind::Tetrahedral(stereo) => {
            stereo.orientation = Some(stereo.orientation?.inverted());
        }
        StereoElementKind::DoubleBond(stereo) => {
            stereo.orientation = Some(stereo.orientation?.inverted());
        }
        StereoElementKind::Axis(stereo) => {
            stereo.orientation = Some(stereo.orientation?.inverted());
        }
        StereoElementKind::Allene(stereo) => {
            stereo.orientation = Some(stereo.orientation?.inverted());
        }
    }
    Some(kind)
}
