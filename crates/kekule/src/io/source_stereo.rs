use std::collections::{BTreeMap, BTreeSet};

use crate::algorithms::{
    allene_orientation_at, atom_axis_carriers, atom_is_atropisomeric_sp2_endpoint,
    compute_ring_membership, coordinates_are_planar, double_bond_geometry_is_supported,
    tetrahedral_orientation_from_points,
};
use crate::math::{Point3, Vector3};
use crate::molecule::*;
use crate::molecule::{RingMembership, StereoValidationError};

use super::normalization::{
    NormalizationReport, NormalizationWarning, SourceStereoNormalizationError,
    SourceStereoNormalizationIssue, UnrepresentableStereoReason,
};
use crate::algorithms::AtomPositionSource;
use crate::diagnostics::FormatError;
use crate::io::write_policy::MOLFILE_WRITE;

/// One detached source-format bond stereo assertion awaiting interpretation.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct SourceStereoBondMark {
    pub(crate) bond: BondId,
    pub(crate) from: AtomId,
    pub(crate) kind: SourceStereoBondMarkKind,
}

/// A format-local Molfile bond mark and the endpoint that must be emitted first.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct MolfileStereoBondProjection {
    pub(crate) from: AtomId,
    pub(crate) kind: SourceStereoBondMarkKind,
}

/// Source-format bond stereo syntax interpreted before molecule publication.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum SourceStereoBondMarkKind {
    DirectionalUp,
    DirectionalDown,
    WedgeUp,
    WedgeDown,
    WedgeEither,
    DoubleBondEither,
    /// Molfile double-bond configuration is carried by its drawing coordinates.
    MolfileDoubleBondGeometry,
}

/// Canonicalize source-declared stereo using represented state only.
///
/// This kernel is deliberately separate from coordinate perception. It reads
/// coordinates only when a source wedge/hash mark needs its format-local
/// drawing geometry decoded, including Molfile double bonds whose configuration
/// is defined by the atom coordinates. It does not run general coordinate perception.
pub(crate) fn normalize_source_stereo(
    molecule: &mut MoleculeEditor,
    geometry: Option<&dyn AtomPositionSource>,
    source_marks: &[SourceStereoBondMark],
) -> Result<NormalizationReport, SourceStereoNormalizationError> {
    crate::molecule::validate_represented_stereo(molecule).map_err(source_validation_error)?;
    validate_source_stereo_marks(molecule, source_marks)?;

    let ring_membership = compute_ring_membership(molecule);
    let mut warnings = Vec::new();
    let mut issues = Vec::new();
    let mut used_marks = Vec::<BondId>::new();
    let mut several_axes = BTreeSet::<BondId>::new();
    // A wedge from an allene's end marks the allene, not an axis to the
    // end's other substituent.
    let allene_elements = assemble_allene_wedges(
        molecule,
        geometry,
        source_marks,
        &mut warnings,
        &mut used_marks,
    );
    let axis_elements = assemble_atropisomeric_axes(
        molecule,
        geometry,
        &ring_membership,
        source_marks,
        &mut warnings,
        &mut used_marks,
        &mut several_axes,
    );
    let mut planned_elements = assemble_tetrahedral_wedges(
        molecule,
        geometry,
        source_marks,
        &mut warnings,
        &mut used_marks,
    );
    planned_elements.extend(allene_elements);
    planned_elements.extend(axis_elements);
    planned_elements.extend(assemble_unknown_double_bonds(
        molecule,
        source_marks,
        &mut used_marks,
    ));
    planned_elements.extend(assemble_molfile_double_bonds(
        molecule,
        geometry,
        source_marks,
        &mut used_marks,
    ));
    planned_elements.extend(assemble_directional_double_bonds(
        molecule,
        source_marks,
        &mut issues,
        &mut used_marks,
    ));
    report_unassembled_source_marks(
        molecule,
        source_marks,
        &used_marks,
        &several_axes,
        &mut issues,
        &mut warnings,
    );
    if !issues.is_empty() {
        return Err(SourceStereoNormalizationError { issues });
    }

    let mut created_stereo_elements = Vec::with_capacity(planned_elements.len());
    for element in planned_elements {
        match molecule.add_stereo_element(element) {
            Ok(id) => created_stereo_elements.push(id),
            Err(error) => {
                return Err(SourceStereoNormalizationError {
                    issues: vec![SourceStereoNormalizationIssue::CouldNotCreateStereoElement(
                        error,
                    )],
                });
            }
        }
    }
    crate::molecule::validate_represented_stereo(molecule).map_err(source_validation_error)?;

    Ok(NormalizationReport {
        created_stereo_elements,
        warnings,
    })
}

/// Whether interpretation keeps a decoded or asserted source stereo element.
/// `e_z_double_bonds` names the double bonds and odd cumulenes' middle bonds
/// that can have E/Z: those
/// [`locally_eligible_double_bonds`](crate::algorithms::locally_eligible_double_bonds)
/// gives, so neither an aromatic bond nor one whose endpoint bears two
/// identical terminal ligands. No conformation's coordinates specify a
/// configuration elsewhere, so one decoded or asserted there is no
/// assertion. An unknown configuration is kept anywhere. `None`, for a graph
/// those bonds cannot be found in, keeps every element.
pub(crate) fn keeps_source_stereo(
    element: &StereoElement,
    e_z_double_bonds: Option<&BTreeSet<BondId>>,
) -> bool {
    match (&element.kind, e_z_double_bonds) {
        (StereoElementKind::DoubleBond(stereo), Some(bonds)) => {
            stereo.orientation.is_none() || bonds.contains(&stereo.bond)
        }
        _ => true,
    }
}

/// Removes the elements [`keeps_source_stereo`] does not keep from `editor`
/// and from `created`, and returns their double bonds in element order.
pub(crate) fn remove_unkept_source_stereo(
    editor: &mut MoleculeEditor,
    e_z_double_bonds: &BTreeSet<BondId>,
    created: &mut Vec<crate::molecule::StereoElementId>,
) -> Vec<BondId> {
    let unkept = editor
        .stereo_elements()
        .filter_map(|(id, element)| match &element.kind {
            StereoElementKind::DoubleBond(stereo)
                if !keeps_source_stereo(element, Some(e_z_double_bonds)) =>
            {
                Some((id, stereo.bond))
            }
            _ => None,
        })
        .collect::<Vec<_>>();
    for (id, _) in &unkept {
        editor
            .remove_stereo_element(*id)
            .expect("collected live stereo element");
    }
    created.retain(|id| unkept.iter().all(|(unkept, _)| unkept != id));
    unkept.into_iter().map(|(_, bond)| bond).collect()
}

/// Whether the molecule has a specified double-bond configuration, the only
/// stereo [`keeps_source_stereo`] can decline.
pub(crate) fn has_specified_double_bond_stereo<L: SlotLiveness>(molecule: &Graph<L>) -> bool {
    molecule.stereo_elements().any(|(_, element)| {
        matches!(&element.kind, StereoElementKind::DoubleBond(stereo) if stereo.orientation.is_some())
    })
}

/// Removes from `editor` and `created` every specified tetrahedral,
/// double-bond, cumulene or allene configuration a source asserts where the
/// molecule has no stereocenter, stereogenic double bond or cumulene, by the
/// rules of
/// [`detect_stereo_candidates`](crate::stereo::cleanup::detect_stereo_candidates):
/// a phosphate phosphorus, an inverting nitrogen, a norbornane bridgehead, a
/// double bond or allene with two equivalent substituents at one end. Such a
/// configuration describes nothing, and keeping it would give one molecule
/// several descriptors and canonical SMILES. Unknown configurations, axes
/// and centers outside the stereo model stay, and so does every assertion
/// of a graph the analysis cannot classify. Returns the removed elements in
/// element order.
pub(crate) fn remove_nonstereogenic_source_stereo(
    editor: &mut MoleculeEditor,
    created: &mut Vec<crate::molecule::StereoElementId>,
) -> Vec<StereoElement> {
    let specified = |element: &StereoElement| match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => stereo.orientation.is_some(),
        StereoElementKind::DoubleBond(stereo) => stereo.orientation.is_some(),
        StereoElementKind::Allene(stereo) => stereo.orientation.is_some(),
        StereoElementKind::Axis(_) => false,
    };
    if !editor
        .stereo_elements()
        .any(|(_, element)| specified(element))
    {
        return Vec::new();
    }
    let Ok(plan) = crate::algorithms::stereo_cleanup_plan(editor, Default::default()) else {
        return Vec::new();
    };
    let mut removed = Vec::new();
    for &id in plan.removed_elements() {
        let element = editor
            .stereo_element(id)
            .expect("planned elements are live")
            .clone();
        if specified(&element) {
            editor
                .remove_stereo_element(id)
                .expect("planned elements are live");
            created.retain(|created| *created != id);
            removed.push(element);
        }
    }
    removed
}

/// Project canonical stereo elements into format-local Molfile bond marks.
///
/// The marks are detached writer state and are never stored back on the
/// canonical molecule. Candidate projections are verified by decoding them
/// with the same source-stereo kernel used during interpretation, and keeping
/// what interpretation keeps (see [`keeps_source_stereo`]).
pub(crate) fn project_molfile_stereo_bond_marks(
    molecule: &Molecule,
    geometry: Option<&dyn AtomPositionSource>,
    coordinate_double_bonds: Option<&BTreeSet<BondId>>,
) -> Result<BTreeMap<BondId, MolfileStereoBondProjection>, FormatError> {
    let keeps = |element: &StereoElement| keeps_source_stereo(element, coordinate_double_bonds);
    if molecule.stereo_elements().next().is_none() && geometry.is_none() {
        return Ok(BTreeMap::new());
    }
    let mut projected = BTreeMap::new();
    let mut added_unknown = BTreeSet::new();
    let mut staged = molecule.to_editor();
    // Source decoding only appends stereo elements. Reuse the graph draft,
    // clearing stereo before each independent projection attempt.
    let decode_with = |staged: &mut MoleculeEditor,
                       geometry: Option<&dyn AtomPositionSource>,
                       marks: &[SourceStereoBondMark]| {
        staged.graph_mut().clear_stereo();
        normalize_source_stereo(staged, geometry, marks)
    };
    let decode = |staged: &mut MoleculeEditor, marks: &[SourceStereoBondMark]| {
        decode_with(staged, geometry, marks)
    };
    // A reader that drops z sees a 3D file as a drawing: the xy projection
    // and its wedges must give the same configuration as the coordinates.
    let drawing = geometry.map(XyProjection);
    let drawing = drawing
        .as_ref()
        .map(|drawing| drawing as &dyn AtomPositionSource);
    let decodes_to = |staged: &mut MoleculeEditor,
                      geometry: Option<&dyn AtomPositionSource>,
                      marks: &[SourceStereoBondMark],
                      target: &StereoElement| {
        let Ok(report) = decode_with(staged, geometry, marks) else {
            return false;
        };
        report.warnings.is_empty()
            && report.created_stereo_elements.len() == 1
            && staged
                .stereo_element(report.created_stereo_elements[0])
                .is_some_and(|decoded| decoded.kind == target.kind)
    };
    if geometry.is_some() {
        let marks = molfile_double_bond_geometry_marks(&staged, &[]);
        decode(&mut staged, &marks).map_err(|error| {
            MOLFILE_WRITE
                .unsupported("The stereo cannot be read back from the written coordinates.")
                .with_source(error)
        })?;
        for (_, element) in staged
            .stereo_elements()
            .filter(|(_, element)| keeps(element))
        {
            if let StereoElementKind::DoubleBond(stereo) = &element.kind {
                if !has_double_bond_stereo(molecule, stereo.bond) {
                    // Drawing a nondegenerate alkene specifies E/Z in Molfile.
                    // Preserve an unasserted input as explicitly unknown instead.
                    projected.insert(
                        stereo.bond,
                        MolfileStereoBondProjection {
                            from: bond_start(molecule, stereo.bond)?,
                            kind: SourceStereoBondMarkKind::DoubleBondEither,
                        },
                    );
                    added_unknown.insert(stereo.bond);
                }
            }
        }
    }
    for (element, target) in molecule.stereo_elements() {
        if target.is_specified() && geometry.is_none() {
            return Err(MOLFILE_WRITE.unsupported(
                "The molecule has specified stereo and no coordinates. Molfile stereo needs coordinates.",
            ));
        }
        if !keeps(target) {
            let StereoElementKind::DoubleBond(stereo) = &target.kind else {
                unreachable!("only double-bond stereo is conformation-dependent");
            };
            return Err(MOLFILE_WRITE.unsupported(format!(
                "Cannot encode the specified stereo of {}. The bond is aromatic, or an endpoint has identical terminal ligands.",
                stereo.bond
            )));
        }
        let candidates = molfile_projection_candidates(molecule, target)?;
        // Prefer a mark that also reads right as a drawing; else, when the
        // projection cannot carry the configuration, one that points the
        // way its atom lies in z; else any mark the coordinates confirm.
        let mut selected = None;
        let mut toward_z = None;
        let mut confirmed = None;
        for (bond, projection) in candidates {
            if projected.contains_key(&bond) {
                continue;
            }
            let source_marks = [SourceStereoBondMark {
                bond,
                from: projection.from,
                kind: projection.kind,
            }];
            if !decodes_to(&mut staged, geometry, &source_marks, target) {
                continue;
            }
            if decodes_to(&mut staged, drawing, &source_marks, target) {
                selected = Some((bond, projection));
                break;
            }
            if toward_z.is_none()
                && geometry.is_some_and(|geometry| {
                    wedge_points_along_z(molecule, geometry, bond, &projection)
                })
            {
                toward_z = Some((bond, projection));
            }
            confirmed.get_or_insert((bond, projection));
        }
        let selected = selected.or(toward_z).or(confirmed);
        let Some((bond, projection)) = selected else {
            if geometry.is_some_and(|geometry| {
                crate::algorithms::coordinates_contradict(molecule, geometry, &target.kind)
            }) {
                let focus = match &target.kind {
                    StereoElementKind::Tetrahedral(stereo) => {
                        format!("tetrahedral stereo at {}", stereo.center)
                    }
                    StereoElementKind::DoubleBond(stereo) => {
                        format!("double-bond stereo at {}", stereo.bond)
                    }
                    StereoElementKind::Axis(stereo) => {
                        format!("axial stereo at {}", stereo.axis)
                    }
                    StereoElementKind::Allene(stereo) => {
                        format!("allene stereo at {}", stereo.center)
                    }
                };
                return Err(MOLFILE_WRITE.unsupported(format!(
                    "The specified {focus} contradicts the written coordinates."
                )));
            }
            if matches!(&target.kind, StereoElementKind::DoubleBond(stereo) if stereo.orientation.is_some())
            {
                return Err(MOLFILE_WRITE.unsupported("The specified double-bond stereo does not match the written coordinates, or its geometry is degenerate."));
            }
            if matches!(&target.kind, StereoElementKind::Allene(stereo) if stereo.orientation.is_some())
            {
                return Err(MOLFILE_WRITE.unsupported("No wedge at the ends of the allene sets its specified stereo in the written coordinates, or its geometry is degenerate."));
            }
            return Err(MOLFILE_WRITE.unsupported(format!("Molfile cannot encode {element}.")));
        };
        projected.insert(bond, projection);
    }
    let mut source_marks = projected
        .iter()
        .map(|(bond, projection)| SourceStereoBondMark {
            bond: *bond,
            from: projection.from,
            kind: projection.kind,
        })
        .collect::<Vec<_>>();
    source_marks.extend(molfile_double_bond_geometry_marks(&staged, &source_marks));
    let report = decode(&mut staged, &source_marks).map_err(|error| {
        MOLFILE_WRITE
            .unsupported("The Molfile stereo marks do not reproduce the stereo.")
            .with_source(error)
    })?;
    let decoded = staged
        .stereo_elements()
        .map(|(_, element)| element)
        .filter(|element| keeps(element))
        .collect::<Vec<_>>();
    if !report.warnings.is_empty()
        || decoded.len() != molecule.stereo_elements().count() + added_unknown.len()
        || molecule.stereo_elements().any(|(_, expected)|
            !decoded.iter().any(|actual| actual.kind == expected.kind))
        || added_unknown.iter().any(|bond| !decoded.iter().any(|actual|
            matches!(&actual.kind, StereoElementKind::DoubleBond(stereo) if stereo.bond == *bond && stereo.orientation.is_none())))
    {
        return Err(MOLFILE_WRITE.unsupported("Molfile bond marks cannot keep all stereo of the molecule together."));
    }
    Ok(projected)
}

/// The first atom of `bond`, from which a mark on the whole bond is written.
fn bond_start(molecule: &Molecule, bond: BondId) -> Result<AtomId, FormatError> {
    Ok(molecule
        .require_bond(bond)
        .map_err(|error| {
            MOLFILE_WRITE
                .invalid_structure("The molecule is inconsistent.")
                .with_source(error)
        })?
        .a())
}

/// Coordinates seen as a drawing: the xy projection, z dropped.
struct XyProjection<'a>(&'a dyn AtomPositionSource);

impl AtomPositionSource for XyProjection<'_> {
    fn position_value(&self, atom: AtomId) -> Option<Point3> {
        self.0
            .position_value(atom)
            .map(|point| Point3::new(point.x, point.y, 0.0))
    }
}

/// Whether a wedge (toward the viewer) or hash (away) agrees with the z
/// of the marked bond's far atom relative to the mark's narrow end.
fn wedge_points_along_z(
    molecule: &Molecule,
    geometry: &dyn AtomPositionSource,
    bond: BondId,
    projection: &MolfileStereoBondProjection,
) -> bool {
    let Some(far) = molecule
        .bond(bond)
        .map(|bond| bond.other_atom(projection.from))
    else {
        return false;
    };
    let (Some(narrow), Some(far)) = (
        geometry.position_value(projection.from),
        geometry.position_value(far),
    ) else {
        return false;
    };
    match projection.kind {
        SourceStereoBondMarkKind::WedgeUp => far.z > narrow.z,
        SourceStereoBondMarkKind::WedgeDown => far.z < narrow.z,
        _ => false,
    }
}

pub(crate) fn molfile_double_bond_geometry_marks<L: SlotLiveness>(
    molecule: &Graph<L>,
    existing: &[SourceStereoBondMark],
) -> Vec<SourceStereoBondMark> {
    let already_marked = existing
        .iter()
        .filter(|mark| {
            matches!(
                mark.kind,
                SourceStereoBondMarkKind::DoubleBondEither
                    | SourceStereoBondMarkKind::MolfileDoubleBondGeometry
            )
        })
        .map(|mark| mark.bond)
        .collect::<BTreeSet<_>>();
    molecule
        .bonds()
        .filter(|(id, bond)| bond.order == BondOrder::Double && !already_marked.contains(id))
        .map(|(bond, value)| SourceStereoBondMark {
            bond,
            from: value.a(),
            kind: SourceStereoBondMarkKind::MolfileDoubleBondGeometry,
        })
        .collect()
}

fn molfile_projection_candidates<L: SlotLiveness>(
    molecule: &Graph<L>,
    element: &StereoElement,
) -> Result<Vec<(BondId, MolfileStereoBondProjection)>, FormatError> {
    match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => {
            let kinds = match stereo.orientation {
                Some(_) => vec![
                    SourceStereoBondMarkKind::WedgeUp,
                    SourceStereoBondMarkKind::WedgeDown,
                ],
                None => vec![SourceStereoBondMarkKind::WedgeEither],
            };
            Ok(molecule
                .require_incident_bonds(stereo.center)
                .map_err(|error| {
                    MOLFILE_WRITE
                        .invalid_structure("The molecule is inconsistent.")
                        .with_source(error)
                })?
                .filter(|(_, bond)| bond.order == BondOrder::Single)
                .flat_map(|(bond, _)| {
                    kinds.iter().copied().map(move |kind| {
                        (
                            bond,
                            MolfileStereoBondProjection {
                                from: stereo.center,
                                kind,
                            },
                        )
                    })
                })
                .collect())
        }
        StereoElementKind::Axis(stereo) => {
            if stereo.orientation.is_none() {
                return Err(MOLFILE_WRITE
                    .unsupported("Molfile cannot encode axis stereo of unknown configuration."));
            }
            let kinds = [
                SourceStereoBondMarkKind::WedgeUp,
                SourceStereoBondMarkKind::WedgeDown,
            ];
            let axis = molecule.require_bond(stereo.axis).map_err(|error| {
                MOLFILE_WRITE
                    .invalid_structure("The molecule is inconsistent.")
                    .with_source(error)
            })?;
            Ok([axis.a(), axis.b()]
                .into_iter()
                .flat_map(|endpoint| {
                    molecule
                        .incident_bonds(endpoint)
                        .into_iter()
                        .flatten()
                        .map(move |(bond, value)| (endpoint, bond, value))
                })
                .filter(|(_, bond, value)| *bond != stereo.axis && value.order == BondOrder::Single)
                .flat_map(|(from, bond, _)| {
                    kinds
                        .iter()
                        .copied()
                        .map(move |kind| (bond, MolfileStereoBondProjection { from, kind }))
                })
                .collect())
        }
        StereoElementKind::Allene(stereo) => {
            let kinds = match stereo.orientation {
                Some(_) => vec![
                    SourceStereoBondMarkKind::WedgeUp,
                    SourceStereoBondMarkKind::WedgeDown,
                ],
                None => vec![SourceStereoBondMarkKind::WedgeEither],
            };
            let ends = molecule.allene_stereo_ends(stereo).ok_or_else(|| {
                MOLFILE_WRITE.invalid_structure("The allene stereo names no allene.")
            })?;
            Ok(ends
                .into_iter()
                .flat_map(|end| {
                    allene_end_substituents(molecule, end)
                        .into_iter()
                        .map(move |(bond, _)| (end.0, bond))
                })
                .flat_map(|(from, bond)| {
                    kinds
                        .iter()
                        .copied()
                        .map(move |kind| (bond, MolfileStereoBondProjection { from, kind }))
                })
                .collect())
        }
        StereoElementKind::DoubleBond(stereo) => {
            let from = molecule
                .bond(stereo.bond)
                .ok_or_else(|| MOLFILE_WRITE.invalid_structure("The molecule is inconsistent."))?
                .a();
            let kind = match stereo.orientation {
                Some(_) => SourceStereoBondMarkKind::MolfileDoubleBondGeometry,
                None => SourceStereoBondMarkKind::DoubleBondEither,
            };
            Ok(vec![(
                stereo.bond,
                MolfileStereoBondProjection { from, kind },
            )])
        }
    }
}

fn validate_source_stereo_marks<L: SlotLiveness>(
    molecule: &Graph<L>,
    source_marks: &[SourceStereoBondMark],
) -> Result<(), SourceStereoNormalizationError> {
    let issues = source_marks
        .iter()
        .filter_map(|mark| match molecule.bond(mark.bond) {
            None => Some(SourceStereoNormalizationIssue::MissingSourceBondMark { bond: mark.bond }),
            Some(bond) if ![bond.a(), bond.b()].contains(&mark.from) => Some(
                SourceStereoNormalizationIssue::InvalidSourceBondMarkEndpoint {
                    bond: mark.bond,
                    from: mark.from,
                },
            ),
            Some(_) => None,
        })
        .collect::<Vec<_>>();
    if issues.is_empty() {
        Ok(())
    } else {
        Err(SourceStereoNormalizationError { issues })
    }
}

fn source_validation_error(error: StereoValidationError) -> SourceStereoNormalizationError {
    SourceStereoNormalizationError {
        issues: error
            .violations
            .into_iter()
            .map(SourceStereoNormalizationIssue::InvalidStereo)
            .collect(),
    }
}

/// Wedge assembly ignores the order of the marked bond. Parsers reject a
/// wedge on a stated multiple bond, and the order of a source-aromatic bond
/// is an arbitrary choice of localization, so a wedge on one means the same
/// whichever order it got.
fn assemble_tetrahedral_wedges<L: SlotLiveness>(
    molecule: &Graph<L>,
    geometry: Option<&dyn AtomPositionSource>,
    source_marks: &[SourceStereoBondMark],
    warnings: &mut Vec<NormalizationWarning>,
    used_marks: &mut Vec<BondId>,
) -> Vec<StereoElement> {
    let mut marks = Vec::<TetrahedralWedgeMark<'_>>::new();
    for mark in source_marks_in_bond_order(source_marks) {
        if !matches!(
            mark.kind,
            SourceStereoBondMarkKind::WedgeUp
                | SourceStereoBondMarkKind::WedgeDown
                | SourceStereoBondMarkKind::WedgeEither
        ) || used_marks.contains(&mark.bond)
        {
            continue;
        }
        let Some(bond) = molecule.bond(mark.bond) else {
            continue;
        };
        marks.push(TetrahedralWedgeMark {
            center: mark.from,
            carrier: bond.other_atom(mark.from),
            mark,
        });
    }
    marks.sort_by_key(|mark| (mark.center, mark.mark.bond));

    let mut assembled = Vec::new();
    let mut start = 0;
    while start < marks.len() {
        let center = marks[start].center;
        let end = marks[start..]
            .iter()
            .position(|mark| mark.center != center)
            .map_or(marks.len(), |offset| start + offset);
        let center_marks = &marks[start..end];
        if has_tetrahedral_stereo(molecule, center) {
            used_marks.extend(center_marks.iter().map(|mark| mark.mark.bond));
            start = end;
            continue;
        }
        if tetrahedral_carriers_from_wedge(molecule, center, center_marks[0].carrier).is_none() {
            start = end;
            continue;
        }
        used_marks.extend(center_marks.iter().map(|mark| mark.mark.bond));
        let decode = |mark: &TetrahedralWedgeMark<'_>| {
            let carriers = tetrahedral_carriers_from_wedge(molecule, center, mark.carrier)?;
            tetrahedral_element_from_wedge(geometry, mark.mark, center, carriers)
        };
        // Explicitly unknown configuration needs no geometric orientation.
        if let Some(unknown) = center_marks.iter().find_map(|mark| {
            (mark.mark.kind == SourceStereoBondMarkKind::WedgeEither)
                .then(|| decode(mark))
                .flatten()
        }) {
            assembled.push(unknown);
            start = end;
            continue;
        }
        if let Some(candidates) = center_marks.iter().map(decode).collect::<Option<Vec<_>>>() {
            // A single mark still needs valid geometry. Redundant marks must
            // independently decode to the same canonical configuration.
            if candidates.windows(2).all(|pair| pair[0] == pair[1]) {
                assembled.push(candidates[0].clone());
                start = end;
                continue;
            }
        }
        warnings.push(NormalizationWarning::AmbiguousTetrahedralWedgeMarks {
            center,
            mark_count: center_marks.len(),
        });
        start = end;
    }
    assembled
}

#[derive(Clone, Copy)]
struct TetrahedralWedgeMark<'a> {
    center: AtomId,
    carrier: AtomId,
    mark: &'a SourceStereoBondMark,
}

fn tetrahedral_carriers_from_wedge<L: SlotLiveness>(
    molecule: &Graph<L>,
    center: AtomId,
    marked_carrier: AtomId,
) -> Option<Vec<StereoCarrier>> {
    let marked = StereoCarrier::Atom(marked_carrier);
    let mut carriers = source_tetrahedral_carriers(molecule, center)?;
    if !carriers.contains(&marked) {
        return None;
    }
    carriers.retain(|carrier| *carrier != marked);
    carriers.insert(0, marked);
    Some(carriers)
}

pub(crate) fn source_tetrahedral_carriers<L: SlotLiveness>(
    molecule: &Graph<L>,
    center: AtomId,
) -> Option<Vec<StereoCarrier>> {
    let atom = molecule.atom(center)?;
    if atom.element.symbol() == "H" {
        return None;
    }
    let mut carriers = Vec::new();
    for (_, bond) in molecule.incident_bonds(center)? {
        if matches!(bond.order, BondOrder::Zero | BondOrder::Dative) {
            return None;
        }
        carriers.push(StereoCarrier::Atom(bond.other_atom(center)));
    }
    carriers.sort_by_key(|carrier| carrier.canonical_order_key());

    // Only a primary specified-H declaration can assert a virtual carrier here.
    // Installed implicit-H assignments are deliberately invisible to this
    // normalization kernel. A nitrogen lone pair is a carrier only where the
    // shared eligibility model makes it stereogenic.
    let declared_hydrogens = atom.hydrogens.represented_count();
    if declared_hydrogens == 0
        && carriers.len() == 3
        && (stable_tetrahedral_lone_pair_center(atom.element.symbol())
            || crate::algorithms::nitrogen_lone_pair_is_stereogenic(molecule, center))
    {
        carriers.push(StereoCarrier::ImplicitLonePair);
        return Some(carriers);
    }
    if declared_hydrogens > 1 || carriers.len() + usize::from(declared_hydrogens) != 4 {
        return None;
    }
    if declared_hydrogens == 1 {
        carriers.push(StereoCarrier::ImplicitHydrogen);
    }
    // A protonated amine's configuration does not survive hydrogen exchange.
    (!crate::algorithms::nitrogen_exchanges_hydrogen(molecule, center, &carriers))
        .then_some(carriers)
}

fn stable_tetrahedral_lone_pair_center(symbol: &str) -> bool {
    matches!(symbol, "P" | "As" | "Sb" | "S" | "Se" | "Te")
}

fn tetrahedral_element_from_wedge(
    geometry: Option<&dyn AtomPositionSource>,
    mark: &SourceStereoBondMark,
    center: AtomId,
    mut carriers: Vec<StereoCarrier>,
) -> Option<StereoElement> {
    let mut orientation = match mark.kind {
        SourceStereoBondMarkKind::WedgeUp | SourceStereoBondMarkKind::WedgeDown => Some(
            tetrahedral_wedge_orientation(geometry, center, &carriers, mark.kind)?,
        ),
        SourceStereoBondMarkKind::WedgeEither => None,
        _ => unreachable!("non-wedge mark passed to tetrahedral wedge assembly"),
    };
    // Only the marked carrier was moved out of canonical order. Restore it
    // with the matching parity so redundant source marks can be compared.
    let displaced = carriers[1..]
        .iter()
        .filter(|carrier| carrier.canonical_order_key() < carriers[0].canonical_order_key())
        .count();
    if displaced % 2 != 0 {
        orientation = orientation.map(TetrahedralOrientation::inverted);
    }
    carriers.sort_by_key(|carrier| carrier.canonical_order_key());
    Some(StereoElement::new(StereoElementKind::Tetrahedral(
        TetrahedralStereo {
            center,
            carriers: carriers.try_into().ok()?,
            orientation,
        },
    )))
}

fn tetrahedral_wedge_orientation(
    geometry: Option<&dyn AtomPositionSource>,
    center: AtomId,
    carriers: &[StereoCarrier],
    kind: SourceStereoBondMarkKind,
) -> Option<TetrahedralOrientation> {
    let coordinates = geometry?;
    let out_of_plane = match kind {
        SourceStereoBondMarkKind::WedgeUp => 1.0,
        SourceStereoBondMarkKind::WedgeDown => -1.0,
        _ => return None,
    };
    (carriers.len() == 4).then_some(())?;
    let virtual_carriers = carriers
        .iter()
        .enumerate()
        .filter_map(|(index, carrier)| {
            matches!(
                carrier,
                StereoCarrier::ImplicitHydrogen | StereoCarrier::ImplicitLonePair
            )
            .then_some(index)
        })
        .collect::<Vec<_>>();
    if virtual_carriers.len() > 1 {
        return None;
    }

    let center_point = coordinates.position_value(center)?;
    let mut carrier_points = [None; 4];
    for (index, carrier) in carriers.iter().enumerate() {
        if let StereoCarrier::Atom(atom) = carrier {
            carrier_points[index] = Some(coordinates.position_value(*atom)?);
        }
    }

    // Work in a translated, uniformly scaled frame: a drawing's units cannot
    // determine its configuration or whether two bond directions overlap.
    let scale = carrier_points
        .iter()
        .flatten()
        .map(|point| (*point - center_point).norm())
        .fold(0.0_f64, f64::max);
    if !scale.is_finite() || scale == 0.0 {
        return None;
    }
    for point in carrier_points.iter_mut().flatten() {
        *point = Point3::origin() + (*point - center_point) / scale;
    }
    let mut explicit_points = vec![Point3::origin()];
    explicit_points.extend(carrier_points.iter().filter_map(|point| *point));
    let planar = coordinates_are_planar(&explicit_points);
    if planar {
        let marked = carrier_points[0].as_mut()?;
        let reference_length = (*marked - Point3::origin()).norm();
        // The wedge supplies the missing out-of-plane direction. A coincident
        // projected endpoint can still denote a bond pointing at the viewer.
        marked.z += out_of_plane
            * 0.1
            * if reference_length > 0.0 {
                reference_length
            } else {
                1.0
            };
    }

    let mut directions = Vec::<Vector3>::new();
    for point in carrier_points.iter().flatten() {
        let vector = *point - Point3::origin();
        let length = vector.norm();
        if !length.is_finite() || length == 0.0 {
            return None;
        }
        let direction = vector / length;
        // RDKit's drawing convention rejects directions separated by less
        // than about 1.8 degrees (squared unit-vector distance below 0.001).
        if directions.iter().any(|other| {
            let delta = direction - *other;
            delta.dot(delta) < 0.001
        }) {
            return None;
        }
        directions.push(direction);
    }
    if planar && virtual_carriers.is_empty() {
        return four_coordinate_drawing_orientation(directions.try_into().ok()?);
    }
    let mut vector_sum = Vector3::zero();
    for point in carrier_points.iter().filter_map(|point| *point) {
        vector_sum += point - Point3::origin();
    }
    if let Some(index) = virtual_carriers.first() {
        carrier_points[*index] = Some(Point3::origin() - vector_sum);
    }

    tetrahedral_orientation_from_points([
        Point3::origin(),
        carrier_points[0]?,
        carrier_points[1]?,
        carrier_points[2]?,
        carrier_points[3]?,
    ])
}

/// Interpret a four-bond projection by its angular order, rather than by the
/// volume of an arbitrary tetrahedron made from the drawn bond lengths.
/// The marked bond is first. Following the CTfile drawing conventions used by
/// RDKit's atomChiralTypeFromBondDir (Release_2026_03_3), select a nondegenerate
/// pair of unmarked directions and account for the opposite fourth carrier.
fn four_coordinate_drawing_orientation(
    mut directions: [Vector3; 4],
) -> Option<TetrahedralOrientation> {
    const ZERO: f64 = 0.001;
    const VOLUME: f64 = 0.00174;
    if directions[1].cross(directions[2]).norm_squared() < 10.0 * ZERO
        && directions[1].cross(directions[0]).norm_squared() > 10.0 * ZERO
    {
        directions[1].z = -directions[0].z;
    }
    let key = |index: usize| {
        let side = if directions[0].cross(directions[index]).z < -ZERO {
            -1.0_f64
        } else {
            1.0
        };
        (side, side * directions[0].dot(directions[index]))
    };
    let mut order = [1, 2, 3];
    order.sort_by(|&a, &b| {
        let (side_a, dot_a) = key(a);
        let (side_b, dot_b) = key(b);
        side_b
            .total_cmp(&side_a)
            .then_with(|| dot_b.total_cmp(&dot_a))
            .then_with(|| b.cmp(&a))
    });
    let inversions = usize::from(order[0] > order[1])
        + usize::from(order[0] > order[2])
        + usize::from(order[1] > order[2]);
    let mut sign = if inversions % 2 == 0 { 1.0 } else { -1.0 };
    let [mut first, mut second, mut third] = order.map(|index| directions[index]);
    first.z = 0.0;
    second.z = 0.0;
    third.z = 0.0;
    let mut volume = first.cross(second).dot(directions[0]);
    let alternate = first.cross(third).dot(directions[0]);
    if volume.abs() < ZERO {
        if alternate.abs() < ZERO {
            return None;
        }
        volume = alternate;
        sign = -sign;
    } else if volume * alternate > 0.0
        && alternate.abs() > VOLUME
        && directions[order[0]].dot(directions[order[1]])
            < directions[order[0]].dot(directions[order[2]])
    {
        volume = alternate;
        sign = -sign;
    } else if volume.abs() < VOLUME && alternate.abs() > VOLUME {
        if volume * alternate < 0.0 {
            sign = -sign;
        }
        volume = alternate;
    }
    let volume = sign * volume;
    (volume.abs() > VOLUME).then_some(if volume > 0.0 {
        TetrahedralOrientation::Clockwise
    } else {
        TetrahedralOrientation::CounterClockwise
    })
}

/// The single bonds from an allene's or cumulene's end to its substituents,
/// with the substituents, for an end given with its chain neighbor.
fn allene_end_substituents<L: SlotLiveness>(
    molecule: &Graph<L>,
    (end, inner): (AtomId, AtomId),
) -> Vec<(BondId, AtomId)> {
    molecule
        .incident_bonds(end)
        .into_iter()
        .flatten()
        .filter(|(_, bond)| bond.order == BondOrder::Single)
        .map(|(id, bond)| (id, bond.other_atom(end)))
        .filter(|(_, atom)| *atom != inner)
        .collect()
}

/// Allene configurations from wedge, hash and wavy marks drawn from an end
/// of the chain to one of its substituents. In a flat drawing a wedge lifts
/// its substituent toward the viewer and the end's other substituent away,
/// while the far end's substituents stay in the plane; in a conformation the
/// coordinates decide. Redundant marks must agree, else a warning names the
/// allene and none is read. A wavy mark makes the configuration unknown.
fn assemble_allene_wedges<L: SlotLiveness>(
    molecule: &Graph<L>,
    geometry: Option<&dyn AtomPositionSource>,
    source_marks: &[SourceStereoBondMark],
    warnings: &mut Vec<NormalizationWarning>,
    used_marks: &mut Vec<BondId>,
) -> Vec<StereoElement> {
    let mut assembled = Vec::new();
    for (center, _) in molecule.atoms() {
        let Some(ends) = molecule.allene_chain_ends(center) else {
            continue;
        };
        let substituents = ends.map(|end| allene_end_substituents(molecule, end));
        let marks = source_marks_in_bond_order(source_marks)
            .into_iter()
            .filter(|mark| {
                matches!(
                    mark.kind,
                    SourceStereoBondMarkKind::WedgeUp
                        | SourceStereoBondMarkKind::WedgeDown
                        | SourceStereoBondMarkKind::WedgeEither
                ) && !used_marks.contains(&mark.bond)
            })
            .filter_map(|mark| {
                ends.iter()
                    .zip(&substituents)
                    .find_map(|(end, substituents)| {
                        let (_, marked) = substituents
                            .iter()
                            .find(|(bond, _)| mark.from == end.0 && *bond == mark.bond)?;
                        Some((mark, end.0, *marked))
                    })
            })
            .collect::<Vec<_>>();
        if marks.is_empty() {
            continue;
        }
        if has_allene_stereo(molecule, center) {
            used_marks.extend(marks.iter().map(|(mark, _, _)| mark.bond));
            continue;
        }
        let reference = |substituents: &[(BondId, AtomId)]| {
            (substituents.len() <= 2)
                .then(|| substituents.iter().map(|(_, atom)| *atom).min())
                .flatten()
        };
        let (Some(left_reference), Some(right_reference)) =
            (reference(&substituents[0]), reference(&substituents[1]))
        else {
            continue;
        };
        used_marks.extend(marks.iter().map(|(mark, _, _)| mark.bond));
        let mut stereo = AlleneStereo {
            center,
            left: ends[0].0,
            right: ends[1].0,
            left_carrier: StereoCarrier::Atom(left_reference),
            right_carrier: StereoCarrier::Atom(right_reference),
            orientation: None,
        };
        if !marks
            .iter()
            .any(|(mark, _, _)| mark.kind == SourceStereoBondMarkKind::WedgeEither)
        {
            let readings = marks
                .iter()
                .map(|(mark, end, marked)| {
                    allene_wedge_orientation(molecule, geometry, &stereo, *end, *marked, mark.kind)
                })
                .collect::<Option<Vec<_>>>();
            match readings {
                Some(readings) if readings.windows(2).all(|pair| pair[0] == pair[1]) => {
                    stereo.orientation = Some(readings[0]);
                }
                _ => {
                    warnings.push(NormalizationWarning::AmbiguousAlleneWedgeMarks {
                        center,
                        mark_count: marks.len(),
                    });
                    continue;
                }
            }
        }
        assembled.push(StereoElement::new(StereoElementKind::Allene(stereo)));
    }
    assembled
}

/// The handedness one wedge or hash from `end` to `marked` gives an allene.
/// A flat drawing, all its atoms at one z, is lifted out of the plane at the
/// marked end; other coordinates are read as they are.
fn allene_wedge_orientation<L: SlotLiveness>(
    molecule: &Graph<L>,
    geometry: Option<&dyn AtomPositionSource>,
    stereo: &AlleneStereo,
    end: AtomId,
    marked: AtomId,
    kind: SourceStereoBondMarkKind,
) -> Option<AxisOrientation> {
    let coordinates = geometry?;
    let toward_viewer = match kind {
        SourceStereoBondMarkKind::WedgeUp => 1.0,
        SourceStereoBondMarkKind::WedgeDown => -1.0,
        _ => return None,
    };
    let ends = molecule.allene_stereo_ends(stereo)?;
    let mut atoms = vec![stereo.left, stereo.right];
    for end in ends {
        atoms.extend(
            allene_end_substituents(molecule, end)
                .into_iter()
                .map(|(_, atom)| atom),
        );
    }
    let points = atoms
        .iter()
        .map(|atom| coordinates.position_value(*atom))
        .collect::<Option<Vec<_>>>()?;
    if points.iter().any(|point| point.z != points[0].z) {
        return allene_orientation_at(molecule, coordinates, stereo);
    }
    let end_point = coordinates.position_value(end)?;
    let inner = ends.iter().find(|(atom, _)| *atom == end)?.1;
    let mut lifted = BTreeMap::new();
    for (_, substituent) in allene_end_substituents(molecule, (end, inner)) {
        let mut point = coordinates.position_value(substituent)?;
        let length = (point - end_point).norm();
        let side = if substituent == marked { 1.0 } else { -1.0 };
        point.z += side * toward_viewer * length;
        lifted.insert(substituent, point);
    }
    allene_orientation_at(
        molecule,
        &LiftedPositions {
            base: coordinates,
            lifted,
        },
        stereo,
    )
}

/// Coordinates with some atoms moved.
struct LiftedPositions<'a> {
    base: &'a dyn AtomPositionSource,
    lifted: BTreeMap<AtomId, Point3>,
}

impl AtomPositionSource for LiftedPositions<'_> {
    fn position_value(&self, atom: AtomId) -> Option<Point3> {
        self.lifted
            .get(&atom)
            .copied()
            .or_else(|| self.base.position_value(atom))
    }
}

/// The focus a bond of a cumulated chain of at least two double bonds
/// belongs to: an odd cumulene's middle bond or an allene's middle atom,
/// each with the chain's ends and their chain neighbors.
enum CumuleneFocus {
    Odd(BondId, [(AtomId, AtomId); 2]),
    Allene(AtomId, [(AtomId, AtomId); 2]),
}

fn cumulene_focus<L: SlotLiveness>(molecule: &Graph<L>, bond: BondId) -> Option<CumuleneFocus> {
    let chain = molecule.cumulated_chain(bond)?;
    if chain.len() < 3 {
        return None;
    }
    let middle = chain.len() / 2;
    if chain.len() % 2 == 1 {
        let center = chain[middle];
        return Some(CumuleneFocus::Allene(
            center,
            molecule.allene_chain_ends(center)?,
        ));
    }
    let focus = molecule.bond_between(chain[middle - 1], chain[middle])?;
    Some(CumuleneFocus::Odd(
        focus,
        molecule.odd_cumulene_ends(focus)?,
    ))
}

/// The middle bonds of the odd cumulenes, with their ends.
fn odd_cumulenes<L: SlotLiveness>(molecule: &Graph<L>) -> Vec<(BondId, [(AtomId, AtomId); 2])> {
    molecule
        .bonds()
        .filter_map(|(bond, _)| Some((bond, molecule.odd_cumulene_ends(bond)?)))
        .collect()
}

fn assemble_atropisomeric_axes<L: SlotLiveness>(
    molecule: &Graph<L>,
    geometry: Option<&dyn AtomPositionSource>,
    ring_membership: &RingMembership,
    source_marks: &[SourceStereoBondMark],
    warnings: &mut Vec<NormalizationWarning>,
    used_marks: &mut Vec<BondId>,
    several_axes: &mut BTreeSet<BondId>,
) -> Vec<StereoElement> {
    let mut axis_elements = BTreeMap::<BondId, Vec<StereoElement>>::new();
    for mark in source_marks_in_bond_order(source_marks) {
        if used_marks.contains(&mark.bond)
            || !matches!(
                mark.kind,
                SourceStereoBondMarkKind::WedgeUp
                    | SourceStereoBondMarkKind::WedgeDown
                    | SourceStereoBondMarkKind::WedgeEither
            )
        {
            continue;
        }

        let candidates = atropisomeric_axis_candidates(molecule, geometry, ring_membership, mark);
        if candidates.len() > 1 {
            several_axes.insert(mark.bond);
        }
        if candidates.len() != 1 {
            continue;
        }
        let (axis, element) = candidates
            .into_iter()
            .next()
            .expect("one atrop axis candidate");
        used_marks.push(mark.bond);
        axis_elements.entry(axis).or_default().push(element);
    }
    axis_elements
        .into_iter()
        .filter_map(|(axis, elements)| {
            if let Some(unknown) = elements
                .iter()
                .find(|element| element.is_explicitly_unknown())
            {
                return Some(unknown.clone());
            }
            if elements.windows(2).all(|pair| pair[0] == pair[1]) {
                return elements.into_iter().next();
            }
            warnings.push(NormalizationWarning::ConflictingAtropisomericWedgeMarks {
                axis,
                mark_count: elements.len(),
            });
            None
        })
        .collect()
}

fn atropisomeric_axis_candidates<L: SlotLiveness>(
    molecule: &Graph<L>,
    geometry: Option<&dyn AtomPositionSource>,
    ring_membership: &RingMembership,
    mark: &SourceStereoBondMark,
) -> Vec<(BondId, StereoElement)> {
    let Some(marked_bond) = molecule.bond(mark.bond) else {
        return Vec::new();
    };
    let near = mark.from;
    let marked_carrier = marked_bond.other_atom(mark.from);
    let mut candidates = molecule
        .incident_bonds(near)
        .into_iter()
        .flatten()
        .filter_map(|(axis, bond)| {
            if axis == mark.bond {
                return None;
            }
            atropisomeric_axis_candidate(
                molecule,
                geometry,
                mark,
                (axis, bond),
                near,
                marked_carrier,
            )
            .map(|element| (axis, element))
        })
        .collect::<Vec<_>>();
    candidates.sort_by_key(|(axis, _)| *axis);
    let has_non_ring_axis = candidates
        .iter()
        .any(|(axis, _)| !ring_membership.bond_in_ring(*axis));
    candidates
        .into_iter()
        .filter(|(axis, _)| !has_non_ring_axis || !ring_membership.bond_in_ring(*axis))
        .collect()
}

fn atropisomeric_axis_candidate<L: SlotLiveness>(
    molecule: &Graph<L>,
    geometry: Option<&dyn AtomPositionSource>,
    mark: &SourceStereoBondMark,
    axis: (BondId, &Bond),
    near: AtomId,
    marked_carrier: AtomId,
) -> Option<StereoElement> {
    let (axis, axis_bond) = axis;
    if axis_bond.order != BondOrder::Single || has_axis_stereo(molecule, axis) {
        return None;
    }
    let other = axis_bond.other_atom(near);
    let is_trigonal = |atom| {
        atom_is_atropisomeric_sp2_endpoint(
            molecule,
            atom,
            molecule
                .atom(atom)
                .expect("live axis endpoint")
                .hydrogens
                .represented_count(),
        )
    };
    if !is_trigonal(near) || !is_trigonal(other) {
        return None;
    }
    let left = axis_bond.a();
    let right = axis_bond.b();
    let left_carriers = atom_axis_carriers(molecule, left, axis)?;
    let right_carriers = atom_axis_carriers(molecule, right, axis)?;
    let marked_endpoint_carriers = if near == left {
        &left_carriers
    } else {
        &right_carriers
    };
    if left_carriers.len() != 2
        || right_carriers.len() != 2
        || !marked_endpoint_carriers.contains(&marked_carrier)
    {
        return None;
    }
    let left_reference = left_carriers[0];
    let right_reference = right_carriers[0];
    let orientation = if mark.kind == SourceStereoBondMarkKind::WedgeEither {
        None
    } else {
        Some(axis_orientation_from_wedge(
            geometry,
            axis_bond,
            left_reference,
            right_reference,
            near,
            marked_carrier,
            mark.kind,
        )?)
    };
    Some(StereoElement::new(StereoElementKind::Axis(AxisStereo {
        axis,
        carriers: [
            StereoCarrier::Atom(left_reference),
            StereoCarrier::Atom(right_reference),
        ],
        orientation,
    })))
}

fn axis_orientation_from_wedge(
    geometry: Option<&dyn AtomPositionSource>,
    axis_bond: &Bond,
    left_reference: AtomId,
    right_reference: AtomId,
    marked_endpoint: AtomId,
    marked_carrier: AtomId,
    kind: SourceStereoBondMarkKind,
) -> Option<AxisOrientation> {
    let coordinates = geometry?;
    let (left, right) = axis_bond.endpoints();
    let left_point = coordinates.position_value(left)?;
    let right_point = coordinates.position_value(right)?;
    let mut left_reference_point = coordinates.position_value(left_reference)?;
    let mut right_reference_point = coordinates.position_value(right_reference)?;
    let marked_endpoint_point = coordinates.position_value(marked_endpoint)?;
    let marked_point = coordinates.position_value(marked_carrier)?;
    let coordinate_points = [
        left_point,
        right_point,
        left_reference_point,
        right_reference_point,
        marked_endpoint_point,
        marked_point,
    ];
    let axis = right_point - left_point;
    if coordinates_are_planar(&coordinate_points) {
        let z_sign = match kind {
            SourceStereoBondMarkKind::WedgeUp => 1.0,
            SourceStereoBondMarkKind::WedgeDown => -1.0,
            _ => return None,
        };
        let marked_side = planar_cross(axis, marked_point - marked_endpoint_point);
        if marked_side.abs() <= COORDINATE_EPSILON {
            return None;
        }
        left_reference_point.z += axis_reference_z_offset(
            axis,
            left_point,
            left_reference_point,
            left == marked_endpoint,
            marked_side,
            z_sign,
        )?;
        right_reference_point.z += axis_reference_z_offset(
            axis,
            right_point,
            right_reference_point,
            right == marked_endpoint,
            marked_side,
            z_sign,
        )?;
    }

    let left_vector = left_reference_point - left_point;
    let right_vector = right_reference_point - right_point;
    let handedness = axis.dot(left_vector.cross(right_vector));
    if handedness.abs() <= COORDINATE_EPSILON {
        return None;
    }
    Some(if handedness > 0.0 {
        AxisOrientation::Clockwise
    } else {
        AxisOrientation::CounterClockwise
    })
}

fn axis_reference_z_offset(
    axis: Vector3,
    endpoint_point: Point3,
    reference_point: Point3,
    same_endpoint_as_mark: bool,
    marked_side: f64,
    marked_z: f64,
) -> Option<f64> {
    let side = planar_cross(axis, reference_point - endpoint_point);
    if side.abs() <= COORDINATE_EPSILON {
        return None;
    }
    let side_factor = if side.signum() == marked_side.signum() {
        1.0
    } else {
        -1.0
    };
    let endpoint_factor = if same_endpoint_as_mark { 1.0 } else { -1.0 };
    Some(marked_z * side_factor * endpoint_factor)
}

fn assemble_directional_double_bonds<L: SlotLiveness>(
    molecule: &Graph<L>,
    source_marks: &[SourceStereoBondMark],
    issues: &mut Vec<SourceStereoNormalizationIssue>,
    used_marks: &mut Vec<BondId>,
) -> Vec<StereoElement> {
    let mut assembled = Vec::new();
    for (bond_id, bond) in molecule.bonds() {
        if !double_bond_geometry_is_supported(molecule, bond_id, bond) {
            continue;
        }
        let left = bond.a();
        let right = bond.b();
        let left_marks = directional_marks_for_endpoint(molecule, source_marks, left, bond_id);
        let right_marks = directional_marks_for_endpoint(molecule, source_marks, right, bond_id);
        if has_double_bond_stereo(molecule, bond_id) {
            used_marks.extend(left_marks.iter().map(|mark| mark.bond));
            used_marks.extend(right_marks.iter().map(|mark| mark.bond));
            continue;
        }
        let Some(left_mark) =
            select_directional_mark(molecule, left, right, bond_id, &left_marks, issues)
        else {
            continue;
        };
        let Some(right_mark) =
            select_directional_mark(molecule, right, left, bond_id, &right_marks, issues)
        else {
            continue;
        };
        let orientation = if left_mark.direction == right_mark.direction {
            DoubleBondOrientation::Together
        } else {
            DoubleBondOrientation::Opposite
        };
        used_marks.extend(left_marks.iter().map(|mark| mark.bond));
        used_marks.extend(right_marks.iter().map(|mark| mark.bond));
        assembled.push(StereoElement::new(StereoElementKind::DoubleBond(
            DoubleBondStereo {
                bond: bond_id,
                left,
                right,
                left_carrier: StereoCarrier::Atom(left_mark.carrier),
                right_carrier: StereoCarrier::Atom(right_mark.carrier),
                orientation: Some(orientation),
            },
        )));
    }
    // Marks at the ends of an odd cumulene pair as they do across a double
    // bond: the chain is straight, so its ends' substituents lie in one
    // plane, cis or trans.
    for (middle, [(left, left_inner), (right, right_inner)]) in odd_cumulenes(molecule) {
        let (Some(left_bond), Some(right_bond)) = (
            molecule.bond_between(left, left_inner),
            molecule.bond_between(right, right_inner),
        ) else {
            continue;
        };
        let left_marks = directional_marks_for_endpoint(molecule, source_marks, left, left_bond);
        let right_marks = directional_marks_for_endpoint(molecule, source_marks, right, right_bond);
        if has_double_bond_stereo(molecule, middle) {
            used_marks.extend(left_marks.iter().map(|mark| mark.bond));
            used_marks.extend(right_marks.iter().map(|mark| mark.bond));
            continue;
        }
        let Some(left_mark) =
            select_directional_mark(molecule, left, right, left_bond, &left_marks, issues)
        else {
            continue;
        };
        let Some(right_mark) =
            select_directional_mark(molecule, right, left, right_bond, &right_marks, issues)
        else {
            continue;
        };
        let orientation = if left_mark.direction == right_mark.direction {
            DoubleBondOrientation::Together
        } else {
            DoubleBondOrientation::Opposite
        };
        used_marks.extend(left_marks.iter().map(|mark| mark.bond));
        used_marks.extend(right_marks.iter().map(|mark| mark.bond));
        assembled.push(StereoElement::new(StereoElementKind::DoubleBond(
            DoubleBondStereo {
                bond: middle,
                left,
                right,
                left_carrier: StereoCarrier::Atom(left_mark.carrier),
                right_carrier: StereoCarrier::Atom(right_mark.carrier),
                orientation: Some(orientation),
            },
        )));
    }
    assembled
}

fn assemble_unknown_double_bonds<L: SlotLiveness>(
    molecule: &Graph<L>,
    source_marks: &[SourceStereoBondMark],
    used_marks: &mut Vec<BondId>,
) -> Vec<StereoElement> {
    let mut assembled = Vec::new();
    let mut cumulenes = BTreeSet::new();
    for mark in source_marks_in_bond_order(source_marks) {
        if mark.kind != SourceStereoBondMarkKind::DoubleBondEither {
            continue;
        }
        let Some(bond) = molecule.bond(mark.bond) else {
            continue;
        };
        if bond.order != BondOrder::Double {
            continue;
        }
        // A crossed bond anywhere in a cumulated chain leaves the chain's
        // configuration unknown.
        if let Some(focus) = cumulene_focus(molecule, mark.bond) {
            let (ends, asserted, key) = match focus {
                CumuleneFocus::Odd(middle, ends) => {
                    (ends, has_double_bond_stereo(molecule, middle), ends[0].0)
                }
                CumuleneFocus::Allene(center, ends) => {
                    (ends, has_allene_stereo(molecule, center), ends[0].0)
                }
            };
            if asserted || !cumulenes.insert(key) {
                used_marks.push(mark.bond);
                continue;
            }
            let carrier = |(end, inner): (AtomId, AtomId)| {
                let bond = molecule.bond_between(end, inner)?;
                source_double_bond_endpoint_carriers(molecule, end, inner, bond)
                    .into_iter()
                    .next()
            };
            let (Some(left_carrier), Some(right_carrier)) = (carrier(ends[0]), carrier(ends[1]))
            else {
                continue;
            };
            used_marks.push(mark.bond);
            let (left, right) = (ends[0].0, ends[1].0);
            assembled.push(StereoElement::new(match focus {
                CumuleneFocus::Odd(middle, _) => StereoElementKind::DoubleBond(DoubleBondStereo {
                    bond: middle,
                    left,
                    right,
                    left_carrier,
                    right_carrier,
                    orientation: None,
                }),
                CumuleneFocus::Allene(center, _) => StereoElementKind::Allene(AlleneStereo {
                    center,
                    left,
                    right,
                    left_carrier,
                    right_carrier,
                    orientation: None,
                }),
            }));
            continue;
        }
        if has_double_bond_stereo(molecule, mark.bond) {
            used_marks.push(mark.bond);
            continue;
        }

        let left = bond.a();
        let right = bond.b();
        let Some(left_carrier) =
            source_double_bond_endpoint_carriers(molecule, left, right, mark.bond)
                .into_iter()
                .next()
        else {
            continue;
        };
        let Some(right_carrier) =
            source_double_bond_endpoint_carriers(molecule, right, left, mark.bond)
                .into_iter()
                .next()
        else {
            continue;
        };

        used_marks.push(mark.bond);
        assembled.push(StereoElement::new(StereoElementKind::DoubleBond(
            DoubleBondStereo {
                bond: mark.bond,
                left,
                right,
                left_carrier,
                right_carrier,
                orientation: None,
            },
        )));
    }
    assembled
}

fn assemble_molfile_double_bonds<L: SlotLiveness>(
    molecule: &Graph<L>,
    geometry: Option<&dyn AtomPositionSource>,
    marks: &[SourceStereoBondMark],
    used_marks: &mut Vec<BondId>,
) -> Vec<StereoElement> {
    let mut elements = Vec::new();
    let crossed = marks
        .iter()
        .filter(|mark| mark.kind == SourceStereoBondMarkKind::DoubleBondEither)
        .map(|mark| mark.bond)
        .collect::<BTreeSet<_>>();
    let wavy = marks
        .iter()
        .filter(|mark| mark.kind == SourceStereoBondMarkKind::WedgeEither)
        .collect::<Vec<_>>();
    for mark in marks
        .iter()
        .filter(|mark| mark.kind == SourceStereoBondMarkKind::MolfileDoubleBondGeometry)
    {
        used_marks.push(mark.bond);
        let Some(bond) = molecule.bond(mark.bond) else {
            continue;
        };
        if !double_bond_geometry_is_supported(molecule, mark.bond, bond)
            || has_double_bond_stereo(molecule, mark.bond)
        {
            continue;
        }
        // An odd cumulene's drawing sets its configuration as a double
        // bond's does, read across the chain from end to end.
        let (ends, chain) = match molecule.odd_cumulene_ends(mark.bond) {
            Some(ends) => (
                ends,
                molecule.cumulated_chain(mark.bond).unwrap_or_default(),
            ),
            None => (
                [(bond.a(), bond.b()), (bond.b(), bond.a())],
                vec![bond.a(), bond.b()],
            ),
        };
        if chain.windows(2).any(|pair| {
            molecule
                .bond_between(pair[0], pair[1])
                .is_some_and(|bond| crossed.contains(&bond))
        }) {
            continue;
        }
        let [(left, _), (right, _)] = ends;
        let explicit_carrier = |(endpoint, inner): (AtomId, AtomId)| {
            let focus = molecule.bond_between(endpoint, inner)?;
            let neighbors = molecule
                .incident_bonds(endpoint)?
                .filter(|(id, _)| *id != focus)
                .collect::<Vec<_>>();
            if neighbors.len() > 2
                || neighbors
                    .iter()
                    .any(|(_, bond)| bond.order != BondOrder::Single)
            {
                return None;
            }
            source_double_bond_endpoint_carriers(molecule, endpoint, inner, focus)
                .into_iter()
                .find_map(|carrier| match carrier {
                    StereoCarrier::Atom(atom) => Some(atom),
                    _ => None,
                })
        };
        let (Some(left_carrier), Some(right_carrier)) =
            (explicit_carrier(ends[0]), explicit_carrier(ends[1]))
        else {
            continue;
        };
        let unknown_marks = wavy
            .iter()
            .filter(|other| {
                molecule.bond(other.bond).is_some_and(|bond| {
                    [bond.a(), bond.b()]
                        .iter()
                        .any(|atom| *atom == left || *atom == right)
                })
            })
            .collect::<Vec<_>>();
        let orientation = if unknown_marks.is_empty() {
            // Every pair of substituents across the bond must agree.
            let Some(orientation) = geometry.and_then(|geometry| {
                crate::algorithms::double_bond_orientation_at(
                    molecule,
                    geometry,
                    &DoubleBondStereo {
                        bond: mark.bond,
                        left,
                        right,
                        left_carrier: StereoCarrier::Atom(left_carrier),
                        right_carrier: StereoCarrier::Atom(right_carrier),
                        orientation: None,
                    },
                )
            }) else {
                continue;
            };
            Some(orientation)
        } else {
            used_marks.extend(unknown_marks.into_iter().map(|mark| mark.bond));
            None
        };
        elements.push(StereoElement::new(StereoElementKind::DoubleBond(
            DoubleBondStereo {
                bond: mark.bond,
                left,
                right,
                left_carrier: StereoCarrier::Atom(left_carrier),
                right_carrier: StereoCarrier::Atom(right_carrier),
                orientation,
            },
        )));
    }
    elements
}

fn source_double_bond_endpoint_carriers<L: SlotLiveness>(
    molecule: &Graph<L>,
    endpoint: AtomId,
    other_endpoint: AtomId,
    focus_bond: BondId,
) -> Vec<StereoCarrier> {
    let mut carriers = Vec::new();
    if let Some(incident) = molecule.incident_bonds(endpoint) {
        for (bond_id, bond) in incident {
            if bond_id == focus_bond || bond.order != BondOrder::Single {
                continue;
            }
            let other = bond.other_atom(endpoint);
            if other != other_endpoint {
                carriers.push(StereoCarrier::Atom(other));
            }
        }
    }
    carriers.sort_by_key(|carrier| carrier.canonical_order_key());
    // A virtual endpoint carrier is accepted only when the represented atom
    // explicitly declares exactly one hydrogen.
    if molecule
        .atom(endpoint)
        .is_some_and(|atom| atom.hydrogens.represented_count() == 1)
    {
        carriers.push(StereoCarrier::ImplicitHydrogen);
    }
    carriers
}

fn select_directional_mark<L: SlotLiveness>(
    molecule: &Graph<L>,
    endpoint: AtomId,
    other_endpoint: AtomId,
    focus_bond: BondId,
    marks: &[EndpointMark],
    issues: &mut Vec<SourceStereoNormalizationIssue>,
) -> Option<EndpointMark> {
    match marks {
        [] => None,
        [mark] => Some(*mark),
        [first, second]
            if redundant_endpoint_directional_marks(
                molecule,
                endpoint,
                other_endpoint,
                focus_bond,
                first,
                second,
            ) =>
        {
            Some(*first)
        }
        _ => {
            issues.push(
                SourceStereoNormalizationIssue::AmbiguousDirectionalBondMarks {
                    double_bond: focus_bond,
                    endpoint,
                    mark_count: marks.len(),
                },
            );
            None
        }
    }
}

fn redundant_endpoint_directional_marks<L: SlotLiveness>(
    molecule: &Graph<L>,
    endpoint: AtomId,
    other_endpoint: AtomId,
    focus_bond: BondId,
    first: &EndpointMark,
    second: &EndpointMark,
) -> bool {
    if first.direction == second.direction {
        return false;
    }
    let mut marked_carriers = [first.carrier, second.carrier];
    marked_carriers.sort_unstable();
    let mut atom_carriers =
        source_double_bond_endpoint_carriers(molecule, endpoint, other_endpoint, focus_bond)
            .into_iter()
            .filter_map(|carrier| match carrier {
                StereoCarrier::Atom(atom) => Some(atom),
                StereoCarrier::ImplicitHydrogen | StereoCarrier::ImplicitLonePair => None,
            })
            .collect::<Vec<_>>();
    atom_carriers.sort_unstable();
    marked_carriers.as_slice() == atom_carriers.as_slice()
}

/// Drops, with a warning, a directional mark without a partner across a
/// double bond, a wedge that marks no stereo center or axis, as RDKit
/// ignores them, and a wedge that marks stereo kekule cannot represent;
/// other unassembled marks are errors. `several_axes` names the wedges next
/// to more than one candidate axis.
fn report_unassembled_source_marks<L: SlotLiveness>(
    molecule: &Graph<L>,
    source_marks: &[SourceStereoBondMark],
    used_marks: &[BondId],
    several_axes: &BTreeSet<BondId>,
    issues: &mut Vec<SourceStereoNormalizationIssue>,
    warnings: &mut Vec<NormalizationWarning>,
) {
    for mark in source_marks_in_bond_order(source_marks) {
        match mark.kind {
            SourceStereoBondMarkKind::DirectionalUp | SourceStereoBondMarkKind::DirectionalDown => {
                if !used_marks.contains(&mark.bond) {
                    warnings.push(NormalizationWarning::UnpairedDirectionalBondMark {
                        bond: mark.bond,
                    });
                }
            }
            SourceStereoBondMarkKind::WedgeUp
            | SourceStereoBondMarkKind::WedgeDown
            | SourceStereoBondMarkKind::WedgeEither => {
                if !used_marks.contains(&mark.bond) {
                    warnings.push(
                        match unrepresentable_wedge_stereo(molecule, mark, several_axes) {
                            Some(reason) => NormalizationWarning::UnrepresentableWedgeStereo {
                                atom: mark.from,
                                bond: mark.bond,
                                reason,
                            },
                            None => NormalizationWarning::StrayWedge { bond: mark.bond },
                        },
                    );
                }
            }
            SourceStereoBondMarkKind::DoubleBondEither
            | SourceStereoBondMarkKind::MolfileDoubleBondGeometry => {
                if !used_marks.contains(&mark.bond) {
                    issues.push(SourceStereoNormalizationIssue::UnsupportedSourceBondMark {
                        bond: mark.bond,
                        kind: mark.kind,
                    });
                }
            }
        }
    }
}

/// Why the stereo an unassembled wedge marks cannot be represented, or
/// `None` when its atom cannot be stereogenic.
fn unrepresentable_wedge_stereo<L: SlotLiveness>(
    molecule: &Graph<L>,
    mark: &SourceStereoBondMark,
    several_axes: &BTreeSet<BondId>,
) -> Option<UnrepresentableStereoReason> {
    if several_axes.contains(&mark.bond) {
        return Some(UnrepresentableStereoReason::SeveralCandidateAxes);
    }
    let atom = molecule.atom(mark.from)?;
    let mut neighbors = usize::from(atom.hydrogens.represented_count());
    for (_, bond) in molecule.incident_bonds(mark.from)? {
        if matches!(bond.order, BondOrder::Zero | BondOrder::Dative) {
            return Some(UnrepresentableStereoReason::ZeroOrDativeBond);
        }
        neighbors += 1;
    }
    (neighbors > 4).then_some(UnrepresentableStereoReason::MoreThanFourNeighbors)
}

#[derive(Clone, Copy)]
struct EndpointMark {
    bond: BondId,
    carrier: AtomId,
    direction: SourceStereoBondMarkKind,
}

fn directional_marks_for_endpoint<L: SlotLiveness>(
    molecule: &Graph<L>,
    source_marks: &[SourceStereoBondMark],
    endpoint: AtomId,
    focus_bond: BondId,
) -> Vec<EndpointMark> {
    let mut marks = Vec::new();
    let Some(incident) = molecule.incident_bonds(endpoint) else {
        return marks;
    };
    for (bond_id, bond) in incident {
        if bond_id == focus_bond || bond.order != BondOrder::Single {
            continue;
        }
        let Some(mark) = source_marks.iter().find(|mark| mark.bond == bond_id) else {
            continue;
        };
        if matches!(
            mark.kind,
            SourceStereoBondMarkKind::DirectionalUp | SourceStereoBondMarkKind::DirectionalDown
        ) {
            marks.push(EndpointMark {
                bond: bond_id,
                carrier: bond.other_atom(endpoint),
                direction: directional_mark_at_endpoint(mark.kind, mark.from, endpoint),
            });
        }
    }
    marks.sort_by_key(|mark| (mark.bond, mark.carrier));
    marks
}

fn directional_mark_at_endpoint(
    kind: SourceStereoBondMarkKind,
    from: AtomId,
    endpoint: AtomId,
) -> SourceStereoBondMarkKind {
    if from == endpoint {
        kind
    } else {
        invert_directional_mark(kind)
    }
}

fn invert_directional_mark(kind: SourceStereoBondMarkKind) -> SourceStereoBondMarkKind {
    match kind {
        SourceStereoBondMarkKind::DirectionalUp => SourceStereoBondMarkKind::DirectionalDown,
        SourceStereoBondMarkKind::DirectionalDown => SourceStereoBondMarkKind::DirectionalUp,
        _ => kind,
    }
}

fn source_marks_in_bond_order(source_marks: &[SourceStereoBondMark]) -> Vec<&SourceStereoBondMark> {
    let mut marks = source_marks.iter().collect::<Vec<_>>();
    marks.sort_by_key(|mark| mark.bond);
    marks
}

fn planar_cross(a: Vector3, b: Vector3) -> f64 {
    a.x * b.y - a.y * b.x
}

const COORDINATE_EPSILON: f64 = 1.0e-8;

#[cfg(test)]
mod tests;
