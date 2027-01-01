//! Stereo projected into Molfile bond marks: each candidate mark is checked
//! by decoding it as the reader does.
use std::collections::{BTreeMap, BTreeSet};

use crate::formats::write_policy::MOLFILE_WRITE;
use kekule_chem::stereo::marks::AtomPositionSource;
use kekule_chem::{
    normalization::normalize_source_stereo,
    stereo::marks::{
        allene_end_substituents, keeps_source_stereo, molfile_double_bond_geometry_marks, BondMark,
        BondMarkKind,
    },
};
use kekule_core::diagnostics::FormatError;
use kekule_core::math::Point3;
use kekule_core::topology::{AtomIndex, BondIndex, Topology, TopologyEditor};
use kekule_core::{
    molecule::BondOrder,
    stereo::{has_double_bond_stereo, StereoElement, StereoElementKind},
};

/// A Molfile bond mark and the atom the bond is written from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct MolfileStereoBondProjection {
    pub(super) from: AtomIndex,
    pub(super) kind: BondMarkKind,
}

/// The Molfile bond marks that state the stereo of `molecule`, by bond.
/// Each candidate is checked by decoding it as the reader does and keeping
/// what the reader keeps ([`keeps_source_stereo`]).
pub(super) fn project_molfile_stereo_bond_marks(
    molecule: &Topology,
    geometry: Option<&dyn AtomPositionSource>,
    coordinate_double_bonds: Option<&BTreeSet<BondIndex>>,
) -> Result<BTreeMap<BondIndex, MolfileStereoBondProjection>, FormatError> {
    let keeps = |element: &StereoElement| keeps_source_stereo(element, coordinate_double_bonds);
    if molecule.stereo_elements().next().is_none() && geometry.is_none() {
        return Ok(BTreeMap::new());
    }
    let mut projected = BTreeMap::new();
    let mut added_unknown = BTreeSet::new();
    let mut staged = molecule.edit();
    // A Molfile states no hydrogen count, so a reader infers the fourth
    // substituent of a three-connected center from its valence. Planning
    // fixes those hydrogens as the reader does, or a center whose hydrogens
    // the source leaves inferred would carry no stereo when read back.
    crate::molfile::interpret::materialize_molfile_stereo_hydrogens(
        &mut staged,
        molecule
            .stereo_elements()
            .filter_map(|(_, element)| match &element.kind {
                StereoElementKind::Tetrahedral(stereo) => Some(stereo.center),
                _ => None,
            })
            .collect::<Vec<_>>(),
    );
    // Decoding only adds stereo elements, so one draft serves every attempt
    // with its stereo cleared.
    let decode_with = |staged: &mut TopologyEditor,
                       geometry: Option<&dyn AtomPositionSource>,
                       marks: &[BondMark]| {
        staged.clear_stereo();
        normalize_source_stereo(staged, geometry, marks)
    };
    let decode =
        |staged: &mut TopologyEditor, marks: &[BondMark]| decode_with(staged, geometry, marks);
    // A reader that drops z sees a 3D file as a drawing: the xy projection
    // and its wedges must give the same configuration as the coordinates.
    let drawing = geometry.map(XyProjection);
    let drawing = drawing
        .as_ref()
        .map(|drawing| drawing as &dyn AtomPositionSource);
    let decodes_to = |staged: &mut TopologyEditor,
                      geometry: Option<&dyn AtomPositionSource>,
                      marks: &[BondMark],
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
        let marks = molfile_double_bond_geometry_marks(molecule, &[]);
        decode(&mut staged, &marks).map_err(|error| {
            MOLFILE_WRITE
                .unsupported("The stereo cannot be read back from the written coordinates.")
                .with_source(error)
        })?;
        for (_, element) in staged
            .stereo_elements()
            .filter(|(_, element)| keeps(element))
        {
            if let StereoElementKind::DoubleBond(stereo) = &element.kind
                && !has_double_bond_stereo(molecule, stereo.bond)
            {
                // A drawn alkene specifies E/Z in Molfile, so one without
                // stereo is written as explicitly unknown.
                projected.insert(
                    stereo.bond,
                    MolfileStereoBondProjection {
                        from: bond_start(molecule, stereo.bond)?,
                        kind: BondMarkKind::DoubleBondEither,
                    },
                );
                added_unknown.insert(stereo.bond);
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
            let source_marks = [BondMark {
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
                kekule_chem::stereo::cleanup::coordinates_contradict(
                    molecule,
                    geometry,
                    &target.kind,
                )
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
        .map(|(bond, projection)| BondMark {
            bond: *bond,
            from: projection.from,
            kind: projection.kind,
        })
        .collect::<Vec<_>>();
    source_marks.extend(molfile_double_bond_geometry_marks(molecule, &source_marks));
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
fn bond_start(molecule: &Topology, bond: BondIndex) -> Result<AtomIndex, FormatError> {
    Ok(molecule.require_bond(bond).map_err(inconsistent)?.a())
}

/// The write failure of a molecule whose bonds and atoms disagree.
fn inconsistent(error: impl std::error::Error + Send + Sync + 'static) -> FormatError {
    MOLFILE_WRITE
        .invalid_structure("The molecule is inconsistent.")
        .with_source(error)
}

/// Coordinates seen as a drawing: the xy projection, z dropped.
struct XyProjection<'a>(&'a dyn AtomPositionSource);

impl AtomPositionSource for XyProjection<'_> {
    fn position_value(&self, atom: AtomIndex) -> Option<Point3> {
        self.0
            .position_value(atom)
            .map(|point| Point3::new(point.x, point.y, 0.0))
    }
}

/// Whether a wedge (toward the viewer) or hash (away) agrees with the z
/// of the marked bond's far atom relative to the mark's narrow end.
fn wedge_points_along_z(
    molecule: &Topology,
    geometry: &dyn AtomPositionSource,
    bond: BondIndex,
    projection: &MolfileStereoBondProjection,
) -> bool {
    let Some(far) = molecule.bond(bond).map(|bond| {
        bond.other_atom(projection.from)
            .expect("the bond joins the atom")
    }) else {
        return false;
    };
    let (Some(narrow), Some(far)) = (
        geometry.position_value(projection.from),
        geometry.position_value(far),
    ) else {
        return false;
    };
    match projection.kind {
        BondMarkKind::WedgeUp => far.z > narrow.z,
        BondMarkKind::WedgeDown => far.z < narrow.z,
        _ => false,
    }
}

/// The wedge marks that can state a configuration: a wedge or a hash when it
/// is specified, a wavy mark when it is unknown.
fn wedge_kinds(specified: bool) -> &'static [BondMarkKind] {
    if specified {
        &[BondMarkKind::WedgeUp, BondMarkKind::WedgeDown]
    } else {
        &[BondMarkKind::WedgeEither]
    }
}

/// The marks that could state `element`, each on a bond.
fn molfile_projection_candidates(
    molecule: &Topology,
    element: &StereoElement,
) -> Result<Vec<(BondIndex, MolfileStereoBondProjection)>, FormatError> {
    match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => {
            let kinds = wedge_kinds(stereo.orientation.is_some());
            Ok(molecule
                .require_incident_bonds(stereo.center)
                .map_err(inconsistent)?
                .filter(|(_, bond)| bond.order() == BondOrder::Single)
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
            let kinds = wedge_kinds(true);
            let axis = molecule.require_bond(stereo.axis).map_err(inconsistent)?;
            Ok([axis.a(), axis.b()]
                .into_iter()
                .flat_map(|endpoint| {
                    molecule
                        .incident_bonds(endpoint)
                        .into_iter()
                        .flatten()
                        .map(move |(bond, value)| (endpoint, bond, value))
                })
                .filter(|(_, bond, value)| {
                    *bond != stereo.axis && value.order() == BondOrder::Single
                })
                .flat_map(|(from, bond, _)| {
                    kinds
                        .iter()
                        .copied()
                        .map(move |kind| (bond, MolfileStereoBondProjection { from, kind }))
                })
                .collect())
        }
        StereoElementKind::Allene(stereo) => {
            let kinds = wedge_kinds(stereo.orientation.is_some());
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
                Some(_) => BondMarkKind::MolfileDoubleBondGeometry,
                None => BondMarkKind::DoubleBondEither,
            };
            Ok(vec![(
                stereo.bond,
                MolfileStereoBondProjection { from, kind },
            )])
        }
    }
}
