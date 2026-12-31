//! Reads Chemical Component Dictionary entries from CIF data blocks.

use std::collections::BTreeSet;

use kekule_core::diagnostics::{DiagnosticKind, FormatError, SourceLocation};
use kekule_core::math::Point3;
use kekule_core::stereo::StereoDescriptor;

use super::element_symbol::parse_structure_element_symbol;
use super::{
    component_error, Component, ComponentAtom, ComponentBond, ComponentBondOrder,
    ComponentCoordinates,
};
use crate::mmcif::cif::{MmcifBlock, MmcifCategory, MmcifValue};

/// The coordinate columns of each set, `x`, `y`, and `z`.
const COORDINATE_TAGS: [(ComponentCoordinates, [&str; 3]); 2] = [
    (
        ComponentCoordinates::Ideal,
        [
            "_chem_comp_atom.pdbx_model_Cartn_x_ideal",
            "_chem_comp_atom.pdbx_model_Cartn_y_ideal",
            "_chem_comp_atom.pdbx_model_Cartn_z_ideal",
        ],
    ),
    (
        ComponentCoordinates::Model,
        [
            "_chem_comp_atom.model_Cartn_x",
            "_chem_comp_atom.model_Cartn_y",
            "_chem_comp_atom.model_Cartn_z",
        ],
    ),
];

pub(super) fn component_from_block(block: &MmcifBlock) -> Result<Component, FormatError> {
    let scalar = |tag: &str| block.item(tag).and_then(|value| value.optional_text());
    let id = scalar("_chem_comp.id").unwrap_or(block.name()).to_owned();
    let error = |kind, value: Option<MmcifValue<'_>>, message: String| {
        component_error(kind, value.map(|value| value.location()), message)
    };

    // A set the dictionary flags as missing is not read.
    let flagged_missing = |set| {
        flag(scalar(match set {
            ComponentCoordinates::Ideal => "_chem_comp.pdbx_ideal_coordinates_missing_flag",
            ComponentCoordinates::Model => "_chem_comp.pdbx_model_coordinates_missing_flag",
        }))
    };

    let atoms_table = category(block, "_chem_comp_atom", &id)?.ok_or_else(|| {
        component_error(
            DiagnosticKind::Syntax,
            None,
            format!("Component {id:?} has no _chem_comp_atom category."),
        )
    })?;
    let mut atoms = Vec::with_capacity(atoms_table.row_count());
    let mut names = BTreeSet::new();
    for row in 0..atoms_table.row_count() {
        let field = |tag: &str| atoms_table.value(row, tag);
        let text = |tag: &str| field(tag).and_then(|value| value.optional_text());
        let required = |tag: &str| {
            text(tag).ok_or_else(|| {
                component_error(
                    DiagnosticKind::Syntax,
                    atoms_table.row_line(row).map(SourceLocation::at_line),
                    format!("An atom row of component {id:?} lacks {tag}."),
                )
            })
        };
        check_component(&id, field("_chem_comp_atom.comp_id"))?;
        let name = required("_chem_comp_atom.atom_id")?;
        if !names.insert(name.to_owned()) {
            return Err(error(
                DiagnosticKind::Inconsistent,
                field("_chem_comp_atom.atom_id"),
                format!("Component {id:?} repeats atom {name:?}."),
            ));
        }
        let symbol = required("_chem_comp_atom.type_symbol")?;
        let (element, isotope) = parse_structure_element_symbol(symbol).ok_or_else(|| {
            error(
                DiagnosticKind::InvalidValue,
                field("_chem_comp_atom.type_symbol"),
                format!("Atom {name:?} of component {id:?} has unknown element {symbol:?}."),
            )
        })?;
        let formal_charge = text("_chem_comp_atom.charge")
            .map(|charge| {
                charge.parse::<i8>().map_err(|_| {
                    error(
                        DiagnosticKind::InvalidValue,
                        field("_chem_comp_atom.charge"),
                        format!("Atom {name:?} of component {id:?} has invalid charge {charge:?}."),
                    )
                })
            })
            .transpose()?;
        let alternate_name = text("_chem_comp_atom.alt_atom_id")
            .filter(|alternate| *alternate != name)
            .map(str::to_owned);
        let mut positions = [None; 2];
        for (position, (set, tags)) in positions.iter_mut().zip(COORDINATE_TAGS) {
            if !flagged_missing(set) {
                *position = point(&id, name, tags.map(field))?;
            }
        }
        let stereo = text("_chem_comp_atom.pdbx_stereo_config")
            .map(|config| match config {
                "R" => Ok(Some(StereoDescriptor::R)),
                "S" => Ok(Some(StereoDescriptor::S)),
                "N" => Ok(None),
                _ => Err(error(
                    DiagnosticKind::InvalidValue,
                    field("_chem_comp_atom.pdbx_stereo_config"),
                    format!(
                        "Atom {name:?} of component {id:?} has unknown stereo configuration {config:?}."
                    ),
                )),
            })
            .transpose()?
            .flatten();
        atoms.push(ComponentAtom {
            name: name.to_owned(),
            alternate_name,
            element,
            isotope,
            formal_charge,
            aromatic: flag(text("_chem_comp_atom.pdbx_aromatic_flag")),
            leaving: flag(text("_chem_comp_atom.pdbx_leaving_atom_flag")),
            stereo,
            positions,
        });
    }

    let mut bonds = Vec::new();
    let mut pairs = BTreeSet::new();
    if let Some(table) = category(block, "_chem_comp_bond", &id)? {
        for row in 0..table.row_count() {
            let field = |tag: &str| table.value(row, tag);
            let text = |tag: &str| field(tag).and_then(|value| value.optional_text());
            check_component(&id, field("_chem_comp_bond.comp_id"))?;
            let mut endpoints = [0usize; 2];
            for (endpoint, tag) in endpoints
                .iter_mut()
                .zip(["_chem_comp_bond.atom_id_1", "_chem_comp_bond.atom_id_2"])
            {
                let name = text(tag).ok_or_else(|| {
                    component_error(
                        DiagnosticKind::Syntax,
                        table.row_line(row).map(SourceLocation::at_line),
                        format!("A bond row of component {id:?} lacks {tag}."),
                    )
                })?;
                *endpoint = atoms
                    .iter()
                    .position(|atom| atom.name == name)
                    .ok_or_else(|| {
                        error(
                            DiagnosticKind::InvalidReference,
                            field(tag),
                            format!("A bond of component {id:?} names unknown atom {name:?}."),
                        )
                    })?;
            }
            let [a, b] = endpoints;
            if a == b || !pairs.insert((a.min(b), a.max(b))) {
                return Err(error(
                    DiagnosticKind::Inconsistent,
                    field("_chem_comp_bond.atom_id_1"),
                    if a == b {
                        format!("Component {id:?} bonds atom {:?} to itself.", atoms[a].name)
                    } else {
                        format!(
                            "Component {id:?} repeats the bond between atoms {:?} and {:?}.",
                            atoms[a].name, atoms[b].name
                        )
                    },
                ));
            }
            let order = match text("_chem_comp_bond.value_order")
                .map(str::to_ascii_uppercase)
                .as_deref()
            {
                None | Some("SING") => ComponentBondOrder::Single,
                Some("DOUB") => ComponentBondOrder::Double,
                Some("TRIP") => ComponentBondOrder::Triple,
                Some("QUAD") => ComponentBondOrder::Quadruple,
                Some("AROM") => ComponentBondOrder::Aromatic,
                Some("DELO") => ComponentBondOrder::Delocalized,
                Some("PI") => ComponentBondOrder::Pi,
                Some("POLY") => ComponentBondOrder::Polymeric,
                Some(other) => {
                    return Err(error(
                        DiagnosticKind::InvalidValue,
                        field("_chem_comp_bond.value_order"),
                        format!("A bond of component {id:?} has unknown order {other:?}."),
                    ))
                }
            };
            let stereo = text("_chem_comp_bond.pdbx_stereo_config")
                .map(|config| match config {
                    "E" => Ok(Some(StereoDescriptor::E)),
                    "Z" => Ok(Some(StereoDescriptor::Z)),
                    "N" => Ok(None),
                    _ => Err(error(
                        DiagnosticKind::InvalidValue,
                        field("_chem_comp_bond.pdbx_stereo_config"),
                        format!(
                            "The bond between atoms {:?} and {:?} of component {id:?} has unknown stereo configuration {config:?}.",
                            atoms[a].name, atoms[b].name
                        ),
                    )),
                })
                .transpose()?
                .flatten();
            bonds.push(ComponentBond {
                atoms: endpoints,
                order,
                aromatic: flag(text("_chem_comp_bond.pdbx_aromatic_flag")),
                metal_coordination: flag(text("_chem_comp_bond.pdbx_metal_coordination_flag")),
                stereo,
            });
        }
    }

    Ok(Component {
        name: scalar("_chem_comp.name").unwrap_or_default().to_owned(),
        kind: scalar("_chem_comp.type").unwrap_or_default().to_owned(),
        one_letter_code: scalar("_chem_comp.one_letter_code").map(str::to_owned),
        parents: scalar("_chem_comp.mon_nstd_parent_comp_id")
            .map(parent_ids)
            .unwrap_or_default(),
        model_coordinates_source: scalar("_chem_comp.pdbx_model_coordinates_db_code")
            .map(str::to_owned),
        id,
        variant: None,
        force_field: None,
        atoms,
        bonds,
    })
}

pub(super) fn category<'a>(
    block: &'a MmcifBlock,
    name: &str,
    id: &str,
) -> Result<Option<MmcifCategory<'a>>, FormatError> {
    block.category(name).map_err(|error| {
        component_error(
            error.kind(),
            error.location(),
            format!("Component \"{id}\" is malformed."),
        )
        .with_source(error)
    })
}

/// Rows of a multi-component block must belong to the block's component.
pub(super) fn check_component(id: &str, value: Option<MmcifValue<'_>>) -> Result<(), FormatError> {
    match value.and_then(|value| value.optional_text().map(|text| (value, text))) {
        Some((value, text)) if !text.eq_ignore_ascii_case(id) => Err(component_error(
            DiagnosticKind::Inconsistent,
            Some(value.location()),
            format!("Component {id:?} contains a row of component {text:?}."),
        )),
        _ => Ok(()),
    }
}

/// The identifiers of a comma-separated parent list such as `THR,TYR, GLY`.
pub(crate) fn parent_ids(list: &str) -> Vec<String> {
    list.split(',')
        .map(str::trim)
        .filter(|id| !id.is_empty())
        .map(str::to_owned)
        .collect()
}

/// An atom's position from its `x`, `y`, and `z` values: `None` when all
/// three are missing, an error when only some are or one is not a finite
/// number.
fn point(
    id: &str,
    name: &str,
    values: [Option<MmcifValue<'_>>; 3],
) -> Result<Option<Point3>, FormatError> {
    let texts = values.map(|value| value.and_then(|value| value.optional_text()));
    if texts.iter().all(Option::is_none) {
        return Ok(None);
    }
    let mut coordinates = [0.0; 3];
    for ((coordinate, text), value) in coordinates.iter_mut().zip(texts).zip(values) {
        let parsed = text.and_then(|text| text.parse::<f64>().ok());
        *coordinate = parsed.filter(|parsed| parsed.is_finite()).ok_or_else(|| {
            component_error(
                DiagnosticKind::InvalidValue,
                value.map(|value| value.location()),
                match text {
                    Some(text) => format!(
                        "Atom {name:?} of component {id:?} has invalid coordinate {text:?}."
                    ),
                    None => format!("Atom {name:?} of component {id:?} lacks a coordinate."),
                },
            )
        })?;
    }
    let [x, y, z] = coordinates;
    // The dictionary rounds small negative coordinates to `-0.000`.
    Ok(Some(Point3::new(x + 0.0, y + 0.0, z + 0.0)))
}

fn flag(value: Option<&str>) -> bool {
    value.is_some_and(|value| value.eq_ignore_ascii_case("Y"))
}
