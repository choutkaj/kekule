//! The crystal a source states: its cell, space group, symmetry operations
//! and fractionalization, read into a [`Crystal`], and the links its records
//! state to symmetry mates.
//!
//! The operations a source lists itself (`_space_group_symop.operation_xyz`,
//! `_symmetry_equiv.pos_as_xyz`, PDB `REMARK 290`) outrank its space-group
//! name; a name that states another group is reported. A fractionalization
//! the source states (`SCALEn`, `_atom_sites.fract_transf_matrix`) that is
//! not the standard one of the cell places the cell. Non-crystallographic
//! operators whose copies the source leaves out are reported, and those
//! copies are not made.
use std::collections::{HashMap, HashSet};
use std::fmt;

use crate::cif::MmcifBlock;
use crate::crystal::{Crystal, CrystalError, SpaceGroup, SymmetryCopy, SymmetryOperation};
use crate::diagnostics::FormatError;
use crate::math::{CellParameters, Matrix3, PeriodicCell, Point3, Vector3};
use crate::topology::InstanceAtomId;
use crate::units::{Quantity, ANGSTROM, DEGREE};

use super::super::PdbDocument;
use super::atom_site::{optional, AtomRow};
use super::connections::DeclaredBond;
use super::types::{
    Connection, ConnectionResolutionReason, InstanceProvenance, StructureInterpretIssue,
    StructureInterpretationReport,
};
use super::PLACEHOLDER_CELL;

/// How far from zero the vector of a stated fractionalization may be for
/// the cell to be at the coordinate origin: it is written to five decimals.
const FRACTIONALIZATION_ORIGIN_ROUNDING: f64 = 2.0e-5;

/// How far the edges of a stated fractionalization's cell may differ from
/// the cell's, as a fraction of their length, and its angles and the
/// directions of its edges, in degrees. Entries state their matrix to six
/// decimals of a reciprocal ångström, and many from other lengths and
/// angles than they state for the cell, different in the fourth digit.
const FRACTIONALIZATION_CELL_TOLERANCE: (f64, f64) = (1.0e-3, 0.1);

/// How near to 90°, 90° and 120° the angles of a cell on hexagonal axes are.
const HEXAGONAL_ANGLE_TOLERANCE: f64 = 0.5;

/// What reading a source's crystal symmetry found.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CrystalIssue {
    /// No setting has the space-group name the source states, and it lists
    /// no operations, so the structure's provenance has no crystal.
    SpaceGroupUnknown {
        /// The name as stated.
        name: String,
    },
    /// The symmetry operations the source lists cannot be read, or are not
    /// the complete operations of a space group. They are not used; the
    /// space-group name is.
    OperationsInvalid {
        /// The number of operations listed.
        operations: usize,
    },
    /// The symmetry operations the source lists are not those of the space
    /// group it names. The operations are used.
    OperationsDifferFromName {
        /// The name as stated.
        name: String,
    },
    /// The source names a rhombohedral group without its axes, as `R 3`,
    /// and its cell has hexagonal axes, so the group is read on them.
    HexagonalAxes {
        /// The name as stated.
        name: String,
    },
    /// The stated lengths and angles do not make a cell, so the structure's
    /// provenance has no crystal.
    CellInvalid,
    /// An operation of the space group does not keep the cell's lengths and
    /// angles, so the structure's provenance has no crystal.
    CellContradictsSpaceGroup {
        /// The operation's number, from one.
        operation: usize,
    },
    /// The source fractionalizes its coordinates in another orientation or
    /// from another origin than the standard one of its cell, with the same
    /// lengths and angles. The crystal's cell is placed as the source
    /// states.
    FractionalizationStated,
    /// The fractionalization the source states is not one of its cell. The
    /// standard one is used.
    FractionalizationIgnored,
    /// The source states non-crystallographic operators whose copies it
    /// does not hold (`MTRIXn` records without the given flag,
    /// `_struct_ncs_oper` rows with code `generate`). The asymmetric unit
    /// is larger than the model, and symmetry mates are copies of the model
    /// alone.
    NcsCopiesAbsent {
        /// The number of such operators.
        operators: usize,
    },
    /// A connection record joins atoms of two symmetry copies. It is a
    /// crystal contact, never a bond of the structure; the distance is that
    /// between the two atoms under their copies.
    SymmetryLink {
        /// The source connection ID, if the record has one.
        connection_id: Option<String>,
        /// The source connection type or record name.
        connection_type: String,
        /// The 1-based source line of the record, if known.
        source_line: Option<usize>,
        /// The copies of the record's two partners.
        copies: [SymmetryCopy; 2],
        /// The distance between the partners.
        distance: Quantity<f64>,
    },
}

// Distances are finite, so equality is reflexive.
impl Eq for CrystalIssue {}

impl fmt::Display for CrystalIssue {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::SpaceGroupUnknown { name } => write!(
                formatter,
                "Space group {name:?} is not known. The crystal's symmetry is not read."
            ),
            Self::OperationsInvalid { operations } => write!(
                formatter,
                "The {operations} listed symmetry operations are not those of a space group. \
                 The space-group name is used."
            ),
            Self::OperationsDifferFromName { name } => write!(
                formatter,
                "The listed symmetry operations are not those of space group {name:?}. \
                 The operations are used."
            ),
            Self::HexagonalAxes { name } => write!(
                formatter,
                "Space group {name:?} is read on hexagonal axes, which the cell has."
            ),
            Self::CellInvalid => formatter.write_str(
                "The cell lengths and angles do not make a cell. \
                 The crystal's symmetry is not read.",
            ),
            Self::CellContradictsSpaceGroup { operation } => write!(
                formatter,
                "Symmetry operation {operation} does not keep the lengths and angles of the cell. \
                 The crystal's symmetry is not read."
            ),
            Self::FractionalizationStated => formatter.write_str(
                "The stated fractionalization places the cell another way than the standard one. \
                 It is used.",
            ),
            Self::FractionalizationIgnored => formatter.write_str(
                "The stated fractionalization is not one of the cell. The standard one is used.",
            ),
            Self::NcsCopiesAbsent { operators } => write!(
                formatter,
                "{operators} non-crystallographic operators make copies that are not given. \
                 Symmetry mates lack them."
            ),
            Self::SymmetryLink {
                connection_id,
                connection_type,
                source_line,
                copies: [left, right],
                distance,
            } => {
                let connection = Connection {
                    id: connection_id.as_deref(),
                    kind: connection_type,
                    line: *source_line,
                };
                let distance = distance.value_in(ANGSTROM).unwrap_or(f64::NAN);
                write!(
                    formatter,
                    "Symmetry copies {left} and {right} meet in {connection}, \
                     {distance:.2} Å apart. It is not a bond."
                )
            }
        }
    }
}

/// What a source states of its crystal besides the cell's lengths and
/// angles.
#[derive(Debug, Clone, Default, PartialEq)]
pub(super) struct StatedSymmetry {
    /// The space-group names, in the order of preference.
    pub(super) names: Vec<String>,
    /// The symmetry operations the source lists, in the order that numbers
    /// them.
    pub(super) operations: Vec<String>,
    /// The number the source gives each listed operation, when they are not
    /// one to their count: connection records name operations by them.
    pub(super) operation_numbers: Vec<usize>,
    /// The rows of the fractionalization matrix, per ångström, each with its
    /// part of the vector.
    pub(super) fractionalization: Option<[[f64; 4]; 3]>,
    /// The non-crystallographic operators whose copies the source lacks.
    pub(super) absent_ncs_operators: usize,
}

impl StatedSymmetry {
    /// What an mmCIF block states.
    pub(super) fn of_block(block: &MmcifBlock) -> Result<Self, FormatError> {
        let mut stated = Self::default();
        for tag in [
            "_symmetry.space_group_name_H-M",
            "_space_group.name_H-M_alt",
        ] {
            let category = tag.split_once('.').expect("qualified tag").0;
            if let Some(table) = block.category(category)? {
                if let Some(name) = optional(&table, 0, tag) {
                    stated.names.push(name.to_owned());
                }
            }
        }
        for (category, operation, id) in [
            (
                "_space_group_symop",
                "_space_group_symop.operation_xyz",
                "_space_group_symop.id",
            ),
            (
                "_symmetry_equiv",
                "_symmetry_equiv.pos_as_xyz",
                "_symmetry_equiv.id",
            ),
        ] {
            let Some(table) = block.category(category)? else {
                continue;
            };
            let mut listed = (0..table.row_count())
                .filter_map(|row| {
                    let text = optional(&table, row, operation)?;
                    let id = optional(&table, row, id).and_then(|id| id.parse::<usize>().ok());
                    Some((id, text.to_owned()))
                })
                .collect::<Vec<_>>();
            if listed.is_empty() {
                continue;
            }
            // The identifiers number the operations when they are whole
            // numbers; else the rows do.
            if listed.iter().all(|(id, _)| id.is_some()) {
                listed.sort_by_key(|(id, _)| *id);
                let numbers = listed.iter().filter_map(|(id, _)| *id);
                if !numbers.clone().eq(1..=listed.len()) {
                    stated.operation_numbers = numbers.collect();
                }
            }
            stated.operations = listed.into_iter().map(|(_, text)| text).collect();
            break;
        }
        if let Some(table) = block.category("_atom_sites")? {
            let entry = |tag: String| {
                optional(&table, 0, tag.as_str()).and_then(|text| text.parse::<f64>().ok())
            };
            let mut rows = [[0.0; 4]; 3];
            let mut complete = true;
            for (i, row) in rows.iter_mut().enumerate() {
                for (j, value) in row.iter_mut().enumerate() {
                    let tag = if j < 3 {
                        format!("_atom_sites.fract_transf_matrix[{}][{}]", i + 1, j + 1)
                    } else {
                        format!("_atom_sites.fract_transf_vector[{}]", i + 1)
                    };
                    match entry(tag) {
                        Some(stated) => *value = stated,
                        // A matrix without its vector has none.
                        None if j == 3 => {}
                        None => complete = false,
                    }
                }
            }
            if complete {
                stated.fractionalization = Some(rows);
            }
        }
        if let Some(table) = block.category("_struct_ncs_oper")? {
            stated.absent_ncs_operators = (0..table.row_count())
                .filter(|&row| {
                    optional(&table, row, "_struct_ncs_oper.code")
                        .is_some_and(|code| code.eq_ignore_ascii_case("generate"))
                })
                .count();
        }
        Ok(stated)
    }

    /// What a PDB entry states.
    pub(super) fn of_document(document: &PdbDocument) -> Self {
        let mut stated = Self {
            names: document
                .cryst1()
                .and_then(|record| record.space_group())
                .map(str::to_owned)
                .into_iter()
                .collect(),
            ..Self::default()
        };
        let mut scale = [None; 3];
        let mut absent = Vec::new();
        for record in document.other_records() {
            let text = record.text();
            let field = |from: usize, to: usize| {
                text.get(from..to.min(text.len()))
                    .and_then(|field| field.trim().parse::<f64>().ok())
            };
            match record.name() {
                "SCALE1" | "SCALE2" | "SCALE3" => {
                    let row = usize::from(record.name().as_bytes()[5] - b'1');
                    if let (Some(a), Some(b), Some(c)) =
                        (field(10, 20), field(20, 30), field(30, 40))
                    {
                        scale[row] = Some([a, b, c, field(45, 55).unwrap_or(0.0)]);
                    }
                }
                // Column 60 is `1` when the file holds the copy.
                "MTRIX1" => {
                    if text.as_bytes().get(59).is_none_or(|&given| given != b'1') {
                        absent.push(text.get(7..10).unwrap_or_default().trim().to_owned());
                    }
                }
                "REMARK" => {
                    // `REMARK 290     2555   -X,Y+1/2,-Z`.
                    let mut fields = text.split_whitespace().skip(1);
                    if fields.next() != Some("290") {
                        continue;
                    }
                    let (Some(number), Some(operation), None) =
                        (fields.next(), fields.next(), fields.next())
                    else {
                        continue;
                    };
                    let numbered = number
                        .strip_suffix("555")
                        .and_then(|number| number.parse::<usize>().ok())
                        == Some(stated.operations.len() + 1);
                    if numbered && operation.parse::<SymmetryOperation>().is_ok() {
                        stated.operations.push(operation.to_owned());
                    }
                }
                _ => {}
            }
        }
        if let [Some(a), Some(b), Some(c)] = scale {
            stated.fractionalization = Some([a, b, c]);
        }
        absent.sort_unstable();
        absent.dedup();
        stated.absent_ncs_operators = absent.len();
        stated
    }
}

/// A source's crystal, if it states one that can be read, and how its
/// connection records name the crystal's copies.
#[derive(Debug, Clone, Default)]
pub(super) struct SourceCrystal {
    pub(super) crystal: Option<Crystal>,
    pub(super) copies: CopyNames,
}

/// How connection records name the copies of a source's crystal.
#[derive(Debug, Clone, Default)]
pub(super) struct CopyNames {
    /// The number the source gives each operation of the crystal, in the
    /// crystal's order; empty when they are one to their count.
    numbers: Vec<usize>,
    /// The copy that is the model itself; `None` for `1_555`.
    model: Option<SymmetryCopy>,
}

impl CopyNames {
    /// The model itself.
    fn model(&self) -> SymmetryCopy {
        self.model.unwrap_or(SymmetryCopy::new(0, [0; 3]))
    }

    /// The copy of the crystal that `stated` names by the source's
    /// numbers, or `None` when the source lists no such operation.
    fn copy(&self, stated: SymmetryCopy) -> Option<SymmetryCopy> {
        if self.numbers.is_empty() {
            return Some(stated);
        }
        let number = stated.operation() + 1;
        let operation = self.numbers.iter().position(|&listed| listed == number)?;
        Some(SymmetryCopy::new(operation, stated.translation()))
    }
}

/// The crystal of stated cell lengths in ångström and angles in degrees
/// with `stated`, if the source states one that can be read; `issues` takes
/// what was found on the way.
pub(super) fn stated_crystal(
    parameters: [Option<f64>; 6],
    stated: &StatedSymmetry,
    issues: &mut Vec<StructureInterpretIssue>,
) -> SourceCrystal {
    let mut listed_is_read = false;
    let crystal = read_crystal(parameters, stated, &mut listed_is_read, issues);
    let copies = crystal.as_ref().map_or_else(CopyNames::default, |crystal| {
        let model = crystal.space_group().identity_copy();
        CopyNames {
            numbers: if listed_is_read {
                stated.operation_numbers.clone()
            } else {
                Vec::new()
            },
            model: (model != SymmetryCopy::new(0, [0; 3])).then_some(model),
        }
    });
    SourceCrystal { crystal, copies }
}

/// [`stated_crystal`]'s crystal; `listed_is_read` is set when its
/// operations are the ones the source lists.
fn read_crystal(
    parameters: [Option<f64>; 6],
    stated: &StatedSymmetry,
    listed_is_read: &mut bool,
    issues: &mut Vec<StructureInterpretIssue>,
) -> Option<Crystal> {
    let mut issue = |issue: CrystalIssue| issues.push(StructureInterpretIssue::Crystal(issue));
    let [Some(a), Some(b), Some(c), Some(alpha), Some(beta), Some(gamma)] = parameters else {
        return None;
    };
    let parameters = [a, b, c, alpha, beta, gamma];
    if parameters == PLACEHOLDER_CELL || (stated.names.is_empty() && stated.operations.is_empty()) {
        return None;
    }
    let Ok(standard) = PeriodicCell::from_parameters(CellParameters {
        lengths: Quantity::new([a, b, c], ANGSTROM),
        angles: Quantity::new([alpha, beta, gamma], DEGREE),
    }) else {
        issue(CrystalIssue::CellInvalid);
        return None;
    };

    let named = stated.names.iter().find_map(|name| {
        let group = SpaceGroup::from_name(name).ok()?;
        let hexagonal = (alpha - 90.0).abs() <= HEXAGONAL_ANGLE_TOLERANCE
            && (beta - 90.0).abs() <= HEXAGONAL_ANGLE_TOLERANCE
            && (gamma - 120.0).abs() <= HEXAGONAL_ANGLE_TOLERANCE;
        let on_hexagonal = hexagonal
            .then(|| group.on_hexagonal_axes())
            .flatten()
            .filter(|_| !name.contains(':'));
        Some((name, group, on_hexagonal))
    });
    let listed = (!stated.operations.is_empty())
        .then(|| {
            let operations = stated
                .operations
                .iter()
                .map(|text| text.parse::<SymmetryOperation>())
                .collect::<Result<Vec<_>, _>>();
            let group = operations.and_then(SpaceGroup::from_operations);
            if group.is_err() {
                issue(CrystalIssue::OperationsInvalid {
                    operations: stated.operations.len(),
                });
            }
            group.ok()
        })
        .flatten();
    let space_group = match (listed, named) {
        (Some(listed), Some((name, group, on_hexagonal))) => {
            let agrees = listed.has_operations_of(&group)
                || on_hexagonal
                    .as_ref()
                    .is_some_and(|group| listed.has_operations_of(group));
            if !agrees {
                issue(CrystalIssue::OperationsDifferFromName { name: name.clone() });
            }
            *listed_is_read = true;
            listed
        }
        (Some(listed), None) => {
            *listed_is_read = true;
            listed
        }
        (None, Some((name, _, Some(on_hexagonal)))) => {
            issue(CrystalIssue::HexagonalAxes { name: name.clone() });
            on_hexagonal
        }
        (None, Some((_, group, None))) => group,
        (None, None) => {
            if let Some(name) = stated.names.first() {
                issue(CrystalIssue::SpaceGroupUnknown { name: name.clone() });
            }
            return None;
        }
    };

    let cell = match stated
        .fractionalization
        .map(|rows| placed_cell(standard, parameters, rows))
    {
        None | Some(Fractionalization::Standard) => standard,
        Some(Fractionalization::Stated(cell)) => {
            issue(CrystalIssue::FractionalizationStated);
            cell
        }
        Some(Fractionalization::Inconsistent) => {
            issue(CrystalIssue::FractionalizationIgnored);
            standard
        }
    };
    if stated.absent_ncs_operators > 0 {
        issue(CrystalIssue::NcsCopiesAbsent {
            operators: stated.absent_ncs_operators,
        });
    }
    match Crystal::new(cell, space_group) {
        Ok(crystal) => Some(crystal),
        Err(CrystalError::CellContradictsSpaceGroup { operation }) => {
            issue(CrystalIssue::CellContradictsSpaceGroup { operation });
            None
        }
        Err(_) => {
            issue(CrystalIssue::CellInvalid);
            None
        }
    }
}

/// How a stated fractionalization relates to a cell.
enum Fractionalization {
    /// It orients the cell as the standard one does and leaves it at the
    /// coordinate origin, or it is all zeros.
    Standard,
    /// It is another fractionalization of a cell with the same lengths and
    /// angles: that cell.
    Stated(PeriodicCell),
    /// It is not a fractionalization of the cell.
    Inconsistent,
}

/// Compares the fractionalization `rows`, per ångström, with the standard
/// one of `standard`, whose lengths and angles are `parameters`.
fn placed_cell(
    standard: PeriodicCell,
    parameters: [f64; 6],
    rows: [[f64; 4]; 3],
) -> Fractionalization {
    if rows.iter().flatten().all(|&entry| entry == 0.0) {
        return Fractionalization::Standard;
    }
    if !rows.iter().flatten().all(|entry| entry.is_finite()) {
        return Fractionalization::Inconsistent;
    }
    let Ok(basis) = standard.vectors().value_in(ANGSTROM) else {
        return Fractionalization::Inconsistent;
    };
    // The stated matrix's inverse holds its cell's vectors as columns.
    let matrix = Matrix3::from_columns(
        Vector3::new(rows[0][0], rows[1][0], rows[2][0]),
        Vector3::new(rows[0][1], rows[1][1], rows[2][1]),
        Vector3::new(rows[0][2], rows[1][2], rows[2][2]),
    );
    let determinant = matrix.determinant();
    if !determinant.is_finite() || determinant.abs() < f64::MIN_POSITIVE {
        return Fractionalization::Inconsistent;
    }
    let [r0, r1, r2] = [
        Vector3::new(rows[0][0], rows[0][1], rows[0][2]),
        Vector3::new(rows[1][0], rows[1][1], rows[1][2]),
        Vector3::new(rows[2][0], rows[2][1], rows[2][2]),
    ];
    let vectors = [
        r1.cross(r2) / determinant,
        r2.cross(r0) / determinant,
        r0.cross(r1) / determinant,
    ];
    let angle = |left: Vector3, right: Vector3| {
        (left.dot(right) / (left.norm() * right.norm()))
            .clamp(-1.0, 1.0)
            .acos()
            .to_degrees()
    };
    let lengths = vectors.map(Vector3::norm);
    let angles = [
        angle(vectors[1], vectors[2]),
        angle(vectors[0], vectors[2]),
        angle(vectors[0], vectors[1]),
    ];
    let (relative, degrees) = FRACTIONALIZATION_CELL_TOLERANCE;
    let same_cell = (0..3).all(|axis| {
        (lengths[axis] - parameters[axis]).abs() <= relative * parameters[axis]
            && (angles[axis] - parameters[axis + 3]).abs() <= degrees
    });
    if !same_cell {
        return Fractionalization::Inconsistent;
    }
    // A matrix that orients the cell as the standard one does and leaves it
    // at the origin is the standard one, written from other digits: the
    // stated lengths and angles are the cell.
    let oriented = (0..3).all(|axis| angle(vectors[axis], basis[axis]) <= degrees);
    let at_origin = rows
        .iter()
        .all(|entries| entries[3].abs() <= FRACTIONALIZATION_ORIGIN_ROUNDING);
    if oriented && at_origin {
        return Fractionalization::Standard;
    }
    // The matrix gives the cell's orientation and origin; its lengths are
    // the stated ones, which the matrix holds to fewer digits.
    let vectors: [Vector3; 3] =
        std::array::from_fn(|axis| vectors[axis] * (parameters[axis] / lengths[axis]));
    // Fractional coordinates are S·x + u, so the origin is −S⁻¹·u.
    let origin = vectors[0] * rows[0][3] + vectors[1] * rows[1][3] + vectors[2] * rows[2][3];
    PeriodicCell::new(Quantity::new(vectors, ANGSTROM), [true; 3])
        .and_then(|cell| {
            cell.with_origin(Quantity::new(
                Point3::new(-origin.x, -origin.y, -origin.z),
                ANGSTROM,
            ))
        })
        .map_or(Fractionalization::Inconsistent, Fractionalization::Stated)
}

/// The copy a connection record states for a partner, of the crystal whose
/// copies `names` name; `None` for the model itself, stated or not, and
/// `Some(Err)` for text that is no copy or names an operation the source
/// does not list.
pub(super) fn stated_copy(
    symmetry: Option<&str>,
    names: &CopyNames,
) -> Option<Result<SymmetryCopy, ()>> {
    let symmetry = symmetry?.trim();
    if symmetry.is_empty() {
        return None;
    }
    match symmetry
        .parse::<SymmetryCopy>()
        .ok()
        .map(|copy| names.copy(copy))
    {
        Some(Some(copy)) if copy == names.model() => None,
        Some(Some(copy)) => Some(Ok(copy)),
        Some(None) | None => Some(Err(())),
    }
}

/// The number of operations of `crystal` when coordinates under it are an
/// asymmetric unit, which is no periodic cell: every space group but P 1.
pub(super) fn asymmetric_unit_operations(crystal: Option<&Crystal>) -> Option<usize> {
    let operations = crystal?.space_group().operations().len();
    (operations > 1).then_some(operations)
}

/// The crystal an mmCIF block states; `issues` takes what reading it found.
pub(super) fn block_crystal(
    block: &MmcifBlock,
    issues: &mut Vec<StructureInterpretIssue>,
) -> Result<SourceCrystal, FormatError> {
    let Some(table) = block.category("_cell")? else {
        return Ok(SourceCrystal::default());
    };
    let parameters = [
        "_cell.length_a",
        "_cell.length_b",
        "_cell.length_c",
        "_cell.angle_alpha",
        "_cell.angle_beta",
        "_cell.angle_gamma",
    ]
    .map(|tag| {
        let text = optional(&table, 0, tag)?;
        // A standard uncertainty may follow in parentheses, as in `54.21(3)`.
        let number = text.split_once('(').map_or(text, |(number, _)| number);
        number.parse::<f64>().ok().filter(|value| value.is_finite())
    });
    Ok(stated_crystal(
        parameters,
        &StatedSymmetry::of_block(block)?,
        issues,
    ))
}

/// The crystal a PDB entry states; `issues` takes what reading it found.
pub(super) fn document_crystal(
    document: &PdbDocument,
    issues: &mut Vec<StructureInterpretIssue>,
) -> SourceCrystal {
    let Some(record) = document.cryst1() else {
        return SourceCrystal::default();
    };
    let [a, b, c] = record.lengths();
    let [alpha, beta, gamma] = record.angles();
    stated_crystal(
        [a, b, c, alpha, beta, gamma],
        &StatedSymmetry::of_document(document),
        issues,
    )
}

/// A connection record between atoms of two symmetry copies of the crystal,
/// as `_struct_conn` rows with `ptnr1_symmetry` or `ptnr2_symmetry` and PDB
/// `LINK` and `SSBOND` records with symmetry operators state: a disulfide
/// across a twofold axis, or a metal that two copies of a chain hold.
///
/// It is a crystal contact, never a bond of the structure, so it does not
/// join molecules. Each partner is an atom of the structure with the copy
/// that places it; [`Crystal::image`] gives its position.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SymmetryLink {
    pub(crate) atoms: [InstanceAtomId; 2],
    pub(crate) copies: [SymmetryCopy; 2],
    pub(crate) connection_id: Option<String>,
    pub(crate) connection_type: String,
    pub(crate) source_line: Option<usize>,
}

impl SymmetryLink {
    /// The two partners, in the order the record names them.
    pub const fn atoms(&self) -> [InstanceAtomId; 2] {
        self.atoms
    }

    /// The copy of the crystal each partner is in, numbered by the
    /// crystal's operations. The model itself is
    /// [the identity's copy](crate::crystal::SpaceGroup::identity_copy),
    /// `1_555` in every entry of the archive.
    pub const fn copies(&self) -> [SymmetryCopy; 2] {
        self.copies
    }

    /// The source connection ID, if the record has one.
    pub fn connection_id(&self) -> Option<&str> {
        self.connection_id.as_deref()
    }

    /// The source connection type or record name, such as `disulf` or
    /// `LINK`.
    pub fn connection_type(&self) -> &str {
        &self.connection_type
    }

    /// The 1-based source line of the record, if known.
    pub const fn source_line(&self) -> Option<usize> {
        self.source_line
    }
}

/// A link resolved to two rows of the selected model.
#[derive(Debug, Clone)]
pub(super) struct DeclaredSymmetryLink {
    /// The partners' source rows, as [`AtomRow::row_index`], in record order.
    rows: [usize; 2],
    copies: [SymmetryCopy; 2],
    connection_id: Option<String>,
    connection_type: String,
    line: Option<usize>,
}

/// Places the partners of `bond`, whose rows are `rows`, under the copies
/// the record states, `None` being the model itself. A link the crystal
/// places is reported with its distance and returned; one it cannot place
/// is reported as unresolved.
pub(super) fn resolve_symmetry_link(
    crystal: Option<&Crystal>,
    bond: &DeclaredBond,
    copies: [Option<SymmetryCopy>; 2],
    rows: [&AtomRow; 2],
    report: &mut StructureInterpretationReport,
) -> Option<DeclaredSymmetryLink> {
    let model = crystal.map_or(SymmetryCopy::new(0, [0; 3]), |crystal| {
        crystal.space_group().identity_copy()
    });
    let placed = |partner: usize| {
        crystal?
            .image(
                copies[partner].unwrap_or(model),
                Quantity::new(rows[partner].point?, ANGSTROM),
            )
            .ok()?
            .value_in(ANGSTROM)
            .ok()
    };
    let (Some(left), Some(right)) = (placed(0), placed(1)) else {
        // The partner the record places in another copy is the one not found.
        let partner = usize::from(copies[0].is_none());
        report
            .issues
            .push(StructureInterpretIssue::ConnectionUnresolved {
                connection_id: bond.connection_id.clone(),
                connection_type: bond.connection_type.clone(),
                partner: if partner == 0 { 1 } else { 2 },
                source_line: bond.line,
                reason: ConnectionResolutionReason::UnsupportedSymmetry {
                    symmetry: copies[partner].unwrap_or(model).to_string(),
                },
            });
        return None;
    };
    let copies = copies.map(|copy| copy.unwrap_or(model));
    report.issues.push(StructureInterpretIssue::Crystal(
        CrystalIssue::SymmetryLink {
            connection_id: bond.connection_id.clone(),
            connection_type: bond.connection_type.clone(),
            source_line: bond.line,
            copies,
            distance: Quantity::new((left - right).norm(), ANGSTROM),
        },
    ));
    Some(DeclaredSymmetryLink {
        rows: rows.map(|row| row.row_index),
        copies,
        connection_id: bond.connection_id.clone(),
        connection_type: bond.connection_type.clone(),
        line: bond.line,
    })
}

/// The dense order of the site of every row `links` name, by row; `selected`
/// are the model's rows with their sites' orders.
pub(super) fn link_site_orders(
    links: &[DeclaredSymmetryLink],
    selected: &[AtomRow],
) -> HashMap<usize, usize> {
    if links.is_empty() {
        return HashMap::new();
    }
    let partners = links
        .iter()
        .flat_map(|link| link.rows)
        .collect::<HashSet<_>>();
    selected
        .iter()
        .filter(|row| partners.contains(&row.row_index))
        .map(|row| (row.row_index, row.site_order))
        .collect()
}

/// `links` with their partners as atoms of the built `instances`, whose
/// atoms carry their sites' orders as source orders.
pub(super) fn bind_symmetry_links(
    links: Vec<DeclaredSymmetryLink>,
    site_orders: &HashMap<usize, usize>,
    instances: &[InstanceProvenance],
) -> Vec<SymmetryLink> {
    if links.is_empty() {
        return Vec::new();
    }
    let sites = site_orders.values().copied().collect::<HashSet<_>>();
    let atoms = instances
        .iter()
        .flat_map(|instance| instance.atoms.iter())
        .filter(|atom| sites.contains(&atom.source_order))
        .map(|atom| (atom.source_order, atom.atom))
        .collect::<HashMap<_, _>>();
    links
        .into_iter()
        .filter_map(|link| {
            let atom = |row: usize| atoms.get(site_orders.get(&row)?).copied();
            Some(SymmetryLink {
                atoms: [atom(link.rows[0])?, atom(link.rows[1])?],
                copies: link.copies,
                connection_id: link.connection_id,
                connection_type: link.connection_type,
                source_line: link.line,
            })
        })
        .collect()
}
