//! A crystal: a cell with a space group, and the copies it makes.

use std::fmt;
use std::str::FromStr;

use crate::math::{Lattice, Matrix3, PeriodicCell, Point3, Vector3};
use crate::units::{Quantity, CANONICAL_LENGTH_UNIT};

use super::{CrystalError, SpaceGroup, SymmetryOperation};

/// How far, per entry, the Cartesian matrix of an operation may be from
/// orthonormal. Cells are stated to three decimals of an ångström and two of
/// a degree, so edges a symmetry makes equal differ by less; a thousandth
/// of an edge moves a copy by a thousandth of its distance from the origin.
const CELL_SYMMETRY_TOLERANCE: f64 = 2.0e-3;

/// A crystal: the cell that repeats, and the space group whose operations
/// fill it with copies of the asymmetric unit.
///
/// The cell's vectors and origin say how Cartesian coordinates become
/// fractional ones, so a cell that a file fractionalizes its own way
/// (`SCALEn`, `_atom_sites.fract_transf_matrix`) is the cell with those
/// vectors and that origin.
///
/// ```
/// use kekule::crystal::{Crystal, SpaceGroup, SymmetryCopy};
/// use kekule::math::{CellParameters, PeriodicCell, Point3};
/// use kekule::units::{Quantity, ANGSTROM, DEGREE};
///
/// let cell = PeriodicCell::from_parameters(CellParameters {
///     lengths: Quantity::new([30.0, 40.0, 50.0], ANGSTROM),
///     angles: Quantity::new([90.0, 90.0, 90.0], DEGREE),
/// })?;
/// let crystal = Crystal::new(cell, SpaceGroup::from_name("P 21 21 21")?)?;
/// // Operation 2 is -x+1/2,-y,z+1/2; `2_655` adds one cell along a.
/// let copy: SymmetryCopy = "2_655".parse()?;
/// let image = crystal.image(copy, Quantity::new(Point3::new(3.0, 4.0, 5.0), ANGSTROM))?;
/// let image = image.value_in(ANGSTROM)?;
/// assert!((image.x - 42.0).abs() < 1e-9 && (image.y + 4.0).abs() < 1e-9);
/// assert!((image.z - 30.0).abs() < 1e-9);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct Crystal {
    cell: PeriodicCell,
    space_group: SpaceGroup,
}

// A cell's vectors are finite, so equality is reflexive.
impl Eq for Crystal {}

impl Crystal {
    /// The crystal of `cell` and `space_group`.
    ///
    /// # Errors
    ///
    /// [`CrystalError::Cell`] when the cell does not repeat along all three
    /// vectors or is too flat for fractional coordinates, and
    /// [`CrystalError::CellContradictsSpaceGroup`] when an operation does
    /// not keep the cell's lengths and angles.
    pub fn new(cell: PeriodicCell, space_group: SpaceGroup) -> Result<Self, CrystalError> {
        if cell.periodic_axes() != [true; 3] {
            return Err(CrystalError::Cell(None));
        }
        let lattice = Lattice::new(cell).map_err(|error| CrystalError::Cell(Some(error)))?;
        for (index, operation) in space_group.operations().iter().enumerate() {
            let matrix = cartesian_matrix(&lattice, operation);
            let gram = matrix.transpose().multiply(matrix).columns();
            let identity = Matrix3::identity().columns();
            let rigid = gram.iter().zip(&identity).all(|(column, unit)| {
                (column.x - unit.x).abs() <= CELL_SYMMETRY_TOLERANCE
                    && (column.y - unit.y).abs() <= CELL_SYMMETRY_TOLERANCE
                    && (column.z - unit.z).abs() <= CELL_SYMMETRY_TOLERANCE
            });
            if !rigid {
                return Err(CrystalError::CellContradictsSpaceGroup {
                    operation: index + 1,
                });
            }
        }
        Ok(Self { cell, space_group })
    }

    /// The cell.
    pub const fn cell(&self) -> PeriodicCell {
        self.cell
    }

    /// The space group.
    pub const fn space_group(&self) -> &SpaceGroup {
        &self.space_group
    }

    /// Where `copy` places `point`.
    ///
    /// # Errors
    ///
    /// [`CrystalError::UnknownOperation`] when the space group has no such
    /// operation, and [`CrystalError::Point`] when `point` is not a length.
    pub fn image(
        &self,
        copy: SymmetryCopy,
        point: Quantity<Point3>,
    ) -> Result<Quantity<Point3>, CrystalError> {
        let point = point
            .value_in(CANONICAL_LENGTH_UNIT)
            .map_err(CrystalError::Point)?;
        let placement = self.placement(copy)?;
        Ok(Quantity::new(placement.place(point), CANONICAL_LENGTH_UNIT))
    }

    /// The Cartesian map of `copy`, in the canonical length unit.
    pub(crate) fn placement(&self, copy: SymmetryCopy) -> Result<Placement, CrystalError> {
        let operations = self.space_group.operations();
        let operation = operations
            .get(copy.operation)
            .ok_or(CrystalError::UnknownOperation {
                operation: copy.operation + 1,
                operations: operations.len(),
            })?;
        let lattice = self.lattice();
        Ok(Placement::new(
            &lattice,
            &operation.shifted(copy.translation),
        ))
    }

    /// The cell's lattice.
    pub(crate) fn lattice(&self) -> Lattice {
        Lattice::new(self.cell).expect("a crystal's cell has a reciprocal basis")
    }
}

/// The matrix that turns Cartesian displacements as `operation` turns
/// fractional ones.
fn cartesian_matrix(lattice: &Lattice, operation: &SymmetryOperation) -> Matrix3 {
    let rotation = operation.rotation();
    let column = |axis: Vector3| {
        let fractional = lattice
            .fractional_canonical(axis)
            .expect("unit vectors have finite fractional coordinates");
        let turned = std::array::from_fn(|row| {
            (0..3)
                .map(|k| f64::from(rotation[row][k]) * fractional[k])
                .sum()
        });
        lattice.cartesian_canonical(turned)
    };
    Matrix3::from_columns(
        column(Vector3::new(1.0, 0.0, 0.0)),
        column(Vector3::new(0.0, 1.0, 0.0)),
        column(Vector3::new(0.0, 0.0, 1.0)),
    )
}

/// A symmetry operation as a Cartesian map, in the canonical length unit:
/// a matrix, then a shift.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Placement {
    pub(crate) matrix: Matrix3,
    pub(crate) shift: Vector3,
}

impl Placement {
    /// The map of `operation` in the cell of `lattice`.
    pub(crate) fn new(lattice: &Lattice, operation: &SymmetryOperation) -> Self {
        let matrix = cartesian_matrix(lattice, operation);
        // x' = A(R·A⁻¹(x − o) + t) + o = M·x + (A·t + o − M·o), where o is
        // the cell's origin: the point whose fractional coordinates vanish.
        let at_zero = lattice
            .fractional_point_canonical(Point3::origin())
            .expect("the coordinate origin has finite fractional coordinates");
        let origin = Vector3::zero() - lattice.cartesian_canonical(at_zero);
        let shift = lattice.cartesian_canonical(operation.translation()) + origin
            - matrix.transform_vector(origin);
        Self { matrix, shift }
    }

    /// The image of `point`.
    pub(crate) fn place(&self, point: Point3) -> Point3 {
        let turned = self
            .matrix
            .transform_vector(Vector3::new(point.x, point.y, point.z));
        Point3::new(
            turned.x + self.shift.x,
            turned.y + self.shift.y,
            turned.z + self.shift.z,
        )
    }

    /// The map followed by a Cartesian shift.
    pub(crate) fn shifted(&self, shift: Vector3) -> Self {
        Self {
            matrix: self.matrix,
            shift: self.shift + shift,
        }
    }
}

/// One copy of a crystal's asymmetric unit: an operation of the space group
/// followed by a translation of whole cells.
///
/// It is written `n_klm`, as `_struct_conn.ptnr2_symmetry` writes it: `n`
/// numbers the operation from one, and `k`, `l` and `m` are five plus the
/// cells added along a, b and c, so `1_555` is the model itself and `2_655`
/// operation 2 moved one cell along a. The model is the copy of the
/// identity, [`SpaceGroup::identity_copy`](super::SpaceGroup::identity_copy),
/// which a list of operations may have elsewhere than first. A translation of more than four
/// cells, which one digit cannot hold, is written as `2_(10,5,5)`. Both
/// forms are read, and so is the PDB's `2655` without the underscore.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct SymmetryCopy {
    operation: usize,
    translation: [i32; 3],
}

impl SymmetryCopy {
    /// The copy under the operation at `operation` of
    /// [`SpaceGroup::operations`], counted from zero, moved by
    /// `translation` cells along a, b and c.
    pub const fn new(operation: usize, translation: [i32; 3]) -> Self {
        Self {
            operation,
            translation,
        }
    }

    /// The index of the operation in [`SpaceGroup::operations`], from zero.
    pub const fn operation(&self) -> usize {
        self.operation
    }

    /// The whole cells added along a, b and c after the operation.
    pub const fn translation(&self) -> [i32; 3] {
        self.translation
    }
}

impl fmt::Display for SymmetryCopy {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        let [k, l, m] = self.translation.map(|cells| i64::from(cells) + 5);
        let number = self.operation + 1;
        if [k, l, m].iter().all(|digit| (0..=9).contains(digit)) {
            write!(formatter, "{number}_{k}{l}{m}")
        } else {
            write!(formatter, "{number}_({k},{l},{m})")
        }
    }
}

impl FromStr for SymmetryCopy {
    type Err = CrystalError;

    /// Reads `n_klm`, `n_(k,l,m)` and the PDB's `nklm`.
    ///
    /// # Errors
    ///
    /// [`CrystalError::InvalidCopy`] for any other text.
    fn from_str(text: &str) -> Result<Self, Self::Err> {
        let invalid = || CrystalError::InvalidCopy {
            text: text.chars().take(64).collect(),
        };
        let trimmed = text.trim();
        if !trimmed.is_ascii() {
            return Err(invalid());
        }
        let (number, cells) = match trimmed.split_once('_') {
            Some(parts) => parts,
            // The last three digits are the cells.
            None if trimmed.len() > 3 => trimmed.split_at(trimmed.len() - 3),
            None => return Err(invalid()),
        };
        let number = number.parse::<usize>().map_err(|_| invalid())?;
        let operation = number.checked_sub(1).ok_or_else(invalid)?;
        let digits = match cells
            .strip_prefix('(')
            .and_then(|rest| rest.strip_suffix(')'))
        {
            Some(listed) => listed
                .split(',')
                .map(|part| part.trim().parse::<i32>().ok())
                .collect::<Option<Vec<_>>>(),
            None => cells
                .bytes()
                .map(|digit| digit.is_ascii_digit().then(|| i32::from(digit - b'0')))
                .collect::<Option<Vec<_>>>(),
        };
        let [k, l, m] = digits
            .and_then(|digits| <[i32; 3]>::try_from(digits).ok())
            .ok_or_else(invalid)?;
        let cell = |digit: i32| digit.checked_sub(5).ok_or_else(invalid);
        Ok(Self {
            operation,
            translation: [cell(k)?, cell(l)?, cell(m)?],
        })
    }
}
