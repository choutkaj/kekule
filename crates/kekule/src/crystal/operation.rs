//! One symmetry operation of a crystal, in fractional coordinates.

use std::fmt;
use std::str::FromStr;

use crate::diagnostics::GeometryError;

/// Translations are whole multiples of this fraction of a cell edge, which
/// holds every translation of the 230 space groups: halves, thirds,
/// quarters, sixths, eighths and twelfths.
const DENOMINATOR: i32 = 24;

/// How far a translation written as a decimal may be from a multiple of
/// 1/24, as `0.3333` is from a third.
const DECIMAL_TOLERANCE: f64 = 5.0e-4;

/// The largest rotation entry and translation, in cell edges, an operation
/// is read with; a text with more is not an operation of a crystal.
const MAX_COEFFICIENT: i32 = 100;

/// A symmetry operation of a crystal: fractional coordinates `x` go to
/// `R·x + t`, with an integer matrix `R` of determinant ±1 and a translation
/// `t` in twenty-fourths of the cell edges.
///
/// It is written and read in the notation of the International Tables,
/// `-x+1/2,y,-z` or `-y,x-y,z+2/3`: three expressions separated by commas,
/// each a sum of `x`, `y` and `z` with integer coefficients and a constant
/// written as a fraction or a decimal. Letters of either case are read, and
/// lower case is written.
///
/// ```
/// use kekule::crystal::SymmetryOperation;
///
/// let screw: SymmetryOperation = "-X,Y+1/2,-Z".parse()?;
/// assert_eq!(screw.to_string(), "-x,y+1/2,-z");
/// assert_eq!(screw.apply([0.1, 0.2, 0.3]), [-0.1, 0.7, -0.3]);
/// let twice = screw.compose(screw);
/// assert_eq!(twice.to_string(), "x,y+1,z");
/// assert_eq!(screw.compose(screw.inverse()), SymmetryOperation::identity());
/// # Ok::<(), kekule::diagnostics::GeometryError>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct SymmetryOperation {
    /// The rows of `R`.
    rotation: [[i8; 3]; 3],
    /// `t` in twenty-fourths.
    translation: [i32; 3],
}

impl SymmetryOperation {
    /// The operation that leaves every point where it is, `x,y,z`.
    pub const fn identity() -> Self {
        Self {
            rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            translation: [0; 3],
        }
    }

    /// The rows of the matrix `R`.
    pub const fn rotation(&self) -> [[i8; 3]; 3] {
        self.rotation
    }

    /// The translation `t`, in cell edges.
    pub fn translation(&self) -> [f64; 3] {
        self.translation
            .map(|part| f64::from(part) / f64::from(DENOMINATOR))
    }

    /// Whether the operation keeps handedness: `R` has determinant +1, as a
    /// rotation or screw axis does and an inversion, mirror or glide plane
    /// does not.
    pub const fn is_proper(&self) -> bool {
        determinant(&self.rotation) == 1
    }

    /// Whether `R` is the unit matrix, so the operation is a translation.
    pub(crate) const fn is_translation(&self) -> bool {
        let r = &self.rotation;
        r[0][0] == 1
            && r[0][1] == 0
            && r[0][2] == 0
            && r[1][0] == 0
            && r[1][1] == 1
            && r[1][2] == 0
            && r[2][0] == 0
            && r[2][1] == 0
            && r[2][2] == 1
    }

    /// The translation in twenty-fourths of the cell edges.
    pub(crate) const fn translation_parts(&self) -> [i32; 3] {
        self.translation
    }

    /// The image of the fractional coordinates `point`.
    pub fn apply(&self, point: [f64; 3]) -> [f64; 3] {
        let shift = self.translation();
        std::array::from_fn(|row| {
            let r = self.rotation[row];
            f64::from(r[0]) * point[0]
                + f64::from(r[1]) * point[1]
                + f64::from(r[2]) * point[2]
                + shift[row]
        })
    }

    /// The operation that applies `first`, then `self`.
    ///
    /// Entries saturate rather than overflow; the operations of a crystal
    /// are far from either.
    #[must_use]
    pub fn compose(&self, first: Self) -> Self {
        let rotation = std::array::from_fn(|row| {
            std::array::from_fn(|column| {
                let sum: i32 = (0..3)
                    .map(|k| {
                        i32::from(self.rotation[row][k]) * i32::from(first.rotation[k][column])
                    })
                    .sum();
                saturate(sum)
            })
        });
        let translation = std::array::from_fn(|row| {
            (0..3).fold(self.translation[row], |sum, k| {
                sum.saturating_add(
                    i32::from(self.rotation[row][k]).saturating_mul(first.translation[k]),
                )
            })
        });
        Self {
            rotation,
            translation,
        }
    }

    /// The operation that undoes this one.
    #[must_use]
    pub fn inverse(&self) -> Self {
        let r = self.rotation.map(|row| row.map(i32::from));
        let sign = determinant(&self.rotation);
        // The adjugate over the determinant, which is ±1.
        let cofactor = |row: usize, column: usize| {
            let (a, b) = ((row + 1) % 3, (row + 2) % 3);
            let (c, d) = ((column + 1) % 3, (column + 2) % 3);
            r[a][c] * r[b][d] - r[a][d] * r[b][c]
        };
        let inverse: [[i32; 3]; 3] =
            std::array::from_fn(|row| std::array::from_fn(|column| sign * cofactor(column, row)));
        let translation = std::array::from_fn(|row| {
            (0..3).fold(0_i32, |sum, k| {
                sum.saturating_sub(inverse[row][k].saturating_mul(self.translation[k]))
            })
        });
        Self {
            rotation: inverse.map(|row| row.map(saturate)),
            translation,
        }
    }

    /// The operation with each part of its translation in `[0, 1)`: the
    /// representative of the operations that differ from it by whole cells.
    #[must_use]
    pub fn within_cell(&self) -> Self {
        Self {
            rotation: self.rotation,
            translation: self.translation.map(|part| part.rem_euclid(DENOMINATOR)),
        }
    }

    /// The operation followed by a shift of whole cells.
    pub(crate) fn shifted(&self, cells: [i32; 3]) -> Self {
        Self {
            rotation: self.rotation,
            translation: std::array::from_fn(|axis| {
                self.translation[axis].saturating_add(cells[axis].saturating_mul(DENOMINATOR))
            }),
        }
    }

    /// The whole cells by which the operation's translation exceeds that of
    /// [`Self::within_cell`].
    pub(crate) fn whole_cells(&self) -> [i32; 3] {
        self.translation.map(|part| part.div_euclid(DENOMINATOR))
    }
}

impl Default for SymmetryOperation {
    fn default() -> Self {
        Self::identity()
    }
}

fn saturate(value: i32) -> i8 {
    i8::try_from(value).unwrap_or(if value < 0 { i8::MIN } else { i8::MAX })
}

const fn determinant(r: &[[i8; 3]; 3]) -> i32 {
    let r = [
        [r[0][0] as i32, r[0][1] as i32, r[0][2] as i32],
        [r[1][0] as i32, r[1][1] as i32, r[1][2] as i32],
        [r[2][0] as i32, r[2][1] as i32, r[2][2] as i32],
    ];
    r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1])
        - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
        + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0])
}

impl fmt::Display for SymmetryOperation {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        for row in 0..3 {
            if row > 0 {
                formatter.write_str(",")?;
            }
            let mut written = false;
            for (coefficient, axis) in self.rotation[row].into_iter().zip(["x", "y", "z"]) {
                if coefficient == 0 {
                    continue;
                }
                let sign = match (coefficient < 0, written) {
                    (true, _) => "-",
                    (false, true) => "+",
                    (false, false) => "",
                };
                formatter.write_str(sign)?;
                if coefficient.unsigned_abs() != 1 {
                    write!(formatter, "{}", coefficient.unsigned_abs())?;
                }
                formatter.write_str(axis)?;
                written = true;
            }
            let part = self.translation[row];
            if part != 0 || !written {
                let sign = match (part < 0, written) {
                    (true, _) => "-",
                    (false, true) => "+",
                    (false, false) => "",
                };
                let divisor = gcd(part.unsigned_abs(), DENOMINATOR.unsigned_abs());
                let numerator = part.unsigned_abs() / divisor;
                let denominator = DENOMINATOR.unsigned_abs() / divisor;
                if denominator == 1 {
                    write!(formatter, "{sign}{numerator}")?;
                } else {
                    write!(formatter, "{sign}{numerator}/{denominator}")?;
                }
            }
        }
        Ok(())
    }
}

fn gcd(mut a: u32, mut b: u32) -> u32 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a.max(1)
}

impl FromStr for SymmetryOperation {
    type Err = GeometryError;

    /// Reads the notation of the International Tables; see
    /// [`SymmetryOperation`].
    ///
    /// # Errors
    ///
    /// A [`GeometryError`] of kind
    /// [`InvalidOperation`](crate::diagnostics::GeometryErrorKind::InvalidOperation)
    /// when the text is not three such
    /// expressions, a coefficient of `x`, `y` or `z` is not a whole number,
    /// a constant is not a multiple of 1/24, or the matrix does not have
    /// determinant ±1.
    fn from_str(text: &str) -> Result<Self, Self::Err> {
        let invalid =
            || GeometryError::invalid_operation(&text.chars().take(64).collect::<String>());
        let mut rotation = [[0_i8; 3]; 3];
        let mut translation = [0_i32; 3];
        let mut rows = text.split(',');
        for row in 0..3 {
            let expression = rows.next().ok_or_else(invalid)?;
            let (coefficients, constant) = expression_parts(expression).ok_or_else(invalid)?;
            rotation[row] = coefficients;
            translation[row] = constant;
        }
        if rows.next().is_some() || determinant(&rotation).abs() != 1 {
            return Err(invalid());
        }
        Ok(Self {
            rotation,
            translation,
        })
    }
}

/// The coefficients of `x`, `y` and `z` and the constant, in twenty-fourths,
/// of one expression such as `-x+y+1/3`, `1/2+z` or `0.5-2*x`.
fn expression_parts(expression: &str) -> Option<([i8; 3], i32)> {
    let text = expression
        .chars()
        .filter(|character| !character.is_whitespace())
        .collect::<String>();
    if text.is_empty() || !text.is_ascii() {
        return None;
    }
    let bytes = text.as_bytes();
    let mut coefficients = [0_i32; 3];
    let mut constant = 0_i32;
    let mut index = 0;
    while index < bytes.len() {
        let mut sign = 1;
        match bytes[index] {
            b'+' => index += 1,
            b'-' => {
                sign = -1;
                index += 1;
            }
            _ if index > 0 => return None,
            _ => {}
        }
        // A number: digits with one point, then `/` and digits.
        let start = index;
        while index < bytes.len() && (bytes[index].is_ascii_digit() || bytes[index] == b'.') {
            index += 1;
        }
        let mut number = None;
        if index > start {
            let numerator = text[start..index].parse::<f64>().ok()?;
            let mut value = numerator;
            if index < bytes.len() && bytes[index] == b'/' {
                let from = index + 1;
                index = from;
                while index < bytes.len() && bytes[index].is_ascii_digit() {
                    index += 1;
                }
                let denominator = text[from..index].parse::<f64>().ok()?;
                if denominator == 0.0 {
                    return None;
                }
                value = numerator / denominator;
            }
            number = Some(value);
            if index < bytes.len() && bytes[index] == b'*' {
                index += 1;
                if index >= bytes.len() || !bytes[index].is_ascii_alphabetic() {
                    return None;
                }
            }
        }
        let axis = match bytes.get(index).map(u8::to_ascii_lowercase) {
            Some(b'x') => Some(0),
            Some(b'y') => Some(1),
            Some(b'z') => Some(2),
            _ => None,
        };
        match (number, axis) {
            (number, Some(axis)) => {
                index += 1;
                let value = number.unwrap_or(1.0);
                if value.fract() != 0.0 || value > f64::from(MAX_COEFFICIENT) {
                    return None;
                }
                // A whole number no greater than the bound.
                #[allow(clippy::cast_possible_truncation)]
                let whole = value as i32;
                coefficients[axis] += sign * whole;
            }
            (Some(value), None) => {
                let scaled = value * f64::from(DENOMINATOR);
                if value > f64::from(MAX_COEFFICIENT)
                    || (scaled - scaled.round()).abs() > DECIMAL_TOLERANCE * f64::from(DENOMINATOR)
                {
                    return None;
                }
                // Rounded, and no greater than the bound times 24.
                #[allow(clippy::cast_possible_truncation)]
                let parts = scaled.round() as i32;
                constant += sign * parts;
            }
            (None, None) => return None,
        }
    }
    let mut row = [0_i8; 3];
    for (entry, coefficient) in row.iter_mut().zip(coefficients) {
        if coefficient.abs() > MAX_COEFFICIENT {
            return None;
        }
        *entry = i8::try_from(coefficient).ok()?;
    }
    Some((row, constant))
}
