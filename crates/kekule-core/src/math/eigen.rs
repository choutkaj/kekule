//! The eigen-decomposition of symmetric three-by-three matrices, by cyclic
//! Jacobi rotations.

use super::{Matrix3, Vector3};

/// The off-diagonal size, relative to the largest entry, at which the
/// rotations stop.
const RELATIVE_TOLERANCE: f64 = 64.0 * f64::EPSILON;
/// The most rotations before the decomposition gives up.
const MAX_ROTATIONS: usize = 24;

type Rows = [[f64; 3]; 3];

/// The eigenvalues and unit eigenvectors of a symmetric matrix, from
/// [`Matrix3::symmetric_eigen`], ordered from the largest eigenvalue to the
/// smallest.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SymmetricEigen {
    values: [f64; 3],
    vectors: [Vector3; 3],
}

impl SymmetricEigen {
    /// The eigenvalues, largest first.
    pub const fn values(&self) -> [f64; 3] {
        self.values
    }

    /// The unit eigenvectors, in the order of [`Self::values`]. They are
    /// mutually orthogonal; each one's sign is arbitrary.
    pub const fn vectors(&self) -> [Vector3; 3] {
        self.vectors
    }
}

impl Matrix3 {
    /// The eigenvalues and eigenvectors of this matrix, which must be
    /// symmetric: only the entries on and above the diagonal are read.
    ///
    /// Jacobi rotations zero the largest off-diagonal entry until every one
    /// is within 64 machine epsilons of the largest entry.
    ///
    /// `None` when an entry is not finite, or the rotations do not converge
    /// within their limit, which finite symmetric input does not reach.
    pub fn symmetric_eigen(self) -> Option<SymmetricEigen> {
        let columns = self.columns().map(|column| [column.x, column.y, column.z]);
        // Mirror the upper triangle, so a nonsymmetric input reads as the
        // symmetric matrix its upper triangle states.
        let mut matrix: Rows = std::array::from_fn(|row| {
            std::array::from_fn(|column| columns[row.max(column)][row.min(column)])
        });
        let mut vectors: Rows = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        if !is_finite(matrix) {
            return None;
        }
        for _ in 0..MAX_ROTATIONS {
            let (p, q, off_diagonal) = largest_off_diagonal(matrix);
            let scale = matrix
                .into_iter()
                .flatten()
                .map(f64::abs)
                .fold(0.0, f64::max);
            if off_diagonal <= RELATIVE_TOLERANCE * scale {
                return sorted(matrix, vectors);
            }
            rotate(&mut matrix, &mut vectors, p, q);
            if !is_finite(matrix) {
                return None;
            }
        }
        None
    }
}

/// The decomposition with its eigenvalues on the diagonal of `matrix` and
/// its eigenvectors in the columns of `vectors`, largest eigenvalue first.
fn sorted(matrix: Rows, vectors: Rows) -> Option<SymmetricEigen> {
    let mut order = [0, 1, 2];
    order.sort_by(|&left, &right| matrix[right][right].total_cmp(&matrix[left][left]));
    let values = order.map(|index| matrix[index][index]);
    let vectors =
        order.map(|index| Vector3::new(vectors[0][index], vectors[1][index], vectors[2][index]));
    (values.into_iter().all(f64::is_finite) && vectors.into_iter().all(Vector3::is_finite))
        .then_some(SymmetricEigen { values, vectors })
}

fn largest_off_diagonal(matrix: Rows) -> (usize, usize, f64) {
    [(0, 1), (0, 2), (1, 2)]
        .into_iter()
        .map(|(p, q)| (p, q, matrix[p][q].abs()))
        .max_by(|left, right| left.2.total_cmp(&right.2))
        .expect("fixed non-empty pair list")
}

/// Zeroes `matrix[p][q]` by the rotation J in the (p, q) plane: `matrix`
/// becomes JᵀAJ and `vectors` becomes VJ.
fn rotate(matrix: &mut Rows, vectors: &mut Rows, p: usize, q: usize) {
    let app = matrix[p][p];
    let aqq = matrix[q][q];
    let apq = matrix[p][q];
    let scale = app.abs().max(aqq.abs()).max(apq.abs());
    let zeta = ((aqq / scale) - (app / scale)) / (2.0 * (apq / scale));
    let tangent = if zeta >= 0.0 {
        1.0 / (zeta + (1.0 + zeta * zeta).sqrt())
    } else {
        -1.0 / (-zeta + (1.0 + zeta * zeta).sqrt())
    };
    let cosine = 1.0 / (1.0 + tangent * tangent).sqrt();
    let sine = tangent * cosine;

    for k in [0, 1, 2] {
        let (vkp, vkq) = (vectors[k][p], vectors[k][q]);
        vectors[k][p] = cosine * vkp - sine * vkq;
        vectors[k][q] = sine * vkp + cosine * vkq;
        if k == p || k == q {
            continue;
        }
        let akp = matrix[k][p];
        let akq = matrix[k][q];
        let new_kp = cosine * akp - sine * akq;
        let new_kq = sine * akp + cosine * akq;
        matrix[k][p] = new_kp;
        matrix[p][k] = new_kp;
        matrix[k][q] = new_kq;
        matrix[q][k] = new_kq;
    }
    matrix[p][p] = cosine * cosine * app - 2.0 * sine * cosine * apq + sine * sine * aqq;
    matrix[q][q] = sine * sine * app + 2.0 * sine * cosine * apq + cosine * cosine * aqq;
    matrix[p][q] = 0.0;
    matrix[q][p] = 0.0;
}

fn is_finite(matrix: Rows) -> bool {
    matrix.into_iter().flatten().all(f64::is_finite)
}
