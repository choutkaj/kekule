use crate::diagnostics::{Countable, LengthMismatch};
use std::sync::Arc;

use crate::math::Vector3;
use crate::structure::DenseArrayError;

/// Dense vectors in one fixed unit, shared by clones until one is
/// written.
#[derive(Debug, Clone, PartialEq)]
struct DenseVectors {
    values: Arc<Vec<Vector3>>,
}

impl DenseVectors {
    fn new(values: Vec<Vector3>) -> Result<Self, DenseArrayError> {
        if let Some(index) = values.iter().position(|vector| !vector.is_finite()) {
            return Err(DenseArrayError::NonFinite { index });
        }
        Ok(Self {
            values: Arc::new(values),
        })
    }

    fn select(&self, rows: &[usize]) -> Self {
        if crate::structure::positions::is_identity(rows, self.values.len()) {
            return self.clone();
        }
        Self {
            values: Arc::new(rows.iter().map(|row| self.values[*row]).collect()),
        }
    }

    fn set_all(&mut self, source: &[Vector3]) -> Result<(), DenseArrayError> {
        if source.len() != self.values.len() {
            return Err(DenseArrayError::CountMismatch(LengthMismatch::new(
                Countable::Row,
                self.values.len(),
                source.len(),
            )));
        }
        if let Some(index) = source.iter().position(|vector| !vector.is_finite()) {
            return Err(DenseArrayError::NonFinite { index });
        }
        Arc::make_mut(&mut self.values).copy_from_slice(source);
        Ok(())
    }

    fn rotated(&self, rotate: impl Fn(Vector3) -> Vector3) -> Result<Self, DenseArrayError> {
        let mut rotated = Self {
            values: Arc::new(self.values.as_ref().clone()),
        };
        rotated.rotate_in_place(rotate)?;
        Ok(rotated)
    }

    fn rotate_in_place(
        &mut self,
        rotate: impl Fn(Vector3) -> Vector3,
    ) -> Result<(), DenseArrayError> {
        for (index, vector) in Arc::make_mut(&mut self.values).iter_mut().enumerate() {
            *vector = rotate(*vector);
            if !vector.is_finite() {
                return Err(DenseArrayError::NonFinite { index });
            }
        }
        Ok(())
    }
}

macro_rules! vector_array {
    ($name:ident, $doc:literal) => {
        #[doc = $doc]
        ///
        /// Values are stored in dense atom order and carry
        /// no topology. Clones share the values until one of them is written,
        /// as for [`Positions`](super::Positions).
        #[derive(Debug, Clone, PartialEq)]
        pub struct $name(DenseVectors);

        impl $name {
            /// Takes dense vectors in the unit above, checking that every
            /// one is finite. A `Vec` keeps its allocation.
            ///
            /// # Errors
            ///
            /// Returns [`DenseArrayError::NonFinite`] for the first non-finite
            /// vector.
            pub fn new(values: impl Into<Vec<Vector3>>) -> Result<Self, DenseArrayError> {
                Ok(Self(DenseVectors::new(values.into())?))
            }

            /// Creates `len` zero vectors.
            pub fn zeros(len: usize) -> Self {
                Self(DenseVectors {
                    values: Arc::new(vec![Vector3::zero(); len]),
                })
            }

            /// Number of per-atom vectors.
            pub fn len(&self) -> usize {
                self.0.values.len()
            }

            /// Whether the array holds no vectors.
            pub fn is_empty(&self) -> bool {
                self.0.values.is_empty()
            }

            /// Borrows the dense vectors.
            pub fn values(&self) -> &[Vector3] {
                self.0.values.as_slice()
            }

            /// Consumes the container, returning its vector, without
            /// copying unless a clone shares it.
            pub fn into_values(self) -> Vec<Vector3> {
                Arc::unwrap_or_clone(self.0.values)
            }

            /// Replaces every vector without changing the length.
            ///
            /// The array is unchanged when an error is returned.
            ///
            /// # Errors
            ///
            /// Returns [`DenseArrayError::CountMismatch`] when the length
            /// differs and [`DenseArrayError::NonFinite`] for the first
            /// non-finite vector.
            pub fn set_all(&mut self, values: &[Vector3]) -> Result<(), DenseArrayError> {
                self.0.set_all(values)
            }

            pub(crate) fn select(&self, rows: &[usize]) -> Self {
                Self(self.0.select(rows))
            }

            pub(crate) fn rotated(
                &self,
                rotate: impl Fn(Vector3) -> Vector3,
            ) -> Result<Self, DenseArrayError> {
                Ok(Self(self.0.rotated(rotate)?))
            }

            /// Rotates every vector in place. On failure some vectors are
            /// rotated, so the caller drops the array.
            pub(crate) fn rotate_in_place(
                &mut self,
                rotate: impl Fn(Vector3) -> Vector3,
            ) -> Result<(), DenseArrayError> {
                self.0.rotate_in_place(rotate)
            }
        }
    };
}

vector_array!(Velocities, "Dense per-atom velocities, in nm/ps.");
vector_array!(Forces, "Dense per-atom forces, in kJ/(mol·nm).");
