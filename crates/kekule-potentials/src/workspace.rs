//! Caller-owned buffers for repeated evaluations.

use std::any::Any;
use std::fmt;

use kekule::diagnostics::{Countable, LengthMismatch};
use kekule::math::Vector3;
use kekule::structure::StructureView;
use kekule::units::{Quantity, CANONICAL_GRADIENT_UNIT};

use crate::potential::{max_norm, Energy, EvaluationError};

/// Reusable buffers for [`Potential::evaluate_into`](crate::Potential::evaluate_into).
///
/// A workspace belongs to the caller driving a series of evaluations, such as
/// an optimizer or a dynamics loop, and keeps their allocations alive between
/// calls: the gradient, a potential's own typed scratch, and one child
/// workspace per part of a composite potential. A potential stays immutable;
/// use one workspace per thread.
///
/// Callers read the result of the last successful evaluation with
/// [`Self::gradient`]. The other methods serve implementors of
/// [`Potential::evaluate_into`](crate::Potential::evaluate_into), whose
/// contract they follow.
#[derive(Default)]
pub struct Workspace {
    gradient: Vec<Vector3>,
    scratch: Option<Box<dyn Any + Send>>,
    parts: Vec<Workspace>,
}

impl fmt::Debug for Workspace {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Workspace")
            .field("atoms", &self.gradient.len())
            .field("scratch", &self.scratch.is_some())
            .field("parts", &self.parts)
            .finish()
    }
}

impl Workspace {
    /// An empty workspace; it allocates on first use.
    pub fn new() -> Self {
        Self::default()
    }

    /// The gradient `dE/dx` of the last successful
    /// [`Potential::evaluate_into`](crate::Potential::evaluate_into), in
    /// kJ/(mol nm), one vector per topology atom in dense order.
    ///
    /// After a failed evaluation its contents are unspecified.
    pub fn gradient(&self) -> Quantity<&[Vector3]> {
        Quantity::new(self.gradient.as_slice(), CANONICAL_GRADIENT_UNIT)
    }

    /// The largest per-atom norm of [`Self::gradient`], the usual
    /// convergence measure.
    pub fn max_gradient_norm(&self) -> Quantity<f64> {
        Quantity::new(max_norm(&self.gradient), CANONICAL_GRADIENT_UNIT)
    }

    /// Starts an evaluation: resizes the gradient to `atom_count` zero
    /// vectors and returns it for the potential to fill.
    ///
    /// The buffer is a bare slice in the canonical gradient unit, kJ/(mol nm).
    /// A potential that computes in other units converts before writing.
    pub fn begin(&mut self, atom_count: usize) -> &mut [Vector3] {
        self.gradient.clear();
        self.gradient.resize(atom_count, Vector3::zero());
        &mut self.gradient
    }

    /// Ends an evaluation: checks the gradient as [`Evaluation::new`] does
    /// and returns `energy` unchanged.
    ///
    /// Every successful
    /// [`Potential::evaluate_into`](crate::Potential::evaluate_into) returns
    /// the value of this call.
    ///
    /// # Errors
    ///
    /// - [`EvaluationError::GradientCountMismatch`] unless the gradient has
    ///   one vector per atom of `structure`.
    /// - [`EvaluationError::NonFiniteGradient`] naming the first atom whose
    ///   gradient is not finite.
    ///
    /// [`Evaluation::new`]: crate::Evaluation::new
    pub fn finish(
        &self,
        structure: StructureView<'_>,
        energy: Energy,
    ) -> Result<Energy, EvaluationError> {
        check_gradient(structure, &self.gradient)?;
        Ok(energy)
    }

    /// This potential's typed scratch, such as a neighbor list.
    ///
    /// The scratch is created with `T::default()` on first use, and replaced
    /// by `T::default()` when it holds another type, for example after the
    /// workspace served a different potential. Its contents may come from
    /// any earlier evaluation, including one by another potential of the
    /// same type, so a potential checks them against its own parameters and
    /// the current structure, or rebuilds them.
    pub fn scratch<T: Default + Send + 'static>(&mut self) -> &mut T {
        let scratch = self.scratch.get_or_insert_with(|| Box::new(T::default()));
        if !scratch.is::<T>() {
            *scratch = Box::new(T::default());
        }
        scratch
            .downcast_mut::<T>()
            .expect("the scratch holds a T after replacement")
    }

    /// The child workspace of part `index` of a composite potential, created
    /// empty on first use.
    pub fn part(&mut self, index: usize) -> &mut Workspace {
        if self.parts.len() <= index {
            self.parts.resize_with(index + 1, Workspace::new);
        }
        &mut self.parts[index]
    }

    /// Adds the gradient of child `index` to this workspace's gradient.
    pub(crate) fn add_part_gradient(
        &mut self,
        structure: StructureView<'_>,
        index: usize,
    ) -> Result<(), EvaluationError> {
        let child = &self.parts[index].gradient;
        if child.len() != self.gradient.len() {
            return Err(count_mismatch(structure, child.len()));
        }
        for (total, part) in self.gradient.iter_mut().zip(child) {
            *total += *part;
        }
        Ok(())
    }

    /// Takes the gradient out, leaving the buffer empty.
    pub(crate) fn take_gradient(&mut self) -> Vec<Vector3> {
        std::mem::take(&mut self.gradient)
    }
}

/// Checks a gradient's count and finiteness for `structure`.
pub(crate) fn check_gradient(
    structure: StructureView<'_>,
    gradient: &[Vector3],
) -> Result<(), EvaluationError> {
    if gradient.len() != structure.atom_count() {
        return Err(count_mismatch(structure, gradient.len()));
    }
    if let Some(index) = gradient.iter().position(|g| !g.is_finite()) {
        return Err(EvaluationError::NonFiniteGradient {
            atom: structure.topology().atom_ids()[index],
        });
    }
    Ok(())
}

fn count_mismatch(structure: StructureView<'_>, found: usize) -> EvaluationError {
    EvaluationError::GradientCountMismatch(LengthMismatch::new(
        Countable::Gradient,
        structure.atom_count(),
        found,
    ))
}
