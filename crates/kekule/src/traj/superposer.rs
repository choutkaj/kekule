//! Streaming superposition of buffered frames.

use crate::alignment::{
    sealed, AlignmentError, AlignmentOptions, FitAtoms, RigidAlignment, Superpose,
};
use crate::structure::StructureView;

use crate::traj::FrameBuffer;

impl sealed::Sealed for FrameBuffer {}

/// A buffered frame is superposed with
/// [`superpose`](crate::alignment::superpose) onto a borrowed view, through
/// the kernel that superposes a structure set. Its positions, cell,
/// velocities and forces transform together, and the buffer changes only
/// when the complete transformed frame is valid. To keep a reference while
/// reusing its input buffer, retain it first, for example with
/// `buffer.frame_view().to_structure()`.
///
/// ```no_run
/// use kekule::alignment::{superpose, AlignmentError};
/// use kekule::structure::AsStructureView;
/// use kekule::topology::AtomSelection;
/// use kekule::traj::TrajectoryReader;
/// # fn fit(reader: &mut impl TrajectoryReader) -> Result<(), Box<dyn std::error::Error>> {
/// let mut buffer = reader.frame_buffer();
/// reader.read_next(&mut buffer)?;
/// let reference = buffer.frame_view().to_structure();
/// let atoms = AtomSelection::all(reference.shared_topology());
/// let mut index = 1;
/// while reader.read_next(&mut buffer)? {
///     let fit = superpose(&mut buffer, reference.as_structure_view(), &atoms, Default::default())
///         .map_err(|source| AlignmentError::Item { index, source: Box::new(source) })?;
///     # let _ = fit;
///     index += 1;
/// }
/// # Ok(())
/// # }
/// ```
impl<'a> Superpose<'a> for FrameBuffer {
    type Reference = StructureView<'a>;
    type Report = RigidAlignment;

    fn superpose(
        &mut self,
        reference: StructureView<'a>,
        atoms: FitAtoms<'a>,
        options: AlignmentOptions<'_>,
        _: sealed::Token,
    ) -> Result<RigidAlignment, AlignmentError> {
        let alignment = crate::alignment::fit(self.as_structure_view(), reference, atoms, options)?;
        self.geometry_mut()
            .apply_rigid_transform(&alignment.transform())
            .map_err(AlignmentError::Transform)?;
        Ok(alignment)
    }
}
