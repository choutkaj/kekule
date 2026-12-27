//! Where a [`super::StructureSet`] keeps its geometries: in memory, or in a
//! file that a higher module reads.

use std::any::Any;
use std::fmt;

use super::{Geometry, StructureSetReadError};

/// The geometries of a set.
pub(crate) enum Storage {
    /// Held in memory, lent by reference; reading them cannot fail.
    Memory(Vec<Geometry>),
    /// Read on demand from a file, such as an indexed trajectory
    /// ([`IndexedFile`](crate::traj::io::IndexedFile)).
    File(Box<dyn FileGeometries>),
}

impl Storage {
    /// The number of geometries stored.
    pub(crate) fn geometry_count(&self) -> usize {
        match self {
            Self::Memory(geometries) => geometries.len(),
            Self::File(file) => file.geometry_count(),
        }
    }
}

impl Clone for Storage {
    fn clone(&self) -> Self {
        match self {
            Self::Memory(geometries) => Self::Memory(geometries.clone()),
            Self::File(file) => Self::File(file.clone_box()),
        }
    }
}

impl fmt::Debug for Storage {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Memory(geometries) => formatter.debug_tuple("Memory").field(geometries).finish(),
            Self::File(file) => formatter.debug_tuple("File").field(file).finish(),
        }
    }
}

/// Geometries that a set reads from a file. `structure` depends on no codec,
/// so the trajectory module that opens the file implements it.
pub(crate) trait FileGeometries: fmt::Debug + Send + Sync + Any {
    /// The number of geometries in the file's index.
    fn geometry_count(&self) -> usize;

    /// Reads geometry `index`, which is below [`Self::geometry_count`].
    fn read(&self, index: usize) -> Result<Geometry, StructureSetReadError>;

    /// A clone that shares the file and reads nothing.
    fn clone_box(&self) -> Box<dyn FileGeometries>;

    /// The implementor, for its own module to reach.
    fn as_any(&self) -> &dyn Any;

    /// The implementor, mutably, for its own module to reach.
    fn as_any_mut(&mut self) -> &mut dyn Any;
}
