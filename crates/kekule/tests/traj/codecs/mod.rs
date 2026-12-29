//! XYZ, DCD, TRR and XTC readers and writers.

mod dcd;
mod frame_state;
mod trr;
mod writers;
mod xtc;
mod xyz;
mod xyz_unordered_sets;

use std::sync::Arc;

use kekule::structure::{Geometry, Positions};
use kekule::topology::Topology;

/// A geometry of `topology` with every atom at the origin and no
/// optional state, for a test to fill.
pub(super) fn blank(topology: &Arc<Topology>) -> Geometry {
    Geometry::new(Positions::zeros(topology.atom_count()))
}
