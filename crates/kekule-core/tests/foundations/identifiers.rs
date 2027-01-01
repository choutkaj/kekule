//! Identifier spaces: each checks the boundary of its `u32` width.

use kekule_core::diagnostics::{CapacityExceeded, Countable};
use kekule_core::fixed_u32_id::{checked_id, FixedId};
use kekule_core::stereo::{StereoElementId, StereoGroupId};
use kekule_core::topology::{AtomIndex, BondIndex, ChainIndex, ResidueIndex};

const MAX_SLOT: usize = u32::MAX as usize;
const FIRST_UNSUPPORTED_SLOT: usize = MAX_SLOT + 1;

fn check_boundary<T: FixedId + std::fmt::Debug>(kind: Countable) {
    assert_eq!(checked_id::<T>(MAX_SLOT, kind), Ok(T::new(u32::MAX)));
    assert_eq!(
        checked_id::<T>(FIRST_UNSUPPORTED_SLOT, kind),
        Err(CapacityExceeded::new(kind))
    );
}

#[test]
fn every_identifier_space_checks_its_boundary() {
    check_boundary::<AtomIndex>(Countable::Atom);
    check_boundary::<BondIndex>(Countable::Bond);
    check_boundary::<StereoElementId>(Countable::StereoElement);
    check_boundary::<StereoGroupId>(Countable::StereoGroup);
    check_boundary::<ChainIndex>(Countable::Chain);
    check_boundary::<ResidueIndex>(Countable::Residue);
}
