use super::*;
use crate::molecule::{StereoElementId, StereoGroupId};
use crate::query::{QueryAtomId, QueryBondId};
use crate::topology::{AtomIndex, BondIndex, ChainIndex, ResidueIndex};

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
    check_boundary::<QueryAtomId>(Countable::Atom);
    check_boundary::<QueryBondId>(Countable::Bond);
    check_boundary::<ChainIndex>(Countable::Chain);
    check_boundary::<ResidueIndex>(Countable::Residue);
}

