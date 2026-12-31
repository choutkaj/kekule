//! Bond orders, formal charges and hydrogen counts assigned from coordinates
//! and connectivity, over plain arrays: atomic numbers, positions in ångström
//! and index pairs.
//!
//! Each atom has a penalty for every formal charge and hydrogen count it may
//! take at a given sum of bond orders ([`states`]), and each bond one for
//! every order its length and torsions allow ([`kernel`]). [`search`] finds
//! the assignment of least total penalty exactly, by a dynamic programme over
//! the bonds in breadth-first order whose states are the valence each
//! frontier atom still has to receive. [`reference`] holds the bond lengths
//! and [`shape`] the geometry of one atom. The public operation and its
//! documentation are in `crate::bond_orders`.

mod chemistry;
mod kernel;
mod reference;
mod search;
mod shape;
mod states;

pub(crate) use kernel::{
    assign as assign_orders_from_geometry, Alternative as GeometryAlternative,
    InputAtom as GeometryAtom, InputOrder as GeometryBond, Output as GeometryAssignment,
    Settings as GeometrySettings,
};

#[cfg(test)]
mod tests;
