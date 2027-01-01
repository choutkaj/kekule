//! The crate's `u32` identifier types: the `fixed_u32_id!` macro that defines
//! them, the [`FixedId`] trait generic code builds them through, and checked
//! ID allocation.

use crate::diagnostics::{CapacityExceeded, Countable};

/// An identifier defined by `fixed_u32_id!`: its inherent `new`, `raw`, and
/// `index` for generic code, and `from_index` for the crate.
#[doc(hidden)]
pub trait FixedId: Copy + Ord {
    fn new(raw: u32) -> Self;
    fn raw(self) -> u32;
    fn index(self) -> usize {
        self.raw() as usize
    }
    /// The ID at a position its owner already holds; allocation checked it
    /// with [`checked_id`].
    fn from_index(index: usize) -> Self {
        Self::new(u32::try_from(index).expect("held positions fit their identifier width"))
    }
}

/// Defines a `u32` identifier type; exported for the other kekule crates,
/// not part of the API.
#[doc(hidden)]
#[macro_export]
macro_rules! fixed_u32_id {
    ($(#[$meta:meta])* $name:ident) => {
        $(#[$meta])*
        #[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
        pub struct $name(u32);

        impl $name {
            /// Wraps a raw value. Nothing is validated here; a lookup with a
            /// value its owner does not hold returns `None`.
            pub const fn new(raw: u32) -> Self {
                Self(raw)
            }

            /// Returns the raw value, this identifier's encoding for
            /// persistence: `new(id.raw())` restores `id`. The encoding is
            /// stable from 1.0.
            pub const fn raw(self) -> u32 {
                self.0
            }

            /// Returns the raw value as a `usize` position.
            pub const fn index(self) -> usize {
                self.0 as usize
            }
        }

        /// The identifier at a `usize` position; fails past `u32::MAX`.
        impl TryFrom<usize> for $name {
            type Error = std::num::TryFromIntError;

            fn try_from(index: usize) -> Result<Self, Self::Error> {
                u32::try_from(index).map(Self)
            }
        }

        impl $crate::fixed_u32_id::FixedId for $name {
            fn new(raw: u32) -> Self {
                Self(raw)
            }
            fn raw(self) -> u32 {
                self.0
            }
        }
    };
    ($(#[$meta:meta])* $name:ident, $display:literal) => {
        $crate::fixed_u32_id!($(#[$meta])* $name);

        impl std::fmt::Display for $name {
            fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                write!(formatter, concat!($display, " {}"), self.0)
            }
        }
    };
}

/// The ID at position `index`, which a collection of `index` items allocates
/// next.
#[doc(hidden)]
pub fn checked_id<T: FixedId>(index: usize, kind: Countable) -> Result<T, CapacityExceeded> {
    u32::try_from(index)
        .map(T::new)
        .map_err(|_| CapacityExceeded::new(kind))
}

#[cfg(all(test, target_pointer_width = "64"))]
mod tests;
