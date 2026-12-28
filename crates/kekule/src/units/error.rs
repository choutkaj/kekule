//! The one error of units.

use super::Unit;
use std::fmt;

/// A unit could not be created, converted or composed.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum UnitError {
    /// A unit scale is not finite and positive.
    InvalidScale(f64),
    /// The units have different dimensions.
    IncompatibleUnits {
        /// The unit converted from.
        from: Unit,
        /// The unit converted to.
        to: Unit,
    },
    /// The conversion ratio overflowed or underflowed to zero.
    UnrepresentableConversion {
        /// The unit converted from.
        from: Unit,
        /// The unit converted to.
        to: Unit,
    },
    /// A composed dimension exponent does not fit in an `i32`.
    DimensionOverflow,
}

impl fmt::Display for UnitError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidScale(scale) => write!(
                formatter,
                "The unit scale {scale} is not positive or not finite."
            ),
            Self::IncompatibleUnits { from, to } => write!(
                formatter,
                "Cannot convert {from} to {to}. Their dimensions are {} and {}.",
                from.dimension, to.dimension
            ),
            Self::UnrepresentableConversion { from, to } => write!(
                formatter,
                "The conversion factor from {from} to {to} is not finite."
            ),
            Self::DimensionOverflow => {
                formatter.write_str("A dimension exponent of the composed unit overflows.")
            }
        }
    }
}

impl std::error::Error for UnitError {}
