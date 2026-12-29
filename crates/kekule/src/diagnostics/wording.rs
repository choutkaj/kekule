//! The wording that the write failures of several formats share.
use std::fmt;

use super::GeometryField;
use crate::molecule::BondOrder;

/// The sentence for the `field` of a geometry that `format` cannot carry: of
/// the 1-based geometry `geometry` of a set, or of a lone geometry for `None`.
/// Set properties belong to the whole set.
pub(crate) fn unrepresentable_state(
    format: impl std::fmt::Display,
    field: GeometryField,
    geometry: Option<usize>,
) -> String {
    match (field, geometry) {
        (GeometryField::SetProperties, _) => {
            let verb = field.verb();
            format!("The {field} {verb} no {format} representation.")
        }
        (field, Some(geometry)) => {
            let verb = field.verb();
            format!("The {field} of geometry {geometry} {verb} no {format} representation.")
        }
        (field, None) => {
            let verb = field.verb();
            format!("The {field} of the geometry {verb} no {format} representation.")
        }
    }
}

/// The name of a bond order in a sentence, such as `double` in `the double
/// order of bond 3`.
pub(crate) fn bond_order_name(order: BondOrder) -> &'static str {
    match order {
        BondOrder::Zero => "zero",
        BondOrder::Single => "single",
        BondOrder::Double => "double",
        BondOrder::Triple => "triple",
        BondOrder::Quadruple => "quadruple",
        BondOrder::Dative => "dative",
    }
}

/// A formal charge in e with its sign, such as `+1`; zero is `0`.
pub(crate) struct Signed(pub(crate) i8);

impl fmt::Display for Signed {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.0 {
            0 => formatter.write_str("0"),
            charge => write!(formatter, "{charge:+}"),
        }
    }
}
