//! The wording that messages share: counts with thousands separators and
//! the wording of write failures of several formats.
use std::fmt;

use super::GeometryField;
use crate::molecule::BondOrder;

/// The sentence for the `field` of a geometry that `format` cannot carry: of
/// the 1-based geometry `geometry` of a set, or of a lone geometry for `None`.
/// Set properties belong to the whole set.
pub fn unrepresentable_state(
    format: impl std::fmt::Display,
    field: GeometryField,
    geometry: Option<usize>,
) -> String {
    let verb = field.verb();
    let remedy = omit_remedy(field);
    match (field, geometry) {
        (GeometryField::SetProperties | GeometryField::TopologyProperties, _) => {
            format!("The {field} {verb} no {format} representation. {remedy}")
        }
        (_, Some(geometry)) => format!(
            "The {field} of geometry {geometry} {verb} no {format} representation. {remedy}"
        ),
        (_, None) => {
            format!("The {field} of the geometry {verb} no {format} representation. {remedy}")
        }
    }
}

/// The action that writes the rest of a geometry whose `field` a format
/// cannot carry.
pub fn omit_remedy(field: GeometryField) -> &'static str {
    if field.verb() == "have" {
        "Allow omitting them to write the rest."
    } else {
        "Allow omitting it to write the rest."
    }
}

/// The name of a bond order in a sentence, such as `double` in `the double
/// order of bond 3`.
pub fn bond_order_name(order: BondOrder) -> &'static str {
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
#[derive(Debug, Clone, Copy)]
pub struct Signed(pub i8);

impl fmt::Display for Signed {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.0 {
            0 => formatter.write_str("0"),
            charge => write!(formatter, "{charge:+}"),
        }
    }
}

/// A count written with thousands separators, such as `69,248,000`.
#[derive(Debug, Clone, Copy)]
pub struct Count(pub usize);

impl fmt::Display for Count {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        let digits = self.0.to_string();
        let lead = digits.len() % 3;
        for (index, digit) in digits.char_indices() {
            if index != 0 && index % 3 == lead {
                formatter.write_str(",")?;
            }
            write!(formatter, "{digit}")?;
        }
        Ok(())
    }
}
