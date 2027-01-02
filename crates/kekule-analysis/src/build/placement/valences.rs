//! Builder valence states: the valences an atom takes per element and
//! formal charge, from which its hydrogen count follows.
use crate::diagnostics::{AnalysisError, AnalysisErrorKind};
use kekule_core::molecule::Element;
use kekule_core::topology::AtomIndex;
use std::fmt;

/// The formal charges of each builder element, ascending, by atomic number.
const CHARGES: &[(u8, &[i8])] = &[
    (1, &[0]),
    (5, &[-1, 0]),
    (6, &[-1, 0, 1]),
    (7, &[-1, 0, 1]),
    (8, &[-1, 0, 1]),
    (9, &[-1, 0]),
    (14, &[0]),
    (15, &[0, 1]),
    (16, &[-1, 0, 1, 2]),
    (17, &[-1, 0]),
    (34, &[-1, 0, 1, 2]),
    (35, &[-1, 0]),
    (53, &[-1, 0]),
];

/// The valences of each builder state, ascending: the octet's for second-row
/// elements, the expanded ones of phosphorus, sulfur, and selenium in their
/// neutral states, four for the sulfur and selenium dications of a
/// charge-separated sulfone, and none for a halide.
const VALENCES: &[(u8, i8, &[u8])] = &[
    (1, 0, &[1]),
    (5, -1, &[4]),
    (5, 0, &[3]),
    (6, -1, &[3]),
    (6, 0, &[4]),
    (6, 1, &[3]),
    (7, -1, &[2]),
    (7, 0, &[3]),
    (7, 1, &[4]),
    (8, -1, &[1]),
    (8, 0, &[2]),
    (8, 1, &[3]),
    (9, -1, &[0]),
    (9, 0, &[1]),
    (14, 0, &[4]),
    (15, 0, &[3, 5]),
    (15, 1, &[4]),
    (16, -1, &[1]),
    (16, 0, &[2, 4, 6]),
    (16, 1, &[3]),
    (16, 2, &[4]),
    (17, -1, &[0]),
    (17, 0, &[1]),
    (34, -1, &[1]),
    (34, 0, &[2, 4, 6]),
    (34, 1, &[3]),
    (34, 2, &[4]),
    (35, -1, &[0]),
    (35, 0, &[1]),
    (53, -1, &[0]),
    (53, 0, &[1]),
];

/// The formal charges a builder gives atoms of `element`, ascending, or
/// `None` outside the [builder's table](crate::build::placement#builder-valences).
/// Settling, [`builder_hydrogen_count`], and structure validation accept
/// these charges.
///
/// ```
/// use kekule::{molecule::Element, build::placement::builder_charges};
/// assert_eq!(builder_charges(Element::O), Some(&[-1, 0, 1][..]));
/// assert_eq!(builder_charges(Element::from_symbol("Fe").unwrap()), None);
/// ```
pub fn builder_charges(element: Element) -> Option<&'static [i8]> {
    CHARGES
        .iter()
        .find(|(number, _)| *number == element.atomic_number())
        .map(|(_, charges)| *charges)
}

/// The valences, ascending, of an atom of `element` with `formal_charge` in a
/// builder, or `None` when that is not a [builder
/// state](crate::build::placement#builder-valences).
///
/// ```
/// use kekule::{molecule::Element, build::placement::builder_valences};
/// assert_eq!(builder_valences(Element::S, 0), Some(&[2, 4, 6][..]));
/// assert_eq!(builder_valences(Element::N, 1), Some(&[4][..]));
/// assert_eq!(builder_valences(Element::O, 2), None);
/// ```
pub fn builder_valences(element: Element, formal_charge: i8) -> Option<&'static [u8]> {
    VALENCES
        .iter()
        .find(|(number, charge, _)| *number == element.atomic_number() && *charge == formal_charge)
        .map(|(_, _, valences)| *valences)
}

/// The hydrogens an atom of `element` with `formal_charge` takes in a
/// builder when `valence` is the bond orders to its other neighbors plus its
/// radical electrons: its lowest [builder valence](builder_valences) at or
/// above `valence`, less `valence`. The atom's own hydrogens do not count,
/// so a sulfur with two carbons takes none at charge 0 and one at +1.
///
/// ```
/// use kekule::{molecule::Element, build::placement::builder_hydrogen_count};
/// assert_eq!(builder_hydrogen_count(Element::C, 0, 1)?, 3);
/// assert_eq!(builder_hydrogen_count(Element::S, 0, 3)?, 1);
/// assert_eq!(builder_hydrogen_count(Element::N, 1, 0)?, 4);
/// assert!(builder_hydrogen_count(Element::C, 0, 5).is_err());
/// # Ok::<(), kekule::diagnostics::AnalysisError>(())
/// ```
///
/// # Errors
///
/// [`AnalysisErrorKind::UnknownBuilderElement`] outside the builder's table,
/// [`AnalysisErrorKind::UnsupportedBuilderCharge`] for a charge it does not
/// give the element, and [`AnalysisErrorKind::ExcessBuilderValence`] when
/// `valence` passes every valence of the state.
pub fn builder_hydrogen_count(
    element: Element,
    formal_charge: i8,
    valence: usize,
) -> Result<usize, AnalysisError> {
    let charges = builder_charges(element).ok_or_else(|| unknown_element(None, element))?;
    let valences = builder_valences(element, formal_charge)
        .ok_or_else(|| unsupported_charge(None, element, formal_charge, charges))?;
    valences
        .iter()
        .map(|allowed| usize::from(*allowed))
        .find(|allowed| *allowed >= valence)
        .map(|allowed| allowed - valence)
        .ok_or_else(|| excess_valence(None, element, formal_charge, valence, valences))
}

/// The largest builder valence of `element` with `formal_charge`, or `None`
/// outside the builder's states.
pub(crate) fn builder_max_valence(element: Element, formal_charge: i8) -> Option<usize> {
    builder_valences(element, formal_charge)
        .and_then(|valences| valences.last())
        .map(|valence| usize::from(*valence))
}

/// The sentence subject for `atom`: `Atom 3`, or `The atom` for none.
fn subject(atom: Option<AtomIndex>) -> String {
    match atom {
        Some(atom) => format!("Atom {}", atom.index()),
        None => "The atom".to_owned(),
    }
}

/// The error of an element outside the builder's table.
fn unknown_element(atom: Option<AtomIndex>, element: Element) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::UnknownBuilderElement { atom, element },
        format!(
            "{} is {}. {} has no builder valences.",
            subject(atom),
            element.symbol(),
            element.symbol()
        ),
    )
}

/// The error of a charge the builder does not give the element.
fn unsupported_charge(
    atom: Option<AtomIndex>,
    element: Element,
    formal_charge: i8,
    charges: &'static [i8],
) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::UnsupportedBuilderCharge {
            atom,
            element,
            formal_charge,
            charges,
        },
        format!(
            "{} is {} with charge {}. {} takes charge {}.",
            subject(atom),
            element.symbol(),
            Signed(formal_charge),
            element.symbol(),
            alternatives(&charges.iter().map(|c| Signed(*c)).collect::<Vec<_>>())
        ),
    )
}

/// The error of a valence past every valence of the state.
fn excess_valence(
    atom: Option<AtomIndex>,
    element: Element,
    formal_charge: i8,
    valence: usize,
    valences: &'static [u8],
) -> AnalysisError {
    let charge = if formal_charge == 0 {
        String::new()
    } else {
        format!(" with charge {}", Signed(formal_charge))
    };
    AnalysisError::new(
        AnalysisErrorKind::ExcessBuilderValence {
            atom,
            element,
            formal_charge,
            valence,
            valences,
        },
        format!(
            "{} has valence {valence}. {}{charge} takes valence {}.",
            subject(atom),
            element.symbol(),
            alternatives(valences)
        ),
    )
}

/// `error` of [`builder_hydrogen_count`] as a failure of draft atom `atom`,
/// named in its sentence.
pub(crate) fn about_atom(error: AnalysisError, atom: AtomIndex) -> AnalysisError {
    match *error.kind() {
        AnalysisErrorKind::UnknownBuilderElement { element, .. } => {
            unknown_element(Some(atom), element)
        }
        AnalysisErrorKind::UnsupportedBuilderCharge {
            element,
            formal_charge,
            charges,
            ..
        } => unsupported_charge(Some(atom), element, formal_charge, charges),
        AnalysisErrorKind::ExcessBuilderValence {
            element,
            formal_charge,
            valence,
            valences,
            ..
        } => excess_valence(Some(atom), element, formal_charge, valence, valences),
        _ => error,
    }
}

/// A charge with its sign, `0` without one.
struct Signed(i8);

impl fmt::Display for Signed {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.0 {
            0 => formatter.write_str("0"),
            charge => write!(formatter, "{charge:+}"),
        }
    }
}

/// Items joined as alternatives, such as `-1, 0 or +1`.
fn alternatives<T: fmt::Display>(items: &[T]) -> String {
    match items {
        [] => String::new(),
        [only] => only.to_string(),
        [rest @ .., last] => {
            let rest = rest.iter().map(ToString::to_string).collect::<Vec<_>>();
            format!("{} or {last}", rest.join(", "))
        }
    }
}

#[cfg(test)]
mod tests;
