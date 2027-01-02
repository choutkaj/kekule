//! Hill-ordered molecular formulas.
use super::input::{DescriptorInput, Scope};
use crate::perception::{Perceived, Perception};

use super::error::count_overflow;
use crate::diagnostics::ChemistryError;
use kekule_core::topology::AtomIndex;
use kekule_core::{diagnostics::UnknownHydrogenCount, molecule::Element};
use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::fmt;

/// A molecular formula, its terms in Hill order with unlabeled and
/// isotope-labeled atoms kept apart, and the formal charge summed over all
/// live atoms.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MolecularFormula {
    pub(super) terms: Vec<FormulaTerm>,
    pub(super) formal_charge: i64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct FormulaTerm {
    pub(super) element: Element,
    pub(super) isotope: Option<u16>,
    pub(super) count: u64,
}

impl MolecularFormula {
    /// Returns the total count of an element across unlabeled and labeled terms.
    pub fn count(&self, element: Element) -> u64 {
        self.terms
            .iter()
            .filter(|term| term.element == element)
            .map(|term| term.count)
            .sum()
    }

    /// Returns the count of an unlabeled element.
    pub fn unlabeled_count(&self, element: Element) -> u64 {
        self.terms
            .iter()
            .find(|term| term.element == element && term.isotope.is_none())
            .map_or(0, |term| term.count)
    }

    /// Returns the count of one explicitly labeled isotope.
    pub fn isotope_count(&self, element: Element, mass_number: u16) -> u64 {
        self.terms
            .iter()
            .find(|term| term.element == element && term.isotope == Some(mass_number))
            .map_or(0, |term| term.count)
    }

    /// Iterates `(element, isotope, count)` terms in stable Hill order.
    pub fn terms(&self) -> impl ExactSizeIterator<Item = (Element, Option<u16>, u64)> + '_ {
        self.terms
            .iter()
            .map(|term| (term.element, term.isotope, term.count))
    }

    /// Returns the aggregate asserted formal charge.
    pub const fn formal_charge(&self) -> i64 {
        self.formal_charge
    }

    /// Returns whether the formula contains no atoms or hydrogen declarations.
    pub fn is_empty(&self) -> bool {
        self.terms.is_empty()
    }
}

impl fmt::Display for MolecularFormula {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        for term in &self.terms {
            match term.isotope {
                Some(mass_number) => write!(formatter, "[{mass_number}{}]", term.element.symbol())?,
                None => formatter.write_str(term.element.symbol())?,
            }
            if term.count != 1 {
                write!(formatter, "{}", term.count)?;
            }
        }
        match self.formal_charge.cmp(&0) {
            Ordering::Greater => {
                formatter.write_str("+")?;
                if self.formal_charge != 1 {
                    write!(formatter, "{}", self.formal_charge)?;
                }
            }
            Ordering::Less => {
                formatter.write_str("-")?;
                let magnitude = self.formal_charge.unsigned_abs();
                if magnitude != 1 {
                    write!(formatter, "{magnitude}")?;
                }
            }
            Ordering::Equal => {}
        }
        Ok(())
    }
}

/// The molecular formula of a topology or one of its molecules
/// ([`DescriptorInput`]), every hydrogen included.
///
/// # Errors
///
/// [`TopologyMismatch`](crate::diagnostics::ChemistryErrorKind::TopologyMismatch)
/// when `perception` was computed for another topology than the input's.
/// Otherwise:
///
/// [`UnknownHydrogenCount`](crate::diagnostics::ChemistryErrorKind::UnknownHydrogenCount)
/// for an inferred count whose valence the perception lacks, and
/// [`CountOverflow`](crate::diagnostics::ChemistryErrorKind::CountOverflow)
/// when a count exceeds `u64`.
pub fn molecular_formula<'a>(
    input: impl DescriptorInput<'a>,
    perception: &Perception,
) -> Result<MolecularFormula, ChemistryError> {
    let scope = Scope::of(input);
    let molecule = Perceived::paired(scope.topology, perception)?;
    let mut counts = BTreeMap::new();
    visit_constituents(molecule, scope, |_, element, isotope, count| {
        add_count(&mut counts, element, isotope, count)
    })?;

    let contains_carbon = counts.keys().any(|(element, _)| element.symbol() == "C");
    let mut terms = counts
        .into_iter()
        .map(|((element, isotope), count)| FormulaTerm {
            element,
            isotope,
            count,
        })
        .collect::<Vec<_>>();
    terms.sort_by(|left, right| hill_term_cmp(*left, *right, contains_carbon));

    Ok(MolecularFormula {
        terms,
        formal_charge: scope.formal_charge(),
    })
}

pub(super) fn add_count(
    counts: &mut BTreeMap<(Element, Option<u16>), u64>,
    element: Element,
    isotope: Option<u16>,
    count: u64,
) -> Result<(), ChemistryError> {
    let entry = counts.entry((element, isotope)).or_default();
    *entry = entry
        .checked_add(count)
        .ok_or_else(|| count_overflow(element, isotope))?;
    Ok(())
}

pub(super) fn hill_term_cmp(
    left: FormulaTerm,
    right: FormulaTerm,
    contains_carbon: bool,
) -> Ordering {
    hill_element_key(left.element, contains_carbon)
        .cmp(&hill_element_key(right.element, contains_carbon))
        .then_with(|| left.isotope.cmp(&right.isotope))
}

pub(super) fn hill_element_key(element: Element, contains_carbon: bool) -> (u8, &'static str) {
    let symbol = element.symbol();
    if contains_carbon {
        match symbol {
            "C" => (0, ""),
            "H" => (1, ""),
            _ => (2, symbol),
        }
    } else {
        (0, symbol)
    }
}

pub(super) fn visit_constituents(
    molecule: Perceived<'_>,
    scope: Scope<'_>,
    mut visit: impl FnMut(AtomIndex, Element, Option<u16>, u64) -> Result<(), ChemistryError>,
) -> Result<(), ChemistryError> {
    let graph = molecule;
    let hydrogen = Element::from_atomic_number(1).expect("hydrogen is a supported element");
    for (atom_id, atom) in graph.atoms() {
        if !scope.contains_atom(atom_id) {
            continue;
        }
        visit(
            atom_id,
            atom.element(),
            atom.isotope().map(std::num::NonZero::get),
            1,
        )?;
        let implicit = graph.implicit_hydrogens(atom_id).ok_or_else(|| {
            ChemistryError::unknown_hydrogen_count(UnknownHydrogenCount::new(atom_id))
        })?;
        if implicit != 0 {
            // At most two u8 contributions, widened by the public count API.
            visit(atom_id, hydrogen, None, implicit as u64)?;
        }
    }
    Ok(())
}
