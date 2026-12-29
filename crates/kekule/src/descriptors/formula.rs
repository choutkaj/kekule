//! Hill-ordered molecular formulas.

use super::MolecularDescriptorError;
use crate::molecule::{Element, UnknownHydrogenCount};
use crate::topology::Topology;
use crate::topology::AtomIndex;
use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::fmt;

/// A stable, structured molecular formula.
///
/// Terms are stored in Hill order and keep unlabeled and isotope-labeled atoms
/// separate. The aggregate formal charge is the sum over all live atoms.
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

/// Constructs the structured molecular formula, every hydrogen included.
///
/// # Errors
///
/// [`MolecularDescriptorError::UnknownHydrogenCount`] for an inferred count
/// without installed valence perception, and
/// [`MolecularDescriptorError::CountOverflow`] when a count exceeds `u64`.
pub fn molecular_formula(
    molecule: &Topology,
) -> Result<MolecularFormula, MolecularDescriptorError> {
    let mut counts = BTreeMap::new();
    visit_constituents(molecule, |_, element, isotope, count| {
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
        formal_charge: molecule.formal_charge(),
    })
}

pub(super) fn add_count(
    counts: &mut BTreeMap<(Element, Option<u16>), u64>,
    element: Element,
    isotope: Option<u16>,
    count: u64,
) -> Result<(), MolecularDescriptorError> {
    let entry = counts.entry((element, isotope)).or_default();
    *entry = entry
        .checked_add(count)
        .ok_or(MolecularDescriptorError::CountOverflow {
            element,
            mass_number: isotope,
        })?;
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
    molecule: &Topology,
    mut visit: impl FnMut(AtomIndex, Element, Option<u16>, u64) -> Result<(), MolecularDescriptorError>,
) -> Result<(), MolecularDescriptorError> {
    let graph = molecule;
    let hydrogen = Element::from_atomic_number(1).expect("hydrogen is a supported element");
    for (atom_id, atom) in graph.atoms() {
        visit(
            atom_id,
            atom.element,
            atom.isotope.map(std::num::NonZero::get),
            1,
        )?;
        let implicit = graph.implicit_hydrogens(atom_id).ok_or(
            MolecularDescriptorError::UnknownHydrogenCount(UnknownHydrogenCount::new(atom_id)),
        )?;
        if implicit != 0 {
            // At most two u8 contributions, widened by the public count API.
            visit(atom_id, hydrogen, None, implicit as u64)?;
        }
    }
    Ok(())
}
