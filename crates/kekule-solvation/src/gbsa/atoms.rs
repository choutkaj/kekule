//! The radii and screening factors of the atoms.

use kekule_core::molecule::{Atom, Element, VanDerWaalsRadiusSource};
use kekule_core::topology::Topology;

const HYDROGEN: u8 = 1;
const NITROGEN: u8 = 7;

/// What the model reads of an atom.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct AtomValues {
    /// The intrinsic radius, nm.
    pub(super) radius: f64,
    /// The factor on the reduced radius with which the atom descreens others.
    pub(super) screening: f64,
    /// Whether the model's authors give no radius for the element, so that it
    /// is a tabulated van der Waals radius.
    pub(super) approximated: bool,
}

/// The values of every atom by index, or `None` for an element without any
/// radius.
pub(super) fn values(molecule: &Topology) -> Vec<Option<AtomValues>> {
    molecule
        .atoms()
        .map(|(id, atom)| {
            let on_nitrogen = || {
                molecule
                    .neighbors(id)
                    .expect("atom indices come from this topology")
                    .filter_map(|other| molecule.atom(other))
                    .any(|other| atomic_number(other) == NITROGEN)
            };
            let standard = match atomic_number(atom) {
                HYDROGEN if on_nitrogen() => Some(0.13),
                other => standard_radius(other),
            };
            let radius = standard.or_else(|| tabulated_radius(atom.element()))?;
            Some(AtomValues {
                radius,
                screening: screening(atomic_number(atom)),
                approximated: standard.is_none(),
            })
        })
        .collect()
}

fn atomic_number(atom: &Atom) -> u8 {
    atom.element().atomic_number()
}

/// The mbondi2 radii in nm, which the OBC models were developed with, but for
/// hydrogen on nitrogen. Amber and OpenMM give every other element 0.15 nm.
fn standard_radius(atomic_number: u8) -> Option<f64> {
    Some(match atomic_number {
        HYDROGEN => 0.12,
        6 => 0.17,
        NITROGEN => 0.155,
        8 | 9 => 0.15,
        14 => 0.21,
        15 => 0.185,
        16 => 0.18,
        17 => 0.17,
        _ => return None,
    })
}

/// Bondi's radius, or Alvarez's for an element without one, in nm.
fn tabulated_radius(element: Element) -> Option<f64> {
    element
        .van_der_waals_radius(VanDerWaalsRadiusSource::Bondi)
        .or_else(|| element.van_der_waals_radius(VanDerWaalsRadiusSource::Alvarez))
        .map(|radius| radius.as_nm())
}

/// The screening factors of Hawkins, Cramer and Truhlar as Amber and OpenMM
/// use them, 0.8 for every element without one.
fn screening(atomic_number: u8) -> f64 {
    match atomic_number {
        HYDROGEN | 8 => 0.85,
        6 => 0.72,
        NITROGEN => 0.79,
        9 => 0.88,
        15 => 0.86,
        16 => 0.96,
        _ => 0.8,
    }
}
