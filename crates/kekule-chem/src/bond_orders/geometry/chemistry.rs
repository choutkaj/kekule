//! The valence model and element classes that assignment follows, by atomic
//! number.

use kekule_core::molecule::valence_model::allowed_valences_with_charge;
use kekule_core::molecule::Element;

/// The valences the valence model allows an atom of atomic number `z` at
/// formal charge `charge`.
pub(super) fn allowed_valences(z: u8, charge: i8) -> Option<&'static [u8]> {
    allowed_valences_with_charge(z, charge)
}

/// Whether atoms of atomic number `z` are metals.
pub(super) fn is_metal(z: u8) -> bool {
    Element::from_atomic_number(z).is_some_and(Element::is_metal)
}
