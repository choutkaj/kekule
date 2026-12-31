//! The valence model of represented chemistry: the valences an element
//! and charge allow, and the valence an atom's bonds use.
//!
//! ```
//! use kekule::molecule::{valence_model::allowed_valences, Atom, Element};
//!
//! assert_eq!(allowed_valences(&Atom::new(Element::N)), Some(&[3_u8][..]));
//! ```

mod rules;

pub use rules::{
    allowed_valences, allowed_valences_with_charge, bond_order_valence, explicit_valence,
    explicit_valence_of, is_main_group_metal, is_s_block_metal, ValenceViolation,
};
pub(crate) use rules::{
    explicit_valence_in, rdkit_inferred_hydrogen_count_in, rdkit_strict_inferred_hydrogen_count_in,
    rdkit_valence_violation_in,
};
#[doc(hidden)]
pub use rules::{
    is_rdkit_early_element, rdkit_atom_inferred_hydrogen_count, rdkit_bracket_radical_electrons,
    rdkit_charge_adjusted_default_valence, rdkit_default_valence, rdkit_hydrogens_at_valence,
    rdkit_inferred_hydrogen_count, rdkit_outer_electrons, rdkit_reader_hydrogens,
    rdkit_strict_inferred_hydrogen_count, rdkit_valence_violation,
};
