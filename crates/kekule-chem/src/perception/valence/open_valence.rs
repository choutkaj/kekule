//! Atoms whose fixed hydrogen counts leave valence open.
use kekule_core::molecule::ImplicitHydrogens;
use kekule_core::topology::AtomIndex;
use kekule_core::topology::Topology;

use kekule_core::molecule::valence_model::rdkit_inferred_hydrogen_count;

/// An atom whose fixed implicit-hydrogen count is below what its bonds,
/// charge and declared radical electrons allow.
///
/// Such an atom has undeclared open valence: an edit or a file left it short
/// of hydrogens. Valence perception accepts it as stated.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OpenValence {
    /// The atom.
    pub atom: AtomIndex,
    /// How many hydrogens the atom lacks for its default valence.
    pub missing: u8,
}

/// The atoms of `molecule` with fixed counts that leave open valence, in atom
/// order. Inferred counts always fill an atom's valence, so only fixed counts
/// appear.
pub fn open_valences(molecule: &Topology) -> Vec<OpenValence> {
    molecule
        .atoms()
        .filter_map(|(atom, value)| {
            let ImplicitHydrogens::Fixed(count) = value.hydrogens() else {
                return None;
            };
            let mut inferred = value.clone();
            inferred = inferred.with_hydrogens(ImplicitHydrogens::Inferred);
            let full = rdkit_inferred_hydrogen_count(molecule, atom, &inferred);
            let missing = full.checked_sub(count).filter(|&missing| missing > 0)?;
            Some(OpenValence { atom, missing })
        })
        .collect()
}
