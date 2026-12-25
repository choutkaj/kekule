//! Compatibility with RDKit's nitrogen/phosphorus cleanup on a private copy.
//! `MoleculeEditor::normalize_pnictogens` holds its rules.
//! `kekule-openff` assigns SMIRNOFF parameters on the same copy, so a change
//! here changes both NAGL charges and Rosemary parameterizations.
use crate::error::{atom_list, capitalized};
use crate::{Error, ErrorKind, Result};
use kekule::molecule::{Molecule, RepeatedSeparation};

/// The perceived private copy of an explicit-hydrogen molecule that
/// [`NaglModel`](crate::NaglModel) charges and `kekule-openff` parameterizes.
///
/// The copy receives RDKit-compatible cleanup of neutral valence-five
/// nitrogen and phosphorus: N=O and N#N on such a nitrogen become `[N+][O-]`
/// and `[N+]=[N-]`, and a degree-three phosphorus with P=O and P=C or P=N
/// becomes `[P+][O-]`. This is not a general sanitization. Elements,
/// connectivity, total charge and atom IDs are preserved, so per-atom
/// results computed on the copy apply to the input atom for atom. The input
/// is never changed.
///
/// # Errors
///
/// [`NaglErrorKind::UnsupportedMolecule`](crate::NaglErrorKind::UnsupportedMolecule)
/// when atoms have implicit hydrogens or are radicals (a metal ion without
/// bonds is none, whatever its unpaired electrons), naming every such
/// atom in [`NaglError::atoms`](crate::NaglError::atoms), and
/// [`NaglErrorKind::Chemistry`](crate::NaglErrorKind::Chemistry) when
/// perceiving or editing the copy fails.
pub fn prepare_molecule(molecule: &Molecule) -> Result<Molecule> {
    let mut copy = normalize_valence(molecule)?;
    copy.perceive()
        .map_err(|e| Error::chemistry("Cannot perceive the molecule.", e))?;
    if !copy.atom_ids().eq(molecule.atom_ids()) {
        return Err(Error::new(
            ErrorKind::Chemistry,
            "Preparing the molecule changed its atom IDs.",
        ));
    }
    let implicit: Vec<_> = copy
        .atom_ids()
        .filter(|&id| copy.implicit_hydrogens(id) != Some(0))
        .collect();
    if !implicit.is_empty() {
        return Err(Error::new(
            ErrorKind::UnsupportedMolecule,
            format!(
                "{} {} implicit hydrogens. Add them as explicit atoms.",
                capitalized(&atom_list(&implicit)),
                if implicit.len() == 1 { "has" } else { "have" },
            ),
        )
        .with_atoms(implicit));
    }
    let radicals: Vec<_> = copy
        .atoms()
        .filter(|&(id, atom)| {
            // The unpaired d electrons of a bare metal ion, such as Cu2+, make
            // no reactive radical; its element and charge say what it is.
            let bare = copy.neighbors(id).is_some_and(|mut n| n.next().is_none());
            atom.radical().is_some() && !(bare && atom.element().is_metal())
        })
        .map(|(id, _)| id)
        .collect();
    if !radicals.is_empty() {
        return Err(Error::new(
            ErrorKind::UnsupportedMolecule,
            format!(
                "{} {}. Radicals are not supported.",
                capitalized(&atom_list(&radicals)),
                if radicals.len() == 1 {
                    "is a radical"
                } else {
                    "are radicals"
                },
            ),
        )
        .with_atoms(radicals));
    }
    Ok(copy)
}

fn normalize_valence(input: &Molecule) -> Result<Molecule> {
    let mut editor = input.to_editor();
    // OpenFF NAGL reads molecules that RDKit sanitized, so a nitrogen is
    // separated as often as RDKit separates it. The check below refuses the
    // net charge that leaves, as in O=N#N.
    let rewritten = editor.normalize_pnictogens(RepeatedSeparation::LikeRdkit);
    if rewritten.is_empty() {
        return Ok(input.clone());
    }
    let copy = editor.finish().map_err(|e| {
        Error::chemistry("Cannot normalize the nitrogen and phosphorus valences.", e)
    })?;
    if copy.formal_charge() != input.formal_charge() {
        return Err(Error::new(
            ErrorKind::Chemistry,
            "Normalizing the valences changed the molecule's total charge.",
        ));
    }
    Ok(copy)
}
