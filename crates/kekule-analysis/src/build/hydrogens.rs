//! [`add_hydrogens`]: a structure's implicit hydrogens placed in one call.

use crate::build::placement::{self, Placement};
use crate::diagnostics::AnalysisError;
use kekule_chem::hydrogens::{AddHydrogensOptions, AddHydrogensReport};
use kekule_core::structure::Structure;

#[cfg(doc)]
use crate::diagnostics::AnalysisErrorKind;

/// `structure` with its implicit hydrogens made explicit and placed at
/// ideal bond lengths along each atom's free directions, and the report of
/// what was added.
///
/// Every atom of `structure` keeps its index, and the hydrogens follow, so
/// the report's indices are indices of the result. No perception is needed:
/// inferred counts come from the valence model. New hydrogens join their
/// atom's residue under the next free atom names. [`add_hydrogens_with`]
/// takes options, and [`Placement::add_hydrogens`] adds hydrogens to
/// chosen atoms of a draft.
///
/// ```
/// use kekule::build;
/// use kekule::math::Point3;
/// use kekule::structure::{Positions, Structure};
///
/// // Ethanol's heavy atoms, in nm.
/// let structure = Structure::new(
///     kekule::smiles::read("CCO")?,
///     Positions::from_nm([
///         Point3::origin(),
///         Point3::new(0.153, 0.0, 0.0),
///         Point3::new(0.2, 0.135, 0.0),
///     ])?,
/// )?;
/// let (ethanol, report) = build::add_hydrogens(&structure)?;
/// assert_eq!((ethanol.atom_count(), report.added.len()), (9, 6));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// The errors of [`Placement::add_hydrogens`], such as
/// [`AnalysisErrorKind::NoFreePosition`] when an atom's neighbours leave no
/// room for its hydrogens, and [`AnalysisErrorKind::Edit`] when the result
/// does not publish, as when the structure has velocities or forces.
pub fn add_hydrogens(
    structure: &Structure,
) -> Result<(Structure, AddHydrogensReport), AnalysisError> {
    add_hydrogens_with(structure, &AddHydrogensOptions::default())
}

/// [`add_hydrogens`] under `options`.
///
/// # Errors
///
/// As [`add_hydrogens`].
pub fn add_hydrogens_with(
    structure: &Structure,
    options: &AddHydrogensOptions,
) -> Result<(Structure, AddHydrogensReport), AnalysisError> {
    let (mut draft, mut points) = placement::start(structure);
    let atoms = draft.atom_indices().collect::<Vec<_>>();
    let mut report = Placement::new(&mut draft, &mut points)?.add_hydrogens_with(atoms, options)?;
    let (edited, map) = placement::finish(structure, draft, &points)?;
    // Published atoms by draft atom: the draft's source atoms keep their
    // indices, and its new hydrogens follow.
    let mut published = vec![None; points.len()];
    for (atom, draft) in edited.topology().atom_indices().zip(map.inverse_atoms()) {
        if let Some(draft) = draft {
            published[draft.index()] = Some(atom);
        }
    }
    for added in &mut report.added {
        added.hydrogen = published[added.hydrogen.index()].expect("an added hydrogen is published");
        added.parent = published[added.parent.index()].expect("a parent is published");
    }
    Ok((edited, report))
}
