//! The private copy of one molecule that atom typing and charging read.

use crate::diagnostics::{ChemistryError, ChemistryErrorKind};
use crate::perception::Perception;

use crate::perception::valence::{perceive_valence, ValenceOptions};
use crate::perception::ValenceValidation;
use kekule_core::topology::{AtomIndex, Molecule, RepeatedSeparation, Topology};

/// How [`prepare`] readies a molecule for atom typing or charging.
///
/// The default separates the charges of pentavalent nitrogen and phosphorus
/// once ([`RepeatedSeparation::Skip`]), perceives the molecule as
/// [`Perception::perceive`](crate::perception::Perception::perceive) does, and
/// accepts radicals.
///
/// ```
/// use kekule::topology::RepeatedSeparation;
/// use kekule::perception::PreparationPolicy;
///
/// // As OpenFF NAGL reads a molecule that RDKit sanitized.
/// let nagl = PreparationPolicy {
///     pnictogen_separation: Some(RepeatedSeparation::LikeRdkit),
///     radicals_rejected: true,
///     ..PreparationPolicy::default()
/// };
/// assert!(nagl.radicals_rejected);
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct PreparationPolicy {
    /// How neutral nitrogen and phosphorus drawn with five bonds are
    /// charge-separated, by
    /// [`TopologyEditor::normalize_pnictogens`](kekule_core::topology::TopologyEditor::normalize_pnictogens),
    /// or `None` to leave them as drawn.
    pub pnictogen_separation: Option<RepeatedSeparation>,
    /// Whether radicals are rejected. A metal ion without bonds is no
    /// radical, whatever its unpaired electrons.
    pub radicals_rejected: bool,
    /// Whether only valence is perceived, with permissive validation, instead
    /// of everything
    /// [`Perception::perceive`](crate::perception::Perception::perceive)
    /// perceives.
    ///
    /// Permissive valence accepts the valences the strict model rejects, as
    /// of metal complexes or ClF3, so it suits models that read only the
    /// graph and the hydrogen counts.
    pub permissive_valence: bool,
}

impl Default for PreparationPolicy {
    fn default() -> Self {
        Self {
            pnictogen_separation: Some(RepeatedSeparation::Skip),
            radicals_rejected: false,
            permissive_valence: false,
        }
    }
}

/// Returns the perceived private copy of `molecule` that atom typing and
/// charge models read, prepared by `policy`; the input is never changed.
///
/// The copy is the molecule alone ([`Molecule::to_topology`]): its atom `k` is
/// `molecule.atom_indices()[k]` and its bond `k` is
/// `molecule.bond_indices()[k]`, so per-atom results computed on it apply to
/// the input atom for atom. It keeps the input's elements, connectivity, and
/// total charge. Every hydrogen must be an atom. Errors name atoms by their
/// indices in `molecule`'s topology.
///
/// ```
/// use kekule::perception::{prepare, PreparationPolicy};
///
/// let topology = kekule::smiles::read("[H]C([H])([H])N(=O)=O")?;
/// let molecule = topology.molecule(0).unwrap();
/// let (prepared, _perception) = prepare(molecule, PreparationPolicy::default())?;
/// let charges: Vec<_> = prepared.atoms().map(|(_, atom)| atom.formal_charge()).collect();
/// assert_eq!(charges, [0, 0, 0, 0, 1, -1, 0]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// A [`ChemistryError`] of kind:
/// - [`ChemistryErrorKind::Edit`] if the separated copy cannot be
///   published, and [`ChemistryErrorKind::ChargeChanged`] if separating
///   changed the total charge, as [`RepeatedSeparation::LikeRdkit`] does to
///   `O=N#N`.
/// - The perception failure itself if the copy cannot be perceived.
/// - [`ChemistryErrorKind::ImplicitHydrogens`] naming every atom with
///   implicit hydrogens; add them as atoms, for example with
///   [`hydrogens::add_hydrogens`](crate::hydrogens::add_hydrogens).
/// - [`ChemistryErrorKind::Radicals`] naming every radical, when the policy
///   rejects them.
pub fn prepare(
    molecule: Molecule<'_>,
    policy: PreparationPolicy,
) -> Result<(Topology, Perception), ChemistryError> {
    let atoms = molecule.atom_indices();
    let (copy, _) = molecule.to_topology();
    let copy = separated(copy, policy.pnictogen_separation)?;
    let perceived = if policy.permissive_valence {
        let options = ValenceOptions {
            validation: ValenceValidation::Permissive,
            ..ValenceOptions::default()
        };
        let mut perception = Perception::empty(&copy);
        perceive_valence(&copy, &mut perception, &options).map(|()| perception)
    } else {
        Perception::perceive(&copy)
    };
    let perception = perceived.map_err(|error| error.mapped(atoms, molecule.bond_indices()))?;
    let implicit: Vec<AtomIndex> = copy
        .atom_indices()
        .filter(|&atom| perception.implicit_hydrogens(atom) != Some(0))
        .map(|atom| atoms[atom.index()])
        .collect();
    if !implicit.is_empty() {
        let message = implicit_hydrogens_message(&implicit);
        return Err(ChemistryError::new(
            ChemistryErrorKind::ImplicitHydrogens(implicit.into()),
            message,
        ));
    }
    if policy.radicals_rejected {
        let radicals: Vec<AtomIndex> = copy
            .atoms()
            .filter(|&(id, atom)| {
                // The unpaired d electrons of a bare metal ion, such as Cu2+,
                // make no reactive radical.
                let bare = copy.neighbors(id).is_some_and(|mut n| n.next().is_none());
                atom.radical().is_some() && !(bare && atom.element().is_metal())
            })
            .map(|(id, _)| atoms[id.index()])
            .collect();
        if !radicals.is_empty() {
            let message = radicals_message(&radicals);
            return Err(ChemistryError::new(
                ChemistryErrorKind::Radicals(radicals.into()),
                message,
            ));
        }
    }
    Ok((copy, perception))
}

/// `copy` with its pentavalent nitrogen and phosphorus charge-separated by
/// `separation`.
fn separated(
    copy: Topology,
    separation: Option<RepeatedSeparation>,
) -> Result<Topology, ChemistryError> {
    let Some(separation) = separation else {
        return Ok(copy);
    };
    let before = copy.formal_charge();
    let mut editor = copy.edit();
    // Separation states every hydrogen count itself.
    editor.set_settles(false);
    if editor.normalize_pnictogens(separation).is_empty() {
        return Ok(copy);
    }
    let (separated, _) = crate::normalization::finish_draft(editor).map_err(|error| {
        ChemistryError::new(
            ChemistryErrorKind::Edit,
            "Cannot separate the charges of pentavalent nitrogen and phosphorus.",
        )
        .with_source(error)
    })?;
    let after = separated.formal_charge();
    if after != before {
        return Err(ChemistryError::new(
            ChemistryErrorKind::ChargeChanged { before, after },
            format!(
                "Separating the charges of pentavalent nitrogen changes the total charge from \
                 {before} to {after}."
            ),
        ));
    }
    Ok(separated)
}

/// The message of atoms that have implicit hydrogens, such as `Atoms 3 and
/// 5 have implicit hydrogens. Add them as explicit atoms.`
pub(crate) fn implicit_hydrogens_message(atoms: &[AtomIndex]) -> String {
    let verb = if atoms.len() == 1 { "has" } else { "have" };
    format!(
        "{} {verb} implicit hydrogens. Add them as explicit atoms.",
        atom_list(atoms)
    )
}

/// The message of atoms that are radicals.
pub(crate) fn radicals_message(atoms: &[AtomIndex]) -> String {
    let verb = if atoms.len() == 1 {
        "is a radical"
    } else {
        "are radicals"
    };
    format!("{} {verb}.", atom_list(atoms))
}

/// `Atom 3`, or `Atoms 3, 5 and 7`, starting a sentence.
pub(crate) fn atom_list(atoms: &[AtomIndex]) -> String {
    let ids: Vec<String> = atoms.iter().map(|atom| atom.index().to_string()).collect();
    match ids.as_slice() {
        [] => "No atoms".to_owned(),
        [one] => format!("Atom {one}"),
        [rest @ .., last] => format!("Atoms {} and {last}", rest.join(", ")),
    }
}
