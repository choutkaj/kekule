//! The private copy of one molecule that atom typing and charging read.

use crate::molecule::Perception;
use crate::molecule::PerceptionError;
use std::fmt;

use crate::algorithms::{perceive_valence, ValenceOptions};
use crate::molecule::{ValenceModel, ValenceValidation};
use crate::topology::{AtomIndex, Molecule, RepeatedSeparation, Topology, TopologyEditError};

/// How [`prepare`] readies a molecule for atom typing or charging.
///
/// The default separates the charges of pentavalent nitrogen and phosphorus
/// once ([`RepeatedSeparation::Skip`]), perceives the molecule as
/// [`Perception::of`](crate::perception::Perception::of) does, and accepts radicals.
///
/// ```
/// use kekule::topology::RepeatedSeparation;
/// use kekule::perception::PreparationPolicy;
///
/// // As OpenFF NAGL reads a molecule that RDKit sanitized.
/// let nagl = PreparationPolicy::default()
///     .with_pnictogen_separation(Some(RepeatedSeparation::LikeRdkit))
///     .with_radicals_rejected(true);
/// assert!(nagl.radicals_rejected());
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct PreparationPolicy {
    pnictogens: Option<RepeatedSeparation>,
    radicals_rejected: bool,
    permissive_valence: bool,
}

impl Default for PreparationPolicy {
    fn default() -> Self {
        Self {
            pnictogens: Some(RepeatedSeparation::Skip),
            radicals_rejected: false,
            permissive_valence: false,
        }
    }
}

impl PreparationPolicy {
    /// Sets how neutral nitrogen and phosphorus drawn with five bonds are
    /// charge-separated, by
    /// [`TopologyEditor::normalize_pnictogens`](crate::topology::TopologyEditor::normalize_pnictogens),
    /// or `None` to leave them as drawn.
    #[must_use]
    pub const fn with_pnictogen_separation(
        mut self,
        separation: Option<RepeatedSeparation>,
    ) -> Self {
        self.pnictogens = separation;
        self
    }

    /// How pentavalent nitrogen and phosphorus are charge-separated, or
    /// `None` when they are left as drawn.
    pub const fn pnictogen_separation(&self) -> Option<RepeatedSeparation> {
        self.pnictogens
    }

    /// Sets whether radicals are rejected. A metal ion without bonds is no
    /// radical, whatever its unpaired electrons.
    #[must_use]
    pub const fn with_radicals_rejected(mut self, rejected: bool) -> Self {
        self.radicals_rejected = rejected;
        self
    }

    /// Whether radicals are rejected.
    pub const fn radicals_rejected(&self) -> bool {
        self.radicals_rejected
    }

    /// Sets whether only valence is perceived, with permissive validation,
    /// instead of everything [`Perception::of`](crate::perception::Perception::of) perceives.
    ///
    /// Permissive valence accepts the valences the strict model rejects, as
    /// of metal complexes or ClF3, so it suits models that read only the
    /// graph and the hydrogen counts.
    #[must_use]
    pub const fn with_permissive_valence(mut self, permissive: bool) -> Self {
        self.permissive_valence = permissive;
        self
    }

    /// Whether only valence is perceived, with permissive validation.
    pub const fn permissive_valence(&self) -> bool {
        self.permissive_valence
    }
}

/// Returns the perceived private copy of `molecule` that atom typing and
/// charge models read, prepared by `policy`; the input is never changed.
///
/// The copy is the molecule alone ([`Molecule::to_topology`]): its atom `k`
/// is `molecule.atoms()[k]` and its bond `k` is `molecule.bonds()[k]`, so
/// per-atom results computed on it apply to the input atom for atom. It
/// keeps the input's elements, connectivity, and total charge. Every
/// hydrogen must be an atom. Errors name atoms by their indices in
/// `molecule`'s topology.
///
/// ```
/// use kekule::perception::{prepare, PreparationPolicy};
///
/// let topology = kekule::smiles::to_topology("[H]C([H])([H])N(=O)=O")?;
/// let molecule = topology.molecule(0).unwrap();
/// let (prepared, _perception) = prepare(molecule, PreparationPolicy::default())?;
/// let charges: Vec<_> = prepared.atoms().map(|(_, atom)| atom.formal_charge()).collect();
/// assert_eq!(charges, [0, 0, 0, 0, 1, -1, 0]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// - [`PreparationError::Separation`] if the separated copy cannot be
///   published, and [`PreparationError::ChargeChanged`] if separating
///   changed the total charge, as [`RepeatedSeparation::LikeRdkit`] does to
///   `O=N#N`.
/// - [`PreparationError::Perception`] if the copy cannot be perceived.
/// - [`PreparationError::ImplicitHydrogens`] naming every atom with implicit
///   hydrogens.
/// - [`PreparationError::Radicals`] naming every radical, when the policy
///   rejects them.
pub fn prepare(
    molecule: Molecule<'_>,
    policy: PreparationPolicy,
) -> Result<(Topology, Perception), PreparationError> {
    let atoms = molecule.atoms();
    let (copy, _) = molecule.to_topology();
    let copy = separated(copy, policy.pnictogens)?;
    let perceived = if policy.permissive_valence {
        let options = ValenceOptions::default().with_validation(ValenceValidation::Permissive);
        let mut perception = Perception::empty(&copy);
        perceive_valence(&copy, &mut perception, ValenceModel::RdkitLike, options)
            .map(|()| perception)
    } else {
        Perception::of(&copy)
    };
    let perception = perceived
        .map_err(|error| PreparationError::Perception(error.mapped(atoms, molecule.bonds())))?;
    let implicit: Vec<AtomIndex> = copy
        .atom_ids()
        .filter(|&atom| perception.implicit_hydrogens(&copy, atom) != Some(0))
        .map(|atom| atoms[atom.index()])
        .collect();
    if !implicit.is_empty() {
        return Err(PreparationError::ImplicitHydrogens(implicit.into()));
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
            return Err(PreparationError::Radicals(radicals.into()));
        }
    }
    Ok((copy, perception))
}

/// `copy` with its pentavalent nitrogen and phosphorus charge-separated by
/// `separation`.
fn separated(
    copy: Topology,
    separation: Option<RepeatedSeparation>,
) -> Result<Topology, PreparationError> {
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
    let (separated, _) = editor
        .publish()
        .map_err(|error| PreparationError::Separation(Box::new(error)))?;
    if separated.formal_charge() != before {
        return Err(PreparationError::ChargeChanged {
            before,
            after: separated.formal_charge(),
        });
    }
    Ok(separated)
}

/// Why [`prepare`] cannot ready a molecule.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PreparationError {
    /// The copy whose pentavalent nitrogen and phosphorus were
    /// charge-separated cannot be published; see the source.
    Separation(Box<TopologyEditError>),
    /// Charge separation changed the molecule's total charge, as
    /// [`RepeatedSeparation::LikeRdkit`] does to the second nitrogen of
    /// `O=N#N`. [`RepeatedSeparation::Skip`] keeps it.
    ChargeChanged {
        /// The input's total charge.
        before: i64,
        /// The separated copy's total charge.
        after: i64,
    },
    /// The copy cannot be perceived. The error displays its cause and
    /// returns the cause's source.
    Perception(PerceptionError),
    /// The atoms have implicit hydrogens, in index order. Add them as atoms,
    /// for example with
    /// [`Topology::add_hydrogens`](crate::topology::Topology::add_hydrogens).
    ImplicitHydrogens(Box<[AtomIndex]>),
    /// The atoms are radicals, in index order, and the policy rejects them.
    Radicals(Box<[AtomIndex]>),
}

impl PreparationError {
    /// Every atom the failure concerns, in index order; empty when it concerns
    /// no particular atom.
    pub fn atoms(&self) -> &[AtomIndex] {
        match self {
            Self::ImplicitHydrogens(atoms) | Self::Radicals(atoms) => atoms,
            _ => &[],
        }
    }
}

impl fmt::Display for PreparationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Separation(_) => {
                f.write_str("Cannot separate the charges of pentavalent nitrogen and phosphorus.")
            }
            Self::ChargeChanged { before, after } => write!(
                f,
                "Separating the charges of pentavalent nitrogen changes the total charge from \
                 {before} to {after}."
            ),
            Self::Perception(error) => error.fmt(f),
            Self::ImplicitHydrogens(atoms) => {
                let verb = if atoms.len() == 1 { "has" } else { "have" };
                write!(
                    f,
                    "{} {verb} implicit hydrogens. Add them as explicit atoms.",
                    AtomList(atoms)
                )
            }
            Self::Radicals(atoms) => {
                let verb = if atoms.len() == 1 {
                    "is a radical"
                } else {
                    "are radicals"
                };
                write!(f, "{} {verb}.", AtomList(atoms))
            }
        }
    }
}

impl std::error::Error for PreparationError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Separation(error) => Some(&**error),
            Self::Perception(error) => error.source(),
            Self::ChargeChanged { .. } | Self::ImplicitHydrogens(_) | Self::Radicals(_) => None,
        }
    }
}

/// `Atom 3`, or `Atoms 3, 5 and 7`, starting a sentence.
struct AtomList<'a>(&'a [AtomIndex]);

impl fmt::Display for AtomList<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let ids: Vec<String> = self.0.iter().map(|atom| atom.index().to_string()).collect();
        match ids.as_slice() {
            [] => f.write_str("No atoms"),
            [one] => write!(f, "Atom {one}"),
            [rest @ .., last] => write!(f, "Atoms {} and {last}", rest.join(", ")),
        }
    }
}
