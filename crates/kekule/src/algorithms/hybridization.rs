//! Atom hybridization, following `setHybridization` in RDKit 2026.03.3
//! ConjugHybrid.cpp.
// Copyright (C) 2001-2024 Greg Landrum and other RDKit contributors.
// BSD 3-Clause; see LICENSE-RDKit in the crate root.
use std::fmt;

use crate::fixed_u32_id::FixedId;
use crate::molecule::valence_model::rdkit_outer_electrons;
use crate::molecule::{
    AtomId, Bond, BondId, BondOrder, ConjugationPerception, Molecule, UnknownHydrogenCount,
};

/// An atom's hybridization: the set of orbitals its bonds and lone pairs
/// occupy.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Hybridization {
    /// No hybridization: the atom's count of bonds and lone pairs is
    /// negative or above six.
    Unspecified,
    /// One s orbital: an atom with at most one bond or lone pair, such as a
    /// bonded hydrogen or a sodium cation.
    S,
    /// Two orbitals, linear, as the carbons of ethyne.
    Sp,
    /// Three orbitals, trigonal, as the carbons of ethene and benzene.
    Sp2,
    /// Four orbitals, tetrahedral, as the carbons of ethane.
    Sp3,
    /// Five orbitals, as the phosphorus of phosphorus pentachloride.
    Sp3d,
    /// Six orbitals, as the sulfur of sulfur hexafluoride.
    Sp3d2,
}

named_enum! {
    /// The orbitals in lowercase, such as `sp2`, or `unspecified`.
    Hybridization, "hybridization", {
        Unspecified => "unspecified",
        S => "s",
        Sp => "sp",
        Sp2 => "sp2",
        Sp3 => "sp3",
        Sp3d => "sp3d",
        Sp3d2 => "sp3d2",
    }
}

/// The rules that assign hybridization.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum HybridizationModel {
    /// `setHybridization` of RDKit Release_2026_03_3, rule for rule.
    ///
    /// An atom's total degree counts its neighbors over bonds of every
    /// order, zero-order and dative included, and its implicit hydrogens. Its
    /// total valence is the valence of its bonds, a dative bond counting one
    /// at its acceptor and none at its donor, plus its implicit hydrogens.
    ///
    /// An atom's orbital count is its total degree, less its zero-order bonds
    /// and the dative bonds it donates, plus its lone pairs; hydrogen counts
    /// no lone pairs. Its free electrons are its valence-shell electrons less
    /// its total valence and its formal charge. Below an octet, when total
    /// valence plus valence-shell electrons less charge is under eight, each
    /// radical electron takes an orbital of its own and the other free
    /// electrons pair; otherwise all free electrons pair. Elements from
    /// actinium (atomic number 89) on count only their total degree.
    ///
    /// An orbital count of zero or one is [`Hybridization::S`], two
    /// [`Hybridization::Sp`], three [`Hybridization::Sp2`], five
    /// [`Hybridization::Sp3d`], and six [`Hybridization::Sp3d2`]. Four is
    /// [`Hybridization::Sp3`], or [`Hybridization::Sp2`] when the atom has a
    /// conjugated bond and a total degree of at most three, as the hydroxyl
    /// oxygen of formic acid or the nitrogen of pyrrole. Any other count is
    /// [`Hybridization::Unspecified`]; RDKit's unspecified dummy atoms have no
    /// Kekule counterpart.
    ///
    /// Kekule's dative bonds have no direction. A dative bond with exactly
    /// one metal endpoint ([`Element::is_metal`](crate::molecule::Element::is_metal))
    /// is read as RDKit's dative bond to that metal: the metal accepts, the
    /// other endpoint donates. A dative bond between two metals or two
    /// non-metals, as in `H3N->BH3`, has no acceptor this model can tell, so
    /// it fails with [`HybridizationError::UndirectedDativeBond`].
    ///
    /// The model reads the molecule as drawn. RDKit assigns hybridization
    /// after sanitization, which charge-separates a neutral nitrogen with five
    /// bonds, as in `CN(=O)=O`, and some phosphorus oxides, and assigns
    /// radical electrons to atoms whose fixed hydrogens leave valence open; a
    /// caller that wants RDKit's result for such drawings normalizes them
    /// first. Radicals are read as represented: a carbon with three bonds,
    /// a fixed count of zero hydrogens and no declared radical is sp2 here,
    /// where RDKit makes it a radical and sp3. Chiral tags, which RDKit lets
    /// fix the hybridization of some centers, are not read. Implicit
    /// hydrogens and conjugation come from installed perception, so the
    /// documented differences of their models from RDKit carry over.
    RdkitLike,
}

/// Why hybridization cannot be assigned.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum HybridizationError {
    /// The molecule has no installed conjugation perception.
    /// [`Molecule::perceive`] installs it, as does
    /// [`perceive_conjugation`](crate::perception::conjugation::perceive_conjugation).
    MissingConjugation,
    /// An atom's implicit hydrogen count is inferred and not perceived.
    /// [`Molecule::perceive`] or valence perception infers it.
    UnknownHydrogenCount(UnknownHydrogenCount),
    /// A dative bond joins two metals or two non-metals, so the model cannot
    /// tell its acceptor. Draw a dative bond only to a metal; a donor bond
    /// between non-metals, such as an amine-borane's, is drawn charge
    /// separated, as `[NH3+][BH3-]`.
    UndirectedDativeBond {
        /// The dative bond.
        bond: BondId,
        /// Its endpoints, in the bond's order.
        atoms: [AtomId; 2],
    },
}

impl fmt::Display for HybridizationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MissingConjugation => {
                f.write_str("Conjugation is not perceived. Perceive it before hybridization.")
            }
            Self::UnknownHydrogenCount(error) => error.fmt(f),
            Self::UndirectedDativeBond {
                bond,
                atoms: [a, b],
            } => write!(
                f,
                "The dative {bond} between {a} and {b} does not join exactly one metal."
            ),
        }
    }
}

impl std::error::Error for HybridizationError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::MissingConjugation | Self::UndirectedDativeBond { .. } => None,
            Self::UnknownHydrogenCount(error) => error.source(),
        }
    }
}

/// The hybridization of every atom of a molecule, as
/// [`atom_hybridizations`] assigned it, in dense atom order.
///
/// The result owns its values and is not tied to the molecule: a chemical
/// edit leaves it stale, and an edit that renumbers atoms leaves it
/// indexed by the old IDs.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AtomHybridizations {
    model: HybridizationModel,
    atoms: Vec<Hybridization>,
}

impl AtomHybridizations {
    /// The model that assigned the hybridizations.
    pub const fn model(&self) -> HybridizationModel {
        self.model
    }

    /// The hybridization of one atom, or `None` when `atom` names no atom of
    /// the molecule.
    pub fn atom(&self, atom: AtomId) -> Option<Hybridization> {
        self.atoms.get(atom.index()).copied()
    }

    /// The number of atoms.
    pub fn len(&self) -> usize {
        self.atoms.len()
    }

    /// Whether there are no atoms; a published molecule always has some.
    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }

    /// The hybridizations in dense atom order: entry `i` is atom `i`'s.
    pub fn as_slice(&self) -> &[Hybridization] {
        &self.atoms
    }

    /// Every atom with its hybridization, in atom order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = (AtomId, Hybridization)> + '_ {
        self.atoms
            .iter()
            .enumerate()
            .map(|(index, &hybridization)| (AtomId::from_index(index), hybridization))
    }
}

/// Assigns every atom of `molecule` its hybridization under `model`.
///
/// Hybridization reads installed perception and installs nothing: it is not
/// a perception section, and the result is not tied to the molecule, so a
/// chemical edit leaves an earlier result stale.
/// It needs installed conjugation, of any model or revision, and a known
/// implicit hydrogen count at every atom: a fixed count, or an inferred one
/// that valence perception installed. [`Molecule::perceive`] installs both.
/// Explicit and implicit hydrogens count alike, so a molecule assigns the
/// same hybridizations to its atoms before and after
/// [`Molecule::add_hydrogens`].
///
/// ```
/// use kekule::perception::hybridization::{
///     atom_hybridizations, Hybridization, HybridizationModel,
/// };
///
/// let mut acid = kekule::smiles::to_molecules("CC(=O)O")?.remove(0);
/// acid.perceive()?;
/// let hybridizations = atom_hybridizations(&acid, HybridizationModel::RdkitLike)?;
/// let all: Vec<_> = hybridizations.iter().map(|(_, h)| h).collect();
/// // The hydroxyl oxygen's lone pair is conjugated with the carbonyl.
/// assert_eq!(
///     all,
///     [Hybridization::Sp3, Hybridization::Sp2, Hybridization::Sp2, Hybridization::Sp2]
/// );
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// [`HybridizationError::MissingConjugation`] when conjugation is not
/// installed, [`HybridizationError::UndirectedDativeBond`] for the first
/// dative bond, in bond order, without exactly one metal endpoint, and
/// [`HybridizationError::UnknownHydrogenCount`] for the first atom whose
/// implicit hydrogen count is unknown.
pub fn atom_hybridizations(
    molecule: &Molecule,
    model: HybridizationModel,
) -> Result<AtomHybridizations, HybridizationError> {
    let conjugation = molecule
        .perception()
        .conjugation()
        .ok_or(HybridizationError::MissingConjugation)?;
    let metal = |atom: AtomId| {
        molecule
            .atom(atom)
            .expect("bonds join atoms of the molecule")
            .element
            .is_metal()
    };
    for (bond, data) in molecule.bonds() {
        if data.order == BondOrder::Dative && metal(data.a) == metal(data.b) {
            return Err(HybridizationError::UndirectedDativeBond {
                bond,
                atoms: [data.a, data.b],
            });
        }
    }
    let hydrogens = molecule
        .atom_ids()
        .map(|atom| {
            molecule
                .implicit_hydrogens(atom)
                .ok_or(HybridizationError::UnknownHydrogenCount(
                    UnknownHydrogenCount::new(atom),
                ))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let atoms = molecule
        .atom_ids()
        .map(|atom| match model {
            HybridizationModel::RdkitLike => {
                rdkit_hybridization(molecule, conjugation, atom, hydrogens[atom.index()])
            }
        })
        .collect();
    Ok(AtomHybridizations { model, atoms })
}

/// How a bond counts at one endpoint: whether the endpoint donates it, as
/// at the non-metal of a dative bond to a metal or either end of a
/// zero-order bond, and the valence it contributes there. Every dative bond
/// has exactly one metal endpoint.
fn bond_at(molecule: &Molecule, bond: &Bond, atom: AtomId) -> (bool, i32) {
    match bond.order {
        BondOrder::Zero => (true, 0),
        BondOrder::Dative => {
            let metal = |id: AtomId| {
                molecule
                    .atom(id)
                    .expect("bonds join atoms of the molecule")
                    .element
                    .is_metal()
            };
            if metal(atom) {
                (false, 1)
            } else {
                (true, 0)
            }
        }
        order => (false, i32::from(order.valence())),
    }
}

/// RDKit's `setHybridization` for one atom with `hydrogens` implicit
/// hydrogens.
fn rdkit_hybridization(
    molecule: &Molecule,
    conjugation: &ConjugationPerception,
    atom: AtomId,
    hydrogens: usize,
) -> Hybridization {
    let data = molecule
        .atom(atom)
        .expect("atom IDs come from this molecule");
    let number = data.element.atomic_number();
    let bonds = || {
        molecule
            .incident_bonds(atom)
            .expect("atom IDs come from this molecule")
    };
    let hydrogens = i32::try_from(hydrogens).expect("a hydrogen count fits in i32");
    let total_degree = i32::try_from(bonds().len()).expect("a degree fits in i32") + hydrogens;
    let orbitals = if number < 89 {
        let mut degree = total_degree;
        let mut valence = hydrogens;
        for (_, bond) in bonds() {
            let (donated, contribution) = bond_at(molecule, bond, atom);
            degree -= i32::from(donated);
            valence += contribution;
        }
        if number <= 1 {
            degree
        } else {
            // RDKit's `numBondsPlusLonePairs`.
            let outer = i32::from(rdkit_outer_electrons(data));
            let charge = i32::from(data.formal_charge);
            let free = outer - (valence + charge);
            if valence + outer - charge < 8 {
                let radicals = i32::from(data.radical.map_or(0, |r| r.electron_count()));
                degree + (free - radicals) / 2 + radicals
            } else {
                degree + free / 2
            }
        }
    } else {
        total_degree
    };
    match orbitals {
        0 | 1 => Hybridization::S,
        2 => Hybridization::Sp,
        3 => Hybridization::Sp2,
        4 => {
            let conjugated = bonds().any(|(bond, _)| conjugation.bond_is_conjugated(bond));
            if total_degree > 3 || !conjugated {
                Hybridization::Sp3
            } else {
                Hybridization::Sp2
            }
        }
        5 => Hybridization::Sp3d,
        6 => Hybridization::Sp3d2,
        _ => Hybridization::Unspecified,
    }
}
