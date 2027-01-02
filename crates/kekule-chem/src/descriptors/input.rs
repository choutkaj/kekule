//! What a descriptor describes: a whole topology or one of its molecules.
use kekule_core::topology::{AtomIndex, BondIndex, Molecule, Topology};
use std::sync::Arc;

/// What the formula, mass, and rotatable-bond descriptors describe: a whole
/// topology (`&topology`), or one [`Molecule`] of it, read with the
/// perception of its topology.
///
/// ```
/// use kekule::descriptors::{average_mass, molecular_formula};
/// use kekule::perception::Perception;
///
/// // Aspirin beside two waters.
/// let topology = kekule::smiles::read("CC(=O)Oc1ccccc1C(=O)O.O.O")?;
/// let perception = Perception::perceive(&topology)?;
/// let aspirin = topology.molecules().next().unwrap();
/// assert_eq!(molecular_formula(aspirin, &perception)?.to_string(), "C9H8O4");
/// assert_eq!(molecular_formula(&topology, &perception)?.to_string(), "C9H12O6");
/// assert!((average_mass(aspirin, &perception)? - 180.159).abs() < 1e-2);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub trait DescriptorInput<'a>: Copy + sealed::Sealed<'a> {}

impl<'a> DescriptorInput<'a> for &'a Topology {}
impl<'a> DescriptorInput<'a> for &'a Arc<Topology> {}
impl<'a> DescriptorInput<'a> for Molecule<'a> {}

pub(super) mod sealed {
    use super::{Arc, Molecule, Topology};

    /// The topology an input lives in, and the molecule it narrows to.
    pub trait Sealed<'a> {
        fn parts(self) -> (&'a Topology, Option<Molecule<'a>>);
    }

    impl<'a> Sealed<'a> for &'a Topology {
        fn parts(self) -> (&'a Topology, Option<Molecule<'a>>) {
            (self, None)
        }
    }

    impl<'a> Sealed<'a> for &'a Arc<Topology> {
        fn parts(self) -> (&'a Topology, Option<Molecule<'a>>) {
            (self, None)
        }
    }

    impl<'a> Sealed<'a> for Molecule<'a> {
        fn parts(self) -> (&'a Topology, Option<Molecule<'a>>) {
            (self.topology(), Some(self))
        }
    }
}

/// An input's topology and the atoms and bonds it covers.
#[derive(Clone, Copy)]
pub(super) struct Scope<'a> {
    pub(super) topology: &'a Topology,
    molecule: Option<Molecule<'a>>,
    /// The atoms a caller named itself, in atom order, where it names atoms
    /// rather than a molecule.
    atoms: Option<&'a [bool]>,
}

impl<'a> Scope<'a> {
    pub(super) fn of(input: impl DescriptorInput<'a>) -> Self {
        let (topology, molecule) = sealed::Sealed::parts(input);
        Self {
            topology,
            molecule,
            atoms: None,
        }
    }

    /// A scope over the atoms `atoms` marks, in atom order, for a caller
    /// that names atoms rather than a molecule.
    pub(super) fn for_atoms(topology: &'a Topology, atoms: &'a [bool]) -> Self {
        Self {
            topology,
            molecule: None,
            atoms: Some(atoms),
        }
    }

    /// Whether the scope covers `atom`.
    pub(super) fn contains_atom(self, atom: AtomIndex) -> bool {
        self.molecule.is_none_or(|molecule| molecule.contains(atom))
            && self
                .atoms
                .is_none_or(|atoms| atoms.get(atom.index()).copied().unwrap_or(false))
    }

    /// Whether the scope covers `bond`.
    pub(super) fn contains_bond(self, bond: BondIndex) -> bool {
        self.molecule
            .is_none_or(|molecule| molecule.bond_indices().binary_search(&bond).is_ok())
    }

    /// The summed formal charge of the covered atoms.
    pub(super) fn formal_charge(self) -> i64 {
        match self.molecule {
            Some(molecule) => molecule.formal_charge(),
            None => self.topology.formal_charge(),
        }
    }
}
