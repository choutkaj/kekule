use crate::molecule::BondOrder;
use crate::topology::graph::Graph;
use crate::topology::AtomIndex;
use crate::topology::BondIndex;

/// A maximal chain of cumulated double bonds, from
/// [`Topology::cumulated_chain`](crate::topology::Topology::cumulated_chain): double bonds joined at atoms that have two
/// bonds, both double. A double bond with no cumulated neighbor is a chain
/// of one bond.
///
/// The chain is a fact of the graph. Whether stereo is stored there, or
/// could be, is another question: [`Topology::stereo_elements`](crate::topology::Topology::stereo_elements) and
/// `kekule::stereo::cleanup::detect_stereo_candidates`
/// answer it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CumulatedChain {
    /// At least two atoms, one more than `bonds`.
    atoms: Vec<AtomIndex>,
    bonds: Vec<BondIndex>,
}

impl CumulatedChain {
    /// The atoms from one end of the chain to the other.
    pub fn atoms(&self) -> &[AtomIndex] {
        &self.atoms
    }

    /// The double bonds, each between the atoms at its position and the next.
    pub fn bonds(&self) -> &[BondIndex] {
        &self.bonds
    }

    /// The first and the last atom, each with the chain atom bonded to it.
    pub fn ends(&self) -> [(AtomIndex, AtomIndex); 2] {
        let last = self.atoms.len() - 1;
        [
            (self.atoms[0], self.atoms[1]),
            (self.atoms[last], self.atoms[last - 1]),
        ]
    }

    /// The middle of the chain, where its stereo is stored.
    pub fn center(&self) -> CumulatedChainCenter {
        let middle = self.bonds.len() / 2;
        if self.bonds.len().is_multiple_of(2) {
            CumulatedChainCenter::Atom(self.atoms[middle])
        } else {
            CumulatedChainCenter::Bond(self.bonds[middle])
        }
    }
}

/// The middle of a [`CumulatedChain`].
///
/// The enum is closed: a chain has an even or an odd number of bonds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum CumulatedChainCenter {
    /// The middle atom of an even number of double bonds, the focus of an
    /// [`AlleneStereo`](crate::stereo::AlleneStereo).
    Atom(AtomIndex),
    /// The middle bond of an odd number of double bonds, the focus of a
    /// [`DoubleBondStereo`](crate::stereo::DoubleBondStereo): a double bond alone, or a cumulene's middle one.
    Bond(BondIndex),
}

impl Graph {
    /// Whether `atom` lies inside a cumulated chain: it has exactly two
    /// bonds, both double.
    pub(crate) fn is_cumulated_interior(&self, atom: AtomIndex) -> bool {
        let Some(mut bonds) = self.incident_bonds(atom) else {
            return false;
        };
        let (Some((_, first)), Some((_, second)), None) =
            (bonds.next(), bonds.next(), bonds.next())
        else {
            return false;
        };
        first.order == BondOrder::Double && second.order == BondOrder::Double
    }

    /// The maximal chain of cumulated double bonds through `bond`, in the
    /// direction from [`Bond::a`] to [`Bond::b`]. Every bond of a chain gives
    /// the same chain, reversed when it is stored in the other direction.
    ///
    /// `None` when `bond` is absent or not double, and when the chain closes
    /// into a ring and so has no ends.
    ///
    /// In a topology, [`AtomIndex::new`](crate::topology::AtomIndex::new)
    /// qualifies the chain's atoms with the instance.
    ///
    /// ```
    /// use kekule::smiles;
    /// use kekule::stereo::CumulatedChainCenter;
    ///
    /// // Penta-2,3-diene, an allene.
    /// let molecule = smiles::read("CC=C=CC", &Default::default())?.topology;
    /// let atoms: Vec<_> = molecule.atom_ids().collect();
    /// let bond = molecule.bond_between(atoms[1], atoms[2]).unwrap();
    ///
    /// let chain = molecule.cumulated_chain(bond).unwrap();
    /// assert_eq!(chain.atoms(), &atoms[1..4]);
    /// assert_eq!(chain.center(), CumulatedChainCenter::Atom(atoms[2]));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub(crate) fn cumulated_chain(&self, bond: BondIndex) -> Option<CumulatedChain> {
        let focus = self.bond(bond)?;
        if focus.order != BondOrder::Double {
            return None;
        }
        // The atoms from `start` on, away from `bond`, and the bonds between
        // them. A walk inside a ring of cumulated bonds comes back to `bond`.
        let walk = |start: AtomIndex| -> Option<(Vec<AtomIndex>, Vec<BondIndex>)> {
            let (mut atoms, mut bonds) = (vec![start], Vec::new());
            let (mut current, mut previous) = (start, bond);
            while self.is_cumulated_interior(current) {
                let (next, value) = self
                    .incident_bonds(current)?
                    .find(|&(id, _)| id != previous)?;
                if next == bond {
                    return None;
                }
                (current, previous) = (
                    value.other_atom(current).expect("the bond joins the atom"),
                    next,
                );
                atoms.push(current);
                bonds.push(next);
            }
            Some((atoms, bonds))
        };
        let (mut atoms, mut bonds) = walk(focus.a())?;
        let (forward_atoms, forward_bonds) = walk(focus.b())?;
        // Both walks can only meet at an end, in a ring closed there.
        if atoms.last() == forward_atoms.last() {
            return None;
        }
        atoms.reverse();
        atoms.extend(forward_atoms);
        bonds.reverse();
        bonds.push(bond);
        bonds.extend(forward_bonds);
        Some(CumulatedChain { atoms, bonds })
    }

    /// The ends of the cumulated chain whose middle atom is `center`, each
    /// with its chain neighbor, in chain order: `Some` when the chain has an
    /// even number of double bonds, as an allene does.
    pub(crate) fn allene_chain_ends(
        &self,
        center: AtomIndex,
    ) -> Option<[(AtomIndex, AtomIndex); 2]> {
        let (bond, _) = self.incident_bonds(center)?.next()?;
        let chain = self.cumulated_chain(bond)?;
        (chain.center() == CumulatedChainCenter::Atom(center)).then(|| chain.ends())
    }

    /// The ends of the cumulated chain whose middle bond is `bond`, each with
    /// its chain neighbor, in chain order: `Some` when the chain has an odd
    /// number, at least three, of double bonds, as a butatriene does.
    pub(crate) fn odd_cumulene_ends(&self, bond: BondIndex) -> Option<[(AtomIndex, AtomIndex); 2]> {
        let chain = self.cumulated_chain(bond)?;
        (chain.bonds.len() > 1 && chain.center() == CumulatedChainCenter::Bond(bond))
            .then(|| chain.ends())
    }
}
