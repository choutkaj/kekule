//! Named fragments with ideal 3D coordinates and an attachment atom.
use super::PlacementError;
use crate::math::Point3;
use crate::molecule::{AtomId, BondId, BondOrder, Molecule};
use crate::units::{Quantity, CANONICAL_LENGTH_UNIT};
use std::collections::BTreeSet;

/// What a [`Fragment`] is.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum FragmentKind {
    /// A ring or ring system.
    Ring,
    /// A substituent group.
    Group,
}

/// A named fragment: a capped molecule with ideal 3D coordinates, the atom
/// that bonds when it is attached, and the leaving atom that caps that bond.
///
/// The molecule is the fragment's parent compound with explicit hydrogens,
/// as PubChem's computed 3D conformer gives it (phenyl's is benzene, nitro's
/// nitromethane). Attaching it removes the leaving atom and, when that is a
/// heavy atom, the branch beyond it; placing it alone keeps the whole capped
/// molecule. See [`build::fragments`](crate::build::fragments) for the library.
///
/// Atoms are in a meaningful order. A ring's atoms come first in its
/// conventional numbering, and each ring atom has its IUPAC locant
/// ([`Self::locant`]: pyridine 1 to 6 from the nitrogen; naphthalene 1, …,
/// 4, 4a, 5, …, 8, 8a). A group's attachment atom comes first, then its
/// other heavy atoms. Each hydrogen follows, in the order of the atoms that
/// carry them.
///
/// A fragment placed alone names its ring atoms by locant (pyridine N1, C2,
/// …, C6; naphthalene C1, …, C4, C4A, C5, …, C8, C8A), so a host reading
/// "C4" finds ring position 4; other heavy atoms take their element and a
/// number, and hydrogens are named after the atom carrying them (H2 on C2;
/// H21 and H22 for two on one atom).
#[derive(Debug, Clone, PartialEq)]
pub struct Fragment {
    pub(crate) name: &'static str,
    pub(crate) kind: FragmentKind,
    pub(crate) pubchem_cid: u64,
    pub(crate) molecule: Molecule,
    /// Canonical positions in molecule atom order.
    pub(crate) positions: Vec<Point3>,
    pub(crate) attachment: AtomId,
    pub(crate) leaving: AtomId,
    /// The locant of each ring atom of a ring, in molecule atom order.
    pub(crate) locants: Vec<Option<Box<str>>>,
    /// The bond of a ring that fuses onto a target bond.
    pub(crate) fusion: Option<BondId>,
}

impl Fragment {
    /// The fragment's name, as a palette shows it (`"pyridine"`,
    /// `"tert-butyl"`).
    pub const fn name(&self) -> &'static str {
        self.name
    }
    /// Whether it is a ring or a group.
    pub const fn kind(&self) -> FragmentKind {
        self.kind
    }
    /// The PubChem compound the coordinates come from.
    pub const fn pubchem_cid(&self) -> u64 {
        self.pubchem_cid
    }
    /// The capped molecule, with explicit hydrogens.
    pub const fn molecule(&self) -> &Molecule {
        &self.molecule
    }
    /// The ideal position of one atom of [`Self::molecule`], or `None` when
    /// it names none.
    pub fn position(&self, atom: AtomId) -> Option<Quantity<Point3>> {
        let index = self.molecule.atom_ids().position(|id| id == atom)?;
        Some(Quantity::new(self.positions[index], CANONICAL_LENGTH_UNIT))
    }
    /// The IUPAC locant of a ring atom of a ring fragment (`"1"`, `"4a"`), or
    /// `None` for an atom outside the ring, a group's atom, or an atom the
    /// molecule does not have.
    pub fn locant(&self, atom: AtomId) -> Option<&str> {
        let index = self.molecule.atom_ids().position(|id| id == atom)?;
        self.locants.get(index)?.as_deref()
    }
    /// The atom that bonds to the atom the fragment is attached to.
    pub const fn attachment_atom(&self) -> AtomId {
        self.attachment
    }
    /// The atom bonded to the attachment atom that attaching removes, with
    /// any branch beyond it; usually a hydrogen.
    pub const fn leaving_atom(&self) -> AtomId {
        self.leaving
    }
    /// The bond order between the attachment and leaving atoms, which the
    /// new bond takes.
    pub fn attachment_order(&self) -> BondOrder {
        let bond = self
            .molecule
            .bond_between(self.attachment, self.leaving)
            .expect("the leaving atom is bonded to the attachment atom");
        self.molecule.bond(bond).expect("live bond").order
    }
    /// The bond of a ring that
    /// [`StructureEditor::fuse_fragment`](crate::structure::StructureEditor::fuse_fragment)
    /// lays onto the target bond, or `None` for a group.
    ///
    /// It is the first bond, in atom order, between two ring carbons that
    /// each carry a hydrogen and one other heavy neighbor, and without which
    /// the ring's other double bonds still pair its π atoms, so the fused
    /// ring keeps them whatever the target bond's order. Heteroatoms stay off
    /// the shared bond. On a benzene bond, pyridine gives quinoline,
    /// pyrimidine quinazoline, pyrazine quinoxaline, pyrrole indole, furan
    /// benzofuran, thiophene benzothiophene, imidazole benzimidazole,
    /// pyrazole 1H-indazole, oxazole benzoxazole, thiazole benzothiazole,
    /// cyclopentadiene 1H-indene, naphthalene phenanthrene, indole carbazole,
    /// quinoline acridine, and benzimidazole a naphthimidazole.
    pub const fn fusion_bond(&self) -> Option<BondId> {
        self.fusion
    }
    /// The same fragment attached through `atom` instead, which must carry an
    /// explicit hydrogen; that hydrogen leaves (for example pyridine through
    /// a carbon next to the nitrogen).
    ///
    /// # Errors
    ///
    /// [`PlacementError::FragmentAtomWithoutHydrogen`] when `atom` is not an atom
    /// of the fragment with a hydrogen.
    pub fn with_attachment(&self, atom: AtomId) -> Result<Self, PlacementError> {
        let leaving = self
            .molecule
            .neighbors(atom)
            .into_iter()
            .flatten()
            .filter(|neighbor| {
                self.molecule
                    .atom(*neighbor)
                    .is_some_and(|value| value.element.atomic_number() == 1)
            })
            .min()
            .ok_or(PlacementError::FragmentAtomWithoutHydrogen {
                fragment: self.name,
                atom,
            })?;
        Ok(Self {
            attachment: atom,
            leaving,
            ..self.clone()
        })
    }
    /// The atoms an attachment keeps: all but the leaving atom and the branch
    /// beyond it, in molecule order, with their positions.
    pub(crate) fn kept_atoms(&self) -> Vec<(AtomId, Point3)> {
        let mut removed = BTreeSet::from([self.leaving]);
        let mut pending = vec![self.leaving];
        while let Some(atom) = pending.pop() {
            for neighbor in self.molecule.neighbors(atom).into_iter().flatten() {
                if neighbor != self.attachment && removed.insert(neighbor) {
                    pending.push(neighbor);
                }
            }
        }
        self.molecule
            .atom_ids()
            .zip(self.positions.iter().copied())
            .filter(|(atom, _)| !removed.contains(atom))
            .collect()
    }
    /// Canonical positions in molecule atom order.
    pub(crate) fn points(&self) -> &[Point3] {
        &self.positions
    }
}
