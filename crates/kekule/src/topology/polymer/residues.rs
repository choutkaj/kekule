//! The polymer reads of a residue: its kind, backbone atoms, and guide atom.

use super::{atom_name, backbone_role, BackboneRole, PolymerKind};
use crate::molecule::Element;
use crate::topology::{AtomIndex, ResidueClass, ResidueView};

/// Which atoms [`ResidueView::backbone_atoms`] returns besides the backbone
/// heavy atoms of every monomer of its kind. The default adds neither.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct BackboneOptions {
    terminal: bool,
    hydrogens: bool,
}

impl BackboneOptions {
    /// Whether the roles only a terminal residue has, a C terminus's `OXT`,
    /// count as backbone: the main chain of an amino acid.
    pub const fn terminal(&self) -> bool {
        self.terminal
    }

    /// Sets [`Self::terminal`].
    #[must_use]
    pub const fn with_terminal(mut self, terminal: bool) -> Self {
        self.terminal = terminal;
        self
    }

    /// Whether the residue's hydrogens bonded to its backbone atoms count
    /// as backbone.
    pub const fn hydrogens(&self) -> bool {
        self.hydrogens
    }

    /// Sets [`Self::hydrogens`].
    #[must_use]
    pub const fn with_hydrogens(mut self, hydrogens: bool) -> Self {
        self.hydrogens = hydrogens;
        self
    }
}

impl<'a> ResidueView<'a> {
    /// The kind of polymer this residue is a monomer of, by its class: an
    /// amino acid's is [`PolymerKind::Peptide`], a DNA or RNA nucleotide's
    /// [`PolymerKind::NucleicAcid`], and other residues have none.
    pub fn polymer_kind(self) -> Option<PolymerKind> {
        match self.class() {
            ResidueClass::AminoAcid => Some(PolymerKind::Peptide),
            ResidueClass::DnaNucleotide | ResidueClass::RnaNucleotide => {
                Some(PolymerKind::NucleicAcid)
            }
            _ => None,
        }
    }

    /// The backbone role of `atom`'s name in this residue, which holds it,
    /// by [`backbone_role`].
    fn role_of(self, kind: PolymerKind, atom: AtomIndex) -> Option<BackboneRole> {
        backbone_role(kind, atom_name(self.topology(), atom)?)
    }

    /// The first atom of this residue with backbone role `role`, in atom
    /// order; `None` when the residue is no monomer of the role's kind or
    /// has no atom of that role.
    pub fn backbone_atom(self, role: BackboneRole) -> Option<AtomIndex> {
        let kind = self.polymer_kind().filter(|&kind| kind == role.kind())?;
        self.atoms()
            .iter()
            .copied()
            .find(|&atom| self.role_of(kind, atom) == Some(role))
    }

    /// The backbone atoms of this residue in atom order: the atoms whose
    /// name has a [`BackboneRole`] of the residue's
    /// [`polymer kind`](Self::polymer_kind), with terminal roles and bonded
    /// hydrogens as `options` say. A residue of no polymer kind has none.
    pub fn backbone_atoms(self, options: BackboneOptions) -> Vec<AtomIndex> {
        let Some(kind) = self.polymer_kind() else {
            return Vec::new();
        };
        let topology = self.topology();
        let heavy = self
            .atoms()
            .iter()
            .copied()
            .filter(|&atom| {
                self.role_of(kind, atom)
                    .is_some_and(|role| options.terminal || !role.is_terminal())
            })
            .collect::<Vec<_>>();
        self.atoms()
            .iter()
            .copied()
            .filter(|&atom| {
                heavy.contains(&atom)
                    || options.hydrogens
                        && topology
                            .atom(atom)
                            .is_some_and(|value| value.element() == Element::H)
                        && topology
                            .neighbors(atom)
                            .into_iter()
                            .flatten()
                            .any(|neighbor| heavy.contains(&neighbor))
            })
            .collect()
    }

    /// The atom a trace of the polymer passes through: an amino acid's `CA`,
    /// and a nucleotide's `P`, else at a 5' end without a phosphate its
    /// `O5'`, else its `C5'`. `None` for a residue of no polymer kind or
    /// without such an atom.
    pub fn guide_atom(self) -> Option<AtomIndex> {
        match self.polymer_kind()? {
            PolymerKind::Peptide => self.backbone_atom(BackboneRole::Ca),
            PolymerKind::NucleicAcid => [
                BackboneRole::P,
                BackboneRole::O5Prime,
                BackboneRole::C5Prime,
            ]
            .into_iter()
            .find_map(|role| self.backbone_atom(role)),
        }
    }
}
