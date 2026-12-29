//! Polymer kinds, backbone roles, the atom-name aliases they accept, and
//! the atom name they read.

use crate::topology::{AtomIndex, Topology};

/// The kind of polymer a monomer links into.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum PolymerKind {
    /// A polypeptide: amino acids joined by peptide bonds.
    Peptide,
    /// A polynucleotide, DNA or RNA: nucleotides joined by phosphodiester
    /// bonds.
    NucleicAcid,
}

/// The place of an atom in the backbone of a polymer residue, named by its
/// PDB atom name.
///
/// The backbone of an amino acid is `N CA C O`, and a C terminus adds
/// `OXT`; the backbone of a nucleotide is the phosphate `P OP1 OP2 OP3` and
/// the sugar's chain `O5' C5' C4' C3' O3'`. [`backbone_role`] recognizes
/// the names of other conventions too.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
#[non_exhaustive]
pub enum BackboneRole {
    /// The amide nitrogen of an amino acid, `N`.
    N,
    /// The alpha carbon of an amino acid, `CA`.
    Ca,
    /// The carbonyl carbon of an amino acid, `C`.
    C,
    /// The carbonyl oxygen of an amino acid, `O`.
    O,
    /// The second carboxylate oxygen of a C-terminal amino acid, `OXT`.
    Oxt,
    /// The phosphorus of a nucleotide, `P`.
    P,
    /// The first non-bridging phosphate oxygen of a nucleotide, `OP1`.
    Op1,
    /// The second non-bridging phosphate oxygen of a nucleotide, `OP2`.
    Op2,
    /// The third phosphate oxygen of a 5'-terminal nucleotide, `OP3`.
    Op3,
    /// The sugar's 5' oxygen, `O5'`.
    O5Prime,
    /// The sugar's 5' carbon, `C5'`.
    C5Prime,
    /// The sugar's 4' carbon, `C4'`.
    C4Prime,
    /// The sugar's 3' carbon, `C3'`.
    C3Prime,
    /// The sugar's 3' oxygen, `O3'`.
    O3Prime,
}

named_enum! {
    /// The PDB atom name, such as `CA` or `O5'`.
    BackboneRole, "backbone role", {
        N => "N",
        Ca => "CA",
        C => "C",
        O => "O",
        Oxt => "OXT",
        P => "P",
        Op1 => "OP1",
        Op2 => "OP2",
        Op3 => "OP3",
        O5Prime => "O5'",
        C5Prime => "C5'",
        C4Prime => "C4'",
        C3Prime => "C3'",
        O3Prime => "O3'",
    }
}

impl BackboneRole {
    /// The kind of polymer whose backbone has this role.
    pub const fn kind(self) -> PolymerKind {
        match self {
            Self::N | Self::Ca | Self::C | Self::O | Self::Oxt => PolymerKind::Peptide,
            Self::P
            | Self::Op1
            | Self::Op2
            | Self::Op3
            | Self::O5Prime
            | Self::C5Prime
            | Self::C4Prime
            | Self::C3Prime
            | Self::O3Prime => PolymerKind::NucleicAcid,
        }
    }

    /// Whether only a terminal residue has this role: `OXT`, which only a C
    /// terminus has.
    pub const fn is_terminal(self) -> bool {
        matches!(self, Self::Oxt)
    }
}

/// Names that other conventions give backbone atoms: CHARMM's and
/// GROMACS's C-terminal oxygens and the phosphate oxygens of PDB format
/// version 2.
const ALIASES: [(&str, BackboneRole); 7] = [
    ("OT1", BackboneRole::O),
    ("OC1", BackboneRole::O),
    ("OT2", BackboneRole::Oxt),
    ("OC2", BackboneRole::Oxt),
    ("O1P", BackboneRole::Op1),
    ("O2P", BackboneRole::Op2),
    ("O3P", BackboneRole::Op3),
];

/// The backbone role of the atom named `name` in a monomer of `kind`, or
/// `None` when the name is no backbone atom's.
///
/// A name matches a role's [`name`](BackboneRole::name) or an alias of it,
/// ignoring surrounding white space and ASCII case, with an asterisk or a
/// typographic apostrophe standing for an apostrophe:
///
/// | Role | Also named |
/// | --- | --- |
/// | `O` | `OT1` (CHARMM), `OC1` (GROMACS) |
/// | `OXT` | `OT2` (CHARMM), `OC2` (GROMACS) |
/// | `OP1`, `OP2`, `OP3` | `O1P`, `O2P`, `O3P` (PDB format version 2) |
/// | `O5'` and the other sugar atoms | `O5*` (PDB format version 2) |
///
/// ```
/// use kekule::topology::polymer::{backbone_role, BackboneRole, PolymerKind};
///
/// assert_eq!(backbone_role(PolymerKind::Peptide, "OT2"), Some(BackboneRole::Oxt));
/// assert_eq!(backbone_role(PolymerKind::NucleicAcid, "C4*"), Some(BackboneRole::C4Prime));
/// assert_eq!(backbone_role(PolymerKind::Peptide, "P"), None);
/// ```
pub fn backbone_role(kind: PolymerKind, name: &str) -> Option<BackboneRole> {
    let name = name.trim();
    BackboneRole::ALL
        .into_iter()
        .map(|role| (role.name(), role))
        .chain(ALIASES)
        .find(|&(wanted, role)| role.kind() == kind && names_match(name, wanted))
        .map(|(_, role)| role)
}

/// The atom name that polymer roles read: the label name, which follows the
/// Chemical Component Dictionary, else the author name; `None` when the atom
/// has neither or does not exist.
pub fn atom_name(topology: &Topology, atom: AtomIndex) -> Option<&str> {
    topology
        .label_atom_name(atom)
        .or_else(|| topology.author_atom_name(atom))
}

/// Whether `name` spells `wanted`, ignoring ASCII case, with `*` and `’`
/// standing for `'`.
fn names_match(name: &str, wanted: &str) -> bool {
    let normalized = |c: char| match c {
        '*' | '\u{2019}' => '\'',
        c => c.to_ascii_uppercase(),
    };
    name.chars().map(normalized).eq(wanted.chars())
}
