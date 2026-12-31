//! The messages of rejected topology edits and publications. A rejected edit
//! changes nothing, and a rejected publication publishes nothing.

use crate::diagnostics::{EditError, EditErrorKind};
use crate::properties::PropertyDomain;
use crate::stereo::{StereoElementId, StereoGroupId, StereoViolation};

use super::{AtomIndex, BondIndex, ChainIndex, ResidueIndex};

impl EditError {
    /// The atom is deleted or does not exist.
    #[doc(hidden)]
    pub fn missing_atom(atom: AtomIndex) -> Self {
        Self::new(
            EditErrorKind::MissingAtom(atom),
            format!("Atom {} does not exist.", atom.index()),
        )
    }

    /// The bond is deleted or does not exist.
    #[doc(hidden)]
    pub fn missing_bond(bond: BondIndex) -> Self {
        Self::new(
            EditErrorKind::MissingBond(bond),
            format!("Bond {} does not exist.", bond.index()),
        )
    }

    /// The chain is deleted or does not exist.
    #[doc(hidden)]
    pub fn missing_chain(chain: ChainIndex) -> Self {
        Self::new(
            EditErrorKind::MissingChain(chain),
            format!("Chain {} does not exist.", chain.index()),
        )
    }

    /// The residue is deleted or does not exist.
    #[doc(hidden)]
    pub fn missing_residue(residue: ResidueIndex) -> Self {
        Self::new(
            EditErrorKind::MissingResidue(residue),
            format!("Residue {} does not exist.", residue.index()),
        )
    }

    /// The stereo element does not exist.
    #[doc(hidden)]
    pub fn missing_stereo_element(element: StereoElementId) -> Self {
        Self::new(
            EditErrorKind::MissingStereoElement(element),
            format!("Stereo element {} does not exist.", element.index()),
        )
    }

    /// The stereo group does not exist.
    #[doc(hidden)]
    pub fn missing_stereo_group(group: StereoGroupId) -> Self {
        Self::new(
            EditErrorKind::MissingStereoGroup(group),
            format!("Stereo group {} does not exist.", group.index()),
        )
    }

    /// A stereo element or group is inconsistent with the graph or with the
    /// other stereo assertions.
    #[doc(hidden)]
    pub fn invalid_stereo(violation: StereoViolation) -> Self {
        let message = violation.to_string();
        Self::new(EditErrorKind::InvalidStereo(vec![violation]), message)
    }

    /// A bond would join an atom to itself.
    #[doc(hidden)]
    pub fn self_bond(atom: AtomIndex) -> Self {
        Self::new(
            EditErrorKind::SelfBond(atom),
            format!("Cannot bond {atom} to itself."),
        )
    }

    /// A bond between these atoms already exists.
    #[doc(hidden)]
    pub fn duplicate_bond(a: AtomIndex, b: AtomIndex) -> Self {
        Self::new(
            EditErrorKind::DuplicateBond { a, b },
            format!("Atom {} and {b} are already bonded.", a.index()),
        )
    }

    /// An edit would raise an atom's fixed implicit-hydrogen count past 255,
    /// the most an
    /// [`ImplicitHydrogens::Fixed`](crate::molecule::ImplicitHydrogens::Fixed)
    /// count holds.
    #[doc(hidden)]
    pub fn hydrogen_count_overflow(atom: AtomIndex, count: usize) -> Self {
        Self::new(
            EditErrorKind::HydrogenCountOverflow { atom, count },
            format!(
                "Atom {} would have {count} implicit hydrogens. The most is 255.",
                atom.index()
            ),
        )
    }

    /// Bonds an edit added to an atom took it past its largest allowed
    /// valence, with no hydrogen left to give up.
    #[doc(hidden)]
    pub fn hydrogen_deficit(atom: AtomIndex, missing: usize) -> Self {
        Self::new(
            EditErrorKind::HydrogenDeficit { atom, missing },
            format!(
                "Atom {} has {missing} more bond valence than its hydrogens can give up. \
                 Delete a hydrogen, or set its hydrogen count or charge.",
                atom.index()
            ),
        )
    }

    /// A neutral chlorine, bromine, or iodine with only oxygen neighbors and
    /// explicit valence 3, 5, or 7 still has `X=O` bonds. Canonical
    /// chemistry separates them as `[X+]-[O-]`; call
    /// [`TopologyEditor::normalize_oxohalogens`](super::TopologyEditor::normalize_oxohalogens)
    /// before publishing.
    #[doc(hidden)]
    pub fn unnormalized_oxohalogen(atom: AtomIndex) -> Self {
        Self::new(
            EditErrorKind::UnnormalizedOxohalogen { atom },
            format!("Halogen {atom} has oxo double bonds. Normalize oxohalogens first."),
        )
    }

    /// A property edit of a topology failed with `cause`.
    #[doc(hidden)]
    pub fn property(cause: EditError) -> Self {
        Self::new(
            EditErrorKind::Property,
            "Cannot edit the topology properties.",
        )
        .with_source(cause)
    }

    /// Property rows of an appended topology could not be copied into the
    /// `domain` table.
    #[doc(hidden)]
    pub fn append_property(domain: PropertyDomain) -> impl Fn(EditError) -> Self {
        move |cause| {
            Self::new(
                EditErrorKind::AppendProperty { domain },
                format!("Cannot append the {domain} properties."),
            )
            .with_source(cause)
        }
    }
}
