use super::*;

/// A checked structural operation or publication failed. No partial owner is published.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum TopologyEditError {
    /// Publication was requested with no atoms left.
    EmptyTopology,
    /// An atom handle is deleted or belongs to another editor.
    InvalidAtom(EditAtomId),
    /// A bond handle is deleted or belongs to another editor.
    InvalidBond(EditBondId),
    /// A chain handle is deleted or belongs to another editor.
    InvalidChain(EditChainId),
    /// A residue handle is deleted or belongs to another editor.
    InvalidResidue(EditResidueId),
    /// An atom-site handle is deleted or belongs to another editor.
    InvalidAtomSite(EditAtomSiteId),
    /// A source-topology atom has no live editing handle.
    InvalidSourceAtom(InstanceAtomId),
    /// A source-topology bond has no live editing handle.
    InvalidSourceBond(InstanceBondId),
    /// A source molecule instance is absent or no longer matches its edited atoms.
    InvalidSourceInstance(MoleculeInstanceId),
    /// The editor has no source topology, or its source has no such
    /// definition.
    InvalidSourceDefinition(MoleculeDefinitionId),
    /// The molecule whose stereo a source instance should take does not have
    /// the instance's atoms and bonds.
    StereoSourceMismatch(MoleculeInstanceId),
    /// A source-topology chain has no live editing handle.
    InvalidSourceChain(ChainId),
    /// A source-topology residue has no live editing handle.
    InvalidSourceResidue(ResidueId),
    /// A source-topology atom site has no live editing handle.
    InvalidSourceAtomSite(AtomSiteId),
    /// The atom already has a hierarchy site.
    DuplicateAtomPlacement(EditAtomId),
    /// An edit would raise an atom's fixed implicit-hydrogen count past 255,
    /// the most an
    /// [`ImplicitHydrogens::Fixed`](crate::molecule::ImplicitHydrogens::Fixed)
    /// count holds.
    HydrogenCountOverflow {
        /// The atom.
        atom: EditAtomId,
        /// The count it would hold.
        count: usize,
    },
    /// Bonds an edit added to an atom took it past its largest allowed
    /// valence, with no hydrogen left to give up.
    HydrogenDeficit {
        /// The atom.
        atom: EditAtomId,
        /// The hydrogens it lacks.
        missing: usize,
    },
    /// A molecule edit failed; see the source.
    Molecule(Box<MoleculeError>),
    /// An edited molecule could not be published; see the source.
    Publication(MoleculePublicationError),
    /// The edited topology could not be published; see the source.
    Topology(Box<TopologyBuildError>),
    /// A hierarchy edit failed; see the source.
    Hierarchy(HierarchyError),
    /// A property edit failed; see the source.
    Property(Box<PropertyError>),
    /// Property rows of an appended topology could not be copied into a table.
    AppendProperty {
        /// The table whose rows could not be appended.
        domain: crate::properties::PropertyDomain,
        /// The cause, also the source.
        error: Box<PropertyError>,
    },
}

impl fmt::Display for TopologyEditError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        use crate::failure::Capitalized;
        match self {
            Self::EmptyTopology => f.write_str("The edited topology has no atoms."),
            Self::InvalidAtom(id) => deleted_or_foreign(f, id),
            Self::InvalidBond(id) => deleted_or_foreign(f, id),
            Self::InvalidChain(id) => deleted_or_foreign(f, id),
            Self::InvalidResidue(id) => deleted_or_foreign(f, id),
            Self::InvalidAtomSite(id) => deleted_or_foreign(f, id),
            Self::InvalidSourceAtom(id) => no_live_handle(f, id),
            Self::InvalidSourceBond(id) => no_live_handle(f, id),
            Self::InvalidSourceInstance(id) => write!(
                f,
                "Molecule {id} is not in the editor or no longer matches its edited atoms."
            ),
            Self::InvalidSourceDefinition(id) => {
                write!(f, "Molecule {id} is not in the editor's source topology.")
            }
            Self::StereoSourceMismatch(id) => write!(
                f,
                "The molecule with the new stereo does not have the atoms and bonds of {id}."
            ),
            Self::InvalidSourceChain(id) => no_live_handle(f, id),
            Self::InvalidSourceResidue(id) => no_live_handle(f, id),
            Self::InvalidSourceAtomSite(id) => no_live_handle(f, id),
            Self::DuplicateAtomPlacement(id) => {
                write!(f, "{} already has a hierarchy site.", Capitalized(id))
            }
            Self::HydrogenCountOverflow { atom, count } => write!(
                f,
                "{} would have {count} implicit hydrogens. The most is 255.",
                Capitalized(atom)
            ),
            Self::HydrogenDeficit { atom, missing } => write!(
                f,
                "{} has {missing} more bond valence than its hydrogens can give up. \
                 Delete a hydrogen, or set its hydrogen count or charge.",
                Capitalized(atom)
            ),
            Self::Molecule(_) => f.write_str("Cannot edit the molecule."),
            Self::Publication(_) => f.write_str("Cannot publish the edited molecule."),
            Self::Topology(_) => f.write_str("Cannot publish the edited topology."),
            Self::Hierarchy(_) => f.write_str("Cannot edit the hierarchy."),
            Self::Property(error) => error.fmt(f),
            Self::AppendProperty { domain, .. } => {
                write!(f, "Cannot append the {domain} properties.")
            }
        }
    }
}

fn deleted_or_foreign(f: &mut fmt::Formatter<'_>, id: &dyn fmt::Display) -> fmt::Result {
    write!(
        f,
        "{} is deleted or belongs to another editor.",
        crate::failure::Capitalized(id)
    )
}

fn no_live_handle(f: &mut fmt::Formatter<'_>, id: &dyn fmt::Display) -> fmt::Result {
    write!(
        f,
        "{} of the source topology is deleted in the editor.",
        crate::failure::Capitalized(id)
    )
}

impl std::error::Error for TopologyEditError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Molecule(e) => Some(e.as_ref()),
            Self::Publication(e) => Some(e),
            Self::Topology(e) => Some(e.as_ref()),
            Self::Hierarchy(e) => Some(e),
            Self::Property(e) => e.source(),
            Self::AppendProperty { error, .. } => Some(error.as_ref()),
            _ => None,
        }
    }
}
impl From<MoleculeError> for TopologyEditError {
    fn from(error: MoleculeError) -> Self {
        Self::Molecule(Box::new(error))
    }
}
impl From<MoleculePublicationError> for TopologyEditError {
    fn from(error: MoleculePublicationError) -> Self {
        Self::Publication(error)
    }
}
impl From<TopologyBuildError> for TopologyEditError {
    fn from(error: TopologyBuildError) -> Self {
        Self::Topology(Box::new(error))
    }
}
impl From<HierarchyError> for TopologyEditError {
    fn from(error: HierarchyError) -> Self {
        Self::Hierarchy(error)
    }
}
impl From<PropertyError> for TopologyEditError {
    fn from(error: PropertyError) -> Self {
        Self::Property(Box::new(error))
    }
}
