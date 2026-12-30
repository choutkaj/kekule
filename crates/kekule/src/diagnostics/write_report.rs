//! What a writer does with content its format cannot hold, and the report of
//! what it left out.
use super::GeometryField;
use crate::topology::AtomIndex;

/// What a structure writer does with state its format cannot represent, such
/// as a periodic cell in a Molfile. Representable state is always written.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum UnrepresentablePolicy {
    /// Fail rather than write a record that silently lacks the state.
    #[default]
    Fail,
    /// Write the record without the state.
    Omit,
}

/// What a structure writer left out of its output: content the caller chose
/// [`UnrepresentablePolicy::Omit`] for, and content a writer gives no such
/// choice for because its format can never carry it, such as the bonds of
/// the [XYZ writer](crate::xyz::write).
///
/// A writer reports every omission it makes, once per kind, with the number
/// of entities it affects summed over everything one call writes. An empty
/// report means the output holds everything the source does that the format
/// can carry.
///
/// Collecting omissions into a report merges repeated kinds by summing their
/// counts and drops zero counts, as writers do.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WriteReport {
    omissions: Vec<WriteOmission>,
}

impl WriteReport {
    /// The report of a writer that omitted nothing.
    pub(crate) const fn empty() -> Self {
        Self {
            omissions: Vec::new(),
        }
    }

    /// The omissions, in the order the writer first made each kind.
    pub fn omissions(&self) -> &[WriteOmission] {
        &self.omissions
    }

    /// Whether the writer omitted nothing.
    pub fn is_empty(&self) -> bool {
        self.omissions.is_empty()
    }
}

impl FromIterator<WriteOmission> for WriteReport {
    fn from_iter<I: IntoIterator<Item = WriteOmission>>(omissions: I) -> Self {
        let mut collected = Omissions::default();
        collected.extend(omissions);
        collected.into_report()
    }
}

/// One kind of content a writer omitted, with how much of it.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum WriteOmission {
    /// Implicit-hydrogen counts of this many atoms that readers of the format
    /// do not recover: PDB and mmCIF readers infer counts from valence in
    /// place of fixed ones, and XYZ readers fix every count at zero.
    ImplicitHydrogens {
        /// The atoms whose counts were left out.
        atoms: usize,
    },
    /// Formal charges of this many atoms that readers do not give back. XYZ
    /// has no charges. PDB and mmCIF readers derive the charges of residues
    /// their templates cover and ignore a stated 0 in a residue without
    /// hydrogens, so a neutral lysine `NZ` without hydrogens reads as +1.
    FormalCharges {
        /// The atoms whose charges readers do not give back.
        atoms: usize,
        /// The first such atom in written order.
        first: Option<AtomIndex>,
    },
    /// Isotopes the format cannot name, of this many atoms.
    Isotopes {
        /// The atoms written as their element alone.
        atoms: usize,
    },
    /// Radical electrons of this many atoms.
    Radicals {
        /// The atoms written without their radicals.
        atoms: usize,
    },
    /// Atom-map numbers of this many atoms.
    AtomMaps {
        /// The atoms written without their atom maps.
        atoms: usize,
    },
    /// Represented stereo of this many molecule instances.
    Stereo {
        /// The molecule instances written without their stereo.
        molecules: usize,
    },
    /// Named hierarchy atom sites of this many atoms: their atom names and
    /// their residues and chains.
    AtomSites {
        /// The atoms written without their sites.
        atoms: usize,
    },
    /// Bonds the format's connectivity records cannot state, left out.
    Bonds {
        /// The bonds left out.
        bonds: usize,
    },
    /// Metal coordination records of the source's provenance, of this many
    /// records, that the output does not state: records that no longer
    /// match the written structure, and, in PDB, records that not every
    /// geometry or item states, that name a chain written as a segment
    /// identifier, whose partners are not one metal and one non-metal, or
    /// whose partner identifiers also name another atom. A record that
    /// several geometries state counts once.
    Coordination {
        /// The records left out.
        records: usize,
    },
    /// Dative bonds between residues, of this many bonds, written as metal
    /// coordination (mmCIF `metalc`, PDB `CONECT`), which macromolecular
    /// readers record in the provenance rather than as bonds unless they read
    /// coordination as dative bonds
    /// ([`CoordinationReading::DativeBonds`](crate::formats::CoordinationReading::DativeBonds)).
    CoordinationBonds {
        /// The bonds written so.
        bonds: usize,
    },
    /// Residues whose bonds differ from the component dictionary that
    /// readers apply to them, so readers will see the dictionary's bonds.
    DictionaryBonds {
        /// The residues affected.
        residues: usize,
    },
    /// Bonds the structure lacks that readers make from distance, between
    /// this many atom pairs: a standard polymer link between residues
    /// adjacent along a chain, or a disulfide between cysteine `SG` atoms,
    /// whose atoms lie within bonding distance. PDB and mmCIF have no record
    /// that keeps two atoms unbonded.
    InferredBonds {
        /// The atom pairs readers bond.
        bonds: usize,
    },
    /// A periodic cell the format cannot carry, of this many written
    /// structures or blocks.
    Cell {
        /// The structures or blocks written without their cell.
        structures: usize,
    },
    /// Crystallographic occupancies of this many written structures.
    Occupancies {
        /// The structures written without their occupancies.
        structures: usize,
    },
    /// Crystallographic B factors of this many written structures.
    BFactors {
        /// The structures written without their B factors.
        structures: usize,
    },
    /// Chain identifiers the format's chain field cannot hold, of this many
    /// chains, written in another field that readers taking chains from the
    /// chain field alone do not see: PDB segment identifiers
    /// ([`crate::pdb::PdbChainIdPolicy::SegmentId`]).
    ChainIds {
        /// The chains written so.
        chains: usize,
    },
    /// Geometry or trajectory frame state the format cannot carry.
    GeometryState {
        /// The state left out.
        field: GeometryField,
        /// The geometries or frames whose state was left out.
        geometries: usize,
    },
}

/// Collects a writer's omissions, merging repeated kinds by summing counts.
#[derive(Debug, Default)]
pub(crate) struct Omissions(Vec<WriteOmission>);

impl Omissions {
    /// Records `omission`, adding its count to an earlier one of its kind.
    /// Zero counts record nothing.
    pub(crate) fn record(&mut self, mut omission: WriteOmission) {
        let added = *count_mut(&mut omission);
        if added == 0 {
            return;
        }
        let same_kind = |existing: &WriteOmission| match (existing, &omission) {
            (
                WriteOmission::GeometryState { field: a, .. },
                WriteOmission::GeometryState { field: b, .. },
            ) => a == b,
            _ => std::mem::discriminant(existing) == std::mem::discriminant(&omission),
        };
        let Some(existing) = self.0.iter_mut().find(|existing| same_kind(existing)) else {
            self.0.push(omission);
            return;
        };
        *count_mut(existing) += added;
        if let (
            WriteOmission::FormalCharges { first, .. },
            WriteOmission::FormalCharges { first: other, .. },
        ) = (existing, omission)
        {
            *first = first.or(other);
        }
    }

    /// Records each of `omissions` in turn.
    pub(crate) fn extend(&mut self, omissions: impl IntoIterator<Item = WriteOmission>) {
        for omission in omissions {
            self.record(omission);
        }
    }

    pub(crate) fn into_report(self) -> WriteReport {
        WriteReport { omissions: self.0 }
    }
}

/// The count of entities `omission` affects.
fn count_mut(omission: &mut WriteOmission) -> &mut usize {
    use WriteOmission as O;
    match omission {
        O::ImplicitHydrogens { atoms }
        | O::FormalCharges { atoms, .. }
        | O::Isotopes { atoms }
        | O::Radicals { atoms }
        | O::AtomMaps { atoms }
        | O::AtomSites { atoms } => atoms,
        O::Stereo { molecules } => molecules,
        O::Bonds { bonds } | O::CoordinationBonds { bonds } | O::InferredBonds { bonds } => bonds,
        O::Coordination { records } => records,
        O::DictionaryBonds { residues } => residues,
        O::ChainIds { chains } => chains,
        O::Cell { structures }
        | O::Occupancies { structures }
        | O::BFactors { structures }
        | O::GeometryState {
            geometries: structures,
            ..
        } => structures,
    }
}
