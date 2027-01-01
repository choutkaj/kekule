//! What a writer does with content its format cannot hold, and the report of
//! what it left out.
use super::GeometryField;
use crate::structure::StructureView;
use crate::topology::AtomIndex;

/// What a structure writer does with state its format cannot represent, such
/// as a periodic cell in a Molfile. Representable state is always written.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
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
/// the XYZ writer (`kekule::xyz::write`).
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
    /// The omissions, in the order the writer first made each kind.
    pub omissions: Vec<WriteOmission>,
}

impl WriteReport {
    /// The report of a writer that omitted nothing.
    pub const fn empty() -> Self {
        Self {
            omissions: Vec::new(),
        }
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
    /// (`kekule::formats::CoordinationReading::DativeBonds`).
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
    /// (`kekule::pdb::PdbChainIdPolicy::SegmentId`).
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
#[doc(hidden)]
pub struct Omissions(Vec<WriteOmission>);

impl Omissions {
    /// Records `omission`, adding its count to an earlier one of its kind.
    /// Zero counts record nothing.
    #[doc(hidden)]
    pub fn record(&mut self, mut omission: WriteOmission) {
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
    #[doc(hidden)]
    pub fn extend(&mut self, omissions: impl IntoIterator<Item = WriteOmission>) {
        for omission in omissions {
            self.record(omission);
        }
    }

    #[doc(hidden)]
    pub fn into_report(self) -> WriteReport {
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

/// The geometry state a format carries beyond positions, for
/// [`StatePolicies`]. Per-atom and set properties are never carried.
///
/// Start from [`Self::POSITIONS`] and add what the format carries.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Carries {
    /// Whether the format carries a periodic cell.
    pub cell: bool,
    /// Whether the format carries a time.
    pub time: bool,
    /// Whether the format carries an MD step.
    pub step: bool,
    /// Whether the format carries velocities.
    pub velocities: bool,
    /// Whether the format carries forces.
    pub forces: bool,
    /// Whether the format carries occupancies and B factors.
    pub sites: bool,
    /// Whether the format carries a geometry's or frame's own properties.
    pub properties: bool,
}

impl Carries {
    /// A format of positions alone.
    pub const POSITIONS: Self = Self {
        cell: false,
        time: false,
        step: false,
        velocities: false,
        forces: false,
        sites: false,
        properties: false,
    };
}

/// What a writer does with the geometry state its format cannot carry: the
/// format's [`Carries`] and the caller's policies, named as the writers'
/// options name them. [`Self::check`] applies them to one structure,
/// geometry, or frame before it is written.
///
/// ```
/// use kekule::diagnostics::{Carries, GeometryField, StatePolicies, UnrepresentablePolicy};
/// use kekule::math::Point3;
/// use kekule::smiles;
/// use kekule::structure::{Positions, Structure};
/// use kekule::units::Time;
///
/// let positions = Positions::from_nm([Point3::new(0.0, 0.0, 0.0)])?;
/// let mut structure = Structure::new(smiles::read("O")?, positions)?;
/// structure.geometry_mut().set_time(Some(Time::from_ps(1.0)))?;
///
/// // A format of positions alone fails on the time, or omits it.
/// let policies = StatePolicies::new(Carries::POSITIONS);
/// let view = structure.as_structure_view();
/// assert_eq!(policies.check(view), Err(GeometryField::Time));
/// let omitting = StatePolicies {
///     annotations: UnrepresentablePolicy::Omit,
///     ..policies
/// };
/// assert_eq!(omitting.check(view).unwrap().len(), 1);
/// // A format that carries times loses nothing.
/// let carried = StatePolicies::new(Carries {
///     time: true,
///     ..Carries::POSITIONS
/// });
/// assert!(carried.check(view).unwrap().is_empty());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, Copy)]
pub struct StatePolicies {
    /// The geometry state the format carries.
    pub carries: Carries,
    /// The policy for velocities and forces.
    pub geometry_metadata: UnrepresentablePolicy,
    /// The policy for times, MD steps, occupancies, and B factors: records
    /// of where a geometry comes from that do not change its atoms or their
    /// positions.
    pub annotations: UnrepresentablePolicy,
    /// The policy for per-atom, own, and set properties.
    pub properties: UnrepresentablePolicy,
    /// The policy for a periodic cell.
    pub cell: UnrepresentablePolicy,
}

impl StatePolicies {
    /// The policies of a format that carries `carries`, failing on every
    /// state it cannot carry.
    #[must_use]
    pub const fn new(carries: Carries) -> Self {
        Self {
            carries,
            geometry_metadata: UnrepresentablePolicy::Fail,
            annotations: UnrepresentablePolicy::Fail,
            properties: UnrepresentablePolicy::Fail,
            cell: UnrepresentablePolicy::Fail,
        }
    }

    /// The policy that decides about `field`.
    const fn of(self, field: GeometryField) -> UnrepresentablePolicy {
        match field {
            GeometryField::Cell => self.cell,
            // Formats state a cell from the coordinate origin, and the atoms
            // keep their positions, so the origin is reported, never refused.
            GeometryField::CellOrigin => UnrepresentablePolicy::Omit,
            GeometryField::AtomProperties
            | GeometryField::Properties
            | GeometryField::SetProperties
            | GeometryField::TopologyProperties => self.properties,
            GeometryField::Time
            | GeometryField::Step
            | GeometryField::Occupancies
            | GeometryField::BFactors => self.annotations,
            GeometryField::Velocities | GeometryField::Forces => self.geometry_metadata,
        }
    }

    /// The state of `view` that the format cannot carry, whatever the
    /// policies decide about it, in the order of [`Self::check`].
    fn lost(self, view: StructureView<'_>) -> Vec<GeometryField> {
        let carries = self.carries;
        let carried = |field| match field {
            GeometryField::Time => carries.time,
            GeometryField::Step => carries.step,
            GeometryField::Velocities => carries.velocities,
            GeometryField::Forces => carries.forces,
            GeometryField::Occupancies | GeometryField::BFactors => carries.sites,
            GeometryField::Properties => carries.properties,
            _ => false,
        };
        let mut fields = Vec::new();
        match view.cell() {
            Some(_) if !carries.cell => fields.push(GeometryField::Cell),
            Some(cell) if !cell.is_at_coordinate_origin() => {
                fields.push(GeometryField::CellOrigin);
            }
            _ => {}
        }
        fields.extend(
            frame_fields(view)
                .chain(site_fields(view))
                .chain(property_fields(view))
                .filter(|&field| !carried(field)),
        );
        fields
    }

    /// Checks the state `view` has that the format cannot carry, in this
    /// order: its cell, or the origin of a cell it carries; its time and MD
    /// step; its velocities and forces; its occupancies and B factors; and
    /// its per-atom and own properties. The first such field under
    /// [`UnrepresentablePolicy::Fail`] is the error; otherwise the result is
    /// the omissions to report once `view` is written. A cell origin is
    /// always reported, never refused, since formats state cells from the
    /// coordinate origin.
    ///
    /// # Errors
    ///
    /// The first field the format cannot carry whose policy fails.
    pub fn check(self, view: StructureView<'_>) -> Result<Vec<WriteOmission>, GeometryField> {
        let lost = self.lost(view);
        if let Some(&field) = lost
            .iter()
            .find(|&&field| self.of(field) == UnrepresentablePolicy::Fail)
        {
            return Err(field);
        }
        Ok(lost
            .into_iter()
            .map(|field| structure_omission(field, 1))
            .collect())
    }
}

/// The omission of `field` from `structures` structures: cells, occupancies,
/// and B factors have omissions of their own.
#[doc(hidden)]
pub fn structure_omission(field: GeometryField, structures: usize) -> WriteOmission {
    match field {
        GeometryField::Cell => WriteOmission::Cell { structures },
        GeometryField::Occupancies => WriteOmission::Occupancies { structures },
        GeometryField::BFactors => WriteOmission::BFactors { structures },
        field => WriteOmission::GeometryState {
            field,
            geometries: structures,
        },
    }
}

/// The occupancies and B factors `view` records.
pub(crate) fn site_fields(view: StructureView<'_>) -> impl Iterator<Item = GeometryField> + use<> {
    [
        (
            view.occupancies()
                .is_some_and(|values| values.iter().any(Option::is_some)),
            GeometryField::Occupancies,
        ),
        (
            view.b_factors()
                .is_some_and(|values| values.iter().any(Option::is_some)),
            GeometryField::BFactors,
        ),
    ]
    .into_iter()
    .filter_map(|(present, field)| present.then_some(field))
}

/// The per-atom and own properties `view` has, in that order.
#[doc(hidden)]
pub fn property_fields(view: StructureView<'_>) -> impl Iterator<Item = GeometryField> + use<> {
    let properties = view.properties();
    [
        (properties.atoms().has_data(), GeometryField::AtomProperties),
        (!properties.owner().is_empty(), GeometryField::Properties),
    ]
    .into_iter()
    .filter_map(|(present, field)| present.then_some(field))
}

/// The time, MD step, velocities, and forces of the geometry `view` that
/// are present, in that order.
#[doc(hidden)]
pub fn frame_fields(view: StructureView<'_>) -> impl Iterator<Item = GeometryField> + use<> {
    [
        (view.time().is_some(), GeometryField::Time),
        (view.step().is_some(), GeometryField::Step),
        (view.velocities().is_some(), GeometryField::Velocities),
        (view.forces().is_some(), GeometryField::Forces),
    ]
    .into_iter()
    .filter_map(|(present, field)| present.then_some(field))
}
