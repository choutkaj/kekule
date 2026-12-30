//! PDB writing of structures and structure sets.
//!
//! A written entry holds these records, in this order:
//! - `SEQRES` for chains whose sequence has residues the structure lacks
//!   or that a chain break opens inside, with the residues' names where the source's entity gives them and
//!   `UNK` elsewhere;
//! - `LINK` for the metal coordination the source's provenance states, when the
//!   source has them ([`PdbSource::with_provenance`]);
//! - `CRYST1` for a representable cell;
//! - `MODEL` and `ENDMDL` around each geometry of a structure set, none
//!   for a single structure;
//! - `ATOM` and `HETATM`, each residue's atoms together in atom order and
//!   each chain's residues in chain order, unplaced ones after a sequence,
//!   with a `TER` after the
//!   last polymer residue of each chain holding amino acids or nucleotides;
//! - `CONECT` for the bonds a reader cannot derive from the Chemical
//!   Component Dictionary;
//! - `END`.
//!
//! A chain identifier longer than the one-character chain column, such as
//! the `SOL1` and `ION1` chains [`crate::build::solvate`] adds, is
//! written as a segment identifier under [`PdbChainIdPolicy::SegmentId`].
use crate::algorithms::within_bonding_distance;
use crate::diagnostics::{Countable, LengthMismatch};
use crate::fixed_u32_id::FixedId;
use crate::provenance::{SourcedStructure, SourcedStructureSet, StructureProvenance};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::convert::Infallible;
use std::io::Write;
use std::sync::Arc;

use super::document::PdbAtomKind;
use crate::algorithms::{implied_charges, is_metal, MetalBondReading};
use crate::ccd::{
    structure_element_symbol, Component, ComponentDictionary, ComponentLibrary, DictionaryCharges,
    ResidueTemplate, TemplateSources,
};
use crate::diagnostics::{AtomField, CellReason, Format, FormatError};
use crate::diagnostics::{Omissions, UnrepresentablePolicy, WriteOmission, WriteReport};
use crate::io::macromolecular::pdb::{
    place_sequence, read_residues, ChainMember, PdbResidue, PdbSite,
};
use crate::io::macromolecular::{StructureInterpretation, StructureSetInterpretation};
use crate::io::mmcif::write::cell_values;
use crate::io::residue_bonds::inference::{
    adjacent_residues, atom_evidence, is_coordination, leaves_out_hydrogen, polymer_sides,
    template_bond, undeclared_link, unobserved_hydrogens, BondedAtom, DonorBonds, PolymerPlace,
};
use crate::io::residue_bonds::{find_disulfides, DisulfideAtom};
use crate::io::residue_bonds::{
    is_acid_hydroxyl, link_sides, overfull_atoms, reader_protonation, reads_as_metal_donor,
    standard_link, true_ends, water_atom_name, writer_templates, Protonation, ResidueEvidence,
    StandardLink,
};
use crate::io::write_policy::{
    check_geometry_state, record_multi_model_structure_set, record_structure_set_properties,
    Carries, StatePolicies,
};
use crate::math::{PeriodicCell, PeriodicCellError, Point3};
use crate::molecule::{BondOrder, Element, ImplicitHydrogens};
use crate::structure::{AsStructureView, Structure, StructureSet, StructureView};
use crate::topology::{
    is_water, AtomIndex, ChainIndex, MoleculeClass, ResidueClass, ResidueIndex, Topology,
};
use crate::units::{Area, ANGSTROM_PER_NM};

/// PDB carries occupancies and B factors, and a cell when [`entry_cell`]
/// can write it.
const PDB_CARRIES: Carries = Carries {
    cell: true,
    sites: true,
    ..Carries::POSITIONS
};

/// The smallest residue sequence number four columns hold.
const MIN_RESIDUE_NUMBER: i64 = -999;
/// The largest residue sequence number four hybrid-36 columns hold.
const MAX_RESIDUE_NUMBER: i64 = 2_436_111;

/// How the PDB writer writes a chain identifier longer than PDB's
/// one-character chain column.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub enum PdbChainIdPolicy {
    /// Fail with [`PdbWriteErrorKind::InvalidChainId`].
    #[default]
    Fail,
    /// Write an identifier of up to four printable ASCII characters, such as
    /// a chain [`crate::build::solvate`] adds, in the segment identifier
    /// columns 73-76 and leave the chain column blank, as CHARMM and NAMD
    /// name segments. Kekule's PDB reader, like CHARMM and VMD, reads the
    /// segment of an atom with a blank chain column as its chain, so the
    /// chain keeps its identifier; readers that take chains from the chain
    /// column alone see a blank chain. [`WriteOmission::ChainIds`] counts the
    /// chains written so; a longer identifier still fails.
    SegmentId,
}

/// Options of the PDB writer.
///
/// The default fails on every state PDB cannot carry. Identifiers that do
/// not fit their columns fail, as omitting or shortening them would change
/// which atoms a reader identifies, except chain identifiers that
/// [`PdbChainIdPolicy::SegmentId`] writes as segment identifiers.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct PdbWriteOptions {
    geometry_metadata: UnrepresentablePolicy,
    properties: UnrepresentablePolicy,
    cell: UnrepresentablePolicy,
    implicit_hydrogens: UnrepresentablePolicy,
    chemistry: UnrepresentablePolicy,
    chain_ids: PdbChainIdPolicy,
    components: Option<Arc<ComponentLibrary>>,
    dictionary: Option<Arc<ComponentDictionary>>,
}

impl PdbWriteOptions {
    /// The state of geometries that PDB cannot carry, whether of a structure,
    /// a structure set, or a trajectory frame. A PDB reader gives geometries
    /// without an order, so by default a set fails to write when a geometry
    /// has a place in its order (a frame's time and MD step among them),
    /// velocities, or forces, or when its time order has neither times nor
    /// steps; so does a single geometry with a place, or a geometry or
    /// structure with velocities or forces.
    /// [`UnrepresentablePolicy::Omit`] writes the models without them and
    /// reports a [`WriteOmission::GeometryState`] for each field.
    pub const fn geometry_metadata(&self) -> UnrepresentablePolicy {
        self.geometry_metadata
    }

    /// Sets [`Self::geometry_metadata`].
    #[must_use]
    pub const fn with_geometry_metadata(
        mut self,
        geometry_metadata: UnrepresentablePolicy,
    ) -> Self {
        self.geometry_metadata = geometry_metadata;
        self
    }

    /// A structure's per-atom and own properties and the
    /// properties and columns of a structure set or of a geometry's set,
    /// which PDB cannot carry: by default a structure or set with any fails to write, and
    /// under [`UnrepresentablePolicy::Omit`] the report names each
    /// ([`WriteOmission::GeometryState`]).
    pub const fn properties(&self) -> UnrepresentablePolicy {
        self.properties
    }

    /// Sets [`Self::properties`].
    #[must_use]
    pub const fn with_properties(mut self, properties: UnrepresentablePolicy) -> Self {
        self.properties = properties;
        self
    }

    /// The policies for the state of one structure.
    const fn state_policies(&self) -> StatePolicies {
        StatePolicies {
            carries: PDB_CARRIES,
            geometry_metadata: self.geometry_metadata,
            properties: self.properties,
            cell: self.cell,
        }
    }

    /// A periodic cell `CRYST1` cannot carry as the structure's cell: one not
    /// periodic along all three axes, not in the standard crystallographic
    /// orientation, differing between geometries, or written as PDB's
    /// 1 Å placeholder cube. By default such a cell fails to write;
    /// representable cells are written as `CRYST1` in space group P 1.
    pub const fn cell(&self) -> UnrepresentablePolicy {
        self.cell
    }

    /// Sets [`Self::cell`].
    #[must_use]
    pub const fn with_cell(mut self, cell: UnrepresentablePolicy) -> Self {
        self.cell = cell;
        self
    }

    /// Fixed implicit-hydrogen counts, which PDB cannot carry: readers infer
    /// implicit hydrogens from valence. A count readers fix again is written
    /// as it is: that of an atom whose residue lacks a leaving atom bonded to
    /// it, such as the carbonyl carbon of a residue without `OXT`, or of a
    /// polymer linking atom whose neighbour the chain lacks, such as the `N`
    /// after a gap. `SEQRES` states the residues past a chain end that is
    /// such a gap. By default
    /// another atom with one fails to write; [`UnrepresentablePolicy::Omit`]
    /// writes it without the count and reports
    /// [`WriteOmission::ImplicitHydrogens`]. Structures whose files list
    /// every atom, such as XYZ interpretations, fix their counts at zero.
    pub const fn implicit_hydrogens(&self) -> UnrepresentablePolicy {
        self.implicit_hydrogens
    }

    /// Sets [`Self::implicit_hydrogens`].
    #[must_use]
    pub const fn with_implicit_hydrogens(
        mut self,
        implicit_hydrogens: UnrepresentablePolicy,
    ) -> Self {
        self.implicit_hydrogens = implicit_hydrogens;
        self
    }

    /// Other represented chemistry PDB cannot carry: isotopes other than
    /// deuterium and tritium, radicals, atom maps, represented stereo, bonds
    /// `CONECT` cannot state (see [`PdbWriteErrorKind::UnsupportedBondOrder`]),
    /// residue bonds that differ from the dictionary readers apply (see
    /// [`PdbWriteErrorKind::DictionaryBondConflict`]), charges readers
    /// derive differently (see [`PdbWriteErrorKind::ChargeNotReadBack`]),
    /// and atoms the structure leaves unbonded that readers bond from their
    /// distance (see [`PdbWriteErrorKind::InferredBond`]). By
    /// default it fails to write; [`UnrepresentablePolicy::Omit`] writes the
    /// records without it and reports each kind left out. Fixed implicit-hydrogen counts have
    /// their own policy, [`Self::implicit_hydrogens`].
    pub const fn chemistry(&self) -> UnrepresentablePolicy {
        self.chemistry
    }

    /// Sets [`Self::chemistry`].
    #[must_use]
    pub const fn with_chemistry(mut self, chemistry: UnrepresentablePolicy) -> Self {
        self.chemistry = chemistry;
        self
    }

    /// Chain identifiers longer than PDB's one-character chain column: by
    /// default they fail; [`PdbChainIdPolicy::SegmentId`] writes those of up
    /// to four characters as segment identifiers.
    pub const fn chain_ids(&self) -> PdbChainIdPolicy {
        self.chain_ids
    }

    /// Sets [`Self::chain_ids`].
    #[must_use]
    pub const fn with_chain_ids(mut self, chain_ids: PdbChainIdPolicy) -> Self {
        self.chain_ids = chain_ids;
        self
    }

    /// The templates readers of the entry consult before the bundled ones,
    /// as [`ConnectivityOptions::components`](crate::formats::ConnectivityOptions::components)
    /// gives them. The writer leaves out the bonds and fixed hydrogen
    /// counts that reading with them gives back, and checks residue bonds
    /// against them. `None` by default: readers use the bundled templates.
    pub fn components(&self) -> Option<&Arc<ComponentLibrary>> {
        self.components.as_ref()
    }

    /// Sets [`Self::components`].
    #[must_use]
    pub fn with_components(mut self, components: Option<Arc<ComponentLibrary>>) -> Self {
        self.components = components;
        self
    }

    /// The component dictionary readers of the entry consult, as
    /// [`ConnectivityOptions::dictionary`](crate::formats::ConnectivityOptions::dictionary)
    /// gives it. Without it, a reader cannot tell the bonds the writer
    /// leaves out, so set it only when readers have the dictionary. `None`
    /// by default.
    pub fn dictionary(&self) -> Option<&Arc<ComponentDictionary>> {
        self.dictionary.as_ref()
    }

    /// Sets [`Self::dictionary`].
    #[must_use]
    pub fn with_dictionary(mut self, dictionary: Option<Arc<ComponentDictionary>>) -> Self {
        self.dictionary = dictionary;
        self
    }
}

fn fail(issue: PdbWriteErrorKind) -> FormatError {
    FormatError::write(Format::Pdb, issue.kind(), issue.to_string()).with_format_detail(issue)
}

/// One PDB entry to write: a structure or a structure set, and the
/// provenance whose metal coordination it states.
///
/// Convert from `&Structure`, `&StructureSet`, [`StructureView`],
/// `&SourcedStructure`, `&SourcedStructureSet`, `&StructureInterpretation`,
/// or `&StructureSetInterpretation`; all but the first three keep their
/// source's provenance. [`Self::structure`] accepts
/// any borrowed structure view, such as a geometry of a structure set or a
/// trajectory frame, whose own state fails to write unless the write
/// options omit it.
#[derive(Debug, Clone, Copy)]
pub struct PdbSource<'a> {
    content: Content<'a>,
    provenance: Option<&'a [StructureProvenance]>,
}

#[derive(Debug, Clone, Copy)]
enum Content<'a> {
    Structure(StructureView<'a>),
    StructureSet(&'a StructureSet),
}

impl<'a> PdbSource<'a> {
    /// One structure, written without `MODEL` records.
    pub fn structure(structure: &'a (impl AsStructureView + ?Sized)) -> Self {
        Self {
            content: Content::Structure(structure.as_structure_view()),
            provenance: None,
        }
    }

    /// A structure set, one `MODEL` per geometry in geometry order. The state PDB
    /// cannot carry follows [`PdbWriteOptions::geometry_metadata`], and the
    /// set's and geometries' properties [`PdbWriteOptions::properties`].
    pub fn structure_set(set: &'a StructureSet) -> Self {
        Self {
            content: Content::StructureSet(set),
            provenance: None,
        }
    }

    /// States the metal coordination of the source's provenance as `LINK`
    /// records: one record of it for a structure, one per geometry for a structure
    /// set. Coordination between residues is no bond of the
    /// structure, so without provenance the entry has no `LINK` records.
    ///
    /// Each record names both partners as their atom records do, with blank
    /// alternate locations, the identity symmetry operator `1555`, and the
    /// partners' distance in the first structure. `LINK` records belong to
    /// the entry rather than to a model, so a structure set states the
    /// coordination every provenance states. Each pair of atoms is stated once.
    /// A record is left out and counted as [`WriteOmission::Coordination`]
    /// when:
    /// - the structure no longer matches the provenance: a partner is missing,
    ///   or it has other names or another component than the
    ///   provenance recorded;
    /// - another provenance of the structure set does not state it;
    /// - a partner's chain is written as a segment identifier, which the
    ///   `LINK` chain column cannot hold;
    /// - the partners are not one metal and one non-metal, such as two metal
    ///   ions an mmCIF `metalc` row joins: readers take such a `LINK` for a
    ///   bond;
    /// - a partner's identifiers also name another atom: readers take a blank
    ///   chain or insertion code in a `LINK` for any, so residue `10` also
    ///   names residue `10A`.
    #[must_use]
    pub fn with_provenance(mut self, provenance: &'a [StructureProvenance]) -> Self {
        self.provenance = Some(provenance);
        self
    }
}

impl<'a> From<&'a Structure> for PdbSource<'a> {
    fn from(structure: &'a Structure) -> Self {
        Self::structure(structure)
    }
}

impl<'a> From<&'a StructureSet> for PdbSource<'a> {
    fn from(set: &'a StructureSet) -> Self {
        Self::structure_set(set)
    }
}

impl<'a> From<StructureView<'a>> for PdbSource<'a> {
    fn from(view: StructureView<'a>) -> Self {
        Self {
            content: Content::Structure(view),
            provenance: None,
        }
    }
}

impl<'a> From<&'a SourcedStructureSet> for PdbSource<'a> {
    fn from(sourced: &'a SourcedStructureSet) -> Self {
        Self::structure_set(sourced.structure_set()).with_provenance(sourced.provenance())
    }
}

impl<'a> From<&'a SourcedStructure> for PdbSource<'a> {
    fn from(sourced: &'a SourcedStructure) -> Self {
        Self::structure(sourced.structure())
            .with_provenance(std::slice::from_ref(sourced.provenance()))
    }
}

impl<'a> From<&'a StructureSetInterpretation> for PdbSource<'a> {
    fn from(interpretation: &'a StructureSetInterpretation) -> Self {
        Self::structure_set(interpretation.structure_set())
            .with_provenance(interpretation.provenance())
    }
}

impl<'a> From<&'a StructureInterpretation> for PdbSource<'a> {
    fn from(interpretation: &'a StructureInterpretation) -> Self {
        Self::structure(interpretation.structure())
            .with_provenance(std::slice::from_ref(interpretation.provenance()))
    }
}

/// Writes one entry to a string. See [`write_pdb_to`].
pub(crate) fn write_pdb<'a>(
    source: impl Into<PdbSource<'a>>,
    options: PdbWriteOptions,
) -> Result<(String, WriteReport), FormatError> {
    let mut output = Vec::new();
    let report = write_pdb_to(&mut output, source, options)?;
    Ok((
        String::from_utf8(output).expect("the PDB writer emits UTF-8"),
        report,
    ))
}

/// Validates the whole entry, then streams its records into `writer`.
pub(crate) fn write_pdb_to<'a>(
    writer: &mut impl Write,
    source: impl Into<PdbSource<'a>>,
    options: PdbWriteOptions,
) -> Result<WriteReport, FormatError> {
    let mut omissions = Omissions::default();
    let source = source.into();
    let (views, models) = match source.content {
        Content::Structure(view) => {
            omissions.extend(check_geometry_state(
                Format::Pdb,
                view,
                options.state_policies(),
            )?);
            (vec![view], false)
        }
        Content::StructureSet(set) => {
            if set.is_empty() {
                return Err(fail(PdbWriteErrorKind::EmptyStructureSet));
            }
            let unrepresentable = |(geometry, field)| {
                fail(PdbWriteErrorKind::UnrepresentableGeometry { geometry, field })
            };
            record_multi_model_structure_set(set, options.geometry_metadata, &mut omissions)
                .map_err(unrepresentable)?;
            record_structure_set_properties(set, options.properties, &mut omissions)
                .map_err(unrepresentable)?;
            let views = set.iter().collect();
            (views, true)
        }
    };
    let cell = entry_cell(views.iter().map(|view| view.cell()), options.cell)?;
    if cell.is_none() {
        omissions.record(WriteOmission::Cell {
            structures: views.iter().filter(|view| view.cell().is_some()).count(),
        });
    }
    let positions = views
        .iter()
        .map(|view| written_positions(*view))
        .collect::<Vec<_>>();
    let templates = writer_templates(
        Format::Pdb,
        views[0].topology(),
        options.components(),
        options.dictionary(),
    )?;
    let templates = templates.sources();
    let mut plan = Plan::new(
        views[0].topology(),
        &positions,
        templates,
        &options,
        &mut omissions,
    )?;

    let links = match source.provenance {
        Some(provenance) if provenance.len() != views.len() => {
            return Err(fail(PdbWriteErrorKind::ProvenanceCountMismatch(
                LengthMismatch::new(Countable::Provenance, views.len(), provenance.len()),
            )));
        }
        Some(provenance) => plan.links(&views, provenance, &mut omissions),
        None => Vec::new(),
    };
    plan.check_reader(
        views[0],
        &positions,
        &links,
        source.provenance.and_then(<[_]>::first),
        templates,
        &options,
        &mut omissions,
    )?;
    // Check every structure's values before the first byte is written.
    let rows = views
        .iter()
        .map(|view| structure_values(*view, &plan))
        .collect::<Result<Vec<_>, _>>()?;
    let io = |error: std::io::Error| FormatError::sink(Format::Pdb, error);
    plan.write_seqres(writer).map_err(io)?;
    for link in &links {
        plan.write_link(writer, *link, &rows[0]).map_err(io)?;
    }
    if let Some([a, b, c, alpha, beta, gamma]) = cell {
        writeln!(
            writer,
            "CRYST1{a:>9.3}{b:>9.3}{c:>9.3}{alpha:>7.2}{beta:>7.2}{gamma:>7.2} {:<11}{:>4}",
            "P 1", 1
        )
        .map_err(io)?;
    }
    for (index, rows) in rows.iter().enumerate() {
        if models {
            writeln!(writer, "MODEL     {:>4}", index + 1).map_err(io)?;
        }
        plan.write_atoms(writer, rows).map_err(io)?;
        if models {
            writeln!(writer, "ENDMDL").map_err(io)?;
        }
    }
    plan.write_conect(writer).map_err(io)?;
    writeln!(writer, "END").map_err(io)?;
    Ok(omissions.into_report())
}

/// The `CRYST1` parameters of an entry whose structures have these cells, or
/// none when they have none or the caller omits one PDB cannot represent.
fn entry_cell<'a>(
    cells: impl IntoIterator<Item = Option<&'a PeriodicCell>>,
    policy: UnrepresentablePolicy,
) -> Result<Option<[f64; 6]>, FormatError> {
    // The format states no origin, so cells that differ only in origin are
    // one cell; each geometry's origin is reported on its own.
    let lattice =
        |cell: Option<&PeriodicCell>| cell.map(|cell| (cell.vectors(), cell.periodic_axes()));
    let mut cells = cells.into_iter();
    let first = cells.next().flatten();
    let parameters = if cells.any(|cell| lattice(cell) != lattice(first)) {
        Err(CellReason::GeometryCellsDiffer)
    } else {
        match first.map(|cell| cell_values(*cell)).transpose() {
            Ok(Some(parameters)) if is_written_placeholder(parameters) => {
                Err(CellReason::Placeholder)
            }
            Ok(Some(parameters))
                if parameters[..3]
                    .iter()
                    .any(|&length| rounded(length, 3) > 99_999.999)
                    || parameters[3..]
                        .iter()
                        .any(|&angle| rounded(angle, 2) > 9_999.99) =>
            {
                Err(CellReason::ParametersOutOfRange)
            }
            Ok(parameters) => return Ok(parameters),
            Err(PeriodicCellError::PartiallyPeriodic) => Err(CellReason::PartiallyPeriodic),
            Err(_) => Err(CellReason::NonstandardOrientation),
        }
    };
    match (parameters, policy) {
        (Err(reason), UnrepresentablePolicy::Fail) => {
            Err(fail(PdbWriteErrorKind::UnrepresentableCell { reason }))
        }
        (Err(_), _) => Ok(None),
        (Ok(parameters), _) => Ok(parameters),
    }
}

fn rounded(value: f64, places: i32) -> f64 {
    let scale = 10f64.powi(places);
    (value * scale).round() / scale
}

fn is_written_placeholder(parameters: [f64; 6]) -> bool {
    parameters[..3]
        .iter()
        .all(|&length| rounded(length, 3) == 1.0)
        && parameters[3..]
            .iter()
            .all(|&angle| rounded(angle, 2) == 90.0)
}

/// The identity columns of one atom record, shared by every model.
#[derive(Debug, Clone)]
struct AtomRecord {
    atom: AtomIndex,
    hetatm: bool,
    serial: i64,
    /// Columns 13-16, aligned.
    name: String,
    residue_name: String,
    chain: char,
    /// Columns 73-76: a chain identifier the chain column cannot hold, or
    /// empty.
    segment: String,
    /// The residue number, which `sequence` holds in columns 23-26.
    number: i32,
    sequence: String,
    insertion_code: char,
    element: String,
    charge: String,
    /// Whether a `TER` record, numbered `serial + 1`, follows this atom.
    ter: bool,
}

impl AtomRecord {
    /// The record as readers see it, at `point`.
    fn site(&self, point: Option<Point3>) -> PdbSite<'_> {
        let column = |character: char| (character != ' ').then_some(character);
        PdbSite {
            model: None,
            chain: column(self.chain),
            segment: (!self.segment.is_empty()).then_some(self.segment.as_str()),
            number: self.number,
            insertion_code: column(self.insertion_code),
            residue_name: &self.residue_name,
            name: self.name.trim(),
            kind: if self.hetatm {
                PdbAtomKind::Hetatm
            } else {
                PdbAtomKind::Atom
            },
            point,
            terminated: self.ter,
        }
    }
}

/// The residues readers find in `records`, by dense index, written in
/// `order` at `positions`, and each atom's residue by dense index.
fn read_records(
    records: &[AtomRecord],
    order: &[usize],
    positions: &[Option<Point3>],
    templates: TemplateSources<'_>,
) -> (Vec<PdbResidue>, Vec<usize>) {
    let sites = order
        .iter()
        .map(|&index| records[index].site(positions[index]));
    let Ok((read, read_of)) = read_residues(sites, templates, |_| Ok::<_, Infallible>(()));
    let mut by_atom = vec![0; records.len()];
    for (&index, residue) in order.iter().zip(read_of) {
        by_atom[index] = residue;
    }
    (read, by_atom)
}

/// The order of the atom records, by dense index: each residue's atoms
/// together in atom order, and each chain's residues in chain order in the
/// places its residues' first atoms give, so a residue an edit inserts reads
/// back where it was inserted. In a chain with sequence places, residues
/// without one follow the placed residues, as readers take a residue before
/// `TER` into the sequence. A reader groups consecutive records into
/// residues, so a residue whose atoms other atoms interleave stays one.
fn record_order(residues: &[AtomResidue]) -> Vec<usize> {
    let mut groups = Vec::<Vec<usize>>::new();
    let mut group_of = BTreeMap::<&ResidueKey, usize>::new();
    for (index, residue) in residues.iter().enumerate() {
        let group = *group_of.entry(&residue.key).or_insert_with(|| {
            groups.push(Vec::new());
            groups.len() - 1
        });
        groups[group].push(index);
    }
    // Residue indices follow each chain's order.
    let mut places = BTreeMap::<ChainIndex, Vec<usize>>::new();
    for (place, group) in groups.iter().enumerate() {
        let residue = &residues[group[0]];
        if let (ResidueKey::Hierarchy(_), Some(chain)) = (&residue.key, residue.chain) {
            places.entry(chain).or_default().push(place);
        }
    }
    let mut ordered = groups.clone();
    for places in places.values() {
        let residue = |place: usize| &residues[groups[place][0]];
        let placed = places.iter().any(|&place| residue(place).place.is_some());
        let mut chain = places.clone();
        chain.sort_by_key(|&place| {
            (
                placed && residue(place).place.is_none(),
                &residue(place).key,
            )
        });
        for (&place, &group) in places.iter().zip(&chain) {
            ordered[place] = groups[group].clone();
        }
    }
    ordered.concat()
}

/// The per-structure columns of one atom record.
#[derive(Debug, Clone, Copy)]
struct SiteValues {
    position: Point3,
    occupancy: Option<f64>,
    b_factor: Option<f64>,
}

/// One residue's identity, for grouping and polymer adjacency.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
enum ResidueKey {
    Hierarchy(ResidueIndex),
    /// The synthetic residue of a molecule outside the hierarchy, by its
    /// position in [`Topology::molecules`].
    Molecule(usize),
}

/// The residue facts bond listing needs for one atom.
#[derive(Debug, Clone)]
struct AtomResidue {
    key: ResidueKey,
    /// The hierarchy chain, which a `TER` record ends.
    chain: Option<ChainIndex>,
    polymer: bool,
    class: ResidueClass,
    /// The residue's place in its polymer's sequence, `label_seq_id`.
    place: Option<i32>,
}

/// One atom's identity columns before validation.
struct Identity {
    residue: AtomResidue,
    name: String,
    residue_name: String,
    chain_id: String,
    sequence: Option<String>,
    insertion_code: Option<String>,
}

/// Atom records by dense index, grouped by atom name, residue name, and
/// residue number.
type RecordIdentities<'a> = HashMap<(&'a str, &'a str, &'a str), Vec<usize>>;

/// Everything about the entry that every structure shares: atom records and
/// `CONECT` listings.
///
/// A dense index is an atom's index in the topology, never its record's
/// place in the entry: `records`, `residues`, and every listing and pair
/// below are by dense index, and `order` gives the records' order.
#[derive(Debug)]
struct Plan<'o> {
    /// Each atom's record, by dense index.
    records: Vec<AtomRecord>,
    /// The dense indices of the records in the order they are written (see
    /// [`record_order`]).
    order: Vec<usize>,
    /// Each atom's residue, by dense index.
    residues: Vec<AtomResidue>,
    /// For each atom with listed bonds, its partners by dense index, each
    /// listed once per step of bond order.
    conect: BTreeMap<usize, Vec<usize>>,
    /// Bonds that may be standard polymer links readers rebuild, which
    /// `conect` lists once [`Self::check_reader`] finds that they do not.
    polymer_links: Vec<[usize; 2]>,
    /// The bonds between residues that the entry leaves out, each pair in
    /// dense order.
    left_out: BTreeSet<[usize; 2]>,
    /// The residues other than water that readers apply a template to.
    templated: Vec<Templated<'o>>,
    /// The atoms with fixed implicit hydrogen counts.
    fixed_atoms: Vec<(AtomIndex, ImplicitHydrogens)>,
    /// The residue names of the chains `SEQRES` states, by chain.
    seqres: Vec<(char, Vec<String>)>,
}

/// Encodes `value` in `width` columns as a decimal or, beyond it, as
/// hybrid-36, which continues with base-36 numbers beginning with an
/// upper-case and then a lower-case letter. `None` when it does not fit.
fn hybrid36(value: i64, width: u32) -> Option<String> {
    let decimal = 10i64.pow(width);
    let span = 36i64.pow(width - 1);
    let digits = |mut value: i64, alphabet: &[u8; 36]| {
        let mut text = vec![b'0'; width as usize];
        for slot in text.iter_mut().rev() {
            *slot = alphabet[usize::try_from(value % 36).expect("a base-36 digit")];
            value /= 36;
        }
        String::from_utf8(text).expect("ASCII digits")
    };
    if value < decimal {
        let text = value.to_string();
        return (text.len() <= width as usize).then_some(text);
    }
    let upper = value - decimal + 10 * span;
    if upper < 36 * span {
        return Some(digits(upper, b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"));
    }
    let lower = value - decimal - 16 * span;
    (lower < 36 * span).then(|| digits(lower, b"0123456789abcdefghijklmnopqrstuvwxyz"))
}

/// Columns 13-16: four-character names fill them, names of two-letter
/// elements start in column 13, and others in column 14.
fn aligned_name(name: &str, element: &str) -> String {
    if name.len() >= 4 || element.len() == 2 {
        format!("{name:<4}")
    } else {
        format!(" {name:<3}")
    }
}

/// Columns 79-80, such as `2+`, `1-`, or `0`. [`Plan::blank_zeros`] blanks the
/// zeros readers do not need.
fn charge_field(charge: i8) -> String {
    match charge {
        0 => "0".to_owned(),
        charge if charge > 0 => format!("{charge}+"),
        charge => format!("{}-", -i16::from(charge)),
    }
}

/// The column of a one-character identifier: blank when empty, else its one
/// printable ASCII character.
fn single_character(text: &str) -> Option<char> {
    let mut characters = text.chars();
    match (characters.next(), characters.next()) {
        (None, _) => Some(' '),
        (Some(character), None) if character.is_ascii_graphic() => Some(character),
        _ => None,
    }
}

impl<'o> Plan<'o> {
    /// `positions` are each structure's coordinates as written, by dense
    /// index.
    fn new(
        topology: &Topology,
        positions: &[Vec<Option<Point3>>],
        sources: TemplateSources<'o>,
        options: &PdbWriteOptions,
        omissions: &mut Omissions,
    ) -> Result<Self, FormatError> {
        let strict = options.chemistry == UnrepresentablePolicy::Fail;
        let mut fixed_atoms = Vec::new();
        let (mut isotopes, mut radicals, mut atom_maps) = (0, 0, 0);
        let mut stereo = BTreeSet::new();
        let mut synthetic = BTreeMap::new();
        let mut records = Vec::with_capacity(topology.atom_count());
        let mut residues = Vec::with_capacity(topology.atom_count());
        let mut names = BTreeSet::new();
        let mut segments = BTreeSet::new();
        for (atom_id, atom) in topology.atoms() {
            let molecule = topology
                .molecule_of(atom_id)
                .expect("every atom is in a molecule");
            if !molecule.stereo_ids().is_empty() {
                if strict {
                    return Err(fail(PdbWriteErrorKind::UnsupportedStereo(molecule.index())));
                }
                stereo.insert(molecule.index());
            }
            let isotope = atom.isotope.map(std::num::NonZero::get);
            let fields = [
                (
                    structure_element_symbol(atom.element, isotope).is_none(),
                    AtomField::Isotope,
                ),
                (atom.radical.is_some(), AtomField::Radical),
                (atom.atom_map.is_some(), AtomField::AtomMap),
            ];
            for (present, field) in fields {
                if !present {
                    continue;
                }
                if strict {
                    return Err(fail(PdbWriteErrorKind::UnsupportedAtomField {
                        atom: atom_id,
                        field,
                    }));
                }
                match field {
                    AtomField::Isotope => isotopes += 1,
                    AtomField::Radical => radicals += 1,
                    _ => atom_maps += 1,
                }
            }
            if atom.hydrogens != ImplicitHydrogens::default() {
                fixed_atoms.push((atom_id, atom.hydrogens));
            }
            if !(-9..=9).contains(&atom.formal_charge) {
                return Err(fail(PdbWriteErrorKind::FormalChargeOutOfRange {
                    atom: atom_id,
                    charge: atom.formal_charge,
                }));
            }
            let element =
                structure_element_symbol(atom.element, atom.isotope.map(std::num::NonZero::get))
                    .unwrap_or_else(|| atom.element.symbol());
            let identity = Self::identity(topology, atom_id, &mut synthetic);
            let (chain, segment) = match single_character(&identity.chain_id) {
                Some(chain) => (chain, String::new()),
                None if options.chain_ids == PdbChainIdPolicy::SegmentId
                    && identity.chain_id.len() <= 4
                    && identity
                        .chain_id
                        .bytes()
                        .all(|byte| byte.is_ascii_graphic()) =>
                {
                    segments.insert(identity.chain_id.clone());
                    (' ', identity.chain_id.clone())
                }
                None => {
                    return Err(fail(PdbWriteErrorKind::InvalidChainId {
                        atom: atom_id,
                        chain_id: identity.chain_id,
                    }))
                }
            };
            if identity.residue_name.len() > 3
                || !identity
                    .residue_name
                    .bytes()
                    .all(|byte| byte.is_ascii_graphic())
            {
                return Err(fail(PdbWriteErrorKind::InvalidResidueName {
                    atom: atom_id,
                    name: identity.residue_name,
                }));
            }
            let name = identity.name;
            if name.is_empty()
                || name.len() > 4
                || !name.bytes().all(|byte| byte.is_ascii_graphic())
            {
                return Err(fail(PdbWriteErrorKind::InvalidAtomName {
                    atom: atom_id,
                    name,
                }));
            }
            let insertion_code = single_character(identity.insertion_code.as_deref().unwrap_or(""))
                .ok_or_else(|| {
                    fail(PdbWriteErrorKind::InvalidInsertionCode {
                        atom: atom_id,
                        code: identity.insertion_code.clone().unwrap_or_default(),
                    })
                })?;
            let number = identity
                .sequence
                .as_deref()
                .and_then(|text| text.trim().parse::<i64>().ok())
                .filter(|value| (MIN_RESIDUE_NUMBER..=MAX_RESIDUE_NUMBER).contains(value));
            let Some(number) = number else {
                return Err(fail(PdbWriteErrorKind::InvalidResidueNumber {
                    atom: atom_id,
                    number: identity.sequence,
                }));
            };
            if !names.insert((identity.residue.key.clone(), name.clone())) {
                return Err(fail(PdbWriteErrorKind::DuplicateAtomName {
                    atom: atom_id,
                    name,
                }));
            }
            let standard = identity.residue.polymer
                && matches!(
                    identity.residue.class,
                    ResidueClass::AminoAcid
                        | ResidueClass::DnaNucleotide
                        | ResidueClass::RnaNucleotide
                );
            debug_assert_eq!(atom_id.index(), records.len(), "records are by dense index");
            records.push(AtomRecord {
                atom: atom_id,
                hetatm: !standard,
                serial: 0,
                name: aligned_name(&name, element),
                residue_name: identity.residue_name,
                chain,
                segment,
                number: i32::try_from(number).expect("validated residue number range"),
                sequence: hybrid36(number, 4).expect("validated residue number range"),
                insertion_code,
                element: element.to_ascii_uppercase(),
                charge: charge_field(atom.formal_charge),
                ter: false,
            });
            residues.push(identity.residue);
        }

        let order = record_order(&residues);

        // `TER` follows the last polymer residue of each chain and takes the
        // next serial number.
        let (read, read_of) = read_records(&records, &order, &positions[0], sources);
        let last_polymer_atom = polymer_ends(topology, &records, &order, &residues, |index| {
            read[read_of[index]].is_polymer_before_ter()
        });
        for &index in &last_polymer_atom {
            records[index].ter = true;
        }
        let serials = records.len() + last_polymer_atom.len();
        if i64::try_from(serials).map_or(true, |count| count > MAX_ATOM_SERIAL) {
            return Err(fail(PdbWriteErrorKind::TooManyAtoms { serials }));
        }
        let mut serial = 0;
        for &index in &order {
            let record = &mut records[index];
            serial += 1;
            record.serial = serial;
            if record.ter {
                serial += 1;
            }
        }

        let templates = residue_templates(sources, topology, &records, &residues);
        let templated = templated_residues(&records, &residues, &templates);
        let ConectPlan {
            listings: conect,
            polymer_links,
            left_out,
            unstated,
            coordination_bonds,
        } = Self::conect(topology, positions, &records, &residues, &templates, strict)?;
        omissions.record(WriteOmission::ChainIds {
            chains: segments.len(),
        });
        omissions.record(WriteOmission::Isotopes { atoms: isotopes });
        omissions.record(WriteOmission::Radicals { atoms: radicals });
        omissions.record(WriteOmission::AtomMaps { atoms: atom_maps });
        omissions.record(WriteOmission::Stereo {
            molecules: stereo.len(),
        });
        omissions.record(WriteOmission::Bonds { bonds: unstated });
        omissions.record(WriteOmission::CoordinationBonds {
            bonds: coordination_bonds,
        });
        drop(templates);
        Ok(Self {
            records,
            order,
            residues,
            conect,
            polymer_links,
            left_out,
            templated,
            fixed_atoms,
            seqres: Vec::new(),
        })
    }

    /// The source identity of one atom: its residue, or a synthetic `MOL`
    /// or `HOH` residue, numbered in molecule order, for a molecule outside
    /// the hierarchy. Missing atom names are those of the `HOH` template in
    /// a water, else the element symbol in upper case and the 1-based
    /// molecule-local atom number.
    fn identity(
        topology: &Topology,
        atom_id: AtomIndex,
        synthetic: &mut BTreeMap<usize, usize>,
    ) -> Identity {
        let element = topology
            .atom(atom_id)
            .expect("written atoms are topology atoms")
            .element;
        let molecule = topology
            .molecule_of(atom_id)
            .expect("every atom is in a molecule");
        let class = molecule.class();
        let polymer = matches!(
            class,
            MoleculeClass::Protein | MoleculeClass::Dna | MoleculeClass::Rna
        );
        let generated_name = || {
            let local = molecule
                .local_index(atom_id)
                .expect("a molecule holds its atoms");
            format!("{}{}", element.symbol().to_ascii_uppercase(), local + 1)
        };
        let Some(residue) = topology.residue_of(atom_id) else {
            let next = synthetic.len() + 1;
            let number = *synthetic.entry(molecule.index()).or_insert(next);
            let water = class == MoleculeClass::Water;
            return Identity {
                residue: AtomResidue {
                    key: ResidueKey::Molecule(molecule.index()),
                    chain: None,
                    polymer: false,
                    class: if water {
                        ResidueClass::Water
                    } else {
                        ResidueClass::Other
                    },
                    place: None,
                },
                name: if water {
                    water_atom_name(molecule, atom_id)
                } else {
                    generated_name()
                },
                residue_name: if water { "HOH" } else { "MOL" }.to_owned(),
                chain_id: String::new(),
                sequence: Some(number.to_string()),
                insertion_code: None,
            };
        };
        let chain = residue.chain();
        // A sequenced residue is a polymer's even when a chain break leaves
        // it a molecule of its own.
        let polymer = polymer || residue.label_seq_id().is_some();
        Identity {
            residue: AtomResidue {
                key: ResidueKey::Hierarchy(residue.index()),
                chain: Some(chain.index()),
                polymer,
                class: residue.class(),
                place: residue.label_seq_id(),
            },
            name: topology
                .author_atom_name(atom_id)
                .or(topology.label_atom_name(atom_id))
                .map_or_else(generated_name, str::to_owned),
            residue_name: residue
                .author_comp_id()
                .unwrap_or(residue.name())
                .to_owned(),
            chain_id: chain.author_id().unwrap_or(chain.label_id()).to_owned(),
            sequence: residue
                .author_seq_id()
                .map(str::to_owned)
                .or_else(|| residue.label_seq_id().map(|value| value.to_string())),
            insertion_code: residue.insertion_code().map(str::to_owned),
        }
    }

    /// `CONECT` lists every bond a reader cannot derive: all but bonds
    /// within one standard residue that a default template covers, except
    /// those to hydrogens a reader places elsewhere, the standard links
    /// between standard residues adjacent in one polymer chain that a reader
    /// rebuilds in every structure, and bonds within water. Which links
    /// those are only [`Self::check_reader`] knows, so they are kept apart.
    fn conect(
        topology: &Topology,
        positions: &[Vec<Option<Point3>>],
        records: &[AtomRecord],
        residues: &[AtomResidue],
        templates: &BTreeMap<&ResidueKey, ResidueTemplate<'_>>,
        strict: bool,
    ) -> Result<ConectPlan, FormatError> {
        let chain_positions = residue_chain_positions(topology);
        let mut members = BTreeMap::<&ResidueKey, Vec<usize>>::new();
        for (index, residue) in residues.iter().enumerate() {
            members.entry(&residue.key).or_default().push(index);
        }
        // Whether a reader moves a hydrogen, `atoms[0]`, off its bond to
        // `atoms[1]` of its residue in some structure.
        let moves = |atoms: [usize; 2]| {
            let [hydrogen, anchor] = atoms;
            element_of(topology, hydrogen).atomic_number() == 1
                && positions.iter().any(|positions| {
                    let place =
                        |index: usize| Some((element_of(topology, index), positions[index]?));
                    let others = members[&residues[anchor].key]
                        .iter()
                        .filter(|&&other| other != anchor)
                        .filter_map(|&other| place(other));
                    matches!((place(hydrogen), place(anchor)), (Some(hydrogen), Some(anchor))
                        if leaves_out_hydrogen(hydrogen, anchor, others))
                })
        };
        let mut polymer_links = Vec::new();
        let mut left_out = BTreeSet::new();
        let mut conect = BTreeMap::<usize, Vec<usize>>::new();
        let mut unstated = 0;
        let mut coordination_bonds = 0;
        let hydrogens = topology
            .atoms()
            .filter(|(_, atom)| atom.element.atomic_number() == 1)
            .map(|(atom, _)| &residues[atom.index()].key)
            .collect::<BTreeSet<_>>();
        for (bond_id, bond) in topology.bonds() {
            let [left, right] = [bond.a(), bond.b()].map(|atom| atom.index());
            let standard = !records[left].hetatm && !records[right].hetatm;
            let same_residue = residues[left].key == residues[right].key;
            // A residue a default template covers takes its template's bonds
            // and orders; its listings only supplement them.
            let templated = same_residue && templates.contains_key(&residues[left].key);
            if same_residue
                && (residues[left].class == ResidueClass::Water
                    || (standard && templated && !moves([left, right]) && !moves([right, left])))
            {
                continue;
            }
            // Readers take a listing between a metal and a non-metal of
            // different residues for coordination, and any other listing for
            // a covalent bond.
            let elements = [left, right].map(|index| element_of(topology, index));
            let metal_bond = is_metal(elements[0]) != is_metal(elements[1]);
            let coordination = !same_residue && metal_bond;
            if !same_residue
                && !metal_bond
                && standard
                && bond.order == BondOrder::Single
                && adjacent(&chain_positions, &residues[left].key, &residues[right].key)
            {
                polymer_links.push([left, right]);
                continue;
            }
            if bond.order == BondOrder::Dative && coordination {
                // Readers record this listing as coordination, not a bond.
                coordination_bonds += 1;
            }
            // Within one residue, a listing between a metal and a non-metal
            // states the bond only when a reader gives it this order.
            let metal = (same_residue
                && metal_bond
                && matches!(bond.order, BondOrder::Single | BondOrder::Dative))
            .then(|| {
                let template = templates
                    .get(&residues[left].key)
                    .filter(|_| templated)
                    .map(|template| template.component);
                listed_metal_bond(
                    topology,
                    records,
                    residues,
                    template,
                    &hydrogens,
                    [left, right],
                )
            });
            let listings = match (bond.order, coordination, metal) {
                // A template supplies bonds a listing cannot state, such as
                // a heme's dative iron-nitrogen bonds.
                (BondOrder::Dative, _, Some(MetalListing::Template)) => continue,
                (_, _, Some(MetalListing::Template)) => Some(1),
                (order, _, Some(MetalListing::Reads(read))) => (read == order).then_some(1),
                (_, _, Some(MetalListing::Unknown)) => None,
                (BondOrder::Dative, true, None) | (BondOrder::Single, false, None) => Some(1),
                (BondOrder::Double, false, None) => Some(2),
                (BondOrder::Triple, false, None) => Some(3),
                // A template supplies the residue's other bonds a listing
                // cannot state.
                _ if templated => continue,
                (_, _, None) => None,
            };
            let Some(listings) = listings else {
                if strict {
                    return Err(fail(PdbWriteErrorKind::UnsupportedBondOrder {
                        bond: bond_id,
                        order: bond.order,
                    }));
                }
                unstated += 1;
                if !same_residue {
                    left_out.insert([left.min(right), left.max(right)]);
                }
                continue;
            };
            for _ in 0..listings {
                conect.entry(left).or_default().push(right);
                conect.entry(right).or_default().push(left);
            }
        }
        Ok(ConectPlan {
            listings: conect,
            polymer_links,
            left_out,
            unstated,
            coordination_bonds,
        })
    }

    fn write_atoms(&self, writer: &mut impl Write, values: &[SiteValues]) -> std::io::Result<()> {
        let optional = |value: Option<f64>| {
            value.map_or_else(|| "      ".to_owned(), |value| format!("{value:>6.2}"))
        };
        for &index in &self.order {
            let (record, values) = (&self.records[index], &values[index]);
            let line = format!(
                "{:<6}{:>5} {} {:>3} {}{:>4}{}   {:>8.3}{:>8.3}{:>8.3}{}{}      {:<4}{:>2}{:<2}",
                if record.hetatm { "HETATM" } else { "ATOM" },
                hybrid36(record.serial, 5).expect("validated serial range"),
                record.name,
                record.residue_name,
                record.chain,
                record.sequence,
                record.insertion_code,
                values.position.x,
                values.position.y,
                values.position.z,
                optional(values.occupancy),
                optional(values.b_factor),
                record.segment,
                record.element,
                record.charge,
            );
            // Blank trailing columns are left out, as readers allow.
            writeln!(writer, "{}", line.trim_end())?;
            if record.ter {
                let line = format!(
                    "TER   {:>5}      {:>3} {}{:>4}{}",
                    hybrid36(record.serial + 1, 5).expect("validated serial range"),
                    record.residue_name,
                    record.chain,
                    record.sequence,
                    record.insertion_code,
                );
                writeln!(writer, "{}", line.trim_end())?;
            }
        }
        Ok(())
    }

    /// The coordination of the provenance that the entry states, as pairs of
    /// dense indices in the first one's record order; see
    /// [`PdbSource::with_provenance`] for what is left out.
    fn links(
        &self,
        views: &[StructureView<'_>],
        provenance: &[StructureProvenance],
        omissions: &mut Omissions,
    ) -> Vec<[usize; 2]> {
        let pair = |[left, right]: [AtomIndex; 2]| {
            if left <= right {
                [left, right]
            } else {
                [right, left]
            }
        };
        let stated = provenance
            .iter()
            .flat_map(StructureProvenance::coordination)
            .map(|&record| pair(record))
            .collect::<BTreeSet<_>>();
        let mut matched = views
            .iter()
            .zip(provenance)
            .map(|(view, provenance)| provenance.coordination_in(view.topology()).records);
        let first = matched.next().unwrap_or_default();
        let others = matched
            .map(|records| records.into_iter().map(pair).collect::<BTreeSet<_>>())
            .collect::<Vec<_>>();
        let topology = views[0].topology();
        let mut identities = None;
        let mut written = BTreeSet::new();
        let mut links = Vec::new();
        for atoms in first {
            let key = pair(atoms);
            if written.contains(&key) || !others.iter().all(|records| records.contains(&key)) {
                continue;
            }
            let indices = atoms.map(|atom| atom.index());
            // The `LINK` chain column cannot hold a segment identifier.
            if indices
                .iter()
                .any(|&index| !self.records[index].segment.is_empty())
            {
                continue;
            }
            // Readers take a `LINK` for coordination only between a metal and
            // a non-metal; between other pairs it would read back as a bond.
            let metals = atoms.map(|atom| {
                topology
                    .atom(atom)
                    .is_some_and(|atom| is_metal(atom.element))
            });
            if metals[0] == metals[1] {
                continue;
            }
            if !indices
                .iter()
                .all(|&index| self.selects_one(index, &mut identities))
            {
                continue;
            }
            written.insert(key);
            links.push(indices);
        }
        omissions.record(WriteOmission::Coordination {
            records: stated.len() - written.len(),
        });
        links
    }

    /// Whether a `LINK` partner naming the atom record at `index` selects it
    /// alone. Readers take a blank chain or insertion code in a `LINK` for
    /// any, so a residue `10` also matches residue `10A`. `identities` groups
    /// the records by atom name, residue name, and number, built on first
    /// use.
    fn selects_one<'a>(
        &'a self,
        index: usize,
        identities: &mut Option<RecordIdentities<'a>>,
    ) -> bool {
        let identity = |record: &'a AtomRecord| {
            (
                record.name.trim(),
                record.residue_name.as_str(),
                record.sequence.as_str(),
            )
        };
        let identities = identities.get_or_insert_with(|| {
            let mut groups = HashMap::<_, Vec<usize>>::new();
            for (index, record) in self.records.iter().enumerate() {
                groups.entry(identity(record)).or_default().push(index);
            }
            groups
        });
        let partner = &self.records[index];
        identities[&identity(partner)]
            .iter()
            .filter(|&&other| {
                let candidate = &self.records[other];
                (partner.chain == ' ' || candidate.chain == partner.chain)
                    && (partner.insertion_code == ' '
                        || candidate.insertion_code == partner.insertion_code)
            })
            .count()
            == 1
    }

    /// One `LINK` record in the columns of PDB format version 3.3, with the
    /// partners' distance in `values`.
    fn write_link(
        &self,
        writer: &mut impl Write,
        [left, right]: [usize; 2],
        values: &[SiteValues],
    ) -> std::io::Result<()> {
        let partner = |index: usize| {
            let record = &self.records[index];
            format!(
                "{} {:>3} {}{:>4}{}",
                record.name,
                record.residue_name,
                record.chain,
                record.sequence,
                record.insertion_code
            )
        };
        let distance = (values[left].position - values[right].position).norm();
        // Columns 74-78 hold distances up to 99.99 Å.
        let distance = if rounded(distance, 2) <= 99.99 {
            format!("{distance:>5.2}")
        } else {
            String::new()
        };
        let line = format!(
            "LINK        {}               {}  {:>6} {:>6} {distance}",
            partner(left),
            partner(right),
            "1555",
            "1555",
        );
        writeln!(writer, "{}", line.trim_end())
    }

    /// `CONECT` records in serial order, each atom's partners in serial order.
    fn write_conect(&self, writer: &mut impl Write) -> std::io::Result<()> {
        let serial_of = |index: usize| self.records[index].serial;
        let serial = |index: usize| hybrid36(serial_of(index), 5).expect("validated serial range");
        let mut listings = self.conect.iter().collect::<Vec<_>>();
        listings.sort_unstable_by_key(|&(&atom, _)| serial_of(atom));
        for (&atom, partners) in listings {
            let mut partners = partners.clone();
            partners.sort_by_key(|&partner| serial_of(partner));
            for chunk in partners.chunks(4) {
                write!(writer, "CONECT{:>5}", serial(atom))?;
                for &partner in chunk {
                    write!(writer, "{:>5}", serial(partner))?;
                }
                writeln!(writer)?;
            }
        }
        Ok(())
    }
}

/// The last record of each chain's polymer. A residue of a polymer
/// molecule is the polymer's when it is a standard residue, links through
/// its `N` or `P` to the `C` or `O3'` of the polymer residue before it, as a
/// C-terminal `NH2` or `NME` cap does, or has a place in its sequence and a
/// polymer template or linking atom, which readers need to place it.
/// Ligands bonded to the polymer, such as retinal to its lysine, follow the
/// `TER`. Each hierarchy chain holding amino acids or nucleotides ends in a
/// `TER` of its own, so chains that share an identifier stay apart. Another
/// chain continues the chain before it with its identifier, as a reader
/// joins it to that chain, and has no `TER` without one. `reader_polymer`
/// tells whether readers take an atom's residue as polymer before a `TER`.
/// `records` and `residues` are by dense index and written in `order`; the
/// ends are dense indices.
fn polymer_ends(
    topology: &Topology,
    records: &[AtomRecord],
    order: &[usize],
    residues: &[AtomResidue],
    reader_polymer: impl Fn(usize) -> bool,
) -> Vec<usize> {
    let polymer_chains = residues
        .iter()
        .filter(|residue| {
            residue.polymer
                && matches!(
                    residue.class,
                    ResidueClass::AminoAcid
                        | ResidueClass::DnaNucleotide
                        | ResidueClass::RnaNucleotide
                )
        })
        .map(|residue| residue.chain)
        .collect::<BTreeSet<_>>();
    // By identifier, the last chain holding amino acids or nucleotides.
    let mut last_polymer_chain = BTreeMap::new();
    let mut ends = BTreeMap::new();
    // By chain: the linking atoms that end its polymer so far.
    let mut tails = BTreeMap::<Option<ChainIndex>, Vec<usize>>::new();
    // `start..end` are the places in `order` of one residue's records.
    let mut start = 0;
    while start < order.len() {
        let first = order[start];
        let key = &residues[first].key;
        let end = (start..order.len())
            .find(|&place| residues[order[place]].key != *key)
            .unwrap_or(order.len());
        let residue = &residues[first];
        let letter = (records[first].chain, records[first].segment.as_str());
        let chain = if polymer_chains.contains(&residue.chain) {
            last_polymer_chain.insert(letter, residue.chain);
            residue.chain
        } else if let Some(&chain) = last_polymer_chain.get(&letter) {
            chain
        } else {
            start = end;
            continue;
        };
        let named = |names: &[&str]| {
            order[start..end]
                .iter()
                .copied()
                .filter(|&index| names.contains(&records[index].name.trim()))
                .collect::<Vec<_>>()
        };
        let linked = || {
            let previous = tails.get(&chain).map_or(&[][..], Vec::as_slice);
            named(&["N", "P"])
                .into_iter()
                .any(|head| previous.iter().any(|&tail| bonded(topology, head, tail)))
        };
        if residue.polymer
            && (!records[first].hetatm
                || linked()
                || (residue.place.is_some() && reader_polymer(first)))
        {
            ends.insert(chain, order[end - 1]);
            tails.insert(chain, named(&["C", "O3'", "O3*"]));
        }
        start = end;
    }
    ends.into_values().collect()
}

/// The `CONECT` listings of an entry and the bonds they do not carry as
/// bonds.
struct ConectPlan {
    /// Each atom's listed partners by dense index, a partner once per
    /// listing.
    listings: BTreeMap<usize, Vec<usize>>,
    /// Single bonds between adjacent standard residues, which a reader may
    /// rebuild.
    polymer_links: Vec<[usize; 2]>,
    /// The bonds between residues left out, each pair in dense order.
    left_out: BTreeSet<[usize; 2]>,
    /// Bonds `CONECT` cannot state, left out.
    unstated: usize,
    /// Dative bonds between residues, listed as coordination that readers
    /// record rather than bond.
    coordination_bonds: usize,
}

/// What a reader makes of a `CONECT` listing between a metal and a
/// non-metal of one residue.
enum MetalListing {
    /// The residue's template lists the bond, and its order wins.
    Template,
    /// The listing reads as this order ([`DonorBonds::reading`]).
    Reads(BondOrder),
    /// The donor's template bonds are aromatic, which the reader localizes
    /// before it decides.
    Unknown,
}

/// What a reader makes of the listing of the bond between `atoms`, a metal
/// and a non-metal of one residue whose reader template is `template`, with
/// `hydrogens` the residues that have explicit hydrogens.
fn listed_metal_bond(
    topology: &Topology,
    records: &[AtomRecord],
    residues: &[AtomResidue],
    template: Option<&Component>,
    hydrogens: &BTreeSet<&ResidueKey>,
    atoms: [usize; 2],
) -> MetalListing {
    let atom = |index: usize| {
        topology
            .atom(AtomIndex::from_index(index))
            .expect("records follow atoms")
    };
    let in_template = |left: usize, right: usize| {
        let template = template?;
        let named = |index: usize| template.atom(records[index].name.trim());
        let ((left, _), (right, _)) = (named(left)?, named(right)?);
        template_bond(template, [left, right])
    };
    let [left, right] = atoms;
    if in_template(left, right).is_some() {
        return MetalListing::Template;
    }
    let donor = if is_metal(atom(left).element) {
        right
    } else {
        left
    };
    let mut bonds = DonorBonds::default();
    let donor_id = AtomIndex::from_index(donor);
    for (_, bond) in topology.incident_bonds(donor_id).into_iter().flatten() {
        let partner = bond.other_atom(donor_id).index();
        let order = bond.order;
        if let Some(bond) = in_template(donor, partner) {
            bonds.add_template(bond);
        } else if residues[partner].key == residues[donor].key
            && is_metal(atom(partner).element)
            && matches!(order, BondOrder::Single | BondOrder::Dative)
        {
            bonds.add_undecided();
        } else {
            bonds.add(order, false);
        }
    }
    let hydrogens = hydrogens.contains(&residues[donor].key);
    match bonds.reading(atom(donor), hydrogens) {
        Some(MetalBondReading::Dative) => MetalListing::Reads(BondOrder::Dative),
        Some(MetalBondReading::Covalent | MetalBondReading::Unstated) => {
            MetalListing::Reads(BondOrder::Single)
        }
        None => MetalListing::Unknown,
    }
}

/// The template a reader applies to each residue (see
/// [`TemplateSources::for_residue`]) when its atoms fit one. A reader takes
/// the bonds of a residue that fits none from its `CONECT` records, so all of
/// them are listed.
fn residue_templates<'r, 'c>(
    templates: TemplateSources<'c>,
    topology: &Topology,
    records: &'r [AtomRecord],
    residues: &'r [AtomResidue],
) -> BTreeMap<&'r ResidueKey, ResidueTemplate<'c>> {
    let mut members = BTreeMap::<&ResidueKey, Vec<usize>>::new();
    for (index, residue) in residues.iter().enumerate() {
        members.entry(&residue.key).or_default().push(index);
    }
    let element = |index: usize| element_of(topology, index);
    members
        .into_iter()
        .filter_map(|(key, atoms)| {
            let id = &records[atoms[0]].residue_name;
            let is_hydrogen = |index: usize| element(index).atomic_number() == 1;
            let named = atoms
                .iter()
                .map(|&index| (records[index].name.trim(), element(index)));
            let template = templates.for_residue(id, named, |component| {
                let hydrogens = atoms
                    .iter()
                    .filter(|&&index| !is_hydrogen(index))
                    .map(|&index| {
                        let hydrogens = topology
                            .neighbors(AtomIndex::from_index(index))
                            .into_iter()
                            .flatten()
                            .filter(|neighbor| is_hydrogen(neighbor.index()));
                        (records[index].name.trim(), hydrogens.count())
                    })
                    .collect();
                overfull_atoms(component, &hydrogens).is_empty()
            })?;
            template.fits.then_some((key, template))
        })
        .collect()
}

/// One residue other than water that readers apply a template to.
#[derive(Debug)]
struct Templated<'c> {
    key: ResidueKey,
    component: &'c Component,
    variants: Vec<&'c Component>,
    /// The residue's atoms by name, as dense indices.
    atoms: BTreeMap<String, usize>,
}

/// The residues other than water that readers apply a template to, with
/// their atoms by name.
fn templated_residues<'c>(
    records: &[AtomRecord],
    residues: &[AtomResidue],
    templates: &BTreeMap<&ResidueKey, ResidueTemplate<'c>>,
) -> Vec<Templated<'c>> {
    let mut named = BTreeMap::<&ResidueKey, BTreeMap<String, usize>>::new();
    for (index, (record, residue)) in records.iter().zip(residues).enumerate() {
        if residue.class != ResidueClass::Water && templates.contains_key(&residue.key) {
            named
                .entry(&residue.key)
                .or_default()
                .insert(record.name.trim().to_owned(), index);
        }
    }
    named
        .into_iter()
        .map(|(key, atoms)| {
            let template = &templates[key];
            Templated {
                key: key.clone(),
                component: template.component,
                variants: template.variants.clone(),
                atoms,
            }
        })
        .collect()
}

/// The residue names of the polymer sequence `provenance` gives the chain of a
/// residue, by place.
fn source_sequence<'r>(
    topology: &Topology,
    provenance: Option<&'r StructureProvenance>,
    residue: &ResidueKey,
) -> Option<BTreeMap<i32, &'r str>> {
    let ResidueKey::Hierarchy(residue) = residue else {
        return None;
    };
    let chain = topology
        .residue(*residue)
        .expect("records name residues")
        .chain()
        .index();
    let entity = provenance?.polymer_entities().iter().find(|entity| {
        entity
            .instances()
            .iter()
            .any(|instance| instance.chain() == Some(chain))
    })?;
    Some(
        entity
            .monomers()
            .iter()
            .map(|monomer| (monomer.number(), monomer.component_id()))
            .collect(),
    )
}

/// The `SEQRES` names of a chain of `length` places whose modelled
/// `residues` take `places`: their own names there, `known` names elsewhere,
/// and `UNK` where none is known. Where a reader would align the residues
/// elsewhere on those names, every place without a modelled residue is
/// `UNK`. `None` when a reader would not place the residues there even so.
fn seqres_names(
    residues: &[ChainMember<'_>],
    places: &[i32],
    length: i32,
    known: &BTreeMap<i32, &str>,
    templates: TemplateSources<'_>,
) -> Option<Vec<String>> {
    let modelled = places
        .iter()
        .copied()
        .zip(residues.iter().map(|residue| residue.name))
        .collect::<BTreeMap<_, _>>();
    let wanted = residues
        .iter()
        .zip(places)
        .map(|(residue, &place)| (residue.position, place))
        .collect::<BTreeMap<_, _>>();
    let sequence = |with_known: bool| {
        (1..=length)
            .map(|place| {
                modelled
                    .get(&place)
                    .or_else(|| with_known.then(|| known.get(&place)).flatten())
                    .copied()
                    .unwrap_or("UNK")
            })
            .collect::<Vec<_>>()
    };
    [sequence(true), sequence(false)]
        .into_iter()
        .find_map(|sequence| {
            let (names, placed) = place_sequence(&sequence, residues, templates)?;
            (placed == wanted).then_some(names)
        })
}

/// A residue readers place along a polymer chain.
struct PolymerMember<'a> {
    key: &'a ResidueKey,
    /// The dense index of its first record.
    first: usize,
    /// Its position in record order.
    position: i32,
}

impl<'o> Plan<'o> {
    /// Leaves the charge columns of neutral atoms blank, as wwPDB files do.
    /// The columns hold a digit and a sign, so a lone `0` is no charge other
    /// programs expect. It stays in the residues where a reader derives another
    /// charge, or reports a missing one, without it: those of `templated` that
    /// are not in `unneeded`, water with other than none or two hydrogens, and
    /// the residues without a template for which [`Self::implies_charges`].
    fn blank_zeros(&mut self, topology: &Topology, unneeded: &BTreeSet<ResidueKey>) {
        let templated = self
            .templated
            .iter()
            .map(|residue| &residue.key)
            .collect::<BTreeSet<_>>();
        let mut members = BTreeMap::<&ResidueKey, Vec<usize>>::new();
        for (index, residue) in self.residues.iter().enumerate() {
            members.entry(&residue.key).or_default().push(index);
        }
        let blank = members
            .into_iter()
            .filter(|(key, atoms)| {
                if templated.contains(key) {
                    unneeded.contains(key)
                } else {
                    !self.implies_charges(topology, atoms)
                }
            })
            .flat_map(|(_, atoms)| atoms)
            .collect::<Vec<_>>();
        for index in blank {
            let charge = &mut self.records[index].charge;
            if charge == "0" {
                charge.clear();
            }
        }
    }

    /// Whether a reader that finds no charge on the neutral atoms of a residue
    /// without a template, `atoms` by dense index, may give one a charge or
    /// report that none is stated: the residue is one atom or holds a metal, the
    /// bonds of an atom [imply a charge](implied_charges), or the Chemical
    /// Component Dictionary charges a neutral atom of the component or, by its
    /// bonds, an acid hydroxyl.
    fn implies_charges(&self, topology: &Topology, atoms: &[usize]) -> bool {
        let atom = |index: usize| {
            topology
                .atom(AtomIndex::from_index(index))
                .expect("records follow atoms")
        };
        let name = &self.records[atoms[0]].residue_name;
        if is_water(name) {
            let hydrogens = atoms
                .iter()
                .filter(|&&index| atom(index).element.atomic_number() == 1)
                .count();
            return !matches!((hydrogens, atoms.len() - hydrogens), (0 | 2, 1));
        }
        if atoms.len() == 1 || atoms.iter().any(|&index| is_metal(atom(index).element)) {
            return true;
        }
        let entry = DictionaryCharges::get(name);
        atoms.iter().any(|&index| {
            let id = AtomIndex::from_index(index);
            let graph = topology.graph();
            let mut read = atom(index).clone();
            if read.formal_charge != 0 {
                return false;
            }
            // The entry states no hydrogen count.
            read.hydrogens = ImplicitHydrogens::default();
            let charged = entry.is_some_and(|entry| {
                entry
                    .atoms()
                    .find(|charged| charged.name() == self.records[index].name.trim())
                    .is_some_and(|charged| charged.formal_charge() != Some(0))
                    || is_acid_hydroxyl(graph, id)
            });
            charged || implied_charges(graph, id, &read, |_| true).is_some()
        })
    }

    /// Asks the reader's rules for the protonation states of the templated
    /// residues, given the coordination the entry states as `LINK` records (`links`,
    /// as dense indices) and the first structure's occupancies, and checks
    /// that readers give the structure back:
    /// - fixed implicit hydrogen counts readers do not fix again fail, or
    ///   are counted as [`WriteOmission::ImplicitHydrogens`] under
    ///   [`UnrepresentablePolicy::Omit`];
    /// - residue bonds that differ from the template or variant readers
    ///   choose fail as [`PdbWriteErrorKind::DictionaryBondConflict`], or
    ///   are counted as [`WriteOmission::DictionaryBonds`];
    /// - charges readers derive differently fail as
    ///   [`PdbWriteErrorKind::ChargeNotReadBack`], or are counted as
    ///   [`WriteOmission::FormalCharges`];
    /// - atoms readers bond from their distance in any of `structures`, the
    ///   written coordinates of each structure, that the structure leaves
    ///   unbonded fail as [`PdbWriteErrorKind::InferredBond`], or are
    ///   counted as [`WriteOmission::InferredBonds`].
    ///
    /// A chain gets `SEQRES` records when its residues' places in their
    /// sequence (`label_seq_id`) leave residues out, or when a residue's
    /// linking atom has the fixed hydrogens of a gap: at the chain's first
    /// or last polymer residue, or at a chain break inside it. They name
    /// the modelled residues, the residues `provenance`'s sequence names
    /// elsewhere, and `UNK` where none is known, or wherever names a reader
    /// could align elsewhere. Readers key `SEQRES` by chain letter, so a
    /// letter that several chains share gets none. Without
    /// them, a reader's neighbours of a residue are those of its run
    /// between `TER` records and changes of chain or segment, and a break
    /// between two of them is a gap unless either shows a true end.
    #[allow(clippy::too_many_arguments)]
    fn check_reader(
        &mut self,
        view: StructureView<'_>,
        structures: &[Vec<Option<Point3>>],
        links: &[[usize; 2]],
        provenance: Option<&StructureProvenance>,
        templates: TemplateSources<'_>,
        options: &PdbWriteOptions,
        omissions: &mut Omissions,
    ) -> Result<(), FormatError> {
        let topology = view.topology();
        let mut coordinated = BTreeMap::<usize, usize>::new();
        for &index in links.iter().flatten() {
            *coordinated.entry(index).or_default() += 1;
        }
        let atom = |index: usize| {
            topology
                .atom(AtomIndex::from_index(index))
                .expect("records follow atoms")
        };
        let hydrogen = |index: usize| atom(index).element.atomic_number() == 1;
        let positions = &structures[0];
        let (read_residues, read_of) =
            read_records(&self.records, &self.order, positions, templates);
        let mut chains = BTreeMap::<&str, Vec<PolymerMember<'_>>>::new();
        // The hierarchy chains whose polymer residues come before the last
        // `TER` of each reader's chain. Readers would join the `SEQRES`
        // records of chains that share a letter.
        let mut sharing = BTreeMap::<&str, BTreeSet<_>>::new();
        let mut before_ter = BTreeSet::new();
        for &index in self.order.iter().rev() {
            let (record, residue) = (&self.records[index], &self.residues[index]);
            let read = &read_residues[read_of[index]];
            let chain = read.asym_id.as_str();
            if record.ter {
                before_ter.insert(chain);
            }
            if before_ter.contains(chain) && read.is_polymer_before_ter() {
                sharing.entry(chain).or_default().insert(residue.chain);
            }
        }
        for &index in &self.order {
            let residue = &self.residues[index];
            let read = &read_residues[read_of[index]];
            let Some(position) = read.polymer_position else {
                continue;
            };
            let members = chains.entry(&read.asym_id).or_default();
            if members.last().map(|member| member.key) != Some(&residue.key) {
                members.push(PolymerMember {
                    key: &residue.key,
                    first: index,
                    position,
                });
            }
        }
        let in_chain = chains
            .values()
            .flatten()
            .map(|member| member.key)
            .collect::<BTreeSet<_>>();
        let unobserved = unobserved_hydrogens(self.records.iter().map(|record| {
            let index = record.atom.index();
            let occupancy = view.occupancy(record.atom);
            (
                &self.residues[index].key,
                atom(index).element,
                occupancy.map(|occupancy| rounded(occupancy, 2)),
            )
        }));
        // The bonds a reader finds at an atom.
        let bonds = |index: usize| {
            self.stated_bonds(topology, index)
                .filter(|&(other, _)| !unobserved[other])
        };
        let evidences = self
            .templated
            .iter()
            .map(|templated| {
                let mut heavy = BTreeMap::new();
                for (name, &index) in &templated.atoms {
                    let Some((_, template_atom)) = templated.component.atom(name) else {
                        continue;
                    };
                    if hydrogen(index) {
                        continue;
                    }
                    let bonded = bonds(index).map(|(other, order)| {
                        let site = hydrogen(other).then(|| {
                            let isotope = atom(other).isotope;
                            (
                                isotope.is_some_and(|isotope| isotope.get() == 2),
                                view.occupancy(AtomIndex::from_index(other)),
                                None,
                                positions[other],
                            )
                        });
                        let same_residue = self.residues[other].key == self.residues[index].key;
                        BondedAtom::new(same_residue, order, site)
                    });
                    let coordination = coordinated.get(&index).copied().unwrap_or(0);
                    // Every record states its charge.
                    let stated = Some(atom(index).formal_charge);
                    heavy.insert(
                        template_atom.name(),
                        atom_evidence(bonded, coordination, stated),
                    );
                }
                let has_hydrogens = templated
                    .atoms
                    .values()
                    .any(|&index| hydrogen(index) && !unobserved[index]);
                ResidueEvidence::new(
                    templated.component,
                    heavy,
                    has_hydrogens,
                    in_chain.contains(&templated.key),
                )
            })
            .collect::<Vec<_>>();
        let read = |templated: usize, ends: [bool; 2]| {
            let residue = &self.templated[templated];
            reader_protonation(
                residue.component,
                residue.variants.iter().copied(),
                evidences[templated].clone(),
                ends,
            )
        };
        let templated_of = self
            .templated
            .iter()
            .enumerate()
            .map(|(index, templated)| (&templated.key, index))
            .collect::<BTreeMap<_, _>>();
        // Whether a reader that finds residues on `side` of a templated
        // residue fixes the hydrogens of its linking atom there, as the
        // structure does, and one that finds none does not.
        let opens = |templated: usize, side: usize| {
            let residue = &self.templated[templated];
            let fixed = link_sides(residue.component.linking())[side]
                .iter()
                .copied()
                .filter(|name| {
                    residue.atoms.get(*name).is_some_and(|&index| {
                        matches!(atom(index).hydrogens, ImplicitHydrogens::Fixed(_))
                    })
                })
                .collect::<Vec<_>>();
            if fixed.is_empty() {
                return false;
            }
            let open = |ends: [bool; 2]| {
                read(templated, ends).is_some_and(|state| {
                    state
                        .atoms
                        .iter()
                        .any(|atom| atom.fixed && fixed.contains(&atom.name.as_str()))
                })
            };
            let mut padded = [false; 2];
            padded[side] = true;
            !open([false; 2]) && open(padded)
        };
        let mut seqres = Vec::new();
        // The lengths of the sequences `SEQRES` gives, by chain.
        let mut lengths = BTreeMap::new();
        let mut polymer = Vec::new();
        for (&chain, residues) in &chains {
            let mut place_all = |places: &[i32]| {
                polymer.extend(residues.iter().zip(places).map(|(member, &position)| {
                    PolymerPlace {
                        chain,
                        position,
                        residue: member.first,
                    }
                }));
            };
            let in_order = residues
                .iter()
                .map(|member| member.position)
                .collect::<Vec<_>>();
            // `SEQRES` has one column for the chain.
            let letter = single_character(chain).filter(|&letter| letter != ' ');
            let Some(letter) = letter.filter(|_| sharing.get(chain).is_none_or(|of| of.len() < 2))
            else {
                place_all(&in_order);
                continue;
            };
            let labelled = residues
                .iter()
                .map(|member| self.residues[member.first].place)
                .collect::<Option<Vec<_>>>()
                .filter(|places| places.windows(2).all(|pair| pair[0] < pair[1]));
            let known = labelled
                .as_ref()
                .and_then(|_| source_sequence(topology, provenance, residues[0].key))
                .unwrap_or_default();
            let mut places = labelled.unwrap_or_else(|| (1..).take(residues.len()).collect());
            let edge = |at: usize| templated_of.get(residues[at].key).copied();
            if places[0] == 1 && edge(0).is_some_and(|templated| opens(templated, 0)) {
                for place in &mut places {
                    *place += 1;
                }
            }
            let last = *places.last().expect("chains have residues");
            let mut length = known.keys().copied().max().unwrap_or(last).max(last);
            if length == last
                && edge(residues.len() - 1).is_some_and(|templated| opens(templated, 1))
            {
                length += 1;
            }
            // A chain break inside the chain opens its linking atoms only
            // where the reader knows the sequence.
            let gapped = places[0] > 1
                || length > last
                || places.windows(2).any(|pair| pair[1] != pair[0] + 1)
                || (1..residues.len()).any(|at| {
                    edge(at - 1).is_some_and(|templated| opens(templated, 1))
                        || edge(at).is_some_and(|templated| opens(templated, 0))
                });
            let members = residues
                .iter()
                .map(|member| {
                    let record = &self.records[member.first];
                    ChainMember {
                        name: &record.residue_name,
                        position: member.position,
                        number: Some(record.number),
                    }
                })
                .collect::<Vec<_>>();
            let names = gapped
                .then(|| seqres_names(&members, &places, length, &known, templates))
                .flatten();
            let Some(names) = names else {
                place_all(&in_order);
                continue;
            };
            place_all(&places);
            lengths.insert(chain, length);
            seqres.push((letter, names));
        }
        let Ok(sides) = polymer_sides(
            &polymer,
            |chain| lengths.get(chain).copied(),
            |first| {
                let templated = templated_of.get(&self.residues[first].key);
                Ok::<_, Infallible>(templated.map(|&templated| {
                    true_ends(self.templated[templated].component, &evidences[templated])
                }))
            },
        );
        let sides = sides
            .into_iter()
            .map(|(first, sides)| (&self.residues[first].key, sides))
            .collect::<BTreeMap<_, _>>();
        let states = (0..self.templated.len())
            .map(|templated| {
                let key = &self.templated[templated].key;
                read(templated, sides.get(key).copied().unwrap_or_default().ends)
            })
            .collect::<Vec<_>>();

        // Neutral atoms leave their charge columns blank, except in residues
        // that read otherwise without the zeros.
        let unneeded = states
            .iter()
            .enumerate()
            .filter(|&(templated, state)| {
                let residue = &self.templated[templated];
                let evidence = &evidences[templated];
                if !evidence.has_hydrogens {
                    // Readers take no zero as evidence there.
                    return true;
                }
                let mut blank = evidence.clone();
                for atom in blank.heavy.values_mut() {
                    atom.stated = atom.stated.filter(|&charge| charge != 0);
                }
                let ends = sides.get(&residue.key).copied().unwrap_or_default().ends;
                let variants = residue.variants.iter().copied();
                match (
                    state,
                    reader_protonation(residue.component, variants, blank, ends),
                ) {
                    (Some(state), Some(blank)) => state.same_state(&blank),
                    _ => false,
                }
            })
            .map(|(templated, _)| self.templated[templated].key.clone())
            .collect::<BTreeSet<_>>();

        let strict = options.chemistry == UnrepresentablePolicy::Fail;
        let neighbours = adjacent_residues(&polymer);
        let [rebuilt, linked] = self.reader_links(topology, structures, &neighbours, templates);
        let mut conect = self.conect.clone();
        for &[left, right] in &self.polymer_links {
            if !rebuilt.contains(&[left.min(right), left.max(right)]) {
                conect.entry(left).or_default().push(right);
                conect.entry(right).or_default().push(left);
            }
        }
        // Readers make these links single, and reject a record that gives
        // one another order.
        let mut unstated = 0;
        for (bond_id, bond) in topology.bonds() {
            let [left, right] = [bond.a(), bond.b()].map(|atom| atom.index());
            let pair = [left.min(right), left.max(right)];
            if bond.order == BondOrder::Single
                || !linked.contains(&pair)
                || self.left_out.contains(&pair)
            {
                continue;
            }
            if strict {
                return Err(fail(PdbWriteErrorKind::UnsupportedBondOrder {
                    bond: bond_id,
                    order: bond.order,
                }));
            }
            for (atom, partner) in [(left, right), (right, left)] {
                if let Some(partners) = conect.get_mut(&atom) {
                    partners.retain(|&other| other != partner);
                }
            }
            unstated += 1;
        }
        omissions.record(WriteOmission::Bonds { bonds: unstated });
        conect.retain(|_, partners| !partners.is_empty());

        // Fixed hydrogen counts have no PDB field; those a reader fixes
        // again are written as they are.
        let mut refixed = BTreeMap::new();
        for (templated, state) in self.templated.iter().zip(&states) {
            let Some(state) = state else {
                continue;
            };
            for atom_state in &state.atoms {
                let Some(&index) = templated.atoms.get(&atom_state.name) else {
                    continue;
                };
                let explicit = bonds(index).filter(|&(other, _)| hydrogen(other)).count();
                if let Some(count) = atom_state.fixed_hydrogens(explicit) {
                    refixed.insert(index, count);
                }
            }
        }
        let mut omitted_hydrogens = 0;
        for &(atom_id, hydrogens) in &self.fixed_atoms {
            let index = atom_id.index();
            if refixed.get(&index) == Some(&hydrogens) {
                continue;
            }
            if hydrogens == ImplicitHydrogens::Fixed(0)
                && !templated_of.contains_key(&self.residues[index].key)
                && reads_as_metal_donor(topology.graph(), atom_id)
            {
                continue;
            }
            if options.implicit_hydrogens == UnrepresentablePolicy::Fail {
                return Err(fail(PdbWriteErrorKind::UnsupportedAtomField {
                    atom: atom_id,
                    field: AtomField::Hydrogens,
                }));
            }
            omitted_hydrogens += 1;
        }
        omissions.record(WriteOmission::ImplicitHydrogens {
            atoms: omitted_hydrogens,
        });

        let mut conflicting = 0;
        for (templated, state) in self.templated.iter().zip(&states) {
            // Readers fail loudly on hydrogens that fit no candidate.
            let Some(state) = state else {
                continue;
            };
            let names = templated
                .atoms
                .iter()
                .map(|(name, &index)| (name.as_str(), index))
                .collect::<BTreeMap<_, _>>();
            let Some((left, right, order)) = template_conflict(topology, state, &names) else {
                continue;
            };
            if strict {
                return Err(fail(PdbWriteErrorKind::DictionaryBondConflict {
                    atoms: [self.records[left].atom, self.records[right].atom],
                    order,
                }));
            }
            conflicting += 1;
        }
        omissions.record(WriteOmission::DictionaryBonds {
            residues: conflicting,
        });

        // Readers derive the charges of templated residues. One they derive
        // differently, such as a stated 0 a residue without hydrogens
        // ignores, has no record that states it.
        let mut unread = BTreeMap::new();
        for (templated, state) in self.templated.iter().zip(&states) {
            let Some(state) = state else {
                continue;
            };
            for atom_state in &state.atoms {
                let Some(&index) = templated.atoms.get(&atom_state.name) else {
                    continue;
                };
                let charge = atom(index).formal_charge;
                if charge != atom_state.charge {
                    unread.insert(index, (charge, atom_state.charge));
                }
            }
        }
        if let Some((&index, &(charge, read))) = unread.first_key_value() {
            let atom = self.records[index].atom;
            if strict {
                return Err(fail(PdbWriteErrorKind::ChargeNotReadBack {
                    atom,
                    charge,
                    read,
                }));
            }
            omissions.record(WriteOmission::FormalCharges {
                atoms: unread.len(),
                first: Some(atom),
            });
        }

        self.blank_zeros(topology, &unneeded);

        // No record keeps apart atoms that readers bond from their distance.
        let mut inferred = linked
            .into_iter()
            .filter(|&[a, b]| !bonded(topology, a, b))
            .collect::<BTreeSet<_>>();
        inferred.extend(self.reader_disulfides(
            topology,
            structures,
            &unobserved,
            &conect,
            &coordinated,
        ));
        if let Some(&[left, right]) = inferred.first() {
            if strict {
                return Err(fail(PdbWriteErrorKind::InferredBond {
                    atoms: [self.records[left].atom, self.records[right].atom],
                }));
            }
            omissions.record(WriteOmission::InferredBonds {
                bonds: inferred.len(),
            });
        }

        self.conect = conect;
        self.seqres = seqres;
        Ok(())
    }

    /// The atoms bonded to the atom at `index`, by dense index, with the
    /// bonds' orders, except bonds between residues the entry leaves out.
    fn stated_bonds<'t>(
        &'t self,
        topology: &'t Topology,
        index: usize,
    ) -> impl Iterator<Item = (usize, BondOrder)> + 't {
        topology
            .incident_bonds(AtomIndex::from_index(index))
            .into_iter()
            .flatten()
            .filter_map(move |(_, bond)| {
                let [a, b] = [bond.a(), bond.b()].map(|end| end.index());
                let other = if a == index { b } else { a };
                (!self.left_out.contains(&[a.min(b), a.max(b)])).then_some((other, bond.order))
            })
    }

    /// The standard links, as pairs in dense order, that readers make
    /// between the residues they number consecutively along a chain
    /// (`neighbours`, by first record) in the written coordinates of
    /// `structures`: those they make in every structure, and those they make
    /// in any.
    fn reader_links(
        &self,
        topology: &Topology,
        structures: &[Vec<Option<Point3>>],
        neighbours: &[[usize; 2]],
        templates: TemplateSources<'_>,
    ) -> [BTreeSet<[usize; 2]>; 2] {
        let key = |index: usize| &self.residues[index].key;
        let mut members = BTreeMap::<&ResidueKey, Vec<usize>>::new();
        for (index, residue) in self.residues.iter().enumerate() {
            members.entry(&residue.key).or_default().push(index);
        }
        let named = |start: usize| {
            let members = &members[key(start)];
            move |name: &str| {
                members
                    .iter()
                    .copied()
                    .find(|&index| self.records[index].name.trim() == name)
            }
        };
        let mut always = BTreeSet::new();
        let mut ever = BTreeSet::new();
        for &[earlier, later] in neighbours {
            let names = [earlier, later].map(|start| self.records[start].residue_name.as_str());
            let Some(link) = undeclared_link(templates, names) else {
                continue;
            };
            let outcome = standard_link(
                link,
                named(earlier),
                named(later),
                |atom: usize, partner: usize| {
                    Ok::<_, Infallible>(self.stated_bonds(topology, atom).any(|(other, order)| {
                        other != partner && key(other) != key(atom) && !is_coordination(order)
                    }))
                },
                |_, _| true,
            );
            let Ok(StandardLink::Linked([left, right])) = outcome else {
                continue;
            };
            let elements = [left, right].map(|index| element_of(topology, index));
            let within = |positions: &Vec<Option<Point3>>| {
                matches!(
                    (positions[left], positions[right]),
                    (Some(l), Some(r))
                        if within_bonding_distance((elements[0], l), (elements[1], r))
                )
            };
            let pair = [left.min(right), left.max(right)];
            if structures.iter().all(within) {
                always.insert(pair);
            }
            if structures.iter().any(within) {
                ever.insert(pair);
            }
        }
        [always, ever]
    }

    /// The disulfides, as pairs in dense order, that readers infer in the
    /// written coordinates of any of `structures` although the structure
    /// leaves the atoms unbonded: no `CONECT` (`conect`) or `LINK`
    /// (`coordinated`) record joins them to another residue. Readers drop
    /// the `unobserved` hydrogens.
    fn reader_disulfides(
        &self,
        topology: &Topology,
        structures: &[Vec<Option<Point3>>],
        unobserved: &[bool],
        conect: &BTreeMap<usize, Vec<usize>>,
        coordinated: &BTreeMap<usize, usize>,
    ) -> BTreeSet<[usize; 2]> {
        let key = |index: usize| &self.residues[index].key;
        let joined = |index: usize| {
            coordinated.contains_key(&index)
                || conect.get(&index).is_some_and(|partners| {
                    partners.iter().any(|&partner| key(partner) != key(index))
                })
        };
        let mut inferred = BTreeSet::new();
        for positions in structures {
            // Readers break ties in record order, so each atom's order is
            // its record's place.
            let atoms = self
                .order
                .iter()
                .enumerate()
                .filter(|&(_, &index)| !unobserved[index])
                .filter_map(|(place, &index)| {
                    let record = &self.records[index];
                    Some(DisulfideAtom {
                        residue: key(index),
                        component: &record.residue_name,
                        name: record.name.trim(),
                        element: element_of(topology, index),
                        order: place,
                        point: positions[index]?,
                    })
                });
            let Ok(pairs) = find_disulfides(
                atoms,
                |place| joined(self.order[place]),
                || Ok::<_, Infallible>(()),
            );
            inferred.extend(
                pairs
                    .into_iter()
                    .map(|places| places.map(|place| self.order[place]))
                    .filter(|&[a, b]| !bonded(topology, a, b))
                    .map(|[a, b]| [a.min(b), a.max(b)]),
            );
        }
        inferred
    }

    /// `SEQRES` records for the chains [`Self::check_reader`] sequences.
    fn write_seqres(&self, writer: &mut impl Write) -> std::io::Result<()> {
        for (chain, names) in &self.seqres {
            for (serial, line) in names.chunks(13).enumerate() {
                let residues = line
                    .iter()
                    .map(|name| format!("{name:>3}"))
                    .collect::<Vec<_>>()
                    .join(" ");
                writeln!(
                    writer,
                    "SEQRES {:>3} {chain} {:>4}  {residues}",
                    serial + 1,
                    names.len()
                )?;
            }
        }
        Ok(())
    }
}

/// The first heavy-atom bond of the chosen candidate that the residue,
/// whose atoms are named by dense index, does not have with the order a
/// reader would give it.
fn template_conflict(
    topology: &Topology,
    state: &Protonation<'_>,
    atoms: &BTreeMap<&str, usize>,
) -> Option<(usize, usize, Option<BondOrder>)> {
    let template = state.candidate;
    for bond in template.bonds() {
        let [a, b] = bond.atoms().map(|atom| &template.atoms()[atom]);
        if a.element().atomic_number() == 1 || b.element().atomic_number() == 1 {
            continue;
        }
        let (Some(&left), Some(&right)) = (atoms.get(a.name()), atoms.get(b.name())) else {
            continue;
        };
        let order = topology
            .bond_between(AtomIndex::from_index(left), AtomIndex::from_index(right))
            .and_then(|bond| topology.bond(bond))
            .map(|candidate| candidate.order);
        let agrees = match (order, bond.metal_coordination()) {
            (None, _) => false,
            (Some(order), true) => order == BondOrder::Dative,
            (Some(order), false) => match state.bond_order(bond) {
                Some(expected) => order == expected,
                None => matches!(order, BondOrder::Single | BondOrder::Double),
            },
        };
        if !agrees {
            return Some((left, right, order));
        }
    }
    None
}

/// Each hierarchy residue's chain and position within it.
fn residue_chain_positions(topology: &Topology) -> BTreeMap<ResidueIndex, (usize, usize)> {
    let mut positions = BTreeMap::new();
    for (chain_index, chain) in topology.chains().enumerate() {
        for (position, residue) in chain.residues().enumerate() {
            positions.insert(residue.index(), (chain_index, position));
        }
    }
    positions
}

/// The element of the atom at dense `index`.
fn element_of(topology: &Topology, index: usize) -> Element {
    topology
        .atom(AtomIndex::from_index(index))
        .expect("records follow atoms")
        .element
}

/// Whether a bond joins the atoms at dense indices `a` and `b`.
fn bonded(topology: &Topology, a: usize, b: usize) -> bool {
    topology
        .bond_between(AtomIndex::from_index(a), AtomIndex::from_index(b))
        .is_some()
}

/// Each atom's position in ångström as written, to three decimal places,
/// or `None` when it has none in that unit.
fn written_positions(view: StructureView<'_>) -> Vec<Option<Point3>> {
    let positions = view.positions();
    (0..positions.len())
        .map(|index| {
            let position = positions.get(index)?.scaled(ANGSTROM_PER_NM);
            Some(Point3::new(
                rounded(position.x, 3),
                rounded(position.y, 3),
                rounded(position.z, 3),
            ))
        })
        .collect()
}

fn adjacent(
    positions: &BTreeMap<ResidueIndex, (usize, usize)>,
    left: &ResidueKey,
    right: &ResidueKey,
) -> bool {
    let (ResidueKey::Hierarchy(left), ResidueKey::Hierarchy(right)) = (left, right) else {
        return false;
    };
    match (positions.get(left), positions.get(right)) {
        (Some(&(left_chain, left)), Some(&(right_chain, right))) => {
            left_chain == right_chain && left.abs_diff(right) == 1
        }
        _ => false,
    }
}

/// One structure's coordinates, occupancies, and B factors by dense index,
/// each checked against its columns after rounding.
fn structure_values(view: StructureView<'_>, plan: &Plan) -> Result<Vec<SiteValues>, FormatError> {
    let fits = |value: f64, low: f64, high: f64, places: i32| {
        (low..=high).contains(&rounded(value, places))
    };
    let mut rows = Vec::with_capacity(plan.records.len());
    for record in &plan.records {
        let dense = record.atom;
        let position = view
            .positions()
            .get(dense.index())
            .expect("a structure has one position per topology atom")
            .scaled(ANGSTROM_PER_NM);
        if ![position.x, position.y, position.z]
            .into_iter()
            .all(|value| fits(value, -999.999, 9999.999, 3))
        {
            return Err(fail(PdbWriteErrorKind::CoordinateOutOfRange {
                atom: record.atom,
            }));
        }
        let occupancy = view.occupancy(dense);
        if occupancy.is_some_and(|value| !fits(value, -99.99, 999.99, 2)) {
            return Err(fail(PdbWriteErrorKind::OccupancyOutOfRange {
                atom: record.atom,
            }));
        }
        let b_factor = view.b_factor(dense).map(Area::as_angstrom2);
        if b_factor.is_some_and(|value| !fits(value, -99.99, 999.99, 2)) {
            return Err(fail(PdbWriteErrorKind::BFactorOutOfRange {
                atom: record.atom,
            }));
        }
        rows.push(SiteValues {
            position,
            occupancy,
            b_factor,
        });
    }
    Ok(rows)
}

mod error;

pub use error::PdbWriteErrorKind;
use error::MAX_ATOM_SERIAL;

#[cfg(test)]
mod tests;
