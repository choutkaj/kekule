//! Public writer API and orchestration of planning, preparation, and emission.
use crate::ccd::{ComponentDictionary, ComponentLibrary};
use crate::diagnostics::TopologyMismatch;
use crate::diagnostics::{CellReason, DiagnosticKind, Format, FormatError};
use crate::diagnostics::{Countable, LengthMismatch};
use crate::diagnostics::{Omissions, UnrepresentablePolicy, WriteOmission, WriteReport};
use crate::io::macromolecular::{StructureInterpretation, StructureSetInterpretation};
use crate::io::write_policy::{
    check_geometry_state, record_multi_model_structure_set, record_structure_set_properties,
    Carries, StatePolicies,
};
use crate::math::{PeriodicCell, PeriodicCellError};
use crate::molecule::{Perceived, Perception};
use crate::provenance::{EntityKind, SourcedStructure, SourcedStructureSet, StructureProvenance};
use crate::structure::{AsStructureView, Structure, StructureSet, StructureView};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
use std::sync::Arc;

mod emit;
mod entities;
mod error;

use error::MAX_COORDINATE_PRECISION;
pub use error::{MmcifSharedCategory, MmcifWriteErrorKind};
mod implied;
mod prepare;
use emit::{render_model_to, write_atom_rows, write_block_end, write_block_start};
use entities::entity_plan;
use prepare::{prepare_model, validate_geometry};

/// mmCIF carries occupancies and B factors, and a cell when
/// [`block_cell`] can write it.
const MMCIF_CARRIES: Carries = Carries {
    cell: true,
    sites: true,
    ..Carries::POSITIONS
};

/// Options of the mmCIF writer.
///
/// The default writes a block named `model` with coordinates to 3 decimal
/// places and fails on geometry state, properties, a periodic cell, fixed
/// implicit-hydrogen counts, or other chemistry mmCIF cannot carry.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MmcifWriteOptions {
    block_name: String,
    coordinate_precision: usize,
    geometry_metadata: UnrepresentablePolicy,
    properties: UnrepresentablePolicy,
    cell: UnrepresentablePolicy,
    implicit_hydrogens: UnrepresentablePolicy,
    chemistry: UnrepresentablePolicy,
    components: Option<Arc<ComponentLibrary>>,
    dictionary: Option<Arc<ComponentDictionary>>,
}

impl MmcifWriteOptions {
    /// The name of the written data block, after `data_`; `model` by default.
    /// Several sources are written as blocks `{name}_1`, `{name}_2`, and so
    /// on, numbered by position; a source with its own
    /// [`MmcifBlockSource::block_name`] takes that name instead.
    pub fn block_name(&self) -> &str {
        &self.block_name
    }

    /// Sets [`Self::block_name`].
    ///
    /// # Errors
    ///
    /// A write [`FormatError`] with [`MmcifWriteErrorKind::InvalidBlockName`]
    /// unless the name is a nonempty run of ASCII letters, digits, `_`, `-`
    /// and `.`.
    pub fn with_block_name(mut self, block_name: impl Into<String>) -> Result<Self, FormatError> {
        let block_name = block_name.into();
        validate_block_name(&block_name)?;
        self.block_name = block_name;
        Ok(self)
    }

    /// Decimal places of written Cartesian coordinates, in Å; 3 by default and
    /// at most 15.
    pub const fn coordinate_precision(&self) -> usize {
        self.coordinate_precision
    }

    /// Sets [`Self::coordinate_precision`].
    ///
    /// # Errors
    ///
    /// A write [`FormatError`] with
    /// [`MmcifWriteErrorKind::CoordinatePrecisionTooLarge`] above 15 digits.
    pub fn with_coordinate_precision(
        mut self,
        coordinate_precision: usize,
    ) -> Result<Self, FormatError> {
        if coordinate_precision > MAX_COORDINATE_PRECISION {
            return Err(fail(MmcifWriteErrorKind::CoordinatePrecisionTooLarge(
                coordinate_precision,
            )));
        }
        self.coordinate_precision = coordinate_precision;
        Ok(self)
    }

    /// The state of geometries that mmCIF cannot carry, whether of a structure,
    /// a structure set, or a trajectory frame. An mmCIF reader gives geometries
    /// without an order, so by default a set fails to write when a geometry has
    /// a place in its order (a frame's time and MD step among them),
    /// velocities, or forces, or when its time order has neither times nor
    /// steps; so does a structure block of a geometry with a place, or of a
    /// geometry or structure with velocities or forces.
    /// [`UnrepresentablePolicy::Omit`] writes the models without them and
    /// reports a [`WriteOmission::GeometryState`] for each field.
    pub const fn geometry_metadata(&self) -> UnrepresentablePolicy {
        self.geometry_metadata
    }

    /// Sets [`Self::geometry_metadata`].
    #[must_use]
    pub fn with_geometry_metadata(mut self, geometry_metadata: UnrepresentablePolicy) -> Self {
        self.geometry_metadata = geometry_metadata;
        self
    }

    /// A structure's per-atom and own properties and the
    /// properties and columns of a structure set or of a geometry's set,
    /// which mmCIF cannot carry: by default a structure or set with any fails to write, and
    /// under [`UnrepresentablePolicy::Omit`] the report names each
    /// ([`WriteOmission::GeometryState`]).
    pub const fn properties(&self) -> UnrepresentablePolicy {
        self.properties
    }

    /// Sets [`Self::properties`].
    #[must_use]
    pub fn with_properties(mut self, properties: UnrepresentablePolicy) -> Self {
        self.properties = properties;
        self
    }

    /// The policies for the state of a structure block.
    const fn state_policies(&self) -> StatePolicies {
        StatePolicies {
            carries: MMCIF_CARRIES,
            geometry_metadata: self.geometry_metadata,
            properties: self.properties,
            cell: self.cell,
        }
    }

    /// A periodic cell mmCIF cannot carry: one not periodic along all three
    /// axes, not in the standard crystallographic orientation, or differing
    /// between geometries. By default such a cell fails to write;
    /// representable cells are always written as `_cell` in space group P 1.
    pub const fn cell(&self) -> UnrepresentablePolicy {
        self.cell
    }

    /// Sets [`Self::cell`].
    #[must_use]
    pub fn with_cell(mut self, cell: UnrepresentablePolicy) -> Self {
        self.cell = cell;
        self
    }

    /// Fixed implicit-hydrogen counts, which mmCIF cannot carry: readers
    /// infer implicit hydrogens from valence. A count readers fix again is
    /// written as it is: that of an atom whose residue lacks a leaving atom
    /// bonded to it, such as the carbonyl carbon of a residue without `OXT`,
    /// or of a polymer linking atom whose neighbour the chain lacks, such as
    /// the `N` after a gap.
    /// By default another atom with one fails to write;
    /// [`UnrepresentablePolicy::Omit`] writes it without the count and
    /// reports [`WriteOmission::ImplicitHydrogens`]. Structures whose files
    /// list every atom, such as XYZ interpretations, fix their counts at
    /// zero.
    pub const fn implicit_hydrogens(&self) -> UnrepresentablePolicy {
        self.implicit_hydrogens
    }

    /// Sets [`Self::implicit_hydrogens`].
    #[must_use]
    pub fn with_implicit_hydrogens(mut self, implicit_hydrogens: UnrepresentablePolicy) -> Self {
        self.implicit_hydrogens = implicit_hydrogens;
        self
    }

    /// Other represented chemistry mmCIF cannot carry: isotopes other than
    /// deuterium and tritium, radicals, atom maps, represented stereo, and
    /// zero-order bonds, which `_struct_conn` cannot state, bonds a
    /// dictionary residue lacks, which a reader adds back
    /// ([`MmcifWriteErrorKind::DictionaryBondMissing`]), charges readers
    /// derive differently ([`MmcifWriteErrorKind::ChargeNotReadBack`]), and
    /// atoms the structure leaves unbonded that readers bond from their
    /// distance ([`MmcifWriteErrorKind::InferredBond`]). By default it fails
    /// to write; [`UnrepresentablePolicy::Omit`] writes the rows without it
    /// and reports each kind left out ([`WriteOmission::Isotopes`],
    /// [`WriteOmission::Radicals`], [`WriteOmission::AtomMaps`],
    /// [`WriteOmission::Stereo`], [`WriteOmission::Bonds`],
    /// [`WriteOmission::DictionaryBonds`], [`WriteOmission::FormalCharges`],
    /// and [`WriteOmission::InferredBonds`]). An omitted isotope is written as its
    /// element. mmCIF readers read no stereo, but the coordinates still
    /// define it, and [`crate::stereo::coordinates`] infers it from them.
    /// Fixed implicit-hydrogen counts have their own policy,
    /// [`Self::implicit_hydrogens`].
    pub const fn chemistry(&self) -> UnrepresentablePolicy {
        self.chemistry
    }

    /// Sets [`Self::chemistry`].
    #[must_use]
    pub fn with_chemistry(mut self, chemistry: UnrepresentablePolicy) -> Self {
        self.chemistry = chemistry;
        self
    }

    /// The templates readers of the block consult before the bundled ones,
    /// as [`ConnectivityOptions::components`](crate::formats::ConnectivityOptions::components)
    /// gives them. The writer leaves out the bonds and fixed hydrogen
    /// counts that reading with them gives back. `None` by default: readers
    /// use the bundled templates.
    pub fn components(&self) -> Option<&Arc<ComponentLibrary>> {
        self.components.as_ref()
    }

    /// Sets [`Self::components`].
    #[must_use]
    pub fn with_components(mut self, components: Option<Arc<ComponentLibrary>>) -> Self {
        self.components = components;
        self
    }

    /// The component dictionary readers of the block consult, as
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

impl Default for MmcifWriteOptions {
    fn default() -> Self {
        Self {
            block_name: "model".to_owned(),
            coordinate_precision: 3,
            geometry_metadata: UnrepresentablePolicy::Fail,
            properties: UnrepresentablePolicy::Fail,
            cell: UnrepresentablePolicy::Fail,
            implicit_hydrogens: UnrepresentablePolicy::Fail,
            chemistry: UnrepresentablePolicy::Fail,
            components: None,
            dictionary: None,
        }
    }
}

/// Fails with [`MmcifWriteErrorKind::InvalidBlockName`] unless `name` is a
/// nonempty run of ASCII letters, digits, `_`, `-` and `.`.
fn validate_block_name(name: &str) -> Result<(), FormatError> {
    if name.is_empty()
        || !name
            .chars()
            .all(|character| character.is_ascii_alphanumeric() || "_-.".contains(character))
    {
        return Err(fail(MmcifWriteErrorKind::InvalidBlockName(name.to_owned())));
    }
    Ok(())
}

/// The write error carrying `issue` as its detail.
pub(super) fn fail(issue: MmcifWriteErrorKind) -> FormatError {
    FormatError::write(Format::Mmcif, issue.kind(), issue.to_string()).with_format_detail(issue)
}

/// The source structure is internally inconsistent or incomplete.
pub(super) fn invalid_structure(message: impl Into<String>) -> FormatError {
    FormatError::write(Format::Mmcif, DiagnosticKind::Inconsistent, message)
}

/// The output sink failed.
pub(super) fn sink(error: std::io::Error) -> FormatError {
    FormatError::sink(Format::Mmcif, error)
}

/// mmCIF entity kinds for molecules, by their position in
/// [`Topology::molecules`](crate::topology::Topology::molecules), that
/// override the kinds canonical classification gives.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct MmcifEntityClassifications {
    kinds: BTreeMap<usize, EntityKind>,
}

impl MmcifEntityClassifications {
    /// An empty collection; every molecule keeps its derived kind.
    pub const fn new() -> Self {
        Self {
            kinds: BTreeMap::new(),
        }
    }

    /// Assigns one explicit mmCIF entity kind to a molecule.
    ///
    /// # Errors
    ///
    /// A write [`FormatError`] with
    /// [`MmcifWriteErrorKind::DuplicateEntityClassification`] when the molecule
    /// already has a kind; the collection is unchanged.
    pub fn insert(&mut self, molecule: usize, kind: EntityKind) -> Result<(), FormatError> {
        if self.kinds.contains_key(&molecule) {
            return Err(fail(MmcifWriteErrorKind::DuplicateEntityClassification(
                molecule,
            )));
        }
        self.kinds.insert(molecule, kind);
        Ok(())
    }

    /// Returns the assigned kind for one molecule.
    pub fn get(&self, molecule: usize) -> Option<&EntityKind> {
        self.kinds.get(&molecule)
    }

    /// Iterates over explicitly classified molecules in molecule order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = (usize, &EntityKind)> {
        self.kinds.iter().map(|(&molecule, kind)| (molecule, kind))
    }

    /// Returns the number of explicitly classified molecules.
    pub fn len(&self) -> usize {
        self.kinds.len()
    }

    /// Returns whether no molecule has been classified.
    pub fn is_empty(&self) -> bool {
        self.kinds.is_empty()
    }
}

/// One mmCIF data block to write: a structure or a structure set, with the
/// entity semantics of its `_entity` and `_struct_asym` rows.
///
/// Convert from `&Structure`, `&StructureSet`, [`StructureView`],
/// `&SourcedStructure`, `&SourcedStructureSet`, `&StructureInterpretation`,
/// or `&StructureSetInterpretation`; all but the first three keep their
/// source's provenance. [`Self::structure`] accepts any borrowed structure
/// view, such as a geometry or a trajectory frame; a geometry's place, and
/// the velocities and forces of a geometry or structure, fail to write
/// unless the write options omit them. A block is named by
/// [`MmcifWriteOptions::block_name`] unless [`Self::with_block_name`] names
/// it.
///
/// The writer states only the bonds its reader cannot derive, and a
/// residue's bonds whole or not at all. A reader applies a residue's
/// template whatever `_struct_conn` states, keeping stated bonds and orders
/// the template does not give, so a residue that lacks a template bond
/// cannot be written as it is
/// ([`MmcifWriteErrorKind::DictionaryBondMissing`]). Coordination between
/// residues is no bond: [`Self::with_provenance`] writes the provenance's
/// records as `metalc` rows, and a block without provenance has none.
///
/// Entity kinds follow canonical classification, not the hierarchy alone.
/// Only the monomers of a chain's sequence are polymer residues, and only
/// their rows state a place (`label_seq_id`): residues that state their
/// place, amino acids and nucleotides, and, in a chain where no residue
/// states a place, residues a monomer's backbone atom bonds. Residues that
/// state their places and bond each other are polymer residues in a
/// molecule of any class, as the D-amino acids of a D-peptide are. A ligand
/// a polymer holds by a bond is a non-polymer; saccharides bonded to each
/// other are a glycan, branched when it has several residues, with or
/// without a PDB reader's provenance.
///
/// Every entity instance is an asym of its own: each polymer of a chain,
/// each glycan, each non-polymer residue, and a chain's waters together,
/// split where author numbers repeat. Residues whose atoms the provenance
/// gives a `label_asym_id` stay the asym the source names; a residue an edit
/// added is an instance by the same rules, joining that asym only as part of
/// its molecule, its sequence, or its water. A residue of a polymer residue
/// class that states its place and that a chain break leaves alone stays in
/// its chain's polymer asym. Asyms
/// of one component are one non-polymer entity, however much of it they
/// model; for a placeholder component such as `LIG` or `UNL`, only asyms of
/// one chemistry (atoms, charges, hydrogens, and bonds) are. All waters are
/// one entity; each polymer and branched asym is an entity of its own.
///
/// Every hierarchy chain has asyms of its own, even when chains share a
/// label, as the copies
/// [`TopologyEditor::append`](crate::topology::TopologyEditor::append)
/// appends do. The first chain with a label keeps it as its asym ID and each
/// later one takes it with a copy serial, `A-2`, `A-3`, and so on; a chain
/// without a label takes the first of `A`, `B`, and so on that no chain or
/// asym uses. A chain's first asym takes the chain's asym ID, and each later
/// one the ID with a serial, `A_2`, `A_3`, and so on, skipping IDs in use.
/// `auth_asym_id` keeps the author chain name; all asyms of a chain without
/// one take the chain's asym ID, with a serial, `A-2`, `A-3`, where another
/// chain states that ID, so chains never share a name they did not share.
///
/// Reading the block back gives one chain per asym, labelled with its asym
/// ID, and the same atoms in the same order, with the same residues and
/// bonds ([`write`](crate::mmcif::write) says which may come back in another
/// order); the chains
/// under one author name hold the residues of the source chains under that
/// name. The source hierarchy keeps its labels as appended; only the
/// written asym IDs tell its chains apart.
#[derive(Debug, Clone, Copy)]
pub struct MmcifBlockSource<'a> {
    content: BlockContent<'a>,
    entities: EntitySemantics<'a>,
    perception: Option<&'a Perception>,
    block_name: Option<&'a str>,
}

#[derive(Debug, Clone, Copy)]
enum BlockContent<'a> {
    Structure(StructureView<'a>),
    StructureSet(&'a StructureSet),
}

#[derive(Debug, Clone, Copy)]
enum EntitySemantics<'a> {
    Canonical,
    Classifications(&'a MmcifEntityClassifications),
    Provenance(&'a [StructureProvenance]),
}

impl<'a> MmcifBlockSource<'a> {
    /// One structure block with entity kinds derived from canonical topology
    /// classification.
    pub fn structure(structure: &'a (impl AsStructureView + ?Sized)) -> Self {
        Self {
            content: BlockContent::Structure(structure.as_structure_view()),
            entities: EntitySemantics::Canonical,
            perception: None,
            block_name: None,
        }
    }

    /// One multi-model block with one model per geometry of a structure set, in
    /// geometry order. The state mmCIF cannot carry follows
    /// [`MmcifWriteOptions::geometry_metadata`].
    pub fn structure_set(set: &'a StructureSet) -> Self {
        Self {
            content: BlockContent::StructureSet(set),
            entities: EntitySemantics::Canonical,
            perception: None,
            block_name: None,
        }
    }

    /// Overrides the entity kinds of the molecules `classifications` lists,
    /// by their position in
    /// [`Topology::molecules`](crate::topology::Topology::molecules); every
    /// other molecule keeps the kind its
    /// [`MoleculeClass`](crate::topology::MoleculeClass) gives. It replaces
    /// any provenance the source carried, so the block states no source
    /// entities.
    ///
    /// Writing fails with
    /// [`MmcifWriteErrorKind::ConflictingAsymEntityClassifications`] when
    /// molecules written as one asym get different kinds, and with
    /// [`MmcifWriteErrorKind::UnknownClassifiedMolecule`] for a position past
    /// the last molecule.
    #[must_use]
    pub fn with_classifications(mut self, classifications: &'a MmcifEntityClassifications) -> Self {
        self.entities = EntitySemantics::Classifications(classifications);
        self
    }

    /// Writes the source entities and asyms of `provenance`: one record for
    /// a structure block, one per geometry for a structure set block.
    ///
    /// A source entity or asym may span several molecules; conflicting
    /// source identity fails. An author-only source takes its author
    /// identifiers as labels. Atoms
    /// without provenance, such as those an edit added, join their residues;
    /// a residue or molecule of such atoms alone is written as without
    /// provenance, as an instance of the source entity of its component, or of
    /// the source's water entity, where there is one.
    #[must_use]
    pub fn with_provenance(mut self, provenance: &'a [StructureProvenance]) -> Self {
        self.entities = EntitySemantics::Provenance(provenance);
        self
    }

    /// Writes the `_chem_comp_bond.pdbx_aromatic_flag` of the component
    /// tables the block states from `perception`'s aromaticity. Without
    /// one, or when it has no aromaticity, the flag is `?`.
    ///
    /// # Errors
    ///
    /// [`TopologyMismatch::Perception`] when `perception` was computed for
    /// another topology layout.
    pub fn with_perception(mut self, perception: &'a Perception) -> Result<Self, TopologyMismatch> {
        let topology = match self.content {
            BlockContent::Structure(view) => view.topology(),
            BlockContent::StructureSet(set) => set.topology(),
        };
        Perceived::new(topology, perception)?;
        self.perception = Some(perception);
        Ok(self)
    }

    /// The name of this block, after `data_`, or `None` when the write
    /// options name it.
    pub const fn block_name(&self) -> Option<&'a str> {
        self.block_name
    }

    /// Names this block `block_name`, overriding
    /// [`MmcifWriteOptions::block_name`] and its numbering. Reading the file
    /// back gives the name as [`MmcifBlock::name`](crate::mmcif::MmcifBlock::name).
    ///
    /// Blocks of one write must have different names, compared
    /// case-insensitively, including the names the options give unnamed
    /// blocks; a clash fails the write with
    /// [`MmcifWriteErrorKind::DuplicateBlockName`] before anything is written.
    ///
    /// # Errors
    ///
    /// A write [`FormatError`] with [`MmcifWriteErrorKind::InvalidBlockName`]
    /// unless the name is a nonempty run of ASCII letters, digits, `_`, `-`
    /// and `.`.
    pub fn with_block_name(mut self, block_name: &'a str) -> Result<Self, FormatError> {
        validate_block_name(block_name)?;
        self.block_name = Some(block_name);
        Ok(self)
    }
}

impl<'a> From<&'a Structure> for MmcifBlockSource<'a> {
    fn from(structure: &'a Structure) -> Self {
        Self::structure(structure)
    }
}

impl<'a> From<&'a StructureSet> for MmcifBlockSource<'a> {
    fn from(set: &'a StructureSet) -> Self {
        Self::structure_set(set)
    }
}

impl<'a> From<StructureView<'a>> for MmcifBlockSource<'a> {
    fn from(view: StructureView<'a>) -> Self {
        Self {
            content: BlockContent::Structure(view),
            entities: EntitySemantics::Canonical,
            perception: None,
            block_name: None,
        }
    }
}

impl<'a> From<&'a SourcedStructureSet> for MmcifBlockSource<'a> {
    fn from(sourced: &'a SourcedStructureSet) -> Self {
        Self::structure_set(sourced.structure_set()).with_provenance(sourced.provenance())
    }
}

impl<'a> From<&'a SourcedStructure> for MmcifBlockSource<'a> {
    fn from(sourced: &'a SourcedStructure) -> Self {
        Self::structure(sourced.structure())
            .with_provenance(std::slice::from_ref(sourced.provenance()))
    }
}

impl<'a> From<&'a StructureSetInterpretation> for MmcifBlockSource<'a> {
    fn from(interpretation: &'a StructureSetInterpretation) -> Self {
        Self::structure_set(interpretation.structure_set())
            .with_provenance(interpretation.provenance())
    }
}

impl<'a> From<&'a StructureInterpretation> for MmcifBlockSource<'a> {
    fn from(interpretation: &'a StructureInterpretation) -> Self {
        Self::structure(interpretation.structure())
            .with_provenance(std::slice::from_ref(interpretation.provenance()))
    }
}

/// Writes one data block per source in input order; see
/// [`crate::mmcif::write_to`].
pub(crate) fn write_mmcif_to<'a, B: Into<MmcifBlockSource<'a>>>(
    writer: &mut impl Write,
    blocks: impl IntoIterator<Item = B>,
    options: MmcifWriteOptions,
) -> Result<WriteReport, FormatError> {
    let mut omissions = Omissions::default();
    let blocks = blocks.into_iter().map(Into::into).collect::<Vec<_>>();
    let numbered = blocks.len() > 1;
    let names = blocks
        .iter()
        .enumerate()
        .map(|(index, block)| match block.block_name {
            Some(name) => name.to_owned(),
            None if numbered => format!("{}_{}", options.block_name, index + 1),
            None => options.block_name.clone(),
        })
        .collect::<Vec<_>>();
    let mut seen = BTreeSet::new();
    if let Some(duplicate) = names
        .iter()
        .find(|name| !seen.insert(name.to_ascii_lowercase()))
    {
        return Err(fail(MmcifWriteErrorKind::DuplicateBlockName(
            duplicate.clone(),
        )));
    }
    for (block, block_name) in blocks.into_iter().zip(names) {
        let block_options = MmcifWriteOptions {
            block_name,
            ..options.clone()
        };
        match block.content {
            BlockContent::Structure(view) => write_model_block_to(
                writer,
                view,
                block.entities,
                block.perception,
                &block_options,
                &mut omissions,
            )?,
            BlockContent::StructureSet(set) => write_multi_model_block_to(
                writer,
                set,
                block.entities,
                block.perception,
                &block_options,
                &mut omissions,
            )?,
        }
    }
    Ok(omissions.into_report())
}

impl<'a> EntitySemantics<'a> {
    /// The classifications, and the provenance records checked to number
    /// `models`.
    fn split(
        self,
        models: usize,
    ) -> Result<
        (
            Option<&'a MmcifEntityClassifications>,
            Option<&'a [StructureProvenance]>,
        ),
        FormatError,
    > {
        Ok(match self {
            Self::Canonical => (None, None),
            Self::Classifications(classifications) => (Some(classifications), None),
            Self::Provenance(provenance) => {
                if provenance.len() != models {
                    return Err(fail(MmcifWriteErrorKind::ProvenanceCountMismatch(
                        LengthMismatch::new(Countable::Provenance, models, provenance.len()),
                    )));
                }
                (None, Some(provenance))
            }
        })
    }
}

fn write_model_block_to(
    writer: &mut impl Write,
    view: StructureView<'_>,
    entities: EntitySemantics<'_>,
    perception: Option<&Perception>,
    options: &MmcifWriteOptions,
    omissions: &mut Omissions,
) -> Result<(), FormatError> {
    let omitted = check_geometry_state(Format::Mmcif, view, options.state_policies())?;
    let (classifications, provenance) = entities.split(1)?;
    let plan = entity_plan(view, classifications, provenance.map(|all| &all[0]))?;
    let cell = block_cell([view.cell()], options.cell)?;
    let prepared = prepare_model(view, plan, perception, options)?;
    render_model_to(writer, &prepared, cell, options)?;
    // Nothing is reported for a block that did not reach the sink.
    omissions.extend(omitted);
    if cell.is_none() && view.cell().is_some() {
        omissions.record(WriteOmission::Cell { structures: 1 });
    }
    for omission in &prepared.omissions {
        omissions.record(*omission);
    }
    omissions.record(WriteOmission::InferredBonds {
        bonds: prepared.inferred_bonds.len(),
    });
    Ok(())
}

/// The lengths in angstroms and angles in degrees of `cell`.
pub(in crate::io) fn cell_values(cell: PeriodicCell) -> Result<[f64; 6], PeriodicCellError> {
    let parameters = cell.to_parameters()?;
    let [a, b, c] = parameters.lengths;
    let [alpha, beta, gamma] = parameters.angles;
    Ok([a, b, c, alpha, beta, gamma])
}

/// The `_cell` parameters of a block whose models have these cells, or none
/// when they have none or the caller omits a cell mmCIF cannot represent.
fn block_cell<'a>(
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
            Ok(parameters) => return Ok(parameters),
            Err(PeriodicCellError::PartiallyPeriodic) => Err(CellReason::PartiallyPeriodic),
            Err(_) => Err(CellReason::NonstandardOrientation),
        }
    };
    match (parameters, policy) {
        (Err(reason), UnrepresentablePolicy::Fail) => {
            Err(fail(MmcifWriteErrorKind::UnrepresentableCell { reason }))
        }
        (Err(_), UnrepresentablePolicy::Omit) => Ok(None),
        (Ok(parameters), _) => Ok(parameters),
    }
}

/// Writes one block of the geometries of `set` as models `1..`. It checks the
/// provenance count, then the multi-model state the block omits, then the
/// cell, and fails without geometries. The state's omissions are recorded
/// once the block has reached the sink.
fn write_multi_model_block_to(
    writer: &mut impl Write,
    set: &StructureSet,
    entities: EntitySemantics<'_>,
    perception: Option<&Perception>,
    options: &MmcifWriteOptions,
    omissions: &mut Omissions,
) -> Result<(), FormatError> {
    let views = set.iter().collect::<Vec<_>>();
    let (classifications, provenance) = entities.split(views.len())?;
    let mut state = Omissions::default();
    let unrepresentable =
        |(geometry, field)| fail(MmcifWriteErrorKind::UnrepresentableGeometry { geometry, field });
    record_multi_model_structure_set(set, options.geometry_metadata, &mut state)
        .map_err(unrepresentable)?;
    record_structure_set_properties(set, options.properties, &mut state)
        .map_err(unrepresentable)?;
    let cell = block_cell(views.iter().map(|view| view.cell()), options.cell)?;
    let mut geometries = views.iter().copied().enumerate();
    let (_, first_view) = geometries
        .next()
        .ok_or_else(|| fail(MmcifWriteErrorKind::EmptyStructureSet))?;
    let first_plan = entity_plan(first_view, classifications, provenance.map(|all| &all[0]))?;
    let mut first = prepare_model(first_view, first_plan, perception, options)?;

    write_block_start(writer, &first, cell, options)?;
    let mut atom_serial = 1u64;
    write_atom_rows(writer, &first.atoms, 1, &mut atom_serial, options)?;

    for (index, view) in geometries {
        let plan = entity_plan(view, classifications, provenance.map(|all| &all[index]))?;
        let candidate = prepare_model(view, plan, perception, options)?;
        validate_geometry(&first, &candidate, index + 1)?;
        first.inferred_bonds.extend(&candidate.inferred_bonds);
        // A bond the reader derives in one model but not another is stated.
        for (connection, geometry) in first.connections.iter_mut().zip(&candidate.connections) {
            if connection.implied != geometry.implied {
                connection.implied = None;
            }
        }
        write_atom_rows(
            writer,
            &candidate.atoms,
            index + 1,
            &mut atom_serial,
            options,
        )?;
    }
    write_block_end(writer, &first)?;
    for omission in state.into_report().omissions() {
        omissions.record(*omission);
    }
    if cell.is_none() {
        omissions.record(WriteOmission::Cell {
            structures: views.iter().filter(|view| view.cell().is_some()).count(),
        });
    }
    // Geometries share one topology, so the block reports its chemistry once.
    for omission in &first.omissions {
        omissions.record(*omission);
    }
    // Readers bond atoms from their distance in any geometry.
    omissions.record(WriteOmission::InferredBonds {
        bonds: first.inferred_bonds.len(),
    });
    Ok(())
}
