//! Public options, reports, issues, and source provenance of macromolecular
//! structure interpretation.
use std::collections::{HashMap, HashSet};
use std::fmt;
use std::sync::Arc;

use super::altloc::{AltLocDecision, AltLocPolicy, ResidueAlternativeReason, SourceResidueId};
use super::assemblies::Assembly;
use super::crystal::{CrystalIssue, SymmetryLink};
use super::sequences::PolymerEntity;
use super::EntityKind;
use crate::ccd::{ComponentDictionary, ComponentLibrary};
use crate::crystal::Crystal;
use crate::diagnostics::{
    counted, listed, Cancellation, Cancelled, Capitalized, Count, DiagnosticKind, Format,
    FormatError, FormatErrorDetail, Signed, SourceLocation,
};
use crate::molecule::{BondOrder, Molecule};
use crate::structure::{Structure, StructureSet};
use crate::topology::{ChainId, InstanceAtomId, MoleculeInstanceId, ResidueId, Topology};

/// Which coordinate model of a source one interpretation reads.
///
/// Model IDs are mmCIF `_atom_site.pdbx_PDB_model_num` values or PDB `MODEL`
/// serial numbers as text; a source without them has the one model `"1"`.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum ModelSelection {
    /// The only coordinate model; a source with several fails with
    /// [`DiagnosticKind::Inconsistent`].
    RequireSingle,
    /// The coordinate model with this ID.
    Select(String),
    /// The first coordinate model in source order.
    First,
}

/// How interpretation resolves bonds the file does not state.
///
/// Each residue takes its bonds from the block's `_chem_comp_bond` rows for
/// its component when present, otherwise from a component template: the
/// caller's [`components`](Self::components) first, then
/// [`ComponentLibrary::bundled`] when the residue's atoms fit it, then the
/// bundled template under CHARMM atom names, such as an isoleucine with `CD`,
/// then the [`ComponentLibrary::amber`] or [`ComponentLibrary::charmm`]
/// template of its name, such as AMBER `CYX`, then the template of the
/// caller's component [`dictionary`](Self::dictionary): the first that names
/// all its heavy atoms. A residue that none covers takes the bonds connection
/// records list within it, and otherwise has its bonds inferred from
/// covalent radii when
/// [`infer_bonds_from_distance`](Self::infer_bonds_from_distance) is set, and
/// fails otherwise. Listed bonds keep the orders their records state; PDB
/// `CONECT` records state orders only in a bonded group of atoms that lists
/// some bond more than once, and the report names residues whose bond orders
/// no record states.
///
/// A template always applies to a residue whose atoms fit it. Connection
/// records within the residue are checked against it: a bond the template
/// lacks is kept, and an order a record states is kept, and the report
/// names both. Stated orders outrank hydrogens: a residue takes only a
/// protonation variant that gives every stated order. When none gives them
/// with the residue's hydrogens, its charges follow from both, and the
/// report names it. A residue with a heavy atom that its
/// template does not list, or lists with another element, takes the bonds
/// its records state when they bond each of its heavy atoms, and the report
/// names it; otherwise it is an error, never a silently separate molecule.
///
/// Formal charges come from the source when stated, otherwise from the
/// template, also when the source's own bond table supplies the bonds.
/// Hydrogens present in the model are atoms, and the remaining hydrogens
/// follow from valence, so a template's protonation is never asserted as a
/// fixed hydrogen count. When a residue's model hydrogens on a heteroatom
/// differ from its template, a variant template that matches them exactly is
/// selected; otherwise each added or removed hydrogen on a heteroatom whose
/// template bonds are all single, or on a ring nitrogen, changes its charge by
/// one, and any other difference fails interpretation. Hydrogens absent from
/// carbon are left to valence.
///
/// Hydrogen bonds, salt bridges, and links to symmetry mates are never bonds.
/// Formats without residues (XYZ, Molfile, SDF, SMILES) have no
/// inter-residue coordination, so their dative bonds are bonds.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ConnectivityOptions {
    components: Option<Arc<ComponentLibrary>>,
    dictionary: Option<Arc<ComponentDictionary>>,
    infer_bonds_from_distance: bool,
    perceive_bond_orders: bool,
}

impl ConnectivityOptions {
    /// Templates consulted before the bundled ones, such as
    /// [`ComponentLibrary::amber`] for structures with AMBER residue names.
    pub fn components(&self) -> Option<&Arc<ComponentLibrary>> {
        self.components.as_ref()
    }

    /// Sets [`Self::components`].
    #[must_use]
    pub fn with_components(mut self, components: Option<Arc<ComponentLibrary>>) -> Self {
        self.components = components;
        self
    }

    /// The component dictionary that gives templates to components the
    /// [caller's library](Self::components) and the bundled one lack, such
    /// as ligands, sugars, and modified residues. `None` by default.
    ///
    /// Its templates come last, after the force-field ones, so a residue
    /// that has a template without the dictionary keeps it. One applies only
    /// to a residue whose atoms it names with their elements and whose
    /// hydrogens it has room for; a molecule of one's own named `LIG` reads as
    /// it does without a dictionary, and the report names it.
    pub fn dictionary(&self) -> Option<&Arc<ComponentDictionary>> {
        self.dictionary.as_ref()
    }

    /// Sets [`Self::dictionary`].
    #[must_use]
    pub fn with_dictionary(mut self, dictionary: Option<Arc<ComponentDictionary>>) -> Self {
        self.dictionary = dictionary;
        self
    }

    /// Infer the bonds of residues without a template or bond table from
    /// covalent radii, and disulfides between cysteine `SG` atoms within
    /// bonding distance that carry no hydrogen and no stated link. Inferred
    /// bonds are single and reported. On by default.
    pub const fn infer_bonds_from_distance(&self) -> bool {
        self.infer_bonds_from_distance
    }

    /// Sets [`Self::infer_bonds_from_distance`].
    #[must_use]
    pub fn with_infer_bonds_from_distance(mut self, infer_bonds_from_distance: bool) -> Self {
        self.infer_bonds_from_distance = infer_bonds_from_distance;
        self
    }

    /// Perceive the bond orders, formal charges and hydrogen counts of a
    /// residue from its coordinates ([`bond_orders`](crate::bond_orders))
    /// when no template, bond table or record states its bond orders: a
    /// residue reported as
    /// [`StructureInterpretIssue::ResidueBondsInferred`] or
    /// [`StructureInterpretIssue::ResidueBondOrdersUnstated`]. Bonds to
    /// other residues and to metals keep their order, and so does a bond of
    /// the residue whose order a record gives; charges the source states
    /// are kept, and each such residue is reported as
    /// [`StructureInterpretIssue::ResidueBondOrdersPerceived`]. Off by
    /// default, so those residues keep single bonds.
    pub const fn perceive_bond_orders(&self) -> bool {
        self.perceive_bond_orders
    }

    /// Sets [`Self::perceive_bond_orders`].
    #[must_use]
    pub fn with_perceive_bond_orders(mut self, perceive_bond_orders: bool) -> Self {
        self.perceive_bond_orders = perceive_bond_orders;
        self
    }
}

impl Default for ConnectivityOptions {
    fn default() -> Self {
        Self {
            components: None,
            dictionary: None,
            infer_bonds_from_distance: true,
            perceive_bond_orders: false,
        }
    }
}

/// How interpretation treats structural instances without a declared entity type.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum EntityMetadataPolicy {
    /// Infer the entity kind from the residues and report the inference.
    #[default]
    InferMissing,
    /// Fail interpretation; PDB entries, which declare no entity types,
    /// always fail.
    RequireDeclared,
}

impl EntityMetadataPolicy {
    const fn requires_declared(self) -> bool {
        match self {
            Self::InferMissing => false,
            Self::RequireDeclared => true,
        }
    }
}

/// What interpretation does with atoms whose element symbol is `X`, with which
/// the wwPDB marks atoms nobody identified, such as the one of a `UNX` residue.
///
/// A [`Structure`] has no atom without an element. A symbol that is neither
/// an element nor `X` always fails.
///
/// ```
/// use kekule::macromolecular::{StructureInterpretOptions, UnknownElementPolicy};
/// use kekule::mmcif;
///
/// let document = mmcif::parse_str(
///     "data_example
/// loop_
/// _atom_site.id
/// _atom_site.type_symbol
/// _atom_site.label_atom_id
/// _atom_site.label_comp_id
/// _atom_site.label_asym_id
/// _atom_site.auth_seq_id
/// _atom_site.Cartn_x
/// _atom_site.Cartn_y
/// _atom_site.Cartn_z
/// 1 O O HOH A 1 0 0 0
/// 2 X UNK UNX B 2 5 0 0
/// ",
///     Default::default(),
/// )?;
/// let options = StructureInterpretOptions::default();
/// assert!(document.interpret(options.clone()).is_err());
///
/// let read = document.interpret(options.with_unknown_elements(UnknownElementPolicy::Omit))?;
/// assert_eq!(read.structure().atom_count(), 1);
/// let mut issues = read.report().issues().iter().map(ToString::to_string);
/// assert!(issues.any(|issue| {
///     issue
///         == "Atom \"UNK\" at line 13 has an unknown element and is not read. \
///      The atom is in author residue \"2\" of chain \"B\" in model \"1\"."
/// }));
/// # Ok::<(), kekule::diagnostics::FormatError>(())
/// ```
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum UnknownElementPolicy {
    /// Fail interpretation.
    #[default]
    Reject,
    /// Leave each such atom out and report it with
    /// [`StructureInterpretIssue::UnknownElementOmitted`]. Its bonds are
    /// reported as unresolved connections.
    Omit,
}

/// Policy for interpreting one coordinate model of an mmCIF data block or a
/// PDB entry as a [`Structure`].
///
/// The default requires a single coordinate model, keeps the
/// highest-occupancy alternate locations, infers missing entity types, rejects
/// atoms of unknown elements, uses the default [`ConnectivityOptions`], and
/// cannot be cancelled.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StructureInterpretOptions {
    entity_metadata: EntityMetadataPolicy,
    unknown_elements: UnknownElementPolicy,
    altloc_policy: AltLocPolicy,
    model_selection: ModelSelection,
    connectivity: ConnectivityOptions,
    cancellation: Option<Cancellation>,
}

impl StructureInterpretOptions {
    /// Whether missing entity types are inferred or rejected.
    pub const fn entity_metadata(&self) -> EntityMetadataPolicy {
        self.entity_metadata
    }

    /// Sets [`Self::entity_metadata`].
    #[must_use]
    pub fn with_entity_metadata(mut self, entity_metadata: EntityMetadataPolicy) -> Self {
        self.entity_metadata = entity_metadata;
        self
    }

    pub(crate) const fn requires_entity_metadata(&self) -> bool {
        self.entity_metadata.requires_declared()
    }

    /// Whether atoms of the element symbol `X` are rejected or left out.
    pub const fn unknown_elements(&self) -> UnknownElementPolicy {
        self.unknown_elements
    }

    /// Sets [`Self::unknown_elements`].
    #[must_use]
    pub fn with_unknown_elements(mut self, unknown_elements: UnknownElementPolicy) -> Self {
        self.unknown_elements = unknown_elements;
        self
    }

    /// Which alternate locations the selected model keeps;
    /// [`AltLocPolicy::HighestOccupancy`] by default.
    pub fn altloc_policy(&self) -> &AltLocPolicy {
        &self.altloc_policy
    }

    /// Sets [`Self::altloc_policy`].
    #[must_use]
    pub fn with_altloc_policy(mut self, altloc_policy: AltLocPolicy) -> Self {
        self.altloc_policy = altloc_policy;
        self
    }

    /// Which coordinate model is interpreted; [`ModelSelection::RequireSingle`]
    /// by default.
    pub fn model_selection(&self) -> &ModelSelection {
        &self.model_selection
    }

    /// Sets [`Self::model_selection`].
    #[must_use]
    pub fn with_model_selection(mut self, model_selection: ModelSelection) -> Self {
        self.model_selection = model_selection;
        self
    }

    /// How bonds the source does not state are resolved.
    pub fn connectivity(&self) -> &ConnectivityOptions {
        &self.connectivity
    }

    /// Sets [`Self::connectivity`].
    #[must_use]
    pub fn with_connectivity(mut self, connectivity: ConnectivityOptions) -> Self {
        self.connectivity = connectivity;
        self
    }

    /// The cancellation interpretation polls, if any; `None` by default.
    ///
    /// Interpretation polls it between its stages and periodically inside
    /// them, and once it is requested fails with a [`FormatError`] of kind
    /// [`DiagnosticKind::Cancelled`] instead of returning a partial result.
    /// It does not change what a completed interpretation returns.
    pub fn cancellation(&self) -> Option<&Cancellation> {
        self.cancellation.as_ref()
    }

    /// Sets [`Self::cancellation`].
    #[must_use]
    pub fn with_cancellation(mut self, cancellation: Option<Cancellation>) -> Self {
        self.cancellation = cancellation;
        self
    }
}

impl Default for StructureInterpretOptions {
    fn default() -> Self {
        Self {
            entity_metadata: EntityMetadataPolicy::InferMissing,
            unknown_elements: UnknownElementPolicy::Reject,
            altloc_policy: AltLocPolicy::HighestOccupancy,
            model_selection: ModelSelection::RequireSingle,
            connectivity: ConnectivityOptions::default(),
            cancellation: None,
        }
    }
}

/// Non-fatal scientific interpretation issues retained in the report.
///
/// Connection issues preserve source identity and distinguish unresolved
/// selectors from ambiguous selectors. Neither case creates a topology bond.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum StructureInterpretIssue {
    /// A structural instance has no declared entity type, so its kind was
    /// inferred from its residues under [`EntityMetadataPolicy::InferMissing`].
    EntityTypeInferred {
        /// The structural instance (`label_asym_id`, or the PDB chain).
        asym_id: String,
        /// The inferred kind.
        kind: EntityKind,
    },
    /// mmCIF atom sites state no chain, neither `label_asym_id` nor
    /// `auth_asym_id`, as some writers leave a ligand's. They read in a
    /// blank chain, as PDB records with a blank chain identifier do.
    ChainIdentifierMissing {
        /// The 1-based source lines of the affected atom sites.
        source_lines: Vec<usize>,
    },
    /// A residue without alternate locations names several of its atoms
    /// alike, as converters that name atoms by their element write a ligand.
    /// Each record reads as an atom of its own. A template that names a
    /// repeated atom does not fit, and a connection record that names one
    /// matches several.
    AtomNamesRepeated {
        /// The residue.
        residue: SourceResidueId,
        /// The repeated names, in source order.
        atom_names: Vec<String>,
        /// The 1-based source lines of the records that repeat a name.
        source_lines: Vec<usize>,
    },
    /// Atom records without an element symbol had their elements inferred
    /// from the alignment of their atom names, as PDB convention places them,
    /// because no template of their residue names the atom.
    ElementsInferredFromAtomNames {
        /// The 1-based source lines of the affected records.
        source_lines: Vec<usize>,
    },
    /// Atom records without an element symbol took the element of the atom
    /// of the same name in their residue's template: the caller's, the
    /// bundled, or a force field's.
    ElementsFromTemplates {
        /// The 1-based source lines of the affected records.
        source_lines: Vec<usize>,
    },
    /// Atom records state a charge as a digit without a sign, such as `1`,
    /// which was read as positive.
    UnsignedCharges {
        /// The 1-based source lines of the affected records.
        source_lines: Vec<usize>,
    },
    /// Numbers of one kind read as hexadecimal from this record on, as VMD
    /// writes numbers beyond the decimal range of their columns. See
    /// [`PdbDocument::hexadecimal_numbers`](crate::io::PdbDocument::hexadecimal_numbers).
    HexadecimalNumbers {
        /// The numbers.
        field: NumberField,
        /// The 1-based source line of the first hexadecimal number.
        source_line: usize,
    },
    /// Numbers of one kind go back within a coordinate model: atom serial
    /// numbers decrease, or residue numbers fall back after 9,999, as
    /// writers that wrap numbers too wide for their columns write them.
    /// `CONECT` records naming a repeated serial number match several atoms.
    NumbersRestart {
        /// The numbers.
        field: NumberField,
        /// The 1-based source line of the first record whose number goes
        /// back.
        source_line: usize,
    },
    /// A residue without hydrogens has single bonds between a metal and a
    /// non-metal whose source states no type, such as PDB `CONECT` records,
    /// and no template decides them. Without hydrogens the file cannot tell
    /// covalent from dative bonds, so they were read as covalent. A residue
    /// with hydrogens takes dative bonds to non-metals whose other bonds
    /// already fill their valence.
    MetalBondsUnstated {
        /// The residue.
        residue: SourceResidueId,
        /// The number of such bonds.
        bonds: usize,
    },
    /// Connection records of a non-covalent type, such as the hydrogen bonds
    /// a file lists, were not interpreted as bonds. Each such type is
    /// reported once.
    ConnectionsIgnored {
        /// The source connection type, such as `hydrog`.
        connection_type: String,
        /// The number of records of this type.
        count: usize,
    },
    /// One declared connection partner matched no selected-model atom.
    ConnectionUnresolved {
        /// The source connection ID, if the record has one.
        connection_id: Option<String>,
        /// The source connection type or record name.
        connection_type: String,
        /// Which partner of the record, `1` or `2`.
        partner: u8,
        /// The 1-based source line of the record, if known.
        source_line: Option<usize>,
        /// Why the partner did not resolve.
        reason: ConnectionResolutionReason,
    },
    /// One declared connection partner matched more than one selected-model atom.
    ConnectionAmbiguous {
        /// The source connection ID, if the record has one.
        connection_id: Option<String>,
        /// The source connection type or record name.
        connection_type: String,
        /// Which partner of the record, `1` or `2`.
        partner: u8,
        /// The 1-based source line of the record, if known.
        source_line: Option<usize>,
        /// The number of matching atoms.
        candidates: usize,
        /// Why the partner is ambiguous.
        reason: ConnectionResolutionReason,
    },
    /// A coordinate model other than the selected one was not interpreted.
    CoordinateModelIgnored {
        /// The ignored model's ID.
        model_id: String,
        /// The number of its atom-site rows.
        atom_site_rows: usize,
    },
    /// One atom-site row of an alternative that alternate-location selection
    /// did not keep, or of a hydrogen and a deuterium that share one
    /// exchangeable site: the one with the smaller occupancy, the hydrogen on
    /// a tie.
    AlternateLocationOmitted {
        /// The atom name of the row.
        atom_name: String,
        /// The row's alternate-location label, if any.
        alt_id: Option<String>,
        /// The residue of the row.
        residue: SourceResidueId,
        /// The 1-based source line of the row.
        source_line: usize,
    },
    /// An alternative lacks sites present in another alternative of the same
    /// chemical component. It is excluded rather than completed from other labels.
    /// Where it is kept because no complete one is available, the issue is
    /// [`Self::AlternateLocationAtomsMissing`].
    AlternateLocationIncomplete {
        /// The residue.
        residue: SourceResidueId,
        /// The excluded alternative.
        alternative: String,
        /// Names of the atoms the alternative lacks.
        missing_atoms: Vec<String>,
    },
    /// The alternative kept for a residue lacks sites that other alternatives
    /// of the same chemical component have, as every alternative that meets the
    /// selection does. The residue has the kept alternative's atoms and the
    /// unlabelled ones; the missing atoms are not taken from other labels.
    AlternateLocationAtomsMissing {
        /// The residue.
        residue: SourceResidueId,
        /// The kept alternative.
        alternative: String,
        /// Names of the atoms the residue lacks.
        missing_atoms: Vec<String>,
    },
    /// A ligand, ion, or water all of whose atoms carry one
    /// alternate-location label was left out: it is an alternative as a
    /// whole, and atoms of another alternate location that were kept lie at
    /// its place (see [`AltLocPolicy`]). An override of an
    /// [`AltLocSelection`](super::AltLocSelection) that names the residue
    /// reads it.
    ResidueAlternativeOmitted {
        /// The residue.
        residue: SourceResidueId,
        /// Its component.
        component_id: String,
        /// The label of its atoms.
        alternative: String,
        /// Why it was left out.
        reason: ResidueAlternativeReason,
    },
    /// An atom whose element symbol is `X` was left out, as
    /// [`UnknownElementPolicy::Omit`] asks.
    UnknownElementOmitted {
        /// The atom name of the row.
        atom_name: String,
        /// The residue of the row.
        residue: SourceResidueId,
        /// The 1-based source line of the row.
        source_line: usize,
    },
    /// Alternate-location rows of a residue state no occupancy.
    AlternateLocationOccupancyMissing {
        /// The residue.
        residue: SourceResidueId,
        /// The 1-based source lines of the rows without occupancy.
        source_lines: Vec<usize>,
    },
    /// A source-declared combination cannot represent this residue (for example,
    /// it omits every label or includes overlapping sites). Other declared
    /// combinations can still be considered; the rejected one is never repaired.
    AlternateLocationCombinationRejected {
        /// The residue.
        residue: SourceResidueId,
        /// The rejected source-declared combination.
        alternative: String,
        /// Why it was rejected.
        reason: String,
    },
    /// Equal heuristic scores, resolved by lexical alternative identifier.
    AlternateLocationOccupancyTie {
        /// The residues selected together.
        residues: Vec<SourceResidueId>,
        /// The tied alternatives.
        alternatives: Vec<String>,
    },
    /// Atom pairs within covalent bonding distance that no evidence bonds,
    /// such as close contacts between residues. They are counted, not bonded.
    ConnectivityCandidatesInferred {
        /// The number of atoms in the molecule searched.
        atom_count: usize,
        /// The number of unbonded close pairs found.
        candidate_count: usize,
    },
    /// A residue whose atoms fit no dictionary template, or whose name none
    /// defines, was read with a force-field template of that name, which
    /// names all its heavy atoms: the dictionary template under CHARMM atom
    /// names, with the dictionary's hydrogens and charges, as for
    /// isoleucine's `CD`, else the AMBER or CHARMM template, as AMBER `CYX`
    /// names a cysteine in a disulfide.
    ForceFieldTemplate {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The force field whose template it was read with: `AMBER` or
        /// `CHARMM`.
        force_field: String,
    },
    /// A residue without template or bond table had its bonds inferred from
    /// covalent radii; inferred bonds are single, unless
    /// [`ConnectivityOptions::perceive_bond_orders`] reads their orders.
    ResidueBondsInferred {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The number of inferred bonds.
        bonds: usize,
        /// Onium centres, by atom name, that took no charge because their
        /// bond orders are unknown, with the hydrogens each took to its next
        /// allowed valence. Each may instead carry a charge or a double bond.
        neutral_centres: Vec<(String, u8)>,
    },
    /// A residue that no template or bond table covers took its bonds from
    /// connection records that state no bond orders, such as PDB `CONECT`
    /// records in a group that lists no bond twice, or `LINK` records. Its
    /// bonds are single whatever its chemistry, as for
    /// [`Self::ResidueBondsInferred`]. A PDB ligand with only single bonds
    /// is reported too: `CONECT` records cannot state a single bond.
    ResidueBondOrdersUnstated {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The number of its bonds between heavy atoms without a stated
        /// order.
        bonds: usize,
        /// Onium centres, by atom name, that took no charge because their
        /// bond orders are unknown, with the hydrogens each took to its next
        /// allowed valence. Each may instead carry a charge or a double bond.
        neutral_centres: Vec<(String, u8)>,
    },
    /// The bond orders, formal charges and hydrogen counts of a residue
    /// whose orders nothing states were perceived from its coordinates, as
    /// [`ConnectivityOptions::perceive_bond_orders`] asks. It follows the
    /// residue's [`Self::ResidueBondsInferred`] or
    /// [`Self::ResidueBondOrdersUnstated`]. The result is the most plausible
    /// reading of the geometry, not a statement of the source: without
    /// hydrogens it is as good as the coordinates, and a group takes its
    /// neutral form.
    ResidueBondOrdersPerceived {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The number of its bonds read as double or triple.
        multiple_bonds: usize,
        /// The atoms that took a charge, by atom name, with their formal
        /// charge in e.
        charged_atoms: Vec<(String, i8)>,
        /// The atoms, by atom name, that no bond orders, charge and
        /// hydrogen count give a valence their element allows.
        unresolved_atoms: Vec<String>,
        /// The number of other readings that are nearly as plausible, such
        /// as a tautomer.
        alternatives: usize,
    },
    /// The atoms of a residue, by name and element, fit no template of its
    /// name, and connection records bond each of its heavy atoms. It takes
    /// the bonds and orders they state, as a residue without a template
    /// does, and its template gives it neither bonds nor charges. A residue
    /// whose records leave a heavy atom out fails to read.
    ResidueFitsNoTemplate {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
    },
    /// Connection records state bond orders within a residue that no
    /// protonation variant gives together with the residue's hydrogens. The
    /// stated orders are kept, and its charges follow from them and its
    /// hydrogens. A histidine ring stated as NE2-protonated with a hydrogen
    /// on ND1 reads as zwitterionic.
    StatedOrdersDisagreeWithHydrogens {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
    },
    /// A connection record bonds two atoms of a residue that its template
    /// does not bond. The bond is kept, with the record's order.
    BondNotInTemplate {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The atom names of the two atoms, in record order.
        atoms: [String; 2],
    },
    /// A connection record states an order for a bond within a residue that
    /// its template gives another order. The stated order is kept.
    BondOrderDiffersFromTemplate {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The atom names of the two atoms, in record order.
        atoms: [String; 2],
        /// The stated order.
        order: BondOrder,
        /// The template's order, or `None` for an aromatic or delocalized
        /// template bond.
        template_order: Option<BondOrder>,
    },
    /// A hydrogen that no bond source names (the residue template, the
    /// block's own component bond table, or the source's listed bonds) was
    /// bonded to the nearest heavy atom of its residue.
    HydrogenAttachedByDistance {
        /// The residue.
        residue: SourceResidueId,
        /// The hydrogen's atom name.
        atom_name: String,
        /// The atom name of the heavy atom it was bonded to.
        heavy_atom_name: String,
    },
    /// A hydrogen lies beyond bonding distance of the atom its template
    /// bonds it to, and within bonding distance of another heavy atom of its
    /// residue, as one a writer names after another template atom. That
    /// bond is left out, and the hydrogen is attached as one no bond source
    /// names.
    HydrogenBeyondTemplateBond {
        /// The residue.
        residue: SourceResidueId,
        /// The hydrogen's atom name.
        atom_name: String,
        /// The atom name of the atom its template bonds it to.
        anchor_name: String,
    },
    /// A hydrogen has more than one bond: its name places it on one atom
    /// while a record or its distance bonds it to another, as when a
    /// writer names a new hydrogen after a template atom.
    HydrogenWithSeveralBonds {
        /// The residue.
        residue: SourceResidueId,
        /// The hydrogen's atom name.
        atom_name: String,
        /// Its bonds.
        bonds: usize,
    },
    /// Two cysteines whose `SG` atoms lie within bonding distance, without
    /// hydrogens or a record linking them, were bonded as a disulfide.
    DisulfideInferred {
        /// The two cysteines.
        residues: [SourceResidueId; 2],
    },
    /// Residues adjacent in sequence, or joined by a branched entity's link,
    /// whose linking atoms lie beyond bonding distance are not bonded. Their
    /// polymer linking atoms are reported as [`Self::PolymerLinkMissing`].
    ChainBreak {
        /// The first residue.
        residue: SourceResidueId,
        /// The residue that would be linked to it.
        next: SourceResidueId,
    },
    /// Residues adjacent in sequence whose standard polymer link is not
    /// made, because a connection record bonds one of its linking atoms to
    /// another atom, as a beta-aspartyl isopeptide bonds the next residue's
    /// `N` to `CG`.
    PolymerLinkSkipped {
        /// The first residue.
        residue: SourceResidueId,
        /// The residue that would be linked to it.
        next: SourceResidueId,
    },
    /// Residues adjacent in sequence, one of which lacks an atom their
    /// polymer link joins, such as a residue modelled without its `C`, are
    /// not bonded.
    LinkingAtomMissing {
        /// The first residue.
        residue: SourceResidueId,
        /// The residue that would be linked to it.
        next: SourceResidueId,
    },
    /// A residue that no template gives charges had atoms with more bonds
    /// than a neutral atom allows, or onium centres that a neutral atom
    /// completes only with a hydrogen above its default valence. Each took
    /// the formal charge its bonds imply, as the methylated N7 of
    /// 7-methylguanosine and the sulfur of trimethylsulfonium take +1. A
    /// singly bonded terminal chalcogen or boron neighbor of an onium centre
    /// took -1, as the oxygen of DMSO drawn with a single bond.
    ChargesFromBonds {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The charged atoms, by atom name, with their formal charge in e.
        charged_atoms: Vec<(String, i8)>,
    },
    /// Bonds to other residues give atoms of a residue more bonds than its
    /// template allows. A carbon opens a double or triple bond: a ketone that
    /// a catalytic serine added to reads as the hemiketal. Any other atom
    /// takes the charge its bonds allow: the boron of a boronic acid bound
    /// to a serine takes -1.
    LinksExceedTemplate {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The atoms that take another charge than the template's, by atom
        /// name, with that charge in e.
        charged_atoms: Vec<(String, i8)>,
        /// The bonds of a lower order than the template's, by atom name, the
        /// linking carbon first.
        opened_bonds: Vec<[String; 2]>,
    },
    /// An alkali, alkaline-earth, or p-block metal atom that no template
    /// gives a charge has a valence its element and charge do not allow, as
    /// a tin atom with three bonds or an unbonded neutral sodium atom. It
    /// takes no hydrides; the source likely omits a charge, a bond, or a
    /// hydrogen. Supplying the component as context gives it its charge.
    MetalValenceIncomplete {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The atom's name.
        atom_name: String,
        /// Its valence: bond orders and radical electrons.
        valence: u8,
    },
    /// Non-metal atoms of a residue that no template gives charges bond
    /// metals at a bond valence their element and charge do not allow, but
    /// one they allow when some of those bonds are not counted, as the
    /// phosphorus of a phosphine on palladium or a sulfide bridging three iron
    /// atoms. Those bonds are donor bonds stated as covalent ones. The atoms
    /// keep their charge and take no hydrogens.
    MetalDonors {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The donor atoms, by atom name.
        atom_names: Vec<String>,
    },
    /// The structure's hydrogens differ from the reference template: a
    /// protonation variant was selected, or heteroatom charges were adjusted by
    /// one per added or removed hydrogen. A cationic nitrogen with its
    /// neutral count of hydrogens, as lysine's `NZ` with two, is the neutral
    /// base.
    ProtonationFromHydrogens {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The selected protonation variant, if any.
        variant: Option<String>,
        /// The atoms whose formal charge the hydrogens set to a nonzero
        /// value, by atom name, with that charge in e.
        charged_atoms: Vec<(String, i8)>,
    },
    /// Residues without hydrogens on their heteroatoms took an assumed
    /// protonation. Strong acids take their state at pH 7 in every residue
    /// a dictionary template covers, and in residues with stated bond orders
    /// that take charges from the Chemical Component Dictionary
    /// ([`Self::ChargesFromDictionary`]): carboxylic, phosphoric,
    /// phosphonic, and sulfonic acids and sulfates are deprotonated. An acid
    /// oxygen the template or dictionary charges keeps that charge. Residues of polymer
    /// templates, in a chain or alone, also take the ammonium of a true N
    /// terminus and their least charged variant, as neutral histidine with
    /// its hydrogen on `NE2`. Other ligands keep the template's state
    /// elsewhere, amines included. Reported once per structure.
    ProtonationAssumed {
        /// Component IDs in order, each with its number of residues.
        components: Vec<(String, usize)>,
    },
    /// Heteroatoms of a residue with model hydrogens lack hydrogens that no
    /// charge explains, as an amine, a phenol, a thiol, or a hydroxyl group
    /// without its hydrogens. They keep their template charge and take
    /// hydrogens by valence. Strong acids that lack their hydrogen are
    /// deprotonated instead, and a cationic nitrogen that keeps its neutral
    /// count is the neutral base.
    HydrogensMissing {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The heavy atoms lacking hydrogens, by atom name.
        atoms: Vec<String>,
    },
    /// Hydrogens of a residue whose source occupancy is zero, while its
    /// heavy atoms have occupancy, as placed but unobserved hydrogens. They
    /// are not read, so they decide no protonation.
    ZeroOccupancyHydrogens {
        /// The residue.
        residue: SourceResidueId,
        /// The hydrogens, by atom name.
        atoms: Vec<String>,
    },
    /// Template heteroatoms that coordinate a metal in another residue, as
    /// zinc-bound cysteine does, have one hydrogen fewer than the template:
    /// a thiolate, a carboxylate, or an imidazole nitrogen without its
    /// hydrogen. Alcohols and water keep their hydrogens.
    HydrogenReplacedByCoordination {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The coordinating atoms, by atom name.
        atoms: Vec<String>,
    },
    /// An atom's stated formal charge differs from the one its template and
    /// hydrogens give, and some hydrogen count holds it, so it is kept with
    /// that count. In a residue without hydrogens the charge sets the count,
    /// as a neutral aspartate `OD2` takes one.
    StatedChargeKept {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The atom name.
        atom_name: String,
        /// The stated charge in e.
        stated: i8,
        /// The charge the template and hydrogens give, in e.
        derived: i8,
    },
    /// An atom's stated formal charge needs fewer hydrogens than none, or
    /// fewer than the model gives it, as -2 on a hydroxyl oxygen does, so
    /// the charge its template and hydrogens give replaces it.
    StatedChargeRejected {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The atom name.
        atom_name: String,
        /// The stated charge in e.
        stated: i8,
        /// The charge kept, in e.
        kept: i8,
    },
    /// Stated charges give another resonance form of their groups than the
    /// template, as `OD1` -1 of an aspartate or `NH1` +1 of an arginine
    /// do. The double bonds move to that form, and the charges are kept.
    StatedChargeResonance {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The atoms whose charge the form moves, by atom name, with their
        /// formal charge in e.
        charged_atoms: Vec<(String, i8)>,
    },
    /// A polymer residue's linking atom, a peptide's `N` or `C` or a
    /// nucleotide's `P` or `O3'`, has no bond to its neighbour in the
    /// chain: the model lacks that residue or places it beyond bonding
    /// distance. Readers report a residue the chain's sequence lists but
    /// the model lacks as [`Self::PolymerNeighbourUnmodelled`]. The atom
    /// keeps the hydrogens it has when bonded, so an `N` after a gap is an
    /// amide with one hydrogen, not an ammonium.
    PolymerLinkMissing {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The linking atom's name.
        atom_name: String,
    },
    /// A polymer residue's linking atom has no neighbour in the chain to
    /// bond to: the chain's sequence lists that residue, but the model has
    /// no atoms for it, as for an expression tag or a disordered loop. The
    /// atom keeps the hydrogens it has when bonded, as for
    /// [`Self::PolymerLinkMissing`].
    PolymerNeighbourUnmodelled {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The linking atom's name.
        atom_name: String,
    },
    /// A PDB chain's `SEQRES` sequence does not place its modelled
    /// residues, even where some differ from it, as in a mutant. The
    /// residues keep their record order, and the sequence says nothing of
    /// their gaps.
    SequenceNotPlaced {
        /// The chain identifier.
        chain_id: String,
    },
    /// A residue's template states no charge for some atoms, as the
    /// dictionary does for the iron of heme and of iron-sulfur clusters.
    /// They are read as neutral.
    TemplateChargeUnknown {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The atoms without a template charge, by atom name.
        atoms: Vec<String>,
    },
    /// A residue of one atom, or one holding a metal, has no template, and
    /// neither the source nor its component tables state its charges. Its
    /// atoms are read as neutral and take hydrogens by valence.
    TemplateMissing {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
    },
    /// A residue of a component without a template took the formal charges
    /// that the complete Chemical Component Dictionary states for its atoms
    /// ([`DictionaryCharges`](crate::components::DictionaryCharges)), where
    /// neither the source nor a bonded hydrogen states one. A charge that
    /// the atom's bonds cannot hold, as -1 on a chloride bonded to a metal,
    /// does not apply: the atom's charge follows from its bonds.
    ChargesFromDictionary {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The charged atoms, by atom name, with their formal charge in e.
        charged_atoms: Vec<(String, i8)>,
        /// The atoms whose bonds cannot hold their dictionary charge, by
        /// atom name, with that charge in e.
        unheld: Vec<(String, i8)>,
    },
    /// A residue of a component without a template has atoms that the
    /// Chemical Component Dictionary's entry of that component does not name
    /// with their element, so it takes nothing from that entry: not the
    /// charges bundled with the crate, nor the template of the caller's
    /// [component dictionary](ConnectivityOptions::dictionary).
    DictionaryAtomsUnmatched {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The atoms the entry does not name, by atom name.
        atoms: Vec<String>,
    },
    /// The template the caller's
    /// [component dictionary](ConnectivityOptions::dictionary) has for a
    /// residue leaves some of its atoms no room for the hydrogens the model
    /// gives them, as another tautomer has, so the residue is read without
    /// it.
    DictionaryHydrogensUnmatched {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The atoms with too many hydrogens, by atom name.
        atoms: Vec<String>,
    },
    /// Heavy atoms of a residue's template that the residue lacks, other
    /// than atoms that leave when it links. Their bonded atoms take
    /// hydrogens by valence in their place.
    AtomsMissing {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The missing atoms, by atom name.
        atoms: Vec<String>,
    },
    /// A terminal atom that leaves when the residue links, such as a
    /// carboxyl `OXT` or a phosphate `OP3`, is missing although nothing
    /// links in its place and the chain ends there. Its bonded atom takes no
    /// hydrogen for it, so a carboxyl terminus without `OXT` does not become
    /// an aldehyde.
    TerminalAtomMissing {
        /// The residue.
        residue: SourceResidueId,
        /// Its component ID.
        component_id: String,
        /// The missing atom's name.
        atom_name: String,
        /// The name of the atom it bonds to in the template.
        anchor: String,
    },
    /// The resolved atoms of one residue lie in more than one molecule, for
    /// example because a bridging atom is missing from the structure.
    ResidueFragmented {
        /// The residue.
        residue: SourceResidueId,
        /// The number of molecules its atoms lie in.
        fragments: usize,
    },
    /// The source states unit-cell parameters (mmCIF `_cell`, PDB `CRYST1`)
    /// that are not the structure's periodic cell, so the structure has none.
    CellOmitted {
        /// Why the cell was omitted.
        reason: CellOmissionReason,
        /// The source location of the cell parameters.
        location: SourceLocation,
    },
    /// What reading the source's crystal symmetry found: its space group,
    /// symmetry operations and fractionalization, and links to symmetry
    /// mates.
    Crystal(CrystalIssue),
    /// The source states a biological assembly that cannot be read, so the
    /// provenance does not list it.
    AssemblyOmitted {
        /// The assembly's identifier, or `None` when the source gives none.
        assembly: Option<String>,
        /// Why the assembly was omitted.
        reason: AssemblyOmissionReason,
        /// The 1-based line of the assembly's first record, when known.
        line: Option<usize>,
    },
}

impl fmt::Display for StructureInterpretIssue {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EntityTypeInferred { asym_id, kind } => write!(
                formatter,
                "Chain {asym_id:?} has no entity type. Its residues give it type \"{kind}\"."
            ),
            Self::ChainIdentifierMissing { source_lines } => match source_lines.as_slice() {
                [line] => write!(
                    formatter,
                    "The atom site at line {line} has no chain identifier. It reads in a blank \
                     chain."
                ),
                lines => write!(
                    formatter,
                    "{}{} have no chain identifier. They read in a blank chain.",
                    counted(lines.len(), "atom site", "atom sites"),
                    FirstLine(lines),
                ),
            },
            Self::AtomNamesRepeated {
                residue,
                atom_names,
                source_lines,
            } => write!(
                formatter,
                "{} repeats atom {} {}{}. Each record reads as an atom of its own.",
                Capitalized(residue),
                if atom_names.len() == 1 { "name" } else { "names" },
                listed(&Quoted::all(atom_names)),
                FirstLine(source_lines),
            ),
            Self::ElementsInferredFromAtomNames { source_lines } => match source_lines.as_slice()
            {
                [line] => write!(
                    formatter,
                    "The atom record at line {line} has no element symbol. Its element comes \
                     from its atom name."
                ),
                lines => write!(
                    formatter,
                    "{}{} have no element symbol. Their elements come from their atom names.",
                    counted(lines.len(), "atom record", "atom records"),
                    FirstLine(lines),
                ),
            },
            Self::ElementsFromTemplates { source_lines } => match source_lines.as_slice() {
                [line] => write!(
                    formatter,
                    "The atom record at line {line} has no element symbol. Its element comes \
                     from its residue's template."
                ),
                lines => write!(
                    formatter,
                    "{}{} have no element symbol. Their elements come from their residues' \
                     templates.",
                    counted(lines.len(), "atom record", "atom records"),
                    FirstLine(lines),
                ),
            },
            Self::UnsignedCharges { source_lines } => match source_lines.as_slice() {
                [line] => write!(
                    formatter,
                    "The charge at line {line} has no sign. It is read as positive."
                ),
                lines => write!(
                    formatter,
                    "{}{} have no sign. They are read as positive.",
                    counted(lines.len(), "charge", "charges"),
                    FirstLine(lines),
                ),
            },
            Self::HexadecimalNumbers { field, source_line } => write!(
                formatter,
                "{} from line {source_line} are hexadecimal.",
                Capitalized(field)
            ),
            Self::MetalBondsUnstated { residue, bonds } => write!(
                formatter,
                "{} has {} whose source does not say if covalent or dative. {} read as \
                 covalent.",
                Capitalized(residue),
                counted(*bonds, "metal bond", "metal bonds"),
                if *bonds == 1 { "It is" } else { "They are" }
            ),
            Self::NumbersRestart { field, source_line } => write!(
                formatter,
                "{} restart at line {source_line}.",
                Capitalized(field)
            ),
            Self::ConnectionsIgnored {
                connection_type,
                count,
            } => {
                let (records, verb) = if *count == 1 {
                    ("connection record", "is not read as a bond")
                } else {
                    ("connection records", "are not read as bonds")
                };
                write!(
                    formatter,
                    "{} {records} of type {connection_type:?} {verb}.",
                    Count(*count)
                )
            }
            Self::ConnectionUnresolved {
                connection_id,
                connection_type,
                partner,
                source_line,
                reason,
            } => write!(
                formatter,
                "Partner {partner} of {} is not found. {reason}",
                Connection {
                    id: connection_id.as_deref(),
                    kind: connection_type,
                    line: *source_line,
                }
            ),
            Self::ConnectionAmbiguous {
                connection_id,
                connection_type,
                partner,
                source_line,
                candidates,
                reason,
            } => {
                write!(
                    formatter,
                    "Partner {partner} of {} matches {} atoms, not one.",
                    Connection {
                        id: connection_id.as_deref(),
                        kind: connection_type,
                        line: *source_line,
                    },
                    Count(*candidates)
                )?;
                if *reason != ConnectionResolutionReason::MultipleMatchingAtoms {
                    write!(formatter, " {reason}")?;
                }
                Ok(())
            }
            Self::CoordinateModelIgnored {
                model_id,
                atom_site_rows,
            } => write!(
                formatter,
                "Coordinate model {model_id:?} with {} is not read.",
                counted(*atom_site_rows, "atom site", "atom sites")
            ),
            Self::AlternateLocationOmitted {
                atom_name,
                alt_id,
                residue,
                source_line,
            } => {
                match alt_id {
                    Some(alt_id) => write!(
                        formatter,
                        "Alternate location {alt_id:?} of atom {atom_name:?}"
                    )?,
                    None => write!(
                        formatter,
                        "Atom {atom_name:?} without an alternate location"
                    )?,
                }
                write!(
                    formatter,
                    " at line {source_line} is not read. The atom is in {residue}."
                )
            }
            Self::AlternateLocationIncomplete {
                residue,
                alternative,
                missing_atoms,
            } => write!(
                formatter,
                "Alternate location {alternative:?} of {residue} lacks {} {}. It is not read.",
                if missing_atoms.len() == 1 {
                    "atom"
                } else {
                    "atoms"
                },
                listed(&Quoted::all(missing_atoms))
            ),
            Self::AlternateLocationAtomsMissing {
                residue,
                alternative,
                missing_atoms,
            } => write!(
                formatter,
                "{} is read at alternate location {alternative:?} without {} {}.",
                Capitalized(residue),
                if missing_atoms.len() == 1 {
                    "atom"
                } else {
                    "atoms"
                },
                listed(&Quoted::all(missing_atoms))
            ),
            Self::ResidueAlternativeOmitted {
                residue,
                component_id,
                alternative,
                reason:
                    ResidueAlternativeReason::PlaceTaken {
                        residue: kept,
                        component_id: kept_component,
                        alternative: kept_alternative,
                    },
            } => write!(
                formatter,
                "{} (component {component_id:?}) has only alternate location {alternative:?} and \
                 is not read. Alternate location {kept_alternative:?} of {kept} (component \
                 {kept_component:?}) is kept at its place.",
                Capitalized(residue),
            ),
            Self::UnknownElementOmitted {
                atom_name,
                residue,
                source_line,
            } => write!(
                formatter,
                "Atom {atom_name:?} at line {source_line} has an unknown element and is not \
                 read. The atom is in {residue}."
            ),
            Self::AlternateLocationOccupancyMissing {
                residue,
                source_lines,
            } => write!(
                formatter,
                "{} has {} without occupancy{}.",
                Capitalized(residue),
                counted(
                    source_lines.len(),
                    "alternate-location atom site",
                    "alternate-location atom sites"
                ),
                FirstLine(source_lines),
            ),
            Self::AlternateLocationCombinationRejected {
                residue,
                alternative,
                reason,
            } => write!(
                formatter,
                "The alternate-location combination {alternative:?} of {residue} is not read. {reason}"
            ),
            Self::AlternateLocationOccupancyTie {
                residues,
                alternatives,
            } => write!(
                formatter,
                "Alternate locations {} of {} have equal occupancy. The first by label is kept.",
                listed(&Quoted::all(alternatives)),
                listed(residues)
            ),
            Self::ConnectivityCandidatesInferred {
                atom_count,
                candidate_count,
            } => write!(
                formatter,
                "A molecule of {} has {} within bonding distance.",
                counted(*atom_count, "atom", "atoms"),
                counted(
                    *candidate_count,
                    "unbonded atom pair",
                    "unbonded atom pairs"
                )
            ),
            Self::ForceFieldTemplate {
                residue,
                component_id,
                force_field,
            } => write!(
                formatter,
                "{} (component {component_id:?}) fits no dictionary template. It is read with \
                 the {force_field} template of that name.",
                Capitalized(residue)
            ),
            Self::ResidueBondsInferred {
                residue,
                component_id,
                bonds,
                neutral_centres,
            } => {
                write!(
                    formatter,
                    "{} (component {component_id:?}) has no template or bond table. Its bonds \
                     come from atom distances: {}.",
                    Capitalized(residue),
                    counted(*bonds, "single bond", "single bonds")
                )?;
                write_neutral_centres(formatter, neutral_centres)
            }
            Self::ResidueBondOrdersUnstated {
                residue,
                component_id,
                bonds,
                neutral_centres,
            } => {
                write!(
                    formatter,
                    "{} (component {component_id:?}) is bonded by records that state no orders, \
                     and no template gives them. Its {} between heavy atoms {} read as single.",
                    Capitalized(residue),
                    counted(*bonds, "bond", "bonds"),
                    if *bonds == 1 { "is" } else { "are" }
                )?;
                write_neutral_centres(formatter, neutral_centres)
            }
            Self::ResidueBondOrdersPerceived {
                residue,
                component_id,
                multiple_bonds,
                charged_atoms,
                unresolved_atoms,
                alternatives,
            } => {
                write!(
                    formatter,
                    "{} (component {component_id:?}) takes its bond orders from its \
                     coordinates: {}",
                    Capitalized(residue),
                    counted(*multiple_bonds, "multiple bond", "multiple bonds")
                )?;
                if !charged_atoms.is_empty() {
                    write!(
                        formatter,
                        ", charged {}",
                        listed(&Charged::all(charged_atoms))
                    )?;
                }
                formatter.write_str(".")?;
                if !unresolved_atoms.is_empty() {
                    let quoted = unresolved_atoms
                        .iter()
                        .map(|name| format!("{name:?}"))
                        .collect::<Vec<_>>();
                    write!(
                        formatter,
                        " {} {} no valence.",
                        listed(&quoted),
                        if quoted.len() == 1 { "has" } else { "have" }
                    )?;
                }
                if *alternatives > 0 {
                    write!(
                        formatter,
                        " {} nearly as plausible.",
                        counted(
                            *alternatives,
                            "other reading is",
                            "other readings are"
                        )
                    )?;
                }
                Ok(())
            }
            Self::ResidueFitsNoTemplate {
                residue,
                component_id,
            } => write!(
                formatter,
                "{} (component {component_id:?}) fits no template of its name. Its bonds are \
                 read from its connection records.",
                Capitalized(residue)
            ),
            Self::StatedOrdersDisagreeWithHydrogens {
                residue,
                component_id,
            } => write!(
                formatter,
                "{} (component {component_id:?}) has stated bond orders that disagree with its \
                 hydrogens. Its charges are derived from the stated orders and the hydrogens.",
                Capitalized(residue)
            ),
            Self::BondNotInTemplate {
                residue,
                component_id,
                atoms: [left, right],
            } => write!(
                formatter,
                "A connection record bonds atoms {left:?} and {right:?} of {residue} (component \
                 {component_id:?}). Its template does not bond them."
            ),
            Self::BondOrderDiffersFromTemplate {
                residue,
                component_id,
                atoms: [left, right],
                order,
                template_order,
            } => {
                write!(
                    formatter,
                    "A connection record states a {order} bond between atoms {left:?} and \
                     {right:?} of {residue} (component {component_id:?}). Its template has "
                )?;
                match template_order {
                    Some(order) => write!(formatter, "a {order} bond."),
                    None => formatter.write_str("an aromatic bond."),
                }
            }
            Self::HydrogenAttachedByDistance {
                residue,
                atom_name,
                heavy_atom_name,
            } => write!(
                formatter,
                "Hydrogen {atom_name:?} of {residue} has no stated bond. It is bonded to \
                 {heavy_atom_name:?}, the nearest heavy atom."
            ),
            Self::HydrogenBeyondTemplateBond {
                residue,
                atom_name,
                anchor_name,
            } => write!(
                formatter,
                "Hydrogen {atom_name:?} of {residue} lies beyond bonding distance of \
                 {anchor_name:?}. The bond between them is left out."
            ),
            Self::HydrogenWithSeveralBonds {
                residue,
                atom_name,
                bonds,
            } => write!(
                formatter,
                "Hydrogen {atom_name:?} of {residue} has {bonds} bonds."
            ),
            Self::DisulfideInferred {
                residues: [left, right],
            } => write!(
                formatter,
                "{} and {right} have no stated disulfide. Their SG atoms are within bonding \
                 distance, so they are bonded.",
                Capitalized(left)
            ),
            Self::ChainBreak { residue, next } => write!(
                formatter,
                "{} and {next} are not bonded. Their linking atoms are too far apart.",
                Capitalized(residue)
            ),
            Self::PolymerLinkSkipped { residue, next } => write!(
                formatter,
                "{} and {next} have no standard polymer link. A connection record bonds one of \
                 their linking atoms to another atom.",
                Capitalized(residue)
            ),
            Self::LinkingAtomMissing { residue, next } => write!(
                formatter,
                "{} and {next} are not bonded. One of their linking atoms is missing.",
                Capitalized(residue)
            ),
            Self::PolymerLinkMissing {
                residue,
                component_id,
                atom_name,
            } => write!(
                formatter,
                "Atom {atom_name:?} of {residue} (component {component_id:?}) has no bond to \
                 its neighbour in the chain, which the model lacks or places too far away. It \
                 keeps the hydrogens it has when bonded."
            ),
            Self::PolymerNeighbourUnmodelled {
                residue,
                component_id,
                atom_name,
            } => write!(
                formatter,
                "Atom {atom_name:?} of {residue} (component {component_id:?}) has no bond to \
                 its neighbour in the chain, which the sequence lists but the model lacks. It \
                 keeps the hydrogens it has when bonded."
            ),
            Self::SequenceNotPlaced { chain_id } => write!(
                formatter,
                "The SEQRES sequence of chain {chain_id:?} does not fit its modelled residues. \
                 They keep their record order."
            ),
            Self::StatedChargeResonance {
                residue,
                component_id,
                charged_atoms,
            } => write!(
                formatter,
                "The stated {} of {residue} (component {component_id:?}) give another \
                 resonance form than the template. The double bonds move to it.",
                if charged_atoms.len() == 1 {
                    format!("charge of {}", listed(&Charged::all(charged_atoms)))
                } else {
                    format!("charges of {}", listed(&Charged::all(charged_atoms)))
                }
            ),
            Self::LinksExceedTemplate {
                residue,
                component_id,
                charged_atoms,
                opened_bonds,
            } => {
                write!(
                    formatter,
                    "Bonds to other residues give {residue} (component {component_id:?}) more \
                     bonds than its template allows."
                )?;
                if !charged_atoms.is_empty() {
                    let (atoms, verb) = if charged_atoms.len() == 1 {
                        ("Atom", "takes that charge")
                    } else {
                        ("Atoms", "take those charges")
                    };
                    let charged = listed(&Charged::all(charged_atoms));
                    write!(formatter, " {atoms} {charged} {verb}.")?;
                }
                for [carbon, end] in opened_bonds {
                    write!(
                        formatter,
                        " The multiple bond from {carbon:?} to {end:?} loses one order."
                    )?;
                }
                Ok(())
            }
            Self::ChargesFromBonds {
                residue,
                component_id,
                charged_atoms,
            } => {
                let (atoms, verb) = if charged_atoms.len() == 1 {
                    ("Atom", "takes charges from its bonds")
                } else {
                    ("Atoms", "take charges from their bonds")
                };
                write!(
                    formatter,
                    "{} (component {component_id:?}) has no template charges. {atoms} {} {verb}.",
                    Capitalized(residue),
                    listed(&Charged::all(charged_atoms))
                )
            }
            Self::MetalValenceIncomplete {
                residue,
                component_id,
                atom_name,
                valence,
            } => write!(
                formatter,
                "Atom {atom_name:?} of {residue} (component {component_id:?}) is a metal atom \
                 with valence {valence}, which its element does not allow. It takes no hydrogens."
            ),
            Self::MetalDonors {
                residue,
                component_id,
                atom_names,
            } => {
                let (atoms, verb) = if atom_names.len() == 1 {
                    ("Atom", "bonds metals as a donor and takes")
                } else {
                    ("Atoms", "bond metals as donors and take")
                };
                write!(
                    formatter,
                    "{} (component {component_id:?}) has no template charges. {atoms} {} {verb} \
                     no hydrogens.",
                    Capitalized(residue),
                    listed(&Quoted::all(atom_names))
                )
            }
            Self::ProtonationFromHydrogens {
                residue,
                component_id,
                variant,
                charged_atoms,
            } => {
                write!(
                    formatter,
                    "The hydrogens of {residue} (component {component_id:?}) differ from its \
                     template."
                )?;
                if let Some(variant) = variant {
                    write!(formatter, " It is read as variant {variant:?}.")?;
                }
                if !charged_atoms.is_empty() {
                    let (atoms, verb) = if charged_atoms.len() == 1 {
                        ("Atom", "takes its charge")
                    } else {
                        ("Atoms", "take their charges")
                    };
                    write!(
                        formatter,
                        " {atoms} {} {verb} from the hydrogens.",
                        listed(&Charged::all(charged_atoms))
                    )?;
                }
                Ok(())
            }
            Self::ProtonationAssumed { components } => {
                let residues = components.iter().map(|(_, count)| count).sum::<usize>();
                let (have, take) = if residues == 1 {
                    ("has", "It takes its")
                } else {
                    ("have", "They take their")
                };
                let counts = components
                    .iter()
                    .map(|(component, count)| format!("{component:?} ({count})"))
                    .collect::<Vec<_>>();
                write!(
                    formatter,
                    "{} {have} no hydrogens on heteroatoms. {take} assumed protonation: \
                     {}. Acid groups take their state at pH 7, and residues of polymer \
                     templates their usual one. Other ligands take nothing else.",
                    counted(residues, "residue", "residues"),
                    listed(&counts)
                )
            }
            Self::HydrogensMissing {
                residue,
                component_id,
                atoms,
            } => {
                let (noun, pronoun) = if atoms.len() == 1 {
                    ("atom", "It takes")
                } else {
                    ("atoms", "They take")
                };
                write!(
                    formatter,
                    "{} (component {component_id:?}) lacks hydrogens on {noun} {}. {pronoun} \
                     hydrogens by valence.",
                    Capitalized(residue),
                    listed(&Quoted::all(atoms))
                )
            }
            Self::ZeroOccupancyHydrogens { residue, atoms } => {
                let (noun, verb) = if atoms.len() == 1 {
                    ("Hydrogen", "has zero occupancy. It is")
                } else {
                    ("Hydrogens", "have zero occupancy. They are")
                };
                write!(
                    formatter,
                    "{noun} {} of {residue} {verb} not read.",
                    listed(&Quoted::all(atoms))
                )
            }
            Self::HydrogenReplacedByCoordination {
                residue,
                component_id,
                atoms,
            } => {
                let (noun, verb) = if atoms.len() == 1 {
                    ("Atom", "coordinates a metal in place of a hydrogen")
                } else {
                    ("Atoms", "coordinate metals in place of hydrogens")
                };
                write!(
                    formatter,
                    "{noun} {} of {residue} (component {component_id:?}) {verb}.",
                    listed(&Quoted::all(atoms))
                )
            }
            Self::StatedChargeKept {
                residue,
                component_id,
                atom_name,
                stated,
                derived,
            } => write!(
                formatter,
                "Atom {atom_name:?} of {residue} (component {component_id:?}) states charge \
                 {}. Its template and hydrogens give {}. The stated charge is kept.",
                Signed(*stated),
                Signed(*derived)
            ),
            Self::StatedChargeRejected {
                residue,
                component_id,
                atom_name,
                stated,
                kept,
            } => write!(
                formatter,
                "Atom {atom_name:?} of {residue} (component {component_id:?}) states charge \
                 {}, which no hydrogen count it can have holds. It takes charge {} from its \
                 template and hydrogens.",
                Signed(*stated),
                Signed(*kept)
            ),
            Self::TemplateChargeUnknown {
                residue,
                component_id,
                atoms,
            } => {
                let (noun, pronoun) = if atoms.len() == 1 {
                    ("atom", "It is")
                } else {
                    ("atoms", "They are")
                };
                write!(
                    formatter,
                    "The template of {residue} (component {component_id:?}) states no charge \
                     for {noun} {}. {pronoun} read as neutral.",
                    listed(&Quoted::all(atoms))
                )
            }
            Self::TemplateMissing {
                residue,
                component_id,
            } => write!(
                formatter,
                "{} (component {component_id:?}) has no template, and the source states no \
                 charges for it. Its atoms are read as neutral.",
                Capitalized(residue)
            ),
            Self::ChargesFromDictionary {
                residue,
                component_id,
                charged_atoms,
                unheld,
            } => {
                write!(
                    formatter,
                    "{} (component {component_id:?}) has no template.",
                    Capitalized(residue)
                )?;
                if !charged_atoms.is_empty() {
                    let (atoms, verb) = if charged_atoms.len() == 1 {
                        ("Atom", "takes its charge")
                    } else {
                        ("Atoms", "take their charges")
                    };
                    write!(
                        formatter,
                        " {atoms} {} {verb} from the Chemical Component Dictionary.",
                        listed(&Charged::all(charged_atoms))
                    )?;
                }
                if !unheld.is_empty() {
                    let (atoms, verb) = if unheld.len() == 1 {
                        ("Atom", "keeps the charge of its bonds")
                    } else {
                        ("Atoms", "keep the charges of their bonds")
                    };
                    write!(
                        formatter,
                        " {atoms} {} {verb}, which cannot hold the dictionary's.",
                        listed(&Charged::all(unheld))
                    )?;
                }
                Ok(())
            }
            Self::DictionaryAtomsUnmatched {
                residue,
                component_id,
                atoms,
            } => write!(
                formatter,
                "The Chemical Component Dictionary entry of component {component_id:?} does not \
                 name {} {} of {residue}. The residue takes nothing from it.",
                if atoms.len() == 1 { "atom" } else { "atoms" },
                listed(&Quoted::all(atoms))
            ),
            Self::DictionaryHydrogensUnmatched {
                residue,
                component_id,
                atoms,
            } => write!(
                formatter,
                "The Chemical Component Dictionary entry of component {component_id:?} has no \
                 room for the hydrogens of {} {} of {residue}. The residue is read without it.",
                if atoms.len() == 1 { "atom" } else { "atoms" },
                listed(&Quoted::all(atoms))
            ),
            Self::AtomsMissing {
                residue,
                component_id,
                atoms,
            } => write!(
                formatter,
                "{} (component {component_id:?}) lacks template {} {}. Hydrogens take their \
                 place.",
                Capitalized(residue),
                if atoms.len() == 1 { "atom" } else { "atoms" },
                listed(&Quoted::all(atoms))
            ),
            Self::TerminalAtomMissing {
                residue,
                component_id,
                atom_name,
                anchor,
            } => write!(
                formatter,
                "{} (component {component_id:?}) lacks terminal atom {atom_name:?}. Atom \
                 {anchor:?} takes no hydrogen in its place.",
                Capitalized(residue)
            ),
            Self::ResidueFragmented { residue, fragments } => write!(
                formatter,
                "The atoms of {residue} lie in {}.",
                counted(*fragments, "molecule", "molecules")
            ),
            Self::CellOmitted { reason, location } => {
                write!(
                    formatter,
                    "The unit cell at {location} is not the structure's periodic cell. {reason}"
                )
            }
            Self::Crystal(issue) => issue.fmt(formatter),
            Self::AssemblyOmitted {
                assembly,
                reason,
                line,
            } => {
                match assembly {
                    Some(id) => write!(formatter, "Assembly {id:?}")?,
                    None => formatter.write_str("An assembly")?,
                }
                if let Some(line) = line {
                    write!(formatter, " at line {line}")?;
                }
                write!(formatter, " is not read. {reason}")
            }
        }
    }
}

/// A connection record as a noun phrase, such as `connection "covale1" of
/// type "covale" at line 40`.
pub(super) struct Connection<'a> {
    pub(super) id: Option<&'a str>,
    pub(super) kind: &'a str,
    pub(super) line: Option<usize>,
}

impl fmt::Display for Connection<'_> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.id {
            Some(id) => write!(formatter, "connection {id:?} of type {:?}", self.kind)?,
            None => write!(formatter, "a connection of type {:?}", self.kind)?,
        }
        if let Some(line) = self.line {
            write!(formatter, " at line {line}")?;
        }
        Ok(())
    }
}

/// Where several source lines start, such as ` from line 12`, or the one
/// line, ` at line 12`.
struct FirstLine<'a>(&'a [usize]);

impl fmt::Display for FirstLine<'_> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.0 {
            [] => Ok(()),
            [line] => write!(formatter, " at line {line}"),
            [first, ..] => write!(formatter, " from line {first}"),
        }
    }
}

/// Appends the onium centres that took no charge, and their hydrogens, to an
/// issue about unknown bond orders.
fn write_neutral_centres(
    formatter: &mut fmt::Formatter<'_>,
    centres: &[(String, u8)],
) -> fmt::Result {
    if centres.is_empty() {
        return Ok(());
    }
    let atoms = centres
        .iter()
        .map(|(name, count)| {
            format!(
                "{name:?} took {}",
                counted(usize::from(*count), "hydrogen", "hydrogens")
            )
        })
        .collect::<Vec<_>>();
    let noun = if centres.len() == 1 { "Atom" } else { "Atoms" };
    write!(
        formatter,
        " Its onium centres took no charge. {noun} {}.",
        listed(&atoms)
    )
}

/// Text from the input in double quotes.
struct Quoted<'a>(&'a str);

impl<'a> Quoted<'a> {
    fn all(texts: &'a [String]) -> Vec<Self> {
        texts.iter().map(|text| Self(text)).collect()
    }
}

impl fmt::Display for Quoted<'_> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{:?}", self.0)
    }
}

/// An atom name with its formal charge, such as `"N7" (+1)`.
struct Charged<'a>(&'a str, i8);

impl<'a> Charged<'a> {
    fn all(atoms: &'a [(String, i8)]) -> Vec<Self> {
        atoms
            .iter()
            .map(|(name, charge)| Self(name, *charge))
            .collect()
    }
}

impl fmt::Display for Charged<'_> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.1 {
            0 => write!(formatter, "{:?} (0)", self.0),
            charge => write!(formatter, "{:?} ({charge:+})", self.0),
        }
    }
}

/// A kind of number that PDB coordinate records state in fixed columns.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum NumberField {
    /// Atom serial numbers, columns 7-11.
    AtomSerial,
    /// Residue sequence numbers, columns 23-26.
    ResidueNumber,
}

/// Writes the numbers as a plural noun phrase, such as `atom serial
/// numbers`.
impl fmt::Display for NumberField {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::AtomSerial => "atom serial numbers",
            Self::ResidueNumber => "residue numbers",
        })
    }
}

/// Why stated unit-cell parameters are not a structure's periodic cell.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CellOmissionReason {
    /// Some of the six lengths and angles are missing or unknown.
    Incomplete,
    /// The coordinates are the asymmetric unit of this space group, whose
    /// translates alone are not the crystal.
    SpaceGroup {
        /// The space-group symbol as stated.
        name: String,
    },
    /// The coordinates are the asymmetric unit under the symmetry
    /// operations the source lists, without a space-group name or beside
    /// the name `P 1`.
    SymmetryOperations {
        /// The number of operations listed.
        operations: usize,
    },
    /// PDB's 1 Å cube, recorded for structures without a crystal lattice
    /// such as NMR and EM models.
    Placeholder,
}

/// Writes the reason as a sentence, such as `Some cell lengths and angles
/// are missing.`
impl fmt::Display for CellOmissionReason {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Incomplete => formatter.write_str("Some cell lengths and angles are missing."),
            Self::SpaceGroup { name } => write!(
                formatter,
                "The coordinates are the asymmetric unit of space group {name:?}."
            ),
            Self::SymmetryOperations { operations } => write!(
                formatter,
                "The coordinates are the asymmetric unit under the {operations} listed symmetry \
                 operations."
            ),
            Self::Placeholder => formatter.write_str("The cell is the 1 Å placeholder cube."),
        }
    }
}

/// Why a stated biological assembly is not listed.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum AssemblyOmissionReason {
    /// The assembly has no identifier.
    Unidentified,
    /// It states no chains, or chains without operators.
    NoGenerators,
    /// An operator expression cannot be read, or names more than 100,000
    /// operations.
    Expression {
        /// The expression as stated.
        expression: String,
    },
    /// An expression names an operator the source does not state.
    UnknownOperator {
        /// The operator's identifier.
        operator: String,
    },
    /// An operator's matrix or vector is incomplete or not numbers.
    UnreadableOperator {
        /// The operator's identifier.
        operator: String,
    },
    /// An operator's matrix is not a rotation, as a mirror or a scaling is
    /// not.
    NotRotation {
        /// The operator's identifier.
        operator: String,
    },
    /// With it, the source's assemblies would use their operators more
    /// than 100,000 times, counting each operator of a product.
    TooManyOperations,
}

/// Writes the reason as a sentence, such as `Operator "61" is not stated.`
impl fmt::Display for AssemblyOmissionReason {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unidentified => formatter.write_str("It has no identifier."),
            Self::NoGenerators => formatter.write_str("Its chains or operators are not stated."),
            Self::Expression { expression } => {
                write!(
                    formatter,
                    "Operator expression {expression:?} cannot be read."
                )
            }
            Self::UnknownOperator { operator } => {
                write!(formatter, "Operator {operator:?} is not stated.")
            }
            Self::UnreadableOperator { operator } => write!(
                formatter,
                "Operator {operator:?} has missing or unreadable numbers."
            ),
            Self::NotRotation { operator } => {
                write!(formatter, "Operator {operator:?} is not a rotation.")
            }
            Self::TooManyOperations => formatter.write_str(
                "With it, the file's assemblies would apply more than 100,000 operators.",
            ),
        }
    }
}

/// The evidence a bond was resolved from.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BondEvidence {
    /// A `_chem_comp_bond` row of the interpreted block.
    ComponentTable,
    /// A component template; `variant` names a protonation variant.
    Template {
        /// The template's component ID.
        component_id: String,
        /// The protonation variant, if one was selected.
        variant: Option<String>,
    },
    /// Standard linkage between polymer residues adjacent in sequence.
    PolymerLink,
    /// A `_pdbx_entity_branch_link` row.
    BranchLink,
    /// A connection record: an mmCIF `_struct_conn` row, whose type
    /// `connection_type` names, or a PDB `LINK`, `SSBOND`, or `CONECT` record,
    /// named by its record type. Metal coordination within one residue
    /// yields a dative bond; between residues it is no bond but a
    /// [`CoordinationProvenance`].
    Connection {
        /// The source connection ID, if the record has one.
        connection_id: Option<String>,
        /// The connection type or record name.
        connection_type: String,
    },
    /// A disulfide between the `SG` atoms of two cysteines within bonding
    /// distance, which no record states.
    Disulfide,
    /// Covalent radii, for a residue without template or bond table.
    Distance,
    /// A hydrogen that no template, component bond table, or listed bond
    /// names, bonded to the nearest heavy atom of its residue.
    HydrogenDistance,
    /// A terminal hydrogen bonded to the atom its conventional name places
    /// it on: `H1`-`H3`, `HT1`-`HT3` or `HN1`-`HN3` on a peptide's `N`,
    /// `HO5'` or `H5T` on a nucleotide's `O5'`, and `H3T` or `HO3*` on its
    /// `O3'`.
    HydrogenName,
}

/// The evidence for one interpreted bond.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BondProvenance {
    pub(crate) atoms: [InstanceAtomId; 2],
    pub(crate) evidence: BondEvidence,
}

impl BondProvenance {
    /// The bonded atoms.
    pub const fn atoms(&self) -> [InstanceAtomId; 2] {
        self.atoms
    }

    /// The evidence the bond was resolved from.
    pub fn evidence(&self) -> &BondEvidence {
        &self.evidence
    }
}

/// Metal coordination a connection record states between atoms of different
/// residues, such as an mmCIF `metalc` row or a PDB `LINK` from a metal to a
/// non-metal.
///
/// Coordination between residues is source connection metadata, not a bond:
/// covalent connectedness alone decides molecule boundaries, so a metal ion,
/// its ligands, and the protein that coordinates it stay separate molecules.
/// The mmCIF and PDB writers state these records again, as `metalc` rows
/// and `LINK` records, when they are given the provenance. Coordination within
/// one residue, such as heme's Fe-N bonds, stays a dative bond.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CoordinationProvenance {
    pub(crate) atoms: [InstanceAtomId; 2],
    pub(crate) connection_id: Option<String>,
    pub(crate) connection_type: String,
    pub(crate) source_line: Option<usize>,
}

impl CoordinationProvenance {
    /// The two partners, in the order the record names them.
    pub const fn atoms(&self) -> [InstanceAtomId; 2] {
        self.atoms
    }

    /// The source connection ID, if the record has one.
    pub fn connection_id(&self) -> Option<&str> {
        self.connection_id.as_deref()
    }

    /// The source connection type, such as `metalc`, or the record name, such
    /// as `LINK` or `CONECT`.
    pub fn connection_type(&self) -> &str {
        &self.connection_type
    }

    /// The 1-based source line of the record, if known.
    pub const fn source_line(&self) -> Option<usize> {
        self.source_line
    }
}

/// The identifiers of one residue, which several residues of a chain may
/// share.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct ResidueIdentity<'a> {
    chain: &'a str,
    label_seq_id: Option<i32>,
    author_seq_id: Option<&'a str>,
    insertion_code: Option<&'a str>,
    component: &'a str,
}

impl<'a> ResidueIdentity<'a> {
    fn of_source(atom: &'a AtomProvenance) -> Self {
        Self {
            chain: &atom.asym_id,
            label_seq_id: atom.label_sequence_id,
            author_seq_id: atom.author_sequence_id.as_deref(),
            insertion_code: atom.insertion_code.as_deref(),
            component: &atom.component_id,
        }
    }

    fn of_residue(residue: crate::topology::ResidueView<'a>) -> Self {
        Self {
            chain: residue.chain().label_id(),
            label_seq_id: residue.label_seq_id(),
            author_seq_id: residue.author_seq_id(),
            insertion_code: residue.insertion_code(),
            component: residue.name(),
        }
    }
}

/// The identity of one atom site, by which coordination records find their
/// atoms in a structure: its residue's identifiers and occurrence among the
/// residues that share them, and its own labels.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct SiteIdentity<'a> {
    residue: ResidueIdentity<'a>,
    occurrence: usize,
    label_asym_id: Option<&'a str>,
    auth_asym_id: Option<&'a str>,
    label_atom_id: Option<&'a str>,
    auth_atom_id: Option<&'a str>,
    type_symbol: Option<&'a str>,
}

impl<'a> SiteIdentity<'a> {
    fn of_source(atom: &'a AtomProvenance, occurrence: usize) -> Self {
        Self {
            residue: ResidueIdentity::of_source(atom),
            occurrence,
            label_asym_id: atom.label_asym_id.as_deref(),
            auth_asym_id: atom.auth_asym_id.as_deref(),
            label_atom_id: atom.label_atom_name.as_deref(),
            auth_atom_id: atom.auth_atom_name.as_deref(),
            type_symbol: Some(&atom.type_symbol),
        }
    }

    fn of_site(site: crate::topology::AtomSiteView<'a>, occurrence: usize) -> Self {
        let metadata = site.metadata();
        Self {
            residue: ResidueIdentity::of_residue(site.residue()),
            occurrence,
            label_asym_id: metadata.label_asym_id(),
            auth_asym_id: metadata.auth_asym_id(),
            label_atom_id: metadata.label_atom_id(),
            auth_atom_id: metadata.auth_atom_id(),
            type_symbol: metadata.type_symbol(),
        }
    }
}

/// A source residue: its identifiers, residue key, and source occurrence.
type SourceResidue<'a> = (ResidueIdentity<'a>, &'a str, Option<usize>);

fn source_residue(atom: &AtomProvenance) -> SourceResidue<'_> {
    (
        ResidueIdentity::of_source(atom),
        &atom.residue_key,
        atom.occurrence,
    )
}

/// The occurrence of each source residue among the residues with its
/// identifiers, by source order.
fn source_occurrences<'a>(
    atoms: impl Iterator<Item = &'a AtomProvenance>,
) -> HashMap<SourceResidue<'a>, usize> {
    let mut first = HashMap::<SourceResidue<'_>, usize>::new();
    for atom in atoms {
        let order = first
            .entry(source_residue(atom))
            .or_insert(atom.source_order);
        *order = (*order).min(atom.source_order);
    }
    let mut shared = HashMap::<ResidueIdentity<'_>, Vec<(usize, SourceResidue<'_>)>>::new();
    for (&residue, &order) in &first {
        shared.entry(residue.0).or_default().push((order, residue));
    }
    shared
        .into_values()
        .flat_map(|mut residues| {
            residues.sort_unstable_by_key(|&(order, _)| order);
            residues
                .into_iter()
                .enumerate()
                .map(|(occurrence, (_, residue))| (residue, occurrence))
        })
        .collect()
}

/// The occurrence of each residue of `topology` among the residues of its
/// chain with its identifiers, in chain order.
fn residue_occurrences(topology: &Topology) -> HashMap<ResidueId, usize> {
    let mut seen = HashMap::<ResidueIdentity<'_>, usize>::new();
    let mut occurrences = HashMap::new();
    for chain in topology.chains() {
        for residue in chain.residues() {
            let count = seen
                .entry(ResidueIdentity::of_residue(residue))
                .or_default();
            occurrences.insert(residue.id(), *count);
            *count += 1;
        }
    }
    occurrences
}

/// The coordination records that match a topology; see
/// [`StructureProvenance::coordination_in`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct CoordinationMatch {
    /// The partners of each matching record, in record order.
    pub(crate) records: Vec<[InstanceAtomId; 2]>,
    /// The records that do not match.
    pub(crate) unmatched: usize,
}

/// A connection-partner selector whose alias fields disagree.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ConflictingSelector {
    /// The label alternate-location aliases.
    LabelAlternateLocationAliases,
    /// The label and author alternate locations.
    LabelAndAuthorAlternateLocations,
}

impl fmt::Display for ConflictingSelector {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::LabelAlternateLocationAliases => "label alternate-location aliases",
            Self::LabelAndAuthorAlternateLocations => "label and author alternate locations",
        })
    }
}

/// Why a connection record's partner could not be resolved uniquely.
#[non_exhaustive]
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ConnectionResolutionReason {
    /// The record names a symmetry mate that cannot be placed: its symmetry
    /// field is no copy, the source's crystal is not read, or the crystal's
    /// space group has no such operation. A mate that can be placed is
    /// reported as [`CrystalIssue::SymmetryLink`].
    UnsupportedSymmetry {
        /// The symmetry copy, as `2_655`, or the field as stated when it is
        /// no copy.
        symmetry: String,
    },
    /// No label or author atom-identity selector was supplied.
    MissingSelector,
    /// Alias fields for the same selector supplied conflicting values.
    ConflictingSelectorValues {
        /// The selector whose fields conflict.
        selector: ConflictingSelector,
    },
    /// Label and author selector families matched disjoint atom sets.
    ConflictingLabelAndAuthorSelectors,
    /// An explicitly named alternate location existed before selection but was omitted.
    AlternateLocationOmitted {
        /// The named alternate-location label.
        alternate_location: String,
    },
    /// No selected-model atom satisfied every supplied selector field.
    NoMatchingAtom,
    /// More than one selected-model atom satisfied every supplied selector field.
    MultipleMatchingAtoms,
}

impl fmt::Display for ConnectionResolutionReason {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnsupportedSymmetry { symmetry } => write!(
                formatter,
                "The partner is symmetry mate {symmetry:?}, which cannot be placed."
            ),
            Self::MissingSelector => formatter.write_str("The record names no partner atom."),
            Self::ConflictingSelectorValues { selector } => {
                write!(formatter, "The {selector} disagree.")
            }
            Self::ConflictingLabelAndAuthorSelectors => {
                formatter.write_str("The label and author selectors name different atoms.")
            }
            Self::AlternateLocationOmitted { alternate_location } => write!(
                formatter,
                "Alternate location {alternate_location:?} is not in the selected structure."
            ),
            Self::NoMatchingAtom => formatter.write_str("No atom matches the partner selector."),
            Self::MultipleMatchingAtoms => {
                formatter.write_str("Several atoms match the partner selector.")
            }
        }
    }
}

/// Stable source correspondence for one interpreted atom.
///
/// Residue, occurrence, asymmetry, and selected alternate-location fields are
/// retained independently of derived molecule-instance and dense ordering.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AtomProvenance {
    pub(crate) atom: InstanceAtomId,
    pub(crate) type_symbol: String,
    pub(crate) source_line: usize,
    pub(crate) source_order: usize,
    pub(crate) atom_site_id: Option<String>,
    pub(crate) label_atom_name: Option<String>,
    pub(crate) atom_name: String,
    pub(crate) auth_atom_name: Option<String>,
    pub(crate) label_component_id: Option<String>,
    pub(crate) component_id: String,
    pub(crate) auth_component_id: Option<String>,
    pub(crate) label_asym_id: Option<String>,
    pub(crate) asym_id: String,
    pub(crate) auth_asym_id: Option<String>,
    pub(crate) entity_id: Option<String>,
    pub(crate) entity_kind: EntityKind,
    pub(crate) residue_key: String,
    pub(crate) label_sequence_id: Option<i32>,
    pub(crate) author_sequence_id: Option<String>,
    pub(crate) insertion_code: Option<String>,
    pub(crate) occurrence: Option<usize>,
    pub(crate) selected_alternate_location: Option<String>,
}

impl AtomProvenance {
    /// The interpreted atom.
    pub const fn atom(&self) -> InstanceAtomId {
        self.atom
    }

    /// The 1-based source line of the atom's coordinate row or record.
    pub const fn source_line(&self) -> usize {
        self.source_line
    }

    /// `_atom_site.id`, or the PDB atom serial number; `None` when absent.
    pub fn atom_site_id(&self) -> Option<&str> {
        self.atom_site_id.as_deref()
    }

    /// Returns `_atom_site.label_atom_id`, falling back to
    /// `_atom_site.auth_atom_id` when the label identifier is absent.
    pub fn atom_name(&self) -> &str {
        &self.atom_name
    }

    /// Returns the source `_atom_site.label_atom_id`, without applying an
    /// author-identifier fallback.
    pub fn label_atom_name(&self) -> Option<&str> {
        self.label_atom_name.as_deref()
    }

    /// `_atom_site.auth_atom_id`, or the PDB atom name; `None` when absent.
    pub fn auth_atom_name(&self) -> Option<&str> {
        self.auth_atom_name.as_deref()
    }

    /// Returns `_atom_site.label_comp_id`, falling back to
    /// `_atom_site.auth_comp_id` when the label identifier is absent.
    pub fn component_id(&self) -> &str {
        &self.component_id
    }

    /// Returns the source `_atom_site.label_comp_id`, without applying an
    /// author-identifier fallback.
    pub fn label_component_id(&self) -> Option<&str> {
        self.label_component_id.as_deref()
    }

    /// `_atom_site.auth_comp_id`, or the PDB residue name; `None` when absent.
    pub fn auth_component_id(&self) -> Option<&str> {
        self.auth_component_id.as_deref()
    }

    /// Returns `_atom_site.label_asym_id`, falling back to
    /// `_atom_site.auth_asym_id` when the label identifier is absent.
    pub fn asym_id(&self) -> &str {
        &self.asym_id
    }

    /// Returns the source `_atom_site.label_asym_id`, without applying an
    /// author-identifier fallback.
    pub fn label_asym_id(&self) -> Option<&str> {
        self.label_asym_id.as_deref()
    }

    /// Returns the independently preserved author asymmetry identifier.
    pub fn auth_asym_id(&self) -> Option<&str> {
        self.auth_asym_id.as_deref()
    }

    /// `_atom_site.label_entity_id`; always `None` for PDB entries, which declare
    /// no entities.
    pub fn entity_id(&self) -> Option<&str> {
        self.entity_id.as_deref()
    }

    /// Returns the source or explicitly inferred entity kind for this atom.
    pub const fn entity_kind(&self) -> &EntityKind {
        &self.entity_kind
    }

    /// `_atom_site.label_seq_id`; always `None` for PDB entries.
    pub const fn label_sequence_id(&self) -> Option<i32> {
        self.label_sequence_id
    }

    /// `_atom_site.auth_seq_id`, or the PDB residue sequence number, as text;
    /// `None` when absent.
    pub fn author_sequence_id(&self) -> Option<&str> {
        self.author_sequence_id.as_deref()
    }

    /// `_atom_site.pdbx_PDB_ins_code`, or the PDB insertion code; `None` when
    /// absent.
    pub fn insertion_code(&self) -> Option<&str> {
        self.insertion_code.as_deref()
    }

    /// Returns the zero-based source occurrence discriminator used when both
    /// label and author sequence identifiers are absent.
    ///
    /// The discriminator is scoped to one coordinate model, asymmetry
    /// identifier, and component identifier. For a PDB entry it instead
    /// numbers the repeats of a residue identity that recurs in a chain, from
    /// `1`, and is `None` for its first occurrence.
    pub const fn occurrence(&self) -> Option<usize> {
        self.occurrence
    }

    /// Returns the alternate-location label selected for this source atom.
    ///
    /// This is coordinate-row provenance and is not topology atom identity.
    pub fn selected_alternate_location(&self) -> Option<&str> {
        self.selected_alternate_location.as_deref()
    }
}

/// Source correspondence for one interpreted molecule instance: its
/// structural instances, entities, and atoms.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct InstanceProvenance {
    pub(crate) molecule: MoleculeInstanceId,
    pub(crate) coordinate_model_id: String,
    pub(crate) asym_ids: Vec<String>,
    pub(crate) entity_ids: Vec<String>,
    pub(crate) entity_kinds: Vec<EntityKind>,
    pub(crate) atoms: Vec<AtomProvenance>,
}

impl InstanceProvenance {
    /// The molecule instance.
    pub const fn instance(&self) -> MoleculeInstanceId {
        self.molecule
    }

    /// The ID of the coordinate model the instance was read from.
    pub fn coordinate_model_id(&self) -> &str {
        &self.coordinate_model_id
    }

    /// The structural instances (`label_asym_id`, or PDB chains) the molecule
    /// spans, sorted and distinct.
    pub fn asym_ids(&self) -> &[String] {
        &self.asym_ids
    }

    /// The source entity IDs the molecule spans, sorted and distinct; empty for
    /// PDB entries.
    pub fn entity_ids(&self) -> &[String] {
        &self.entity_ids
    }

    /// The entity kinds of the molecule's residues, sorted and distinct.
    pub fn entity_kinds(&self) -> &[EntityKind] {
        &self.entity_kinds
    }

    /// Source correspondence of every atom of the molecule.
    pub fn atoms(&self) -> &[AtomProvenance] {
        &self.atoms
    }
}

/// What the source of one structure states beyond the structure itself: the
/// block and coordinate model it was read from, each atom's source identity,
/// metal coordination, the crystal and links to its symmetry mates, polymer
/// entities, and biological assemblies.
///
/// It holds facts of the source, not how well reading went; the
/// [`StructureInterpretationReport`] holds that. Writers state it again, the
/// [native format](crate::native) stores it, and [`Self::follow_edit`] keeps
/// it for an edited structure.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct StructureProvenance {
    pub(crate) block_name: String,
    pub(crate) entity_definitions: usize,
    pub(crate) coordinate_models: usize,
    pub(crate) selected_model: Option<String>,
    pub(crate) ignored_coordinate_models: Vec<String>,
    pub(crate) space_group: Option<String>,
    pub(crate) crystal: Option<Crystal>,
    pub(crate) instances: Vec<InstanceProvenance>,
    pub(crate) coordination: Vec<CoordinationProvenance>,
    pub(crate) symmetry_links: Vec<SymmetryLink>,
    pub(crate) polymer_entities: Vec<PolymerEntity>,
    pub(crate) assemblies: Vec<Assembly>,
}

impl StructureProvenance {
    /// The interpreted mmCIF data block's name, or the PDB entry's ID code
    /// from its `HEADER` record (empty without one).
    pub fn block_name(&self) -> &str {
        &self.block_name
    }

    /// The number of `_entity` definitions in the block; `0` for PDB entries.
    pub const fn entity_definitions(&self) -> usize {
        self.entity_definitions
    }

    /// The number of coordinate models in the source.
    pub const fn coordinate_models(&self) -> usize {
        self.coordinate_models
    }

    /// The ID of the interpreted coordinate model.
    pub fn selected_model(&self) -> Option<&str> {
        self.selected_model.as_deref()
    }

    /// The IDs of the source's other coordinate models, in source order.
    pub fn ignored_coordinate_models(&self) -> &[String] {
        &self.ignored_coordinate_models
    }

    /// The space group, other than P 1, that the source states with its unit
    /// cell. The coordinates are then the crystal's asymmetric unit, so the
    /// structure has no periodic cell. `None` for any other source.
    pub fn space_group(&self) -> Option<&str> {
        self.space_group.as_deref()
    }

    /// The crystal the source states: its unit cell, placed as the source
    /// fractionalizes its coordinates, and its space group, P 1 included.
    /// [`symmetry_mates`](crate::crystal::symmetry_mates) finds the
    /// structure's neighbours in it. `None` when the source states no cell
    /// or space group, or states ones that cannot be read; the report's
    /// [`StructureInterpretIssue::Crystal`] issues say which.
    ///
    /// The space group's operations are those the source lists, in its
    /// order, when it lists them (`_space_group_symop.operation_xyz`,
    /// `_symmetry_equiv.pos_as_xyz`, PDB `REMARK 290`), and else those of
    /// the setting it names.
    ///
    /// The crystal is in the coordinate frame of the source. An edit of the
    /// structure keeps it, also one that moves the atoms: after a rigid
    /// motion of the whole structure the crystal no longer fits the
    /// coordinates.
    pub fn crystal(&self) -> Option<&Crystal> {
        self.crystal.as_ref()
    }

    /// The connection records between atoms of two symmetry copies, in
    /// record order; see [`SymmetryLink`].
    pub fn symmetry_links(&self) -> &[SymmetryLink] {
        &self.symmetry_links
    }

    /// The number of molecule instances with a polymer or branched entity.
    pub fn macromolecules(&self) -> usize {
        self.count_instances(EntityKind::is_macro)
    }

    /// The number of molecule instances that are not macromolecules, water
    /// included.
    pub fn small_molecules(&self) -> usize {
        self.instances.len() - self.macromolecules()
    }

    /// The number of molecule instances with a water entity.
    pub fn solvent_molecules(&self) -> usize {
        self.count_instances(|kind| *kind == EntityKind::Water)
    }

    fn count_instances(&self, holds: impl Fn(&EntityKind) -> bool) -> usize {
        self.instances
            .iter()
            .filter(|instance| instance.entity_kinds().iter().any(&holds))
            .count()
    }

    /// Source correspondence of every molecule instance, in topology instance
    /// order.
    pub fn instances(&self) -> &[InstanceProvenance] {
        &self.instances
    }

    /// Metal coordination the source states between residues, in record
    /// order; see [`CoordinationProvenance`].
    pub fn coordination(&self) -> &[CoordinationProvenance] {
        &self.coordination
    }

    /// The coordination records that still match `topology`, bound to its
    /// atoms, as writers state them again. Each partner is found by the
    /// identity recorded for it: chain, residue numbers, insertion
    /// code, component, and occurrence among the chain's residues with those
    /// identifiers, then atom names and type symbol. The atom with the
    /// recorded ID is the partner while its site carries that identity;
    /// otherwise the one atom site that carries it is. A structure edited
    /// since it was read numbers its atoms anew, so provenance should follow
    /// the edit first; see [`Self::follow_edit`]. A record whose partner no
    /// atom site carries, or several without the recorded ID, does not
    /// match.
    pub(crate) fn coordination_in(&self, topology: &Topology) -> CoordinationMatch {
        let partners = self
            .coordination
            .iter()
            .flat_map(|record| record.atoms)
            .collect::<HashSet<_>>();
        let source_atoms = || self.instances.iter().flat_map(|instance| &instance.atoms);
        let occurrences = source_occurrences(source_atoms());
        // The atoms carrying each partner's identity.
        let mut found = HashMap::<SiteIdentity<'_>, Vec<InstanceAtomId>>::new();
        let identities = source_atoms()
            .filter(|atom| partners.contains(&atom.atom))
            .map(|atom| {
                let identity = SiteIdentity::of_source(atom, occurrences[&source_residue(atom)]);
                found.insert(identity, Vec::new());
                (atom.atom, identity)
            })
            .collect::<HashMap<_, _>>();
        let residues = residue_occurrences(topology);
        for site in topology.atom_sites() {
            let identity = SiteIdentity::of_site(site, residues[&site.residue().id()]);
            if let Some(atoms) = found.get_mut(&identity) {
                atoms.push(site.atom().id());
            }
        }
        let bound = |atom: InstanceAtomId| match found[identities.get(&atom)?].as_slice() {
            carriers if carriers.contains(&atom) => Some(atom),
            [only] => Some(*only),
            _ => None,
        };
        let mut records = Vec::new();
        let mut unmatched = 0;
        for record in &self.coordination {
            match record.atoms.map(bound) {
                [Some(a), Some(b)] => records.push([a, b]),
                _ => unmatched += 1,
            }
        }
        CoordinationMatch { records, unmatched }
    }

    /// The polymer entities the block states, in the block's order, with
    /// their canonical sequences and the structure's residues at each position.
    /// A PDB entry has one for each chain whose `SEQRES` sequence places its
    /// residues. Entities whose
    /// monomers neither `_entity_poly_seq` nor the atom sites give are left
    /// out. [`crate::sequence`] gives the sequences of the chains of any
    /// topology.
    pub fn polymer_entities(&self) -> &[PolymerEntity] {
        &self.polymer_entities
    }

    /// The biological assemblies the source states, in source order: mmCIF
    /// `_pdbx_struct_assembly`, PDB `REMARK 350` biomolecules. Assemblies
    /// that cannot be read are left out with
    /// [`StructureInterpretIssue::AssemblyOmitted`].
    /// [`Assembly::to_structure`] builds one.
    pub fn assemblies(&self) -> &[Assembly] {
        &self.assemblies
    }
}

/// How one structure was read from its source: what interpretation chose,
/// inferred, and left out.
///
/// It describes the structure as read, by its IDs, and is kept nowhere: the
/// [native format](crate::native) does not store it, and an edit does not
/// change it. What the source states is the [`StructureProvenance`].
///
/// Applied connection counts include only uniquely resolved local covalent and
/// metal-coordination records. [`Self::issues`] retains source-aware unresolved and ambiguous
/// partner diagnostics.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StructureInterpretationReport {
    pub(crate) applied_connections: usize,
    pub(crate) connectivity_candidates: usize,
    pub(crate) bonds: Vec<BondProvenance>,
    pub(crate) alternate_locations: Vec<AltLocDecision>,
    pub(crate) issues: Vec<StructureInterpretIssue>,
}

impl StructureInterpretationReport {
    pub(crate) const fn empty() -> Self {
        Self {
            applied_connections: 0,
            connectivity_candidates: 0,
            bonds: Vec::new(),
            alternate_locations: Vec::new(),
            issues: Vec::new(),
        }
    }

    /// Returns the number of uniquely resolved covalent and
    /// metal-coordination connection records.
    pub const fn applied_connections(&self) -> usize {
        self.applied_connections
    }

    /// The number of close atom pairs no evidence bonds, summed over molecules;
    /// see [`StructureInterpretIssue::ConnectivityCandidatesInferred`].
    pub const fn connectivity_candidates(&self) -> usize {
        self.connectivity_candidates
    }

    /// The evidence for every bond, in the bond order of each molecule
    /// instance, in topology instance order.
    pub fn bonds(&self) -> &[BondProvenance] {
        &self.bonds
    }

    /// Decisions for the selected source coordinate model only. The source
    /// document retains every alternative, including omitted rows and metadata.
    pub fn alternate_locations(&self) -> &[AltLocDecision] {
        &self.alternate_locations
    }

    /// Returns source-aware non-fatal interpretation issues.
    ///
    /// Unresolved and ambiguous connection partners are reported here and
    /// never create molecule merges or topology bonds.
    pub fn issues(&self) -> &[StructureInterpretIssue] {
        &self.issues
    }
}

/// A structure with its source's provenance: an interpretation without its
/// report, and what the [native format](crate::native) stores of one.
#[derive(Debug, Clone, PartialEq)]
pub struct SourcedStructure {
    pub(crate) structure: Structure,
    pub(crate) provenance: StructureProvenance,
}

impl SourcedStructure {
    /// The structure.
    pub fn structure(&self) -> &Structure {
        &self.structure
    }

    /// What the structure's source states beyond it.
    pub fn provenance(&self) -> &StructureProvenance {
        &self.provenance
    }

    /// The structure, discarding the provenance.
    pub fn into_structure(self) -> Structure {
        self.structure
    }

    /// The structure and its provenance; [`Self::from_parts`] takes them
    /// back.
    pub fn into_parts(self) -> (Structure, StructureProvenance) {
        (self.structure, self.provenance)
    }

    /// `structure` with `provenance`, which must be the provenance of that
    /// structure: the one it was read or stored with, or one that followed
    /// its edits ([`StructureProvenance::follow_edit`]).
    ///
    /// The check is of identifiers alone and costs one lookup for each of
    /// them. It does not tell a provenance of the structure from one of
    /// another structure that has the atoms, chains, and residues it names,
    /// as the structure before an edit that deleted nothing may have.
    ///
    /// # Errors
    ///
    /// [`SourcedStructureError`] when the provenance names an atom, a chain,
    /// or a residue that the structure's topology does not have: the first
    /// such atom of its instances, coordination records, and links to
    /// symmetry mates, in that order, else the first such chain or residue of
    /// its polymer entities.
    pub fn from_parts(
        structure: Structure,
        provenance: StructureProvenance,
    ) -> Result<Self, SourcedStructureError> {
        let topology = structure.topology();
        let atoms = (provenance.instances.iter())
            .flat_map(|instance| instance.atoms.iter().map(|atom| atom.atom))
            .chain(
                provenance
                    .coordination
                    .iter()
                    .flat_map(|record| record.atoms),
            )
            .chain(provenance.symmetry_links.iter().flat_map(|link| link.atoms));
        for atom in atoms {
            if topology.atom(atom).is_none() {
                return Err(SourcedStructureError::UnknownAtom(atom));
            }
        }
        let instances = (provenance.polymer_entities.iter()).flat_map(PolymerEntity::instances);
        for instance in instances {
            if let Some(chain) = instance.chain().filter(|&id| topology.chain(id).is_none()) {
                return Err(SourcedStructureError::UnknownChain(chain));
            }
            for residue in instance.positions().iter().filter_map(|at| at.residue()) {
                if topology.residue(residue).is_none() {
                    return Err(SourcedStructureError::UnknownResidue(residue));
                }
            }
        }
        Ok(Self {
            structure,
            provenance,
        })
    }
}

/// A structure and a provenance that [`SourcedStructure::from_parts`] does
/// not join: the provenance names something the structure's topology does
/// not have, so it describes another structure. A provenance read with a
/// structure names that structure as read; after an edit,
/// [`StructureProvenance::follow_edit`] gives the provenance of the edited
/// structure.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SourcedStructureError {
    /// The provenance names this atom: one with source identity, a partner
    /// of a coordination record, or a partner of a link to a symmetry mate.
    UnknownAtom(InstanceAtomId),
    /// The provenance names this chain as the chain of a polymer entity's
    /// instance.
    UnknownChain(ChainId),
    /// The provenance names this residue as the residue at a position of a
    /// polymer entity's instance.
    UnknownResidue(ResidueId),
}

impl fmt::Display for SourcedStructureError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnknownAtom(atom) => write!(
                formatter,
                "The provenance names {atom}. The structure has no such atom."
            ),
            Self::UnknownChain(chain) => write!(
                formatter,
                "The provenance names {chain}. The structure has no such chain."
            ),
            Self::UnknownResidue(residue) => write!(
                formatter,
                "The provenance names {residue}. The structure has no such residue."
            ),
        }
    }
}

impl std::error::Error for SourcedStructureError {}

#[derive(Debug, Clone, PartialEq)]
/// One final canonical structure, its source's provenance, and the report of
/// its interpretation.
pub struct StructureInterpretation {
    pub(crate) structure: Structure,
    pub(crate) provenance: StructureProvenance,
    pub(crate) report: StructureInterpretationReport,
}

impl StructureInterpretation {
    /// The interpreted structure.
    pub fn structure(&self) -> &Structure {
        &self.structure
    }

    /// What the source states beyond the structure.
    pub fn provenance(&self) -> &StructureProvenance {
        &self.provenance
    }

    /// How the structure was read from its source.
    pub fn report(&self) -> &StructureInterpretationReport {
        &self.report
    }

    /// The topology of [`Self::structure`].
    pub fn topology(&self) -> &crate::topology::Topology {
        self.structure.topology()
    }

    /// Borrows molecule definitions once per instance in authoritative
    /// topology instance order.
    pub fn molecules(&self) -> impl ExactSizeIterator<Item = &Molecule> + DoubleEndedIterator {
        self.structure
            .topology()
            .instances()
            .map(|instance| instance.molecule())
    }

    /// Clones each molecule definition once per instance, in topology instance
    /// order.
    pub fn into_molecules(self) -> Vec<Molecule> {
        self.structure
            .topology()
            .instances()
            .map(|instance| instance.molecule().clone())
            .collect()
    }

    /// Retains shared ownership of the structure's exact topology allocation.
    pub fn into_topology(self) -> Arc<Topology> {
        self.structure.shared_topology()
    }

    /// The interpreted structure, discarding its provenance and report.
    pub fn into_structure(self) -> Structure {
        self.structure
    }

    /// The structure with its provenance, discarding the report.
    pub fn into_sourced(self) -> SourcedStructure {
        SourcedStructure {
            structure: self.structure,
            provenance: self.provenance,
        }
    }

    /// The structure, its provenance, and its report.
    pub fn into_parts(
        self,
    ) -> (
        Structure,
        StructureProvenance,
        StructureInterpretationReport,
    ) {
        (self.structure, self.provenance, self.report)
    }
}

/// Interpretation stopped because its cancellation was requested.
pub(in crate::io) fn cancelled(cancelled: Cancelled) -> FormatError {
    FormatError::interpret(Format::Mmcif, DiagnosticKind::Cancelled, "").with_source(cancelled)
}

/// Polls interpretation's cancellation, if any.
#[inline]
pub(in crate::io) fn poll(cancellation: Option<&Cancellation>) -> Result<(), FormatError> {
    Cancellation::poll(cancellation).map_err(cancelled)
}

/// Polls interpretation's cancellation on every few steps of a cheap loop.
#[inline]
pub(in crate::io) fn poll_every(
    cancellation: Option<&Cancellation>,
    step: usize,
) -> Result<(), FormatError> {
    Cancellation::poll_every(cancellation, step).map_err(cancelled)
}

/// A structure-set-level failure with typed `detail`.
pub(in crate::io) fn structure_set_error(
    kind: DiagnosticKind,
    message: impl Into<String>,
    detail: FormatErrorDetail,
) -> FormatError {
    FormatError::interpret(Format::Mmcif, kind, message).with_detail(detail)
}

/// Converts deposited coordinate models to geometries, applying `altloc_policy`
/// within each model, or one geometry per selected model and
/// [conformation](Self::conformations). Alternate locations never generate
/// geometries the caller did not select, nor statistical weights. A single
/// coordinate model without conformations yields a single geometry.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StructureSetInterpretOptions {
    entity_metadata: EntityMetadataPolicy,
    unknown_elements: UnknownElementPolicy,
    altloc_policy: AltLocPolicy,
    connectivity: ConnectivityOptions,
    model_ids: Option<Vec<String>>,
    conformations: Option<Vec<AltLocPolicy>>,
    cancellation: Option<Cancellation>,
}

impl StructureSetInterpretOptions {
    /// Whether missing entity types are inferred or rejected.
    pub const fn entity_metadata(&self) -> EntityMetadataPolicy {
        self.entity_metadata
    }

    /// Sets [`Self::entity_metadata`].
    #[must_use]
    pub fn with_entity_metadata(mut self, entity_metadata: EntityMetadataPolicy) -> Self {
        self.entity_metadata = entity_metadata;
        self
    }

    pub(crate) const fn requires_entity_metadata(&self) -> bool {
        self.entity_metadata.requires_declared()
    }

    /// Whether atoms of the element symbol `X` are rejected or left out.
    pub const fn unknown_elements(&self) -> UnknownElementPolicy {
        self.unknown_elements
    }

    /// Sets [`Self::unknown_elements`].
    #[must_use]
    pub fn with_unknown_elements(mut self, unknown_elements: UnknownElementPolicy) -> Self {
        self.unknown_elements = unknown_elements;
        self
    }

    /// Which alternate locations each member keeps;
    /// [`AltLocPolicy::HighestOccupancy`] by default.
    pub fn altloc_policy(&self) -> &AltLocPolicy {
        &self.altloc_policy
    }

    /// Sets [`Self::altloc_policy`].
    #[must_use]
    pub fn with_altloc_policy(mut self, altloc_policy: AltLocPolicy) -> Self {
        self.altloc_policy = altloc_policy;
        self
    }

    /// How bonds the source does not state are resolved.
    pub fn connectivity(&self) -> &ConnectivityOptions {
        &self.connectivity
    }

    /// Sets [`Self::connectivity`].
    #[must_use]
    pub fn with_connectivity(mut self, connectivity: ConnectivityOptions) -> Self {
        self.connectivity = connectivity;
        self
    }

    /// `None` selects all coordinate models in source order. `Some` must
    /// contain at least one model ID.
    pub fn model_ids(&self) -> Option<&[String]> {
        self.model_ids.as_deref()
    }

    /// Sets [`Self::model_ids`].
    ///
    /// # Errors
    ///
    /// An interpretation [`FormatError`] with [`FormatErrorDetail::EmptyModelSelection`](crate::diagnostics::FormatErrorDetail::EmptyModelSelection) for `Some` of an empty list.
    pub fn with_model_ids(mut self, model_ids: Option<Vec<String>>) -> Result<Self, FormatError> {
        if model_ids.as_ref().is_some_and(Vec::is_empty) {
            return Err(super::structure_set::empty_model_selection());
        }
        self.model_ids = model_ids;
        Ok(self)
    }

    /// Explicit alternate-location selections, each one geometry of every
    /// selected coordinate model, in place of [`Self::altloc_policy`].
    /// `None` by default: each model is one geometry. Geometries follow the
    /// models' order, and a model's conformations their order here;
    /// repeated selections are kept. Atom identities, chemistry and
    /// topology layout must agree between all geometries, so a residue whose
    /// alternatives are different components cannot be read so.
    ///
    /// A failing geometry's error names its zero-based conformation with
    /// [`FormatErrorDetail::Conformation`](crate::diagnostics::FormatErrorDetail::Conformation)
    /// instead of its model.
    pub fn conformations(&self) -> Option<&[AltLocPolicy]> {
        self.conformations.as_deref()
    }

    /// Sets [`Self::conformations`].
    ///
    /// # Errors
    ///
    /// An interpretation [`FormatError`] with [`FormatErrorDetail::EmptyConformationSelection`](crate::diagnostics::FormatErrorDetail::EmptyConformationSelection) for `Some` of an empty list.
    pub fn with_conformations(
        mut self,
        conformations: Option<Vec<AltLocPolicy>>,
    ) -> Result<Self, FormatError> {
        if conformations.as_ref().is_some_and(Vec::is_empty) {
            return Err(super::structure_set::empty_conformation_selection());
        }
        self.conformations = conformations;
        Ok(self)
    }

    /// The cancellation interpretation polls, if any; `None` by default.
    ///
    /// Interpretation polls it between its stages and periodically inside
    /// them, for every geometry, and once it is requested fails with a
    /// [`FormatError`] of kind [`DiagnosticKind::Cancelled`] instead of
    /// returning a partial structure set. It does not change what a completed
    /// interpretation returns.
    pub fn cancellation(&self) -> Option<&Cancellation> {
        self.cancellation.as_ref()
    }

    /// Sets [`Self::cancellation`].
    #[must_use]
    pub fn with_cancellation(mut self, cancellation: Option<Cancellation>) -> Self {
        self.cancellation = cancellation;
        self
    }
}

impl Default for StructureSetInterpretOptions {
    fn default() -> Self {
        Self {
            entity_metadata: EntityMetadataPolicy::InferMissing,
            unknown_elements: UnknownElementPolicy::Reject,
            altloc_policy: AltLocPolicy::HighestOccupancy,
            connectivity: ConnectivityOptions::default(),
            model_ids: None,
            conformations: None,
            cancellation: None,
        }
    }
}

/// A structure set with its source's provenance, one per geometry: an
/// interpretation without its reports, and what the
/// [native format](crate::native) stores of one.
#[derive(Debug, Clone)]
pub struct SourcedStructureSet {
    pub(crate) set: StructureSet,
    pub(crate) provenance: Vec<StructureProvenance>,
}

impl SourcedStructureSet {
    /// The structure set.
    pub fn structure_set(&self) -> &StructureSet {
        &self.set
    }

    /// One provenance per geometry, in geometry order.
    pub fn provenance(&self) -> &[StructureProvenance] {
        &self.provenance
    }

    /// The structure set, discarding the provenance.
    pub fn into_structure_set(self) -> StructureSet {
        self.set
    }

    /// The structure set and its per-geometry provenance.
    pub fn into_parts(self) -> (StructureSet, Vec<StructureProvenance>) {
        (self.set, self.provenance)
    }
}

/// One shared-topology structure set with one provenance and one report per
/// geometry, in geometry order.
#[derive(Debug, Clone)]
pub struct StructureSetInterpretation {
    pub(crate) set: StructureSet,
    pub(crate) provenance: Vec<StructureProvenance>,
    pub(crate) reports: Vec<StructureInterpretationReport>,
}

impl StructureSetInterpretation {
    /// The interpreted structure set, one geometry per selected model.
    pub fn structure_set(&self) -> &StructureSet {
        &self.set
    }

    /// One provenance per geometry, in geometry order.
    pub fn provenance(&self) -> &[StructureProvenance] {
        &self.provenance
    }

    /// One report per geometry, in geometry order.
    pub fn reports(&self) -> &[StructureInterpretationReport] {
        &self.reports
    }

    /// The topology all geometries share.
    pub fn topology(&self) -> &Topology {
        self.set.topology()
    }

    /// The interpreted structure set, discarding its provenance and reports.
    pub fn into_structure_set(self) -> StructureSet {
        self.set
    }

    /// The structure set with its provenance, discarding the reports.
    pub fn into_sourced(self) -> SourcedStructureSet {
        SourcedStructureSet {
            set: self.set,
            provenance: self.provenance,
        }
    }

    /// The structure set, its per-geometry provenance, and its per-geometry
    /// reports.
    pub fn into_parts(
        self,
    ) -> (
        StructureSet,
        Vec<StructureProvenance>,
        Vec<StructureInterpretationReport>,
    ) {
        (self.set, self.provenance, self.reports)
    }
}

#[cfg(test)]
mod tests;
