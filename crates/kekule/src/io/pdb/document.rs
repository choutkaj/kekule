//! PDB-format coordinate entries as typed records.
//!
//! A PDB file holds one entry. Its unit-cell (`CRYST1`), coordinate (`ATOM`,
//! `HETATM`), chain termination (`TER`), model (`MODEL`, `ENDMDL`), and
//! connection (`CONECT`, `LINK`, `SSBOND`) records are typed by their fixed
//! columns; every other record is kept verbatim. Numbers wider than their
//! columns follow the hybrid-36 convention, or VMD's hexadecimal one where
//! the numbering proves it (see [`PdbDocument::hexadecimal_numbers`]).
use std::collections::{BTreeSet, HashSet};

use crate::diagnostics::{
    read_bounded, DiagnosticKind, Format, FormatError, LimitExceeded, Resource, SourceLocation,
};
use crate::math::Point3;

use crate::io::macromolecular::{
    interpret_pdb, interpret_pdb_conformations, interpret_pdb_structure_set,
    pdb_alternate_locations, NumberField,
};
use crate::io::{
    AltLocResidue, StructureInterpretOptions, StructureInterpretation,
    StructureSetInterpretOptions, StructureSetInterpretation,
};

/// Syntax and resource limits for parsing a PDB entry.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PdbParseOptions {
    max_input_bytes: usize,
    max_atom_records: usize,
}

impl PdbParseOptions {
    /// Maximum UTF-8 byte length of the input.
    pub const fn max_input_bytes(&self) -> usize {
        self.max_input_bytes
    }

    /// Sets [`Self::max_input_bytes`].
    #[must_use]
    pub const fn with_max_input_bytes(mut self, max_input_bytes: usize) -> Self {
        self.max_input_bytes = max_input_bytes;
        self
    }

    /// Maximum number of `ATOM` and `HETATM` records.
    pub const fn max_atom_records(&self) -> usize {
        self.max_atom_records
    }

    /// Sets [`Self::max_atom_records`].
    #[must_use]
    pub const fn with_max_atom_records(mut self, max_atom_records: usize) -> Self {
        self.max_atom_records = max_atom_records;
        self
    }
}

impl PdbParseOptions {
    /// The [`Default`] bound of [`Self::max_input_bytes`].
    pub const DEFAULT_MAX_INPUT_BYTES: usize = 1024 * 1024 * 1024;
    /// The [`Default`] bound of [`Self::max_atom_records`].
    pub const DEFAULT_MAX_ATOM_RECORDS: usize = 5_000_000;
}

impl Default for PdbParseOptions {
    fn default() -> Self {
        Self {
            max_input_bytes: Self::DEFAULT_MAX_INPUT_BYTES,
            max_atom_records: Self::DEFAULT_MAX_ATOM_RECORDS,
        }
    }
}

/// A PDB parse failure at `location`.
fn pdb_parse_error(
    kind: DiagnosticKind,
    location: SourceLocation,
    message: impl Into<String>,
) -> FormatError {
    FormatError::parse(Format::Pdb, kind, message).at(location)
}

/// Whether a coordinate record is an `ATOM` or a `HETATM` record.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum PdbAtomKind {
    /// An `ATOM` record.
    Atom,
    /// A `HETATM` record.
    Hetatm,
}

/// One `ATOM` or `HETATM` record.
#[derive(Debug, Clone, PartialEq)]
pub struct PdbAtom {
    kind: PdbAtomKind,
    serial: Option<u32>,
    /// Columns 13-16 as written; their alignment encodes the element.
    name_field: String,
    alternate_location: Option<char>,
    residue_name: String,
    chain_id: Option<char>,
    residue_sequence: i32,
    insertion_code: Option<char>,
    position: Point3,
    occupancy: Option<f64>,
    temperature_factor: Option<f64>,
    segment_id: Option<String>,
    element: Option<String>,
    formal_charge: Option<i8>,
    unsigned_charge: bool,
    model: Option<u32>,
    location: SourceLocation,
}

impl PdbAtom {
    /// Whether the record is `ATOM` or `HETATM`.
    pub const fn kind(&self) -> PdbAtomKind {
        self.kind
    }

    /// The atom serial number, or `None` when blank or overflowed (`*****`).
    pub const fn serial(&self) -> Option<u32> {
        self.serial
    }

    /// The atom name, without the alignment blanks of its columns.
    pub fn name(&self) -> &str {
        self.name_field.trim()
    }

    /// Columns 13-16 as written. By convention two-letter element symbols
    /// start in column 13 and one-letter symbols in column 14.
    pub fn name_field(&self) -> &str {
        &self.name_field
    }

    /// The alternate-location indicator (column 17), or `None` when blank.
    pub const fn alternate_location(&self) -> Option<char> {
        self.alternate_location
    }

    /// The residue name (columns 18-20), without blanks.
    pub fn residue_name(&self) -> &str {
        &self.residue_name
    }

    /// The chain identifier (column 22), or `None` when blank.
    pub const fn chain_id(&self) -> Option<char> {
        self.chain_id
    }

    /// The residue sequence number (columns 23-26).
    pub const fn residue_sequence(&self) -> i32 {
        self.residue_sequence
    }

    /// The insertion code (column 27), or `None` when blank.
    pub const fn insertion_code(&self) -> Option<char> {
        self.insertion_code
    }

    /// Orthogonal coordinates in ångström.
    pub const fn position(&self) -> Point3 {
        self.position
    }

    /// The occupancy (columns 55-60), or `None` when blank.
    pub const fn occupancy(&self) -> Option<f64> {
        self.occupancy
    }

    /// The isotropic temperature factor, in square ångström.
    pub const fn temperature_factor(&self) -> Option<f64> {
        self.temperature_factor
    }

    /// The segment identifier (columns 73-76), or `None` when blank.
    pub fn segment_id(&self) -> Option<&str> {
        self.segment_id.as_deref()
    }

    /// The element symbol as written, if any.
    pub fn element(&self) -> Option<&str> {
        self.element.as_deref()
    }

    /// The formal charge in e (columns 79-80), or `None` when blank. A zero
    /// is a stated charge, written `0`, `0+`, or `0-`; a digit without a
    /// sign is positive (see [`Self::charge_is_unsigned`]).
    pub const fn formal_charge(&self) -> Option<i8> {
        self.formal_charge
    }

    /// Whether the charge columns hold a nonzero digit without a sign, which
    /// [`Self::formal_charge`] reads as positive.
    pub const fn charge_is_unsigned(&self) -> bool {
        self.unsigned_charge
    }

    /// The serial number of the enclosing `MODEL`, if the entry has models.
    pub const fn model(&self) -> Option<u32> {
        self.model
    }

    /// The record's source line.
    pub const fn location(&self) -> SourceLocation {
        self.location
    }
}

/// A `TER` record. It ends the polymer chain of the coordinate record
/// before it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PdbTer {
    serial: Option<u32>,
    residue_name: Option<String>,
    chain_id: Option<char>,
    residue_sequence: Option<i32>,
    insertion_code: Option<char>,
    preceding_atoms: usize,
    model: Option<u32>,
    location: SourceLocation,
}

impl PdbTer {
    /// The serial number, or `None` when blank or overflowed (`*****`).
    pub const fn serial(&self) -> Option<u32> {
        self.serial
    }

    /// The residue name, or `None` when blank.
    pub fn residue_name(&self) -> Option<&str> {
        self.residue_name.as_deref()
    }

    /// The chain identifier, or `None` when blank.
    pub const fn chain_id(&self) -> Option<char> {
        self.chain_id
    }

    /// The residue sequence number, or `None` when blank.
    pub const fn residue_sequence(&self) -> Option<i32> {
        self.residue_sequence
    }

    /// The insertion code, or `None` when blank.
    pub const fn insertion_code(&self) -> Option<char> {
        self.insertion_code
    }

    /// The number of coordinate records before this one; the last of them is
    /// the record whose chain this one terminates.
    pub const fn preceding_atoms(&self) -> usize {
        self.preceding_atoms
    }

    /// The serial number of the enclosing `MODEL`, if the entry has models.
    pub const fn model(&self) -> Option<u32> {
        self.model
    }

    /// The record's source line.
    pub const fn location(&self) -> SourceLocation {
        self.location
    }
}

/// A `MODEL` record, which opens one coordinate model.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PdbModel {
    serial: u32,
    location: SourceLocation,
}

impl PdbModel {
    /// The model serial number.
    pub const fn serial(&self) -> u32 {
        self.serial
    }

    /// The record's source line.
    pub const fn location(&self) -> SourceLocation {
        self.location
    }
}

/// A `CONECT` record: the atoms bonded to one atom, by serial number.
///
/// The record states connectivity without bond orders. By a widespread
/// convention, a partner listed more than once within one model has a
/// multiple bond.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PdbConect {
    serial: u32,
    bonded: Vec<u32>,
    model: Option<u32>,
    location: SourceLocation,
}

impl PdbConect {
    /// The serial number of the atom whose bonds the record lists.
    pub const fn serial(&self) -> u32 {
        self.serial
    }

    /// The serial number of the `MODEL` whose block holds the record, or
    /// that last closed before it, as writers that repeat `CONECT` records
    /// after each model place them; `None` before any `MODEL`.
    pub const fn model(&self) -> Option<u32> {
        self.model
    }

    /// Serial numbers of the bonded atoms, in column order.
    pub fn bonded(&self) -> &[u32] {
        &self.bonded
    }

    /// The record's source line.
    pub const fn location(&self) -> SourceLocation {
        self.location
    }
}

/// One atom or residue a `LINK` or `SSBOND` record names.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PdbPartner {
    atom_name: Option<String>,
    alternate_location: Option<char>,
    residue_name: String,
    chain_id: Option<char>,
    residue_sequence: i32,
    insertion_code: Option<char>,
    symmetry: Option<String>,
}

impl PdbPartner {
    /// The atom name; `SSBOND` records name residues only.
    pub fn atom_name(&self) -> Option<&str> {
        self.atom_name.as_deref()
    }

    /// The alternate-location indicator, or `None` when blank; always `None`
    /// for `SSBOND` partners.
    pub const fn alternate_location(&self) -> Option<char> {
        self.alternate_location
    }

    /// The residue name.
    pub fn residue_name(&self) -> &str {
        &self.residue_name
    }

    /// The chain identifier, or `None` when blank.
    pub const fn chain_id(&self) -> Option<char> {
        self.chain_id
    }

    /// The residue sequence number.
    pub const fn residue_sequence(&self) -> i32 {
        self.residue_sequence
    }

    /// The insertion code, or `None` when blank.
    pub const fn insertion_code(&self) -> Option<char> {
        self.insertion_code
    }

    /// The crystallographic symmetry operator, such as `1555` for identity.
    pub fn symmetry(&self) -> Option<&str> {
        self.symmetry.as_deref()
    }
}

/// A `LINK` record: a covalent or coordination bond between residues.
#[derive(Debug, Clone, PartialEq)]
pub struct PdbLink {
    partners: [PdbPartner; 2],
    distance: Option<f64>,
    location: SourceLocation,
}

impl PdbLink {
    /// The two linked atoms, in column order.
    pub const fn partners(&self) -> &[PdbPartner; 2] {
        &self.partners
    }

    /// The stated link distance in ångström.
    pub const fn distance(&self) -> Option<f64> {
        self.distance
    }

    /// The record's source line.
    pub const fn location(&self) -> SourceLocation {
        self.location
    }
}

/// An `SSBOND` record: a disulfide bond between two cysteine residues.
#[derive(Debug, Clone, PartialEq)]
pub struct PdbSsbond {
    serial: Option<u32>,
    partners: [PdbPartner; 2],
    distance: Option<f64>,
    location: SourceLocation,
}

impl PdbSsbond {
    /// The serial number, or `None` when blank.
    pub const fn serial(&self) -> Option<u32> {
        self.serial
    }

    /// The two bonded cysteine residues, in column order.
    pub const fn partners(&self) -> &[PdbPartner; 2] {
        &self.partners
    }

    /// The stated disulfide distance in ångström.
    pub const fn distance(&self) -> Option<f64> {
        self.distance
    }

    /// The record's source line.
    pub const fn location(&self) -> SourceLocation {
        self.location
    }
}

/// A `CRYST1` record: the unit cell and space group of a crystal structure.
/// Entries without a crystal lattice record a 1 Å cube in space group P 1.
#[derive(Debug, Clone, PartialEq)]
pub struct PdbCryst1 {
    lengths: [Option<f64>; 3],
    angles: [Option<f64>; 3],
    space_group: Option<String>,
    z: Option<u32>,
    location: SourceLocation,
}

impl PdbCryst1 {
    /// The cell edges a, b, and c in ångström.
    pub const fn lengths(&self) -> [Option<f64>; 3] {
        self.lengths
    }

    /// The cell angles alpha, beta, and gamma in degrees.
    pub const fn angles(&self) -> [Option<f64>; 3] {
        self.angles
    }

    /// The Hermann-Mauguin space-group symbol, such as `P 21 21 21`.
    pub fn space_group(&self) -> Option<&str> {
        self.space_group.as_deref()
    }

    /// The number of polymer chains in the unit cell.
    pub const fn z(&self) -> Option<u32> {
        self.z
    }

    /// The record's source line.
    pub const fn location(&self) -> SourceLocation {
        self.location
    }
}

/// A record kept verbatim, such as `HEADER`, `REMARK`, or `SEQRES`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PdbRecord {
    name: String,
    text: String,
    location: SourceLocation,
}

impl PdbRecord {
    /// The record name: columns 1-6 without trailing blanks.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// The whole line.
    pub fn text(&self) -> &str {
        &self.text
    }

    /// The record's source line.
    pub const fn location(&self) -> SourceLocation {
        self.location
    }
}

/// One `REMARK 350` biomolecule: the chains and `BIOMT` operators of one
/// stated biological assembly. Its lines stay in
/// [`PdbDocument::other_records`].
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct PdbBiomolecule {
    pub(crate) id: String,
    /// `AUTHOR DETERMINED BIOLOGICAL UNIT`, as stated.
    pub(crate) author_unit: Option<String>,
    /// `SOFTWARE DETERMINED QUATERNARY STRUCTURE`, as stated.
    pub(crate) software_unit: Option<String>,
    pub(crate) generators: Vec<PdbBiomoleculeGenerator>,
    /// The `BIOMOLECULE` line.
    pub(crate) location: SourceLocation,
}

/// The chains one `APPLY THE FOLLOWING TO CHAINS` statement lists, with its
/// `AND CHAINS` lines, and the `BIOMT` operators that follow it.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct PdbBiomoleculeGenerator {
    pub(crate) chains: Vec<String>,
    /// Operators by serial, in source order: each `BIOMT1` to `BIOMT3` row's
    /// matrix entries and translation, or `None` for a row that is missing
    /// or not four numbers.
    pub(crate) operators: Vec<(String, [Option<[f64; 4]>; 3])>,
}

/// One parsed PDB entry: its records, typed where interpretation reads them.
///
/// ```
/// use kekule::pdb::{self, PdbAtomKind, PdbParseOptions};
///
/// let entry = "\
/// HETATM    1  O   HOH A 101      11.104   6.134  -6.504  1.00 20.00           O
/// HETATM    2 ZN    ZN A 102       1.000   2.000   3.000  0.50 30.00          ZN2+
/// END
/// ";
/// let document = pdb::parse_str(entry, PdbParseOptions::default())?;
/// let atoms = document.atoms();
/// assert_eq!(atoms.len(), 2);
/// let (water, zinc) = (&atoms[0], &atoms[1]);
/// assert_eq!(water.kind(), PdbAtomKind::Hetatm);
/// assert_eq!((water.name(), water.residue_name()), ("O", "HOH"));
/// assert_eq!((water.chain_id(), water.residue_sequence()), (Some('A'), 101));
/// assert_eq!(water.position().x, 11.104);
/// assert_eq!((zinc.element(), zinc.formal_charge()), (Some("ZN"), Some(2)));
/// assert_eq!(zinc.occupancy(), Some(0.5));
/// assert_eq!(document.models().len(), 0);
/// assert_eq!(document.other_records().len(), 0);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct PdbDocument {
    id_code: Option<String>,
    cryst1: Option<PdbCryst1>,
    models: Vec<PdbModel>,
    atoms: Vec<PdbAtom>,
    ter_records: Vec<PdbTer>,
    conect_records: Vec<PdbConect>,
    link_records: Vec<PdbLink>,
    ssbond_records: Vec<PdbSsbond>,
    other_records: Vec<PdbRecord>,
    biomolecules: Vec<PdbBiomolecule>,
    hexadecimal_numbers: Vec<(NumberField, SourceLocation)>,
}

impl PdbDocument {
    /// The entry's ID code, from columns 63-66 of its `HEADER` record.
    pub fn id_code(&self) -> Option<&str> {
        self.id_code.as_deref()
    }

    /// The entry's `CRYST1` record, if any.
    pub fn cryst1(&self) -> Option<&PdbCryst1> {
        self.cryst1.as_ref()
    }

    /// `MODEL` records in source order; empty for a single-model entry.
    pub fn models(&self) -> &[PdbModel] {
        &self.models
    }

    /// `ATOM` and `HETATM` records in source order.
    pub fn atoms(&self) -> &[PdbAtom] {
        &self.atoms
    }

    /// `TER` records in source order.
    pub fn ter_records(&self) -> &[PdbTer] {
        &self.ter_records
    }

    /// `CONECT` records in source order.
    pub fn conect_records(&self) -> &[PdbConect] {
        &self.conect_records
    }

    /// `LINK` records in source order.
    pub fn link_records(&self) -> &[PdbLink] {
        &self.link_records
    }

    /// `SSBOND` records in source order.
    pub fn ssbond_records(&self) -> &[PdbSsbond] {
        &self.ssbond_records
    }

    /// Every other record, verbatim and in source order.
    pub fn other_records(&self) -> &[PdbRecord] {
        &self.other_records
    }

    /// The biomolecules of the `REMARK 350` records, in source order.
    pub(crate) fn biomolecules(&self) -> &[PdbBiomolecule] {
        &self.biomolecules
    }

    /// The coordinate records from which atom serial numbers or residue
    /// numbers read as hexadecimal, in source order.
    ///
    /// VMD writes serial numbers above 99,999 and residue numbers above 9,999
    /// as lower-case hexadecimal in the same columns, such as `186a0` for
    /// 100,000 and `2710` for 10,000. A field reads so only where the
    /// numbering proves it: the decimal reading is invalid or goes back,
    /// while the hexadecimal one continues the previous record's number by
    /// one or two. Later fields of that kind then read as hexadecimal while
    /// they do not go back, within the `MODEL` block. `CONECT` serial numbers
    /// read as hexadecimal when only that reading names an atom.
    pub fn hexadecimal_numbers(&self) -> &[(NumberField, SourceLocation)] {
        &self.hexadecimal_numbers
    }

    /// Interprets one selected coordinate model under the model,
    /// alternate-location, and connectivity policy of `options`.
    ///
    /// # Errors
    ///
    /// An interpretation [`FormatError`] in [`Format::Pdb`], with the kinds
    /// [`MmcifDocument::interpret`](crate::mmcif::MmcifDocument::interpret) lists:
    /// for example [`Inconsistent`](DiagnosticKind::Inconsistent) when the
    /// entry has several models under
    /// [`ModelSelection::RequireSingle`](crate::io::ModelSelection::RequireSingle),
    /// and always under
    /// [`EntityMetadataPolicy::RequireDeclared`](crate::io::EntityMetadataPolicy::RequireDeclared),
    /// since PDB entries declare no entity types.
    pub fn interpret(
        &self,
        options: StructureInterpretOptions,
    ) -> Result<StructureInterpretation, FormatError> {
        interpret_pdb(self, options).map_err(pdb)
    }

    /// Interprets the coordinate models that `options` selects, by default
    /// all of them, as an unordered structure set with one provenance and one
    /// report per geometry.
    /// The set has no weights or clusters;
    /// [`Weights::equal`](crate::statistics::Weights::equal) weighs its
    /// models the same. Occupancy is not converted into a weight.
    ///
    /// # Errors
    ///
    /// As
    /// [`MmcifDocument::interpret_structure_set`](crate::mmcif::MmcifDocument::interpret_structure_set),
    /// in [`Format::Pdb`].
    pub fn interpret_structure_set(
        &self,
        options: StructureSetInterpretOptions,
    ) -> Result<StructureSetInterpretation, FormatError> {
        interpret_pdb_structure_set(self, options).map_err(pdb)
    }

    /// Interprets explicit model and alternate-location selections, in the
    /// supplied order, as a structure set, as
    /// [`Self::interpret_structure_set`] gives one. Atom identities, chemistry,
    /// and topology layout must agree between selections.
    ///
    /// # Errors
    ///
    /// As
    /// [`MmcifDocument::interpret_conformations`](crate::mmcif::MmcifDocument::interpret_conformations),
    /// in [`Format::Pdb`].
    pub fn interpret_conformations(
        &self,
        selections: &[StructureInterpretOptions],
    ) -> Result<StructureSetInterpretation, FormatError> {
        interpret_pdb_conformations(self, selections).map_err(pdb)
    }

    /// Residues with alternate locations, by the identities that
    /// [`AltLocSelection`](crate::io::AltLocSelection) overrides use.
    ///
    /// # Errors
    ///
    /// An interpretation [`FormatError`] in [`Format::Pdb`] when the
    /// coordinate records cannot be read as residues, as for
    /// [`Self::interpret`].
    pub fn alternate_locations(&self) -> Result<Vec<AltLocResidue>, FormatError> {
        pdb_alternate_locations(self).map_err(pdb)
    }
}

/// Relabels an error of the shared macromolecular pipeline as a PDB error.
fn pdb(error: FormatError) -> FormatError {
    error.in_format(Format::Pdb)
}

pub(crate) fn parse_pdb_reader(
    reader: impl std::io::Read,
    options: PdbParseOptions,
) -> Result<PdbDocument, FormatError> {
    let input = read_bounded(reader, options.max_input_bytes, Format::Pdb)
        .map_err(|error| error.at(SourceLocation::at_line(1)))?;
    parse_pdb_str(&input, options)
}

pub(crate) fn parse_pdb_str(
    input: &str,
    options: PdbParseOptions,
) -> Result<PdbDocument, FormatError> {
    if input.len() > options.max_input_bytes {
        let limit = LimitExceeded::new(Resource::InputBytes, options.max_input_bytes, input.len());
        return Err(pdb_parse_error(
            DiagnosticKind::Limit,
            SourceLocation::at_line(1),
            format!("The input exceeds its {}.", limit.describe()),
        )
        .exceeding(limit));
    }
    let mut parser = Parser::default();
    // Every terminator (`\r\n`, `\r`, `\n`) ends one line.
    let lines = input
        .split('\n')
        .flat_map(|chunk| chunk.strip_suffix('\r').unwrap_or(chunk).split('\r'));
    for (index, line) in lines.enumerate() {
        parser.line(line, index + 1, options)?;
    }
    Ok(parser.finish())
}

#[derive(Default)]
struct Parser {
    document: Option<PdbDocument>,
    model: Option<u32>,
    /// The model whose block last closed.
    closed_model: Option<u32>,
    model_serials: BTreeSet<u32>,
    /// The first coordinate record outside a model, if any.
    unmodelled_atom: Option<usize>,
    serials: Numbering,
    residues: Numbering,
    /// The first atom serial number read as hexadecimal, if any.
    first_hexadecimal_serial: Option<i64>,
    /// The serial numbers of the coordinate records so far, built when a
    /// `CONECT` record needs them in an entry with hexadecimal serials.
    known_serials: Option<(usize, HashSet<u32>)>,
    ended: bool,
}

impl Parser {
    fn document(&mut self) -> &mut PdbDocument {
        self.document.get_or_insert_with(|| PdbDocument {
            id_code: None,
            cryst1: None,
            models: Vec::new(),
            atoms: Vec::new(),
            ter_records: Vec::new(),
            conect_records: Vec::new(),
            link_records: Vec::new(),
            ssbond_records: Vec::new(),
            other_records: Vec::new(),
            biomolecules: Vec::new(),
            hexadecimal_numbers: Vec::new(),
        })
    }

    /// Decodes the serial number in columns 7-11 and the residue number in
    /// columns 23-26 of a coordinate or `TER` record, recording where
    /// hexadecimal numbering starts.
    fn numbers(
        &mut self,
        fields: &Fields<'_>,
        residue_required: bool,
    ) -> Result<(Option<u32>, Option<i32>), FormatError> {
        let at_line = SourceLocation::at_line(fields.number);
        let serial = if fields.is_overflow(7, 11) {
            None
        } else {
            let (value, began) = self
                .serials
                .decode(fields.text(7, 11), 5)
                .map_err(|()| fields.invalid(7, 11, "atom serial number"))?;
            if began {
                self.first_hexadecimal_serial
                    .get_or_insert(value.expect("a hexadecimal number is stated"));
                self.document()
                    .hexadecimal_numbers
                    .push((NumberField::AtomSerial, at_line));
            }
            value
                .map(|value| {
                    u32::try_from(value).map_err(|_| fields.invalid(7, 11, "atom serial number"))
                })
                .transpose()?
        };
        let (residue, began) = self
            .residues
            .decode(fields.text(23, 26), 4)
            .map_err(|()| fields.invalid(23, 26, "residue sequence number"))?;
        if began {
            self.document()
                .hexadecimal_numbers
                .push((NumberField::ResidueNumber, at_line));
        }
        let residue = residue
            .map(|value| {
                i32::try_from(value).map_err(|_| fields.invalid(23, 26, "residue sequence number"))
            })
            .transpose()?;
        if residue_required && residue.is_none() {
            return Err(fields.error(23, "The residue sequence number is missing."));
        }
        Ok((serial, residue))
    }

    /// Decodes one `CONECT` serial number. In an entry whose atom serial
    /// numbers turned hexadecimal, a field reads as hexadecimal when only
    /// that reading names a coordinate record.
    fn conect_serial(
        &mut self,
        fields: &Fields<'_>,
        first: usize,
    ) -> Result<Option<u32>, FormatError> {
        let last = first + 4;
        let what = "CONECT serial number";
        let field = fields.text(first, last);
        let invalid = || fields.invalid(first, last, what);
        let standard = hybrid36(field, 5);
        let hexadecimal = self
            .first_hexadecimal_serial
            .and_then(|start| vmd_hexadecimal(field, 5).filter(|&value| value >= start));
        let Some(hexadecimal) = hexadecimal else {
            return standard
                .map_err(|()| invalid())?
                .map(|value| u32::try_from(value).map_err(|_| invalid()))
                .transpose();
        };
        let hexadecimal = u32::try_from(hexadecimal).map_err(|_| invalid())?;
        let Ok(Some(decimal)) = standard else {
            return Ok(Some(hexadecimal));
        };
        let atoms = self
            .document
            .as_ref()
            .map_or(&[][..], |document| &document.atoms[..]);
        let count = atoms.len();
        let known = match &mut self.known_serials {
            Some((seen, serials)) if *seen == count => serials,
            slot => {
                let serials = atoms.iter().filter_map(PdbAtom::serial).collect();
                &mut slot.insert((count, serials)).1
            }
        };
        let decimal = u32::try_from(decimal).ok();
        match (
            decimal.filter(|value| known.contains(value)),
            known.contains(&hexadecimal),
        ) {
            (Some(_), true) => Err(fields.error(
                first,
                format!(
                    "The CONECT serial number {:?} names atom {} or atom {hexadecimal}.",
                    field.trim(),
                    decimal.expect("a known decimal serial")
                ),
            )),
            (None, true) => Ok(Some(hexadecimal)),
            _ => decimal.map(Some).ok_or_else(invalid),
        }
    }

    fn finish(mut self) -> PdbDocument {
        self.document();
        self.document.expect("document exists")
    }

    fn line(
        &mut self,
        line: &str,
        number: usize,
        options: PdbParseOptions,
    ) -> Result<(), FormatError> {
        if line.trim().is_empty() {
            return Ok(());
        }
        let at_line = SourceLocation::at_line(number);
        if self.ended {
            return Err(pdb_parse_error(
                DiagnosticKind::Unsupported,
                at_line,
                "Content follows the END record. Split concatenated entries before parsing.",
            ));
        }
        let end = (0..=line.len().min(6))
            .rev()
            .find(|&index| line.is_char_boundary(index))
            .unwrap_or(0);
        let name = line[..end].trim_end();
        let typed = matches!(
            name,
            "CRYST1"
                | "ATOM"
                | "HETATM"
                | "TER"
                | "MODEL"
                | "ENDMDL"
                | "CONECT"
                | "LINK"
                | "SSBOND"
        );
        if typed && !line.is_ascii() {
            return Err(pdb_parse_error(
                DiagnosticKind::Syntax,
                at_line,
                format!("The {name} record contains non-ASCII text."),
            ));
        }
        let fields = Fields { line, number };
        match name {
            "CRYST1" => {
                let record = fields.cryst1()?;
                let document = self.document();
                if document.cryst1.is_some() {
                    return Err(pdb_parse_error(
                        DiagnosticKind::Inconsistent,
                        at_line,
                        "The CRYST1 record appears twice.",
                    ));
                }
                document.cryst1 = Some(record);
            }
            "ATOM" | "HETATM" => {
                if self.model.is_none() && !self.model_serials.is_empty() {
                    return Err(pdb_parse_error(
                        DiagnosticKind::Syntax,
                        at_line,
                        "A coordinate record lies outside a MODEL block.",
                    ));
                }
                if self.model.is_none() {
                    self.unmodelled_atom.get_or_insert(number);
                }
                let kind = if name == "ATOM" {
                    PdbAtomKind::Atom
                } else {
                    PdbAtomKind::Hetatm
                };
                let (serial, sequence) = self.numbers(&fields, true)?;
                let atom = fields.atom(
                    kind,
                    serial,
                    sequence.expect("a required residue number"),
                    self.model,
                )?;
                let document = self.document();
                if document.atoms.len() >= options.max_atom_records {
                    let limit =
                        LimitExceeded::first_beyond(Resource::Atoms, options.max_atom_records);
                    return Err(pdb_parse_error(
                        DiagnosticKind::Limit,
                        at_line,
                        format!("The coordinate records exceed their {}.", limit.describe()),
                    )
                    .exceeding(limit));
                }
                document.atoms.push(atom);
            }
            "TER" => {
                let model = self.model;
                let (serial, sequence) = self.numbers(&fields, false)?;
                let document = self.document();
                let ter = fields.ter(serial, sequence, document.atoms.len(), model);
                document.ter_records.push(ter);
            }
            "MODEL" => {
                if self.model.is_some() {
                    return Err(pdb_parse_error(
                        DiagnosticKind::Syntax,
                        at_line,
                        "A MODEL record opens inside an open MODEL block.",
                    ));
                }
                if let Some(line) = self.unmodelled_atom {
                    return Err(pdb_parse_error(
                        DiagnosticKind::Syntax,
                        SourceLocation::at_line(line),
                        "A coordinate record lies outside a MODEL block.",
                    ));
                }
                let serial = fields.model_serial()?;
                if !self.model_serials.insert(serial) {
                    return Err(pdb_parse_error(
                        DiagnosticKind::Inconsistent,
                        at_line,
                        format!("MODEL serial number {serial} appears twice."),
                    ));
                }
                self.model = Some(serial);
                // Each model numbers its records afresh.
                self.serials = Numbering::default();
                self.residues = Numbering::default();
                self.document().models.push(PdbModel {
                    serial,
                    location: at_line,
                });
            }
            "ENDMDL" => {
                let Some(model) = self.model.take() else {
                    return Err(pdb_parse_error(
                        DiagnosticKind::Syntax,
                        at_line,
                        "An ENDMDL record has no open MODEL block.",
                    ));
                };
                self.closed_model = Some(model);
            }
            "CONECT" => {
                let serial = self
                    .conect_serial(&fields, 7)?
                    .ok_or_else(|| fields.error(7, "The CONECT serial number is missing."))?;
                let mut bonded = Vec::new();
                // Columns 32-61 held hydrogen bonds and salt bridges in older
                // versions of the format; they are not bonds and are not read.
                for first in [12, 17, 22, 27] {
                    if let Some(partner) = self.conect_serial(&fields, first)? {
                        bonded.push(partner);
                    }
                }
                let model = self.model.or(self.closed_model);
                self.document().conect_records.push(PdbConect {
                    serial,
                    bonded,
                    model,
                    location: at_line,
                });
            }
            "LINK" => {
                let record = fields.link()?;
                self.document().link_records.push(record);
            }
            "SSBOND" => {
                let record = fields.ssbond()?;
                self.document().ssbond_records.push(record);
            }
            "END" => self.ended = true,
            _ => {
                let document = self.document();
                if name == "HEADER" && document.id_code.is_none() {
                    let code = fields.text(63, 66).trim();
                    if !code.is_empty() {
                        document.id_code = Some(code.to_owned());
                    }
                }
                if name == "REMARK" && fields.text(8, 10).trim() == "350" {
                    remark_350(&mut document.biomolecules, &fields, at_line);
                }
                document.other_records.push(PdbRecord {
                    name: name.to_owned(),
                    text: line.to_owned(),
                    location: at_line,
                });
            }
        }
        Ok(())
    }
}

/// Adds one `REMARK 350` line to the biomolecules: a `BIOMOLECULE` line
/// starts one, an `APPLY THE FOLLOWING TO CHAINS` line, or `IN ADDITION
/// APPLY THE FOLLOWING TO CHAINS`, starts a generator in it, and `BIOMT`
/// rows add to the generator's operators. Other lines, and
/// lines before the first `BIOMOLECULE`, describe nothing read here.
fn remark_350(
    biomolecules: &mut Vec<PdbBiomolecule>,
    fields: &Fields<'_>,
    location: SourceLocation,
) {
    let text = fields.text(11, fields.line.len()).trim();
    if let Some(id) = text.strip_prefix("BIOMOLECULE:") {
        biomolecules.push(PdbBiomolecule {
            id: id.trim().to_owned(),
            author_unit: None,
            software_unit: None,
            generators: Vec::new(),
            location,
        });
        return;
    }
    let Some(biomolecule) = biomolecules.last_mut() else {
        return;
    };
    let stated = |value: &str| Some(value.trim().to_owned()).filter(|value| !value.is_empty());
    let chains = |list: &str| {
        list.split(',')
            .map(str::trim)
            .filter(|chain| !chain.is_empty())
            .map(str::to_owned)
            .collect::<Vec<_>>()
    };
    if let Some(unit) = text.strip_prefix("AUTHOR DETERMINED BIOLOGICAL UNIT:") {
        biomolecule.author_unit = stated(unit);
    } else if let Some(unit) = text.strip_prefix("SOFTWARE DETERMINED QUATERNARY STRUCTURE:") {
        biomolecule.software_unit = stated(unit);
    } else if let Some(list) = text
        .strip_prefix("APPLY THE FOLLOWING TO CHAINS:")
        .or_else(|| text.strip_prefix("IN ADDITION APPLY THE FOLLOWING TO CHAINS:"))
    {
        biomolecule.generators.push(PdbBiomoleculeGenerator {
            chains: chains(list),
            operators: Vec::new(),
        });
    } else if let Some(list) = text.strip_prefix("AND CHAINS:") {
        if let Some(generator) = biomolecule.generators.last_mut() {
            generator.chains.extend(chains(list));
        }
    } else if let Some((row, rest)) = ["BIOMT1", "BIOMT2", "BIOMT3"]
        .iter()
        .enumerate()
        .find_map(|(row, name)| Some((row, text.strip_prefix(name)?)))
    {
        let mut tokens = rest.split_whitespace();
        let Some(serial) = tokens.next() else {
            return;
        };
        // The matrix row and the shift; columns 69-80 may hold other text.
        let numbers = tokens
            .take(4)
            .map(|token| token.parse::<f64>().ok())
            .collect::<Option<Vec<_>>>()
            .and_then(|numbers| <[f64; 4]>::try_from(numbers).ok());
        if biomolecule.generators.is_empty() {
            biomolecule.generators.push(PdbBiomoleculeGenerator {
                chains: Vec::new(),
                operators: Vec::new(),
            });
        }
        let operators = &mut biomolecule
            .generators
            .last_mut()
            .expect("a generator exists")
            .operators;
        match operators.last_mut() {
            Some((last, rows)) if last == serial => rows[row] = numbers,
            _ => {
                let mut rows = [None; 3];
                rows[row] = numbers;
                operators.push((serial.to_owned(), rows));
            }
        }
    }
}

/// The fixed columns of one ASCII record line, numbered from 1 as the format
/// specification numbers them.
struct Fields<'a> {
    line: &'a str,
    number: usize,
}

impl<'a> Fields<'a> {
    /// Columns `first..=last`, truncated where the line ends.
    fn text(&self, first: usize, last: usize) -> &'a str {
        let end = last.min(self.line.len());
        if first > end {
            return "";
        }
        self.line.get(first - 1..end).unwrap_or("")
    }

    fn character(&self, column: usize) -> Option<char> {
        self.text(column, column)
            .chars()
            .next()
            .filter(|character| *character != ' ')
    }

    fn error(&self, column: usize, message: impl Into<String>) -> FormatError {
        pdb_parse_error(
            DiagnosticKind::InvalidValue,
            SourceLocation::at_column(self.number, column),
            message,
        )
    }

    /// The value in columns `first` to `last` is not a valid `what`.
    fn invalid(&self, first: usize, last: usize, what: &str) -> FormatError {
        self.error(
            first,
            format!("The {what} {:?} is invalid.", self.text(first, last).trim()),
        )
    }

    fn optional_text(&self, first: usize, last: usize) -> Option<String> {
        let text = self.text(first, last).trim();
        (!text.is_empty()).then(|| text.to_owned())
    }

    fn integer(&self, first: usize, last: usize, what: &str) -> Result<Option<i64>, FormatError> {
        hybrid36(self.text(first, last), last - first + 1)
            .map_err(|()| self.invalid(first, last, what))
    }

    /// Whether columns `first..=last` are blank or filled with asterisks, as
    /// some writers fill an overflowing serial number.
    fn is_overflow(&self, first: usize, last: usize) -> bool {
        self.text(first, last)
            .trim()
            .bytes()
            .all(|byte| byte == b'*')
    }

    fn serial(&self, first: usize, last: usize, what: &str) -> Result<Option<u32>, FormatError> {
        if self.is_overflow(first, last) {
            return Ok(None);
        }
        self.integer(first, last, what)?
            .map(|value| u32::try_from(value).map_err(|_| self.invalid(first, last, what)))
            .transpose()
    }

    fn sequence(&self, first: usize, last: usize) -> Result<Option<i32>, FormatError> {
        self.integer(first, last, "residue sequence number")?
            .map(|value| {
                i32::try_from(value)
                    .map_err(|_| self.invalid(first, last, "residue sequence number"))
            })
            .transpose()
    }

    fn required_sequence(&self, first: usize, last: usize) -> Result<i32, FormatError> {
        self.sequence(first, last)?
            .ok_or_else(|| self.error(first, "The residue sequence number is missing."))
    }

    fn real(&self, first: usize, last: usize, what: &str) -> Result<Option<f64>, FormatError> {
        let text = self.text(first, last).trim();
        if text.is_empty() {
            return Ok(None);
        }
        match text.parse::<f64>() {
            Ok(value) if value.is_finite() => Ok(Some(value)),
            _ => Err(self.invalid(first, last, what)),
        }
    }

    fn coordinate(&self, first: usize, axis: &str) -> Result<f64, FormatError> {
        self.real(first, first + 7, &format!("{axis} coordinate"))?
            .ok_or_else(|| self.error(first, format!("The {axis} coordinate is missing.")))
    }

    /// A coordinate record with its decoded serial and residue numbers.
    fn atom(
        &self,
        kind: PdbAtomKind,
        serial: Option<u32>,
        residue_sequence: i32,
        model: Option<u32>,
    ) -> Result<PdbAtom, FormatError> {
        let name_field = format!("{:<4}", self.text(13, 16));
        if name_field.trim().is_empty() {
            return Err(self.error(13, "The atom name is missing."));
        }
        let (formal_charge, unsigned_charge) = self.charge()?;
        Ok(PdbAtom {
            kind,
            serial,
            name_field,
            alternate_location: self.character(17),
            residue_name: self.text(18, 21).trim().to_owned(),
            chain_id: self.character(22),
            residue_sequence,
            insertion_code: self.character(27),
            position: Point3::new(
                self.coordinate(31, "x")?,
                self.coordinate(39, "y")?,
                self.coordinate(47, "z")?,
            ),
            occupancy: self.real(55, 60, "occupancy")?,
            temperature_factor: self.real(61, 66, "temperature factor")?,
            segment_id: self.optional_text(73, 76),
            element: self.optional_text(77, 78),
            formal_charge,
            unsigned_charge,
            model,
            location: SourceLocation::at_line(self.number),
        })
    }

    /// A charge such as `2+` or `1-`, whose sign may also lead, and whether
    /// it lacks a sign. A zero needs none; another digit without one is
    /// positive.
    fn charge(&self) -> Result<(Option<i8>, bool), FormatError> {
        let text = self.text(79, 80).trim();
        if text.is_empty() {
            return Ok((None, false));
        }
        let (digit, sign) = match text.as_bytes() {
            [digit, sign @ (b'+' | b'-')] | [sign @ (b'+' | b'-'), digit]
                if digit.is_ascii_digit() =>
            {
                (digit - b'0', Some(*sign))
            }
            [digit] if digit.is_ascii_digit() => (digit - b'0', None),
            _ => return Err(self.error(79, format!("The charge {text:?} is invalid."))),
        };
        let magnitude = i8::try_from(digit).expect("one digit");
        let charge = if sign == Some(b'-') {
            -magnitude
        } else {
            magnitude
        };
        Ok((Some(charge), sign.is_none() && magnitude != 0))
    }

    fn cryst1(&self) -> Result<PdbCryst1, FormatError> {
        Ok(PdbCryst1 {
            lengths: [
                self.real(7, 15, "cell length a")?,
                self.real(16, 24, "cell length b")?,
                self.real(25, 33, "cell length c")?,
            ],
            angles: [
                self.real(34, 40, "cell angle alpha")?,
                self.real(41, 47, "cell angle beta")?,
                self.real(48, 54, "cell angle gamma")?,
            ],
            space_group: self.optional_text(56, 66),
            z: self
                .integer(67, 70, "Z value")?
                .map(|value| u32::try_from(value).map_err(|_| self.invalid(67, 70, "Z value")))
                .transpose()?,
            location: SourceLocation::at_line(self.number),
        })
    }

    /// A `TER` record with its decoded serial and residue numbers.
    fn ter(
        &self,
        serial: Option<u32>,
        residue_sequence: Option<i32>,
        preceding_atoms: usize,
        model: Option<u32>,
    ) -> PdbTer {
        PdbTer {
            serial,
            residue_name: self.optional_text(18, 21),
            chain_id: self.character(22),
            residue_sequence,
            insertion_code: self.character(27),
            preceding_atoms,
            model,
            location: SourceLocation::at_line(self.number),
        }
    }

    fn model_serial(&self) -> Result<u32, FormatError> {
        // The serial belongs in columns 11-14; writers vary its alignment.
        let text = self.text(7, self.line.len()).trim();
        text.parse::<u32>()
            .map_err(|_| self.error(7, format!("The MODEL serial number {text:?} is invalid.")))
    }

    fn partner(&self, columns: PartnerColumns) -> Result<PdbPartner, FormatError> {
        let residue_name = self
            .text(columns.residue_name, columns.residue_name + 3)
            .trim()
            .to_owned();
        if residue_name.is_empty() {
            return Err(self.error(columns.residue_name, "The residue name is missing."));
        }
        Ok(PdbPartner {
            atom_name: columns
                .atom_name
                .and_then(|first| self.optional_text(first, first + 3)),
            alternate_location: columns
                .atom_name
                .and_then(|first| self.character(first + 4)),
            residue_name,
            chain_id: self.character(columns.chain_id),
            residue_sequence: self
                .required_sequence(columns.residue_sequence, columns.residue_sequence + 3)?,
            insertion_code: self.character(columns.residue_sequence + 4),
            symmetry: self.optional_text(columns.symmetry, columns.symmetry + 5),
        })
    }

    fn link(&self) -> Result<PdbLink, FormatError> {
        let partners = [
            self.partner(PartnerColumns {
                atom_name: Some(13),
                residue_name: 18,
                chain_id: 22,
                residue_sequence: 23,
                symmetry: 60,
            })?,
            self.partner(PartnerColumns {
                atom_name: Some(43),
                residue_name: 48,
                chain_id: 52,
                residue_sequence: 53,
                symmetry: 67,
            })?,
        ];
        if partners.iter().any(|partner| partner.atom_name.is_none()) {
            return Err(self.error(13, "A LINK partner has no atom name."));
        }
        Ok(PdbLink {
            partners,
            distance: self.real(74, 78, "link distance")?,
            location: SourceLocation::at_line(self.number),
        })
    }

    fn ssbond(&self) -> Result<PdbSsbond, FormatError> {
        Ok(PdbSsbond {
            serial: self.serial(8, 10, "SSBOND serial number")?,
            partners: [
                self.partner(PartnerColumns {
                    atom_name: None,
                    residue_name: 12,
                    chain_id: 16,
                    residue_sequence: 18,
                    symmetry: 60,
                })?,
                self.partner(PartnerColumns {
                    atom_name: None,
                    residue_name: 26,
                    chain_id: 30,
                    residue_sequence: 32,
                    symmetry: 67,
                })?,
            ],
            distance: self.real(74, 78, "disulfide distance")?,
            location: SourceLocation::at_line(self.number),
        })
    }
}

/// First columns of one partner of a `LINK` or `SSBOND` record. The atom name
/// is followed by the alternate location, the sequence number by the
/// insertion code.
struct PartnerColumns {
    atom_name: Option<usize>,
    residue_name: usize,
    chain_id: usize,
    residue_sequence: usize,
    symmetry: usize,
}

/// Decodes a right-justified decimal or a hybrid-36 number of `width`
/// columns; blank fields are `None`.
///
/// Hybrid-36 continues the decimal range with base-36 numbers that begin
/// with an upper-case letter, then with ones that begin with a lower-case
/// letter, so a five-column field counts to 87,440,031.
fn hybrid36(field: &str, width: usize) -> Result<Option<i64>, ()> {
    let trimmed = field.trim();
    let Some(first) = trimmed.bytes().next() else {
        return Ok(None);
    };
    if first.is_ascii_digit() || first == b'-' || first == b'+' {
        return trimmed.parse::<i64>().map(Some).map_err(|_| ());
    }
    if field.len() != width || trimmed.len() != width {
        return Err(());
    }
    let upper = first.is_ascii_uppercase();
    if !upper && !first.is_ascii_lowercase() {
        return Err(());
    }
    let mut value = 0i64;
    for byte in field.bytes() {
        let digit = match byte {
            b'0'..=b'9' => byte - b'0',
            b'A'..=b'Z' if upper => byte - b'A' + 10,
            b'a'..=b'z' if !upper => byte - b'a' + 10,
            _ => return Err(()),
        };
        value = value * 36 + i64::from(digit);
    }
    let exponent = u32::try_from(width).map_err(|_| ())?;
    let span = 36i64.pow(exponent - 1);
    let decimal = 10i64.pow(exponent);
    Ok(Some(if upper {
        value - 10 * span + decimal
    } else {
        value + 16 * span + decimal
    }))
}

/// The value of a field of `width` lower-case hexadecimal digits beyond the
/// decimal range, as VMD writes serial and residue numbers too wide for
/// their columns; `None` for any other field.
fn vmd_hexadecimal(field: &str, width: usize) -> Option<i64> {
    if field.len() != width
        || !field
            .bytes()
            .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
    {
        return None;
    }
    let value = i64::from_str_radix(field, 16).ok()?;
    let decimal = 10i64.pow(u32::try_from(width).ok()?);
    (value >= decimal).then_some(value)
}

/// The numbering of one kind of field within a model: the last number read
/// and whether fields read as VMD hexadecimal.
#[derive(Debug, Default)]
struct Numbering {
    previous: Option<i64>,
    hexadecimal: bool,
}

impl Numbering {
    /// Decodes a field of `width` columns and whether it starts hexadecimal
    /// numbering; see [`PdbDocument::hexadecimal_numbers`].
    fn decode(&mut self, field: &str, width: usize) -> Result<(Option<i64>, bool), ()> {
        let hexadecimal = vmd_hexadecimal(field, width);
        let continues = |value: i64| self.previous.is_none_or(|previous| value >= previous);
        let (value, began) = match hexadecimal {
            Some(value) if self.hexadecimal && continues(value) => (Some(value), false),
            _ => {
                self.hexadecimal = false;
                let standard = hybrid36(field, width);
                let proven = hexadecimal.filter(|&value| {
                    self.previous.is_some_and(|previous| {
                        (1..=2).contains(&(value - previous))
                            && standard.map_or(true, |standard| {
                                standard.is_some_and(|standard| standard < previous)
                            })
                    })
                });
                match proven {
                    Some(value) => {
                        self.hexadecimal = true;
                        (Some(value), true)
                    }
                    None => (standard?, false),
                }
            }
        };
        if value.is_some() {
            self.previous = value;
        }
        Ok((value, began))
    }
}

#[cfg(test)]
mod tests;
