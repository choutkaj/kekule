//! Interprets XYZ frames as structures whose connectivity is inferred from
//! interatomic distances.
use std::collections::{BTreeSet, HashMap};
use std::fmt;

use crate::bond_orders::{
    assign_sites, BondOrderAssignment, BondOrderError, BondOrderIssue, BondOrderOptions, SiteAtom,
    SiteBond,
};
use crate::diagnostics::{
    counted, DiagnosticKind, Format, FormatError, FormatErrorDetail, Issue, LimitExceeded,
    Resource, Severity, SourceLocation, UnsupportedContent,
};
use crate::fixed_u32_id::FixedId;
use crate::math::{bounding_box, DisjointSets, Point3, PointGrid};
use crate::molecule::{Atom, AtomId, BondOrder, Element, ImplicitHydrogens, MoleculeEditor};
use crate::structure::{Geometry, Positions, Structure, StructureBuilder, StructureSet};
use crate::topology::{AtomSiteMetadata, InstanceAtomId, Topology, TopologyAtomIndex};
use crate::units::{Quantity, Unit, ANGSTROM};

use super::atom_line::element_of_token;
use super::{XyzAtom, XyzDocument, XyzFrame};
use crate::algorithms::is_metal;
use crate::io::macromolecular::connectivity::{
    covalent_bonding_radius, FALLBACK_COVALENT_RADIUS_ANGSTROM, MIN_COVALENT_BOND_DISTANCE_ANGSTROM,
};

/// The distance, in ångström, added to the sum of two covalent radii within
/// which two atoms always bond.
const FIRM_BOND_TOLERANCE_ANGSTROM: f64 = 0.3;
/// The distance, in ångström, added to the sum of two covalent radii within
/// which two non-metal atoms bond when their valences allow.
const LONG_BOND_TOLERANCE_ANGSTROM: f64 = 0.45;
/// The distance, in ångström, added to the sum of the covalent radii of a
/// metal and a carbon within which they bond.
const METAL_CARBON_BOND_TOLERANCE_ANGSTROM: f64 = 0.2;

/// Which frame [`XyzDocument::interpret`] interprets.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum XyzFrameSelection {
    /// The only frame; a document with several fails with
    /// [`DiagnosticKind::Inconsistent`].
    #[default]
    RequireSingle,
    /// The first frame in source order.
    First,
    /// The frame at this zero-based index.
    Index(usize),
}

/// Options shared by single-frame and structure set interpretation.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Common {
    length_unit: Unit,
    extra_columns: UnsupportedContent,
    max_atom_contacts: usize,
}

impl Default for Common {
    fn default() -> Self {
        Self {
            length_unit: ANGSTROM,
            extra_columns: UnsupportedContent::Reject,
            max_atom_contacts: DEFAULT_XYZ_MAX_ATOM_CONTACTS,
        }
    }
}

impl Common {
    fn with_length_unit(mut self, length_unit: Unit) -> Result<Self, FormatError> {
        if length_unit.dimension() != ANGSTROM.dimension() {
            return Err(option_error(format!(
                "The unit {length_unit} is not a length unit."
            )));
        }
        self.length_unit = length_unit;
        Ok(self)
    }

    fn with_max_atom_contacts(mut self, max_atom_contacts: usize) -> Result<Self, FormatError> {
        if max_atom_contacts == 0 {
            return Err(option_error("The contact limit is zero."));
        }
        self.max_atom_contacts = max_atom_contacts;
        Ok(self)
    }
}

fn option_error(message: impl Into<String>) -> FormatError {
    FormatError::interpret(Format::Xyz, DiagnosticKind::InvalidValue, message)
}

/// The largest coordinate magnitude, in ångström, that distance inference
/// indexes; larger ones fail rather than collapse into one grid cell.
const MAX_COORDINATE_ANGSTROM: f64 = 1.0e15;

/// The [`Default`] bound of [`XyzInterpretOptions::max_atom_contacts`].
///
/// No atom of a molecule or crystal has this many atoms within covalent
/// bonding distance, so reaching it means overlapping or corrupt coordinates.
pub const DEFAULT_XYZ_MAX_ATOM_CONTACTS: usize = 32;

macro_rules! common_options {
    () => {
        /// The length unit of the file's coordinates; ångström by default.
        pub const fn length_unit(&self) -> Unit {
            self.common.length_unit
        }

        /// Sets [`Self::length_unit`].
        ///
        /// # Errors
        ///
        /// A [`FormatError`] of kind [`DiagnosticKind::InvalidValue`] when
        /// `length_unit` is not a unit of length.
        pub fn with_length_unit(mut self, length_unit: Unit) -> Result<Self, FormatError> {
            self.common = self.common.with_length_unit(length_unit)?;
            Ok(self)
        }

        /// What happens to columns after the coordinates, such as extended
        /// XYZ per-atom properties, which Kekule does not interpret.
        /// [`UnsupportedContent::Reject`] by default;
        /// [`UnsupportedContent::Report`] omits them with one
        /// issue naming the atom lines.
        pub const fn extra_columns(&self) -> UnsupportedContent {
            self.common.extra_columns
        }

        /// Sets [`Self::extra_columns`].
        #[must_use]
        pub const fn with_extra_columns(mut self, extra_columns: UnsupportedContent) -> Self {
            self.common.extra_columns = extra_columns;
            self
        }

        /// The most atoms one atom may have within covalent bonding distance,
        /// bonded or too close to bond; [`DEFAULT_XYZ_MAX_ATOM_CONTACTS`] by
        /// default. It bounds the work of distance inference on overlapping
        /// coordinates.
        pub const fn max_atom_contacts(&self) -> usize {
            self.common.max_atom_contacts
        }

        /// Sets [`Self::max_atom_contacts`].
        ///
        /// # Errors
        ///
        /// A [`FormatError`] of kind [`DiagnosticKind::InvalidValue`] for zero.
        pub fn with_max_atom_contacts(
            mut self,
            max_atom_contacts: usize,
        ) -> Result<Self, FormatError> {
            self.common = self.common.with_max_atom_contacts(max_atom_contacts)?;
            Ok(self)
        }
    };
}

/// Options of [`XyzDocument::interpret`].
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct XyzInterpretOptions {
    frame: XyzFrameSelection,
    bond_orders: Option<BondOrderOptions>,
    common: Common,
}

impl XyzInterpretOptions {
    /// Which frame to interpret; [`XyzFrameSelection::RequireSingle`] by
    /// default.
    pub const fn frame(&self) -> XyzFrameSelection {
        self.frame
    }

    /// Sets [`Self::frame`].
    #[must_use]
    pub const fn with_frame(mut self, frame: XyzFrameSelection) -> Self {
        self.frame = frame;
        self
    }

    /// Whether, and how, bond orders, formal charges and hydrogen counts are
    /// perceived from the coordinates
    /// ([`bond_orders`](crate::bond_orders)); `None`, the default, leaves
    /// every bond single or dative and every atom neutral. The frame is
    /// assigned as a whole, so
    /// [`BondOrderOptions::total_charge`] is the charge of all its atoms. The
    /// report then says so in place of saying that the file states no bond
    /// orders or charges, and
    /// [`XyzInterpretationReport::bond_orders`] the assignment.
    pub const fn bond_orders(&self) -> Option<BondOrderOptions> {
        self.bond_orders
    }

    /// Sets [`Self::bond_orders`].
    #[must_use]
    pub const fn with_bond_orders(mut self, bond_orders: Option<BondOrderOptions>) -> Self {
        self.bond_orders = bond_orders;
        self
    }

    common_options!();
}

/// Options of [`XyzDocument::interpret_structure_set`].
#[derive(Debug, Clone, Default, PartialEq)]
pub struct XyzStructureSetInterpretOptions {
    frames: Option<Vec<usize>>,
    common: Common,
}

impl XyzStructureSetInterpretOptions {
    /// Zero-based indices of the frames to interpret, in geometry order;
    /// `None`, the default, selects every frame in source order.
    pub fn frames(&self) -> Option<&[usize]> {
        self.frames.as_deref()
    }

    /// Sets [`Self::frames`].
    ///
    /// # Errors
    ///
    /// A [`FormatError`] with
    /// [`FormatErrorDetail::EmptyModelSelection`] for `Some` of an empty list.
    pub fn with_frames(mut self, frames: Option<Vec<usize>>) -> Result<Self, FormatError> {
        if frames.as_ref().is_some_and(Vec::is_empty) {
            return Err(interpret_error(
                DiagnosticKind::Inconsistent,
                "The frame selection is empty.",
            )
            .with_detail(FormatErrorDetail::EmptyModelSelection));
        }
        self.frames = frames;
        Ok(self)
    }

    common_options!();
}

/// One bond inferred from an interatomic distance.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct XyzInferredBond {
    atoms: [TopologyAtomIndex; 2],
    order: BondOrder,
    distance: f64,
    cutoff: f64,
}

impl XyzInferredBond {
    /// The bonded atoms by dense index, which is their atom-line index in the
    /// frame, lower index first.
    pub const fn atoms(&self) -> [TopologyAtomIndex; 2] {
        self.atoms
    }

    /// [`BondOrder::Dative`] between a metal and a non-metal, otherwise
    /// [`BondOrder::Single`], or the order perceived from the coordinates
    /// under [`XyzInterpretOptions::bond_orders`].
    pub const fn order(&self) -> BondOrder {
        self.order
    }

    /// The interatomic distance.
    pub fn distance(&self) -> Quantity<f64> {
        Quantity::new(self.distance, ANGSTROM)
    }

    /// The bonding cutoff for the pair: the sum of both covalent radii and
    /// the pair's tolerance, [`XyzInterpretationReport::long_bond_tolerance`]
    /// or, between a metal and a carbon,
    /// [`XyzInterpretationReport::metal_carbon_bond_tolerance`].
    pub fn cutoff(&self) -> Quantity<f64> {
        Quantity::new(self.cutoff, ANGSTROM)
    }
}

/// What interpretation found in a frame, in its own words until it is an
/// [`Issue`].
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum XyzFinding {
    /// An XYZ file states no bond orders and no charges. Every inferred bond
    /// is single, or dative to a metal, and every atom is neutral, so the
    /// structure misrepresents any multiple bond, ion, or radical. Every
    /// report has this issue unless
    /// [`XyzInterpretOptions::bond_orders`] asks for perception.
    BondOrdersAndChargesUnknown,
    /// Bond orders, formal charges and hydrogen counts are perceived from
    /// the coordinates, as [`XyzInterpretOptions::bond_orders`] asks. They
    /// are the most plausible reading of the geometry, not a statement of
    /// the file; [`XyzInterpretationReport::bond_orders`] has the evidence.
    BondOrdersAndChargesPerceived,
    /// What bond order perception reports: an atom without a valence, a
    /// total charge that was not reached, or hydrogens found incomplete.
    BondOrderPerception(BondOrderIssue<TopologyAtomIndex>),
    /// Other assignments of bond orders are nearly as plausible as the
    /// chosen one, such as a tautomer;
    /// [`XyzInterpretationReport::bond_orders`] lists them.
    BondOrdersAmbiguous {
        /// The number of other assignments.
        alternatives: usize,
    },
    /// The element has no tabulated covalent radius, so distance inference
    /// used [`XyzInterpretationReport::fallback_covalent_radius`] for this
    /// atom.
    FallbackCovalentRadius {
        /// The atom.
        atom: TopologyAtomIndex,
        /// Its element.
        element: Element,
    },
    /// Two atoms are closer than
    /// [`XyzInterpretationReport::minimum_bond_distance`]; they are left
    /// unbonded.
    CloseContact {
        /// The atoms, lower index first.
        atoms: [TopologyAtomIndex; 2],
        /// Their distance.
        distance: Quantity<f64>,
    },
    /// Two atoms lie within
    /// [`XyzInterpretationReport::long_bond_tolerance`] of bonding distance
    /// and are left unbonded. Either they are a metal and a carbon beyond
    /// [`XyzInterpretationReport::metal_carbon_bond_tolerance`], or they are
    /// two non-metal atoms beyond
    /// [`XyzInterpretationReport::bond_tolerance`] and a bond would give one
    /// of them more bonds than its largest valence, as with the bridgehead
    /// carbons of bicyclo[1.1.1]pentane, 1.85 Å apart.
    LongContactNotBonded {
        /// The atoms, lower index first.
        atoms: [TopologyAtomIndex; 2],
        /// Their distance.
        distance: Quantity<f64>,
    },
    /// A non-metal atom has more single bonds than any valence it has as a
    /// neutral or singly charged atom, so its distances do not give its
    /// connectivity.
    ValenceExceeded {
        /// The atom.
        atom: TopologyAtomIndex,
        /// Its element.
        element: Element,
        /// Its single bonds.
        bonds: usize,
        /// Its largest valence at a charge of −1, 0, or +1.
        maximum: usize,
    },
    /// The columns after the coordinates of atom lines were omitted, as
    /// [`XyzInterpretOptions::extra_columns`] allows.
    ExtraColumnsOmitted {
        /// The atoms.
        atoms: Vec<TopologyAtomIndex>,
        /// The first atom line.
        location: SourceLocation,
    },
}

/// Writes the issue as one or two sentences, such as `Atoms 2 and 5 are 1.85
/// Å apart, near bonding distance. They are not bonded.` Atoms are numbered
/// from 1 in file order.
impl fmt::Display for XyzFinding {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::BondOrdersAndChargesUnknown => formatter.write_str(
                "The XYZ file states no bond orders or charges. Bonds are read as single or \
                 dative, and atoms as neutral.",
            ),
            Self::BondOrdersAndChargesPerceived => formatter.write_str(
                "The XYZ file states no bond orders or charges. They are perceived from the \
                 coordinates.",
            ),
            Self::BondOrderPerception(BondOrderIssue::AtomUnresolved { atom, element }) => write!(
                formatter,
                "Atom {} ({element}) has no valence its element allows. Check its bonds and \
                 hydrogens.",
                AtomNumber(*atom)
            ),
            Self::BondOrderPerception(issue) => issue.fmt(formatter),
            Self::BondOrdersAmbiguous { alternatives } => write!(
                formatter,
                "{} nearly as plausible as the perceived bond orders.",
                counted(
                    *alternatives,
                    "other assignment is",
                    "other assignments are"
                )
            ),
            Self::FallbackCovalentRadius { atom, element } => write!(
                formatter,
                "Atom {} ({element}) has no tabulated covalent radius. Its bonds use the \
                 fallback radius.",
                AtomNumber(*atom)
            ),
            Self::CloseContact {
                atoms: [left, right],
                distance,
            } => write!(
                formatter,
                "Atoms {} and {} are only {} apart. They are not bonded.",
                AtomNumber(*left),
                AtomNumber(*right),
                Distance(distance)
            ),
            Self::LongContactNotBonded {
                atoms: [left, right],
                distance,
            } => write!(
                formatter,
                "Atoms {} and {} are {} apart, near bonding distance. They are not bonded.",
                AtomNumber(*left),
                AtomNumber(*right),
                Distance(distance)
            ),
            Self::ValenceExceeded {
                atom,
                element,
                bonds,
                maximum,
            } => write!(
                formatter,
                "Atom {} ({element}) has {}, more than its largest valence of {maximum}. Its \
                 distances do not give its connectivity.",
                AtomNumber(*atom),
                counted(*bonds, "single bond", "single bonds")
            ),
            Self::ExtraColumnsOmitted { atoms, location } => match atoms.as_slice() {
                [atom] => write!(
                    formatter,
                    "The columns after the coordinates of atom {} at {location} are not read.",
                    AtomNumber(*atom)
                ),
                atoms => write!(
                    formatter,
                    "The columns after the coordinates of {} from {location} are not read.",
                    counted(atoms.len(), "atom", "atoms")
                ),
            },
        }
    }
}

impl XyzFinding {
    /// The issue of the finding.
    fn to_issue(&self) -> Issue {
        let severity = match self {
            Self::BondOrdersAndChargesUnknown | Self::BondOrdersAndChargesPerceived => {
                Severity::Note
            }
            _ => Severity::Warning,
        };
        let (location, atoms) = match self {
            Self::BondOrderPerception(BondOrderIssue::AtomUnresolved { atom, .. })
            | Self::FallbackCovalentRadius { atom, .. }
            | Self::ValenceExceeded { atom, .. } => (None, vec![*atom]),
            Self::CloseContact { atoms, .. } | Self::LongContactNotBonded { atoms, .. } => {
                (None, atoms.to_vec())
            }
            Self::ExtraColumnsOmitted { atoms, location } => (Some(*location), atoms.clone()),
            _ => (None, Vec::new()),
        };
        Issue::new(severity, self.to_string())
            .at(location)
            .with_atoms(atoms)
    }
}

/// An atom's number in the file, counted from 1.
struct AtomNumber(TopologyAtomIndex);

impl fmt::Display for AtomNumber {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{}", self.0.index() + 1)
    }
}

/// A distance in ångströms to two decimals, or in its own unit when it does
/// not convert.
struct Distance<'a>(&'a Quantity<f64>);

impl fmt::Display for Distance<'_> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.0.value_in(ANGSTROM) {
            Ok(value) => write!(formatter, "{value:.2} Å"),
            Err(_) => write!(formatter, "{} {}", self.0.value(), self.0.unit()),
        }
    }
}

/// What interpretation inferred from one frame and why.
///
/// Connectivity comes from distances alone. Two atoms farther apart than
/// [`Self::minimum_bond_distance`] bond when they lie within the sum of
/// their covalent radii (Cordero et al. 2008, as
/// [`Element::covalent_radius`] gives them) plus [`Self::bond_tolerance`].
/// Within the sum plus [`Self::long_bond_tolerance`], a metal also bonds an
/// atom other than carbon, and two non-metal atoms bond unless that gives
/// one of them more bonds than its largest valence; such a long bond joins
/// the nitrogens of dinitrogen tetroxide, 1.78 Å apart. A metal and a carbon
/// bond only within the sum plus [`Self::metal_carbon_bond_tolerance`].
/// That leaves the carbon of a carboxylate that chelates the metal
/// unbonded, but also a long metal–carbon bond, such as Li–C in
/// methyllithium's tetramer at 2.28 Å. Each such contact is an issue.
#[derive(Debug, Clone, PartialEq)]
pub struct XyzInterpretationReport {
    frame: usize,
    comment: String,
    bonds: Vec<XyzInferredBond>,
    bond_orders: Option<BondOrderAssignment<TopologyAtomIndex, [TopologyAtomIndex; 2]>>,
    issues: Vec<Issue>,
}

impl XyzInterpretationReport {
    /// The zero-based index of the interpreted frame.
    pub const fn frame(&self) -> usize {
        self.frame
    }

    /// The frame's comment line verbatim. Kekule does not interpret it,
    /// including extended XYZ keys such as `Lattice`.
    pub fn comment(&self) -> &str {
        &self.comment
    }

    /// Every bond of the structure, in dense atom order of its endpoints;
    /// all of them are inferred.
    pub fn inferred_bonds(&self) -> &[XyzInferredBond] {
        &self.bonds
    }

    /// The bond orders, charges and hydrogen counts perceived from the
    /// coordinates, with their evidence and the alternatives, when
    /// [`XyzInterpretOptions::bond_orders`] asks for them. Atoms are dense
    /// indices and a bond is its two atoms, lower index first.
    pub const fn bond_orders(
        &self,
    ) -> Option<&BondOrderAssignment<TopologyAtomIndex, [TopologyAtomIndex; 2]>> {
        self.bond_orders.as_ref()
    }

    /// That the file states no bond orders or charges, or that they were
    /// perceived with what perception reports, then fallback radii, close
    /// contacts, long contacts left unbonded, exceeded valences, and
    /// omitted columns, in that order.
    pub fn issues(&self) -> &[Issue] {
        &self.issues
    }

    /// The distance added to the sum of covalent radii within which two
    /// atoms other than a metal and a carbon always bond: 0.3 Å.
    pub fn bond_tolerance(&self) -> Quantity<f64> {
        Quantity::new(FIRM_BOND_TOLERANCE_ANGSTROM, ANGSTROM)
    }

    /// The distance added to the sum of covalent radii within which two
    /// non-metal atoms bond when their valences allow, and a metal and an
    /// atom other than carbon bond: 0.45 Å.
    pub fn long_bond_tolerance(&self) -> Quantity<f64> {
        Quantity::new(LONG_BOND_TOLERANCE_ANGSTROM, ANGSTROM)
    }

    /// The distance added to the sum of covalent radii within which a metal
    /// and a carbon bond: 0.2 Å.
    pub fn metal_carbon_bond_tolerance(&self) -> Quantity<f64> {
        Quantity::new(METAL_CARBON_BOND_TOLERANCE_ANGSTROM, ANGSTROM)
    }

    /// The distance at or below which atoms are too close to bond: 0.4 Å.
    pub fn minimum_bond_distance(&self) -> Quantity<f64> {
        Quantity::new(MIN_COVALENT_BOND_DISTANCE_ANGSTROM, ANGSTROM)
    }

    /// The covalent radius assumed for an element without a tabulated one:
    /// 0.77 Å.
    pub fn fallback_covalent_radius(&self) -> Quantity<f64> {
        Quantity::new(FALLBACK_COVALENT_RADIUS_ANGSTROM, ANGSTROM)
    }
}

/// One frame interpreted as a structure, with its report.
#[derive(Debug, Clone)]
pub struct XyzInterpretation {
    structure: Structure,
    report: XyzInterpretationReport,
}

impl XyzInterpretation {
    /// The interpreted structure.
    pub fn structure(&self) -> &Structure {
        &self.structure
    }

    /// The structure's topology.
    pub fn topology(&self) -> &Topology {
        self.structure.topology()
    }

    /// What interpretation inferred and why.
    pub fn report(&self) -> &XyzInterpretationReport {
        &self.report
    }

    /// The interpreted structure, discarding the report.
    pub fn into_structure(self) -> Structure {
        self.structure
    }

    /// The structure and its report.
    pub fn into_parts(self) -> (Structure, XyzInterpretationReport) {
        (self.structure, self.report)
    }
}

/// Several frames interpreted as one unordered structure set, with one report
/// per geometry.
#[derive(Debug, Clone)]
pub struct XyzStructureSetInterpretation {
    set: StructureSet,
    reports: Vec<XyzInterpretationReport>,
}

impl XyzStructureSetInterpretation {
    /// The interpreted structure set, one geometry per selected frame.
    pub fn structure_set(&self) -> &StructureSet {
        &self.set
    }

    /// One report per geometry, in geometry order.
    pub fn reports(&self) -> &[XyzInterpretationReport] {
        &self.reports
    }

    /// The topology all geometries share.
    pub fn topology(&self) -> &Topology {
        self.set.topology()
    }

    /// The interpreted structure set, discarding the reports.
    pub fn into_structure_set(self) -> StructureSet {
        self.set
    }

    /// The structure set and its per-geometry reports.
    pub fn into_parts(self) -> (StructureSet, Vec<XyzInterpretationReport>) {
        (self.set, self.reports)
    }
}

fn interpret_error(kind: DiagnosticKind, message: impl Into<String>) -> FormatError {
    FormatError::interpret(Format::Xyz, kind, message)
}

/// Names the frame of a failure that carries no more specific detail, such
/// as an exceeded limit; its location names the line either way.
fn in_frame(error: FormatError, frame: usize) -> FormatError {
    if error.detail().is_some() {
        return error;
    }
    error.with_detail(FormatErrorDetail::Model {
        model_id: frame.to_string(),
    })
}

fn no_frames() -> FormatError {
    interpret_error(DiagnosticKind::Inconsistent, "The input has no frames.")
        .with_detail(FormatErrorDetail::NoCoordinateModels)
}

pub(crate) fn interpret_xyz(
    document: &XyzDocument,
    options: &XyzInterpretOptions,
) -> Result<XyzInterpretation, FormatError> {
    let frames = document.frames();
    let index = match options.frame {
        _ if frames.is_empty() => return Err(no_frames()),
        XyzFrameSelection::RequireSingle if frames.len() > 1 => {
            return Err(interpret_error(
                DiagnosticKind::Inconsistent,
                format!("The input has {} frames, not one.", frames.len()),
            ))
        }
        XyzFrameSelection::RequireSingle | XyzFrameSelection::First => 0,
        XyzFrameSelection::Index(index) => {
            if index >= frames.len() {
                return Err(unknown_frame(index));
            }
            index
        }
    };
    let frame = Frame::analyse(
        &frames[index],
        index,
        &options.common,
        options.bond_orders.as_ref(),
    )
    .map_err(|error| in_frame(error, index))?;
    let structure = frame
        .build_structure(options.common.length_unit)
        .map_err(|error| in_frame(error, index))?;
    Ok(XyzInterpretation {
        structure,
        report: frame.report,
    })
}

fn unknown_frame(index: usize) -> FormatError {
    interpret_error(
        DiagnosticKind::Inconsistent,
        format!("Frame {index} is not in the input."),
    )
    .with_detail(FormatErrorDetail::UnknownRequestedModel {
        model_id: index.to_string(),
    })
}

/// The selected frames as an unordered structure set: an XYZ file states no
/// weights or order.
pub(crate) fn interpret_xyz_structure_set(
    document: &XyzDocument,
    options: &XyzStructureSetInterpretOptions,
) -> Result<XyzStructureSetInterpretation, FormatError> {
    let frames = document.frames();
    if frames.is_empty() {
        return Err(no_frames());
    }
    let selected = options
        .frames
        .clone()
        .unwrap_or_else(|| (0..frames.len()).collect());
    let mut seen = BTreeSet::new();
    for &index in &selected {
        if !seen.insert(index) {
            return Err(interpret_error(
                DiagnosticKind::Inconsistent,
                format!("Frame {index} is selected twice."),
            )
            .with_detail(FormatErrorDetail::DuplicateRequestedModel {
                model_id: index.to_string(),
            }));
        }
        if index >= frames.len() {
            return Err(unknown_frame(index));
        }
    }
    let common = &options.common;
    let first_index = selected[0];
    let first = Frame::analyse(&frames[first_index], first_index, common, None)
        .map_err(|error| in_frame(error, first_index))?;
    let structure = first
        .build_structure(common.length_unit)
        .map_err(|error| in_frame(error, first_index))?;
    let (first_structure, first_report) = (structure, first.report);
    let mut set = StructureSet::new(first_structure.shared_topology());
    let shared_bonds = bond_identity(&first_report.bonds);
    let mut reports = Vec::with_capacity(selected.len());
    push_geometry(&mut set, first.points, common.length_unit, first_index)?;
    reports.push(first_report);
    for &index in &selected[1..] {
        let frame = &frames[index];
        let mut same_atoms = frame.atoms().len() == first.elements.len();
        for (atom, &element) in frame.atoms().iter().zip(&first.elements) {
            let resolved = resolve_element(atom).map_err(|error| in_frame(error, index))?;
            same_atoms &= resolved == element;
        }
        if !same_atoms {
            return Err(interpret_error(
                DiagnosticKind::Inconsistent,
                format!("Frame {index} has different atoms from frame {first_index}."),
            )
            .at(frame.location())
            .with_detail(FormatErrorDetail::InconsistentAtomSet {
                model_id: index.to_string(),
            }));
        }
        let analysed =
            Frame::analyse(frame, index, common, None).map_err(|error| in_frame(error, index))?;
        if bond_identity(&analysed.report.bonds) != shared_bonds {
            return Err(interpret_error(
                DiagnosticKind::Inconsistent,
                format!(
                    "The distances of frame {index} give different bonds from those of frame {first_index}."
                ),
            )
            .at(frame.location())
            .with_detail(FormatErrorDetail::InconsistentTopology {
                model_id: index.to_string(),
            }));
        }
        push_geometry(&mut set, analysed.points, common.length_unit, index)?;
        reports.push(analysed.report);
    }
    drop(first_structure);
    Ok(XyzStructureSetInterpretation { set, reports })
}

fn bond_identity(bonds: &[XyzInferredBond]) -> Vec<([TopologyAtomIndex; 2], BondOrder)> {
    bonds.iter().map(|bond| (bond.atoms, bond.order)).collect()
}

/// Appends one frame as a geometry of the set.
fn push_geometry(
    set: &mut StructureSet,
    points: Vec<Point3>,
    unit: Unit,
    frame: usize,
) -> Result<(), FormatError> {
    let positions = Positions::from_vec(Quantity::new(points, unit))
        .map_err(|error| geometry_error(error, frame))?;
    set.push(Geometry::new(positions), None)
        .map(|_| ())
        .map_err(|error| geometry_error(error, frame))
}

/// A failure to build the structure of a frame, keeping its cause.
fn structure_error(error: impl std::error::Error + Send + Sync + 'static) -> FormatError {
    interpret_error(DiagnosticKind::Chemistry, "Cannot build the structure.").with_source(error)
}

/// A failure to add `frame` to the structure set, keeping its cause.
fn geometry_error(
    error: impl std::error::Error + Send + Sync + 'static,
    frame: usize,
) -> FormatError {
    in_frame(
        interpret_error(
            DiagnosticKind::Chemistry,
            "Cannot add the frame to the structure set.",
        )
        .with_source(error),
        frame,
    )
}

/// The element an atom line names: a symbol in any letter case, or an
/// atomic number.
fn resolve_element(atom: &XyzAtom) -> Result<Element, FormatError> {
    let token = atom.element();
    let element = element_of_token(token);
    element.ok_or_else(|| {
        interpret_error(
            DiagnosticKind::InvalidValue,
            format!("The token {token:?} is neither an element symbol nor an atomic number."),
        )
        .at(atom.location())
    })
}

/// One frame's elements, coordinates, and inferred connectivity.
struct Frame {
    elements: Vec<Element>,
    points: Vec<Point3>,
    /// The formal charge and implicit hydrogens of each atom.
    states: Vec<(i8, u8)>,
    report: XyzInterpretationReport,
}

impl Frame {
    fn analyse(
        frame: &XyzFrame,
        index: usize,
        common: &Common,
        bond_orders: Option<&BondOrderOptions>,
    ) -> Result<Self, FormatError> {
        let scale = Quantity::new(1.0, common.length_unit)
            .value_in(ANGSTROM)
            .expect("validated length unit converts to angstrom");
        // Parsing rejects a count of zero; a host-built frame may be empty.
        if frame.atoms().is_empty() {
            return Err(
                interpret_error(DiagnosticKind::InvalidValue, "The frame has zero atoms.")
                    .at(frame.location()),
            );
        }
        let mut elements = Vec::with_capacity(frame.atoms().len());
        let mut points = Vec::with_capacity(frame.atoms().len());
        let mut fallback = Vec::new();
        let mut omitted = Vec::new();
        let mut omitted_from = None;
        for (row, atom) in frame.atoms().iter().enumerate() {
            let element = resolve_element(atom)?;
            let atom_index = dense_index(row);
            if covalent_bonding_radius(element).1 {
                fallback.push(XyzFinding::FallbackCovalentRadius {
                    atom: atom_index,
                    element,
                });
            }
            if atom.extra().is_some() {
                match common.extra_columns {
                    UnsupportedContent::Report => {
                        omitted_from.get_or_insert(atom.location());
                        omitted.push(atom_index);
                    }
                    _ => {
                        return Err(interpret_error(
                            DiagnosticKind::Unsupported,
                            "The atom line has columns after its coordinates.",
                        )
                        .at(atom.location()))
                    }
                }
            }
            let position = atom.position();
            // Parsing admits only finite coordinates; a host-built atom may
            // hold any.
            if [position.x, position.y, position.z]
                .into_iter()
                .any(|value| !value.is_finite())
            {
                return Err(interpret_error(
                    DiagnosticKind::InvalidValue,
                    "A coordinate is not a finite number.",
                )
                .at(atom.location()));
            }
            if [position.x, position.y, position.z]
                .into_iter()
                .any(|value| (value * scale).abs() > MAX_COORDINATE_ANGSTROM)
            {
                return Err(interpret_error(
                    DiagnosticKind::InvalidValue,
                    "A coordinate exceeds 1e15 Å.",
                )
                .at(atom.location()));
            }
            elements.push(element);
            points.push(position);
        }
        let angstrom = points
            .iter()
            .map(|point| Point3::new(point.x * scale, point.y * scale, point.z * scale))
            .collect::<Vec<_>>();
        let (mut bonds, contacts) = infer_contacts(&elements, &angstrom, common.max_atom_contacts)
            .map_err(|limit| {
                interpret_error(
                    DiagnosticKind::Limit,
                    format!(
                        "Atom {} has too many atoms within bonding distance. It exceeds the {}.",
                        limit.1,
                        limit.0.describe()
                    ),
                )
                .at(frame.atoms()[limit.1].location())
                .exceeding(limit.0)
            })?;
        let mut states = vec![(0, 0); elements.len()];
        let mut issues = Vec::new();
        let perceived = match bond_orders {
            None => {
                issues.push(XyzFinding::BondOrdersAndChargesUnknown);
                None
            }
            Some(options) => {
                let assignment =
                    perceive_bond_orders(&elements, &angstrom, &mut bonds, &mut states, options)
                        .map_err(|error| error.at(frame.location()))?;
                issues.push(XyzFinding::BondOrdersAndChargesPerceived);
                issues.extend(
                    assignment
                        .issues()
                        .iter()
                        .cloned()
                        .map(XyzFinding::BondOrderPerception),
                );
                // The reading without disputed bonds is listed whatever
                // its penalty, and is no ambiguity beyond the margin.
                let alternatives = assignment
                    .alternatives()
                    .iter()
                    .filter(|alternative| alternative.penalty() <= options.ambiguity_margin())
                    .count();
                if alternatives > 0 {
                    issues.push(XyzFinding::BondOrdersAmbiguous { alternatives });
                }
                Some(assignment)
            }
        };
        issues.extend(fallback);
        issues.extend(contacts);
        issues.extend(
            omitted_from.map(|location| XyzFinding::ExtraColumnsOmitted {
                atoms: omitted,
                location,
            }),
        );
        Ok(Self {
            elements,
            points,
            states,
            report: XyzInterpretationReport {
                frame: index,
                comment: frame.comment().to_owned(),
                bonds,
                bond_orders: perceived,
                issues: issues.iter().map(XyzFinding::to_issue).collect(),
            },
        })
    }

    /// Publishes one molecule per connected component, a synthetic hierarchy
    /// of one `UNL` residue per molecule in chain `A`, and atom-line order as
    /// dense atom order.
    fn build_structure(&self, unit: Unit) -> Result<Structure, FormatError> {
        let components = components(self.elements.len(), &self.report.bonds);
        let mut builder = StructureBuilder::new();
        let mut definitions = crate::io::definition_reuse::DefinitionReuse::new();
        let chain = builder
            .topology_mut()
            .hierarchy_mut()
            .add_chain("A", None)
            .map_err(structure_error)?;
        let mut order = vec![None; self.elements.len()];
        let mut bonds_by_component = vec![Vec::new(); components.len()];
        let mut component_of = vec![0; self.elements.len()];
        for (component, rows) in components.iter().enumerate() {
            for &row in rows {
                component_of[row] = component;
            }
        }
        for bond in &self.report.bonds {
            let row = bond.atoms[0].index();
            bonds_by_component[component_of[row]].push(bond);
        }
        for (component, rows) in components.iter().enumerate() {
            let mut editor = MoleculeEditor::new();
            let mut local = HashMap::with_capacity(rows.len());
            for &row in rows {
                // XYZ lists every atom, so no hydrogen is implicit unless
                // perception finds the listed ones incomplete.
                let (charge, hydrogens) = self.states[row];
                let atom = Atom::new(self.elements[row])
                    .with_formal_charge(charge)
                    .with_hydrogens(ImplicitHydrogens::Fixed(hydrogens));
                let id = editor.add_atom(atom).map_err(structure_error)?;
                local.insert(row, id);
            }
            for bond in &bonds_by_component[component] {
                let [a, b] = bond.atoms.map(|atom| local[&atom.index()]);
                editor.add_bond(a, b, bond.order).map_err(structure_error)?;
            }
            let molecule = editor.finish().map_err(structure_error)?;
            let positions = Positions::from_vec(Quantity::new(
                rows.iter().map(|&row| self.points[row]).collect(),
                unit,
            ))
            .map_err(structure_error)?;
            let atom_ids: Vec<AtomId> = rows.iter().map(|row| local[row]).collect();
            // Atoms carry no names, so chemistry alone decides reuse.
            let labels = vec![(); molecule.atom_count()];
            let definition = definitions
                .definition(&mut builder, molecule, labels)
                .map_err(structure_error)?;
            let instance = builder
                .add_instance(definition, &positions)
                .map_err(structure_error)?;
            let sequence = i32::try_from(component + 1).map_err(structure_error)?;
            let hierarchy = builder.topology_mut().hierarchy_mut();
            let residue = hierarchy
                .add_residue(
                    chain,
                    "UNL",
                    Some(sequence),
                    Some(sequence.to_string()),
                    None,
                )
                .map_err(structure_error)?;
            for (&row, atom) in rows.iter().zip(atom_ids) {
                let atom = InstanceAtomId::new(instance, atom);
                hierarchy
                    .add_atom_site(residue, atom, AtomSiteMetadata::default())
                    .map_err(structure_error)?;
                order[row] = Some(atom);
            }
        }
        builder
            .set_atom_order(
                order
                    .into_iter()
                    .map(|atom| atom.expect("every atom line belongs to one component")),
            )
            .map_err(structure_error)?;
        builder.build().map_err(structure_error)
    }
}

/// Perceives the bond orders of the frame's bonds and the charge and
/// implicit hydrogens of its atoms from the coordinates in ångström, and
/// writes them into `bonds` and `states`.
fn perceive_bond_orders(
    elements: &[Element],
    angstrom: &[Point3],
    bonds: &mut [XyzInferredBond],
    states: &mut [(i8, u8)],
    options: &BondOrderOptions,
) -> Result<BondOrderAssignment<TopologyAtomIndex, [TopologyAtomIndex; 2]>, FormatError> {
    let atoms = elements
        .iter()
        .zip(angstrom)
        .map(|(&element, point)| SiteAtom {
            element,
            position: [point.x, point.y, point.z],
            in_scope: true,
            charge: 0,
            stated_charge: None,
        })
        .collect::<Vec<_>>();
    let sites = bonds
        .iter()
        .map(|bond| SiteBond {
            atoms: bond.atoms.map(TopologyAtomIndex::index),
            order: bond.order,
            fixed: false,
        })
        .collect::<Vec<_>>();
    let assignment = assign_sites(&atoms, &sites, options).map_err(|error| match error {
        BondOrderError::SearchLimit(limit) => interpret_error(
            DiagnosticKind::Limit,
            "Bond order perception exceeds its search limit. Raise the limit.",
        )
        .exceeding(limit),
        other => interpret_error(
            DiagnosticKind::InvalidValue,
            "Cannot perceive bond orders from the coordinates.",
        )
        .with_source(other),
    })?;
    for (index, bond) in bonds.iter_mut().enumerate() {
        if let Some(order) = assignment.order(index) {
            bond.order = order;
        }
    }
    for (atom, state) in states.iter_mut().enumerate() {
        if assignment.is_assigned(atom) {
            *state = (assignment.charge(atom), assignment.implicit_hydrogens(atom));
        }
    }
    let report = assignment.report(&atoms, &sites, dense_index, |bond| bonds[bond].atoms);
    Ok(report)
}

fn dense_index(row: usize) -> TopologyAtomIndex {
    TopologyAtomIndex::from_index(row)
}

/// Atom lines grouped into connected components, each in line order, ordered
/// by their first line.
fn components(atom_count: usize, bonds: &[XyzInferredBond]) -> Vec<Vec<usize>> {
    let mut joined = DisjointSets::new(atom_count);
    for bond in bonds {
        let [a, b] = bond.atoms.map(TopologyAtomIndex::index);
        joined.union(a, b);
    }
    let mut slot = HashMap::new();
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for atom in 0..atom_count {
        let index = *slot.entry(joined.find(atom)).or_insert_with(|| {
            groups.push(Vec::new());
            groups.len() - 1
        });
        groups[index].push(atom);
    }
    groups
}

/// How two atoms beyond their firm tolerance, but within the sum of their
/// radii plus [`LONG_BOND_TOLERANCE_ANGSTROM`], bond.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum LongContact {
    /// They bond.
    Bond,
    /// They bond when both valences have room.
    NeedsValence,
    /// They stay unbonded, and the contact is reported.
    NotBonded,
}

/// The distance added to the sum of the covalent radii of `left` and
/// `right` within which they always bond, and how they bond beyond it.
fn pair_tolerance(left: Element, right: Element) -> (f64, LongContact) {
    let carbon = |element: Element| element.atomic_number() == 6;
    match (is_metal(left), is_metal(right)) {
        (true, false) if carbon(right) => {
            (METAL_CARBON_BOND_TOLERANCE_ANGSTROM, LongContact::NotBonded)
        }
        (false, true) if carbon(left) => {
            (METAL_CARBON_BOND_TOLERANCE_ANGSTROM, LongContact::NotBonded)
        }
        (false, false) => (FIRM_BOND_TOLERANCE_ANGSTROM, LongContact::NeedsValence),
        _ => (FIRM_BOND_TOLERANCE_ANGSTROM, LongContact::Bond),
    }
}

/// The cutoff within which two atoms whose radii sum to `radii` bond.
fn bond_cutoff(radii: f64, tolerance: (f64, LongContact)) -> f64 {
    match tolerance.1 {
        LongContact::NotBonded => radii + tolerance.0,
        LongContact::Bond | LongContact::NeedsValence => radii + LONG_BOND_TOLERANCE_ANGSTROM,
    }
}

/// The largest valence of a non-metal `element` at a charge of −1, 0, or +1;
/// `None` for a metal or an element without fixed valences.
fn largest_valence(element: Element) -> Option<usize> {
    if is_metal(element) {
        return None;
    }
    (-1..=1)
        .filter_map(|charge| {
            let mut atom = Atom::new(element);
            atom.formal_charge = charge;
            crate::molecule::valence_model::allowed_valences(&atom)?
                .last()
                .copied()
        })
        .max()
        .map(usize::from)
}

/// Bonds and the contact issues of atoms within the sum of their radii plus
/// [`LONG_BOND_TOLERANCE_ANGSTROM`], found through a uniform grid so the
/// work stays linear in the atom count: close contacts, long contacts left
/// unbonded, and exceeded valences, each in atom order. Fails with the limit and the offending atom line when an
/// atom has more than `max_contacts` contacts.
fn infer_contacts(
    elements: &[Element],
    points: &[Point3],
    max_contacts: usize,
) -> Result<(Vec<XyzInferredBond>, Vec<XyzFinding>), (LimitExceeded, usize)> {
    let radius = |atom: usize| covalent_bonding_radius(elements[atom]).0;
    let largest_radius = elements
        .iter()
        .map(|&element| covalent_bonding_radius(element).0)
        .fold(0.0_f64, f64::max);
    let cell = 2.0 * largest_radius + LONG_BOND_TOLERANCE_ANGSTROM;
    // Each atom meets its later contacts in atom-line order, which decides
    // the atom reported over the limit.
    let mut grid = PointGrid::default();
    grid.build(
        points.iter().copied().zip(0..),
        bounding_box(points.iter().copied()),
        cell,
        points.len(),
    );
    let mut contacts = vec![0usize; points.len()];
    let mut contact_set = ContactSet::default();
    let mut near = Vec::new();
    for (left, point) in points.iter().enumerate() {
        near.clear();
        grid.for_each_near(point, |other, right| {
            if right <= left {
                return;
            }
            let distance_squared = (point.x - other.x).powi(2)
                + (point.y - other.y).powi(2)
                + (point.z - other.z).powi(2);
            let radii = radius(left) + radius(right);
            let reach = radii + LONG_BOND_TOLERANCE_ANGSTROM;
            if distance_squared <= reach * reach {
                near.push((right, distance_squared, radii));
            }
        });
        near.sort_unstable_by_key(|&(right, ..)| right);
        for &(right, distance_squared, radii) in &near {
            for atom in [left, right] {
                contacts[atom] += 1;
                if contacts[atom] > max_contacts {
                    return Err((
                        LimitExceeded::new(Resource::CandidatePairs, max_contacts, contacts[atom]),
                        atom,
                    ));
                }
            }
            contact_set.add(elements, [left, right], distance_squared, radii);
        }
    }
    Ok(resolve_contacts(elements, contact_set))
}

/// The contacts of atoms within the sum of their radii plus
/// [`LONG_BOND_TOLERANCE_ANGSTROM`], sorted by how they bond.
#[derive(Debug, Default)]
struct ContactSet {
    /// Bonds that need no valence.
    bonds: Vec<XyzInferredBond>,
    /// Long bonds that need room in both valences.
    long: Vec<XyzInferredBond>,
    /// Long contacts that never bond.
    unbonded: Vec<([TopologyAtomIndex; 2], f64)>,
    /// Contacts too close to bond.
    close: Vec<([TopologyAtomIndex; 2], f64)>,
}

impl ContactSet {
    /// Adds the contact of `pair`, lower atom first, whose radii sum to
    /// `radii`.
    fn add(&mut self, elements: &[Element], pair: [usize; 2], distance_squared: f64, radii: f64) {
        let [left, right] = pair;
        let atoms = [dense_index(left), dense_index(right)];
        let distance = distance_squared.sqrt();
        if distance_squared <= MIN_COVALENT_BOND_DISTANCE_ANGSTROM.powi(2) {
            self.close.push((atoms, distance));
            return;
        }
        let tolerance = pair_tolerance(elements[left], elements[right]);
        let firm = radii + tolerance.0;
        let rule = if distance_squared <= firm * firm {
            LongContact::Bond
        } else {
            tolerance.1
        };
        if rule == LongContact::NotBonded {
            self.unbonded.push((atoms, distance));
            return;
        }
        let order = if is_metal(elements[left]) != is_metal(elements[right]) {
            BondOrder::Dative
        } else {
            BondOrder::Single
        };
        let bond = XyzInferredBond {
            atoms,
            order,
            distance,
            cutoff: bond_cutoff(radii, tolerance),
        };
        if rule == LongContact::NeedsValence {
            self.long.push(bond);
        } else {
            self.bonds.push(bond);
        }
    }
}

/// The bonds and contact issues of `contacts`. A long bond that needs
/// valence stays when both atoms keep within their largest valence with
/// every bond they have, so no order decides.
fn resolve_contacts(
    elements: &[Element],
    contacts: ContactSet,
) -> (Vec<XyzInferredBond>, Vec<XyzFinding>) {
    let ContactSet {
        mut bonds,
        long,
        mut unbonded,
        mut close,
    } = contacts;
    let mut single_bonds = vec![0usize; elements.len()];
    for bond in bonds.iter().chain(&long) {
        if bond.order == BondOrder::Single {
            for atom in bond.atoms {
                single_bonds[atom.index()] += 1;
            }
        }
    }
    let maximum = elements
        .iter()
        .map(|&element| largest_valence(element))
        .collect::<Vec<_>>();
    let (kept, rejected): (Vec<_>, Vec<_>) = long.into_iter().partition(|bond| {
        bond.atoms.iter().all(|atom| {
            maximum[atom.index()].is_none_or(|maximum| single_bonds[atom.index()] <= maximum)
        })
    });
    bonds.extend(kept);
    for bond in rejected {
        for atom in bond.atoms {
            single_bonds[atom.index()] -= 1;
        }
        unbonded.push((bond.atoms, bond.distance));
    }
    bonds.sort_by_key(|bond| bond.atoms);
    close.sort_by_key(|&(atoms, _)| atoms);
    unbonded.sort_by_key(|&(atoms, _)| atoms);
    let mut issues = close
        .into_iter()
        .map(|(atoms, distance)| XyzFinding::CloseContact {
            atoms,
            distance: Quantity::new(distance, ANGSTROM),
        })
        .collect::<Vec<_>>();
    issues.extend(
        unbonded
            .into_iter()
            .map(|(atoms, distance)| XyzFinding::LongContactNotBonded {
                atoms,
                distance: Quantity::new(distance, ANGSTROM),
            }),
    );
    issues.extend(elements.iter().enumerate().filter_map(|(atom, &element)| {
        let maximum = maximum[atom]?;
        (single_bonds[atom] > maximum).then(|| XyzFinding::ValenceExceeded {
            atom: dense_index(atom),
            element,
            bonds: single_bonds[atom],
            maximum,
        })
    }));
    (bonds, issues)
}

#[cfg(test)]
mod tests;
