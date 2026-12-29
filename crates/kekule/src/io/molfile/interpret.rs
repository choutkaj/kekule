//! Interpretation of Molfile and SDF records: the represented graph, stereo
//! from bond marks, atom parities, and 3D coordinates, and one structure per
//! record, with a source-line report.
use crate::diagnostics::{
    counted, CapacityExceeded, Countable, DiagnosticKind, Format, FormatError, Issue, Severity,
    SourceLocation, UnsupportedContent,
};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::num::{NonZeroU16, NonZeroU32};

use crate::algorithms::{
    implied_charges, incomplete_metal_valence, is_metal_donor, localize_source_aromatic_bonds,
    ImpliedCharges,
};
use crate::fixed_u32_id::FixedId;
use crate::io::{
    canonicalize_molecule_for_publication, NormalizationError, NormalizationWarning,
    SourceStereoBondMark, SourceStereoBondMarkKind,
};
use crate::math::Point3;
use crate::molecule::valence_model::ValenceViolation;
use crate::molecule::{
    Atom, AtomRadical, BondOrder, Element, Graph, ImplicitHydrogens, PerceptionError,
    PerceptionErrorKind, SlotLiveness, StereoElement, StereoElementId, StereoElementKind,
    StereoGroup, StereoGroupKind, TetrahedralOrientation, TetrahedralStereo,
};
use crate::structure::{Positions, Structure};
use crate::topology::{AtomIndex, BondIndex, Topology, TopologyEditor};
use crate::units::LengthUnit;

use super::document::{
    MolfileAtom, MolfileAtomParity, MolfileBondOrder, MolfileBondStereo, MolfileDocument,
    MolfileRadical, MolfileStereoGroup, MolfileStereoGroupKind, MolfileUnsupported, MolfileVersion,
};
use crate::io::staged_coordinates::StagedCoordinates;

/// Policy for Molfile and SDF record interpretation.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct MolfileInterpretOptions {
    unsupported: UnsupportedContent,
}

impl MolfileInterpretOptions {
    /// What to do with [`MolfileDocument::unsupported`] content. It fails
    /// interpretation by default; [`UnsupportedContent::Report`] omits it and
    /// lists it in [`MolfileInterpretation::omitted`].
    pub const fn unsupported(&self) -> UnsupportedContent {
        self.unsupported
    }

    /// Sets [`Self::unsupported`].
    #[must_use]
    pub const fn with_unsupported(mut self, unsupported: UnsupportedContent) -> Self {
        self.unsupported = unsupported;
        self
    }
}

/// A Molfile interpretation failure, located at the source line it concerns
/// when it concerns one.
pub(super) fn interpret_error(
    kind: DiagnosticKind,
    location: Option<SourceLocation>,
    message: impl Into<String>,
) -> FormatError {
    FormatError::interpret(Format::Molfile, kind, message).with_location(location)
}

fn interpret_error_at(
    kind: DiagnosticKind,
    location: SourceLocation,
    message: impl Into<String>,
) -> FormatError {
    interpret_error(kind, Some(location), message)
}

/// Molecule construction failed with `source` as the cause.
fn chemistry(source: impl std::error::Error + Send + Sync + 'static) -> FormatError {
    interpret_error(
        DiagnosticKind::Chemistry,
        None,
        "Cannot build the molecule.",
    )
    .with_source(source)
}

fn molfile_atom(atom: &MolfileAtom) -> Result<Atom, FormatError> {
    let invalid =
        |message: String| interpret_error_at(DiagnosticKind::InvalidValue, atom.location, message);
    let element = Element::from_symbol(&atom.symbol)
        .ok_or_else(|| invalid(format!("Element symbol {:?} is unknown.", atom.symbol)))?;
    let mut value = Atom::new(element);
    value.formal_charge = i8::try_from(atom.formal_charge).map_err(|_| {
        invalid(format!(
            "Formal charge {} is outside the range of -128 to 127.",
            atom.formal_charge
        ))
    })?;
    value.isotope = atom.isotope.and_then(NonZeroU16::new);
    if let Some(difference) = atom.mass_difference {
        let nominal = crate::descriptors::mass_difference_reference(element).ok_or_else(|| {
            interpret_error_at(
                DiagnosticKind::Unsupported,
                atom.location,
                format!(
                    "Element {} has no reference mass for a V2000 mass difference. Declare the mass number with an \"M  ISO\" line.",
                    element.symbol()
                ),
            )
        })?;
        value.isotope = Some(
            nominal
                .checked_add_signed(i16::from(difference))
                .and_then(std::num::NonZeroU16::new)
                .ok_or_else(|| {
                    invalid(format!(
                        "Mass difference {difference} gives no valid mass number for {}.",
                        element.symbol()
                    ))
                })?,
        );
    }
    value.radical = atom.radical.and_then(|radical| match radical {
        MolfileRadical::Singlet => AtomRadical::new(2, Some(1)),
        MolfileRadical::Doublet => AtomRadical::new(1, Some(2)),
        MolfileRadical::Triplet => AtomRadical::new(2, Some(3)),
    });
    // A declared valence fixes the count, which is resolved once bonds exist.
    // Query hydrogen counts are unsupported content, never a declaration.
    value.hydrogens = if atom.valence.is_some() {
        ImplicitHydrogens::Fixed(0)
    } else {
        ImplicitHydrogens::Inferred
    };
    value.atom_map = atom.atom_map.and_then(NonZeroU32::new);
    Ok(value)
}

fn apply_molfile_declared_valence(
    molecule: &mut TopologyEditor,
    atom: AtomIndex,
    declaration: &MolfileAtom,
    declared_valence: u8,
    source_aromatic_bonds: &BTreeSet<BondIndex>,
    version: MolfileVersion,
) -> Result<(), FormatError> {
    let version_name = version.name();
    let location = declaration.location;
    let unsupported_order = || {
        interpret_error_at(
            DiagnosticKind::Unsupported,
            location,
            format!(
                "A declared {version_name} valence on an atom with aromatic or quadruple bonds is not supported."
            ),
        )
    };
    let represented_valence = molecule
        .require_incident_bonds(atom)
        .map_err(|error| {
            interpret_error_at(
                DiagnosticKind::Chemistry,
                location,
                "Cannot apply the declared valence.",
            )
            .with_source(error)
        })?
        .try_fold(0usize, |total, (bond, value)| {
            if source_aromatic_bonds.contains(&bond) {
                return Err(unsupported_order());
            }
            let contribution = match value.order {
                BondOrder::Single => 1,
                BondOrder::Double => 2,
                BondOrder::Triple => 3,
                BondOrder::Zero | BondOrder::Dative => 0,
                BondOrder::Quadruple => return Err(unsupported_order()),
            };
            Ok(total + contribution)
        })?;
    let inferred_hydrogens = usize::from(declared_valence)
        .checked_sub(represented_valence)
        .ok_or_else(|| {
            interpret_error_at(
                DiagnosticKind::Inconsistent,
                location,
                format!(
                    "The declared {version_name} valence {declared_valence} is below the valence {represented_valence} of the atom's bonds."
                ),
            )
        })?;
    let explicit = u8::try_from(inferred_hydrogens).map_err(|_| {
        interpret_error_at(
            DiagnosticKind::InvalidValue,
            location,
            format!(
                "The declared {version_name} valence implies {inferred_hydrogens} hydrogens, more than 255."
            ),
        )
    })?;
    molecule
        .atom_mut(atom)
        .expect("interpreted Molfile atom remains live")
        .set_hydrogens(ImplicitHydrogens::Fixed(explicit));
    Ok(())
}

/// The represented graph before publication.
struct StagedMolfile {
    editor: TopologyEditor,
    geometry: StagedCoordinates,
    source_stereo: Vec<SourceStereoBondMark>,
    /// Staged atoms whose drawing leaves their charge implicit.
    implicit_charges: BTreeMap<AtomIndex, Vec<ImplicitCharge>>,
}

/// A staged atom whose drawing leaves its charge or hydrogens implicit, with
/// its source line.
#[derive(Debug, Clone, Copy)]
enum ImplicitCharge {
    /// An atom charged here ([`implied_charges`]).
    Charged(i8, SourceLocation),
    /// An atom charged +1 here, whose staged neighbor takes -1, with the
    /// neighbor's source line.
    Separated(AtomIndex, SourceLocation, SourceLocation),
    /// A metal donor ([`is_metal_donor`]), given no hydrogens here.
    MetalDonor(SourceLocation),
    /// A main-group metal at a valence its element does not allow.
    Metal(u8, SourceLocation),
}

impl ImplicitCharge {
    /// The issue reporting it on `atom`.
    fn issue(self, atom: AtomIndex) -> MolfileFinding {
        match self {
            Self::Charged(charge, location) => MolfileFinding::ChargeFromBonds {
                atom,
                location,
                charge,
            },
            Self::Separated(acceptor, location, acceptor_location) => {
                MolfileFinding::ChargesSeparated {
                    atom,
                    acceptor,
                    location,
                    acceptor_location,
                }
            }
            Self::MetalDonor(location) => MolfileFinding::MetalDonor { atom, location },
            Self::Metal(valence, location) => MolfileFinding::MetalValenceIncomplete {
                atom,
                location,
                valence,
            },
        }
    }
}

/// Charges the atoms whose bonds imply a charge ([`implied_charges`]), in
/// atom order, then gives the metal donors ([`is_metal_donor`]) no hydrogens,
/// and finds the main-group metals at a valence their element does not allow.
fn assign_implicit_charges(
    editor: &mut TopologyEditor,
    document: &MolfileDocument,
) -> BTreeMap<AtomIndex, Vec<ImplicitCharge>> {
    let atoms = editor
        .graph()
        .atoms()
        .map(|(id, _)| id)
        .zip(document.atoms().iter().map(MolfileAtom::location))
        .collect::<Vec<_>>();
    let mut found = BTreeMap::<AtomIndex, Vec<ImplicitCharge>>::new();
    for &(id, location) in &atoms {
        let graph = editor.graph();
        let atom = graph.atom(id).expect("staged atoms are live");
        let Some(charges) = implied_charges(graph, id, atom, |_| true) else {
            continue;
        };
        let implicit = match charges {
            ImpliedCharges::Onium => {
                set_charge(editor, id, 1);
                ImplicitCharge::Charged(1, location)
            }
            ImpliedCharges::OverBonded(charge) => {
                set_charge(editor, id, charge);
                ImplicitCharge::Charged(charge, location)
            }
            ImpliedCharges::Separated(acceptor) => {
                set_charge(editor, id, 1);
                set_charge(editor, acceptor, -1);
                ImplicitCharge::Separated(acceptor, location, atoms[acceptor.index()].1)
            }
        };
        found.entry(id).or_default().push(implicit);
    }
    for &(id, location) in &atoms {
        let graph = editor.graph();
        let atom = graph.atom(id).expect("staged atoms are live");
        if is_metal_donor(graph, id, atom) {
            editor
                .atom_mut(id)
                .expect("staged atoms are live")
                .set_hydrogens(ImplicitHydrogens::Fixed(0));
            found
                .entry(id)
                .or_default()
                .push(ImplicitCharge::MetalDonor(location));
        }
    }
    let graph = editor.graph();
    for &(id, location) in &atoms {
        let atom = graph.atom(id).expect("staged atoms are live");
        if let Some(valence) = incomplete_metal_valence(graph, id, atom) {
            found
                .entry(id)
                .or_default()
                .push(ImplicitCharge::Metal(valence, location));
        }
    }
    found
}

fn set_charge(editor: &mut TopologyEditor, atom: AtomIndex, charge: i8) {
    editor
        .atom_mut(atom)
        .expect("staged atoms are live")
        .set_formal_charge(charge);
}

/// Builds the represented graph from decoded atoms and bonds in source order,
/// so staging IDs index the document's atom and bond blocks.
fn stage_molfile(document: &MolfileDocument) -> Result<StagedMolfile, FormatError> {
    // Added atoms keep their declared hydrogen counts.
    let mut editor = TopologyEditor::new();
    let mut geometry =
        StagedCoordinates::with_atom_capacity(document.atoms().len(), LengthUnit::Angstrom)
            .map_err(chemistry)?;
    let mut atom_ids = Vec::with_capacity(document.atoms().len());
    for atom in document.atoms() {
        let id = editor.add_atom(molfile_atom(atom)?).map_err(|error| {
            interpret_error_at(
                DiagnosticKind::Chemistry,
                atom.location,
                "Cannot add the atom.",
            )
            .with_source(error)
        })?;
        geometry.set_position(id, atom.position).map_err(|error| {
            interpret_error_at(
                DiagnosticKind::Chemistry,
                atom.location,
                "Cannot set the atom's position.",
            )
            .with_source(error)
        })?;
        atom_ids.push(id);
    }
    let mut source_aromatic_bonds = BTreeSet::new();
    let mut source_stereo = Vec::new();
    let mut first_aromatic = None;
    for bond in document.bonds() {
        let [a, b] = bond.atoms.map(|atom| atom_ids[atom]);
        let order = match bond.order {
            MolfileBondOrder::Zero => BondOrder::Zero,
            MolfileBondOrder::Single | MolfileBondOrder::Aromatic => BondOrder::Single,
            MolfileBondOrder::Double => BondOrder::Double,
            MolfileBondOrder::Triple => BondOrder::Triple,
            MolfileBondOrder::Dative => BondOrder::Dative,
        };
        let id = editor.add_bond(a, b, order).map_err(|error| {
            interpret_error_at(
                DiagnosticKind::Chemistry,
                bond.location,
                "Cannot add the bond.",
            )
            .with_source(error)
        })?;
        if bond.order == MolfileBondOrder::Aromatic {
            source_aromatic_bonds.insert(id);
            first_aromatic.get_or_insert(bond.location);
        }
        if let Some(stereo) = bond.stereo {
            let kind = match (bond.order, stereo) {
                (MolfileBondOrder::Double, _) => SourceStereoBondMarkKind::DoubleBondEither,
                (_, MolfileBondStereo::Up) => SourceStereoBondMarkKind::WedgeUp,
                (_, MolfileBondStereo::Down) => SourceStereoBondMarkKind::WedgeDown,
                (_, MolfileBondStereo::Either) => SourceStereoBondMarkKind::WedgeEither,
            };
            source_stereo.push(SourceStereoBondMark {
                bond: id,
                from: a,
                kind,
            });
        }
    }
    for (atom, &id) in document.atoms().iter().zip(&atom_ids) {
        if let Some(valence) = atom.valence {
            apply_molfile_declared_valence(
                &mut editor,
                id,
                atom,
                valence,
                &source_aromatic_bonds,
                document.version(),
            )?;
        }
    }
    localize_source_aromatic_bonds(&mut editor, &source_aromatic_bonds).map_err(|error| {
        interpret_error(
            DiagnosticKind::Chemistry,
            first_aromatic,
            "Cannot assign single and double bonds to the aromatic bonds.",
        )
        .with_source(error)
    })?;
    let implicit_charges = assign_implicit_charges(&mut editor, document);
    Ok(StagedMolfile {
        editor,
        geometry,
        source_stereo,
        implicit_charges,
    })
}

/// The source atom line of one interpreted atom.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MolfileAtomMapping {
    atom: AtomIndex,
    location: SourceLocation,
}

impl MolfileAtomMapping {
    /// The interpreted atom, which is also its position in the atom block.
    pub const fn atom(&self) -> AtomIndex {
        self.atom
    }

    /// The source atom line.
    pub const fn location(&self) -> SourceLocation {
        self.location
    }
}

/// The source bond line of one interpreted bond.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MolfileBondMapping {
    bond: BondIndex,
    location: SourceLocation,
}

impl MolfileBondMapping {
    /// The interpreted bond, which is also its position in the bond block.
    pub const fn bond(&self) -> BondIndex {
        self.bond
    }

    /// The source bond line.
    pub const fn location(&self) -> SourceLocation {
        self.location
    }
}

/// Source correspondence and diagnostics of one interpreted record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MolfileInterpretationReport {
    atom_mappings: Vec<MolfileAtomMapping>,
    bond_mappings: Vec<MolfileBondMapping>,
    created_stereo_elements: Vec<StereoElementId>,
    issues: Vec<Issue>,
}

impl MolfileInterpretationReport {
    /// The source line of every atom, in atom order.
    pub fn atom_mappings(&self) -> &[MolfileAtomMapping] {
        &self.atom_mappings
    }

    /// The source line of every bond, in bond order.
    pub fn bond_mappings(&self) -> &[MolfileBondMapping] {
        &self.bond_mappings
    }

    /// Canonical stereo elements decoded from source bond marks.
    pub fn created_stereo_elements(&self) -> &[StereoElementId] {
        &self.created_stereo_elements
    }

    /// What interpretation left out, guessed, or decided that changes the
    /// meaning of the molecule. Atoms are named by their dense index in the
    /// interpretation's structure, which is their source order.
    pub fn issues(&self) -> &[Issue] {
        &self.issues
    }
}

/// What interpretation found in a record, in its own words until it is an
/// [`Issue`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum MolfileFinding {
    /// Incompatible wedge marks cannot specify an axis configuration. The
    /// source document retains the marks; the interpreted graph omits that
    /// assertion and preserves its connectivity and unrelated stereo.
    ConflictingAtropisomericWedgeMarks {
        /// The axis bond.
        axis: BondIndex,
        /// The source line of the axis bond.
        location: SourceLocation,
        /// The number of wedge marks on the axis.
        mark_count: usize,
    },
    /// The represented graph is retained, but its valence is outside the
    /// coordinate-stereo model. No new configuration is inferred. Resource
    /// exhaustion and structural failures remain interpretation errors.
    CoordinateStereoValenceUnsupported {
        /// The first atom whose valence is outside the model.
        atom: AtomIndex,
        /// Its source line.
        location: SourceLocation,
        /// Why the valence is outside the model, with one violation per
        /// atom, naming the atoms of the published molecule.
        violations: Vec<ValenceViolation>,
    },
    /// Wedge geometry does not establish one configuration. A single mark may
    /// be ambiguous; no represented stereo is created from an invalid drawing.
    AmbiguousTetrahedralWedgeMarks {
        /// The stereocenter.
        center: AtomIndex,
        /// The source line of the stereocenter.
        location: SourceLocation,
        /// The number of wedge marks at the center.
        mark_count: usize,
    },
    /// Wedge marks at the ends of an allene do not establish one
    /// configuration: the drawing is degenerate or the marks conflict. The
    /// allene's configuration is not read.
    AmbiguousAlleneWedgeMarks {
        /// The middle atom of the allene.
        center: AtomIndex,
        /// The source line of the middle atom.
        location: SourceLocation,
        /// The number of wedge marks at the allene's ends.
        mark_count: usize,
    },
    /// A V3000 atom `CFG` parity contradicts the configuration of the atom's
    /// 3D coordinates. CTfile parity is derived from coordinates, so, as for
    /// wedges in a conformation, the coordinates decide and the parity is not
    /// asserted.
    AtomParityContradictsCoordinates {
        /// The stereocenter.
        center: AtomIndex,
        /// The source line of the stereocenter.
        location: SourceLocation,
    },
    /// A neutral atom's bonds imply a charge the drawing omits. An onium
    /// centre, with more bonded neighbors than its default valence and
    /// hydrogens only above it, as the sulfur of trimethylsulfonium, takes
    /// +1, not a hydrogen. An atom with more bonds than any neutral valence
    /// allows, as a quaternary nitrogen, takes the first of +1 and -1 that
    /// makes its valence valid. A source that means a hydride states the
    /// atom's valence.
    ChargeFromBonds {
        /// The charged atom.
        atom: AtomIndex,
        /// Its source line.
        location: SourceLocation,
        /// The formal charge it takes, in e.
        charge: i8,
    },
    /// An atom whose bonds imply +1 ([`ChargeFromBonds`](Self::ChargeFromBonds))
    /// has a singly bonded neutral neighbor that takes -1: an oxygen,
    /// sulfur, selenium, or tellurium with no other non-metal neighbor, as of
    /// DMSO, a phosphine oxide, or trimethylamine N-oxide drawn with a single
    /// bond, or a boron or aluminium acceptor, as of a phosphine-borane. The
    /// pair keeps its formula and net charge.
    ChargesSeparated {
        /// The centre, charged +1.
        atom: AtomIndex,
        /// The neighbor, charged -1.
        acceptor: AtomIndex,
        /// The centre's source line.
        location: SourceLocation,
        /// The neighbor's source line.
        acceptor_location: SourceLocation,
    },
    /// A non-metal atom bonded to metals has a bond valence its element and
    /// charge do not allow, but one they allow when some of its bonds to
    /// metals are not counted, as the phosphorus of a phosphine on
    /// palladium, a sulfide bridging three iron atoms, or the sulfur of a
    /// sulfoxide on ruthenium. Those bonds are donor bonds drawn as covalent
    /// ones. The atom keeps its charge and takes no hydrogens, as a fixed
    /// count of zero.
    MetalDonor {
        /// The donor atom.
        atom: AtomIndex,
        /// Its source line.
        location: SourceLocation,
    },
    /// An alkali, alkaline-earth, or p-block metal atom with inferred
    /// hydrogens has a valence its element and charge do not allow, as a tin
    /// atom with three bonds or an unbonded neutral sodium atom. It takes no
    /// hydrides; the source likely omits a charge, a bond, or a hydrogen.
    MetalValenceIncomplete {
        /// The metal atom.
        atom: AtomIndex,
        /// Its source line.
        location: SourceLocation,
        /// Its valence: bond orders and radical electrons.
        valence: u8,
    },
    /// A wedge, hash, or wavy bond marks stereo at an atom that kekule
    /// cannot represent, such as an octahedral metal center or a phosphine
    /// bound to a metal by a coordination bond. The mark is dropped, so the
    /// stereo is lost; the source document keeps it.
    UnrepresentableStereo {
        /// The marked atom.
        atom: AtomIndex,
        /// The marked bond.
        bond: BondIndex,
        /// Why the stereo cannot be represented.
        reason: crate::io::UnrepresentableStereoReason,
        /// The source line of the bond.
        location: SourceLocation,
    },
    /// A flat drawing's chiral flag on the counts line is unset, which by the
    /// CTfile convention makes its drawn configurations relative: the record
    /// stands for a racemate of the drawing and its mirror image. Writers
    /// often leave the flag unset by mistake, so interpretation keeps these
    /// configurations absolute. Put them in a racemic (AND) stereo group to
    /// read the record by the convention. Configurations of 3D coordinates
    /// are absolute whatever the flag, so a 3D record never has this issue.
    AbsoluteStereoWithoutChiralFlag {
        /// The specified stereocenters and axes in no stereo group, in
        /// stereo element order.
        elements: Vec<StereoElementId>,
    },
}

impl MolfileFinding {
    /// The issue of the finding in `topology`, whose atoms are in source
    /// order.
    fn to_issue(&self, topology: &Topology) -> Issue {
        let severity = match self {
            Self::ChargeFromBonds { .. }
            | Self::ChargesSeparated { .. }
            | Self::MetalDonor { .. }
            | Self::AtomParityContradictsCoordinates { .. }
            | Self::AbsoluteStereoWithoutChiralFlag { .. } => Severity::Note,
            _ => Severity::Warning,
        };
        let bond_atoms = |bond: BondIndex| {
            topology
                .bond(bond)
                .map(|bond| [bond.a(), bond.b()])
                .into_iter()
                .flatten()
        };
        let (location, atoms): (_, Vec<AtomIndex>) = match self {
            Self::ConflictingAtropisomericWedgeMarks { axis, location, .. } => {
                (Some(*location), bond_atoms(*axis).collect())
            }
            Self::CoordinateStereoValenceUnsupported {
                location,
                violations,
                ..
            } => (
                Some(*location),
                violations
                    .iter()
                    .map(|violation| violation.atom())
                    .collect(),
            ),
            Self::AmbiguousTetrahedralWedgeMarks {
                center, location, ..
            }
            | Self::AmbiguousAlleneWedgeMarks {
                center, location, ..
            }
            | Self::AtomParityContradictsCoordinates { center, location } => {
                (Some(*location), vec![*center])
            }
            Self::ChargeFromBonds { atom, location, .. }
            | Self::MetalDonor { atom, location }
            | Self::MetalValenceIncomplete { atom, location, .. } => (Some(*location), vec![*atom]),
            Self::ChargesSeparated {
                atom,
                acceptor,
                location,
                ..
            } => (Some(*location), vec![*atom, *acceptor]),
            Self::UnrepresentableStereo {
                atom,
                bond,
                location,
                ..
            } => (
                Some(*location),
                std::iter::once(*atom).chain(bond_atoms(*bond)).collect(),
            ),
            Self::AbsoluteStereoWithoutChiralFlag { .. } => (None, Vec::new()),
        };
        Issue::new(severity, self.to_string())
            .at(location)
            .with_atoms(atoms)
    }
}

/// Writes the issue as one or two sentences, such as `The stereo mark on the
/// bond at line 14 is not read. The marked atom has more than four
/// neighbors.` Atoms and bonds are named by their source lines.
impl fmt::Display for MolfileFinding {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::ConflictingAtropisomericWedgeMarks {
                location,
                mark_count,
                ..
            } => write!(
                formatter,
                "The axis bond at {location} has {}. Its configuration is not read.",
                counted(
                    *mark_count,
                    "conflicting wedge mark",
                    "conflicting wedge marks"
                )
            ),
            Self::CoordinateStereoValenceUnsupported {
                atom,
                location,
                violations,
            } => {
                let subject = format!("The atom at {location}");
                match violations
                    .iter()
                    .find(|violation| violation.atom() == *atom)
                {
                    Some(violation) => violation.write_about(formatter, subject)?,
                    None => write!(formatter, "{subject} has an invalid valence state.")?,
                }
                formatter.write_str(" No stereo is read from the coordinates.")
            }
            Self::AmbiguousAlleneWedgeMarks {
                location,
                mark_count,
                ..
            } => write!(
                formatter,
                "The allene centered at the atom at {location} has {}. Its configuration is not \
                 read.",
                counted(
                    *mark_count,
                    "wedge mark that does not set one configuration",
                    "wedge marks that do not set one configuration"
                )
            ),
            Self::AmbiguousTetrahedralWedgeMarks {
                location,
                mark_count,
                ..
            } => {
                if *mark_count == 1 {
                    write!(
                        formatter,
                        "The wedge mark at the atom at {location} does not set one configuration."
                    )?;
                } else {
                    write!(
                        formatter,
                        "The {mark_count} wedge marks at the atom at {location} do not set one \
                         configuration."
                    )?;
                }
                formatter.write_str(" Its configuration is not read.")
            }
            Self::AtomParityContradictsCoordinates { location, .. } => write!(
                formatter,
                "The parity of the atom at {location} contradicts its 3D coordinates. The \
                 coordinates set its configuration."
            ),
            Self::ChargeFromBonds {
                location, charge, ..
            } => write!(
                formatter,
                "The atom at {location} takes charge {charge:+} from its bonds."
            ),
            Self::ChargesSeparated {
                location,
                acceptor_location,
                ..
            } => write!(
                formatter,
                "The atom at {location} takes charge +1 from its bonds. Its neighbor at \
                 {acceptor_location} takes charge -1."
            ),
            Self::MetalDonor { location, .. } => write!(
                formatter,
                "The atom at {location} is read as a donor to metals. It takes no hydrogens."
            ),
            Self::MetalValenceIncomplete {
                location, valence, ..
            } => write!(
                formatter,
                "The metal atom at {location} has valence {valence}, invalid for its element \
                 and charge. It takes no hydrides."
            ),
            Self::UnrepresentableStereo {
                reason, location, ..
            } => write!(
                formatter,
                "The stereo mark on the bond at {location} is not read. {reason}"
            ),
            Self::AbsoluteStereoWithoutChiralFlag { elements } => write!(
                formatter,
                "The chiral flag is unset, but {} {} read as absolute.",
                counted(
                    elements.len(),
                    "drawn configuration",
                    "drawn configurations"
                ),
                if elements.len() == 1 { "is" } else { "are" }
            ),
        }
    }
}

/// One final canonical structure and its source report.
///
/// Atom and bond order is the source atom- and bond-block order. Each
/// connected component is one molecule of the topology, under a synthetic
/// hierarchy of one `UNL` residue per molecule in chain `A`.
#[derive(Debug, Clone, PartialEq)]
pub struct MolfileInterpretation {
    structure: Structure,
    report: MolfileInterpretationReport,
    omitted: Vec<MolfileUnsupported>,
}

impl MolfileInterpretation {
    /// The interpreted structure.
    pub fn structure(&self) -> &Structure {
        &self.structure
    }

    /// The topology of [`Self::structure`].
    pub fn topology(&self) -> &Topology {
        self.structure.topology()
    }

    /// Source correspondence and diagnostics.
    pub fn report(&self) -> &MolfileInterpretationReport {
        &self.report
    }

    /// Unsupported source content omitted under
    /// [`UnsupportedContent::Report`]; empty otherwise.
    pub fn omitted(&self) -> &[MolfileUnsupported] {
        &self.omitted
    }

    /// The topology of [`Self::structure`], without copying it.
    pub fn into_topology(self) -> std::sync::Arc<Topology> {
        self.structure.shared_topology()
    }

    /// The interpreted structure, discarding the report.
    pub fn into_structure(self) -> Structure {
        self.structure
    }

    /// The structure, the report, and the omitted content.
    pub fn into_parts(
        self,
    ) -> (
        Structure,
        MolfileInterpretationReport,
        Vec<MolfileUnsupported>,
    ) {
        (self.structure, self.report, self.omitted)
    }
}

/// Places each molecule of the draft in its own `UNL` residue of chain `A`,
/// numbered from 1 in molecule order.
fn add_synthetic_hierarchy(editor: &mut TopologyEditor) -> Result<(), FormatError> {
    let components = editor.connected_components();
    if components.is_empty() {
        return Ok(());
    }
    let chain = editor.add_chain("A", None).map_err(chemistry)?;
    for (index, atoms) in components.into_iter().enumerate() {
        let sequence = i32::try_from(index + 1)
            .map_err(|_| chemistry(CapacityExceeded::new(Countable::Residue)))?;
        let residue = editor
            .add_residue(
                chain,
                "UNL",
                Some(sequence),
                Some(sequence.to_string()),
                None,
            )
            .map_err(chemistry)?;
        for atom in atoms {
            editor
                .set_atom_residue(atom, Some(residue))
                .map_err(chemistry)?;
        }
    }
    Ok(())
}

/// Interprets source assertions and tetrahedral configurations carried by 3D
/// coordinates. Coordinate inference uses the shared chemical eligibility and
/// symmetry model; explicit unknown configurations remain unknown. Derived
/// perception is temporary and is not installed on the published topology.
/// Unsupported valence retains the graph with a diagnostic instead of imposing
/// strict perception on document import. Resource failures remain errors.
pub(crate) fn interpret_molfile_document(
    document: &MolfileDocument,
    options: MolfileInterpretOptions,
) -> Result<MolfileInterpretation, FormatError> {
    let omitted = match options.unsupported {
        UnsupportedContent::Reject => {
            if let Some(unsupported) = document.unsupported().first() {
                return Err(interpret_error_at(
                    DiagnosticKind::Unsupported,
                    unsupported.location(),
                    format!("The {} is not supported.", unsupported.content()),
                ));
            }
            Vec::new()
        }
        UnsupportedContent::Report => document.unsupported().to_vec(),
    };
    let StagedMolfile {
        mut editor,
        geometry,
        mut source_stereo,
        implicit_charges,
    } = stage_molfile(document)?;
    let atom_lines = document
        .atoms()
        .iter()
        .map(MolfileAtom::location)
        .collect::<Vec<_>>();
    let bond_lines = document
        .bonds()
        .iter()
        .map(|bond| bond.location())
        .collect::<Vec<_>>();
    let atom_cfg = editor
        .atom_ids()
        .zip(document.atoms())
        .filter_map(|(id, atom)| atom.parity.map(|parity| (id, parity, atom.location)))
        .collect::<Vec<_>>();
    let tetrahedral_centers = source_stereo
        .iter()
        .filter(|mark| {
            matches!(
                mark.kind,
                SourceStereoBondMarkKind::WedgeUp
                    | SourceStereoBondMarkKind::WedgeDown
                    | SourceStereoBondMarkKind::WedgeEither
            )
        })
        .map(|mark| mark.from)
        .chain(atom_cfg.iter().map(|(atom, _, _)| *atom))
        .collect::<Vec<_>>();
    materialize_molfile_stereo_hydrogens(&mut editor, tetrahedral_centers);
    source_stereo.extend(crate::io::molfile_double_bond_geometry_marks(
        editor.graph(),
        &source_stereo,
    ));
    let first_location = atom_lines.first().copied();
    let mut contradicted_parities = Vec::new();
    let mut publication_report =
        canonicalize_molecule_for_publication(&mut editor, Some(&geometry), &source_stereo)
            .map_err(|error| {
                interpret_error(
                    DiagnosticKind::Chemistry,
                    canonicalization_error_location(&error, &atom_lines, &bond_lines),
                    "Cannot publish the molecule.",
                )
                .with_source(error)
            })?;
    // A drawn configuration the coordinates do not specify was never
    // asserted, so nothing reports its removal. Classifying the double
    // bonds perceives the graph, which a drawing without E/Z skips.
    let double_bonds = if crate::io::has_specified_double_bond_stereo(editor.graph()) {
        molfile_coordinate_double_bonds(&editor.snapshot_keeping_ids(), &geometry)?
    } else {
        None
    };
    if let Some(double_bonds) = double_bonds {
        crate::io::remove_unkept_source_stereo(
            &mut editor,
            &double_bonds,
            &mut publication_report.created_stereo_elements,
        );
    }
    publication_report
        .created_stereo_elements
        .extend(install_v3000_atom_cfg(
            &mut editor,
            &atom_cfg,
            &geometry,
            &mut contradicted_parities,
        )?);
    // Coordinates specify the configurations of a conformation, so only a
    // drawing's wedges and parities depend on the chiral flag.
    let drawing = molfile_coordinates_are_flat(&molfile_points(editor.graph(), &geometry)?);
    let (inferred, unsupported_valence) =
        match molfile_coordinate_stereo(&editor.snapshot_keeping_ids(), &geometry)? {
            Ok(inferred) => (inferred, None),
            Err(error) => (Vec::new(), Some(error)),
        };
    let centers = inferred
        .iter()
        .filter_map(|element| match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => Some(stereo.center),
            _ => None,
        })
        .collect::<Vec<_>>();
    materialize_molfile_stereo_hydrogens(&mut editor, centers);
    for element in inferred {
        publication_report.created_stereo_elements.push(
            editor.add_stereo_element(element).map_err(|error| {
                interpret_error(
                    DiagnosticKind::Chemistry,
                    first_location,
                    "Cannot add the stereochemistry of the coordinates.",
                )
                .with_source(error)
            })?,
        );
    }
    install_molfile_stereo_groups(&mut editor, document.stereo_groups())?;
    // A wedge or parity at an atom that is no stereocenter asserts
    // nothing, so its removal is not reported.
    crate::io::remove_nonstereogenic_source_stereo(
        &mut editor,
        &mut publication_report.created_stereo_elements,
    );
    add_synthetic_hierarchy(&mut editor)?;
    // Publication renumbers stereo elements densely in their order, after
    // pruning what is no longer eligible; atoms and bonds are never deleted,
    // so they keep their source indices.
    editor.prune_ineligible_stereo();
    let stereo_ids = editor
        .stereo_element_ids()
        .enumerate()
        .map(|(dense, id)| (id, StereoElementId::from_index(dense)))
        .collect::<BTreeMap<_, _>>();
    let (topology, ids) = editor.publish().map_err(|error| {
        interpret_error(
            DiagnosticKind::Chemistry,
            first_location,
            "Cannot publish the molecule.",
        )
        .with_source(error)
    })?;
    debug_assert!(
        ids.is_identity()
            || ids
                .atoms()
                .iter()
                .enumerate()
                .all(|(old, new)| { new.is_some_and(|new| new.index() == old) })
    );
    // Staged atoms are source atoms, so each violation has a source line.
    let valence_issue = unsupported_valence.map(|error: PerceptionError| {
        let violations = error.violations().to_vec();
        let first = violations
            .first()
            .expect("a valence error has a violation")
            .atom();
        MolfileFinding::CoordinateStereoValenceUnsupported {
            atom: first,
            location: atom_lines[first.index()],
            violations,
        }
    });
    let created_stereo_elements = publication_report
        .created_stereo_elements
        .into_iter()
        .filter_map(|element| stereo_ids.get(&element).copied())
        .collect();
    let positions = geometry.to_positions(&topology).map_err(|error| {
        interpret_error(
            DiagnosticKind::Chemistry,
            first_location,
            "Cannot keep the coordinates of the published molecule.",
        )
        .with_source(error)
    })?;
    let mut warnings = publication_report
        .warnings
        .into_iter()
        .filter_map(|warning| {
            Some(match warning {
                NormalizationWarning::ConflictingAtropisomericWedgeMarks { axis, mark_count } => {
                    MolfileFinding::ConflictingAtropisomericWedgeMarks {
                        axis,
                        location: bond_lines[axis.index()],
                        mark_count,
                    }
                }
                NormalizationWarning::AmbiguousAlleneWedgeMarks { center, mark_count } => {
                    MolfileFinding::AmbiguousAlleneWedgeMarks {
                        center,
                        location: atom_lines[center.index()],
                        mark_count,
                    }
                }
                NormalizationWarning::AmbiguousTetrahedralWedgeMarks { center, mark_count } => {
                    MolfileFinding::AmbiguousTetrahedralWedgeMarks {
                        center,
                        location: atom_lines[center.index()],
                        mark_count,
                    }
                }
                // A mark at no stereocenter asserts nothing.
                NormalizationWarning::StrayWedge { .. } => return None,
                NormalizationWarning::UnrepresentableWedgeStereo { atom, bond, reason } => {
                    MolfileFinding::UnrepresentableStereo {
                        atom,
                        bond,
                        reason,
                        location: bond_lines[bond.index()],
                    }
                }
                NormalizationWarning::UnpairedDirectionalBondMark { .. } => {
                    unreachable!("Molfile records have no directional bond marks")
                }
            })
        })
        .collect::<Vec<_>>();
    warnings.extend(valence_issue);
    warnings.extend(contradicted_parities.into_iter().map(|(center, location)| {
        MolfileFinding::AtomParityContradictsCoordinates { center, location }
    }));
    warnings.extend(
        implicit_charges.iter().flat_map(|(&atom, implicit)| {
            implicit.iter().map(move |implicit| implicit.issue(atom))
        }),
    );
    if drawing && !document.chiral_flag() {
        let elements = topology
            .stereo_elements()
            .filter(|(_, element)| {
                element.is_specified()
                    && element.group.is_none()
                    && !matches!(element.kind, StereoElementKind::DoubleBond(_))
            })
            .map(|(id, _)| id)
            .collect::<Vec<_>>();
        if !elements.is_empty() {
            warnings.push(MolfileFinding::AbsoluteStereoWithoutChiralFlag { elements });
        }
    }
    let atom_mappings = topology
        .atom_ids()
        .map(|atom| MolfileAtomMapping {
            atom,
            location: atom_lines[atom.index()],
        })
        .collect();
    let bond_mappings = topology
        .bond_ids()
        .map(|bond| MolfileBondMapping {
            bond,
            location: bond_lines[bond.index()],
        })
        .collect();
    let issues = warnings
        .iter()
        .map(|finding| finding.to_issue(&topology))
        .collect();
    let structure = Structure::new(topology, positions).map_err(|error| {
        interpret_error(
            DiagnosticKind::Chemistry,
            None,
            "Cannot build the structure.",
        )
        .with_source(error)
    })?;
    Ok(MolfileInterpretation {
        structure,
        report: MolfileInterpretationReport {
            atom_mappings,
            bond_mappings,
            created_stereo_elements,
            issues,
        },
        omitted,
    })
}

/// Installs V3000 atom parities. A specified parity that contradicts the
/// atom's 3D coordinates is skipped and recorded in `contradicted`, leaving the
/// center to coordinate inference; flat drawings never contradict a parity. A
/// parity at an atom without tetrahedral carriers marks no stereocenter and
/// is skipped.
fn install_v3000_atom_cfg(
    molecule: &mut TopologyEditor,
    declarations: &[(AtomIndex, MolfileAtomParity, SourceLocation)],
    geometry: &dyn crate::algorithms::AtomPositionSource,
    contradicted: &mut Vec<(AtomIndex, SourceLocation)>,
) -> Result<Vec<StereoElementId>, FormatError> {
    let mut created = Vec::new();
    for &(center, parity, location) in declarations {
        let error = |kind, message: String| interpret_error_at(kind, location, message);
        // Staged atoms keep atom-block order. CTfile parity uses
        // that order, except hydrogen (explicit or omitted) is numbered last.
        // A parity at an atom without tetrahedral carriers, as at an
        // inverting or protonated amine nitrogen, marks no stereocenter.
        let Some(carriers) = crate::io::source_tetrahedral_carriers(molecule.graph(), center)
        else {
            continue;
        };
        let mut orientation = match parity {
            MolfileAtomParity::Odd => Some(TetrahedralOrientation::CounterClockwise),
            MolfileAtomParity::Even => Some(TetrahedralOrientation::Clockwise),
            MolfileAtomParity::Either => None,
        };
        let is_hydrogen = |carrier: &crate::molecule::StereoCarrier| match carrier {
            crate::molecule::StereoCarrier::Atom(atom) => molecule
                .atom(*atom)
                .is_some_and(|atom| atom.element.symbol() == "H"),
            crate::molecule::StereoCarrier::ImplicitHydrogen => true,
            crate::molecule::StereoCarrier::ImplicitLonePair => false,
        };
        let hydrogen_swaps = carriers
            .iter()
            .enumerate()
            .filter(|(_, carrier)| is_hydrogen(carrier))
            .map(|(index, _)| {
                carriers[index + 1..]
                    .iter()
                    .filter(|carrier| !is_hydrogen(carrier))
                    .count()
            })
            .sum::<usize>();
        if hydrogen_swaps % 2 != 0 {
            orientation = orientation.map(TetrahedralOrientation::inverted);
        }
        if orientation.is_some_and(|asserted| {
            crate::algorithms::tetrahedral_orientation_at(
                molecule.graph(),
                geometry,
                center,
                &carriers,
            )
            .is_some_and(|observed| observed != asserted)
        }) {
            contradicted.push((center, location));
            continue;
        }
        let existing = molecule
            .stereo_elements()
            .find_map(|(id, element)| match &element.kind {
                StereoElementKind::Tetrahedral(stereo) if stereo.center == center => {
                    Some((id, stereo.clone()))
                }
                _ => None,
            });
        if let Some((id, mut stereo)) = existing {
            if let (Some(existing), Some(asserted)) = (stereo.orientation, orientation) {
                if existing != asserted {
                    return Err(error(
                        DiagnosticKind::Inconsistent,
                        "The atom's V3000 CFG contradicts its wedge bonds.".into(),
                    ));
                }
            } else if orientation.is_none() && stereo.orientation.is_some() {
                stereo.orientation = None;
                molecule
                    .replace_stereo_element(
                        id,
                        StereoElement::new(StereoElementKind::Tetrahedral(stereo)),
                    )
                    .map_err(|cause| {
                        error(
                            DiagnosticKind::Chemistry,
                            "Cannot replace the stereocenter.".to_owned(),
                        )
                        .with_source(cause)
                    })?;
            }
        } else {
            let id = molecule
                .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
                    TetrahedralStereo {
                        center,
                        carriers: carriers
                            .try_into()
                            .expect("source tetrahedral carriers number four"),
                        orientation,
                    },
                )))
                .map_err(|cause| {
                    error(
                        DiagnosticKind::Chemistry,
                        "Cannot add the stereocenter.".to_owned(),
                    )
                    .with_source(cause)
                })?;
            created.push(id);
        }
    }
    Ok(created)
}

fn install_molfile_stereo_groups(
    molecule: &mut TopologyEditor,
    groups: &[MolfileStereoGroup],
) -> Result<(), FormatError> {
    if groups.is_empty() {
        return Ok(());
    }
    // A group is installed per molecule: an absolute group that spans
    // several is split at their boundaries.
    let mut component_of = vec![0; molecule.atom_slot_count()];
    for (component, atoms) in molecule.connected_components().into_iter().enumerate() {
        for atom in atoms {
            component_of[atom.index()] = component;
        }
    }
    for group in groups {
        let error = |kind, message: &str| interpret_error_at(kind, group.location, message);
        let kind = match group.kind {
            MolfileStereoGroupKind::Absolute => StereoGroupKind::Absolute,
            MolfileStereoGroupKind::Or(_) => StereoGroupKind::Or,
            MolfileStereoGroupKind::And(_) => StereoGroupKind::And,
        };
        let mut by_component = BTreeMap::<usize, Vec<AtomIndex>>::new();
        for &source in &group.atoms {
            let atom = AtomIndex::from_index(source);
            if molecule.atom(atom).is_some() {
                by_component
                    .entry(component_of[atom.index()])
                    .or_default()
                    .push(atom);
            }
        }
        if by_component.len() > 1 && kind != StereoGroupKind::Absolute {
            return Err(error(
                DiagnosticKind::Unsupported,
                "A relative V3000 stereo group spans disconnected molecules. It is not supported.",
            ));
        }
        for atoms in by_component.into_values() {
            let mut seen_atoms = BTreeSet::new();
            let mut members = BTreeSet::new();
            for atom in atoms {
                if !seen_atoms.insert(atom) {
                    return Err(error(
                        DiagnosticKind::Inconsistent,
                        "A V3000 stereo group lists an atom twice.",
                    ));
                }
                let candidates = molfile_stereo_group_members_at_atom(molecule.graph(), atom);
                let [member] = candidates.as_slice() else {
                    return Err(error(
                        DiagnosticKind::Chemistry,
                        "A V3000 stereo group atom is not one stereocenter or atropisomeric axis.",
                    ));
                };
                members.insert(*member);
            }
            molecule
                .add_stereo_group(StereoGroup {
                    kind,
                    members: members.into_iter().collect(),
                })
                .map_err(|cause| {
                    error(
                        DiagnosticKind::Chemistry,
                        "Cannot add the V3000 stereo group.",
                    )
                    .with_source(cause)
                })?;
        }
    }
    Ok(())
}

pub(super) fn molfile_stereo_group_members_at_atom<L: SlotLiveness>(
    molecule: &Graph<L>,
    atom: AtomIndex,
) -> Vec<StereoElementId> {
    molecule
        .stereo_elements()
        .filter_map(|(id, element)| {
            let matches = match &element.kind {
                StereoElementKind::Tetrahedral(stereo) => stereo.center == atom,
                StereoElementKind::Allene(stereo) => stereo.center == atom,
                StereoElementKind::Axis(stereo) => molecule
                    .bond(stereo.axis)
                    .is_some_and(|bond| bond.a() == atom || bond.b() == atom),
                StereoElementKind::DoubleBond(_) => false,
            };
            matches.then_some(id)
        })
        .collect()
}

pub(super) fn materialize_molfile_stereo_hydrogens(
    molecule: &mut TopologyEditor,
    centers: impl IntoIterator<Item = AtomIndex>,
) {
    for center in centers {
        let Some(atom) = molecule.atom(center) else {
            continue;
        };
        // Molfile's omitted fourth substituent is an implicit hydrogen when
        // its atom valence permits one. Resolve that format convention into a
        // fixed carrier before the represented-only normalization kernel runs.
        // No installed perception or unmarked coordinate inference is involved.
        if !atom.hydrogens.is_inferred()
            || molecule.incident_bonds(center).map(Iterator::count) != Some(3)
            || crate::molecule::valence_model::rdkit_inferred_hydrogen_count(
                molecule.graph(),
                center,
                atom,
            ) != 1
        {
            continue;
        }
        molecule
            .atom_mut(center)
            .expect("source stereo center exists")
            .set_hydrogens(ImplicitHydrogens::Fixed(1));
    }
}

/// Whether Molfile coordinates form a flat XY drawing rather than a
/// conformation. Import and the writer's header dimension code share it.
pub(super) fn molfile_coordinates_are_flat(points: &[Point3]) -> bool {
    points
        .first()
        .is_none_or(|first| points.iter().all(|point| point.z == first.z))
}

fn molfile_points<L: SlotLiveness>(
    molecule: &Graph<L>,
    geometry: &dyn crate::algorithms::AtomPositionSource,
) -> Result<Vec<Point3>, FormatError> {
    molecule
        .atom_ids()
        .map(|atom| {
            geometry.position_value(atom).ok_or_else(|| {
                interpret_error(
                    DiagnosticKind::Chemistry,
                    None,
                    format!(
                        "{} has no coordinates.",
                        crate::diagnostics::Capitalized(atom)
                    ),
                )
            })
        })
        .collect()
}

/// The double bonds whose E/Z the coordinates, flat or not, specify: those
/// eligible before graph-symmetry analysis, so neither an aromatic bond nor
/// one with an endpoint bearing two identical terminal ligands (`=CH2` with
/// drawn hydrogens, `=C(CH3)2`), whose drawing has no configuration to
/// assert. `None` for a graph outside the valence model, which coordinate
/// tetrahedra report, and for a flat drawing whose graph cannot be
/// perceived; every drawn double bond then keeps its configuration. Import
/// and writer planning share it.
pub(super) fn molfile_coordinate_double_bonds(
    molecule: &Topology,
    geometry: &dyn crate::algorithms::AtomPositionSource,
) -> Result<Option<BTreeSet<BondIndex>>, FormatError> {
    let flat = molfile_coordinates_are_flat(&molfile_points(molecule.graph(), geometry)?);
    match crate::algorithms::locally_eligible_double_bonds(molecule) {
        Ok(bonds) => Ok(Some(bonds)),
        Err(crate::algorithms::StereoError::Perception(error))
            if error.kind() == PerceptionErrorKind::InvalidValence =>
        {
            Ok(None)
        }
        Err(_) if flat => Ok(None),
        Err(error) => Err(interpret_error(
            DiagnosticKind::Chemistry,
            None,
            "Cannot classify the double bonds of the coordinates.",
        )
        .with_source(error)),
    }
}

/// The tetrahedral and allene configurations a conformation's coordinates
/// specify. Uses the same detached inference for import and for lossless
/// writer planning. A flat XY drawing carries them through annotations only.
/// The inner error is a valence outside the coordinate-stereo model, for
/// which no configuration is inferred.
pub(super) fn molfile_coordinate_stereo(
    molecule: &Topology,
    geometry: &dyn crate::algorithms::AtomPositionSource,
) -> Result<Result<Vec<StereoElement>, PerceptionError>, FormatError> {
    let points = molfile_points(molecule.graph(), geometry)?;
    if molfile_coordinates_are_flat(&points) {
        return Ok(Ok(Vec::new()));
    }
    let positions = Positions::from_angstrom(points).map_err(chemistry)?;
    let inferred = match crate::stereo::coordinates::infer_coordinate_stereo(
        molecule,
        &positions,
        Default::default(),
    ) {
        Ok(inferred) => inferred,
        Err(crate::algorithms::StereoError::Perception(error))
            if error.kind() == PerceptionErrorKind::InvalidValence =>
        {
            return Ok(Err(error))
        }
        Err(error) => {
            return Err(interpret_error(
                DiagnosticKind::Chemistry,
                None,
                "Cannot infer stereochemistry from the coordinates.",
            )
            .with_source(error))
        }
    };
    Ok(Ok(inferred
        .elements
        .into_iter()
        .filter(|element| {
            matches!(
                element.kind,
                StereoElementKind::Tetrahedral(_) | StereoElementKind::Allene(_)
            )
        })
        .collect()))
}

fn canonicalization_error_location(
    error: &NormalizationError,
    atom_lines: &[SourceLocation],
    bond_lines: &[SourceLocation],
) -> Option<SourceLocation> {
    error
        .bond_location_hint()
        .and_then(|bond| bond_lines.get(bond.index()).copied())
        .or_else(|| {
            error
                .atom_location_hint()
                .and_then(|atom| atom_lines.get(atom.index()).copied())
        })
}

#[cfg(test)]
mod tests;
