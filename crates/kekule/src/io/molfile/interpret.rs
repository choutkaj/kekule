//! Interpretation of Molfile and SDF records: the represented graph, stereo
//! from bond marks, atom parities, and 3D coordinates, and one structure with
//! one molecule instance per connected component, with source-line reports.
use crate::diagnostics::{
    counted, CapacityExceeded, Countable, DiagnosticKind, Format, FormatError, SourceLocation,
    UnsupportedContent,
};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::num::{NonZeroU16, NonZeroU32};

use crate::algorithms::{
    implied_charges, incomplete_metal_valence, is_metal_donor, ImpliedCharges, ValenceError,
};
use crate::io::{
    canonicalize_molecule_for_publication, localize_source_aromatic_bonds, NormalizationError,
    NormalizationWarning, SourceStereoBondMark, SourceStereoBondMarkKind,
};
use crate::math::Point3;
use crate::molecule::{
    Atom, AtomId, AtomRadical, BondId, BondOrder, Element, Graph, ImplicitHydrogens, Molecule,
    MoleculeEditor, SlotLiveness,
};
use crate::molecule::{
    StereoElement, StereoElementId, StereoElementKind, StereoGroup, StereoGroupKind,
    TetrahedralOrientation, TetrahedralStereo,
};
use crate::structure::{Positions, Structure, StructureBuildError, StructureBuilder};
use crate::topology::Topology;
use crate::units::{Quantity, ANGSTROM};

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
    molecule: &mut MoleculeEditor,
    atom: AtomId,
    declaration: &MolfileAtom,
    declared_valence: u8,
    source_aromatic_bonds: &BTreeSet<BondId>,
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
        .hydrogens = ImplicitHydrogens::Fixed(explicit);
    Ok(())
}

/// The represented graph before component partitioning and publication.
struct StagedMolfile {
    editor: MoleculeEditor,
    geometry: StagedCoordinates,
    source_stereo: Vec<SourceStereoBondMark>,
    /// Staged atoms whose drawing leaves their charge implicit.
    implicit_charges: BTreeMap<AtomId, Vec<ImplicitCharge>>,
}

/// A staged atom whose drawing leaves its charge or hydrogens implicit, with
/// its source line.
#[derive(Debug, Clone, Copy)]
enum ImplicitCharge {
    /// An atom charged here ([`implied_charges`]).
    Charged(i8, SourceLocation),
    /// An atom charged +1 here, whose staged neighbor takes -1, with the
    /// neighbor's source line.
    Separated(AtomId, SourceLocation, SourceLocation),
    /// A metal donor ([`is_metal_donor`]), given no hydrogens here.
    MetalDonor(SourceLocation),
    /// A main-group metal at a valence its element does not allow.
    Metal(u8, SourceLocation),
}

impl ImplicitCharge {
    /// The issue reporting it on the published `atom`, with `published`
    /// mapping staged atoms of the same component.
    fn issue(self, atom: AtomId, published: &BTreeMap<AtomId, AtomId>) -> MolfileInterpretIssue {
        match self {
            Self::Charged(charge, location) => MolfileInterpretIssue::ChargeFromBonds {
                atom,
                location,
                charge,
            },
            Self::Separated(acceptor, location, acceptor_location) => {
                MolfileInterpretIssue::ChargesSeparated {
                    atom,
                    acceptor: published[&acceptor],
                    location,
                    acceptor_location,
                }
            }
            Self::MetalDonor(location) => MolfileInterpretIssue::MetalDonor { atom, location },
            Self::Metal(valence, location) => MolfileInterpretIssue::MetalValenceIncomplete {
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
    editor: &mut MoleculeEditor,
    document: &MolfileDocument,
) -> BTreeMap<AtomId, Vec<ImplicitCharge>> {
    let atoms = editor
        .graph()
        .atoms()
        .map(|(id, _)| id)
        .zip(document.atoms().iter().map(MolfileAtom::location))
        .collect::<Vec<_>>();
    let mut found = BTreeMap::<AtomId, Vec<ImplicitCharge>>::new();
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

fn set_charge(editor: &mut MoleculeEditor, atom: AtomId, charge: i8) {
    editor
        .atom_mut(atom)
        .expect("staged atoms are live")
        .set_formal_charge(charge);
}

/// Builds the represented graph from decoded atoms and bonds in source order,
/// so staging IDs index the document's atom and bond blocks.
fn stage_molfile(document: &MolfileDocument) -> Result<StagedMolfile, FormatError> {
    let mut editor = MoleculeEditor::new();
    let mut geometry = StagedCoordinates::with_atom_capacity(document.atoms().len(), ANGSTROM)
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
        geometry
            .set_position(id, Quantity::new(atom.position, ANGSTROM))
            .map_err(|error| {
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
    atom: AtomId,
    location: SourceLocation,
}

impl MolfileAtomMapping {
    /// The interpreted atom, local to its molecule.
    pub const fn atom(&self) -> AtomId {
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
    bond: BondId,
    location: SourceLocation,
}

impl MolfileBondMapping {
    /// The interpreted bond, local to its molecule.
    pub const fn bond(&self) -> BondId {
        self.bond
    }

    /// The source bond line.
    pub const fn location(&self) -> SourceLocation {
        self.location
    }
}

/// Source correspondence and diagnostics of one interpreted component.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct MolfileInterpretationReport {
    atom_mappings: Vec<MolfileAtomMapping>,
    bond_mappings: Vec<MolfileBondMapping>,
    created_stereo_elements: Vec<StereoElementId>,
    issues: Vec<MolfileInterpretIssue>,
}

impl MolfileInterpretationReport {
    /// The source line of every atom of the molecule, in source order.
    pub fn atom_mappings(&self) -> &[MolfileAtomMapping] {
        &self.atom_mappings
    }

    /// The source line of every bond of the molecule, in source order.
    pub fn bond_mappings(&self) -> &[MolfileBondMapping] {
        &self.bond_mappings
    }

    /// Canonical stereo elements decoded from source bond marks.
    pub fn created_stereo_elements(&self) -> &[StereoElementId] {
        &self.created_stereo_elements
    }

    /// Nonfatal diagnostics for the molecule.
    pub fn issues(&self) -> &[MolfileInterpretIssue] {
        &self.issues
    }
}

/// Nonfatal source-representation diagnostic produced during interpretation.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum MolfileInterpretIssue {
    /// Incompatible wedge marks cannot specify an axis configuration. The
    /// source document retains the marks; the interpreted graph omits that
    /// assertion and preserves its connectivity and unrelated stereo.
    ConflictingAtropisomericWedgeMarks {
        /// The axis bond.
        axis: BondId,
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
        atom: AtomId,
        /// Its source line.
        location: SourceLocation,
        /// Why the valence is outside the model, with one violation per
        /// atom, naming the atoms of the published molecule.
        error: crate::algorithms::ValenceError,
    },
    /// Wedge geometry does not establish one configuration. A single mark may
    /// be ambiguous; no represented stereo is created from an invalid drawing.
    AmbiguousTetrahedralWedgeMarks {
        /// The stereocenter.
        center: AtomId,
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
        center: AtomId,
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
        center: AtomId,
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
        atom: AtomId,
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
        atom: AtomId,
        /// The neighbor, charged -1.
        acceptor: AtomId,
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
        atom: AtomId,
        /// Its source line.
        location: SourceLocation,
    },
    /// An alkali, alkaline-earth, or p-block metal atom with inferred
    /// hydrogens has a valence its element and charge do not allow, as a tin
    /// atom with three bonds or an unbonded neutral sodium atom. It takes no
    /// hydrides; the source likely omits a charge, a bond, or a hydrogen.
    MetalValenceIncomplete {
        /// The metal atom.
        atom: AtomId,
        /// Its source line.
        location: SourceLocation,
        /// Its valence: bond orders and radical electrons.
        valence: u8,
    },
    /// A wedge, hash, or wavy bond marks no stereocenter or atropisomeric
    /// axis, as one drawn from a methyl, a methylene, a trigonal atom, or an
    /// amine nitrogen does. The mark is dropped, as RDKit drops it; the
    /// source document keeps it.
    StrayWedge {
        /// The marked bond.
        bond: BondId,
        /// The source line of the bond.
        location: SourceLocation,
    },
    /// A V3000 atom `CFG` parity marks no stereocenter, as one at a
    /// phosphate phosphorus, an amine nitrogen, a norbornane bridgehead, or
    /// an atom with two equivalent ligands does. The parity is dropped; the
    /// source document keeps it.
    StrayParity {
        /// The atom with the parity.
        atom: AtomId,
        /// The source line of the atom.
        location: SourceLocation,
    },
    /// A wedge, hash, or wavy bond marks stereo at an atom that kekule
    /// cannot represent, such as an octahedral metal center or a phosphine
    /// bound to a metal by a coordination bond. The mark is dropped, so the
    /// stereo is lost; the source document keeps it.
    UnrepresentableStereo {
        /// The marked atom.
        atom: AtomId,
        /// The marked bond.
        bond: BondId,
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

/// Writes the issue as one or two sentences, such as `The stereo mark on the
/// bond at line 14 is not read. The marked atom has more than four
/// neighbors.` Atoms and bonds are named by their source lines.
impl fmt::Display for MolfileInterpretIssue {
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
                error,
            } => {
                let subject = format!("The atom at {location}");
                match error
                    .violations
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
            Self::StrayWedge { location, .. } => write!(
                formatter,
                "The stereo mark on the bond at {location} marks no stereocenter or axis. It \
                 is not read."
            ),
            Self::StrayParity { location, .. } => write!(
                formatter,
                "The parity of the atom at {location} marks no stereocenter. It is not read."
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

/// One final canonical structure and source reports in molecule-instance order.
///
/// Each connected component is one instance. Dense atom order is the source
/// atom-block order, so components may interleave in the dense order.
#[derive(Debug, Clone, PartialEq)]
pub struct MolfileInterpretation {
    structure: Structure,
    reports: Vec<MolfileInterpretationReport>,
    omitted: Vec<MolfileUnsupported>,
}

impl MolfileInterpretation {
    /// The interpreted structure, with one molecule instance per connected
    /// component.
    pub fn structure(&self) -> &Structure {
        &self.structure
    }

    /// The topology of [`Self::structure`].
    pub fn topology(&self) -> &Topology {
        self.structure.topology()
    }

    /// One component report per molecule instance, in topology instance order.
    /// Atom, bond, and stereo IDs in each report are local to that molecule.
    pub fn reports(&self) -> &[MolfileInterpretationReport] {
        &self.reports
    }

    /// Unsupported source content omitted under
    /// [`UnsupportedContent::Report`]; empty otherwise.
    pub fn omitted(&self) -> &[MolfileUnsupported] {
        &self.omitted
    }

    /// Borrows each molecule definition once per instance, in topology instance
    /// order.
    pub fn molecules(&self) -> impl ExactSizeIterator<Item = &Molecule> + DoubleEndedIterator {
        self.topology()
            .instances()
            .map(|instance| instance.molecule())
    }

    /// Clones each molecule definition once per instance, in topology instance
    /// order.
    pub fn into_molecules(self) -> Vec<Molecule> {
        self.molecules().cloned().collect()
    }

    /// Retains the exact topology allocation, including its synthetic hierarchy.
    pub fn into_topology(self) -> std::sync::Arc<Topology> {
        self.structure.shared_topology()
    }

    /// The interpreted structure, discarding the reports.
    pub fn into_structure(self) -> Structure {
        self.structure
    }

    /// The structure, the component reports, and the omitted content.
    pub fn into_parts(
        self,
    ) -> (
        Structure,
        Vec<MolfileInterpretationReport>,
        Vec<MolfileUnsupported>,
    ) {
        (self.structure, self.reports, self.omitted)
    }
}

fn publish_molfile_components(
    components: Vec<(Molecule, Positions, MolfileInterpretationReport)>,
    omitted: Vec<MolfileUnsupported>,
) -> Result<MolfileInterpretation, StructureBuildError> {
    let mut builder = StructureBuilder::new();
    let mut reports = Vec::with_capacity(components.len());
    let mut lines = Vec::new();
    let chain = builder
        .topology_mut()
        .hierarchy_mut()
        .add_chain("A", None)?;
    for (index, (molecule, positions, report)) in components.into_iter().enumerate() {
        let atom_ids = molecule.atom_ids().collect::<Vec<_>>();
        let instance = builder.add_molecule(molecule, &positions)?;
        let sequence = i32::try_from(index + 1).map_err(|_| {
            StructureBuildError::CapacityExceeded(CapacityExceeded::new(Countable::Residue))
        })?;
        let hierarchy = builder.topology_mut().hierarchy_mut();
        let residue = hierarchy.add_residue(
            chain,
            "UNL",
            Some(sequence),
            Some(sequence.to_string()),
            None,
        )?;
        for atom in atom_ids {
            hierarchy.add_atom_site(
                residue,
                crate::topology::InstanceAtomId::new(instance, atom),
                crate::topology::AtomSiteMetadata::default(),
            )?;
        }
        lines.extend(report.atom_mappings.iter().map(|mapping| {
            (
                mapping.location,
                crate::topology::InstanceAtomId::new(instance, mapping.atom),
            )
        }));
        reports.push(report);
    }
    // Dense atom order follows the atom block, even when components interleave.
    lines.sort_unstable_by_key(|&(location, _)| location);
    builder.set_atom_order(lines.into_iter().map(|(_, atom)| atom))?;
    Ok(MolfileInterpretation {
        structure: builder.build()?,
        reports,
        omitted,
    })
}

/// Interprets source assertions and tetrahedral configurations carried by 3D
/// coordinates. Coordinate inference uses the shared chemical eligibility and
/// symmetry model; explicit unknown configurations remain unknown. Derived
/// perception is temporary and is not installed on the published molecules.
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
        editor: mut staging,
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
    let atom_cfg = staging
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
        .chain(atom_cfg.iter().map(|(atom, _, _)| *atom));
    materialize_molfile_stereo_hydrogens(&mut staging, tetrahedral_centers);
    source_stereo.extend(crate::io::molfile_double_bond_geometry_marks(
        staging.graph(),
        &source_stereo,
    ));
    let mut components = Vec::new();
    for mut raw in partition_molfile_staging(staging, &geometry, &source_stereo)? {
        let component_location = raw
            .old_atoms
            .first()
            .and_then(|atom| atom_lines.get(atom.index()))
            .copied();
        let mut editor = raw.editor;
        let mut contradicted_parities = Vec::new();
        let mut stray_parities = Vec::new();
        let mut publication_report = canonicalize_molecule_for_publication(
            &mut editor,
            Some(&raw.geometry),
            &raw.source_stereo,
        )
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
        let double_bonds = if crate::io::has_specified_double_bond_stereo(&editor) {
            molfile_coordinate_double_bonds(&editor.snapshot_keeping_ids(), &raw.geometry)?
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
                &raw.atom_map,
                &atom_cfg,
                &raw.geometry,
                &mut contradicted_parities,
                &mut stray_parities,
            )?);
        // Coordinates specify the configurations of a conformation, so only a
        // drawing's wedges and parities depend on the chiral flag.
        let drawing = molfile_coordinates_are_flat(&molfile_points(&editor, &raw.geometry)?);
        let (inferred, unsupported_valence) =
            match molfile_coordinate_stereo(&editor.snapshot_keeping_ids(), &raw.geometry)? {
                Ok(inferred) => (inferred, None),
                Err(error) => (Vec::new(), Some(error)),
            };
        let centers = inferred.iter().filter_map(|element| match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => Some(stereo.center),
            _ => None,
        });
        materialize_molfile_stereo_hydrogens(&mut editor, centers);
        for element in inferred {
            publication_report.created_stereo_elements.push(
                editor.add_stereo_element(element).map_err(|error| {
                    interpret_error(
                        DiagnosticKind::Chemistry,
                        component_location,
                        "Cannot add the stereochemistry of the coordinates.",
                    )
                    .with_source(error)
                })?,
            );
        }
        install_molfile_stereo_groups(&mut editor, &raw.atom_map, document.stereo_groups())?;
        // A wedge or parity at an atom that is no stereocenter asserts
        // nothing. A drawn double bond is no assertion, so its removal is not
        // reported.
        for element in crate::io::remove_nonstereogenic_source_stereo(
            &mut editor,
            &mut publication_report.created_stereo_elements,
        ) {
            let marked = match &element.kind {
                StereoElementKind::Tetrahedral(stereo) => vec![stereo.center],
                StereoElementKind::Allene(stereo) => vec![stereo.left, stereo.right],
                _ => continue,
            };
            let wedges = raw
                .source_stereo
                .iter()
                .filter(|mark| {
                    marked.contains(&mark.from)
                        && matches!(
                            mark.kind,
                            crate::io::SourceStereoBondMarkKind::WedgeUp
                                | crate::io::SourceStereoBondMarkKind::WedgeDown
                                | crate::io::SourceStereoBondMarkKind::WedgeEither
                        )
                })
                .map(|mark| NormalizationWarning::StrayWedge { bond: mark.bond })
                .collect::<Vec<_>>();
            if let (true, StereoElementKind::Tetrahedral(stereo)) =
                (wedges.is_empty(), &element.kind)
            {
                stray_parities.extend(
                    atom_cfg
                        .iter()
                        .filter(|(source, _, _)| raw.atom_map.get(source) == Some(&stereo.center))
                        .map(|(_, _, location)| (stereo.center, *location)),
                );
            }
            publication_report.warnings.extend(wedges);
        }
        let (molecule, ids) = editor.finish_with_correspondence().map_err(|error| {
            interpret_error(
                DiagnosticKind::Chemistry,
                component_location,
                "Cannot publish the molecule.",
            )
            .with_source(error)
        })?;
        // Staged atoms are source atoms, so each violation has a source line.
        let valence_issue = unsupported_valence.map(|error| {
            let error = ValenceError {
                violations: error
                    .violations
                    .into_iter()
                    .map(|violation| {
                        let atom = ids
                            .atom(violation.atom())
                            .expect("valence violations name source atoms");
                        violation.with_atom(atom)
                    })
                    .collect(),
            };
            let first = error
                .violations
                .first()
                .expect("a valence error has a violation")
                .atom();
            let source = raw
                .atom_map
                .iter()
                .find_map(|(source, staged)| (ids.atom(*staged) == Some(first)).then_some(*source))
                .expect("published atoms map to source atoms");
            MolfileInterpretIssue::CoordinateStereoValenceUnsupported {
                atom: first,
                location: atom_lines[source.index()],
                error,
            }
        });
        // Publication renumbers IDs densely and may prune canonicalized stereo.
        for target in raw.atom_map.values_mut() {
            *target = ids
                .atom(*target)
                .expect("interpreted atoms survive publication");
        }
        for target in raw.bond_map.values_mut() {
            *target = ids
                .bond(*target)
                .expect("interpreted bonds survive publication");
        }
        publication_report.created_stereo_elements = publication_report
            .created_stereo_elements
            .into_iter()
            .filter_map(|element| ids.stereo_element(element))
            .collect();
        let positions = raw.geometry.to_positions(&molecule).map_err(|error| {
            interpret_error(
                DiagnosticKind::Chemistry,
                component_location,
                "Cannot keep the coordinates of the published molecule.",
            )
            .with_source(error)
        })?;
        let mut warnings = publication_report
            .warnings
            .into_iter()
            .map(|warning| match warning {
                NormalizationWarning::ConflictingAtropisomericWedgeMarks { axis, mark_count } => {
                    let axis = ids.bond(axis).expect("warned bonds survive publication");
                    let old = raw
                        .bond_map
                        .iter()
                        .find_map(|(old, new)| (*new == axis).then_some(*old))
                        .expect("published bonds map to source bonds");
                    MolfileInterpretIssue::ConflictingAtropisomericWedgeMarks {
                        axis,
                        location: bond_lines[old.index()],
                        mark_count,
                    }
                }
                NormalizationWarning::AmbiguousAlleneWedgeMarks { center, mark_count } => {
                    let center = ids.atom(center).expect("warned atoms survive publication");
                    let old = raw
                        .atom_map
                        .iter()
                        .find_map(|(old, new)| (*new == center).then_some(*old))
                        .expect("published atoms map to source atoms");
                    MolfileInterpretIssue::AmbiguousAlleneWedgeMarks {
                        center,
                        location: atom_lines[old.index()],
                        mark_count,
                    }
                }
                NormalizationWarning::AmbiguousTetrahedralWedgeMarks { center, mark_count } => {
                    let center = ids.atom(center).expect("warned atoms survive publication");
                    let old = raw
                        .atom_map
                        .iter()
                        .find_map(|(old, new)| (*new == center).then_some(*old))
                        .expect("published atoms map to source atoms");
                    MolfileInterpretIssue::AmbiguousTetrahedralWedgeMarks {
                        center,
                        location: atom_lines[old.index()],
                        mark_count,
                    }
                }
                NormalizationWarning::StrayWedge { bond } => {
                    let bond = ids.bond(bond).expect("warned bonds survive publication");
                    let old = raw
                        .bond_map
                        .iter()
                        .find_map(|(old, new)| (*new == bond).then_some(*old))
                        .expect("published bonds map to source bonds");
                    MolfileInterpretIssue::StrayWedge {
                        bond,
                        location: bond_lines[old.index()],
                    }
                }
                NormalizationWarning::UnrepresentableWedgeStereo { atom, bond, reason } => {
                    let bond = ids.bond(bond).expect("warned bonds survive publication");
                    let old = raw
                        .bond_map
                        .iter()
                        .find_map(|(old, new)| (*new == bond).then_some(*old))
                        .expect("published bonds map to source bonds");
                    MolfileInterpretIssue::UnrepresentableStereo {
                        atom: ids.atom(atom).expect("warned atoms survive publication"),
                        bond,
                        reason,
                        location: bond_lines[old.index()],
                    }
                }
                NormalizationWarning::UnpairedDirectionalBondMark { .. } => {
                    unreachable!("Molfile records have no directional bond marks")
                }
            })
            .collect::<Vec<_>>();
        warnings.extend(valence_issue);
        warnings.extend(contradicted_parities.into_iter().map(|(center, location)| {
            MolfileInterpretIssue::AtomParityContradictsCoordinates {
                center: ids.atom(center).expect("warned atoms survive publication"),
                location,
            }
        }));
        warnings.extend(stray_parities.into_iter().map(|(atom, location)| {
            MolfileInterpretIssue::StrayParity {
                atom: ids.atom(atom).expect("warned atoms survive publication"),
                location,
            }
        }));
        warnings.extend(raw.atom_map.iter().flat_map(|(staged, atom)| {
            implicit_charges
                .get(staged)
                .into_iter()
                .flatten()
                .map(|implicit| implicit.issue(*atom, &raw.atom_map))
        }));
        if drawing && !document.chiral_flag() {
            let elements = molecule
                .stereo_elements()
                .filter(|(_, element)| {
                    element.is_specified()
                        && element.group.is_none()
                        && !matches!(element.kind, StereoElementKind::DoubleBond(_))
                })
                .map(|(id, _)| id)
                .collect::<Vec<_>>();
            if !elements.is_empty() {
                warnings.push(MolfileInterpretIssue::AbsoluteStereoWithoutChiralFlag { elements });
            }
        }
        let atom_mappings = raw
            .atom_map
            .iter()
            .map(|(old, atom)| MolfileAtomMapping {
                atom: *atom,
                location: atom_lines[old.index()],
            })
            .collect();
        let bond_mappings = raw
            .bond_map
            .iter()
            .map(|(old, bond)| MolfileBondMapping {
                bond: *bond,
                location: bond_lines[old.index()],
            })
            .collect();
        components.push((
            molecule,
            positions,
            MolfileInterpretationReport {
                atom_mappings,
                bond_mappings,
                created_stereo_elements: publication_report.created_stereo_elements,
                issues: warnings,
            },
        ));
    }
    publish_molfile_components(components, omitted).map_err(|error| {
        interpret_error(
            DiagnosticKind::Chemistry,
            None,
            "Cannot build the structure.",
        )
        .with_source(error)
    })
}

/// Installs V3000 atom parities. A specified parity that contradicts the
/// atom's 3D coordinates is skipped and recorded in `contradicted`, leaving the
/// center to coordinate inference; flat drawings never contradict a parity. A
/// parity at an atom without tetrahedral carriers is skipped and recorded in
/// `stray`.
fn install_v3000_atom_cfg(
    molecule: &mut MoleculeEditor,
    atom_map: &BTreeMap<AtomId, AtomId>,
    declarations: &[(AtomId, MolfileAtomParity, SourceLocation)],
    geometry: &dyn crate::algorithms::AtomPositionSource,
    contradicted: &mut Vec<(AtomId, SourceLocation)>,
    stray: &mut Vec<(AtomId, SourceLocation)>,
) -> Result<Vec<StereoElementId>, FormatError> {
    let mut created = Vec::new();
    for (source, parity, location) in declarations {
        let Some(&center) = atom_map.get(source) else {
            continue;
        };
        let error = |kind, message: String| interpret_error_at(kind, *location, message);
        // Component remapping preserves atom-block order. CTfile parity uses
        // that order, except hydrogen (explicit or omitted) is numbered last.
        // A parity at an atom without tetrahedral carriers, as at an
        // inverting or protonated amine nitrogen, marks no stereocenter.
        let Some(carriers) = crate::io::source_tetrahedral_carriers(molecule, center) else {
            stray.push((center, *location));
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
            contradicted.push((center, *location));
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
    molecule: &mut MoleculeEditor,
    atom_map: &BTreeMap<AtomId, AtomId>,
    groups: &[MolfileStereoGroup],
) -> Result<(), FormatError> {
    for group in groups {
        let error = |kind, message: &str| interpret_error_at(kind, group.location, message);
        let kind = match group.kind {
            MolfileStereoGroupKind::Absolute => StereoGroupKind::Absolute,
            MolfileStereoGroupKind::Or(_) => StereoGroupKind::Or,
            MolfileStereoGroupKind::And(_) => StereoGroupKind::And,
        };
        let atoms = group
            .atoms
            .iter()
            .filter_map(|source| {
                atom_map
                    .iter()
                    .find_map(|(old, new)| (old.index() == *source).then_some(*new))
            })
            .collect::<Vec<_>>();
        let present = atoms.len();
        if present == 0 {
            continue;
        }
        if present != group.atoms.len() && kind != StereoGroupKind::Absolute {
            return Err(error(
                DiagnosticKind::Unsupported,
                "A relative V3000 stereo group spans disconnected molecules. It is not supported.",
            ));
        }
        let mut seen_atoms = BTreeSet::new();
        let mut members = BTreeSet::new();
        for atom in atoms {
            if !seen_atoms.insert(atom) {
                return Err(error(
                    DiagnosticKind::Inconsistent,
                    "A V3000 stereo group lists an atom twice.",
                ));
            }
            let candidates = molfile_stereo_group_members_at_atom(molecule, atom);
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
    Ok(())
}

pub(super) fn molfile_stereo_group_members_at_atom<L: SlotLiveness>(
    molecule: &Graph<L>,
    atom: AtomId,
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
    molecule: &mut MoleculeEditor,
    centers: impl IntoIterator<Item = AtomId>,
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
            || crate::molecule::valence_model::rdkit_inferred_hydrogen_count(molecule, center, atom)
                != 1
        {
            continue;
        }
        molecule
            .atom_mut(center)
            .expect("source stereo center exists")
            .hydrogens = ImplicitHydrogens::Fixed(1);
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
    molecule: &Molecule,
    geometry: &dyn crate::algorithms::AtomPositionSource,
) -> Result<Option<BTreeSet<BondId>>, FormatError> {
    let flat = molfile_coordinates_are_flat(&molfile_points(molecule, geometry)?);
    match crate::algorithms::locally_eligible_double_bonds(molecule) {
        Ok(bonds) => Ok(Some(bonds)),
        Err(crate::algorithms::StereoSearchError::Perception(
            crate::algorithms::PerceptionError::Valence(_),
        )) => Ok(None),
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
    molecule: &Molecule,
    geometry: &dyn crate::algorithms::AtomPositionSource,
) -> Result<Result<Vec<StereoElement>, ValenceError>, FormatError> {
    let points = molfile_points(molecule, geometry)?;
    if molfile_coordinates_are_flat(&points) {
        return Ok(Ok(Vec::new()));
    }
    let positions = Positions::from_vec(Quantity::new(points, ANGSTROM)).map_err(chemistry)?;
    let inferred = match crate::stereo::coordinates::infer_coordinate_stereo(
        molecule,
        &positions,
        Default::default(),
    ) {
        Ok(inferred) => inferred,
        Err(crate::stereo::coordinates::CoordinateStereoError::Perception(
            crate::algorithms::StereoSearchError::Perception(
                crate::algorithms::PerceptionError::Valence(error),
            ),
        )) => return Ok(Err(error)),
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

struct RawMolfileComponent {
    editor: MoleculeEditor,
    geometry: StagedCoordinates,
    source_stereo: Vec<SourceStereoBondMark>,
    old_atoms: Vec<AtomId>,
    atom_map: BTreeMap<AtomId, AtomId>,
    bond_map: BTreeMap<BondId, BondId>,
}

fn partition_molfile_staging(
    staging: MoleculeEditor,
    geometry: &StagedCoordinates,
    source_stereo: &[SourceStereoBondMark],
) -> Result<Vec<RawMolfileComponent>, FormatError> {
    let graph = &staging;
    let mut result = Vec::new();
    for old_atoms in graph.connected_components() {
        let atom_set = old_atoms.iter().copied().collect::<BTreeSet<_>>();
        let mut editor = crate::molecule::MoleculeEditor::new();
        let mut atom_map = BTreeMap::new();
        let mut component_geometry =
            StagedCoordinates::with_atom_capacity(old_atoms.len(), geometry.unit())
                .map_err(chemistry)?;
        for old in &old_atoms {
            let atom = graph.require_atom(*old).map_err(chemistry)?;
            let new = editor.add_atom(atom.clone()).map_err(chemistry)?;
            if let Some(point) = geometry.position(*old) {
                component_geometry
                    .set_position(new, point)
                    .map_err(chemistry)?;
            }
            atom_map.insert(*old, new);
        }
        let mut bond_map = BTreeMap::new();
        for (old, bond) in graph.bonds() {
            if !atom_set.contains(&bond.a()) || !atom_set.contains(&bond.b()) {
                continue;
            }
            let new = editor
                .add_bond(atom_map[&bond.a()], atom_map[&bond.b()], bond.order)
                .map_err(chemistry)?;
            bond_map.insert(old, new);
        }
        let mut properties =
            crate::molecule::MoleculeProperties::new(atom_map.len(), bond_map.len());
        *properties.atoms_mut() = graph
            .properties()
            .atoms()
            .raw()
            .select_indices(&old_atoms.iter().map(|id| id.index()).collect::<Vec<_>>())
            .map_err(chemistry)?;
        *properties.bonds_mut() = graph
            .properties()
            .bonds()
            .raw()
            .select_indices(&bond_map.keys().map(|id| id.index()).collect::<Vec<_>>())
            .map_err(chemistry)?;
        *editor.properties_storage_mut() = properties;
        let remapped_stereo = source_stereo
            .iter()
            .filter_map(|mark| {
                Some(SourceStereoBondMark {
                    bond: *bond_map.get(&mark.bond)?,
                    from: *atom_map.get(&mark.from)?,
                    kind: mark.kind,
                })
            })
            .collect();
        result.push(RawMolfileComponent {
            editor,
            geometry: component_geometry,
            source_stereo: remapped_stereo,
            old_atoms,
            atom_map,
            bond_map,
        });
    }
    Ok(result)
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
