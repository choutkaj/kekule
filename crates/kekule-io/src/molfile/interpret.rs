//! Interpretation of Molfile and SDF records: the represented graph, stereo
//! from bond marks, atom parities, and 3D coordinates, and one structure per
//! record, with a source-line report.
use crate::components::parse_structure_element_symbol;
use crate::sdf::SdfDataField;
use kekule_chem::diagnostics::{ChemistryError, ChemistryErrorKind};
use kekule_core::diagnostics::{
    CapacityExceeded, Count, Countable, DiagnosticKind, Format, FormatError, Issue, Severity,
    SourceLocation,
};
use kekule_core::topology::ResidueLabels;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::num::{NonZeroU16, NonZeroU32};

use kekule_chem::perception::valence::{
    implied_charges, incomplete_metal_valence, is_metal_donor, ImpliedCharges,
};
use kekule_chem::{
    normalization::{
        canonicalize_molecule_for_publication, finish_draft, localize_source_aromatic_bonds,
        working_topology,
    },
    stereo::marks::{BondMark, BondMarkKind, MarkWarning},
};
use kekule_core::fixed_u32_id::FixedId;
use kekule_core::math::Point3;
use kekule_core::molecule::valence_model::ValenceViolation;
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::{AtomIndex, BondIndex, Topology, TopologyEditor};
use kekule_core::units::LengthUnit;
use kekule_core::{
    molecule::{Atom, AtomRadical, BondOrder, Element, ImplicitHydrogens},
    stereo::{
        StereoElement, StereoElementId, StereoElementKind, StereoGroup, StereoGroupKind,
        TetrahedralOrientation, TetrahedralStereo,
    },
};

use super::document::{
    MolfileAtom, MolfileAtomParity, MolfileBondOrder, MolfileBondStereo, MolfileDocument,
    MolfileRadical, MolfileStereoGroup, MolfileStereoGroupKind, MolfileUnsupported, MolfileVersion,
};
use crate::formats::staged_coordinates::StagedCoordinates;

/// A Molfile interpretation failure, located at the source line it concerns
/// when it concerns one.
fn interpret_error(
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

/// The staged atom of a document's atom line, and the symbol as the line
/// writes it when its case or isotope letter differs from the IUPAC symbol.
fn molfile_atom(atom: &MolfileAtom) -> Result<(Atom, Option<String>), FormatError> {
    let invalid =
        |message: String| interpret_error_at(DiagnosticKind::InvalidValue, atom.location, message);
    // CTfile writers state symbols in any case, as `CL` or `FE`, and name
    // deuterium and tritium `D` and `T`, as the macromolecular formats do.
    let exact = Element::from_symbol(&atom.symbol).map(|element| (element, None));
    let (element, isotope) = exact
        .or_else(|| parse_structure_element_symbol(&atom.symbol))
        .ok_or_else(|| invalid(format!("Element symbol {:?} is unknown.", atom.symbol)))?;
    let restated = (atom.symbol != element.symbol()).then(|| atom.symbol.clone());
    let mut value = Atom::new(element);
    if let Some(isotope) = isotope.and_then(std::num::NonZeroU16::new) {
        value = value.with_isotope(Some(isotope));
    }
    value = value.with_formal_charge(i8::try_from(atom.formal_charge).map_err(|_| {
        invalid(format!(
            "Formal charge {} is outside the range of -128 to 127.",
            atom.formal_charge
        ))
    })?);
    if let Some(stated) = atom.isotope.and_then(NonZeroU16::new) {
        value = value.with_isotope(Some(stated));
    }
    if let Some(difference) = atom.mass_difference {
        // A legacy mass difference counts from the most abundant natural
        // isotope, as RDKit reads it.
        let nominal = kekule_chem::descriptors::most_abundant_isotope(element).ok_or_else(|| {
            interpret_error_at(
                DiagnosticKind::Unsupported,
                atom.location,
                format!(
                    "Element {} has no reference mass for a V2000 mass difference. Declare the mass number with an \"M  ISO\" line.",
                    element.symbol()
                ),
            )
        })?;
        value = value.with_isotope(Some(
            nominal
                .checked_add_signed(i16::from(difference))
                .and_then(std::num::NonZeroU16::new)
                .ok_or_else(|| {
                    invalid(format!(
                        "Mass difference {difference} gives no valid mass number for {}.",
                        element.symbol()
                    ))
                })?,
        ));
    }
    value = value.with_radical(atom.radical.and_then(|radical| match radical {
        MolfileRadical::Singlet => AtomRadical::new(2, Some(1)),
        MolfileRadical::Doublet => AtomRadical::new(1, Some(2)),
        MolfileRadical::Triplet => AtomRadical::new(2, Some(3)),
    }));
    // A declared valence fixes the count, which is resolved once bonds exist.
    // Query hydrogen counts are unsupported content, never a declaration.
    value = value.with_hydrogens(if atom.valence.is_some() {
        ImplicitHydrogens::Fixed(0)
    } else {
        ImplicitHydrogens::Inferred
    });
    value = value.with_atom_map(atom.atom_map.and_then(NonZeroU32::new));
    Ok((value, restated))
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
            let contribution = match value.order() {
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
    source_stereo: Vec<BondMark>,
    /// Staged atoms whose line states their element in another case, or as
    /// `D` or `T`, with the symbol as written.
    restated_symbols: Vec<(AtomIndex, SourceLocation, String)>,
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
        .atom_indices()
        .zip(document.atoms().iter().map(MolfileAtom::location))
        .collect::<Vec<_>>();
    let mut found = BTreeMap::<AtomIndex, Vec<ImplicitCharge>>::new();
    for &(id, location) in &atoms {
        let graph = working_topology(editor);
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
        let graph = working_topology(editor);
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
    let graph = working_topology(editor);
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
    let mut restated_symbols = Vec::new();
    for atom in document.atoms() {
        let (staged, restated) = molfile_atom(atom)?;
        let id = editor.add_atom(staged).map_err(|error| {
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
        if let Some(symbol) = restated {
            restated_symbols.push((id, atom.location, symbol));
        }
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
                (MolfileBondOrder::Double, _) => BondMarkKind::DoubleBondEither,
                (_, MolfileBondStereo::Up) => BondMarkKind::WedgeUp,
                (_, MolfileBondStereo::Down) => BondMarkKind::WedgeDown,
                (_, MolfileBondStereo::Either) => BondMarkKind::WedgeEither,
            };
            source_stereo.push(BondMark {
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
        restated_symbols,
        implicit_charges,
    })
}

/// What interpretation found in a record, in its own words until it is an
/// [`Issue`].
#[derive(Debug, Clone, PartialEq, Eq)]
enum MolfileFinding {
    /// Wedge marks on an atropisomeric axis conflict, so its configuration
    /// is not read.
    ConflictingAtropisomericWedgeMarks {
        /// The axis bond.
        axis: BondIndex,
        /// The source line of the axis bond.
        location: SourceLocation,
        /// The number of wedge marks on the axis.
        mark_count: usize,
    },
    /// A valence is outside the coordinate-stereo model: the graph is kept,
    /// and no configuration is inferred from the coordinates.
    CoordinateStereoValenceUnsupported {
        /// The first atom whose valence is outside the model.
        atom: AtomIndex,
        /// Its source line.
        location: SourceLocation,
        /// Why the valence is outside the model, with one violation per
        /// atom, naming the atoms of the published molecule.
        violations: Vec<ValenceViolation>,
    },
    /// Wedge marks at a stereocenter, even a single one, do not set one
    /// configuration, so none is read.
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
        reason: kekule_chem::stereo::marks::UnrepresentableStereoReason,
        /// The source line of the bond.
        location: SourceLocation,
    },
    /// An atom line states its element in another case, as `CL` for
    /// chlorine, or as `D` or `T` for a hydrogen isotope. The element is
    /// read from the symbol as written.
    RestatedElementSymbol {
        /// The atom.
        atom: AtomIndex,
        /// Its source line.
        location: SourceLocation,
        /// The symbol as the line writes it.
        symbol: String,
        /// The IUPAC symbol of the element it is read as.
        read_as: &'static str,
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
            | Self::RestatedElementSymbol { .. }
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
            | Self::RestatedElementSymbol { atom, location, .. }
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
            Self::RestatedElementSymbol {
                location,
                symbol,
                read_as,
                ..
            } => write!(
                formatter,
                "The atom at {location} states the element symbol {symbol:?}, which is read as {read_as:?}."
            ),
            Self::ConflictingAtropisomericWedgeMarks {
                location,
                mark_count,
                ..
            } => write!(
                formatter,
                "The axis bond at {location} has {}. Its configuration is not read.",
                format_args!(
                    "{} {}",
                    Count(*mark_count),
                    if *mark_count == 1 {
                        "conflicting wedge mark"
                    } else {
                        "conflicting wedge marks"
                    }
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
                format_args!(
                    "{} {}",
                    Count(*mark_count),
                    if *mark_count == 1 {
                        "wedge mark that does not set one configuration"
                    } else {
                        "wedge marks that do not set one configuration"
                    }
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
                format_args!(
                    "{} {}",
                    Count(elements.len()),
                    if elements.len() == 1 {
                        "drawn configuration"
                    } else {
                        "drawn configurations"
                    }
                ),
                if elements.len() == 1 { "is" } else { "are" }
            ),
        }
    }
}

/// One Molfile read as a structure, with its header, source lines, and
/// issues.
///
/// Atom and bond order is the source atom- and bond-block order. Each
/// connected component is one molecule of the topology, under a synthetic
/// hierarchy of one `UNL` residue per molecule in chain `A`. Locations refer
/// to the original input, so the Molfile of an SDF record reports lines of
/// the SDF file.
#[derive(Debug, Clone, PartialEq)]
pub struct MolfileRead {
    /// The structure.
    pub structure: Structure,
    /// The version declared on the counts line.
    pub version: MolfileVersion,
    /// The title, the first line of the header; may be empty.
    pub title: String,
    /// The program, user, and date line, the second of the header; may be
    /// empty. Its columns 21 and 22 state the dimensions, `2D` or `3D`.
    pub program: String,
    /// The comment, the third line of the header; may be empty.
    pub comment: String,
    /// The counts-line chiral flag. It is retained as source metadata;
    /// reading does not translate it into stereo groups, and reports an
    /// issue when it is unset on a flat drawing with configurations.
    pub chiral_flag: bool,
    /// SDF data items after `M  END` of a standalone Molfile, in source
    /// order, as sources such as ChEMBL append them. Like the header, they
    /// are retained as source metadata and not read. The end of the input
    /// closes the last item. Always empty for the Molfile of an SDF record,
    /// whose items are [`SdfRead::data_fields`](crate::sdf::SdfRead::data_fields).
    pub data_fields: Vec<SdfDataField>,
    /// The source line of every atom, in atom order.
    pub atom_lines: Vec<SourceLocation>,
    /// The source line of every bond, in bond order.
    pub bond_lines: Vec<SourceLocation>,
    /// Canonical stereo elements decoded from source bond marks.
    pub created_stereo_elements: Vec<StereoElementId>,
    /// Unsupported source content omitted under
    /// [`MolfileReadOptions::lenient`](crate::molfile::MolfileReadOptions::lenient),
    /// in source order; empty otherwise.
    pub omitted: Vec<MolfileUnsupported>,
    /// What reading left out, guessed, or decided that changes the meaning
    /// of the molecule. Atoms are named by their dense index in the
    /// structure, which is their source order.
    pub issues: Vec<Issue>,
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
                ResidueLabels::new("UNL")
                    .with_label_seq_id(sequence)
                    .with_author_seq_id(sequence.to_string()),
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

/// Interprets a document: its graph, its stereo marks and parities, and the
/// configurations its 3D coordinates specify, leaving explicitly unknown ones
/// unknown. A valence outside the
/// coordinate-stereo model keeps the graph and is reported.
pub(crate) fn interpret_molfile_document(
    document: &MolfileDocument,
    lenient: bool,
) -> Result<MolfileRead, FormatError> {
    let omitted = if lenient {
        document.unsupported().to_vec()
    } else {
        if let Some(unsupported) = document.unsupported().first() {
            return Err(interpret_error_at(
                DiagnosticKind::Unsupported,
                unsupported.location,
                format!("The {} is not supported.", unsupported.content),
            ));
        }
        Vec::new()
    };
    let StagedMolfile {
        mut editor,
        geometry,
        mut source_stereo,
        restated_symbols,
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
        .atom_indices()
        .zip(document.atoms())
        .filter_map(|(id, atom)| atom.parity.map(|parity| (id, parity, atom.location)))
        .collect::<Vec<_>>();
    let tetrahedral_centers = source_stereo
        .iter()
        .filter(|mark| {
            matches!(
                mark.kind,
                BondMarkKind::WedgeUp | BondMarkKind::WedgeDown | BondMarkKind::WedgeEither
            )
        })
        .map(|mark| mark.from)
        .chain(atom_cfg.iter().map(|(atom, _, _)| *atom))
        .collect::<Vec<_>>();
    materialize_molfile_stereo_hydrogens(&mut editor, tetrahedral_centers);
    source_stereo.extend(
        kekule_chem::stereo::marks::molfile_double_bond_geometry_marks(
            working_topology(&mut editor),
            &source_stereo,
        ),
    );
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
    let double_bonds = if kekule_chem::stereo::marks::has_specified_double_bond_stereo(
        working_topology(&mut editor),
    ) {
        molfile_coordinate_double_bonds(working_topology(&mut editor), &geometry)?
    } else {
        None
    };
    if let Some(double_bonds) = double_bonds {
        kekule_chem::normalization::remove_unkept_source_stereo(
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
    let drawing = molfile_coordinates_are_flat(&molfile_points(editor.atom_indices(), &geometry)?);
    let (inferred, unsupported_valence) =
        match molfile_coordinate_stereo(working_topology(&mut editor), &geometry)? {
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
    kekule_chem::normalization::remove_nonstereogenic_source_stereo(
        &mut editor,
        &mut publication_report.created_stereo_elements,
    );
    add_synthetic_hierarchy(&mut editor)?;
    // Publication renumbers stereo elements densely in their order, after
    // pruning what is no longer eligible; atoms and bonds are never deleted,
    // so they keep their source indices.
    kekule_chem::stereo::cleanup::prune_ineligible_stereo(&mut editor);
    let stereo_ids = editor
        .stereo_element_ids()
        .enumerate()
        .map(|(dense, id)| (id, StereoElementId::from_index(dense)))
        .collect::<BTreeMap<_, _>>();
    let (topology, ids) = finish_draft(editor).map_err(|error| {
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
    let valence_issue = unsupported_valence.map(|error: ChemistryError| {
        let violations = match error.kind() {
            ChemistryErrorKind::InvalidValence(violations) => violations.to_vec(),
            _ => Vec::new(),
        };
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
                MarkWarning::ConflictingAtropisomericWedgeMarks { axis, mark_count } => {
                    MolfileFinding::ConflictingAtropisomericWedgeMarks {
                        axis,
                        location: bond_lines[axis.index()],
                        mark_count,
                    }
                }
                MarkWarning::AmbiguousAlleneWedgeMarks { center, mark_count } => {
                    MolfileFinding::AmbiguousAlleneWedgeMarks {
                        center,
                        location: atom_lines[center.index()],
                        mark_count,
                    }
                }
                MarkWarning::AmbiguousTetrahedralWedgeMarks { center, mark_count } => {
                    MolfileFinding::AmbiguousTetrahedralWedgeMarks {
                        center,
                        location: atom_lines[center.index()],
                        mark_count,
                    }
                }
                // A mark at no stereocenter asserts nothing.
                MarkWarning::StrayWedge { .. } => return None,
                MarkWarning::UnrepresentableWedgeStereo { atom, bond, reason } => {
                    MolfileFinding::UnrepresentableStereo {
                        atom,
                        bond,
                        reason,
                        location: bond_lines[bond.index()],
                    }
                }
                MarkWarning::UnpairedDirectionalBondMark { .. } => {
                    unreachable!("Molfile records have no directional bond marks")
                }
            })
        })
        .collect::<Vec<_>>();
    warnings.extend(valence_issue);
    warnings.extend(
        restated_symbols
            .into_iter()
            .filter_map(|(atom, location, symbol)| {
                let read_as = topology.atom(atom)?.element().symbol();
                Some(MolfileFinding::RestatedElementSymbol {
                    atom,
                    location,
                    symbol,
                    read_as,
                })
            }),
    );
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
                    && element.group().is_none()
                    && !matches!(element.kind, StereoElementKind::DoubleBond(_))
            })
            .map(|(id, _)| id)
            .collect::<Vec<_>>();
        if !elements.is_empty() {
            warnings.push(MolfileFinding::AbsoluteStereoWithoutChiralFlag { elements });
        }
    }
    let atom_lines = topology
        .atom_indices()
        .map(|atom| atom_lines[atom.index()])
        .collect();
    let bond_lines = topology
        .bond_indices()
        .map(|bond| bond_lines[bond.index()])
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
    Ok(MolfileRead {
        structure,
        version: document.version(),
        title: document.title().to_owned(),
        program: document.program().to_owned(),
        comment: document.comment().to_owned(),
        chiral_flag: document.chiral_flag(),
        data_fields: document.data_fields().to_vec(),
        atom_lines,
        bond_lines,
        created_stereo_elements,
        omitted,
        issues,
    })
}

/// Installs V3000 atom parities. A specified parity that contradicts the
/// atom's 3D coordinates is skipped and recorded in `contradicted`, leaving the
/// center to coordinate inference; flat drawings never contradict a parity.
fn install_v3000_atom_cfg(
    molecule: &mut TopologyEditor,
    declarations: &[(AtomIndex, MolfileAtomParity, SourceLocation)],
    geometry: &dyn kekule_chem::stereo::marks::AtomPositionSource,
    contradicted: &mut Vec<(AtomIndex, SourceLocation)>,
) -> Result<Vec<StereoElementId>, FormatError> {
    let mut created = Vec::new();
    for &(center, parity, location) in declarations {
        let error = |kind, message: String| interpret_error_at(kind, location, message);
        // CTfile parity follows atom-block order, which staged atoms keep,
        // except that hydrogen, explicit or omitted, is numbered last. A
        // parity at an atom without tetrahedral carriers, as at an inverting
        // or protonated amine nitrogen, marks no stereocenter.
        let Some(carriers) = kekule_chem::stereo::marks::source_tetrahedral_carriers(
            working_topology(molecule),
            center,
        ) else {
            continue;
        };
        let mut orientation = match parity {
            MolfileAtomParity::Odd => Some(TetrahedralOrientation::CounterClockwise),
            MolfileAtomParity::Even => Some(TetrahedralOrientation::Clockwise),
            MolfileAtomParity::Either => None,
        };
        let is_hydrogen = |carrier: &kekule_core::stereo::StereoCarrier| match carrier {
            kekule_core::stereo::StereoCarrier::Atom(atom) => molecule
                .atom(*atom)
                .is_some_and(|atom| atom.element().symbol() == "H"),
            kekule_core::stereo::StereoCarrier::ImplicitHydrogen => true,
            kekule_core::stereo::StereoCarrier::ImplicitLonePair => false,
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
            kekule_chem::stereo::cleanup::tetrahedral_orientation_at(
                working_topology(molecule),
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
    for group in groups {
        let error = |kind, message: &str| interpret_error_at(kind, group.location, message);
        let kind = match group.kind {
            MolfileStereoGroupKind::Absolute => StereoGroupKind::Absolute,
            MolfileStereoGroupKind::Or(_) => StereoGroupKind::Or,
            MolfileStereoGroupKind::And(_) => StereoGroupKind::And,
        };
        let mut seen_atoms = BTreeSet::new();
        let mut members = BTreeSet::new();
        for &source in &group.atoms {
            let atom = AtomIndex::from_index(source);
            if molecule.atom(atom).is_none() {
                continue;
            }
            if !seen_atoms.insert(atom) {
                return Err(error(
                    DiagnosticKind::Inconsistent,
                    "A V3000 stereo group lists an atom twice.",
                ));
            }
            // The working state numbers stereo densely once some is removed.
            let ids = molecule.stereo_element_ids().collect::<Vec<_>>();
            let candidates = molfile_stereo_group_members_at_atom(working_topology(molecule), atom)
                .into_iter()
                .map(|dense| ids[dense.index()])
                .collect::<Vec<_>>();
            let [member] = candidates.as_slice() else {
                return Err(error(
                    DiagnosticKind::Chemistry,
                    "A V3000 stereo group atom is not one stereocenter or atropisomeric axis.",
                ));
            };
            members.insert(*member);
        }
        if members.is_empty() {
            continue;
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

pub(super) fn molfile_stereo_group_members_at_atom(
    molecule: &Topology,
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

/// Fixes the hydrogen of each three-connected center whose valence leaves
/// room for one: a Molfile's omitted fourth substituent is that hydrogen,
/// which becomes a fixed carrier before normalization.
pub(super) fn materialize_molfile_stereo_hydrogens(
    molecule: &mut TopologyEditor,
    centers: impl IntoIterator<Item = AtomIndex>,
) {
    let centers = centers.into_iter().collect::<Vec<_>>();
    if centers.is_empty() {
        return;
    }
    // Fixing one center's hydrogen leaves the others' counts as they were.
    let graph = working_topology(molecule);
    let fixed = centers
        .into_iter()
        .filter(|&center| {
            graph.atom(center).is_some_and(|atom| {
                atom.hydrogens().is_inferred()
                    && graph.incident_bonds(center).map(Iterator::count) == Some(3)
                    && kekule_core::molecule::valence_model::rdkit_inferred_hydrogen_count(
                        graph, center, atom,
                    ) == 1
            })
        })
        .collect::<Vec<_>>();
    for center in fixed {
        molecule
            .atom_mut(center)
            .expect("source stereo center exists")
            .set_hydrogens(ImplicitHydrogens::Fixed(1));
    }
}

/// Whether Molfile coordinates form a flat XY drawing rather than a
/// conformation. Import and writer planning share it.
pub(super) fn molfile_coordinates_are_flat(points: &[Point3]) -> bool {
    points
        .first()
        .is_none_or(|first| points.iter().all(|point| point.z == first.z))
}

fn molfile_points(
    atoms: impl Iterator<Item = AtomIndex>,
    geometry: &dyn kekule_chem::stereo::marks::AtomPositionSource,
) -> Result<Vec<Point3>, FormatError> {
    atoms
        .map(|atom| {
            geometry.position_value(atom).ok_or_else(|| {
                interpret_error(
                    DiagnosticKind::Chemistry,
                    None,
                    format!("Atom {} has no coordinates.", atom.index()),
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
    geometry: &dyn kekule_chem::stereo::marks::AtomPositionSource,
) -> Result<Option<BTreeSet<BondIndex>>, FormatError> {
    let flat = molfile_coordinates_are_flat(&molfile_points(molecule.atom_indices(), geometry)?);
    match kekule_chem::stereo::cleanup::locally_eligible_double_bonds(molecule) {
        Ok(bonds) => Ok(Some(bonds)),
        Err(error) if invalid_valence(&error).is_some() => Ok(None),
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
/// specify, for import and for writer planning alike; none for a flat
/// drawing, whose marks carry them. The inner error is a valence outside the
/// coordinate-stereo model, for which none is inferred.
pub(super) fn molfile_coordinate_stereo(
    molecule: &Topology,
    geometry: &dyn kekule_chem::stereo::marks::AtomPositionSource,
) -> Result<Result<Vec<StereoElement>, ChemistryError>, FormatError> {
    let points = molfile_points(molecule.atom_indices(), geometry)?;
    if molfile_coordinates_are_flat(&points) {
        return Ok(Ok(Vec::new()));
    }
    let positions = Positions::from_angstrom(points).map_err(chemistry)?;
    let inferred = match kekule_chem::stereo::coordinates::infer_coordinate_stereo(
        molecule,
        &positions,
        &Default::default(),
    ) {
        Ok(inferred) => inferred,
        Err(error) => {
            if let Some(valence) = invalid_valence(&error) {
                return Ok(Err(valence.clone()));
            }
            return Err(interpret_error(
                DiagnosticKind::Chemistry,
                None,
                "Cannot infer stereochemistry from the coordinates.",
            )
            .with_source(error));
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

/// The valence perception failure that stopped a stereo kernel, when that
/// is why `error` failed: a valence outside the coordinate-stereo model.
fn invalid_valence(error: &ChemistryError) -> Option<&ChemistryError> {
    if !matches!(error.kind(), ChemistryErrorKind::Perception) {
        return None;
    }
    let perception = std::error::Error::source(error)?.downcast_ref::<ChemistryError>()?;
    matches!(perception.kind(), ChemistryErrorKind::InvalidValence(_)).then_some(perception)
}

fn canonicalization_error_location(
    error: &ChemistryError,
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
