//! Interpretation of a SMILES document into one topology with source
//! mappings.

use std::collections::{BTreeMap, BTreeSet};
use std::num::{NonZeroU16, NonZeroU32};
use std::ops::Range;

use crate::diagnostics::{
    ChemistryError, DiagnosticKind, Format, FormatError, Issue, SourceLocation, UnsupportedContent,
};
use crate::fixed_u32_id::FixedId;
use crate::normalization::{finish_draft, localize_source_aromatic_bonds, working_topology};
use crate::topology::{AtomIndex, BondIndex, Topology, TopologyEditor};
use crate::{
    molecule::{Atom, AtomRadical, BondOrder, Element, ImplicitHydrogens},
    stereo::{
        AlleneStereo, AxisOrientation, StereoCarrier, StereoElement, StereoElementId,
        StereoElementKind, TetrahedralOrientation, TetrahedralStereo,
    },
    topology::graph::Graph,
};
use crate::{
    normalization::{canonicalize_molecule_for_publication, remove_nonstereogenic_source_stereo},
    stereo::marks::{BondMark, BondMarkKind, MarkWarning},
};

use super::cx::{CxFeatures, CxStereoGroup};
use super::entry_points::SmilesRead;
use super::parse::{
    PendingChirality, SmilesAtomSyntax, SmilesBondToken, SmilesChiralityClass,
    SmilesChiralityToken, SmilesDirectionToken, SmilesDocument, SmilesProgram, SmilesStereoCarrier,
};

/// A SMILES interpretation failure concerning byte `offset` of a record.
pub(super) fn interpret_error(
    kind: DiagnosticKind,
    offset: usize,
    message: impl Into<String>,
) -> FormatError {
    FormatError::interpret(Format::Smiles, kind, message)
        .at(SourceLocation::at_column(1, offset + 1))
}

/// The source span of one interpreted atom.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct SmilesAtomMapping {
    pub(super) atom: AtomIndex,
    pub(super) source_span: Range<usize>,
}

/// The source offset of one interpreted bond.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct SmilesBondMapping {
    pub(super) bond: BondIndex,
    pub(super) source_offset: usize,
}

/// Source correspondence and issues of one interpreted SMILES record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct SmilesInterpretationReport {
    pub(super) atom_mappings: Vec<SmilesAtomMapping>,
    pub(super) bond_mappings: Vec<SmilesBondMapping>,
    pub(super) created_stereo_elements: Vec<StereoElementId>,
    pub(super) issues: Vec<Issue>,
}

/// Reads the document: unsupported CX fields fail unless `lenient`, which
/// omits them and lists their spans.
pub(super) fn interpret_document(
    document: &SmilesDocument,
    lenient: bool,
) -> Result<SmilesRead, FormatError> {
    let unsupported = if lenient {
        UnsupportedContent::Report
    } else {
        UnsupportedContent::Reject
    };
    CxFeatures::interpret(document, unsupported)
        .and_then(|cx| {
            let (topology, report) = interpret_smiles_program(
                &document.program,
                &cx.groups,
                document.source(),
                &cx.radicals,
            )?;
            Ok(SmilesRead {
                topology,
                line: document.line(),
                name: document.name().map(str::to_owned),
                cx_extension: document.cx_extension().map(str::to_owned),
                atom_spans: report
                    .atom_mappings
                    .into_iter()
                    .map(|mapping| mapping.source_span)
                    .collect(),
                bond_offsets: report
                    .bond_mappings
                    .iter()
                    .map(|mapping| mapping.source_offset)
                    .collect(),
                created_stereo_elements: report.created_stereo_elements,
                omitted_cx_fields: cx.omitted.into_iter().map(|field| field.span).collect(),
                issues: report.issues,
            })
        })
        .map_err(|error| error.on_line(document.line()))
}

fn interpret_smiles_program(
    program: &SmilesProgram,
    groups: &[CxStereoGroup],
    source: &str,
    radicals: &BTreeMap<usize, AtomRadical>,
) -> Result<(Topology, SmilesInterpretationReport), FormatError> {
    validate_smiles_source_aromaticity(program, source)?;
    let end_offset = source.len();

    // Added atoms keep their declared hydrogen counts. `atoms[i]` is the
    // atom of source atom `i`.
    let mut editor = TopologyEditor::new();
    let mut atoms = Vec::with_capacity(program.atoms.len());
    let mut atom_mappings = Vec::with_capacity(program.atoms.len());
    for record in &program.atoms {
        let atom = interpret_smiles_atom(&record.syntax, record.span.start)?;
        let atom_id = editor.add_atom(atom).map_err(|error| {
            interpret_error(
                DiagnosticKind::Chemistry,
                record.span.start,
                "Cannot add the atom.",
            )
            .with_source(error)
        })?;
        atoms.push(atom_id);
        atom_mappings.push(SmilesAtomMapping {
            atom: atom_id,
            source_span: record.span.clone(),
        });
    }
    let mut bond_mappings = Vec::new();
    let mut source_aromatic_bonds = BTreeSet::new();
    let mut source_stereo = Vec::new();
    let mut first_aromatic_offset = None;
    for bond in &program.bonds {
        let (order, source_aromatic) = interpret_smiles_bond_token(bond.token);
        let bond_id = editor
            .add_bond(atoms[bond.left], atoms[bond.right], order)
            .map_err(|error| {
                interpret_error(
                    DiagnosticKind::Chemistry,
                    bond.offset,
                    "Cannot add the bond.",
                )
                .with_source(error)
            })?;
        if let Some(direction) = bond.direction {
            source_stereo.push(BondMark {
                bond: bond_id,
                from: atoms[direction.from],
                kind: interpret_smiles_direction(direction.token),
            });
        }
        if source_aromatic {
            source_aromatic_bonds.insert(bond_id);
            first_aromatic_offset.get_or_insert(bond.offset);
        }
        bond_mappings.push(SmilesBondMapping {
            bond: bond_id,
            source_offset: bond
                .direction
                .map_or(bond.offset, |direction| direction.offset),
        });
    }
    localize_source_aromatic_bonds(&mut editor, &source_aromatic_bonds).map_err(|error| {
        interpret_error(
            DiagnosticKind::Chemistry,
            first_aromatic_offset.unwrap_or(end_offset),
            "Cannot assign single and double bonds to the aromatic bonds.",
        )
        .with_source(error)
    })?;

    for (source_index, &atom_id) in atoms.iter().enumerate() {
        if let Some(radical) = radicals.get(&source_index) {
            editor
                .atom_mut(atom_id)
                .expect("source atom is live")
                .set_radical(Some(*radical));
            continue;
        }
        let graph = working_topology(&mut editor).graph();
        let atom = graph.atom(atom_id).expect("source atom is live");
        if let ImplicitHydrogens::Fixed(hydrogens) = atom.hydrogens {
            let electrons = crate::molecule::valence_model::rdkit_bracket_radical_electrons(
                atom,
                crate::molecule::valence_model::explicit_valence(graph, atom_id),
                graph
                    .incident_bonds(atom_id)
                    .expect("source atom is live")
                    .count(),
                hydrogens,
            );
            editor
                .atom_mut(atom_id)
                .expect("source atom is live")
                .set_radical(AtomRadical::new(electrons, None));
        }
    }

    let (mut omitted_allene_stereo, unsaturated_marks) =
        add_smiles_chirality_elements(&mut editor, &atoms, program, end_offset)?;
    let mut publication_report = canonicalize_molecule_for_publication(
        &mut editor,
        None,
        &source_stereo,
    )
    .map_err(|error| {
        interpret_error(
            DiagnosticKind::Chemistry,
            canonicalization_error_offset(&error, &atom_mappings, &bond_mappings, end_offset),
            "Cannot build the molecule.",
        )
        .with_source(error)
    })?;
    // SMILES has no wedges, so directional marks are its only warnings.
    let unpaired_directional_bonds = publication_report
        .warnings
        .iter()
        .filter_map(|warning| match warning {
            MarkWarning::UnpairedDirectionalBondMark { bond } => Some(*bond),
            _ => None,
        })
        .collect::<Vec<_>>();
    debug_assert_eq!(
        unpaired_directional_bonds.len(),
        publication_report.warnings.len()
    );
    super::cx::install_stereo_groups(&mut editor, &atoms, groups)?;
    let (mut omitted_tetrahedral_stereo, mut omitted_double_bond_stereo) =
        (unsaturated_marks, Vec::new());
    for element in remove_nonstereogenic_source_stereo(
        &mut editor,
        &mut publication_report.created_stereo_elements,
    ) {
        match element.kind {
            StereoElementKind::Tetrahedral(stereo) => {
                omitted_tetrahedral_stereo.push(stereo.center)
            }
            StereoElementKind::DoubleBond(stereo) => omitted_double_bond_stereo.push(stereo.bond),
            StereoElementKind::Allene(stereo) => omitted_allene_stereo.push(stereo.center),
            StereoElementKind::Axis(_) => {}
        }
    }
    // Publication renumbers stereo elements densely in their order, after
    // pruning what is no longer eligible; atoms and bonds are never deleted.
    crate::stereo::cleanup::prune_ineligible_stereo(&mut editor);
    let stereo_ids = editor
        .stereo_element_ids()
        .enumerate()
        .map(|(dense, id)| (id, StereoElementId::from_index(dense)))
        .collect::<BTreeMap<_, _>>();
    let (topology, ids) = finish_draft(editor).map_err(|error| {
        interpret_error(
            DiagnosticKind::Chemistry,
            atom_mappings
                .first()
                .map_or(end_offset, |mapping| mapping.source_span.start),
            "Cannot build the molecule.",
        )
        .with_source(error)
    })?;
    debug_assert!(ids
        .atoms()
        .iter()
        .enumerate()
        .all(|(old, new)| { new.is_some_and(|new| new.index() == old) }));
    let created_stereo_elements = publication_report
        .created_stereo_elements
        .into_iter()
        .filter_map(|element| stereo_ids.get(&element).copied())
        .collect();
    omitted_tetrahedral_stereo.sort_unstable();
    omitted_double_bond_stereo.sort_unstable();
    omitted_allene_stereo.sort_unstable();
    let mut unpaired_directional_bonds = unpaired_directional_bonds;
    unpaired_directional_bonds.sort_unstable();
    let issues = omitted_stereo_issues(
        &topology,
        &atom_mappings,
        &bond_mappings,
        [&omitted_tetrahedral_stereo, &omitted_allene_stereo],
        [&omitted_double_bond_stereo, &unpaired_directional_bonds],
    );
    Ok((
        topology,
        SmilesInterpretationReport {
            atom_mappings,
            bond_mappings,
            created_stereo_elements,
            issues,
        },
    ))
}

/// One issue per omitted mark: at stereocenters that are none and allenes
/// that cannot have a configuration, then at double bonds that cannot have
/// E/Z and at unpaired directional bonds.
fn omitted_stereo_issues(
    topology: &Topology,
    atom_mappings: &[SmilesAtomMapping],
    bond_mappings: &[SmilesBondMapping],
    [centers, allenes]: [&[AtomIndex]; 2],
    [double_bonds, unpaired]: [&[BondIndex]; 2],
) -> Vec<Issue> {
    let number = |atom: AtomIndex| atom.index() + 1;
    let at_atom = |atom: AtomIndex| {
        atom_mappings
            .get(atom.index())
            .map(|mapping| mapping.source_span.start)
    };
    let at_bond = |bond: BondIndex| {
        bond_mappings
            .get(bond.index())
            .map(|mapping| mapping.source_offset)
    };
    let issue = |message: String, offset: Option<usize>, atoms: &[AtomIndex]| {
        Issue::note(message)
            .at(offset.map(|offset| SourceLocation::at_column(1, offset + 1)))
            .with_atoms(atoms.iter().copied())
    };
    let mut issues = Vec::new();
    for &atom in centers {
        issues.push(issue(
            format!(
                "The chirality mark on atom {} is not read. The atom is no stereocenter.",
                number(atom)
            ),
            at_atom(atom),
            &[atom],
        ));
    }
    for &atom in allenes {
        issues.push(issue(
            format!(
                "The chirality mark on allene atom {} is not read. The allene cannot have a \
                 configuration.",
                number(atom)
            ),
            at_atom(atom),
            &[atom],
        ));
    }
    let ends = |bond: BondIndex| topology.bond(bond).map(|bond| [bond.a(), bond.b()]);
    for (bonds, message) in [
        (
            double_bonds,
            "The directional marks on the double bond between atoms {a} and {b} are not read. \
             The bond cannot have E/Z.",
        ),
        (
            unpaired,
            "The directional mark on the bond between atoms {a} and {b} is not read. It has no \
             partner across a double bond.",
        ),
    ] {
        for &bond in bonds {
            let Some([a, b]) = ends(bond) else {
                continue;
            };
            let message = message
                .replace("{a}", &number(a).to_string())
                .replace("{b}", &number(b).to_string());
            issues.push(issue(message, at_bond(bond), &[a, b]));
        }
    }
    issues
}

fn canonicalization_error_offset(
    error: &ChemistryError,
    atom_mappings: &[SmilesAtomMapping],
    bond_mappings: &[SmilesBondMapping],
    fallback: usize,
) -> usize {
    error
        .bond_location_hint()
        .and_then(|bond| {
            bond_mappings
                .get(bond.index())
                .map(|mapping| mapping.source_offset)
        })
        .or_else(|| {
            error.atom_location_hint().and_then(|atom| {
                atom_mappings
                    .get(atom.index())
                    .map(|mapping| mapping.source_span.start)
            })
        })
        .or_else(|| {
            atom_mappings
                .first()
                .map(|mapping| mapping.source_span.start)
        })
        .unwrap_or(fallback)
}

/// Requires aromatic atoms and aromatic bonds to cover the same subgraph
/// before any molecule is built.
fn validate_smiles_source_aromaticity(
    program: &SmilesProgram,
    source: &str,
) -> Result<(), FormatError> {
    let source_aromatic_atoms = program
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, record)| record.syntax.aromatic.then_some(index))
        .collect::<BTreeSet<_>>();

    let mut atoms_with_source_aromatic_bonds = BTreeSet::new();
    for bond in program
        .bonds
        .iter()
        .filter(|bond| bond.token == SmilesBondToken::Aromatic)
    {
        if !source_aromatic_atoms.contains(&bond.left)
            || !source_aromatic_atoms.contains(&bond.right)
        {
            return Err(interpret_error(
                DiagnosticKind::Inconsistent,
                explicit_aromatic_bond_offset(source, bond.offset),
                "The aromatic bond joins an atom that is not aromatic.",
            ));
        }
        atoms_with_source_aromatic_bonds.insert(bond.left);
        atoms_with_source_aromatic_bonds.insert(bond.right);
    }

    if let Some(index) = source_aromatic_atoms
        .difference(&atoms_with_source_aromatic_bonds)
        .next()
        .copied()
    {
        let record = &program.atoms[index];
        return Err(interpret_error(
            DiagnosticKind::Inconsistent,
            record.span.start,
            "The aromatic atom has no aromatic bond.",
        ));
    }

    Ok(())
}

fn explicit_aromatic_bond_offset(source: &str, fallback: usize) -> usize {
    source
        .get(..fallback)
        .and_then(|prefix| prefix.char_indices().next_back())
        .filter(|(_, token)| *token == ':')
        .map_or(fallback, |(offset, _)| offset)
}

fn interpret_smiles_atom(syntax: &SmilesAtomSyntax, offset: usize) -> Result<Atom, FormatError> {
    let element = Element::from_symbol(&syntax.symbol).ok_or_else(|| {
        interpret_error(
            DiagnosticKind::InvalidValue,
            offset,
            format!("The element symbol {:?} is unknown.", syntax.symbol),
        )
    })?;
    let mut atom = Atom::new(element);
    atom = atom.with_isotope(syntax.isotope.and_then(NonZeroU16::new));
    atom = atom.with_formal_charge(syntax.formal_charge);
    atom = atom.with_hydrogens(if syntax.bracketed {
        ImplicitHydrogens::Fixed(syntax.specified_hydrogens)
    } else {
        ImplicitHydrogens::Inferred
    });
    atom = atom.with_atom_map(syntax.atom_map.and_then(NonZeroU32::new));
    Ok(atom)
}

const fn interpret_smiles_bond_token(token: SmilesBondToken) -> (BondOrder, bool) {
    match token {
        SmilesBondToken::Single => (BondOrder::Single, false),
        SmilesBondToken::Double => (BondOrder::Double, false),
        SmilesBondToken::Triple => (BondOrder::Triple, false),
        SmilesBondToken::Quadruple => (BondOrder::Quadruple, false),
        SmilesBondToken::Aromatic => (BondOrder::Single, true),
    }
}

const fn interpret_smiles_direction(direction: SmilesDirectionToken) -> BondMarkKind {
    match direction {
        SmilesDirectionToken::Up => BondMarkKind::DirectionalUp,
        SmilesDirectionToken::Down => BondMarkKind::DirectionalDown,
    }
}

/// Adds the tetrahedral and allene elements of the `@` and `@@` marks.
/// Returns the atoms whose marks no configuration can hold: the middle atoms
/// of allenes, as one with two hydrogens at an end, and then the atoms a
/// multiple bond makes flat.
///
/// An allene's mark follows OpenSMILES: the neighbors of the end written
/// first, in the order its own `@` would list them, then those of the other
/// end, each without its chain neighbor, `@` turning anticlockwise from the
/// second neighbor to the third, seen from the first, as at a tetrahedral
/// center.
fn add_smiles_chirality_elements(
    editor: &mut TopologyEditor,
    atoms: &[AtomIndex],
    program: &SmilesProgram,
    offset: usize,
) -> Result<(Vec<AtomIndex>, Vec<AtomIndex>), FormatError> {
    let (mut omitted_allenes, mut omitted_centers) = (Vec::new(), Vec::new());
    let marked = program
        .chirality
        .iter()
        .map(|pending| atoms[pending.center])
        .collect::<BTreeSet<_>>();
    for pending in &program.chirality {
        let center = atoms[pending.center];
        let atom_offset = program.atoms[pending.center].span.start;
        match (
            pending.class,
            working_topology(editor).graph().allene_chain_ends(center),
        ) {
            (SmilesChiralityClass::Allene, None) => {
                return Err(interpret_error(
                    DiagnosticKind::Chemistry,
                    atom_offset,
                    "The atom has allene chirality but is not the middle atom of an allene.",
                ));
            }
            (SmilesChiralityClass::Tetrahedral, Some(_)) => {
                return Err(interpret_error(
                    DiagnosticKind::Chemistry,
                    atom_offset,
                    "The middle atom of an allene has tetrahedral chirality. Write @ or @AL1.",
                ));
            }
            (_, Some(ends)) => {
                if !add_smiles_allene_element(
                    editor,
                    atoms,
                    program,
                    pending,
                    center,
                    ends,
                    atom_offset,
                )? {
                    omitted_allenes.push(center);
                }
                continue;
            }
            (_, None)
                if working_topology(editor)
                    .graph()
                    .is_cumulated_interior(center) =>
            {
                return Err(interpret_error(
                    DiagnosticKind::Chemistry,
                    atom_offset,
                    "The atom has chirality inside a chain of cumulated double bonds, but it is not the middle atom of an allene.",
                ));
            }
            (_, None) => {}
        }
        let carriers = resolve_smiles_tetrahedral_carriers(
            working_topology(editor).graph(),
            center,
            atoms,
            &program.neighbor_orders[pending.center],
        );
        if carriers.len() < 4 {
            if let Some(partner) = multiple_bond_partner(working_topology(editor).graph(), center) {
                // OpenSMILES 6.3 proposes marks at both ends as cis/trans.
                if marked.contains(&partner) {
                    return Err(interpret_error(
                        DiagnosticKind::Unsupported,
                        atom_offset,
                        "Both atoms of the multiple bond have chirality. Write cis and trans with / and \\.",
                    ));
                }
                omitted_centers.push(center);
                continue;
            }
        }
        let carriers = editor
            .tetrahedral_carriers(center, carriers)
            .map_err(|error| {
                interpret_error(
                    DiagnosticKind::Chemistry,
                    offset,
                    "Cannot add the stereocenter.",
                )
                .with_source(error)
            })?;
        editor
            .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
                TetrahedralStereo {
                    center,
                    carriers,
                    orientation: Some(match pending.orientation {
                        SmilesChiralityToken::At => TetrahedralOrientation::Clockwise,
                        SmilesChiralityToken::AtAt => TetrahedralOrientation::CounterClockwise,
                    }),
                },
            )))
            .map_err(|error| {
                interpret_error(
                    DiagnosticKind::Chemistry,
                    offset,
                    "Cannot add the stereocenter.",
                )
                .with_source(error)
            })?;
    }
    Ok((omitted_allenes, omitted_centers))
}

/// The atom at the other end of a double, triple or quadruple bond of `atom`.
fn multiple_bond_partner(molecule: &Graph, atom: AtomIndex) -> Option<AtomIndex> {
    molecule
        .incident_bonds(atom)?
        .find(|(_, bond)| {
            matches!(
                bond.order,
                BondOrder::Double | BondOrder::Triple | BondOrder::Quadruple
            )
        })
        .map(|(_, bond)| bond.other_atom(atom))
}

/// Adds the allene element of the mark `pending` at `center`, or returns
/// false when an end has not two distinct substituents to carry it.
fn add_smiles_allene_element(
    editor: &mut TopologyEditor,
    atoms: &[AtomIndex],
    program: &SmilesProgram,
    pending: &PendingChirality,
    center: AtomIndex,
    ends: [(AtomIndex, AtomIndex); 2],
    offset: usize,
) -> Result<bool, FormatError> {
    let mut lists = Vec::with_capacity(2);
    for (end, inner) in ends {
        let source = atoms
            .iter()
            .position(|atom| *atom == end)
            .expect("interpreted atoms have source atoms");
        let mut carriers = Vec::new();
        for carrier in &program.neighbor_orders[source] {
            match *carrier {
                SmilesStereoCarrier::Atom(neighbor) => {
                    carriers.push(StereoCarrier::Atom(atoms[neighbor]));
                }
                SmilesStereoCarrier::ImplicitHydrogen => {
                    carriers.push(StereoCarrier::ImplicitHydrogen);
                }
                SmilesStereoCarrier::ImplicitHydrogens => {
                    let graph = working_topology(editor).graph();
                    let atom = graph.atom(end).expect("allene ends are live");
                    let count = crate::molecule::valence_model::rdkit_inferred_hydrogen_count(
                        graph, end, atom,
                    );
                    carriers.extend((0..count).map(|_| StereoCarrier::ImplicitHydrogen));
                }
            }
        }
        carriers.retain(|carrier| *carrier != StereoCarrier::Atom(inner));
        lists.push((source, end, carriers));
    }
    lists.sort_by_key(|(source, _, _)| *source);
    if lists
        .iter()
        .any(|(_, _, carriers)| carriers.len() != 2 || carriers[0] == carriers[1])
    {
        return Ok(false);
    }
    // `@` is clockwise about the chain for the first neighbors of the two
    // ends; an implicit hydrogen hands the reference to its partner.
    let mut orientation = match pending.orientation {
        SmilesChiralityToken::At => AxisOrientation::Clockwise,
        SmilesChiralityToken::AtAt => AxisOrientation::CounterClockwise,
    };
    let reference = |carriers: &[StereoCarrier]| match carriers[0] {
        StereoCarrier::Atom(_) => (carriers[0], false),
        _ => (carriers[1], true),
    };
    let (left_carrier, left_swapped) = reference(&lists[0].2);
    let (right_carrier, right_swapped) = reference(&lists[1].2);
    if left_swapped != right_swapped {
        orientation = orientation.inverted();
    }
    editor
        .add_stereo_element(StereoElement::new(StereoElementKind::Allene(
            AlleneStereo {
                center,
                left: lists[0].1,
                right: lists[1].1,
                left_carrier,
                right_carrier,
                orientation: Some(orientation),
            },
        )))
        .map_err(|error| {
            interpret_error(
                DiagnosticKind::Chemistry,
                offset,
                "Cannot add the allene stereo.",
            )
            .with_source(error)
        })?;
    Ok(true)
}

fn resolve_smiles_tetrahedral_carriers(
    mol: &Graph,
    center: AtomIndex,
    atoms: &[AtomIndex],
    carriers: &[SmilesStereoCarrier],
) -> Vec<StereoCarrier> {
    let mut carriers = carriers
        .iter()
        .map(|carrier| match *carrier {
            SmilesStereoCarrier::Atom(source) => StereoCarrier::Atom(atoms[source]),
            SmilesStereoCarrier::ImplicitHydrogen => StereoCarrier::ImplicitHydrogen,
            SmilesStereoCarrier::ImplicitHydrogens => {
                unreachable!("a chiral atom is a bracket atom, whose hydrogens are stated")
            }
        })
        .collect::<Vec<_>>();
    if carriers.len() == 3 && smiles_tetrahedral_center_can_have_lone_pair(mol, center) {
        // Trigonal-pyramidal SMILES with a bracket H use explicit neighbors,
        // then H, then the phantom lone-pair carrier (RDKit's convention).
        if let Some(index) = carriers
            .iter()
            .position(|carrier| *carrier == StereoCarrier::ImplicitHydrogen)
        {
            let hydrogen = carriers.remove(index);
            carriers.push(hydrogen);
        }
        carriers.push(StereoCarrier::ImplicitLonePair);
    }
    carriers
}

fn smiles_tetrahedral_center_can_have_lone_pair(mol: &Graph, center: AtomIndex) -> bool {
    mol.atom(center)
        .map(|atom| {
            matches!(
                atom.element.symbol(),
                "N" | "P" | "As" | "Sb" | "O" | "S" | "Se" | "Te"
            )
        })
        .unwrap_or(false)
}
