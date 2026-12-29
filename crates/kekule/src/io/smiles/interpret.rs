//! Interpretation of a SMILES document into connected molecules with source
//! mappings.

use std::collections::{BTreeMap, BTreeSet};
use std::num::{NonZeroU16, NonZeroU32};
use std::ops::Range;

use crate::algorithms::localize_source_aromatic_bonds;
use crate::diagnostics::{
    DiagnosticKind, Format, FormatError, FormatErrorDetail, Issue, SourceLocation,
    UnsupportedContent,
};
use crate::io::{
    canonicalize_molecule_for_publication, remove_nonstereogenic_source_stereo, NormalizationError,
    NormalizationWarning, SourceStereoBondMark, SourceStereoBondMarkKind,
};
use crate::molecule::{AlleneStereo, Atom, AtomRadical, AxisOrientation, BondOrder, Element, Graph, ImplicitHydrogens, Molecule, SlotLiveness, StereoCarrier, StereoElement, StereoElementId, StereoElementKind, TetrahedralOrientation, TetrahedralStereo};
use crate::topology::TopologyEditor;
use crate::topology::{AtomIndex, BondIndex};
use crate::topology::{
    AtomIndex, Topology, AtomIndex, TopologyBuildError, TopologyBuilder,
};

use super::cx::{CxFeatures, CxStereoGroup, SmilesCxField};
use super::parse::{
    PendingChirality, PendingStereoCarrier, SmilesAtomSyntax, SmilesBondToken,
    SmilesChiralityClass, SmilesChiralityToken, SmilesDirectionToken, SmilesDocument,
    SmilesProgram, SmilesStereoCarrier,
};

/// Policy for SMILES interpretation.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct SmilesInterpretOptions {
    unsupported: UnsupportedContent,
}

impl SmilesInterpretOptions {
    /// What to do with CXSMILES fields Kekule does not interpret. They fail
    /// interpretation by default; [`UnsupportedContent::Report`] omits them and
    /// lists them in [`SmilesInterpretation::omitted_cx_field_spans`].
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

/// A SMILES interpretation failure concerning byte `offset` of a record.
pub(super) fn interpret_error(
    kind: DiagnosticKind,
    offset: usize,
    message: impl Into<String>,
) -> FormatError {
    FormatError::interpret(Format::Smiles, kind, message)
        .at(SourceLocation::at_column(1, offset + 1))
}

fn component_count_error(actual: usize) -> FormatError {
    FormatError::interpret(
        Format::Smiles,
        DiagnosticKind::Inconsistent,
        format!("The SMILES holds {actual} molecules, not one."),
    )
    .with_detail(FormatErrorDetail::ComponentCount { actual })
}

/// Correspondence between one interpreted atom and its source atom.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SmilesAtomMapping {
    atom: AtomIndex,
    source_index: usize,
    source_span: Range<usize>,
}

impl SmilesAtomMapping {
    /// Zero-based atom index in the complete source record, before partitioning.
    /// CXSMILES atom references use this index, not a component-local `AtomIndex`.
    pub const fn source_index(&self) -> usize {
        self.source_index
    }

    /// The atom in the component's molecule.
    pub const fn atom(&self) -> AtomIndex {
        self.atom
    }

    /// Byte range of the atom token in [`SmilesDocument::source`].
    pub fn source_span(&self) -> Range<usize> {
        self.source_span.clone()
    }
}

/// Correspondence between one interpreted bond and its source syntax.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SmilesBondMapping {
    bond: BondIndex,
    source_offset: usize,
}

impl SmilesBondMapping {
    /// The bond in the component's molecule.
    pub const fn bond(&self) -> BondIndex {
        self.bond
    }

    /// Byte offset of the bond's source syntax in [`SmilesDocument::source`];
    /// for a directional bond, the offset of its `/` or `\`.
    pub const fn source_offset(&self) -> usize {
        self.source_offset
    }
}

/// Source correspondence and issues of one interpreted SMILES component.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SmilesInterpretationReport {
    atom_mappings: Vec<SmilesAtomMapping>,
    bond_mappings: Vec<SmilesBondMapping>,
    created_stereo_elements: Vec<StereoElementId>,
    issues: Vec<Issue>,
}

impl SmilesInterpretationReport {
    /// One mapping per atom of the component.
    pub fn atom_mappings(&self) -> &[SmilesAtomMapping] {
        &self.atom_mappings
    }

    /// One mapping per bond of the component.
    pub fn bond_mappings(&self) -> &[SmilesBondMapping] {
        &self.bond_mappings
    }

    /// Canonical stereo elements decoded from directional source bond syntax.
    pub fn created_stereo_elements(&self) -> &[StereoElementId] {
        &self.created_stereo_elements
    }

    /// The stereo marks the molecule omits, each an issue naming its atoms
    /// by their dense index in the interpretation's topology, components in
    /// order, with the byte column of the mark's atom or bond in the record.
    ///
    /// The molecule omits a mark that asserts what nothing there can hold,
    /// and the mark stays in the [`SmilesDocument`]:
    /// - an `@` or `@@` at an atom that is no stereocenter: a nitrogen that
    ///   inverts, as in an open-chain amine (`C[N@](CC)CCC`), or exchanges
    ///   its hydrogen, as a protonated amine (`C[N@H+](CC)CCC`) does; a
    ///   phosphate phosphorus (`CO[P@](=O)(O)OC`); a bridgehead of an
    ///   achiral cage, as of norbornane (`C1C[C@@H]2CC[C@H]1C2`); an atom
    ///   with two equivalent ligands; or an atom that a multiple bond leaves
    ///   with fewer than four neighbors, as the ring atom of
    ///   `CC=[C@@]1CCC[C@H](O)C1`. Except for the last, the rules are those
    ///   of
    ///   [`detect_stereo_candidates`](crate::stereo::cleanup::detect_stereo_candidates);
    /// - directional marks that assert an E/Z configuration a double bond
    ///   cannot have: the bond is aromatic, or an endpoint bears two
    ///   equivalent substituents, as the methyls of `C/C(C)=C/C` or the ring
    ///   branches of ethylidenecyclohexane (`C/C=C1/CCCCC1`) do. An odd
    ///   cumulene, such as a butatriene, is named by its middle bond;
    /// - an `@` or `@@` at the middle atom of an allene that cannot have a
    ///   configuration: an end bears two equivalent substituents, as the
    ///   methyls of 3-methylbuta-1,2-diene (`C[CH]=[C@]=C(C)C`) do, or the
    ///   chain lies in a ring of fewer than eight atoms;
    /// - a `/` or `\` without a partner mark across a double bond that can
    ///   have E/Z: the bond is next to no double bond, the double bond's
    ///   other end has no mark, or the double bond is in a ring of fewer than
    ///   eight atoms, as RDKit ignores it.
    pub fn issues(&self) -> &[Issue] {
        &self.issues
    }
}

/// Interpretation of one connected SMILES component.
#[derive(Debug, Clone, PartialEq)]
pub struct SmilesComponentInterpretation {
    source_span: Range<usize>,
    molecule: Molecule,
    report: SmilesInterpretationReport,
}

impl SmilesComponentInterpretation {
    /// Bounding span of the source fragments containing this component.
    /// Spans can overlap when branches interleave disconnected components.
    pub fn source_span(&self) -> Range<usize> {
        self.source_span.clone()
    }

    /// The component's connected molecule, without perception.
    pub fn molecule(&self) -> &Molecule {
        &self.molecule
    }

    /// Source correspondence of the component.
    pub fn report(&self) -> &SmilesInterpretationReport {
        &self.report
    }

    /// Consumes the component into its molecule.
    pub fn into_molecule(self) -> Molecule {
        self.molecule
    }

    /// Splits the component into its molecule and report.
    pub fn into_parts(self) -> (Molecule, SmilesInterpretationReport) {
        (self.molecule, self.report)
    }
}

/// Canonical interpretation of one SMILES document as connected molecules.
#[derive(Debug, Clone, PartialEq)]
pub struct SmilesInterpretation {
    components: Vec<SmilesComponentInterpretation>,
    name: Option<String>,
    cx_extension: Option<String>,
    omitted_cx_extension_span: Option<Range<usize>>,
    pub(super) omitted_cx_fields: Vec<SmilesCxField>,
}

impl SmilesInterpretation {
    /// The record name; `None` when the record has none.
    pub fn name(&self) -> Option<&str> {
        self.name.as_deref()
    }

    /// Original extension retained as format metadata, including vertical bars.
    pub fn cx_extension(&self) -> Option<&str> {
        self.cx_extension.as_deref()
    }

    /// The extension omitted by an explicit base-SMILES projection, if any.
    /// A normal, complete interpretation never silently omits an extension.
    pub fn omitted_cx_extension_span(&self) -> Option<Range<usize>> {
        self.omitted_cx_extension_span.clone()
    }

    /// The byte span in the record of every extension field the
    /// interpretation omitted, in source order: those
    /// [`UnsupportedContent::Report`] lets it leave out, or all of them for a
    /// base-SMILES projection.
    pub fn omitted_cx_field_spans(&self) -> impl ExactSizeIterator<Item = Range<usize>> + '_ {
        self.omitted_cx_fields
            .iter()
            .map(|field| field.span.clone())
    }

    /// Connected components in source order of their first atom.
    pub fn components(&self) -> &[SmilesComponentInterpretation] {
        &self.components
    }

    /// The molecule of each component, in [`Self::components`] order.
    pub fn molecules(&self) -> impl ExactSizeIterator<Item = &Molecule> + DoubleEndedIterator {
        self.components
            .iter()
            .map(SmilesComponentInterpretation::molecule)
    }

    /// Consumes the interpretation into one molecule per component, in
    /// [`Self::components`] order.
    pub fn into_molecules(self) -> Vec<Molecule> {
        self.components
            .into_iter()
            .map(SmilesComponentInterpretation::into_molecule)
            .collect()
    }

    /// Projects every source component into one topology instance.
    ///
    /// Component order becomes authoritative topology instance order. Dense
    /// atom order is the source atom order ([`SmilesAtomMapping::source_index`]),
    /// which interleaves components when ring closures join atoms across dots.
    /// The projection fabricates no hierarchy and runs no perception.
    ///
    /// # Errors
    ///
    /// A [`TopologyBuildError`] when the components exceed topology capacity.
    pub fn into_topology(self) -> Result<Topology, TopologyBuildError> {
        let mut builder = TopologyBuilder::new();
        builder.reserve_definitions(self.components.len())?;
        builder.reserve_instances(self.components.len())?;
        let mut source = Vec::new();
        for component in self.components {
            let (molecule, report) = component.into_parts();
            let definition = builder.add_molecule_definition(molecule)?;
            let instance = builder.add_instance(definition)?;
            source.extend(report.atom_mappings.iter().map(|mapping| {
                (
                    mapping.source_index,
                    AtomIndex::new(instance, mapping.atom),
                )
            }));
        }
        source.sort_unstable_by_key(|&(index, _)| index);
        builder.set_atom_order(source.into_iter().map(|(_, atom)| atom))?;
        builder.build()
    }

    /// Convenience access for callers that require exactly one component.
    ///
    /// Prefer [`Self::components`] for general SMILES input. An input with
    /// several connected components returns a component-count error.
    ///
    /// # Errors
    ///
    /// [`DiagnosticKind::Inconsistent`] with
    /// [`FormatErrorDetail::ComponentCount`] unless there is exactly one
    /// component; [`Self::report`], [`Self::into_molecule`] and
    /// [`Self::into_parts`] fail the same way.
    pub fn molecule(&self) -> Result<&Molecule, FormatError> {
        Ok(self.single_component()?.molecule())
    }

    /// Convenience report access for an interpretation known to contain one component.
    pub fn report(&self) -> Result<&SmilesInterpretationReport, FormatError> {
        Ok(self.single_component()?.report())
    }

    /// Consumes an interpretation known to contain exactly one component.
    pub fn into_molecule(self) -> Result<Molecule, FormatError> {
        Ok(self.into_single_component()?.into_molecule())
    }

    /// Consumes an interpretation known to contain exactly one component and its report.
    pub fn into_parts(self) -> Result<(Molecule, SmilesInterpretationReport), FormatError> {
        Ok(self.into_single_component()?.into_parts())
    }

    fn single_component(&self) -> Result<&SmilesComponentInterpretation, FormatError> {
        match self.components.as_slice() {
            [component] => Ok(component),
            components => Err(component_count_error(components.len())),
        }
    }

    fn into_single_component(mut self) -> Result<SmilesComponentInterpretation, FormatError> {
        if self.components.len() != 1 {
            return Err(component_count_error(self.components.len()));
        }
        Ok(self
            .components
            .pop()
            .expect("length was checked to contain one SMILES component"))
    }
}

/// Interprets each connected SMILES component independently.
///
/// Parsing remains record-level: [`SmilesDocument`] preserves the complete
/// source and fragment separators. Ring closures may join dot-separated
/// fragments. Interpretation turns each connected component into one [`Molecule`] with component-local atom and
/// bond identifiers while retaining mappings to the original source offsets.
pub(crate) fn interpret_smiles_document(
    document: &SmilesDocument,
    options: SmilesInterpretOptions,
) -> Result<SmilesInterpretation, FormatError> {
    interpret_document(document, Some(options)).map_err(|error| error.on_line(document.line()))
}

pub(super) fn interpret_base_smiles_document(
    document: &SmilesDocument,
) -> Result<SmilesInterpretation, FormatError> {
    interpret_document(document, None).map_err(|error| error.on_line(document.line()))
}

/// Interprets the document, or only its base SMILES without `options`.
fn interpret_document(
    document: &SmilesDocument,
    options: Option<SmilesInterpretOptions>,
) -> Result<SmilesInterpretation, FormatError> {
    let base_only = options.is_none();
    let cx = match options {
        Some(options) => CxFeatures::interpret(document, options.unsupported)?,
        None => CxFeatures {
            omitted: document.cx_fields().to_vec(),
            ..CxFeatures::default()
        },
    };
    let component_count = document
        .program
        .atoms
        .iter()
        .map(|atom| atom.component)
        .max()
        .map_or(0, |last| last + 1);
    let fragment_spans = document
        .fragment_token_ranges()
        .iter()
        .map(|range| fragment_source_span(document, range.clone()))
        .collect::<Result<Vec<_>, _>>()?;
    let mut source_spans = vec![document.source().len()..0; component_count];
    // Partition once. Dot-separated records can contain as many components as
    // atoms, so rescanning the complete program per component is quadratic.
    let mut programs = (0..component_count)
        .map(|_| ComponentProgram::default())
        .collect::<Vec<_>>();
    let mut fragment = 0;
    for (index, atom) in document.program.atoms.iter().enumerate() {
        programs[atom.component].atoms.push(index);
        while fragment_spans[fragment].end <= atom.span.start {
            fragment += 1;
        }
        let span = &mut source_spans[atom.component];
        span.start = span.start.min(fragment_spans[fragment].start);
        span.end = span.end.max(fragment_spans[fragment].end);
    }
    for (index, bond) in document.program.bonds.iter().enumerate() {
        programs[bond.component].bonds.push(index);
    }
    for pending in &document.program.chirality {
        programs[document.program.atoms[pending.center].component]
            .chirality
            .push(*pending);
    }
    for group in &cx.groups {
        let mut atoms_by_component = BTreeMap::<usize, Vec<usize>>::new();
        for &atom in &group.atoms {
            atoms_by_component
                .entry(document.program.atoms[atom].component)
                .or_default()
                .push(atom);
        }
        for (component, atoms) in atoms_by_component {
            programs[component].groups.push(CxStereoGroup {
                kind: group.kind,
                atoms,
                offset: group.offset,
            });
        }
    }
    let mut components = Vec::with_capacity(component_count);
    let mut atom_offset = 0;
    for (program, source_span) in programs.iter().zip(source_spans) {
        let (molecule, report) = interpret_smiles_program_component(
            &document.program,
            program,
            document.source(),
            &cx.radicals,
        )?;
        let mut report = report;
        report.issues = (report.issues.into_iter())
            .map(|issue| issue.offset_atoms(atom_offset))
            .collect();
        atom_offset += u32::try_from(molecule.atom_count()).unwrap_or(u32::MAX);
        components.push(SmilesComponentInterpretation {
            source_span,
            molecule,
            report,
        });
    }
    Ok(SmilesInterpretation {
        components,
        name: document.name().map(str::to_owned),
        cx_extension: document.cx_extension().map(str::to_owned),
        omitted_cx_extension_span: if base_only {
            document.cx_extension_span()
        } else {
            None
        },
        omitted_cx_fields: cx.omitted,
    })
}

fn fragment_source_span(
    document: &SmilesDocument,
    token_range: Range<usize>,
) -> Result<Range<usize>, FormatError> {
    if token_range.is_empty() {
        return Err(interpret_error(
            DiagnosticKind::Syntax,
            document.source().len(),
            "A SMILES component is empty.".to_owned(),
        ));
    }
    let first = document.tokens().get(token_range.start).ok_or_else(|| {
        interpret_error(
            DiagnosticKind::Syntax,
            document.source().len(),
            "A component starts outside the SMILES.".to_owned(),
        )
    })?;
    let last = document
        .tokens()
        .get(token_range.end.saturating_sub(1))
        .ok_or_else(|| {
            interpret_error(
                DiagnosticKind::Syntax,
                document.source().len(),
                "A component ends outside the SMILES.".to_owned(),
            )
        })?;
    Ok(first.span().start..last.span().end)
}

#[derive(Default)]
struct ComponentProgram {
    atoms: Vec<usize>,
    bonds: Vec<usize>,
    chirality: Vec<PendingChirality>,
    groups: Vec<CxStereoGroup>,
}

fn interpret_smiles_program_component(
    program: &SmilesProgram,
    component: &ComponentProgram,
    source: &str,
    radicals: &BTreeMap<usize, AtomRadical>,
) -> Result<(Molecule, SmilesInterpretationReport), FormatError> {
    validate_smiles_source_aromaticity(program, component, source)?;
    let end_offset = source.len();

    let mut editor = crate::molecule::TopologyEditor::new();
    let mut source_to_atom = BTreeMap::<usize, AtomIndex>::new();
    let mut atom_mappings = Vec::new();
    for &index in &component.atoms {
        let record = &program.atoms[index];
        let atom = interpret_smiles_atom(&record.syntax, record.span.start)?;
        let atom_id = editor.add_atom(atom).map_err(|error| {
            interpret_error(
                DiagnosticKind::Chemistry,
                record.span.start,
                "Cannot add the atom.",
            )
            .with_source(error)
        })?;
        source_to_atom.insert(index, atom_id);
        atom_mappings.push(SmilesAtomMapping {
            atom: atom_id,
            source_index: index,
            source_span: record.span.clone(),
        });
    }
    let mut bond_mappings = Vec::new();
    let mut source_aromatic_bonds = BTreeSet::new();
    let mut source_stereo = Vec::new();
    let mut first_aromatic_offset = None;
    for &index in &component.bonds {
        let bond = &program.bonds[index];
        let left = source_to_atom.get(&bond.left).copied().ok_or_else(|| {
            interpret_error(
                DiagnosticKind::Chemistry,
                bond.offset,
                "The first atom of the bond is outside its component.".to_owned(),
            )
        })?;
        let right = source_to_atom.get(&bond.right).copied().ok_or_else(|| {
            interpret_error(
                DiagnosticKind::Chemistry,
                bond.offset,
                "The second atom of the bond is outside its component.".to_owned(),
            )
        })?;
        let (order, source_aromatic) = interpret_smiles_bond_token(bond.token);
        let bond_id = add_smiles_bond(&mut editor, left, right, order, bond.offset)?;
        if let Some(direction) = bond.direction {
            let source_from = bond.direction_from.ok_or_else(|| {
                interpret_error(
                    DiagnosticKind::Chemistry,
                    bond.direction_offset.unwrap_or(bond.offset),
                    "The directional bond has no atom before it.".to_owned(),
                )
            })?;
            let from = source_to_atom.get(&source_from).copied().ok_or_else(|| {
                interpret_error(
                    DiagnosticKind::Chemistry,
                    bond.direction_offset.unwrap_or(bond.offset),
                    "The atom before the directional bond is outside its component.".to_owned(),
                )
            })?;
            source_stereo.push(SourceStereoBondMark {
                bond: bond_id,
                from,
                kind: interpret_smiles_direction(direction),
            });
        }
        if source_aromatic {
            source_aromatic_bonds.insert(bond_id);
            first_aromatic_offset.get_or_insert(bond.offset);
        }
        bond_mappings.push(SmilesBondMapping {
            bond: bond_id,
            source_offset: bond.direction_offset.unwrap_or(bond.offset),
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

    for (&source_index, &atom_id) in &source_to_atom {
        if let Some(radical) = radicals.get(&source_index) {
            editor
                .atom_mut(atom_id)
                .expect("source atom is live")
                .radical = Some(*radical);
            continue;
        }
        let molecule = editor.graph();
        let atom = molecule.atom(atom_id).expect("source atom is live");
        if let ImplicitHydrogens::Fixed(hydrogens) = atom.hydrogens {
            let electrons = crate::molecule::valence_model::rdkit_bracket_radical_electrons(
                atom,
                crate::molecule::valence_model::explicit_valence(molecule, atom_id),
                molecule
                    .incident_bonds(atom_id)
                    .expect("source atom is live")
                    .count(),
                hydrogens,
            );
            editor
                .atom_mut(atom_id)
                .expect("source atom is live")
                .radical = AtomRadical::new(electrons, None);
        }
    }

    let (mut omitted_allene_stereo, unsaturated_marks) = add_smiles_chirality_elements(
        &mut editor,
        &source_to_atom,
        &component.chirality,
        program,
        end_offset,
    )?;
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
            NormalizationWarning::UnpairedDirectionalBondMark { bond } => Some(*bond),
            _ => None,
        })
        .collect::<Vec<_>>();
    debug_assert_eq!(
        unpaired_directional_bonds.len(),
        publication_report.warnings.len()
    );
    super::cx::install_stereo_groups(&mut editor, &source_to_atom, &component.groups)?;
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
    let (molecule, ids) = editor.finish_with_correspondence().map_err(|error| {
        interpret_error(
            DiagnosticKind::Chemistry,
            atom_mappings
                .first()
                .map_or(end_offset, |mapping| mapping.source_span.start),
            "Cannot build the molecule.",
        )
        .with_source(error)
    })?;
    // Publication renumbers IDs densely and may prune canonicalized stereo.
    for mapping in &mut atom_mappings {
        mapping.atom = ids
            .atom(mapping.atom)
            .expect("interpreted atoms survive publication");
    }
    for mapping in &mut bond_mappings {
        mapping.bond = ids
            .bond(mapping.bond)
            .expect("interpreted bonds survive publication");
    }
    let created_stereo_elements = publication_report
        .created_stereo_elements
        .into_iter()
        .filter_map(|element| ids.stereo_element(element))
        .collect();
    let mut omitted_tetrahedral_stereo = omitted_tetrahedral_stereo
        .into_iter()
        .map(|atom| {
            ids.atom(atom)
                .expect("interpreted atoms survive publication")
        })
        .collect::<Vec<_>>();
    omitted_tetrahedral_stereo.sort_unstable();
    let mut omitted_double_bond_stereo = omitted_double_bond_stereo
        .into_iter()
        .map(|bond| {
            ids.bond(bond)
                .expect("interpreted bonds survive publication")
        })
        .collect::<Vec<_>>();
    omitted_double_bond_stereo.sort_unstable();
    let mut omitted_allene_stereo = omitted_allene_stereo
        .into_iter()
        .map(|atom| {
            ids.atom(atom)
                .expect("interpreted atoms survive publication")
        })
        .collect::<Vec<_>>();
    omitted_allene_stereo.sort_unstable();
    let mut unpaired_directional_bonds = unpaired_directional_bonds
        .into_iter()
        .map(|bond| {
            ids.bond(bond)
                .expect("interpreted bonds survive publication")
        })
        .collect::<Vec<_>>();
    unpaired_directional_bonds.sort_unstable();
    let issues = omitted_stereo_issues(
        &molecule,
        &atom_mappings,
        &bond_mappings,
        [&omitted_tetrahedral_stereo, &omitted_allene_stereo],
        [&omitted_double_bond_stereo, &unpaired_directional_bonds],
    );
    Ok((
        molecule,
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
/// E/Z and at unpaired directional bonds. Atoms are the molecule's own, to be
/// offset by the component's place in the topology.
fn omitted_stereo_issues(
    molecule: &Molecule,
    atom_mappings: &[SmilesAtomMapping],
    bond_mappings: &[SmilesBondMapping],
    [centers, allenes]: [&[AtomIndex]; 2],
    [double_bonds, unpaired]: [&[BondIndex]; 2],
) -> Vec<Issue> {
    let mapping = |atom: AtomIndex| atom_mappings.iter().find(|mapping| mapping.atom == atom);
    let number =
        |atom: AtomIndex| mapping(atom).map_or(atom.index(), |mapping| mapping.source_index) + 1;
    let at_atom = |atom: AtomIndex| mapping(atom).map(|mapping| mapping.source_span.start);
    let at_bond = |bond: BondIndex| {
        (bond_mappings.iter())
            .find(|mapping| mapping.bond == bond)
            .map(|mapping| mapping.source_offset)
    };
    let index = |atom: AtomIndex| u32::try_from(atom.index()).ok().map(AtomIndex::new);
    let issue = |message: String, offset: Option<usize>, atoms: &[AtomIndex]| {
        Issue::note(message)
            .at(offset.map(|offset| SourceLocation::at_column(1, offset + 1)))
            .with_atoms(atoms.iter().filter_map(|&atom| index(atom)))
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
    let ends = |bond: BondIndex| molecule.bond(bond).map(|bond| [bond.a(), bond.b()]);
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
    error: &NormalizationError,
    atom_mappings: &[SmilesAtomMapping],
    bond_mappings: &[SmilesBondMapping],
    fallback: usize,
) -> usize {
    error
        .bond_location_hint()
        .and_then(|bond| {
            bond_mappings
                .iter()
                .find(|mapping| mapping.bond == bond)
                .map(|mapping| mapping.source_offset)
        })
        .or_else(|| {
            error.atom_location_hint().and_then(|atom| {
                atom_mappings
                    .iter()
                    .find(|mapping| mapping.atom == atom)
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

/// Require atom- and bond-level source aromaticity assertions to cover the
/// same staged subgraph before any canonical molecule is constructed.
fn validate_smiles_source_aromaticity(
    program: &SmilesProgram,
    component: &ComponentProgram,
    source: &str,
) -> Result<(), FormatError> {
    let mut source_aromatic_atoms = BTreeSet::new();
    for &index in &component.atoms {
        let record = &program.atoms[index];
        let imported = program.imported_aromatic_atoms.contains(&index);
        if record.syntax.aromatic != imported {
            return Err(interpret_error(
                DiagnosticKind::Inconsistent,
                record.span.start,
                "The aromatic marking of the atom is inconsistent.".to_owned(),
            ));
        }
        if imported {
            source_aromatic_atoms.insert(index);
        }
    }

    let mut atoms_with_source_aromatic_bonds = BTreeSet::new();
    for bond in component
        .bonds
        .iter()
        .map(|&index| &program.bonds[index])
        .filter(|bond| bond.token == SmilesBondToken::Aromatic)
    {
        if !source_aromatic_atoms.contains(&bond.left)
            || !source_aromatic_atoms.contains(&bond.right)
        {
            return Err(interpret_error(
                DiagnosticKind::Inconsistent,
                explicit_aromatic_bond_offset(source, bond.offset),
                "The aromatic bond joins an atom that is not aromatic.".to_owned(),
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
            "The aromatic atom has no aromatic bond.".to_owned(),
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
    atom.isotope = syntax.isotope.and_then(NonZeroU16::new);
    atom.formal_charge = syntax.formal_charge;
    atom.hydrogens = if syntax.bracketed {
        ImplicitHydrogens::Fixed(syntax.specified_hydrogens)
    } else {
        ImplicitHydrogens::Inferred
    };
    atom.atom_map = syntax.atom_map.and_then(NonZeroU32::new);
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

const fn interpret_smiles_direction(direction: SmilesDirectionToken) -> SourceStereoBondMarkKind {
    match direction {
        SmilesDirectionToken::Up => SourceStereoBondMarkKind::DirectionalUp,
        SmilesDirectionToken::Down => SourceStereoBondMarkKind::DirectionalDown,
    }
}

fn add_smiles_bond(
    editor: &mut TopologyEditor,
    left: AtomIndex,
    right: AtomIndex,
    order: BondOrder,
    offset: usize,
) -> Result<BondIndex, FormatError> {
    editor.add_bond(left, right, order).map_err(|error| {
        interpret_error(DiagnosticKind::Chemistry, offset, "Cannot add the bond.")
            .with_source(error)
    })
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
    source_to_atom: &BTreeMap<usize, AtomIndex>,
    centers: &[PendingChirality],
    program: &SmilesProgram,
    offset: usize,
) -> Result<(Vec<AtomIndex>, Vec<AtomIndex>), FormatError> {
    let (mut omitted_allenes, mut omitted_centers) = (Vec::new(), Vec::new());
    let marked = centers
        .iter()
        .filter_map(|pending| source_to_atom.get(&pending.center).copied())
        .collect::<BTreeSet<_>>();
    for pending in centers {
        let Some(&center) = source_to_atom.get(&pending.center) else {
            continue;
        };
        let atom_offset = program.atoms[pending.center].span.start;
        match (pending.class, editor.graph().allene_chain_ends(center)) {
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
                    source_to_atom,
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
            (_, None) if editor.graph().is_cumulated_interior(center) => {
                return Err(interpret_error(
                    DiagnosticKind::Chemistry,
                    atom_offset,
                    "The atom has chirality inside a chain of cumulated double bonds, but it is not the middle atom of an allene.",
                ));
            }
            (_, None) => {}
        }
        let carriers = resolve_smiles_tetrahedral_carriers(
            editor.graph(),
            center,
            source_to_atom,
            program
                .neighbor_orders
                .get(&pending.center)
                .cloned()
                .unwrap_or_default(),
            offset,
        )?;
        if carriers.len() < 4 {
            if let Some(partner) = multiple_bond_partner(editor.graph(), center) {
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
fn multiple_bond_partner<L: SlotLiveness>(molecule: &Graph<L>, atom: AtomIndex) -> Option<AtomIndex> {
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
    source_to_atom: &BTreeMap<usize, AtomIndex>,
    program: &SmilesProgram,
    pending: &PendingChirality,
    center: AtomIndex,
    ends: [(AtomIndex, AtomIndex); 2],
    offset: usize,
) -> Result<bool, FormatError> {
    let mut lists = Vec::with_capacity(2);
    for (end, inner) in ends {
        let source = source_to_atom
            .iter()
            .find_map(|(source, atom)| (*atom == end).then_some(*source))
            .expect("interpreted atoms have source atoms");
        let mut carriers = Vec::new();
        for carrier in program
            .neighbor_orders
            .get(&source)
            .cloned()
            .unwrap_or_default()
        {
            match carrier {
                PendingStereoCarrier::Resolved(SmilesStereoCarrier::Atom(neighbor)) => {
                    let neighbor = source_to_atom.get(&neighbor).copied().ok_or_else(|| {
                        interpret_error(
                            DiagnosticKind::Chemistry,
                            offset,
                            "A neighbor of the allene is outside its component.",
                        )
                    })?;
                    carriers.push(StereoCarrier::Atom(neighbor));
                }
                PendingStereoCarrier::Resolved(SmilesStereoCarrier::ImplicitHydrogen) => {
                    carriers.push(StereoCarrier::ImplicitHydrogen);
                }
                PendingStereoCarrier::ImplicitHydrogens => {
                    let graph = editor.graph();
                    let atom = graph.atom(end).expect("allene ends are live");
                    let count = crate::molecule::valence_model::rdkit_inferred_hydrogen_count(
                        graph, end, atom,
                    );
                    carriers.extend((0..count).map(|_| StereoCarrier::ImplicitHydrogen));
                }
                PendingStereoCarrier::Ring { .. } => {
                    return Err(interpret_error(
                        DiagnosticKind::Chemistry,
                        offset,
                        "A ring bond neighbor of the allene is not resolved.",
                    ));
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

fn resolve_smiles_tetrahedral_carriers<L: SlotLiveness>(
    mol: &Graph<L>,
    center: AtomIndex,
    source_to_atom: &BTreeMap<usize, AtomIndex>,
    carriers: Vec<PendingStereoCarrier>,
    offset: usize,
) -> Result<Vec<StereoCarrier>, FormatError> {
    let mut carriers = carriers
        .into_iter()
        .map(|carrier| match carrier {
            PendingStereoCarrier::Resolved(SmilesStereoCarrier::Atom(source)) => source_to_atom
                .get(&source)
                .copied()
                .map(StereoCarrier::Atom)
                .ok_or_else(|| {
                    interpret_error(
                        DiagnosticKind::Chemistry,
                        offset,
                        "A neighbor of the stereocenter is outside its component.".to_owned(),
                    )
                }),
            PendingStereoCarrier::Resolved(SmilesStereoCarrier::ImplicitHydrogen) => {
                Ok(StereoCarrier::ImplicitHydrogen)
            }
            PendingStereoCarrier::Ring { .. } => Err(interpret_error(
                DiagnosticKind::Chemistry,
                offset,
                "A ring bond neighbor of the stereocenter is not resolved.".to_owned(),
            )),
            PendingStereoCarrier::ImplicitHydrogens => {
                unreachable!("a chiral atom is a bracket atom, whose hydrogens are stated")
            }
        })
        .collect::<Result<Vec<_>, _>>()?;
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
    Ok(carriers)
}

fn smiles_tetrahedral_center_can_have_lone_pair<L: SlotLiveness>(
    mol: &Graph<L>,
    center: AtomIndex,
) -> bool {
    mol.atom(center)
        .map(|atom| {
            matches!(
                atom.element.symbol(),
                "N" | "P" | "As" | "Sb" | "O" | "S" | "Se" | "Te"
            )
        })
        .unwrap_or(false)
}

#[cfg(test)]
mod tests;
