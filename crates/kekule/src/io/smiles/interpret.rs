//! Interpretation of a SMILES document into connected molecules with source
//! mappings.

use std::collections::{BTreeMap, BTreeSet};
use std::num::{NonZeroU16, NonZeroU32};
use std::ops::Range;

use crate::diagnostics::{
    DiagnosticKind, Format, FormatError, FormatErrorDetail, SourceLocation, UnsupportedContent,
};
use crate::io::{
    canonicalize_molecule_for_publication, has_specified_double_bond_stereo,
    localize_source_aromatic_bonds, remove_unkept_source_stereo, NormalizationError,
    NormalizationWarning, SourceStereoBondMark, SourceStereoBondMarkKind,
};
use crate::molecule::{
    Atom, AtomId, AtomRadical, BondId, BondOrder, Element, Graph, ImplicitHydrogens, Molecule,
    MoleculeEditor, SlotLiveness,
};
use crate::stereo::{
    StereoCarrier, StereoElement, StereoElementId, StereoElementKind, TetrahedralOrientation,
    TetrahedralStereo,
};
use crate::topology::{InstanceAtomId, Topology, TopologyBuildError, TopologyBuilder};

use super::cx::{CxFeatures, CxStereoGroup, SmilesCxField};
use super::parse::{
    PendingStereoCarrier, PendingTetrahedral, SmilesAtomSyntax, SmilesBondToken,
    SmilesChiralityToken, SmilesDirectionToken, SmilesDocument, SmilesProgram, SmilesStereoCarrier,
};

/// Policy for SMILES interpretation.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct SmilesInterpretOptions {
    unsupported: UnsupportedContent,
}

impl SmilesInterpretOptions {
    /// What to do with [`SmilesCxFieldKind::Unsupported`] fields. They fail
    /// interpretation by default; [`UnsupportedContent::Report`] omits them and
    /// lists them in [`SmilesInterpretation::omitted_cx_fields`].
    ///
    /// [`SmilesCxFieldKind::Unsupported`]: super::cx::SmilesCxFieldKind::Unsupported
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
    atom: AtomId,
    source_index: usize,
    source_span: Range<usize>,
}

impl SmilesAtomMapping {
    /// Zero-based atom index in the complete source record, before partitioning.
    /// CXSMILES atom references use this index, not a component-local `AtomId`.
    pub const fn source_index(&self) -> usize {
        self.source_index
    }

    /// The atom in the component's molecule.
    pub const fn atom(&self) -> AtomId {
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
    bond: BondId,
    source_offset: usize,
}

impl SmilesBondMapping {
    /// The bond in the component's molecule.
    pub const fn bond(&self) -> BondId {
        self.bond
    }

    /// Byte offset of the bond's source syntax in [`SmilesDocument::source`];
    /// for a directional bond, the offset of its `/` or `\`.
    pub const fn source_offset(&self) -> usize {
        self.source_offset
    }
}

/// Source correspondence of one interpreted SMILES component.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SmilesInterpretationReport {
    atom_mappings: Vec<SmilesAtomMapping>,
    bond_mappings: Vec<SmilesBondMapping>,
    created_stereo_elements: Vec<StereoElementId>,
    omitted_tetrahedral_stereo: Vec<AtomId>,
    omitted_double_bond_stereo: Vec<BondId>,
    unpaired_directional_bonds: Vec<BondId>,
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

    /// Atoms, in atom order, whose `@` or `@@` asserts a configuration the
    /// atom does not keep: a nitrogen that inverts, as in an open-chain amine
    /// (`C[N@](CC)CCC`), or that exchanges its hydrogen, as a protonated
    /// amine (`C[N@H+](CC)CCC`) does, outside a three-membered ring or a
    /// bridgehead. The molecule omits the configuration, as Molfile
    /// interpretation drops a wedge at such a nitrogen and coordinates give
    /// it none; the mark stays in the [`SmilesDocument`].
    pub fn omitted_tetrahedral_stereo(&self) -> &[AtomId] {
        &self.omitted_tetrahedral_stereo
    }

    /// Double bonds, in bond order, whose directional marks assert an E/Z
    /// configuration the bond cannot have: the bond is aromatic, or an
    /// endpoint bears two identical terminal ligands, as the methyls of
    /// `C/C(C)=C/C` do. No conformation's coordinates state such a
    /// configuration, so the molecule omits it, as Molfile interpretation
    /// omits one its coordinates give; the marks stay in the
    /// [`SmilesDocument`].
    pub fn omitted_double_bond_stereo(&self) -> &[BondId] {
        &self.omitted_double_bond_stereo
    }

    /// Bonds, in bond order, whose `/` or `\` has no partner mark across a
    /// double bond that can have E/Z: the bond is next to no double bond,
    /// the double bond's other end has no mark, or the double bond is in a
    /// ring of fewer than eight atoms. The molecule ignores these marks, as
    /// RDKit does; they stay in the [`SmilesDocument`].
    pub fn unpaired_directional_bonds(&self) -> &[BondId] {
        &self.unpaired_directional_bonds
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
    omitted_cx_fields: Vec<SmilesCxField>,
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

    /// CXSMILES fields whose semantics this interpretation omits: unsupported
    /// fields under [`UnsupportedContent::Report`], or every field of an
    /// explicit base-SMILES projection.
    pub fn omitted_cx_fields(&self) -> &[SmilesCxField] {
        &self.omitted_cx_fields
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
                    InstanceAtomId::new(instance, mapping.atom),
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
    for pending in &document.program.tetrahedral {
        programs[document.program.atoms[pending.center].component]
            .tetrahedral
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
    for (program, source_span) in programs.iter().zip(source_spans) {
        let (molecule, report) = interpret_smiles_program_component(
            &document.program,
            program,
            document.source(),
            &cx.radicals,
        )?;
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
    tetrahedral: Vec<PendingTetrahedral>,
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

    let mut editor = crate::molecule::MoleculeEditor::new();
    let mut source_to_atom = BTreeMap::<usize, AtomId>::new();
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
            let electrons = crate::algorithms::rdkit_bracket_radical_electrons(
                atom,
                crate::algorithms::explicit_valence(molecule, atom_id),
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

    let omitted_tetrahedral_stereo = add_smiles_tetrahedral_elements(
        &mut editor,
        &source_to_atom,
        &component.tetrahedral,
        &program.tetrahedral_carriers,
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
    let omitted_double_bond_stereo = omit_nonstereogenic_double_bond_stereo(
        &mut editor,
        &mut publication_report.created_stereo_elements,
    );
    super::cx::install_stereo_groups(&mut editor, &source_to_atom, &component.groups)?;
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
    let mut omitted_double_bond_stereo = omitted_double_bond_stereo
        .into_iter()
        .map(|bond| {
            ids.bond(bond)
                .expect("interpreted bonds survive publication")
        })
        .collect::<Vec<_>>();
    omitted_double_bond_stereo.sort_unstable();
    let mut omitted_tetrahedral_stereo = omitted_tetrahedral_stereo
        .into_iter()
        .map(|atom| {
            ids.atom(atom)
                .expect("interpreted atoms survive publication")
        })
        .collect::<Vec<_>>();
    omitted_tetrahedral_stereo.sort_unstable();
    let mut unpaired_directional_bonds = unpaired_directional_bonds
        .into_iter()
        .map(|bond| {
            ids.bond(bond)
                .expect("interpreted bonds survive publication")
        })
        .collect::<Vec<_>>();
    unpaired_directional_bonds.sort_unstable();
    Ok((
        molecule,
        SmilesInterpretationReport {
            atom_mappings,
            bond_mappings,
            created_stereo_elements,
            omitted_tetrahedral_stereo,
            omitted_double_bond_stereo,
            unpaired_directional_bonds,
        },
    ))
}

/// Removes the E/Z that directional marks assert at double bonds that cannot
/// have it, by the test Molfile interpretation and writing apply to
/// coordinates ([`remove_unkept_source_stereo`]), and returns those bonds. A
/// graph that cannot be perceived keeps every assertion, as Molfile keeps
/// those of a graph outside the valence model.
fn omit_nonstereogenic_double_bond_stereo(
    editor: &mut MoleculeEditor,
    created: &mut Vec<StereoElementId>,
) -> Vec<BondId> {
    if !has_specified_double_bond_stereo(editor) {
        return Vec::new();
    }
    match crate::algorithms::locally_eligible_double_bonds(&editor.snapshot_keeping_ids()) {
        Ok(e_z_double_bonds) => remove_unkept_source_stereo(editor, &e_z_double_bonds, created),
        Err(_) => Vec::new(),
    }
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
    editor: &mut MoleculeEditor,
    left: AtomId,
    right: AtomId,
    order: BondOrder,
    offset: usize,
) -> Result<BondId, FormatError> {
    editor.add_bond(left, right, order).map_err(|error| {
        interpret_error(DiagnosticKind::Chemistry, offset, "Cannot add the bond.")
            .with_source(error)
    })
}

fn add_smiles_tetrahedral_elements(
    editor: &mut MoleculeEditor,
    source_to_atom: &BTreeMap<usize, AtomId>,
    centers: &[PendingTetrahedral],
    carriers_by_center: &BTreeMap<usize, Vec<PendingStereoCarrier>>,
    offset: usize,
) -> Result<Vec<AtomId>, FormatError> {
    let mut omitted = Vec::new();
    for pending in centers {
        let Some(&center) = source_to_atom.get(&pending.center) else {
            continue;
        };
        let carriers = resolve_smiles_tetrahedral_carriers(
            editor.graph(),
            center,
            source_to_atom,
            carriers_by_center
                .get(&pending.center)
                .cloned()
                .unwrap_or_default(),
            offset,
        )?;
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
        let graph = editor.graph();
        if carriers.contains(&StereoCarrier::ImplicitLonePair)
            && crate::algorithms::nitrogen_lone_pair_inverts(graph, center)
            || crate::algorithms::nitrogen_exchanges_hydrogen(graph, center, &carriers)
        {
            omitted.push(center);
            continue;
        }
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
    Ok(omitted)
}

fn resolve_smiles_tetrahedral_carriers<L: SlotLiveness>(
    mol: &Graph<L>,
    center: AtomId,
    source_to_atom: &BTreeMap<usize, AtomId>,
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
    center: AtomId,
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
