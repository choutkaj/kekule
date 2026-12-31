//! Evaluation of a parsed selection over dense atom bit sets.
use crate::molecule::Perception;

use std::cmp::Ordering;
use std::collections::HashMap;
use std::ops::{ControlFlow, Range};
use std::sync::{Arc, Mutex, PoisonError};

use super::ast::{
    DistanceUnit, Field, Flag, HostTermKind, Level, Literal, Node, NodeKind, ValueMatch,
};
use super::grid::Grid;
use super::{
    HostRequest, HostRole, HostTerm, HostValue, ReferencePoints, SelectEvaluateOptions,
    SelectionExpr,
};
use crate::diagnostics::{AnalysisError, AnalysisErrorKind, Cancellation, Cancelled};
use crate::fixed_u32_id::FixedId;
use crate::math::Point3;
use crate::molecule::Element;
use crate::parallel::Run;
use crate::properties::{PropertyColumn, PropertyKey, PropertyUnit};
use crate::structure::StructureView;
use crate::topology::polymer::{self, BackboneRole, PolymerKind};
use crate::topology::{
    expand_mask, AtomIndex, AtomSelection, Expansion, MoleculeClass, ResidueClass, ResidueView,
    Topology,
};
use crate::units::{Area, Length};

type Result<T> = std::result::Result<T, AnalysisError>;

/// The error of a resolver that failed on the host term or `within`
/// reference `term` at `span`.
fn host_error(term: &str, span: Range<usize>, source: super::HostTermError) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::Host { span },
        format!("Cannot resolve the term {term:?}."),
    )
    .with_source(source)
}

/// The fewest atoms worth a work item of their own.
const ATOMS_PER_WORK_ITEM: usize = 1 << 15;

/// Orders an entity's value against a literal; `None` when unordered.
type Compare<'c> = &'c dyn Fn(&Literal) -> Option<Ordering>;

/// Marks, through its second argument, the atoms of a range of dense atoms
/// that a term selects.
type MarkRange<'m> = dyn Fn(&mut PolledAtoms<'_>, &mut dyn FnMut(usize)) + Sync + 'm;

/// A range of dense atoms that polls a cancellation every
/// [`Cancellation::POLL_STRIDE`] atoms, and ends early once it is requested.
struct PolledAtoms<'c> {
    atoms: Range<usize>,
    step: usize,
    cancellation: Option<&'c Cancellation>,
    cancelled: Option<Cancelled>,
}

impl<'c> PolledAtoms<'c> {
    fn new(atoms: Range<usize>, cancellation: Option<&'c Cancellation>) -> Self {
        Self {
            atoms,
            step: 0,
            cancellation,
            cancelled: None,
        }
    }

    /// Fails when the range ended early because of the cancellation.
    fn finish(self) -> std::result::Result<(), Cancelled> {
        self.cancelled.map_or(Ok(()), Err)
    }
}

impl Iterator for PolledAtoms<'_> {
    type Item = usize;

    #[inline]
    fn next(&mut self) -> Option<usize> {
        if self.atoms.is_empty() {
            return None;
        }
        if let Err(cancelled) = Cancellation::poll_every(self.cancellation, self.step) {
            self.cancelled = Some(cancelled);
            self.atoms.start = self.atoms.end;
            return None;
        }
        self.step += 1;
        self.atoms.next()
    }
}

/// A set of dense atom indices.
#[derive(Debug, Clone)]
struct Bits {
    words: Vec<u64>,
    len: usize,
}

impl Bits {
    fn empty(len: usize) -> Self {
        Self {
            words: vec![0; len.div_ceil(64)],
            len,
        }
    }

    fn full(len: usize) -> Self {
        let mut bits = Self {
            words: vec![!0; len.div_ceil(64)],
            len,
        };
        bits.trim();
        bits
    }

    fn trim(&mut self) {
        if !self.len.is_multiple_of(64) {
            if let Some(last) = self.words.last_mut() {
                *last &= (1u64 << (self.len % 64)) - 1;
            }
        }
    }

    fn set(&mut self, index: usize) {
        if let Some(word) = self.words.get_mut(index / 64) {
            *word |= 1 << (index % 64);
        }
    }

    fn get(&self, index: usize) -> bool {
        self.words
            .get(index / 64)
            .is_some_and(|word| word & (1 << (index % 64)) != 0)
    }

    fn and(&mut self, other: &Self) {
        for (word, other) in self.words.iter_mut().zip(&other.words) {
            *word &= other;
        }
    }

    fn or(&mut self, other: &Self) {
        for (word, other) in self.words.iter_mut().zip(&other.words) {
            *word |= other;
        }
    }

    fn not(&mut self) {
        for word in &mut self.words {
            *word = !*word;
        }
        self.trim();
    }

    /// Sets the indices of `range`, a word at a time.
    fn set_range(&mut self, range: Range<usize>) {
        let (start, end) = (range.start, range.end.min(self.len));
        if start >= end {
            return;
        }
        let (first, last) = (start / 64, (end - 1) / 64);
        let low = !0u64 << (start % 64);
        let high = !0u64 >> (63 - (end - 1) % 64);
        if first == last {
            self.words[first] |= low & high;
            return;
        }
        self.words[first] |= low;
        for word in &mut self.words[first + 1..last] {
            *word = !0;
        }
        self.words[last] |= high;
    }

    fn is_empty(&self) -> bool {
        self.words.iter().all(|&word| word == 0)
    }

    fn is_full(&self) -> bool {
        let whole = self.len / 64;
        self.words[..whole].iter().all(|&word| word == !0)
            && (self.len.is_multiple_of(64) || self.words[whole] == (1u64 << (self.len % 64)) - 1)
    }

    /// The bits of a selection; a selection of every atom fills whole
    /// words without reading its indices.
    fn of_selection(selection: &AtomSelection) -> Self {
        let len = selection.topology().atom_count();
        if selection.len() == len {
            return Self::full(len);
        }
        Self {
            words: selection.to_mask(),
            len,
        }
    }

    fn ones(&self) -> impl Iterator<Item = usize> + '_ {
        self.words.iter().enumerate().flat_map(|(index, &word)| {
            let mut word = word;
            std::iter::from_fn(move || {
                (word != 0).then(|| {
                    let bit = word.trailing_zeros() as usize;
                    word &= word - 1;
                    index * 64 + bit
                })
            })
        })
    }
}

/// A field value of one atom, residue, chain, or molecule.
#[derive(Debug, Clone, Copy)]
enum Value<'a> {
    Integer(i64),
    Real(f64),
    Text(&'a str),
    Element(Element),
    ResId(i64, Option<&'a str>),
    ResidueClass(ResidueClass),
    MoleculeClass(MoleculeClass),
}

pub(crate) struct Evaluator<'a> {
    expression: &'a SelectionExpr,
    topology: &'a Arc<Topology>,
    /// The supplied perception, if it describes `topology`.
    perception: Option<&'a Perception>,
    structure: Option<StructureView<'a>>,
    options: &'a SelectEvaluateOptions<'a>,
    run: Run<'a>,
}

impl<'a> Evaluator<'a> {
    pub(crate) fn new(
        expression: &'a SelectionExpr,
        topology: &'a Arc<Topology>,
        structure: Option<StructureView<'a>>,
        options: &'a SelectEvaluateOptions<'a>,
        run: Run<'a>,
    ) -> Self {
        Self {
            expression,
            topology,
            perception: options
                .perception
                .filter(|perception| perception.fits(topology)),
            structure,
            options,
            run,
        }
    }

    pub(crate) fn run(mut self) -> Result<AtomSelection> {
        let bits = self.node(&self.expression.root)?;
        Ok(
            AtomSelection::from_mask(Arc::clone(self.topology), &bits.words)
                .expect("evaluated bits cover exactly the topology's atoms"),
        )
    }

    fn len(&self) -> usize {
        self.topology.atom_count()
    }

    fn term(&self, node: &Node) -> (String, Range<usize>) {
        (super::NodeDisplay(node).to_string(), node.span.0.clone())
    }

    fn requires_structure(&self, node: &Node) -> Result<StructureView<'a>> {
        self.structure.ok_or_else(|| {
            let (term, span) = self.term(node);
            AnalysisError::new(
                AnalysisErrorKind::RequiresStructure { span },
                format!("The term {term:?} needs coordinates. Evaluate it on a structure."),
            )
        })
    }

    fn missing_perception(&self, node: &Node) -> AnalysisError {
        let (term, span) = self.term(node);
        AnalysisError::new(
            AnalysisErrorKind::MissingPerception { span },
            format!(
                "The term {term:?} needs perception. Supply the topology's perception in the options."
            ),
        )
    }

    fn element(&self, index: usize) -> Option<Element> {
        self.topology
            .atom(AtomIndex::from_index(index))
            .map(|atom| atom.element())
    }

    fn residue_atoms(residue: ResidueView<'_>, bits: &mut Bits) {
        for atom in residue.atoms() {
            bits.set(atom.index());
        }
    }

    /// Decides `test` once per distinct atom name and sets the atoms it
    /// holds for. `name` reads an atom's name; atoms without one are never
    /// set.
    fn names(
        &self,
        bits: &mut Bits,
        name: impl Fn(AtomIndex) -> Option<&'a str>,
        mut test: impl FnMut(&str) -> bool,
    ) {
        let mut decided = HashMap::<&str, bool>::new();
        for index in 0..self.len() {
            let Some(name) = name(AtomIndex::from_index(index)) else {
                continue;
            };
            if *decided.entry(name).or_insert_with(|| test(name)) {
                bits.set(index);
            }
        }
    }

    /// The error of a cancellation that stopped `node`.
    fn cancelled(&self, node: &Node, source: Cancelled) -> AnalysisError {
        let (term, _) = self.term(node);
        AnalysisError::new(
            AnalysisErrorKind::Cancelled,
            format!("Evaluation stopped at the term {term:?}."),
        )
        .with_source(source)
    }

    fn node(&mut self, node: &Node) -> Result<Bits> {
        if let Err(source) = self.run.check() {
            return Err(self.cancelled(node, source));
        }
        let len = self.len();
        Ok(match &node.kind {
            NodeKind::All => Bits::full(len),
            NodeKind::None => Bits::empty(len),
            NodeKind::And(operands) => {
                let mut bits = Bits::full(len);
                let mut empty = false;
                for operand in operands {
                    // Nothing left to remove: an operand that cannot fail
                    // changes nothing.
                    if empty && cannot_fail(operand) {
                        continue;
                    }
                    let other = self.node(operand)?;
                    bits.and(&other);
                    empty = empty || bits.is_empty();
                }
                bits
            }
            NodeKind::Or(operands) => {
                let mut bits = Bits::empty(len);
                let mut full = false;
                for operand in operands {
                    // Nothing left to add.
                    if full && cannot_fail(operand) {
                        continue;
                    }
                    let other = self.node(operand)?;
                    bits.or(&other);
                    full = full || bits.is_full();
                }
                bits
            }
            NodeKind::Not(inner) => {
                let mut bits = self.node(inner)?;
                bits.not();
                bits
            }
            NodeKind::Within {
                distance,
                unit,
                reference,
            } => self.within(node, *distance, *unit, reference)?,
            NodeKind::Expand { level, inner } => {
                let mut bits = self.node(inner)?;
                let level = match level {
                    Level::Residue => Expansion::Residues,
                    Level::Chain => Expansion::Chains,
                    Level::Molecule => Expansion::Molecules,
                };
                expand_mask(self.topology, &mut bits.words, level);
                bits
            }
            NodeKind::Bonded(inner) => {
                let inner = self.node(inner)?;
                self.bonded(&inner)
            }
            NodeKind::Flag(flag) => self.flag(node, *flag)?,
            NodeKind::Match { field, values } => match ValueRanges::new(values) {
                Some(ranges) if matches!(field, Field::Index) => ranges.indices(len),
                Some(ranges) => self.field(node, field, |present, literals| {
                    present && ranges.contains(literals)
                })?,
                None => self.field(node, field, |present, literals| {
                    values
                        .iter()
                        .any(|candidate| value_matches(candidate, literals))
                        && present
                })?,
            },
            NodeKind::Compare { field, op, value } => {
                self.field(node, field, |present, literals| {
                    present && literals(value).is_some_and(|ordering| op.holds(ordering))
                })?
            }
            NodeKind::PropertyTrue(key) => {
                let literal = Literal::Property {
                    text: "true".into(),
                    number: None,
                    unit: None,
                };
                self.property(node, key, &|ordering| {
                    ordering(&literal) == Some(Ordering::Equal)
                })?
            }
            NodeKind::Smarts(pattern) => self.smarts(node, pattern)?,
            NodeKind::Host(kind, text) => match self.host(node, *kind, text, HostRole::Atoms)? {
                HostValue::Atoms(selection) => Bits::of_selection(&selection),
                HostValue::Points(_) => {
                    let (term, span) = self.term(node);
                    return Err(AnalysisError::new(
                        AnalysisErrorKind::HostPoints { span },
                        format!(
                            "The term {term:?} resolved to points. Use points only as a \"within\" reference."
                        ),
                    ));
                }
            },
        })
    }

    fn request(&self, role: HostRole) -> HostRequest<'a> {
        HostRequest {
            topology: self.topology,
            structure: self.structure,
            role,
        }
    }

    fn host(
        &self,
        node: &Node,
        kind: HostTermKind,
        text: &str,
        role: HostRole,
    ) -> Result<HostValue> {
        let (term, span) = self.term(node);
        let Some(resolver) = self.options.resolver else {
            return Err(AnalysisError::new(
                AnalysisErrorKind::NoResolver { span },
                format!("The term {term:?} needs a host resolver. None is set."),
            ));
        };
        let value = resolver
            .resolve(&HostTerm { kind, text }, self.request(role))
            .map_err(|source| host_error(&term, span.clone(), source))?;
        if let HostValue::Atoms(selection) = &value {
            if selection.ensure_compatible(self.topology).is_err() {
                return Err(AnalysisError::new(
                    AnalysisErrorKind::HostTopologyMismatch { span },
                    format!("The term {term:?} resolved to atoms of another topology layout."),
                ));
            }
        }
        Ok(value)
    }

    /// The points a resolver adds to a `within` reference that is not a host
    /// term.
    fn reference_points(&self, reference: &SelectionExpr) -> Result<ReferencePoints> {
        let Some(resolver) = self.options.resolver else {
            return Ok(ReferencePoints::default());
        };
        resolver
            .reference_points(reference, self.request(HostRole::Reference))
            .map_err(|source| {
                let (term, span) = self.term(&reference.root);
                host_error(&term, span, source)
            })
    }

    fn within(
        &mut self,
        node: &Node,
        distance: f64,
        unit: DistanceUnit,
        reference: &SelectionExpr,
    ) -> Result<Bits> {
        let view = self.requires_structure(node)?;
        let cutoff = match unit {
            DistanceUnit::Angstrom => Length::from_angstrom(distance),
            DistanceUnit::Nanometer => Length::from_nm(distance),
            DistanceUnit::Picometer => Length::from_pm(distance),
            DistanceUnit::Bohr => Length::from_bohr(distance),
        }
        .as_nm();
        let positions: &[Point3] = view.positions().values();
        let root = &reference.root;
        // Atoms the reference selects here are gridded for this structure;
        // host points carry their own grid, shared across structures.
        let (local, host): (Vec<Point3>, ReferencePoints) = match &root.kind {
            NodeKind::Host(kind, text) => {
                match self.host(root, *kind, text, HostRole::Reference)? {
                    HostValue::Atoms(selection) => (
                        selection
                            .indices()
                            .iter()
                            .filter_map(|index| positions.get(index.index()).copied())
                            .collect(),
                        ReferencePoints::default(),
                    ),
                    HostValue::Points(points) => (Vec::new(), points),
                }
            }
            _ => {
                let bits = self.node(root)?;
                let added = self.reference_points(reference)?;
                (
                    bits.ones()
                        .filter_map(|index| positions.get(index).copied())
                        .collect(),
                    added,
                )
            }
        };
        let cancelled = |source| self.cancelled(node, source);
        let grid = Grid::new(&local, cutoff, positions.len());
        let mut bits = self
            .marked(&|atoms, mark| {
                grid.mark(atoms.map(|index| (index, positions[index])), mark);
            })
            .map_err(cancelled)?;
        if !host.is_empty() {
            // Atoms already near a local reference atom need no second look.
            let grid = host.grid(cutoff);
            let near = &bits;
            let more = self
                .marked(&|atoms, mark| {
                    let pending = atoms.filter(|&index| !near.get(index));
                    grid.mark(pending.map(|index| (index, positions[index])), mark);
                })
                .map_err(cancelled)?;
            bits.or(&more);
        }
        Ok(bits)
    }

    /// The atoms `mark` marks, given contiguous ranges of all atoms. The
    /// ranges run as work items of the executor, when there is one and more
    /// than [`ATOMS_PER_WORK_ITEM`] atoms; they start at multiples of 64, so
    /// each marks its own words. Each range polls the run's cancellation as
    /// it goes, and stops early once it is requested.
    fn marked(&self, mark: &MarkRange<'_>) -> std::result::Result<Bits, Cancelled> {
        let len = self.len();
        let mut bits = Bits::empty(len);
        let executor = self.run.executor();
        let cancellation = self.run.cancellation();
        let items = executor
            .parallelism()
            .get()
            .min(len / ATOMS_PER_WORK_ITEM)
            .max(1);
        if items == 1 {
            let mut atoms = PolledAtoms::new(0..len, cancellation);
            mark(&mut atoms, &mut |index| bits.set(index));
            atoms.finish()?;
            return Ok(bits);
        }
        let start = |item: usize| (item * len / items / 64 * 64).min(len);
        let marked = (0..items).map(|_| Mutex::new(None)).collect::<Vec<_>>();
        executor.run(items, &|item| {
            let (first, end) = (
                start(item),
                if item + 1 == items {
                    len
                } else {
                    start(item + 1)
                },
            );
            let mut atoms = PolledAtoms::new(first..end, cancellation);
            let mut words = Bits::empty(end - first);
            mark(&mut atoms, &mut |index| words.set(index - first));
            let words = atoms.finish().map(|()| words);
            let previous = marked[item]
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .replace(words);
            assert!(
                previous.is_none(),
                "selection executor ran work item {item} twice"
            );
        });
        let marked = marked
            .into_iter()
            .enumerate()
            .map(|(item, words)| {
                words
                    .into_inner()
                    .unwrap_or_else(PoisonError::into_inner)
                    .unwrap_or_else(|| panic!("selection executor skipped work item {item}"))
            })
            .collect::<Vec<_>>();
        for (item, words) in marked.into_iter().enumerate() {
            let words = words?;
            let first = start(item) / 64;
            bits.words[first..first + words.words.len()].copy_from_slice(&words.words);
        }
        Ok(bits)
    }

    fn bonded(&self, inner: &Bits) -> Bits {
        let mut bits = Bits::empty(self.len());
        for index in inner.ones() {
            if let Some(neighbors) = self.topology.neighbors(AtomIndex::from_index(index)) {
                for neighbor in neighbors {
                    bits.set(neighbor.index());
                }
            }
        }
        bits
    }

    fn molecules_of(&self, classes: &[MoleculeClass]) -> Bits {
        let mut bits = Bits::empty(self.len());
        for molecule in self.topology.molecules() {
            if classes.contains(&molecule.class()) {
                for atom in molecule.atoms() {
                    bits.set(atom.index());
                }
            }
        }
        bits
    }

    fn flag(&mut self, node: &Node, flag: Flag) -> Result<Bits> {
        let len = self.len();
        let mut bits = Bits::empty(len);
        match flag {
            Flag::Hydrogen | Flag::Heavy => {
                for index in 0..len {
                    let hydrogen = self.element(index) == Some(Element::H);
                    if hydrogen == (flag == Flag::Hydrogen) {
                        bits.set(index);
                    }
                }
            }
            Flag::PolarHydrogen => {
                for index in 0..len {
                    if self
                        .topology
                        .is_polar_hydrogen(AtomIndex::from_index(index))
                    {
                        bits.set(index);
                    }
                }
            }
            Flag::Aromatic | Flag::Ring => {
                let installed = self.perception.is_some_and(|perception| {
                    if flag == Flag::Aromatic {
                        perception.aromaticity().is_some()
                    } else {
                        perception.rings().is_some()
                    }
                });
                // An empty topology selects nothing, perceived or not.
                if !installed && len > 0 {
                    return Err(self.missing_perception(node));
                }
                let Some(perception) = self.perception else {
                    return Ok(bits);
                };
                for index in 0..len {
                    let atom = AtomIndex::from_index(index);
                    let member = if flag == Flag::Aromatic {
                        perception
                            .aromaticity()
                            .is_some_and(|aromaticity| aromaticity.atom_is_aromatic(atom))
                    } else {
                        perception
                            .rings()
                            .is_some_and(|rings| rings.membership().atom_in_ring(atom))
                    };
                    if member {
                        bits.set(index);
                    }
                }
            }
            Flag::Protein => bits = self.molecules_of(&[MoleculeClass::Protein]),
            Flag::Nucleic => bits = self.molecules_of(&[MoleculeClass::Dna, MoleculeClass::Rna]),
            Flag::Water => bits = self.molecules_of(&[MoleculeClass::Water]),
            Flag::Ion => bits = self.molecules_of(&[MoleculeClass::Ion]),
            Flag::Ligand => bits = self.molecules_of(&[MoleculeClass::SmallMolecule]),
            Flag::Backbone | Flag::Sidechain => {
                let protein = self.molecules_of(&[MoleculeClass::Protein]);
                let nucleic = self.molecules_of(&[MoleculeClass::Dna, MoleculeClass::Rna]);
                let topology: &'a Topology = self.topology;
                let mut main_chain = Bits::empty(len);
                let mut amino_acid = Bits::empty(len);
                // The backbone roles of each distinct name, as a peptide and
                // as a nucleic-acid atom.
                type Roles = (Option<BackboneRole>, Option<BackboneRole>);
                let mut roles = HashMap::<&str, Roles>::new();
                for residue in topology.residues() {
                    let kind = residue.polymer_kind();
                    for &atom in residue.atoms() {
                        let index = atom.index();
                        // Backbone names are the label name, else the
                        // author name.
                        let Some(name) = polymer::atom_name(topology, atom) else {
                            if kind == Some(PolymerKind::Peptide) && protein.get(index) {
                                amino_acid.set(index);
                            }
                            continue;
                        };
                        let (peptide, nucleic_acid) = *roles.entry(name).or_insert_with(|| {
                            (
                                polymer::backbone_role(PolymerKind::Peptide, name),
                                polymer::backbone_role(PolymerKind::NucleicAcid, name),
                            )
                        });
                        match kind {
                            Some(PolymerKind::Peptide) if protein.get(index) => {
                                amino_acid.set(index);
                                if let Some(role) = peptide {
                                    main_chain.set(index);
                                    if flag == Flag::Backbone && !role.is_terminal() {
                                        bits.set(index);
                                    }
                                }
                            }
                            Some(PolymerKind::NucleicAcid)
                                if flag == Flag::Backbone
                                    && nucleic.get(index)
                                    && nucleic_acid.is_some() =>
                            {
                                bits.set(index);
                            }
                            _ => {}
                        }
                    }
                }
                if flag == Flag::Sidechain {
                    for index in amino_acid.ones() {
                        if main_chain.get(index) {
                            continue;
                        }
                        let on_main_chain = self.element(index) == Some(Element::H)
                            && topology
                                .neighbors(AtomIndex::from_index(index))
                                .is_some_and(|mut neighbors| {
                                    neighbors.any(|neighbor| main_chain.get(neighbor.index()))
                                });
                        if !on_main_chain {
                            bits.set(index);
                        }
                    }
                }
            }
        }
        Ok(bits)
    }

    fn smarts(&self, node: &Node, pattern: &str) -> Result<Bits> {
        let error = |source| {
            let (term, span) = self.term(node);
            AnalysisError::new(
                AnalysisErrorKind::SmartsMatch { span },
                format!("Cannot match the term {term:?}."),
            )
            .with_source(source)
        };
        let query = crate::smarts::parse_str(pattern, Default::default()).map_err(|source| {
            let (term, span) = self.term(node);
            AnalysisError::new(
                AnalysisErrorKind::InvalidSmarts { span },
                format!("The term {term:?} is not valid SMARTS."),
            )
            .with_source(source)
        })?;
        let empty;
        let perception = match self.perception {
            Some(perception) => perception,
            None => {
                empty = Perception::empty(self.topology);
                &empty
            }
        };
        // The perception was filtered to fit the topology, and an empty one
        // is the topology's own.
        let target = crate::substructure::PreparedTopologyTarget::new(self.topology, perception)
            .expect("the perception fits the topology");
        self.run
            .check()
            .map_err(|source| self.cancelled(node, source))?;
        let cancellation = self.run.cancellation();
        let mut bits = Bits::empty(self.len());
        let mut cancelled = None;
        target
            .visit(&query, self.options.smarts, |matched| {
                // Each match costs more than a poll.
                if let Err(source) = Cancellation::poll(cancellation) {
                    cancelled = Some(source);
                    return ControlFlow::Break(());
                }
                for &atom in matched.atoms() {
                    bits.set(atom.index());
                }
                ControlFlow::Continue(())
            })
            .map_err(error)?;
        match cancelled {
            Some(source) => Err(self.cancelled(node, source)),
            None => Ok(bits),
        }
    }

    /// Evaluates a field term: `test(present, compare)` decides one entity,
    /// where `compare` orders the entity's value against a literal.
    fn field(
        &mut self,
        node: &Node,
        field: &Field,
        test: impl Fn(bool, Compare<'_>) -> bool,
    ) -> Result<Bits> {
        let len = self.len();
        let mut bits = Bits::empty(len);
        let topology: &'a Topology = self.topology;
        match field {
            Field::Property(key) => {
                return self.property(node, key, &|compare| test(true, compare));
            }
            Field::Index => {
                for index in 0..len {
                    if decide(&test, Some(Value::Integer(index as i64))) {
                        bits.set(index);
                    }
                }
            }
            Field::Element | Field::Charge | Field::Isotope => {
                for (index, atom) in topology.atoms() {
                    let value = match field {
                        Field::Element => Some(Value::Element(atom.element())),
                        Field::Charge => Some(Value::Integer(i64::from(atom.formal_charge()))),
                        _ => atom
                            .isotope()
                            .map(|isotope| Value::Integer(i64::from(isotope.get()))),
                    };
                    if decide(&test, value) {
                        bits.set(index.index());
                    }
                }
            }
            Field::Name | Field::LabelName => {
                // `name` reads the author atom name, else the label one;
                // `label_name` the label one alone. Atoms without a name
                // match nothing.
                let label = matches!(field, Field::LabelName);
                let name = |atom: AtomIndex| {
                    if label {
                        topology.label_atom_name(atom)
                    } else {
                        topology
                            .author_atom_name(atom)
                            .or_else(|| topology.label_atom_name(atom))
                    }
                };
                self.names(&mut bits, name, |name| {
                    decide(&test, Some(Value::Text(name)))
                });
            }
            Field::BFactor | Field::Occupancy => {
                let view = self.requires_structure(node)?;
                let values = if matches!(field, Field::BFactor) {
                    view.b_factors()
                } else {
                    view.occupancies()
                };
                // Literals of B factors are in square ångströms; stored values
                // are in nm².
                let factor = if matches!(field, Field::BFactor) {
                    Area::from_angstrom2(1.0).as_nm2()
                } else {
                    1.0
                };
                if let Some(values) = values {
                    for (index, value) in values.iter().enumerate() {
                        let value = value.map(Value::Real);
                        if decide_scaled(&test, value, factor) {
                            bits.set(index);
                        }
                    }
                }
            }
            Field::ResName
            | Field::ResId
            | Field::LabelResId
            | Field::ResClass
            | Field::Chain
            | Field::LabelChain => {
                for residue in topology.residues() {
                    let value = match field {
                        Field::ResName => Some(Value::Text(residue.name())),
                        Field::ResId => match residue.author_seq_id() {
                            Some(text) => text
                                .trim()
                                .parse::<i64>()
                                .ok()
                                .map(|number| Value::ResId(number, residue.insertion_code())),
                            None => residue
                                .label_seq_id()
                                .map(|number| Value::ResId(i64::from(number), None)),
                        },
                        Field::LabelResId => residue
                            .label_seq_id()
                            .map(|number| Value::Integer(i64::from(number))),
                        Field::ResClass => Some(Value::ResidueClass(residue.class())),
                        Field::Chain => {
                            let chain = residue.chain();
                            Some(Value::Text(chain.author_id().unwrap_or(chain.label_id())))
                        }
                        _ => Some(Value::Text(residue.chain().label_id())),
                    };
                    if decide(&test, value) {
                        Self::residue_atoms(residue, &mut bits);
                    }
                }
            }
            Field::MolClass | Field::Molecule | Field::UniqueMolecule => {
                let unique =
                    matches!(field, Field::UniqueMolecule).then(|| topology.unique_molecules());
                for molecule in topology.molecules() {
                    let value = match (field, &unique) {
                        (Field::MolClass, _) => Value::MoleculeClass(molecule.class()),
                        (_, Some(unique)) => Value::Integer(index_value(
                            unique
                                .class_of(molecule.index())
                                .expect("every molecule has a unique-molecule class"),
                        )),
                        _ => Value::Integer(index_value(molecule.index())),
                    };
                    if decide(&test, Some(value)) {
                        for atom in molecule.atoms() {
                            bits.set(atom.index());
                        }
                    }
                }
            }
        }
        Ok(bits)
    }

    /// Evaluates a property term against the one scope holding `key`.
    fn property(
        &self,
        node: &Node,
        key: &PropertyKey,
        test: &dyn Fn(Compare<'_>) -> bool,
    ) -> Result<Bits> {
        let len = self.len();
        let topology: &'a Topology = self.topology;
        let structure_column = self
            .structure
            .and_then(|view| view.payload().properties().atoms().get(key));
        let topology_column = topology.properties().atoms().get(key);
        let (term, span) = self.term(node);
        let column = match (structure_column, topology_column) {
            (None, None) => {
                return Err(AnalysisError::new(
                    AnalysisErrorKind::UnknownProperty { span },
                    format!("No atom property {key:?} is defined."),
                ))
            }
            (Some(_), Some(_)) => {
                return Err(AnalysisError::new(
                    AnalysisErrorKind::AmbiguousProperty { span },
                    format!(
                        "Both the structure and the topology define the atom property {key:?}."
                    ),
                ))
            }
            (Some(column), None) | (None, Some(column)) => column,
        };
        let mut bits = Bits::empty(len);
        let mismatch = std::cell::Cell::new(false);
        for index in 0..len {
            let Some(cell) = cell(column, index) else {
                continue;
            };
            let compare = |literal: &Literal| -> Option<Ordering> {
                let ordering = compare_property(cell, literal);
                if ordering.is_none() {
                    mismatch.set(true);
                }
                ordering.flatten()
            };
            if test(&compare) {
                bits.set(index);
            }
        }
        if mismatch.get() {
            return Err(AnalysisError::new(
                AnalysisErrorKind::PropertyType { span },
                format!("The value in the term {term:?} does not fit the property {key:?}."),
            ));
        }
        Ok(bits)
    }
}

/// One property cell: its value and, for a real column, its unit.
#[derive(Debug, Clone, Copy)]
enum Cell<'a> {
    Bool(bool),
    Int(i64),
    Real(f64, PropertyUnit),
    Text(&'a str),
}

fn cell(column: &PropertyColumn, index: usize) -> Option<Cell<'_>> {
    match column {
        PropertyColumn::Bool(values) => values.get(index).copied().flatten().map(Cell::Bool),
        PropertyColumn::Int(values) => values.get(index).copied().flatten().map(Cell::Int),
        PropertyColumn::Real { unit, values } => values
            .get(index)
            .copied()
            .flatten()
            .map(|value| Cell::Real(value, *unit)),
        PropertyColumn::String(values) => values
            .get(index)
            .and_then(|value| value.as_deref())
            .map(Cell::Text),
    }
}

/// Orders a property cell against a literal: `None` when the literal cannot
/// apply to the column's type, `Some(None)` when the values are unordered.
fn compare_property(cell: Cell<'_>, literal: &Literal) -> Option<Option<Ordering>> {
    let Literal::Property { text, number, unit } = literal else {
        return None;
    };
    match cell {
        Cell::Bool(value) => {
            if unit.is_some() {
                return None;
            }
            let literal = match text.as_str() {
                "true" => true,
                "false" => false,
                _ => return None,
            };
            Some(Some(value.cmp(&literal)))
        }
        Cell::Int(value) => {
            let number = (*number)?;
            if unit.is_some() {
                return None;
            }
            // An integer literal compares exactly; `f64` cannot hold every
            // `i64` above 2^53.
            Some(Some(match text.parse::<i64>() {
                Ok(literal) => value.cmp(&literal),
                Err(_) => compare_integer_real(value, number),
            }))
        }
        Cell::Real(value, column_unit) => {
            let number = (*number)?;
            let number = match unit {
                Some((unit, _)) => number * unit.conversion_factor_to(column_unit)?,
                None => number,
            };
            Some(value.partial_cmp(&number))
        }
        Cell::Text(value) => {
            if unit.is_some() {
                return None;
            }
            Some(Some(value.cmp(text.as_str())))
        }
    }
}

/// Orders an integer against a finite real number exactly.
fn compare_integer_real(value: i64, number: f64) -> Ordering {
    // 2^63 is exact in `f64`; every `i64` lies below it and at or above -2^63.
    const LIMIT: f64 = 9_223_372_036_854_775_808.0;
    if number >= LIMIT {
        return Ordering::Less;
    }
    if number < -LIMIT {
        return Ordering::Greater;
    }
    let floor = number.floor();
    // In range and integral, so the conversion is exact.
    match value.cmp(&(floor as i64)) {
        Ordering::Equal if floor < number => Ordering::Less,
        ordering => ordering,
    }
}

/// A position as an integer field value; positions of in-memory entities fit.
fn index_value(index: usize) -> i64 {
    i64::try_from(index).expect("entity positions fit in i64")
}

fn decide(test: &impl Fn(bool, Compare<'_>) -> bool, value: Option<Value<'_>>) -> bool {
    decide_scaled(test, value, 1.0)
}

/// Decides one entity whose real literals are scaled by `factor` into the
/// stored unit first.
fn decide_scaled(
    test: &impl Fn(bool, Compare<'_>) -> bool,
    value: Option<Value<'_>>,
    factor: f64,
) -> bool {
    let Some(value) = value else {
        return false;
    };
    test(true, &|literal| compare(value, literal, factor))
}

fn compare(value: Value<'_>, literal: &Literal, factor: f64) -> Option<Ordering> {
    match (value, literal) {
        (Value::Integer(value), Literal::Integer(literal)) => Some(value.cmp(literal)),
        (Value::Real(value), Literal::Real { value: literal, .. }) => {
            value.partial_cmp(&(literal * factor))
        }
        (Value::Text(value), Literal::Text(literal)) => Some(value.cmp(literal.as_str())),
        (Value::Element(value), Literal::Element(literal)) => Some(value.cmp(literal)),
        (
            Value::ResId(number, code),
            Literal::ResId {
                number: literal,
                insertion_code,
            },
        ) => Some(
            number
                .cmp(literal)
                .then_with(|| code.cmp(&insertion_code.as_deref())),
        ),
        (Value::ResidueClass(value), Literal::ResidueClass(literal)) => {
            Some(if value == *literal {
                Ordering::Equal
            } else {
                Ordering::Less
            })
        }
        (Value::MoleculeClass(value), Literal::MoleculeClass(literal)) => {
            Some(if value == *literal {
                Ordering::Equal
            } else {
                Ordering::Less
            })
        }
        _ => None,
    }
}

/// Whether the value `compare` orders matches one value of a list.
fn value_matches(candidate: &ValueMatch, compare: Compare<'_>) -> bool {
    match candidate {
        ValueMatch::Exact(literal) => {
            compare(literal).is_some_and(|ordering| ordering == Ordering::Equal)
        }
        ValueMatch::Range(low, high) => {
            compare(low).is_some_and(|ordering| ordering != Ordering::Less)
                && compare(high).is_some_and(|ordering| ordering != Ordering::Greater)
        }
    }
}

/// Whether evaluating `node` cannot fail, other than by cancellation, so
/// skipping it where its atoms cannot change the result changes nothing.
fn cannot_fail(node: &Node) -> bool {
    match &node.kind {
        NodeKind::All | NodeKind::None => true,
        NodeKind::And(operands) | NodeKind::Or(operands) => operands.iter().all(cannot_fail),
        NodeKind::Not(inner) | NodeKind::Expand { inner, .. } | NodeKind::Bonded(inner) => {
            cannot_fail(inner)
        }
        // Chemistry flags need perception.
        NodeKind::Flag(flag) => !matches!(flag, Flag::Aromatic | Flag::Ring),
        // Properties need one scope and a type; site values need a structure.
        NodeKind::Match { field, .. } | NodeKind::Compare { field, .. } => !matches!(
            field,
            Field::Property(_) | Field::BFactor | Field::Occupancy
        ),
        NodeKind::Within { .. }
        | NodeKind::PropertyTrue(_)
        | NodeKind::Smarts(_)
        | NodeKind::Host(..) => false,
    }
}

/// A value list of a field whose literals are totally ordered, as sorted,
/// disjoint, inclusive ranges, so an entity's value is found by binary
/// search rather than tried against every value.
#[derive(Debug)]
struct ValueRanges<'n> {
    ranges: Vec<(&'n Literal, &'n Literal)>,
}

impl<'n> ValueRanges<'n> {
    /// The ranges of `values`, or `None` when their literals have no total
    /// order: classes, and properties, whose type each cell decides.
    fn new(values: &'n [ValueMatch]) -> Option<Self> {
        let mut ranges = values
            .iter()
            .map(|value| match value {
                ValueMatch::Exact(literal) => (literal, literal),
                ValueMatch::Range(low, high) => (low, high),
            })
            .collect::<Vec<_>>();
        let (first, _) = ranges.first()?;
        if ranges
            .iter()
            .any(|&(low, high)| order(first, low).is_none() || order(first, high).is_none())
        {
            return None;
        }
        let order = |a: &Literal, b: &Literal| order(a, b).expect("literals of one order");
        // A range whose low end lies above its high end matches nothing.
        ranges.retain(|&(low, high)| order(low, high) != Ordering::Greater);
        ranges.sort_by(|a, b| order(a.0, b.0));
        let mut merged = Vec::<(&Literal, &Literal)>::with_capacity(ranges.len());
        for (low, high) in ranges {
            match merged.last_mut() {
                Some((_, end)) if order(low, end) != Ordering::Greater => {
                    if order(high, end) == Ordering::Greater {
                        *end = high;
                    }
                }
                _ => merged.push((low, high)),
            }
        }
        Some(Self { ranges: merged })
    }

    /// Whether the value `compare` orders lies in a range.
    fn contains(&self, compare: Compare<'_>) -> bool {
        // The first range whose high end is not below the value.
        let at = self
            .ranges
            .partition_point(|&(_, high)| compare(high) == Some(Ordering::Greater));
        self.ranges.get(at).is_some_and(|&(low, high)| {
            compare(low).is_some_and(|ordering| ordering != Ordering::Less)
                && compare(high).is_some_and(|ordering| ordering != Ordering::Greater)
        })
    }

    /// The dense atoms below `len` in ranges of integer indices.
    fn indices(&self, len: usize) -> Bits {
        let mut bits = Bits::empty(len);
        for &(low, high) in &self.ranges {
            let (&Literal::Integer(low), &Literal::Integer(high)) = (low, high) else {
                continue;
            };
            if high < 0 {
                continue;
            }
            let start = usize::try_from(low.max(0)).unwrap_or(usize::MAX);
            let end = usize::try_from(high).map_or(usize::MAX, |high| high.saturating_add(1));
            bits.set_range(start..end);
        }
        bits
    }
}

/// The order of two literals of a totally ordered kind, the order that
/// [`compare`] places values in; `None` for other kinds or mixed kinds.
fn order(a: &Literal, b: &Literal) -> Option<Ordering> {
    match (a, b) {
        (Literal::Integer(a), Literal::Integer(b)) => Some(a.cmp(b)),
        (Literal::Text(a), Literal::Text(b)) => Some(a.cmp(b)),
        (Literal::Element(a), Literal::Element(b)) => Some(a.cmp(b)),
        (
            Literal::ResId {
                number: a,
                insertion_code: a_code,
            },
            Literal::ResId {
                number: b,
                insertion_code: b_code,
            },
        ) => Some(
            a.cmp(b)
                .then_with(|| a_code.as_deref().cmp(&b_code.as_deref())),
        ),
        _ => None,
    }
}

#[cfg(test)]
mod tests;
