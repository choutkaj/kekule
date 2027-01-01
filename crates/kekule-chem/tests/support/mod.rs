//! Fixture access shared by the integration test binaries.
#![allow(dead_code)]

use kekule_core::molecule::AtomRadical;
use kekule_core::molecule::ImplicitHydrogens;
use kekule_core::stereo::StereoGroupId;
use kekule_core::topology::BondIndex;
use std::collections::BTreeMap;
use std::sync::Arc;

use kekule_chem::diagnostics::ChemistryError;
use kekule_chem::normalization::{canonicalize_molecule_for_publication, NormalizationReport};
use kekule_chem::perception::Perceived;
use kekule_chem::perception::Perception;
use kekule_chem::smiles;
use kekule_chem::stereo::marks::BondMark;
use kekule_core::stereo::StereoElementId;
use kekule_core::{
    math::Point3,
    molecule::{Atom, BondOrder, Element},
    stereo::{StereoCarrier, StereoElement, StereoElementKind, StereoGroup},
    structure::Positions,
    topology::{AtomIndex, Topology, TopologyEditor},
};

/// Reads one SMILES record as one topology. Perception is not run.
pub(crate) fn read_smiles(input: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    Ok(smiles::read(input)?)
}

/// Applies a structural edit to a published test topology in place, without
/// publication's checks.
pub(crate) fn edit<R>(molecule: &mut Topology, edit: impl FnOnce(&mut TopologyEditor) -> R) -> R {
    let mut editor = molecule.clone().into_editor();
    let result = edit(&mut editor);
    *molecule = editor.into_unchecked();
    result
}

/// Like [`read_smiles`], with the whole read.
pub(crate) fn read_smiles_with_report(
    input: &str,
) -> Result<smiles::SmilesRead, Box<dyn std::error::Error>> {
    Ok(smiles::read_record(input)?)
}

/// The molecule of one SMILES record and its perception.
pub(crate) fn perceived_smiles(source: &str) -> (Topology, Perception) {
    let molecule = read_smiles(source).unwrap_or_else(|error| panic!("{source} reads: {error}"));
    let perception = Perception::perceive(&molecule).unwrap();
    (molecule, perception)
}

/// Positions in angstrom.
pub(crate) fn positions(points: Vec<Point3>) -> Positions {
    Positions::from_angstrom(points).expect("finite test positions")
}

/// A topology of a copy of each of `molecules` whose atoms take indices in
/// `order`: pairs of an index into `molecules` and an atom index of that
/// molecule. Bonds follow in molecule order, then stereo elements and groups.
/// No hierarchy or perception is copied.
pub(crate) fn ordered_topology(molecules: &[Arc<Topology>], order: &[(usize, u32)]) -> Topology {
    let order = order
        .iter()
        .map(|&(molecule, atom)| (molecule, AtomIndex::new(atom)))
        .collect::<Vec<_>>();
    let sources = molecules
        .iter()
        .map(|molecule| &**molecule)
        .collect::<Vec<_>>();
    let mut editor = TopologyEditor::new();
    let maps = copy_atoms(&mut editor, &sources, &order);
    for (source, atoms) in sources.iter().zip(&maps) {
        copy_bonds_and_stereo(&mut editor, source, atoms, false);
    }
    editor.finish().unwrap().0
}

/// Adds the atoms of `sources` to `editor` in `order` and returns, for each
/// source, the map from its atoms to the editor's.
fn copy_atoms(
    editor: &mut TopologyEditor,
    sources: &[&Topology],
    order: &[(usize, AtomIndex)],
) -> Vec<BTreeMap<AtomIndex, AtomIndex>> {
    let mut maps = vec![BTreeMap::new(); sources.len()];
    for &(source, atom) in order {
        let new = editor
            .add_atom(sources[source].atom(atom).unwrap().clone())
            .unwrap();
        maps[source].insert(atom, new);
    }
    for (source, map) in sources.iter().zip(&maps) {
        assert_eq!(
            map.len(),
            source.atom_count(),
            "order names every atom once"
        );
    }
    maps
}

/// Copies the bonds, stereo elements, and stereo groups of `source` into
/// `editor` through the atom map `atoms`, with bonds in reverse order and
/// swapped endpoints when `shuffle` is set.
fn copy_bonds_and_stereo(
    editor: &mut TopologyEditor,
    source: &Topology,
    atoms: &BTreeMap<AtomIndex, AtomIndex>,
    shuffle: bool,
) {
    let mut bonds = BTreeMap::new();
    let mut source_bonds = source.bonds().collect::<Vec<_>>();
    if shuffle {
        source_bonds.reverse();
    }
    for (old, bond) in source_bonds {
        let (a, b) = if shuffle {
            (bond.b(), bond.a())
        } else {
            (bond.a(), bond.b())
        };
        let new = editor.add_bond(atoms[&a], atoms[&b], bond.order()).unwrap();
        bonds.insert(old, new);
    }
    let carrier = |carrier: StereoCarrier| match carrier {
        StereoCarrier::Atom(id) => StereoCarrier::Atom(atoms[&id]),
        other => other,
    };
    let mut elements = BTreeMap::new();
    for (old, element) in source.stereo_elements() {
        let mut kind = element.kind.clone();
        match &mut kind {
            StereoElementKind::Tetrahedral(value) => {
                value.center = atoms[&value.center];
                value.carriers = value.carriers.map(carrier);
            }
            StereoElementKind::DoubleBond(value) => {
                value.bond = bonds[&value.bond];
                value.left = atoms[&value.left];
                value.right = atoms[&value.right];
                value.left_carrier = carrier(value.left_carrier);
                value.right_carrier = carrier(value.right_carrier);
            }
            StereoElementKind::Axis(value) => {
                value.axis = bonds[&value.axis];
                value.carriers = value.carriers.map(carrier);
            }
            other => unimplemented!("support cannot remap {other:?}"),
        }
        let new = editor.add_stereo_element(StereoElement::new(kind)).unwrap();
        elements.insert(old, new);
    }
    for (_, group) in source.stereo_groups() {
        editor
            .add_stereo_group(StereoGroup::new(
                group.kind,
                group.members.iter().map(|id| elements[id]).collect(),
            ))
            .unwrap();
    }
}

/// The CIP descriptors of the perceived `source` in the validation suite's
/// notation: each at the one-based number of its center, or of both ends of
/// a double bond, cumulene or allene, in atom order.
pub(crate) fn cip_atom_labels(source: &str) -> String {
    let (molecule, mut perception) = perceived_smiles(source);
    kekule_chem::stereo::cip::assign_cip_descriptors(&molecule, &mut perception).unwrap();
    let cip = perception.cip().unwrap();
    let mut labels = Vec::new();
    for (id, element) in molecule.stereo_elements() {
        let Some(descriptor) = cip.cip_descriptor(id) else {
            continue;
        };
        let atoms = match &element.kind {
            StereoElementKind::Tetrahedral(stereo) => vec![stereo.center],
            StereoElementKind::DoubleBond(stereo) => vec![stereo.left, stereo.right],
            StereoElementKind::Allene(stereo) => vec![stereo.left, stereo.right],
            other => unimplemented!("support cannot label {other:?}"),
        };
        labels.extend(atoms.into_iter().map(|atom| (atom.index() + 1, descriptor)));
    }
    labels.sort_by_key(|(atom, _)| *atom);
    labels
        .iter()
        .map(|(atom, descriptor)| format!("{atom}{descriptor}"))
        .collect::<Vec<_>>()
        .join(" ")
}

/// Rebuilds `molecule` with a seeded atom permutation, reversed bond order and
/// swapped bond endpoints, remapping every stereo element and group. Odd seeds
/// also leave deleted draft atoms behind so tombstones cannot leak into
/// numbering-dependent results. Returns the copy and, for every source atom
/// index, the corresponding atom of the copy. Perception is not copied.
pub(crate) fn renumbered(molecule: &Topology, seed: u64) -> (Topology, Vec<AtomIndex>) {
    let mut order = molecule
        .atom_indices()
        .map(|atom| (0, atom))
        .collect::<Vec<_>>();
    let mut state = seed;
    for index in (1..order.len()).rev() {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        order.swap(index, (state >> 33) as usize % (index + 1));
    }
    let mut editor = TopologyEditor::new();
    if seed % 2 == 1 {
        let carbon = Atom::new(Element::from_symbol("C").unwrap());
        let left = editor.add_atom(carbon.clone()).unwrap();
        let right = editor.add_atom(carbon).unwrap();
        editor.add_bond(left, right, BondOrder::Single).unwrap();
        editor.remove_atom(left).unwrap();
        editor.remove_atom(right).unwrap();
    }
    let maps = copy_atoms(&mut editor, &[molecule], &order);
    copy_bonds_and_stereo(&mut editor, molecule, &maps[0], true);
    let (copy, published) = editor.finish().unwrap();
    let mapping = molecule
        .atom_indices()
        .map(|old| published.atom(maps[0][&old]).unwrap())
        .collect();
    (copy, mapping)
}

/// Where a stereo descriptor applies: a center atom, or the endpoints of a
/// stereogenic double bond or axis as sorted atom indices.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum StereoFocus {
    Atom(usize),
    Bond(usize, usize),
}

impl StereoFocus {
    pub(crate) fn mapped(self, mapping: &[AtomIndex]) -> Self {
        self.try_map(|atom| Some(mapping[atom].index())).unwrap()
    }

    /// Maps every focus atom index, or returns `None` if one has no image.
    pub(crate) fn try_map(self, atom: impl Fn(usize) -> Option<usize>) -> Option<Self> {
        Some(match self {
            Self::Atom(center) => Self::Atom(atom(center)?),
            Self::Bond(left, right) => Self::bond(atom(left)?, atom(right)?),
        })
    }

    fn bond(left: usize, right: usize) -> Self {
        Self::Bond(left.min(right), left.max(right))
    }
}

/// Assigns CIP descriptors into a molecule's perception and keys them by
/// focus.
pub(crate) fn cip_labels(
    molecule: &Topology,
    perception: &mut Perception,
) -> BTreeMap<StereoFocus, String> {
    try_cip_labels(molecule, perception)
        .unwrap_or_else(|error| panic!("CIP assignment failed: {error}"))
}

/// Like [`cip_labels`], but reports a failed assignment instead of panicking.
pub(crate) fn try_cip_labels(
    molecule: &Topology,
    perception: &mut Perception,
) -> Result<BTreeMap<StereoFocus, String>, String> {
    let report = kekule_chem::stereo::cip::assign_cip_descriptors(molecule, perception)
        .map_err(|error| format!("{error:?}"))?;
    Ok(report
        .assigned
        .iter()
        .map(|assignment| {
            let element = molecule.stereo_element(assignment.element).unwrap();
            let focus = match &element.kind {
                StereoElementKind::Tetrahedral(value) => StereoFocus::Atom(value.center.index()),
                StereoElementKind::DoubleBond(value) => {
                    StereoFocus::bond(value.left.index(), value.right.index())
                }
                StereoElementKind::Axis(value) => {
                    let axis = molecule.bond(value.axis).unwrap();
                    StereoFocus::bond(axis.a().index(), axis.b().index())
                }
                other => unimplemented!("support cannot focus {other:?}"),
            };
            (focus, format!("{:?}", assignment.descriptor))
        })
        .collect())
}

/// One chain as its topology view reports it.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct ChainRecord {
    pub(crate) id: kekule_core::topology::ChainIndex,
    pub(crate) label_id: String,
    pub(crate) author_id: Option<String>,
    pub(crate) residues: Vec<kekule_core::topology::ResidueIndex>,
}

/// One residue as its topology view reports it.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct ResidueRecord {
    pub(crate) id: kekule_core::topology::ResidueIndex,
    pub(crate) chain: kekule_core::topology::ChainIndex,
    pub(crate) name: String,
    pub(crate) class: kekule_core::topology::ResidueClass,
    pub(crate) label_comp_id: Option<String>,
    pub(crate) author_comp_id: Option<String>,
    pub(crate) label_seq_id: Option<i32>,
    pub(crate) author_seq_id: Option<String>,
    pub(crate) insertion_code: Option<String>,
    pub(crate) atoms: Vec<AtomIndex>,
}

/// One atom's place in the hierarchy: its residue and its label and author
/// names.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct AtomRecord {
    pub(crate) atom: AtomIndex,
    pub(crate) residue: Option<kekule_core::topology::ResidueIndex>,
    pub(crate) label_name: Option<String>,
    pub(crate) author_name: Option<String>,
}

/// Every chain, residue, and atom name of a topology, for comparing the
/// hierarchies of two topologies.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct HierarchyRecord {
    pub(crate) chains: Vec<ChainRecord>,
    pub(crate) residues: Vec<ResidueRecord>,
    pub(crate) atoms: Vec<AtomRecord>,
}

pub(crate) fn chain_record(chain: kekule_core::topology::ChainView<'_>) -> ChainRecord {
    ChainRecord {
        id: chain.index(),
        label_id: chain.label_id().to_owned(),
        author_id: chain.author_id().map(str::to_owned),
        residues: chain.residues().map(|residue| residue.index()).collect(),
    }
}

pub(crate) fn residue_record(residue: kekule_core::topology::ResidueView<'_>) -> ResidueRecord {
    ResidueRecord {
        id: residue.index(),
        chain: residue.chain().index(),
        name: residue.name().to_owned(),
        class: residue.class(),
        label_comp_id: residue.label_comp_id().map(str::to_owned),
        author_comp_id: residue.author_comp_id().map(str::to_owned),
        label_seq_id: residue.label_seq_id(),
        author_seq_id: residue.author_seq_id().map(str::to_owned),
        insertion_code: residue.insertion_code().map(str::to_owned),
        atoms: residue.atom_indices().to_vec(),
    }
}

pub(crate) fn atom_record(topology: &Topology, atom: AtomIndex) -> AtomRecord {
    AtomRecord {
        atom,
        residue: topology.residue_of(atom).map(|residue| residue.index()),
        label_name: topology.label_atom_name(atom).map(str::to_owned),
        author_name: topology.author_atom_name(atom).map(str::to_owned),
    }
}

pub(crate) fn hierarchy_record(topology: &Topology) -> HierarchyRecord {
    HierarchyRecord {
        chains: topology.chains().map(chain_record).collect(),
        residues: topology.residues().map(residue_record).collect(),
        atoms: topology
            .atom_indices()
            .map(|atom| atom_record(topology, atom))
            .collect(),
    }
}

// Test-only re-encoding of focused source fixtures. No chemistry is generated.

/// The messages of `issues`, in order.
pub(crate) fn issue_messages(issues: &[kekule_core::diagnostics::Issue]) -> Vec<String> {
    issues
        .iter()
        .map(|issue| issue.message().to_owned())
        .collect()
}

/// `error` and every error of its `source()` chain as consecutive sentences,
/// as an application writes them: empty texts and a cause whose text repeats
/// the previous one are skipped, and each sentence starts upper case and ends
/// with a full stop.
pub(crate) fn error_chain(error: &(dyn std::error::Error + 'static)) -> String {
    let mut chain = String::new();
    let mut previous: Option<String> = None;
    let mut next = Some(error);
    while let Some(error) = next {
        next = error.source();
        let text = error.to_string();
        let text = text.trim();
        if text.is_empty() || previous.as_deref() == Some(text) {
            continue;
        }
        if previous.is_some() {
            chain.push(' ');
        }
        let mut characters = text.chars();
        if let Some(first) = characters.next() {
            chain.extend(first.to_uppercase());
            chain.push_str(characters.as_str());
        }
        if !text.ends_with(['.', '!', '?']) {
            chain.push('.');
        }
        previous = Some(text.to_owned());
    }
    chain
}

/// The kind and message of an edit failure: the two parts its equality
/// compares.
pub(crate) fn edit_failure(
    error: &kekule_core::diagnostics::EditError,
) -> (kekule_core::diagnostics::EditErrorKind, String) {
    (error.kind().clone(), error.to_string())
}

/// `result` with its failure as [`edit_failure`] gives it.
pub(crate) fn edit_result<T>(
    result: Result<T, kekule_core::diagnostics::EditError>,
) -> Result<T, (kekule_core::diagnostics::EditErrorKind, String)> {
    result.map_err(|error| edit_failure(&error))
}

/// An edit failure of invalid dense per-atom state (positions, velocities,
/// forces, per-atom scalars), with the message such a failure writes.
///
/// # Panics
///
/// For a kind that is not a dense-array failure.
pub(crate) fn dense_array_failure(
    kind: kekule_core::diagnostics::EditErrorKind,
) -> (kekule_core::diagnostics::EditErrorKind, String) {
    use kekule_core::diagnostics::EditErrorKind;
    let message = match &kind {
        EditErrorKind::IndexOutOfRange(error) => error.to_string(),
        EditErrorKind::LengthMismatch(error) => error.to_string(),
        EditErrorKind::NonFinite { index: Some(index) } => {
            format!("The value in row {index} is not finite.")
        }
        other => panic!("{other:?} is not a dense-array failure"),
    };
    (kind, message)
}

/// Whether `error` is a failure of invalid dense per-atom state, with the
/// message such a failure writes.
pub(crate) fn is_dense_array_failure(error: &kekule_core::diagnostics::EditError) -> bool {
    use kekule_core::diagnostics::EditErrorKind;
    matches!(
        error.kind(),
        EditErrorKind::IndexOutOfRange(_)
            | EditErrorKind::LengthMismatch(_)
            | EditErrorKind::NonFinite { index: Some(_) }
    ) && edit_failure(error) == dense_array_failure(error.kind().clone())
}

/// `text` with its first letter in upper case.
pub(crate) fn capitalized(text: impl std::fmt::Display) -> String {
    let text = text.to_string();
    let mut characters = text.chars();
    match characters.next() {
        Some(first) => first.to_uppercase().chain(characters).collect(),
        None => text,
    }
}

/// A rejected selection, by its kind, with the message a selection writes.
///
/// # Panics
///
/// For a kind that is not a selection failure.
pub(crate) fn selection_failure(
    kind: kekule_core::diagnostics::EditErrorKind,
) -> (kekule_core::diagnostics::EditErrorKind, String) {
    use kekule_core::diagnostics::EditErrorKind;
    let message = match &kind {
        EditErrorKind::TopologyMismatch(mismatch) => mismatch.to_string(),
        EditErrorKind::MissingMolecule(index) => {
            format!("Molecule {index} is not in the topology.")
        }
        EditErrorKind::MissingAtom(atom) => {
            format!("{} is not in the topology.", capitalized(atom))
        }
        EditErrorKind::MissingBond(bond) => {
            format!("{} is not in the topology.", capitalized(bond))
        }
        EditErrorKind::MissingChain(chain) => {
            format!("{} is not in the topology.", capitalized(chain))
        }
        EditErrorKind::MissingResidue(residue) => {
            format!("{} is not in the topology.", capitalized(residue))
        }
        EditErrorKind::UnsortedAtom(atom) => format!(
            "{} is out of order or repeated in the selection.",
            capitalized(atom)
        ),
        EditErrorKind::AtomMaskLength { expected, actual } => {
            format!("The atom mask has {actual} words, but the topology needs {expected}.")
        }
        other => panic!("{other:?} is not a selection failure"),
    };
    (kind, message)
}

pub(crate) fn perceive(molecule: &Topology) -> Result<Perception, Box<dyn std::error::Error>> {
    Ok(Perception::perceive(molecule)?)
}

pub(crate) fn ring_molecule(
    symbols: &[&str],
    orders: &[BondOrder],
) -> (Topology, Vec<AtomIndex>, Vec<BondIndex>) {
    assert_eq!(symbols.len(), orders.len());
    let mut mol = TopologyEditor::new();
    let atoms = symbols
        .iter()
        .map(|symbol| {
            mol.add_atom(Atom::new(
                Element::from_symbol(symbol).expect("test element should be available"),
            ))
            .expect("atom identifier capacity")
        })
        .collect::<Vec<_>>();
    let mut bonds = Vec::new();
    for index in 0..atoms.len() {
        let next = (index + 1) % atoms.len();
        bonds.push(
            mol.add_bond(atoms[index], atoms[next], orders[index])
                .expect("ring bond should be valid"),
        );
    }
    (mol.finish().expect("ring molecule").0, atoms, bonds)
}

pub(crate) fn tetrahedral_marked_graph() -> (TopologyEditor, AtomIndex, Vec<AtomIndex>, BondIndex) {
    let mut mol = TopologyEditor::new();
    let center = mol.add_atom(carbon()).expect("atom identifier capacity");
    let carriers = ["F", "Cl", "Br", "I"]
        .into_iter()
        .map(element_atom)
        .map(|atom| mol.add_atom(atom).expect("atom identifier capacity"))
        .collect::<Vec<_>>();
    let mut bonds = Vec::new();
    for carrier in &carriers {
        bonds.push(
            mol.add_bond(center, *carrier, BondOrder::Single)
                .expect("tetrahedral carrier bond"),
        );
    }
    (mol, center, carriers, bonds[0])
}

pub(crate) fn test_positions(points: Vec<Point3>) -> Positions {
    Positions::from_angstrom(points).expect("finite test positions")
}

pub(crate) fn element_atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).expect("test element should be available"))
}

pub(crate) fn carbon() -> Atom {
    Atom::new(Element::from_symbol("C").expect("carbon should be available"))
}

pub(crate) fn represented_molecule_snapshot(molecule: &Topology) -> RepresentedMoleculeSnapshot {
    RepresentedMoleculeSnapshot {
        atoms: molecule
            .atoms()
            .map(|(_, atom)| {
                Some(RepresentedAtomSnapshot {
                    element: atom.element(),
                    isotope: atom.isotope().map(std::num::NonZero::get),
                    formal_charge: atom.formal_charge(),
                    radical: atom.radical(),
                    hydrogens: atom.hydrogens(),
                    atom_map: atom.atom_map().map(std::num::NonZero::get),
                })
            })
            .collect(),
        bonds: molecule
            .bonds()
            .map(|(_, bond)| {
                Some(RepresentedBondSnapshot {
                    a: bond.a(),
                    b: bond.b(),
                    order: bond.order(),
                })
            })
            .collect(),
        adjacency: molecule
            .atom_indices()
            .map(|atom| {
                molecule
                    .incident_bonds(atom)
                    .expect("live atom")
                    .map(|(id, _)| id)
                    .collect()
            })
            .collect(),
        stereo_elements: molecule
            .stereo_elements()
            .map(|(_, element)| {
                Some(RepresentedStereoElementSnapshot {
                    kind: element.kind.clone(),
                    group: element.group(),
                })
            })
            .collect(),
        stereo_groups: molecule
            .stereo_groups()
            .map(|(_, group)| Some(group.clone()))
            .collect(),
    }
}

#[derive(Debug, Clone, PartialEq)]
struct RepresentedBondSnapshot {
    a: AtomIndex,
    b: AtomIndex,
    order: BondOrder,
}

/// Complete represented chemistry, excluding only `Perception`.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct RepresentedMoleculeSnapshot {
    atoms: Vec<Option<RepresentedAtomSnapshot>>,
    bonds: Vec<Option<RepresentedBondSnapshot>>,
    adjacency: Vec<Vec<BondIndex>>,
    stereo_elements: Vec<Option<RepresentedStereoElementSnapshot>>,
    stereo_groups: Vec<Option<StereoGroup>>,
}

#[derive(Debug, Clone, PartialEq)]
struct RepresentedAtomSnapshot {
    element: Element,
    isotope: Option<u16>,
    formal_charge: i8,
    radical: Option<AtomRadical>,
    hydrogens: ImplicitHydrogens,
    atom_map: Option<u32>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct RepresentedStereoElementSnapshot {
    kind: StereoElementKind,
    group: Option<StereoGroupId>,
}

/// The 0-based byte offset of a SMILES or SMARTS failure within its record.
pub(crate) fn byte_offset(error: &kekule_core::diagnostics::FormatError) -> usize {
    error
        .location()
        .and_then(|location| location.column())
        .expect("SMILES and SMARTS failures carry a byte column")
        - 1
}

pub(crate) fn deterministic_text_mutations(seed: &str) -> Vec<String> {
    let mut mutations = vec![String::new(), seed.to_owned()];
    for index in 0..=seed.len().min(128) {
        for inserted in ["\0", "\n", "%", "[", "]", "é"] {
            let mut value = seed.to_owned();
            value.insert_str(index, inserted);
            mutations.push(value);
        }
        if index < seed.len() {
            let mut removed = seed.to_owned();
            removed.remove(index);
            mutations.push(removed);

            let mut replaced = seed.to_owned();
            replaced.replace_range(index..index + 1, "\u{7f}");
            mutations.push(replaced);
        }
    }
    mutations
}

pub(crate) fn coordinate_axis_graph(three_dimensional: bool) -> (Topology, Positions, BondIndex) {
    // Explicit sp2 endpoints: Br-C(=O)-C(=S)-Cl. This tests the opted-in
    // coordinate axis geometry without inventing aromatic perception flags.
    let mut mol = TopologyEditor::new();
    let left = mol
        .add_atom(aromatic_carbon_no_hydrogens())
        .expect("atom identifier capacity");
    let right = mol
        .add_atom(aromatic_carbon_no_hydrogens())
        .expect("atom identifier capacity");
    let left_reference = mol
        .add_atom(element_atom("Br"))
        .expect("atom identifier capacity");
    let left_other = mol
        .add_atom(element_atom("O"))
        .expect("atom identifier capacity");
    let right_reference = mol
        .add_atom(element_atom("Cl"))
        .expect("atom identifier capacity");
    let right_other = mol
        .add_atom(element_atom("S"))
        .expect("atom identifier capacity");
    let axis = mol.add_bond(left, right, BondOrder::Single).expect("axis");
    mol.add_bond(left, left_reference, BondOrder::Single)
        .expect("left reference");
    mol.add_bond(left, left_other, BondOrder::Double)
        .expect("left other");
    mol.add_bond(right, right_reference, BondOrder::Single)
        .expect("right reference");
    mol.add_bond(right, right_other, BondOrder::Double)
        .expect("right other");
    let right_reference_point = if three_dimensional {
        Point3::new(1.0, 0.0, 1.0)
    } else {
        Point3::new(1.0, 1.0, 0.0)
    };
    let right_other_point = if three_dimensional {
        Point3::new(1.0, 0.0, -1.0)
    } else {
        Point3::new(1.0, -1.0, 0.0)
    };
    let positions = Positions::from_angstrom(vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(0.0, -1.0, 0.0),
        right_reference_point,
        right_other_point,
    ])
    .unwrap();
    let (mol, _) = mol.finish().expect("axis molecule");
    (mol, positions, axis)
}

pub(crate) fn aromatic_carbon_no_hydrogens() -> Atom {
    let mut atom = carbon();
    atom = atom.with_hydrogens(ImplicitHydrogens::Fixed(0));
    atom
}

pub(crate) fn aromatic_bond(perception: &Perception, bond: BondIndex) -> bool {
    perception
        .aromaticity()
        .map(|aromaticity| aromaticity.bond_is_aromatic(bond))
        == Some(true)
}

/// The messages of `error` and its sources, joined by `: `.
pub(crate) fn chain_text(error: &(dyn std::error::Error + 'static)) -> String {
    let mut text = error.to_string();
    let mut source = error.source();
    while let Some(cause) = source {
        text.push_str(": ");
        text.push_str(&cause.to_string());
        source = cause.source();
    }
    text
}

pub(crate) fn oxygen() -> Atom {
    Atom::new(Element::from_symbol("O").expect("oxygen should be available"))
}

/// Reads each molecule of `input` as its own topology.
pub(crate) fn read_smiles_components(
    input: &str,
) -> Result<Vec<Topology>, Box<dyn std::error::Error>> {
    let topology = read_smiles(input)?;
    Ok(topology
        .molecules()
        .map(|molecule| molecule.to_topology().0)
        .collect())
}

pub(crate) fn read_smiles_component(
    input: &str,
    component: usize,
) -> Result<Topology, Box<dyn std::error::Error>> {
    read_smiles_components(input)?
        .into_iter()
        .nth(component)
        .ok_or_else(|| {
            std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                format!("SMILES has no component at index {component}"),
            )
            .into()
        })
}

/// The canonical SMILES of `molecule`, and that SMILES read back with its
/// perception.
pub(crate) fn canonical_smiles_round_trip(
    molecule: Perceived<'_>,
) -> (String, Topology, Perception) {
    let written = smiles::write_with(
        (molecule.topology(), molecule.perception()),
        &smiles::SmilesWriteOptions::canonical(),
    )
    .unwrap_or_else(|error| panic!("canonical SMILES should write: {error}"));
    let reparsed = read_smiles(&written)
        .unwrap_or_else(|error| panic!("canonical output should parse: {written}: {error}"));
    let perception = perceive(&reparsed)
        .unwrap_or_else(|error| panic!("canonical output should perceive: {written}: {error}"));
    (written, reparsed, perception)
}

pub(crate) trait CanonicalizeFixture {
    fn canonicalize_fixture(&mut self) -> Result<NormalizationReport, ChemistryError>;

    fn canonicalize_fixture_with_source_stereo(
        &mut self,
        source_stereo: &[BondMark],
    ) -> Result<NormalizationReport, ChemistryError>;
}

impl CanonicalizeFixture for Topology {
    fn canonicalize_fixture(&mut self) -> Result<NormalizationReport, ChemistryError> {
        edit(self, |editor| editor.canonicalize_fixture())
    }

    fn canonicalize_fixture_with_source_stereo(
        &mut self,
        source_stereo: &[BondMark],
    ) -> Result<NormalizationReport, ChemistryError> {
        edit(self, |editor| {
            editor.canonicalize_fixture_with_source_stereo(source_stereo)
        })
    }
}

impl CanonicalizeFixture for TopologyEditor {
    fn canonicalize_fixture(&mut self) -> Result<NormalizationReport, ChemistryError> {
        canonicalize_molecule_for_publication(self, None, &[])
    }

    fn canonicalize_fixture_with_source_stereo(
        &mut self,
        source_stereo: &[BondMark],
    ) -> Result<NormalizationReport, ChemistryError> {
        canonicalize_molecule_for_publication(self, None, source_stereo)
    }
}

pub(crate) fn charged_atom(symbol: &str, formal_charge: i8) -> Atom {
    let mut atom = element_atom(symbol);
    atom = atom.with_formal_charge(formal_charge);
    atom
}

pub(crate) fn sorted_atom_ids(ids: impl IntoIterator<Item = AtomIndex>) -> Vec<AtomIndex> {
    let mut ids = ids.into_iter().collect::<Vec<_>>();
    ids.sort();
    ids
}

pub(crate) fn sorted_bond_ids(ids: impl IntoIterator<Item = BondIndex>) -> Vec<BondIndex> {
    let mut ids = ids.into_iter().collect::<Vec<_>>();
    ids.sort();
    ids
}

/// Bypasses checked insertion so validation can observe malformed stereo.
pub(crate) fn insert_unchecked_stereo(
    editor: &mut TopologyEditor,
    element: StereoElement,
) -> StereoElementId {
    editor.push_stereo_element_unchecked(element)
}
