//! Fixture access shared by the integration test binaries.
#![allow(dead_code)]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use kekule::perception::{Perceived, Perception};
use kekule::{
    math::Point3,
    molecule::{Atom, BondOrder, Element, ImplicitHydrogens},
    stereo::{StereoCarrier, StereoElement, StereoElementKind, StereoGroup},
    structure::{Positions, StructureSet},
    topology::{AtomIndex, Topology, TopologyEditor},
};
use kekule::{sdf, smiles, stereo};

/// Absolute path of a file under `tests/fixtures`.
pub(crate) fn fixture(relative: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures")
        .join(relative)
}

/// Absolute path of a file under `tests/fixtures/corpus`, the externally
/// supplied invariant-suite inputs.
pub(crate) fn corpus(relative: &str) -> PathBuf {
    fixture("corpus").join(relative)
}

/// Interprets one connected molecule from SMILES or from the first record of
/// an SDF file, written as `sdf:<path>` relative to `directory`. Perception is
/// not run.
pub(crate) fn read_molecule(input: &str, directory: &Path) -> Topology {
    let topology = match input.strip_prefix("sdf:") {
        Some(file) => {
            let text = std::fs::read_to_string(directory.join(file))
                .unwrap_or_else(|error| panic!("{file}: {error}"));
            let document = sdf::parse_str(&text, Default::default())
                .unwrap_or_else(|error| panic!("{file}: {error}"));
            let topology = document.records()[0]
                .interpret(Default::default())
                .unwrap_or_else(|error| panic!("{file}: {error}"))
                .into_topology();
            Arc::unwrap_or_clone(topology)
        }
        None => smiles::to_topology(input).unwrap_or_else(|error| panic!("{input}: {error}")),
    };
    assert!(
        topology.is_connected(),
        "{input} must be one connected molecule"
    );
    topology
}

/// Parses and interprets one SMILES record as one molecule. Perception is
/// not run.
pub(crate) fn read_smiles(input: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    let document = smiles::parse_str(input, Default::default())?;
    Ok(document.interpret(Default::default())?.into_topology())
}

/// Like [`read_smiles`], with the interpretation report.
pub(crate) fn read_smiles_with_report(
    input: &str,
) -> Result<(Topology, smiles::SmilesInterpretationReport), Box<dyn std::error::Error>> {
    let document = smiles::parse_str(input, Default::default())?;
    Ok(document.interpret(Default::default())?.into_parts())
}

/// The molecule of one SMILES record and its perception.
pub(crate) fn perceived_smiles(source: &str) -> (Topology, Perception) {
    let molecule = read_smiles(source).unwrap_or_else(|error| panic!("{source} reads: {error}"));
    let perception = Perception::of(&molecule).unwrap();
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
    stereo::cip::assign_cip_descriptors(&molecule, &mut perception, Default::default()).unwrap();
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

/// The descriptors of [`cip_atom_labels`] without their atom numbers,
/// sorted.
pub(crate) fn cip_descriptors(source: &str) -> Vec<String> {
    let mut descriptors = cip_atom_labels(source)
        .split(' ')
        .map(|label| {
            label
                .trim_start_matches(|c: char| c.is_ascii_digit())
                .to_owned()
        })
        .collect::<Vec<_>>();
    descriptors.sort();
    descriptors
}

/// One row of `fixtures/perception/aromaticity.tsv`.
pub(crate) struct AromaticityCase {
    pub label: String,
    pub input: String,
    pub aromatic_atoms: Vec<usize>,
    pub nonaromatic_bonds: Vec<(usize, usize)>,
}

impl AromaticityCase {
    pub(crate) fn molecule(&self) -> Topology {
        read_molecule(&self.input, &fixture("perception"))
    }
}

pub(crate) fn aromaticity_cases() -> Vec<AromaticityCase> {
    let path = fixture("perception/aromaticity.tsv");
    std::fs::read_to_string(&path)
        .unwrap_or_else(|error| panic!("{}: {error}", path.display()))
        .lines()
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .map(|line| {
            let fields = line.split('\t').collect::<Vec<_>>();
            assert_eq!(fields.len(), 4, "malformed aromaticity row: {line}");
            AromaticityCase {
                label: fields[0].to_owned(),
                input: fields[1].to_owned(),
                aromatic_atoms: index_ranges(fields[2]),
                nonaromatic_bonds: index_pairs(fields[3]),
            }
        })
        .collect()
}

/// Parses `0-5,7` into `[0, 1, 2, 3, 4, 5, 7]`; `-` is empty.
fn index_ranges(field: &str) -> Vec<usize> {
    if field == "-" {
        return Vec::new();
    }
    field
        .split(',')
        .flat_map(|part| {
            let (start, end) = part.split_once('-').unwrap_or((part, part));
            start.parse::<usize>().unwrap()..=end.parse::<usize>().unwrap()
        })
        .collect()
}

/// Parses `3:12,4:6` into `[(3, 12), (4, 6)]`; `-` is empty.
fn index_pairs(field: &str) -> Vec<(usize, usize)> {
    if field == "-" {
        return Vec::new();
    }
    field
        .split(',')
        .map(|pair| {
            let (left, right) = pair.split_once(':').unwrap();
            (left.parse().unwrap(), right.parse().unwrap())
        })
        .collect()
}

/// Rebuilds `molecule` with a seeded atom permutation, reversed bond order and
/// swapped bond endpoints, remapping every stereo element and group. Odd seeds
/// also leave deleted draft atoms behind so tombstones cannot leak into
/// numbering-dependent results. Returns the copy and, for every source atom
/// index, the corresponding atom of the copy. Perception is not copied.
pub(crate) fn renumbered(molecule: &Topology, seed: u64) -> (Topology, Vec<AtomIndex>) {
    let mut order = molecule
        .atom_ids()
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
        editor.delete_atom(left).unwrap();
        editor.delete_atom(right).unwrap();
    }
    let maps = copy_atoms(&mut editor, &[molecule], &order);
    copy_bonds_and_stereo(&mut editor, molecule, &maps[0], true);
    let (copy, published) = editor.finish().unwrap();
    let mapping = molecule
        .atom_ids()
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
    let report = stereo::cip::assign_cip_descriptors(molecule, perception, Default::default())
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
    pub(crate) id: kekule::topology::ChainIndex,
    pub(crate) label_id: String,
    pub(crate) author_id: Option<String>,
    pub(crate) residues: Vec<kekule::topology::ResidueIndex>,
}

/// One residue as its topology view reports it.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct ResidueRecord {
    pub(crate) id: kekule::topology::ResidueIndex,
    pub(crate) chain: kekule::topology::ChainIndex,
    pub(crate) name: String,
    pub(crate) class: kekule::topology::ResidueClass,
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
    pub(crate) residue: Option<kekule::topology::ResidueIndex>,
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

pub(crate) fn chain_record(chain: kekule::topology::ChainView<'_>) -> ChainRecord {
    ChainRecord {
        id: chain.index(),
        label_id: chain.label_id().to_owned(),
        author_id: chain.author_id().map(str::to_owned),
        residues: chain.residues().map(|residue| residue.index()).collect(),
    }
}

pub(crate) fn residue_record(residue: kekule::topology::ResidueView<'_>) -> ResidueRecord {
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
        atoms: residue.atoms().to_vec(),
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
            .atom_ids()
            .map(|atom| atom_record(topology, atom))
            .collect(),
    }
}

/// Runs work items last first, on the calling thread.
pub(crate) struct Reversed(pub(crate) usize);

impl kekule::parallel::Executor for Reversed {
    fn parallelism(&self) -> std::num::NonZeroUsize {
        std::num::NonZeroUsize::new(self.0).unwrap()
    }

    fn run(&self, count: usize, body: &(dyn Fn(usize) + Sync)) {
        (0..count).rev().for_each(body);
    }
}

/// Runs the odd work items on one spawned thread and the even ones, last
/// first, on another, concurrently.
pub(crate) struct Interleaved;

impl kekule::parallel::Executor for Interleaved {
    fn parallelism(&self) -> std::num::NonZeroUsize {
        std::num::NonZeroUsize::new(5).unwrap()
    }

    fn run(&self, count: usize, body: &(dyn Fn(usize) + Sync)) {
        std::thread::scope(|scope| {
            let odd = scope.spawn(|| (1..count).step_by(2).for_each(body));
            let even = scope.spawn(|| (0..count).step_by(2).rev().for_each(body));
            for worker in [odd, even] {
                if let Err(panic) = worker.join() {
                    std::panic::resume_unwind(panic);
                }
            }
        });
    }
}

/// The typed detail of a failed format operation.
pub(crate) fn error_detail<T>(
    result: Result<T, kekule::diagnostics::FormatError>,
) -> Option<kekule::diagnostics::FormatErrorDetail> {
    result.err()?.detail().cloned()
}

/// Each geometry of `set` as its atoms in topology order: the element symbol
/// and the position in Å, rounded to 1e-9 Å so that coordinates read from
/// text compare equal to their decimal literals.
pub(crate) fn geometry_atoms(set: &StructureSet) -> Vec<Vec<(&'static str, [f64; 3])>> {
    let angstroms = |nanometers: f64| (nanometers * 1.0e10).round() / 1.0e9;
    set.iter()
        .map(|view| {
            view.topology()
                .atoms()
                .map(|(id, atom)| {
                    let position = view.position(id).unwrap();
                    (
                        atom.element().symbol(),
                        [position.x, position.y, position.z].map(angstroms),
                    )
                })
                .collect()
        })
        .collect()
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

// Test-only re-encoding of focused source fixtures. No chemistry is generated.
pub(crate) fn token(value: kekule::mmcif::MmcifValue<'_>) -> String {
    let text = value.text();
    if value.is_missing() {
        text.to_owned()
    } else if text.is_empty()
        || text.chars().any(char::is_whitespace)
        || text.starts_with(['_', '#', ';', '\'', '"', '$', '[', ']'])
        || matches!(text, "." | "?")
    {
        assert!(
            !text.contains('\'') && !text.contains('\n'),
            "focused fixture token"
        );
        format!("'{text}'")
    } else {
        text.to_owned()
    }
}

pub(crate) fn singleton_loops_as_scalars(input: &str) -> String {
    let doc = kekule::mmcif::parse_str(input, Default::default()).unwrap();
    let mut output = String::new();
    for block in doc.blocks() {
        output.push_str(&format!("data_{}\n", block.name()));
        for entry in block.entries() {
            match entry {
                kekule::mmcif::MmcifEntry::Item(item) => {
                    output.push_str(&format!("{} {}\n", item.tag(), token(item.value())))
                }
                kekule::mmcif::MmcifEntry::Loop(table) if table.row_count() == 1 => {
                    for tag in table.tags() {
                        output
                            .push_str(&format!("{tag} {}\n", token(table.value(0, tag).unwrap())));
                    }
                }
                kekule::mmcif::MmcifEntry::Loop(table) => {
                    output.push_str(&format!("loop_\n{}\n", table.tags().join("\n")));
                    for row in 0..table.row_count() {
                        for value in table.row(row).unwrap() {
                            output.push_str(&format!("{}\n", token(value)));
                        }
                    }
                }
            }
        }
    }
    output
}

/// One molecule of `bond_orders/functional_groups.xyz`: its name, the SMILES
/// its coordinates were built from, the SMILES expected of its heavy atoms
/// alone, and its atoms with their positions in ångström. For a molecule of
/// `bond_orders/deposited_models.xyz`, `drawn` is the molecule the entry
/// says it is and `heavy` the one its coordinates show.
pub(crate) struct CoordinateCase {
    pub(crate) name: String,
    pub(crate) drawn: String,
    pub(crate) heavy: String,
    pub(crate) atoms: Vec<(String, [f64; 3])>,
}

impl CoordinateCase {
    fn xyz(&self, keep: impl Fn(&str) -> bool) -> String {
        xyz_frame(
            &self
                .atoms
                .iter()
                .filter(|(element, _)| keep(element))
                .map(|(element, position)| (element.as_str(), *position))
                .collect::<Vec<_>>(),
        )
    }

    /// The molecule as one XYZ frame.
    pub(crate) fn with_hydrogens(&self) -> String {
        self.xyz(|_| true)
    }

    /// Its heavy atoms as one XYZ frame.
    pub(crate) fn without_hydrogens(&self) -> String {
        self.xyz(|element| element != "H")
    }
}

/// One XYZ frame of the atoms.
pub(crate) fn xyz_frame(atoms: &[(&str, [f64; 3])]) -> String {
    let mut text = format!("{}\n\n", atoms.len());
    for (element, [x, y, z]) in atoms {
        text.push_str(&format!("{element} {x:.4} {y:.4} {z:.4}\n"));
    }
    text
}

/// The molecules of `bond_orders/functional_groups.xyz`.
pub(crate) fn coordinate_cases() -> Vec<CoordinateCase> {
    coordinate_cases_of("bond_orders/functional_groups.xyz")
}

/// The molecule of `bond_orders/deposited_models.xyz` named `name`: the
/// heavy atoms of one residue of a deposited entry.
pub(crate) fn deposited_model(name: &str) -> CoordinateCase {
    coordinate_cases_of("bond_orders/deposited_models.xyz")
        .into_iter()
        .find(|case| case.name == name)
        .unwrap_or_else(|| panic!("no deposited model {name}"))
}

fn coordinate_cases_of(path: &str) -> Vec<CoordinateCase> {
    let text = std::fs::read_to_string(fixture(path)).unwrap();
    let mut lines = text.lines();
    let mut cases = Vec::new();
    while let Some(count) = lines.next() {
        let count: usize = count.trim().parse().unwrap();
        let mut fields = lines.next().unwrap().split('\t');
        let mut field = || fields.next().unwrap().to_owned();
        let (name, drawn, heavy) = (field(), field(), field());
        let atoms = lines
            .by_ref()
            .take(count)
            .map(|line| {
                let mut tokens = line.split_whitespace();
                let element = tokens.next().unwrap().to_owned();
                let mut coordinate = || tokens.next().unwrap().parse::<f64>().unwrap();
                (element, [coordinate(), coordinate(), coordinate()])
            })
            .collect();
        cases.push(CoordinateCase {
            name,
            drawn,
            heavy,
            atoms,
        });
    }
    cases
}

/// The molecule of `bond_orders/functional_groups.xyz` named `name`.
pub(crate) fn coordinate_case(name: &str) -> CoordinateCase {
    coordinate_cases()
        .into_iter()
        .find(|case| case.name == name)
        .unwrap_or_else(|| panic!("no fixture molecule {name}"))
}

/// The canonical SMILES of a molecule without its hydrogen atoms and with
/// every hydrogen count stated, so that a molecule read from SMILES and one
/// assigned from coordinates compare by their chemistry alone.
pub(crate) fn stated_hydrogen_smiles(molecule: &Topology) -> String {
    let mut molecule = molecule.clone();
    let perception = Perception::of(&molecule).unwrap();
    molecule.remove_hydrogens(&perception).unwrap();
    let perception = Perception::of(&molecule).unwrap();
    let counts = molecule
        .atoms()
        .map(|(id, _)| (id, perception.implicit_hydrogens(&molecule, id).unwrap()))
        .collect::<Vec<_>>();
    let mut editor = molecule.edit();
    for (id, count) in counts {
        editor
            .atom_mut(id)
            .unwrap()
            .set_hydrogens(ImplicitHydrogens::Fixed(u8::try_from(count).unwrap()));
    }
    let molecule = editor.finish().unwrap().0;
    let perception = Perception::of(&molecule).unwrap();
    let perceived = Perceived::new(&molecule, &perception).unwrap();
    smiles::write(perceived, smiles::SmilesWriteOptions::canonical())
        .map(|(text, _)| text)
        .unwrap()
}

/// The messages of `issues`, in order.
pub(crate) fn issue_messages(issues: &[kekule::diagnostics::Issue]) -> Vec<String> {
    issues
        .iter()
        .map(|issue| issue.message().to_owned())
        .collect()
}

/// The one issue whose message contains `needle`; panics, listing every
/// message, when none or several do.
pub(crate) fn issue_containing<'a>(
    issues: &'a [kekule::diagnostics::Issue],
    needle: &str,
) -> &'a kekule::diagnostics::Issue {
    let mut found = issues
        .iter()
        .filter(|issue| issue.message().contains(needle));
    match (found.next(), found.next()) {
        (Some(issue), None) => issue,
        _ => panic!(
            "expected one issue containing {needle:?}, found in {:#?}",
            issue_messages(issues)
        ),
    }
}

/// Whether any issue's message contains `needle`.
pub(crate) fn has_issue(issues: &[kekule::diagnostics::Issue], needle: &str) -> bool {
    issues.iter().any(|issue| issue.message().contains(needle))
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
    error: &kekule::diagnostics::EditError,
) -> (kekule::diagnostics::EditErrorKind, String) {
    (error.kind().clone(), error.to_string())
}

/// `result` with its failure as [`edit_failure`] gives it.
pub(crate) fn edit_result<T>(
    result: Result<T, kekule::diagnostics::EditError>,
) -> Result<T, (kekule::diagnostics::EditErrorKind, String)> {
    result.map_err(|error| edit_failure(&error))
}

/// An edit failure of invalid dense per-atom state (positions, velocities,
/// forces, per-atom scalars), with the message such a failure writes.
///
/// # Panics
///
/// For a kind that is not a dense-array failure.
pub(crate) fn dense_array_failure(
    kind: kekule::diagnostics::EditErrorKind,
) -> (kekule::diagnostics::EditErrorKind, String) {
    use kekule::diagnostics::EditErrorKind;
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
pub(crate) fn is_dense_array_failure(error: &kekule::diagnostics::EditError) -> bool {
    use kekule::diagnostics::EditErrorKind;
    matches!(
        error.kind(),
        EditErrorKind::IndexOutOfRange(_)
            | EditErrorKind::LengthMismatch(_)
            | EditErrorKind::NonFinite { index: Some(_) }
    ) && edit_failure(error) == dense_array_failure(error.kind().clone())
}

/// The typed cause of `error`, an edit failure.
///
/// # Panics
///
/// When `error` has no source or its source is not an edit failure.
pub(crate) fn edit_cause(error: &dyn std::error::Error) -> &kekule::diagnostics::EditError {
    error
        .source()
        .and_then(|source| source.downcast_ref())
        .expect("an edit failure as the source")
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
    kind: kekule::diagnostics::EditErrorKind,
) -> (kekule::diagnostics::EditErrorKind, String) {
    use kekule::diagnostics::EditErrorKind;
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
