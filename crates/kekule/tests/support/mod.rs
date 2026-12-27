//! Fixture access shared by the integration test binaries.
#![allow(dead_code)]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use kekule::{
    math::Point3,
    structure::{Positions, StructureSet},
    topology::{edit::TopologyEditor, MoleculeClass, Topology},
    units::{Quantity, ANGSTROM},
};
use kekule::{
    molecule::{Atom, AtomId, BondOrder, Element, ImplicitHydrogens, Molecule, MoleculeEditor},
    stereo::{StereoCarrier, StereoElement, StereoElementKind, StereoGroup},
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
pub(crate) fn read_molecule(input: &str, directory: &Path) -> Molecule {
    let mut molecules = match input.strip_prefix("sdf:") {
        Some(file) => {
            let text = std::fs::read_to_string(directory.join(file))
                .unwrap_or_else(|error| panic!("{file}: {error}"));
            let document = sdf::parse_str(&text, Default::default())
                .unwrap_or_else(|error| panic!("{file}: {error}"));
            document.records()[0]
                .interpret(Default::default())
                .unwrap_or_else(|error| panic!("{file}: {error}"))
                .into_molecules()
        }
        None => smiles::to_molecules(input).unwrap_or_else(|error| panic!("{input}: {error}")),
    };
    assert_eq!(molecules.len(), 1, "{input} must be one connected molecule");
    molecules.pop().unwrap()
}

/// Parses and interprets one SMILES record as one molecule. Perception is
/// not run.
pub(crate) fn read_smiles(input: &str) -> Result<Molecule, Box<dyn std::error::Error>> {
    let document = smiles::parse_str(input, Default::default())?;
    Ok(document.interpret(Default::default())?.into_molecule()?)
}

/// Like [`read_smiles`], with the interpretation report.
pub(crate) fn read_smiles_with_report(
    input: &str,
) -> Result<(Molecule, smiles::SmilesInterpretationReport), Box<dyn std::error::Error>> {
    let document = smiles::parse_str(input, Default::default())?;
    Ok(document.interpret(Default::default())?.into_parts()?)
}

/// The perceived molecule of one SMILES record.
pub(crate) fn perceived_smiles(source: &str) -> Molecule {
    let mut molecule =
        read_smiles(source).unwrap_or_else(|error| panic!("{source} reads: {error}"));
    molecule.perceive().unwrap();
    molecule
}

/// Positions in angstrom.
pub(crate) fn positions(points: Vec<Point3>) -> Positions {
    Positions::new(Quantity::new(points, ANGSTROM)).expect("finite test positions")
}

/// A topology of one instance of each of `molecules`, in that order, with
/// its atoms in dense `order`: pairs of an index into `molecules` and a
/// local atom index. Instances of one shared `Arc` share a definition.
///
/// Each atom stands in a residue of its own in chain `ORDER`, placed after
/// the residue of the atom before it, so that publication puts it there.
/// The topology keeps that hierarchy: deleting it in a later edit would
/// keep the atoms in place but give each instance a definition of its own.
pub(crate) fn ordered_topology(molecules: &[Arc<Molecule>], order: &[(usize, u32)]) -> Topology {
    let mut editor = TopologyEditor::new();
    let added = molecules
        .iter()
        .map(|molecule| editor.add_molecule(Arc::clone(molecule)).unwrap())
        .collect::<Vec<_>>();
    let chain = editor.add_chain("ORDER", None).unwrap();
    let mut residue = None;
    for &(instance, atom) in order {
        residue = Some(
            match residue {
                None => editor.add_residue(chain, "UNK", None, None, None),
                Some(previous) => editor.add_residue_after(previous, "UNK", None, None, None),
            }
            .unwrap(),
        );
        let atom = added[instance].atoms()[&AtomId::new(atom)];
        editor
            .add_atom_site(residue.unwrap(), atom, Default::default())
            .unwrap();
    }
    editor.finish().unwrap()
}

/// A topology of `count` instances of `molecule` that share one definition
/// with the explicit `class`: instances added from one `Arc` with the same
/// class publish as one definition.
pub(crate) fn classed_instances(
    molecule: Arc<Molecule>,
    class: MoleculeClass,
    count: usize,
) -> Topology {
    let mut editor = TopologyEditor::new();
    for _ in 0..count {
        let added = editor.add_molecule(Arc::clone(&molecule)).unwrap();
        let atom = *added.atoms().values().next().unwrap();
        editor.set_molecule_class(atom, class).unwrap();
    }
    editor.finish().unwrap()
}

/// The CIP descriptors of the perceived `source` in the validation suite's
/// notation: each at the one-based number of its center, or of both ends of
/// a double bond, cumulene or allene, in atom order.
pub(crate) fn cip_atom_labels(source: &str) -> String {
    let mut molecule = perceived_smiles(source);
    stereo::cip::assign_cip_descriptors(&mut molecule, Default::default()).unwrap();
    let cip = molecule.perception().cip().unwrap();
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
    pub(crate) fn molecule(&self) -> Molecule {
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
/// also leave deleted draft slots behind so sparse storage cannot leak into
/// numbering-dependent results. Returns the copy and, for every source atom
/// index, the corresponding atom of the copy. Perception is not copied.
pub(crate) fn renumbered(molecule: &Molecule, seed: u64) -> (Molecule, Vec<AtomId>) {
    let mut order = molecule.atom_ids().collect::<Vec<_>>();
    let mut state = seed;
    for index in (1..order.len()).rev() {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        order.swap(index, (state >> 33) as usize % (index + 1));
    }
    let mut editor = MoleculeEditor::new();
    if seed % 2 == 1 {
        let carbon = Atom::new(Element::from_symbol("C").unwrap());
        let left = editor.add_atom(carbon.clone()).unwrap();
        let right = editor.add_atom(carbon).unwrap();
        editor.add_bond(left, right, BondOrder::Single).unwrap();
        editor.delete_atom(left).unwrap();
        editor.delete_atom(right).unwrap();
    }
    let mut atoms = BTreeMap::new();
    for old in order {
        let new = editor
            .add_atom(molecule.atom(old).unwrap().clone())
            .unwrap();
        atoms.insert(old, new);
    }
    let mut bonds = BTreeMap::new();
    for (old, bond) in molecule.bonds().collect::<Vec<_>>().into_iter().rev() {
        let new = editor
            .add_bond(atoms[&bond.b()], atoms[&bond.a()], bond.order())
            .unwrap();
        bonds.insert(old, new);
    }
    let carrier = |carrier: StereoCarrier| match carrier {
        StereoCarrier::Atom(id) => StereoCarrier::Atom(atoms[&id]),
        other => other,
    };
    let mut elements = BTreeMap::new();
    for (old, element) in molecule.stereo_elements() {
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
    for (_, group) in molecule.stereo_groups() {
        editor
            .add_stereo_group(StereoGroup {
                kind: group.kind,
                members: group.members.iter().map(|id| elements[id]).collect(),
            })
            .unwrap();
    }
    let (copy, published) = editor.finish_with_correspondence().unwrap();
    let mapping = molecule
        .atom_ids()
        .map(|old| published.atom(atoms[&old]).unwrap())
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
    pub(crate) fn mapped(self, mapping: &[AtomId]) -> Self {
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

/// Assigns CIP descriptors to a perceived molecule and keys them by focus.
pub(crate) fn cip_labels(molecule: &mut Molecule) -> BTreeMap<StereoFocus, String> {
    try_cip_labels(molecule).unwrap_or_else(|error| panic!("CIP assignment failed: {error}"))
}

/// Like [`cip_labels`], but reports a failed assignment instead of panicking.
pub(crate) fn try_cip_labels(
    molecule: &mut Molecule,
) -> Result<BTreeMap<StereoFocus, String>, String> {
    let report = stereo::cip::assign_cip_descriptors(molecule, Default::default())
        .map_err(|error| format!("{error:?}"))?;
    Ok(report
        .assigned()
        .iter()
        .map(|assignment| {
            let element = molecule.stereo_element(assignment.element()).unwrap();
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
            (focus, format!("{:?}", assignment.descriptor()))
        })
        .collect())
}

/// One chain as its topology view reports it.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct ChainRecord {
    pub(crate) id: kekule::topology::ChainId,
    pub(crate) label_id: String,
    pub(crate) author_id: Option<String>,
    pub(crate) residues: Vec<kekule::topology::ResidueId>,
}

/// One residue as its topology view reports it.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct ResidueRecord {
    pub(crate) id: kekule::topology::ResidueId,
    pub(crate) chain: kekule::topology::ChainId,
    pub(crate) name: String,
    pub(crate) class: kekule::topology::ResidueClass,
    pub(crate) label_comp_id: Option<String>,
    pub(crate) author_comp_id: Option<String>,
    pub(crate) label_seq_id: Option<i32>,
    pub(crate) author_seq_id: Option<String>,
    pub(crate) insertion_code: Option<String>,
    pub(crate) atom_sites: Vec<kekule::topology::AtomSiteId>,
}

/// One atom site as its topology view reports it.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct AtomSiteRecord {
    pub(crate) id: kekule::topology::AtomSiteId,
    pub(crate) residue: kekule::topology::ResidueId,
    pub(crate) atom: kekule::topology::InstanceAtomId,
    pub(crate) metadata: kekule::topology::AtomSiteMetadata,
}

/// Every chain, residue, and atom site of a topology, for comparing the
/// hierarchies of two topologies.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct HierarchyRecord {
    pub(crate) chains: Vec<ChainRecord>,
    pub(crate) residues: Vec<ResidueRecord>,
    pub(crate) atom_sites: Vec<AtomSiteRecord>,
}

pub(crate) fn chain_record(chain: kekule::topology::ChainView<'_>) -> ChainRecord {
    ChainRecord {
        id: chain.id(),
        label_id: chain.label_id().to_owned(),
        author_id: chain.author_id().map(str::to_owned),
        residues: chain.residues().map(|residue| residue.id()).collect(),
    }
}

pub(crate) fn residue_record(residue: kekule::topology::ResidueView<'_>) -> ResidueRecord {
    ResidueRecord {
        id: residue.id(),
        chain: residue.chain().id(),
        name: residue.name().to_owned(),
        class: residue.class(),
        label_comp_id: residue.label_comp_id().map(str::to_owned),
        author_comp_id: residue.author_comp_id().map(str::to_owned),
        label_seq_id: residue.label_seq_id(),
        author_seq_id: residue.author_seq_id().map(str::to_owned),
        insertion_code: residue.insertion_code().map(str::to_owned),
        atom_sites: residue.atom_sites().map(|site| site.id()).collect(),
    }
}

pub(crate) fn atom_site_record(site: kekule::topology::AtomSiteView<'_>) -> AtomSiteRecord {
    AtomSiteRecord {
        id: site.id(),
        residue: site.residue().id(),
        atom: site.atom().id(),
        metadata: site.metadata().clone(),
    }
}

pub(crate) fn hierarchy_record(topology: &kekule::topology::Topology) -> HierarchyRecord {
    HierarchyRecord {
        chains: topology.chains().map(chain_record).collect(),
        residues: topology.residues().map(residue_record).collect(),
        atom_sites: topology.atom_sites().map(atom_site_record).collect(),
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
        .map(|geometry| {
            geometry
                .as_structure_view()
                .atoms()
                .map(|atom| {
                    let position = atom.position().into_value();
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
                other => unimplemented!("support cannot rewrite {other:?}"),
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
pub(crate) fn stated_hydrogen_smiles(molecule: &Molecule) -> String {
    let mut molecule = molecule.clone();
    molecule.perceive().unwrap();
    molecule.remove_hydrogens().unwrap();
    molecule.perceive().unwrap();
    let counts = molecule
        .atoms()
        .map(|(id, _)| (id, molecule.implicit_hydrogens(id).unwrap()))
        .collect::<Vec<_>>();
    let mut editor = molecule.to_editor();
    for (id, count) in counts {
        editor
            .atom_mut(id)
            .unwrap()
            .set_hydrogens(ImplicitHydrogens::Fixed(u8::try_from(count).unwrap()));
    }
    let mut molecule = editor.finish().unwrap();
    molecule.perceive().unwrap();
    smiles::write(&molecule, smiles::SmilesWriteOptions::canonical())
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
