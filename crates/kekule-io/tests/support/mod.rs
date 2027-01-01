//! Fixture access shared by the integration test binaries.
#![allow(dead_code)]

use kekule_core::diagnostics::{DiagnosticKind, FormatStage};
use kekule_core::molecule::Atom;
use kekule_core::molecule::Element;
use kekule_io::molfile;
use kekule_io::molfile::MolfileRead;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use kekule_chem::perception::Perception;
use kekule_chem::smiles;
use kekule_core::{
    math::Point3,
    molecule::ImplicitHydrogens,
    structure::{Positions, StructureSet},
    topology::Topology,
};
use kekule_io::sdf;

/// Absolute path of a file under `tests/fixtures`.
pub(crate) fn fixture(relative: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../kekule/tests/fixtures")
        .join(relative)
}

/// Interprets one connected molecule from SMILES or from the first record of
/// an SDF file, written as `sdf:<path>` relative to `directory`. Perception is
/// not run.
pub(crate) fn read_molecule(input: &str, directory: &Path) -> Topology {
    let topology = match input.strip_prefix("sdf:") {
        Some(file) => {
            let text = std::fs::read_to_string(directory.join(file))
                .unwrap_or_else(|error| panic!("{file}: {error}"));
            let topology = sdf::records(text.as_bytes())
                .next()
                .unwrap_or_else(|| panic!("{file}: no records"))
                .unwrap_or_else(|error| panic!("{file}: {error}"))
                .molfile
                .structure
                .shared_topology();
            Arc::unwrap_or_clone(topology)
        }
        None => smiles::read(input).unwrap_or_else(|error| panic!("{input}: {error}")),
    };
    assert!(
        topology.is_connected(),
        "{input} must be one connected molecule"
    );
    topology
}

/// Reads one SMILES record as one topology. Perception is not run.
pub(crate) fn read_smiles(input: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    Ok(smiles::read(input)?)
}

/// Like [`read_smiles`], with the whole read.
pub(crate) fn read_smiles_with_report(
    input: &str,
) -> Result<smiles::SmilesRead, Box<dyn std::error::Error>> {
    Ok(smiles::read_record(input)?)
}

/// Positions in angstrom.
pub(crate) fn positions(points: Vec<Point3>) -> Positions {
    Positions::from_angstrom(points).expect("finite test positions")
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

/// The typed detail of a failed format operation.
pub(crate) fn error_detail<T>(
    result: Result<T, kekule_core::diagnostics::FormatError>,
) -> Option<kekule_core::diagnostics::FormatErrorDetail> {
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
pub(crate) fn token(value: kekule_io::mmcif::MmcifValue<'_>) -> String {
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
    let doc = kekule_io::mmcif::parse(input).unwrap();
    let mut output = String::new();
    for block in doc.blocks() {
        output.push_str(&format!("data_{}\n", block.name()));
        for entry in block.entries() {
            match entry {
                kekule_io::mmcif::MmcifEntry::Item(item) => {
                    output.push_str(&format!("{} {}\n", item.tag(), token(item.value())))
                }
                kekule_io::mmcif::MmcifEntry::Loop(table) if table.row_count() == 1 => {
                    for tag in table.tags() {
                        output
                            .push_str(&format!("{tag} {}\n", token(table.value(0, tag).unwrap())));
                    }
                }
                kekule_io::mmcif::MmcifEntry::Loop(table) => {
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
    let perception = Perception::perceive(&molecule).unwrap();
    molecule = kekule_chem::hydrogens::remove_hydrogens(&molecule, &perception)
        .unwrap()
        .topology;
    let perception = Perception::perceive(&molecule).unwrap();
    let counts = molecule
        .atoms()
        .map(|(id, _)| (id, perception.implicit_hydrogens(id).unwrap()))
        .collect::<Vec<_>>();
    let mut editor = molecule.edit();
    for (id, count) in counts {
        editor
            .atom_mut(id)
            .unwrap()
            .set_hydrogens(ImplicitHydrogens::Fixed(u8::try_from(count).unwrap()));
    }
    let molecule = editor.finish().unwrap().0;
    let perception = Perception::perceive(&molecule).unwrap();
    let perceived = (&molecule, &perception);
    smiles::write_with(perceived, &smiles::SmilesWriteOptions::canonical()).unwrap()
}

/// The messages of `issues`, in order.
pub(crate) fn issue_messages(issues: &[kekule_core::diagnostics::Issue]) -> Vec<String> {
    issues
        .iter()
        .map(|issue| issue.message().to_owned())
        .collect()
}

/// The one issue whose message contains `needle`; panics, listing every
/// message, when none or several do.
pub(crate) fn issue_containing<'a>(
    issues: &'a [kekule_core::diagnostics::Issue],
    needle: &str,
) -> &'a kekule_core::diagnostics::Issue {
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
pub(crate) fn has_issue(issues: &[kekule_core::diagnostics::Issue], needle: &str) -> bool {
    issues.iter().any(|issue| issue.message().contains(needle))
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

/// The typed cause of `error`, an edit failure.
///
/// # Panics
///
/// When `error` has no source or its source is not an edit failure.
pub(crate) fn edit_cause(error: &dyn std::error::Error) -> &kekule_core::diagnostics::EditError {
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

pub(crate) fn read_molfile(input: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    let topology = molfile::read(input)?.shared_topology();
    exactly_one(Arc::unwrap_or_clone(topology), "molfile")
}

/// `topology`, which must hold exactly one molecule.
fn exactly_one(topology: Topology, source: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    let count = topology.molecule_count();
    if count != 1 {
        return Err(format!("expected one molecule from {source}, found {count}").into());
    }
    Ok(topology)
}

pub(crate) fn test_positions(points: Vec<Point3>) -> Positions {
    Positions::from_angstrom(points).expect("finite test positions")
}

/// The one molecule of a Molfile and the read it came from.
pub(crate) fn read_molfile_with_report(
    input: &str,
) -> Result<(Topology, MolfileRead), Box<dyn std::error::Error>> {
    let read = molfile::read_record(input)?;
    let topology = exactly_one(read.structure.topology().clone(), "molfile")?;
    Ok((topology, read))
}

pub(crate) fn perceive(molecule: &Topology) -> Result<Perception, Box<dyn std::error::Error>> {
    Ok(Perception::perceive(molecule)?)
}

pub(crate) fn carbon() -> Atom {
    Atom::new(Element::from_symbol("C").expect("carbon should be available"))
}

pub(crate) fn rdkit_rp6306_atrop_molblock() -> &'static str {
    include_str!(
        "../../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/RP-6306_atrop1.mol"
    )
}

/// The stage at which malformed input fails.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum FailureStage {
    Parse,
    Interpret,
}

/// Where a malformed Molfile fails: its stage, diagnostic kind, and line.
pub(crate) fn molfile_failure(input: &str) -> (FailureStage, DiagnosticKind, Option<usize>) {
    let error = molfile::read_record(input).expect_err("malformed Molfile must fail");
    match error.stage() {
        FormatStage::Parse => (
            FailureStage::Parse,
            error.kind(),
            Some(error.location().unwrap().line()),
        ),
        _ => (
            FailureStage::Interpret,
            error.kind(),
            error.location().map(|location| location.line()),
        ),
    }
}

/// The one molecule of each record of an SDF file.
pub(crate) fn read_sdf_molecules(input: &str) -> Result<Vec<Topology>, Box<dyn std::error::Error>> {
    let records = sdf::records_with(input.as_bytes(), &sdf::SdfReadOptions::default())
        .collect::<Result<Vec<_>, _>>()?;
    records
        .into_iter()
        .map(|record| exactly_one(record.molfile.structure.topology().clone(), "SDF record"))
        .collect::<Result<Vec<_>, _>>()
}
