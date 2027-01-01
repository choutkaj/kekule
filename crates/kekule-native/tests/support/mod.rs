//! Fixture access shared by the integration test binaries.
#![allow(dead_code)]

// The crate's shared unit fixtures of provenance; see the file's own doc.
#[path = "../../src/test_fixtures/provenance.rs"]
pub(crate) mod provenance;

use std::path::{Path, PathBuf};

use kekule_chem::perception::Perception;
use kekule_chem::smiles;
use kekule_core::{
    math::Point3,
    stereo::StereoElementKind,
    structure::Positions,
    topology::{AtomIndex, Topology},
};

/// Absolute path of a file under `tests/fixtures`.
pub(crate) fn fixture(relative: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../kekule/tests/fixtures")
        .join(relative)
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
