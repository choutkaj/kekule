//! Fixtures shared by unit tests in several modules: readers of test input,
//! small molecules, perception helpers, and source-backed molblocks.
//!
//! Tests import what they use by name; nothing here is glob-imported.

use crate::molfile;
use crate::molfile::MolfileRead;
use kekule_chem::perception::Perception;
use kekule_chem::smiles as smiles_api;
use kekule_core::math::Point3;
use kekule_core::structure::Positions;
use kekule_core::topology::Topology;
use std::sync::Arc;

/// The mmCIF writer issue of a failed format operation.
pub(crate) fn mmcif_issue<T>(
    result: Result<T, kekule_core::diagnostics::FormatError>,
) -> Option<crate::mmcif::MmcifWriteErrorKind> {
    result
        .err()?
        .format_detail::<crate::mmcif::MmcifWriteErrorKind>()
        .cloned()
}

pub(crate) fn read_smiles(input: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    Ok(smiles_api::read(input)?)
}

pub(crate) fn perceive(molecule: &Topology) -> Result<Perception, Box<dyn std::error::Error>> {
    Ok(Perception::perceive(molecule)?)
}

pub(crate) fn read_molfile(input: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    let topology = molfile::read(input)?.shared_topology();
    exactly_one(Arc::unwrap_or_clone(topology), "molfile")
}

/// The one molecule of a Molfile and the read it came from.
pub(crate) fn read_molfile_with_report(
    input: &str,
) -> Result<(Topology, MolfileRead), Box<dyn std::error::Error>> {
    let read = molfile::read_record(input)?;
    let topology = exactly_one(read.structure.topology().clone(), "molfile")?;
    Ok((topology, read))
}

/// `topology`, which must hold exactly one molecule.
fn exactly_one(topology: Topology, source: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    let count = topology.molecule_count();
    if count != 1 {
        return Err(format!("expected one molecule from {source}, found {count}").into());
    }
    Ok(topology)
}

pub(crate) trait MolfileInterpretationTestExt {
    fn into_molecule(self) -> Topology;
}

impl MolfileInterpretationTestExt for MolfileRead {
    fn into_molecule(self) -> Topology {
        exactly_one(
            Arc::unwrap_or_clone(self.structure.shared_topology()),
            "molfile",
        )
        .unwrap_or_else(|error| panic!("test fixture must have one molecule: {error}"))
    }
}

pub(crate) fn test_positions(points: Vec<Point3>) -> Positions {
    Positions::from_angstrom(points).expect("finite test positions")
}

// Test-only re-encoding of focused source fixtures. No chemistry is generated.
pub(crate) fn token(value: crate::mmcif::MmcifValue<'_>) -> String {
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
    let doc = crate::mmcif::parse(input).unwrap();
    let mut output = String::new();
    for block in doc.blocks() {
        output.push_str(&format!("data_{}\n", block.name()));
        for entry in block.entries() {
            match entry {
                crate::mmcif::MmcifEntry::Item(item) => {
                    output.push_str(&format!("{} {}\n", item.tag(), token(item.value())))
                }
                crate::mmcif::MmcifEntry::Loop(table) if table.row_count() == 1 => {
                    for tag in table.tags() {
                        output
                            .push_str(&format!("{tag} {}\n", token(table.value(0, tag).unwrap())));
                    }
                }
                crate::mmcif::MmcifEntry::Loop(table) => {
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
