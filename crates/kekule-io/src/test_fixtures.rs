//! Fixtures shared by unit tests in several modules: readers of test input,
//! small molecules, perception helpers, and source-backed molblocks.
//!
//! Tests import what they use by name; nothing here is glob-imported.

use crate::molfile::MolfileRead;
use crate::sdf::{SdfRead, SdfReadOptions};
use crate::{molfile, sdf};
use kekule_chem::perception::Perception;
use kekule_chem::smiles as smiles_api;
use kekule_core::diagnostics::DiagnosticKind;
use kekule_core::diagnostics::FormatStage;
use kekule_core::math::Point3;
use kekule_core::molecule::{Atom, BondOrder, Element};
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::{AtomIndex, BondIndex, Topology, TopologyEditor};
use std::sync::Arc;

/// The typed detail of a failed format operation.
pub(crate) fn error_detail<T>(
    result: Result<T, kekule_core::diagnostics::FormatError>,
) -> Option<kekule_core::diagnostics::FormatErrorDetail> {
    result.err()?.detail().cloned()
}

/// The mmCIF writer issue of a failed format operation.
pub(crate) fn mmcif_issue<T>(
    result: Result<T, kekule_core::diagnostics::FormatError>,
) -> Option<crate::mmcif::MmcifWriteErrorKind> {
    result
        .err()?
        .format_detail::<crate::mmcif::MmcifWriteErrorKind>()
        .cloned()
}

pub(crate) fn carbon() -> Atom {
    Atom::new(Element::from_symbol("C").expect("carbon should be available"))
}

pub(crate) fn oxygen() -> Atom {
    Atom::new(Element::from_symbol("O").expect("oxygen should be available"))
}

pub(crate) fn read_smiles(input: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    Ok(smiles_api::read(input, &Default::default())?.topology)
}

pub(crate) fn perceive(molecule: &Topology) -> Result<Perception, Box<dyn std::error::Error>> {
    Ok(Perception::of(molecule)?)
}

/// Applies a structural edit to a published test topology in place, without
/// publication's checks.
pub(crate) fn edit<R>(molecule: &mut Topology, edit: impl FnOnce(&mut TopologyEditor) -> R) -> R {
    let mut editor = molecule.clone().into_editor();
    let result = edit(&mut editor);
    *molecule = editor.into_unchecked();
    result
}

pub(crate) fn read_molfile(input: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    let topology = molfile::read(input, &Default::default())?
        .structure
        .shared_topology();
    exactly_one(Arc::unwrap_or_clone(topology), "molfile")
}

/// The stage at which malformed input fails.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum FailureStage {
    Parse,
    Interpret,
}

/// Where a malformed Molfile fails: its stage, diagnostic kind, and line.
pub(crate) fn molfile_failure(input: &str) -> (FailureStage, DiagnosticKind, Option<usize>) {
    let error = molfile::read(input, &Default::default()).expect_err("malformed Molfile must fail");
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

/// The one molecule of a Molfile and the read it came from.
pub(crate) fn read_molfile_with_report(
    input: &str,
) -> Result<(Topology, MolfileRead), Box<dyn std::error::Error>> {
    let read = molfile::read(input, &Default::default())?;
    let topology = exactly_one(read.structure.topology().clone(), "molfile")?;
    Ok((topology, read))
}

pub(crate) fn read_sdf_records(input: &str) -> Result<Vec<SdfRead>, Box<dyn std::error::Error>> {
    read_sdf_records_with_options(input, SdfReadOptions::default())
}

pub(crate) fn read_sdf_records_with_options(
    input: &str,
    options: SdfReadOptions,
) -> Result<Vec<SdfRead>, Box<dyn std::error::Error>> {
    Ok(sdf::records(input.as_bytes(), &options).collect::<Result<_, _>>()?)
}

pub(crate) fn read_sdf_molecules(input: &str) -> Result<Vec<Topology>, Box<dyn std::error::Error>> {
    read_sdf_records(input)?
        .into_iter()
        .map(|record| exactly_one(record.molfile.structure.topology().clone(), "SDF record"))
        .collect::<Result<Vec<_>, _>>()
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

pub(crate) fn test_structure(topology: &Topology) -> Structure {
    let positions = test_positions(vec![Point3::default(); topology.atom_count()]);
    Structure::new(topology.clone(), positions).expect("test structure builds")
}

pub(crate) fn element_atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).expect("test element should be available"))
}

pub(crate) fn test_positions(points: Vec<Point3>) -> Positions {
    Positions::from_angstrom(points).expect("finite test positions")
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

pub(crate) fn implicit_h_wedge_geometry_molblock() -> &'static str {
    "\
implicit H geometry wedge
kekule

  4  3  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  4  0  0  0  0  0  0
    1.0000    0.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0000   -1.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
    0.0000   -1.0000    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  6  0  0  0
  1  3  1  0  0  0  0
  1  4  1  0  0  0  0
M  END
"
}

pub(crate) fn rdkit_rp6306_atrop_molblock() -> &'static str {
    include_str!(
        "../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/RP-6306_atrop1.mol"
    )
}

pub(crate) fn rdkit_rp6306_atrop3_molblock() -> &'static str {
    include_str!(
        "../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/RP-6306_atrop3.mol"
    )
}

pub(crate) fn rdkit_rp6306_atrop4_molblock() -> &'static str {
    include_str!(
        "../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/RP-6306_atrop4.mol"
    )
}

pub(crate) fn rdkit_bms986142_atrop4_molblock() -> &'static str {
    include_str!(
        "../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/BMS-986142_atrop4.mol"
    )
}

pub(crate) fn rdkit_bms986142_atrop5_molblock() -> &'static str {
    include_str!(
        "../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/BMS-986142_atrop5.mol"
    )
}

pub(crate) fn rdkit_jdq443_atrop1_molblock() -> &'static str {
    include_str!(
        "../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/JDQ443_atrop1.mol"
    )
}

pub(crate) fn rdkit_zm374979_atrop1_molblock() -> &'static str {
    include_str!(
        "../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/ZM374979_atrop1.mol"
    )
}

pub(crate) fn rdkit_zm374979_atrop2_molblock() -> &'static str {
    include_str!(
        "../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/ZM374979_atrop2.mol"
    )
}

pub(crate) fn rdkit_macrocycle8_ortho_wedge_molblock() -> &'static str {
    include_str!(
        "../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/macrocycle-8-ortho-wedge.mol"
    )
}

pub(crate) fn rdkit_macrocycle8_ortho_hash_molblock() -> &'static str {
    include_str!(
        "../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/macrocycle-8-ortho-hash.mol"
    )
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
    let doc = crate::mmcif::parse_str(input, Default::default()).unwrap();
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
