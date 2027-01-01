//! Fixtures shared by unit tests in several modules: readers of test input,
//! small molecules, perception helpers, and source-backed molblocks.
//!
//! Tests import what they use by name; nothing here is glob-imported.

use crate::diagnostics::ChemistryError;
use crate::normalization::{canonicalize_molecule_for_publication, NormalizationReport};
use crate::perception::Perception;
use crate::smiles as smiles_api;
use kekule_core::topology::{AtomIndex, BondIndex, Topology, TopologyEditor};
use kekule_core::{
    molecule::{Atom, BondOrder, Element},
    stereo::{StereoElement, StereoElementKind},
};

pub(crate) fn carbon() -> Atom {
    Atom::new(Element::from_symbol("C").expect("carbon should be available"))
}

pub(crate) fn oxygen() -> Atom {
    Atom::new(Element::from_symbol("O").expect("oxygen should be available"))
}

pub(crate) fn read_smiles(input: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    Ok(smiles_api::read(input)?)
}

/// Reads `input` and asserts `orientation` at the atom `center` over
/// `carriers`. Interpretation drops a configuration at an atom that is no
/// stereocenter; tests of such assertions build it here.
pub(crate) fn read_smiles_asserting(
    input: &str,
    center: u32,
    carriers: [kekule_core::stereo::StereoCarrier; 4],
    orientation: kekule_core::stereo::TetrahedralOrientation,
) -> Topology {
    let mut editor = read_smiles(input).expect("test SMILES reads").into_editor();
    editor
        .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
            kekule_core::stereo::TetrahedralStereo {
                center: AtomIndex::new(center),
                carriers,
                orientation: Some(orientation),
            },
        )))
        .expect("test assertion is valid");
    editor.finish().expect("test molecule publishes").0
}

pub(crate) fn perceive(molecule: &Topology) -> Result<Perception, Box<dyn std::error::Error>> {
    Ok(Perception::perceive(molecule)?)
}

pub(crate) trait CanonicalizeFixture {
    fn canonicalize_fixture(&mut self) -> Result<NormalizationReport, ChemistryError>;
}

/// Applies a structural edit to a published test topology in place, without
/// publication's checks.
pub(crate) fn edit<R>(molecule: &mut Topology, edit: impl FnOnce(&mut TopologyEditor) -> R) -> R {
    let mut editor = molecule.clone().into_editor();
    let result = edit(&mut editor);
    *molecule = editor.into_unchecked();
    result
}

impl CanonicalizeFixture for Topology {
    fn canonicalize_fixture(&mut self) -> Result<NormalizationReport, ChemistryError> {
        edit(self, |editor| editor.canonicalize_fixture())
    }
}

impl CanonicalizeFixture for TopologyEditor {
    fn canonicalize_fixture(&mut self) -> Result<NormalizationReport, ChemistryError> {
        canonicalize_molecule_for_publication(self, None, &[])
    }
}

pub(crate) fn element_atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).expect("test element should be available"))
}

pub(crate) fn charged_atom(symbol: &str, formal_charge: i8) -> Atom {
    let mut atom = element_atom(symbol);
    atom = atom.with_formal_charge(formal_charge);
    atom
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

// Test-only re-encoding of focused source fixtures. No chemistry is generated.
