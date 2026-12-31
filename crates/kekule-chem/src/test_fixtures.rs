//! Fixtures shared by unit tests in several modules: readers of test input,
//! small molecules, perception helpers, and source-backed molblocks.
//!
//! Tests import what they use by name; nothing here is glob-imported.

use crate::diagnostics::ChemistryError;
use crate::perception::{Perceived, Perception};
use crate::smiles as smiles_api;
use crate::smiles::SmilesRead;
use crate::{
    normalization::{canonicalize_molecule_for_publication, NormalizationReport},
    stereo::marks::BondMark,
};
use kekule_core::math::Point3;
use kekule_core::structure::Positions;
use kekule_core::topology::{AtomIndex, BondIndex, Topology, TopologyEditor};
use kekule_core::{
    molecule::{Atom, AtomRadical, BondOrder, Element, ImplicitHydrogens},
    stereo::{StereoElement, StereoElementId, StereoElementKind, StereoGroup, StereoGroupId},
};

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

/// The 0-based byte offset of a SMILES or SMARTS failure within its record.
pub(crate) fn byte_offset(error: &kekule_core::diagnostics::FormatError) -> usize {
    error
        .location()
        .and_then(|location| location.column())
        .expect("SMILES and SMARTS failures carry a byte column")
        - 1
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

pub(crate) fn perceive(molecule: &Topology) -> Result<Perception, Box<dyn std::error::Error>> {
    Ok(Perception::of(molecule)?)
}

/// The canonical SMILES of `molecule`, and that SMILES read back with its
/// perception.
pub(crate) fn canonical_smiles_round_trip(
    molecule: Perceived<'_>,
) -> (String, Topology, Perception) {
    let written = smiles_api::write(molecule, smiles_api::SmilesWriteOptions::canonical())
        .map(|(text, _)| text)
        .unwrap_or_else(|error| panic!("canonical SMILES should write: {error}"));
    let reparsed = read_smiles(&written)
        .unwrap_or_else(|error| panic!("canonical output should parse: {written}: {error}"));
    let perception = perceive(&reparsed)
        .unwrap_or_else(|error| panic!("canonical output should perceive: {written}: {error}"));
    (written, reparsed, perception)
}

pub(crate) fn read_smiles_with_report(
    input: &str,
) -> Result<SmilesRead, Box<dyn std::error::Error>> {
    Ok(smiles_api::read(input, &Default::default())?)
}

pub(crate) trait CanonicalizeFixture {
    fn canonicalize_fixture(&mut self) -> Result<NormalizationReport, ChemistryError>;

    fn canonicalize_fixture_with_source_stereo(
        &mut self,
        source_stereo: &[BondMark],
    ) -> Result<NormalizationReport, ChemistryError>;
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

pub(crate) fn element_atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).expect("test element should be available"))
}

pub(crate) fn aromatic_carbon_no_hydrogens() -> Atom {
    let mut atom = carbon();
    atom = atom.with_hydrogens(ImplicitHydrogens::Fixed(0));
    atom
}

pub(crate) fn charged_atom(symbol: &str, formal_charge: i8) -> Atom {
    let mut atom = element_atom(symbol);
    atom = atom.with_formal_charge(formal_charge);
    atom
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

pub(crate) fn test_positions(points: Vec<Point3>) -> Positions {
    Positions::from_angstrom(points).expect("finite test positions")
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

#[derive(Debug, Clone, PartialEq)]
struct RepresentedAtomSnapshot {
    element: Element,
    isotope: Option<u16>,
    formal_charge: i8,
    radical: Option<AtomRadical>,
    hydrogens: ImplicitHydrogens,
    atom_map: Option<u32>,
}

#[derive(Debug, Clone, PartialEq)]
struct RepresentedBondSnapshot {
    a: AtomIndex,
    b: AtomIndex,
    order: BondOrder,
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct RepresentedStereoElementSnapshot {
    kind: StereoElementKind,
    group: Option<StereoGroupId>,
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
            .atom_ids()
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

/// Bypasses checked insertion so validation can observe malformed stereo.
pub(crate) fn insert_unchecked_stereo(
    editor: &mut TopologyEditor,
    element: StereoElement,
) -> StereoElementId {
    editor.push_stereo_element_unchecked(element)
}

// Test-only re-encoding of focused source fixtures. No chemistry is generated.
