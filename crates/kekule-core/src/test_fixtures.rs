//! Fixtures shared by unit tests in several modules: small atoms and
//! molecules, and hand-built topologies for tests that need what the SMILES
//! reader of `kekule-chem` would give, which core cannot call.
//!
//! Tests import what they use by name; nothing here is glob-imported.

use crate::math::Point3;
use crate::structure::Positions;
use crate::topology::{AtomIndex, BondIndex, Topology, TopologyEditor};
use crate::{
    molecule::{Atom, BondOrder, Element, ImplicitHydrogens},
    stereo::{
        DoubleBondOrientation, DoubleBondStereo, StereoCarrier, StereoElement, StereoElementKind,
        TetrahedralOrientation, TetrahedralStereo,
    },
};

pub(crate) fn carbon() -> Atom {
    Atom::new(Element::from_symbol("C").expect("carbon should be available"))
}

pub(crate) fn oxygen() -> Atom {
    Atom::new(Element::from_symbol("O").expect("oxygen should be available"))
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

/// The atoms (element and implicit hydrogens), bonds and stereo elements of
/// one [`smiles_topology`] input.
type SmilesTopology = (
    &'static [(&'static str, ImplicitHydrogens)],
    &'static [(u32, u32, BondOrder)],
    Vec<StereoElement>,
);

/// The topology `kekule_chem::smiles::read(smiles)` gives, built with the
/// editor: the same atoms with the same implicit hydrogens, bonds and stereo,
/// in the same order. Covers the inputs core tests use.
pub(crate) fn smiles_topology(smiles: &str) -> Topology {
    use BondOrder::{Double, Single};
    use ImplicitHydrogens::{Fixed, Inferred};
    let atom = |index: u32| StereoCarrier::Atom(AtomIndex::new(index));
    let tetrahedral = |center: u32, carriers: [StereoCarrier; 4]| {
        StereoElement::new(StereoElementKind::Tetrahedral(TetrahedralStereo {
            center: AtomIndex::new(center),
            carriers,
            orientation: Some(TetrahedralOrientation::Clockwise),
        }))
    };
    let (atoms, bonds, stereo): SmilesTopology = match smiles {
        "F[C@](Cl)(Br)I" => (
            &[
                ("F", Inferred),
                ("C", Fixed(0)),
                ("Cl", Inferred),
                ("Br", Inferred),
                ("I", Inferred),
            ],
            &[
                (0, 1, Single),
                (1, 2, Single),
                (1, 3, Single),
                (1, 4, Single),
            ],
            vec![tetrahedral(1, [atom(0), atom(2), atom(3), atom(4)])],
        ),
        "F[C@H](Cl)[C@H](F)Cl" => (
            &[
                ("F", Inferred),
                ("C", Fixed(1)),
                ("Cl", Inferred),
                ("C", Fixed(1)),
                ("F", Inferred),
                ("Cl", Inferred),
            ],
            &[
                (0, 1, Single),
                (1, 2, Single),
                (1, 3, Single),
                (3, 4, Single),
                (3, 5, Single),
            ],
            vec![
                tetrahedral(
                    1,
                    [atom(0), atom(2), atom(3), StereoCarrier::ImplicitHydrogen],
                ),
                tetrahedral(
                    3,
                    [atom(1), atom(4), atom(5), StereoCarrier::ImplicitHydrogen],
                ),
            ],
        ),
        "C[S@](=O)CC" => (
            &[
                ("C", Inferred),
                ("S", Fixed(0)),
                ("O", Inferred),
                ("C", Inferred),
                ("C", Inferred),
            ],
            &[
                (0, 1, Single),
                (1, 2, Double),
                (1, 3, Single),
                (3, 4, Single),
            ],
            vec![tetrahedral(
                1,
                [atom(0), atom(2), atom(3), StereoCarrier::ImplicitLonePair],
            )],
        ),
        "CCCC" => (
            &[
                ("C", Inferred),
                ("C", Inferred),
                ("C", Inferred),
                ("C", Inferred),
            ],
            &[(0, 1, Single), (1, 2, Single), (2, 3, Single)],
            vec![],
        ),
        "CCC1CC1" => (
            &[
                ("C", Inferred),
                ("C", Inferred),
                ("C", Inferred),
                ("C", Inferred),
                ("C", Inferred),
            ],
            &[
                (0, 1, Single),
                (1, 2, Single),
                (2, 3, Single),
                (3, 4, Single),
                (2, 4, Single),
            ],
            vec![],
        ),
        "F/C=C/F" => (
            &[
                ("F", Inferred),
                ("C", Inferred),
                ("C", Inferred),
                ("F", Inferred),
            ],
            &[(0, 1, Single), (1, 2, Double), (2, 3, Single)],
            vec![StereoElement::new(StereoElementKind::DoubleBond(
                DoubleBondStereo {
                    bond: BondIndex::new(1),
                    left: AtomIndex::new(1),
                    right: AtomIndex::new(2),
                    left_carrier: atom(0),
                    right_carrier: atom(3),
                    orientation: Some(DoubleBondOrientation::Opposite),
                },
            ))],
        ),
        "F[C@]1(Cl)CCNC1" => (
            &[
                ("F", Inferred),
                ("C", Fixed(0)),
                ("Cl", Inferred),
                ("C", Inferred),
                ("C", Inferred),
                ("N", Inferred),
                ("C", Inferred),
            ],
            &[
                (0, 1, Single),
                (1, 2, Single),
                (1, 3, Single),
                (3, 4, Single),
                (4, 5, Single),
                (5, 6, Single),
                (1, 6, Single),
            ],
            vec![tetrahedral(1, [atom(0), atom(2), atom(3), atom(6)])],
        ),
        other => panic!("no hand-built topology for SMILES {other:?}"),
    };
    let mut editor = TopologyEditor::new();
    for &(symbol, hydrogens) in atoms {
        editor
            .add_atom(element_atom(symbol).with_hydrogens(hydrogens))
            .expect("atom identifier capacity");
    }
    for &(a, b, order) in bonds {
        editor
            .add_bond(AtomIndex::new(a), AtomIndex::new(b), order)
            .expect("fixture bond");
    }
    for element in stereo {
        editor.add_stereo_element(element).expect("fixture stereo");
    }
    editor.finish().expect("fixture topology").0
}
