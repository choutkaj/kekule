//! Valence perception failures and their violations.
use kekule::molecule::{Atom, AtomRadical, Bond, BondOrder, Element, ImplicitHydrogens};
use kekule::perception::valence::{
    self as valence_api, ValenceModel, ValenceOptions, ValenceValidation, ValenceViolation,
};
use kekule::perception::Perception;
use kekule::stereo::{StereoElement, StereoElementId, StereoGroup, StereoGroupId};
use kekule::topology::Topology;
use kekule::topology::TopologyEditor;
use kekule::topology::{AtomIndex, BondIndex};

fn isolated_valence_state(
    symbol: &str,
    formal_charge: i8,
    radical: Option<AtomRadical>,
    hydrogens: ImplicitHydrogens,
) -> (Topology, AtomIndex) {
    let mut editor = TopologyEditor::new();
    let atom = Atom::new(Element::from_symbol(symbol).unwrap())
        .with_formal_charge(formal_charge)
        .with_radical(radical)
        .with_hydrogens(hydrogens);
    let id = editor.add_atom(atom).unwrap();
    (editor.finish().unwrap().0, id)
}

/// Builds an inference-enabled center whose hydrogens are `graph_hydrogens`
/// separate graph atoms, so they occupy valence without fixing its count.
fn valence_state_with_graph_hydrogens(
    symbol: &str,
    formal_charge: i8,
    radical: Option<AtomRadical>,
    graph_hydrogens: usize,
) -> (Topology, AtomIndex) {
    let mut editor = TopologyEditor::new();
    let atom = Atom::new(Element::from_symbol(symbol).unwrap())
        .with_formal_charge(formal_charge)
        .with_radical(radical);
    let id = editor.add_atom(atom).unwrap();
    for _ in 0..graph_hydrogens {
        let hydrogen = editor
            .add_atom(Atom::new(Element::from_symbol("H").unwrap()))
            .unwrap();
        editor.add_bond(id, hydrogen, BondOrder::Single).unwrap();
    }
    (editor.finish().unwrap().0, id)
}

/// Complete primary molecule state, excluding only `Perception`.
#[derive(Debug, PartialEq)]
struct RepresentedMoleculeSnapshot {
    atoms: Vec<(AtomIndex, Atom)>,
    bonds: Vec<(BondIndex, Bond)>,
    adjacency: Vec<Vec<BondIndex>>,
    stereo_elements: Vec<(StereoElementId, StereoElement)>,
    stereo_groups: Vec<(StereoGroupId, StereoGroup)>,
}

fn represented_molecule_snapshot(molecule: &Topology) -> RepresentedMoleculeSnapshot {
    RepresentedMoleculeSnapshot {
        atoms: molecule
            .atoms()
            .map(|(id, atom)| (id, atom.clone()))
            .collect(),
        bonds: molecule
            .bonds()
            .map(|(id, bond)| (id, bond.clone()))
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
            .map(|(id, element)| (id, element.clone()))
            .collect(),
        stereo_groups: molecule
            .stereo_groups()
            .map(|(id, group)| (id, group.clone()))
            .collect(),
    }
}

#[test]
fn disabling_inferred_hydrogens_skips_radical_occupancy_checks() {
    // RDKit 2026.03.3 Atom::UpdatePropertyCache accepts represented CH4 with
    // an explicitly assigned radical when noImplicit is true. It rejects the
    // same occupancy when implicit-valence calculation is enabled.
    let radical = AtomRadical::new(1, Some(2));
    for ((molecule, atom), succeeds) in [
        (
            isolated_valence_state("C", 0, radical, ImplicitHydrogens::Fixed(4)),
            true,
        ),
        (
            valence_state_with_graph_hydrogens("C", 0, radical, 4),
            false,
        ),
    ] {
        let represented = represented_molecule_snapshot(&molecule);
        let mut perception = Perception::empty(&molecule);
        let result = valence_api::perceive_valence(
            &molecule,
            &mut perception,
            ValenceModel::RdkitLike,
            Default::default(),
        );
        assert_eq!(result.is_ok(), succeeds);
        assert_eq!(represented_molecule_snapshot(&molecule), represented);
        if succeeds {
            assert_eq!(
                perception
                    .valence()
                    .and_then(|valence| valence.inferred_hydrogen_count(atom)),
                Some(0)
            );
        } else {
            assert_eq!(
                result.unwrap_err().violations(),
                [ValenceViolation::ValenceOccupancyExceeded {
                    atom,
                    explicit_valence: 4,
                    radical_electrons: 1,
                    charge_offset: 0,
                    max_allowed: 4,
                }]
            );
            assert_eq!(perception, Perception::empty(&molecule));
        }
    }
}

#[test]
fn strict_valence_rejects_excess_occupancy_even_without_bonds_or_declared_hydrogen() {
    for (symbol, charge, radical, hydrogens, charge_offset, max_allowed) in [
        (
            "O",
            0,
            AtomRadical::new(4, Some(5)),
            ImplicitHydrogens::Inferred,
            0,
            2,
        ),
        ("P", -8, None, ImplicitHydrogens::Fixed(0), 8, 5),
    ] {
        let (molecule, atom) = isolated_valence_state(symbol, charge, radical, hydrogens);
        let mut perception = Perception::empty(&molecule);
        let error = valence_api::perceive_valence(
            &molecule,
            &mut perception,
            ValenceModel::RdkitLike,
            Default::default(),
        )
        .expect_err("RDKit rejects the occupancy even when represented valence is zero");
        assert_eq!(
            error.violations(),
            [ValenceViolation::ValenceOccupancyExceeded {
                atom,
                explicit_valence: 0,
                radical_electrons: radical.map_or(0, |state| usize::from(state.electron_count())),
                charge_offset,
                max_allowed,
            }]
        );
        assert_eq!(perception, Perception::empty(&molecule));
        valence_api::perceive_valence(
            &molecule,
            &mut perception,
            ValenceModel::RdkitLike,
            ValenceOptions::default().with_validation(ValenceValidation::Permissive),
        )
        .unwrap();
        let valence = perception.valence().unwrap();
        assert_eq!(valence.inferred_hydrogen_count(atom), Some(0));
        // Installed valence records the policy it was perceived under.
        assert_eq!(
            (valence.model(), valence.validation()),
            (ValenceModel::RdkitLike, ValenceValidation::Permissive)
        );
    }
}

#[test]
fn isolated_hydrogen_charge_validation_is_specific_to_hydrogen_inference() {
    for charge in [-2, 2] {
        let (molecule, atom) =
            isolated_valence_state("H", charge, None, ImplicitHydrogens::Inferred);
        let mut perception = Perception::empty(&molecule);
        let error = valence_api::perceive_valence(
            &molecule,
            &mut perception,
            ValenceModel::RdkitLike,
            Default::default(),
        )
        .unwrap_err();
        assert_eq!(
            error.violations(),
            [ValenceViolation::InvalidFormalCharge {
                atom,
                formal_charge: charge
            }]
        );
        valence_api::perceive_valence(
            &molecule,
            &mut perception,
            ValenceModel::RdkitLike,
            ValenceOptions::default().with_validation(ValenceValidation::Permissive),
        )
        .unwrap();
        assert_eq!(
            perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(atom)),
            Some(0)
        );

        let (fixed, atom) = isolated_valence_state("H", charge, None, ImplicitHydrogens::Fixed(0));
        let mut perception = Perception::empty(&fixed);
        valence_api::perceive_valence(
            &fixed,
            &mut perception,
            ValenceModel::RdkitLike,
            Default::default(),
        )
        .unwrap();
        assert_eq!(
            perception
                .valence()
                .and_then(|valence| valence.inferred_hydrogen_count(atom)),
            Some(0)
        );
    }
}
