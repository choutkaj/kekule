//! Agreement with the reference implementations, which the parameters were
//! fitted with, over 33 neutral molecules and ions.

mod common;

use common::{assert_close, golden, norm, structure, Expected};
use kekule::charges::{assign, Gasteiger};
use kekule::structure::Structure;
use kekule::topology::TopologyAtomIndex;
use kekule_alpb::{AlpbOptions, AlpbParameters, AlpbPotential};
use kekule_potentials::Potential;

/// Relative to the value, or absolute below 1 kJ/mol.
const TOLERANCE: f64 = 1e-10;

#[track_caller]
fn assert_matches(potential: &AlpbPotential, structure: &Structure, expected: &Expected, id: &str) {
    let evaluation = potential.evaluate(structure.as_structure_view()).unwrap();
    let components = evaluation.energy().components();
    assert_eq!(components.len(), expected.energies.len());
    for (component, &energy) in components.iter().zip(&expected.energies) {
        let what = format!("{id} {}", component.key());
        assert_close(component.energy().into_value(), energy, TOLERANCE, &what);
    }
    assert_close(
        evaluation.energy().total().into_value(),
        expected.energies.iter().sum(),
        TOLERANCE,
        id,
    );
    assert_close(
        norm(evaluation.gradient().into_value()),
        expected.gradient_norm,
        TOLERANCE,
        &format!("{id} gradient"),
    );
}

#[test]
fn atom_types_energies_and_gradients_match_the_reference() {
    assert_eq!(golden().len(), 33);
    for golden in golden() {
        let (potential, structure) = golden.prepare();
        let types: Vec<_> = (0..golden.charges.len())
            .map(|i| {
                let index = TopologyAtomIndex::new(u32::try_from(i).unwrap());
                potential.atom_type_at(index).unwrap()
            })
            .collect();
        assert_eq!(types, golden.atom_types, "{}", golden.id);
        assert_matches(&potential, &structure, &golden.ash, &golden.id);
    }
}

#[test]
fn gasteiger_charges_and_their_set_match_the_reference() {
    for golden in golden() {
        let topology = golden.topology();
        let charges = assign(&Gasteiger::default(), topology.clone()).unwrap();
        let parameters = AlpbParameters::for_charges(&charges).unwrap();
        let potential = AlpbPotential::new(&charges, &parameters, AlpbOptions::default()).unwrap();
        let structure = structure(&topology, golden.points.clone());
        assert_matches(&potential, &structure, &golden.gasteiger, &golden.id);
    }
}
