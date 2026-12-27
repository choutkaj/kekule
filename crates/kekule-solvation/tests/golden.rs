//! Agreement with the reference implementation, which the parameters were
//! fitted with, over molecules and ions that cover every atom type of its data.

mod common;

use common::{assert_close, golden, golden_eeq_graph, norm, Golden};
use kekule::math::Vector3;
use kekule::topology::TopologyAtomIndex;
use kekule_potentials::Potential;
use kekule_solvation::AlpbParameters;

/// Relative to the value, or absolute below 1 kJ/mol.
const TOLERANCE: f64 = 1e-10;

#[test]
fn atom_types_energies_and_gradients_match_the_reference() {
    assert_reproduced(golden(), &AlpbParameters::ash());
    assert_reproduced(golden_eeq_graph(), &AlpbParameters::eeq_graph());
}

fn assert_reproduced(molecules: &[Golden], parameters: &AlpbParameters) {
    assert!(molecules.len() > 40);
    for golden in molecules {
        let id = &golden.id;
        let (potential, structure) = golden.prepare_with(parameters);
        let types: Vec<_> = (0..golden.charges.len())
            .map(|i| {
                let index = TopologyAtomIndex::new(u32::try_from(i).unwrap());
                potential.atom_type_at(index).unwrap()
            })
            .collect();
        assert_eq!(types, golden.atom_types, "{id}");
        let evaluation = potential.evaluate(structure.as_structure_view()).unwrap();
        let components = evaluation.energy().components();
        assert_eq!(components.len(), golden.energies.len());
        for (component, &energy) in components.iter().zip(&golden.energies) {
            let what = format!("{id} {}", component.key());
            assert_close(component.energy().into_value(), energy, TOLERANCE, &what);
        }
        let gradient = evaluation.gradient().into_value();
        assert_eq!(gradient.len(), golden.gradient.len());
        let differences = gradient.iter().zip(&golden.gradient);
        let difference: Vec<Vector3> = differences.map(|(&a, &b)| a - b).collect();
        assert!(
            norm(&difference) <= TOLERANCE * norm(&golden.gradient).max(1.0),
            "{id} gradient"
        );
    }
}
