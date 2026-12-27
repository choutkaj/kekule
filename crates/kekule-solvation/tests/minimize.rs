//! What the crate is for: minimizing force-field molecules in implicit water.

mod common;

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

use common::{golden, structure, Golden};
use kekule::topology::Topology;
use kekule::units::{Quantity, KILOJOULE_PER_MOLE_PER_NANOMETER};
use kekule_mm::openff::ForceField;
use kekule_mm::MmPotential;
use kekule_nagl::NaglModel;
use kekule_potentials::{minimize, ComponentKey, MinimizationStatus, MinimizeOptions, Sum};
use kekule_solvation::{AlpbParameters, AlpbPotential};

/// The largest gradient norm of an atom at a stationary point, kJ/(mol nm).
const TOLERANCE: f64 = 0.1;

/// Drug-like molecules and ions with OpenFF Rosemary, from their reference
/// geometries to a stationary point.
#[test]
fn force_field_molecules_minimize_in_water() {
    let force_field = ForceField::rosemary().unwrap();
    let ash = NaglModel::ash().unwrap();
    let next = AtomicUsize::new(0);
    let minimized = AtomicUsize::new(0);
    std::thread::scope(|scope| {
        for _ in 0..4 {
            scope.spawn(|| {
                while let Some(golden) = golden().get(next.fetch_add(1, Ordering::Relaxed)) {
                    if golden.points.len() > 1 && reaches_a_minimum(golden, &force_field, &ash) {
                        minimized.fetch_add(1, Ordering::Relaxed);
                    }
                }
            });
        }
    });
    assert!(minimized.into_inner() >= 35);
}

/// Minimizes a molecule, or returns `false` where Rosemary does not cover it.
fn reaches_a_minimum(golden: &Golden, force_field: &ForceField, ash: &NaglModel) -> bool {
    let options = MinimizeOptions::default()
        .with_gradient_tolerance(Quantity::new(TOLERANCE, KILOJOULE_PER_MOLE_PER_NANOMETER))
        .unwrap()
        .with_max_iterations(20_000);
    let mut molecule = golden.molecule.clone();
    molecule.perceive().unwrap();
    let topology = Arc::new(Topology::from_molecule(molecule).unwrap());
    let Ok(solute) = force_field.parameterize(Arc::clone(&topology), ash) else {
        return false;
    };
    let charges = solute.to_partial_charges().unwrap();
    let water = AlpbPotential::new(&charges, &AlpbParameters::ash(), Default::default()).unwrap();
    let potential = Sum::builder(Arc::clone(&topology))
        .with_part(
            ComponentKey::from_static("test.solute"),
            MmPotential::new(solute.to_mm_system().unwrap()),
        )
        .with_part(ComponentKey::from_static("test.water"), water)
        .build()
        .unwrap();
    let start = structure(&topology, golden.points.clone());
    let result = minimize(&potential, start.as_structure_view(), &options).unwrap();
    assert_eq!(
        result.status(),
        MinimizationStatus::Converged,
        "{} after {} iterations",
        golden.id,
        result.iterations()
    );
    let last = result.final_evaluation();
    assert!(last.max_gradient_norm().into_value() <= TOLERANCE);
    assert!(last.energy().total().into_value() < result.initial_energy().total().into_value());
    true
}
