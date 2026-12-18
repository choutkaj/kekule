//! Native NAGL charges, and the lookup and network paths behind them.

use kekule::{molecule::Molecule, smiles};

fn molecule(s: &str) -> Molecule {
    smiles::to_molecules(s).unwrap().remove(0)
}

#[test]
fn lookup_and_inference_paths_charge_any_size() {
    let model = crate::NaglModel::ash().unwrap();
    assert_eq!(model.lookup_entry_count(), 13944);
    // Isotope masses do not change the reference toolkit's charge lookup.
    let mut isotope = molecule("[2H]OC");
    isotope.perceive().unwrap();
    isotope.add_hydrogens(Default::default()).unwrap();
    let mut ordinary = molecule("[H]OC");
    ordinary.perceive().unwrap();
    ordinary.add_hydrogens(Default::default()).unwrap();
    let q = model.assign_charges(&isotope).unwrap();
    let expected = model.assign_charges(&ordinary).unwrap();
    assert_eq!(q.source, expected.source);
    assert_eq!(q.charges, expected.charges);
    let mut large = molecule(&"C".repeat(350));
    large.perceive().unwrap();
    large.add_hydrogens(Default::default()).unwrap();
    assert!(large.atom_count() > 1024);
    let assignment = model.assign_charges(&large).unwrap();
    assert!(matches!(assignment.source, crate::NaglSource::Inference));
    assert_eq!(assignment.model(), model.identity());
    assert_eq!(
        assignment.charges,
        model.infer_charges(&large).unwrap().charges
    );
    assert!(assignment.charges.value().iter().sum::<f64>().abs() < 1e-10);
    // Regression: inference had a 4096-atom cap.
    let mut oversized = molecule(&"C".repeat(1500));
    oversized.perceive().unwrap();
    oversized.add_hydrogens(Default::default()).unwrap();
    assert!(oversized.atom_count() > 4096);
    let assignment = model.assign_charges(&oversized).unwrap();
    assert_eq!(assignment.charges.value().len(), oversized.atom_count());
    assert!(assignment.charges.value().iter().sum::<f64>().abs() < 1e-10);
    assert_eq!(
        model.atom_features(&oversized).unwrap().len(),
        oversized.atom_count()
    );
    assert!(matches!(q.source, crate::NaglSource::Lookup { .. }));
}
