//! Native NAGL charges, and the lookup and network paths behind them.

use kekule_chem::smiles;

use kekule_core::topology::Topology;

fn molecule(s: &str) -> Topology {
    smiles::read(s).unwrap()
}

#[test]
fn lookup_and_inference_paths_charge_any_size() {
    let model = crate::NaglModel::ash().unwrap();
    assert_eq!(model.lookup_entry_count(), 13944);
    // Isotope masses do not change the reference toolkit's charge lookup.
    let mut isotope = molecule("[2H]OC");
    let perception = kekule_chem::perception::Perception::perceive(&isotope).unwrap();
    isotope = kekule_chem::hydrogens::add_hydrogens(&isotope, &perception)
        .unwrap()
        .topology;
    let mut ordinary = molecule("[H]OC");
    let perception = kekule_chem::perception::Perception::perceive(&ordinary).unwrap();
    ordinary = kekule_chem::hydrogens::add_hydrogens(&ordinary, &perception)
        .unwrap()
        .topology;
    let q = model.assign_charges(isotope.molecule(0).unwrap()).unwrap();
    let expected = model.assign_charges(ordinary.molecule(0).unwrap()).unwrap();
    assert_eq!(q.source, expected.source);
    assert_eq!(q.charges, expected.charges);
    let mut large = molecule(&"C".repeat(350));
    let perception = kekule_chem::perception::Perception::perceive(&large).unwrap();
    large = kekule_chem::hydrogens::add_hydrogens(&large, &perception)
        .unwrap()
        .topology;
    assert!(large.atom_count() > 1024);
    let assignment = model.assign_charges(large.molecule(0).unwrap()).unwrap();
    assert!(matches!(assignment.source, crate::NaglSource::Inference));
    assert_eq!(&assignment.model, model.identity());
    assert_eq!(
        assignment.charges,
        model
            .infer_charges(large.molecule(0).unwrap())
            .unwrap()
            .charges
    );
    assert!(assignment.charges.iter().sum::<f64>().abs() < 1e-10);
    // Regression: inference had a 4096-atom cap.
    let mut oversized = molecule(&"C".repeat(1500));
    let perception = kekule_chem::perception::Perception::perceive(&oversized).unwrap();
    oversized = kekule_chem::hydrogens::add_hydrogens(&oversized, &perception)
        .unwrap()
        .topology;
    assert!(oversized.atom_count() > 4096);
    let assignment = model
        .assign_charges(oversized.molecule(0).unwrap())
        .unwrap();
    assert_eq!(assignment.charges.len(), oversized.atom_count());
    assert!(assignment.charges.iter().sum::<f64>().abs() < 1e-10);
    assert_eq!(
        model
            .atom_features(oversized.molecule(0).unwrap())
            .unwrap()
            .len(),
        oversized.atom_count()
    );
    assert!(matches!(q.source, crate::NaglSource::Lookup { .. }));
}
