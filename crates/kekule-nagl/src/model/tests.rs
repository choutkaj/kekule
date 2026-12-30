use super::*;

#[test]
fn lookup_preparation_drops_isotopes_without_mutating_input() {
    // PubChem CID 143783 from the locked pubchem-100k corpus. The OpenFF
    // Toolkit's charge representation retains no isotopic masses.
    let mut input = kekule::smiles::to_topology("[2H]C([2H])([2H])C([2H])([2H])SCC").unwrap();
    let perception = kekule::perception::Perception::of(&input).unwrap();
    input
        .add_hydrogens(&perception, Default::default())
        .unwrap();
    let before = input.clone();
    let prepared = lookup_molecule(input.molecule(0).unwrap()).unwrap();
    assert!(prepared
        .topology
        .atoms()
        .all(|(_, a)| a.isotope().is_none()));
    assert_eq!(input, before);
    assert_eq!(prepared.topology.atom_count(), input.atom_count());
    assert_eq!(prepared.atoms, input.atom_ids().collect::<Vec<_>>());
}

#[test]
fn lookup_preparation_names_the_input_atoms_of_an_isotope_free_copy() {
    // Water is atoms 0 to 2; the deuterated methanol's carbon, atom 5, has
    // implicit hydrogens.
    let input = kekule::smiles::to_topology("[H]O[H].[2H]OC").unwrap();
    let error = lookup_molecule(input.molecule(1).unwrap()).unwrap_err();
    assert_eq!(error.kind(), ErrorKind::UnsupportedMolecule);
    assert_eq!(error.atoms(), [AtomIndex::new(5)]);
    assert_eq!(
        error.to_string(),
        "Atom 5 has implicit hydrogens. Add them as explicit atoms."
    );
}

#[cfg(feature = "ash")]
#[test]
fn lookup_selects_exact_entry_molecules_ignoring_isotopes() {
    // Heavy water selects the same Ash entry as water, as upstream does.
    let model = NaglModel::ash().unwrap();
    let select = |smiles: &str| {
        let m = kekule::smiles::to_topology(smiles).unwrap();
        model
            .lookup_key(m.molecule(0).unwrap())
            .unwrap()
            .map(str::to_owned)
    };
    assert_eq!(select("[H]O[H]").as_deref(), Some("InChI=1/H2O/h1H2"));
    assert_eq!(select("[2H]O[2H]"), select("[H]O[H]"));
    assert_eq!(
        select("[H]C([H])([H])[H]").as_deref(),
        Some("InChI=1/CH4/h1H4")
    );
}

#[test]
fn invalid_charge_outputs_fail_without_publishing() {
    let model = ModelIdentity::new("test".into(), "0".repeat(64)).unwrap();
    for values in [vec![], vec![f64::NAN], vec![f64::INFINITY]] {
        assert!(normalize_charges(values, 0, NaglSource::Inference, &model).is_err());
    }
    let q = normalize_charges(vec![0.2, 0.3], 1, NaglSource::Inference, &model).unwrap();
    assert_eq!(q.model(), &model);
    assert!((q.charges.iter().sum::<f64>() - 1.0).abs() < 1e-14);
}
