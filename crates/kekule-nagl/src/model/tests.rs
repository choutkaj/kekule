use super::*;

#[test]
fn lookup_preparation_drops_isotopes_without_mutating_input() {
    // PubChem CID 143783 from the locked pubchem-100k corpus. The OpenFF
    // Toolkit's charge representation retains no isotopic masses.
    let mut input =
        kekule_chem::smiles::read("[2H]C([2H])([2H])C([2H])([2H])SCC", &Default::default())
            .unwrap()
            .topology;
    let perception = kekule_chem::perception::Perception::of(&input).unwrap();
    kekule_chem::hydrogens::add_hydrogens(&mut input, &perception, Default::default()).unwrap();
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
    let input = kekule_chem::smiles::read("[H]O[H].[2H]OC", &Default::default())
        .unwrap()
        .topology;
    let error = lookup_molecule(input.molecule(1).unwrap()).unwrap_err();
    assert_eq!(*error.kind(), ErrorKind::UnsupportedMolecule);
    assert_eq!(error.atoms(), [AtomIndex::new(5)]);
    assert_eq!(
        error.to_string(),
        "Atom 5 has implicit hydrogens. Add them as explicit atoms."
    );
}

#[test]
fn an_unsupported_molecule_keeps_the_preparation_failures_causes() {
    let causes = |error: &(dyn std::error::Error + 'static)| {
        std::iter::successors(error.source(), |cause| cause.source())
            .map(ToString::to_string)
            .collect::<Vec<_>>()
    };
    for text in ["COC", "[H]C([H])([H])[C]([H])[H]"] {
        let input = kekule_chem::smiles::read(text, &Default::default())
            .unwrap()
            .topology;
        let error = prepare_molecule(input.molecule(0).unwrap()).unwrap_err();
        assert_eq!(*error.kind(), ErrorKind::UnsupportedMolecule, "{text}");
        // The failure displays the preparation failure transparently, so its
        // `source()` chain is that failure's own: no cause, as before.
        let preparation = prepare(input.molecule(0).unwrap(), policy()).unwrap_err();
        assert_eq!(error.to_string(), preparation.to_string());
        assert_eq!(causes(&error), causes(&preparation), "{text}");
        assert!(causes(&error).is_empty(), "{text}");
    }
}

#[cfg(feature = "ash")]
#[test]
fn lookup_selects_exact_entry_molecules_ignoring_isotopes() {
    // Heavy water selects the same Ash entry as water, as upstream does.
    let model = NaglModel::ash().unwrap();
    let select = |smiles: &str| {
        let m = kekule_chem::smiles::read(smiles, &Default::default())
            .unwrap()
            .topology;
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
    assert_eq!(q.model, model);
    assert!((q.charges.iter().sum::<f64>() - 1.0).abs() < 1e-14);
}
