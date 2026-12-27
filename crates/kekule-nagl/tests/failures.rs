//! Failures name every atom they concern, the model's element domain is
//! readable before charging, and the model meets Kekule's charge contract.

use kekule_nagl::{NaglErrorKind, NaglModel};

#[test]
fn a_missing_bundle_names_its_file() {
    let directory = std::env::temp_dir().join("kekule-nagl-no-such-bundle");
    let error = NaglModel::load(&directory).unwrap_err();
    assert_eq!(error.kind(), NaglErrorKind::Io);
    let path = error.path().unwrap().to_owned();
    assert!(path.starts_with(&directory), "{}", path.display());
    assert_eq!(
        error.to_string(),
        format!("Cannot read \"{}\".", path.display())
    );
    assert!(error
        .get_ref()
        .unwrap()
        .downcast_ref::<std::io::Error>()
        .is_some());
    assert_eq!(error.detail(), "");
    assert_eq!(NaglErrorKind::Io.to_string(), "reading a file failed");
}

/// Tests of the bundled Ash model.
#[cfg(feature = "ash")]
mod ash {
    use kekule::charges::{self, ChargeError};
    use kekule::diagnostics::ErrorChain;
    use kekule::molecule::{AtomId, Element, Molecule};
    use kekule::smiles;
    use kekule::topology::TopologyBuilder;
    use kekule_nagl::{NaglError, NaglErrorKind, NaglModel, NaglOrigin, NaglSource};

    fn molecule(text: &str) -> Molecule {
        smiles::to_molecules(text).unwrap().remove(0)
    }

    fn ids(indices: &[u32]) -> Vec<AtomId> {
        indices.iter().map(|&i| AtomId::new(i)).collect()
    }

    #[test]
    fn elements_outside_the_charge_model_name_every_such_atom() {
        let ash = NaglModel::ash().unwrap();
        let magnesium = Element::from_symbol("Mg").unwrap();
        // H0 Mg1 O2 Mg3 H4
        let error = ash
            .assign_charges(&molecule("[H][Mg]O[Mg][H]"))
            .unwrap_err();
        assert_eq!(error.kind(), NaglErrorKind::UnsupportedMolecule);
        assert_eq!(error.atoms(), ids(&[1, 3]));
        assert_eq!(
            error.to_string(),
            "The NAGL model does not support element Mg of atoms 1 and 3."
        );
        assert!(!ash.supports_element(magnesium));

        let elements = ash.elements();
        for symbol in ["H", "C", "N", "O", "F", "P", "S", "Cl", "Br", "I"] {
            let element = Element::from_symbol(symbol).unwrap();
            assert!(elements.contains(&element), "{symbol}");
            assert!(ash.supports_element(element));
        }
        assert!(!elements.contains(&magnesium));
        assert!(elements
            .windows(2)
            .all(|w| w[0].atomic_number() < w[1].atomic_number()));
    }

    #[test]
    fn implicit_hydrogens_name_their_atoms() {
        let ash = NaglModel::ash().unwrap();
        // C0 O1 C2: both carbons have implicit hydrogens.
        let error = ash.assign_charges(&molecule("COC")).unwrap_err();
        assert_eq!(error.kind(), NaglErrorKind::UnsupportedMolecule);
        assert_eq!(error.atoms(), ids(&[0, 2]));
        assert_eq!(
            error.to_string(),
            "Atoms 0 and 2 have implicit hydrogens. Add them as explicit atoms."
        );
        assert!(error.path().is_none());
        assert!(error.limit_exceeded().is_none());
        assert!(error.get_ref().is_none());
    }

    #[test]
    fn radicals_are_refused_but_bare_metal_ions_are_none() {
        let ash = NaglModel::ash().unwrap();
        // H0 C1 H2 H3: the carbon is a radical.
        let error = ash.assign_charges(&molecule("[H][C]([H])[H]")).unwrap_err();
        assert_eq!(error.kind(), NaglErrorKind::UnsupportedMolecule);
        assert_eq!(error.atoms(), ids(&[1]));
        assert_eq!(error.to_string(), "Atom 1 is a radical.");
        // The unpaired electrons of a bare metal ion make no radical, so the
        // ion reaches the model's element domain.
        let error = ash.assign_charges(&molecule("[Cu+2]")).unwrap_err();
        assert_eq!(
            error.to_string(),
            "The NAGL model does not support element Cu of atom 0."
        );
        let error = ash.assign_charges(&molecule("[Cl]")).unwrap_err();
        assert_eq!(error.kind(), NaglErrorKind::UnsupportedMolecule);
    }

    #[test]
    fn a_nitrogen_that_rdkit_separates_twice_is_refused() {
        // RDKit makes O=N#N [O-][N+]=[N-], which has a net charge.
        let ash = NaglModel::ash().unwrap();
        let error = ash.assign_charges(&molecule("O=N#N")).unwrap_err();
        assert_eq!(error.kind(), NaglErrorKind::Chemistry);
        assert_eq!(
            ErrorChain::new(&error).to_string(),
            "Cannot prepare the molecule. Separating the charges of pentavalent nitrogen \
             changes the total charge from 0 to -1."
        );
    }

    #[test]
    fn the_charge_model_charges_each_definition_once_and_names_failures() {
        let ash = NaglModel::ash().unwrap();
        let explicit = |text: &str| {
            let mut molecule = molecule(text);
            molecule.perceive().unwrap();
            molecule.add_hydrogens(Default::default()).unwrap();
            molecule
        };
        let mut builder = TopologyBuilder::new();
        let water = builder.add_molecule_definition(explicit("O")).unwrap();
        let ethanol = builder.add_molecule_definition(explicit("CCO")).unwrap();
        builder.add_instance(water).unwrap();
        builder.add_instance(ethanol).unwrap();
        builder.add_instance(water).unwrap();
        let topology = builder.build().unwrap();
        let assigned = charges::assign(&ash, topology.clone()).unwrap();
        let direct = ash.assign_charges(&explicit("O")).unwrap();
        assert_eq!(
            &assigned.charges().value()[..3],
            direct.charges().value().as_slice()
        );
        assert_eq!(
            &assigned.charges().value()[12..],
            direct.charges().value().as_slice()
        );
        assert_eq!(assigned.origins().len(), 3);
        for origin in assigned.origins() {
            assert_eq!(origin.model().as_str(), "openff.nagl");
            assert_eq!(origin.model_id(), Some("openff-gnn-am1bcc-1.0.0"));
            let detail = origin.detail::<NaglOrigin>().unwrap();
            assert!(matches!(detail.source(), NaglSource::Lookup { .. }));
            assert_eq!(detail.model(), ash.identity());
        }
        // Both water instances carry the origin of water charged alone.
        for water in [0, 2] {
            let detail = assigned.origins()[water].detail::<NaglOrigin>();
            assert_eq!(detail, Some(&direct.origin()));
        }

        let mut builder = TopologyBuilder::new();
        let water = builder.add_molecule_definition(explicit("O")).unwrap();
        let magnesium = builder
            .add_molecule_definition(molecule("[H][Mg][H]"))
            .unwrap();
        builder.add_instance(water).unwrap();
        builder.add_instance(magnesium).unwrap();
        let error = charges::assign(&ash, builder.build().unwrap()).unwrap_err();
        let ChargeError::Model {
            definition: Some(definition),
            ..
        } = &error
        else {
            panic!("{error}");
        };
        assert_eq!(*definition, magnesium);
        let source = std::error::Error::source(&error)
            .unwrap()
            .downcast_ref::<NaglError>()
            .unwrap();
        assert_eq!(source.atoms(), ids(&[1]));
        assert_eq!(
            ErrorChain::new(&error).to_string(),
            "Cannot assign charges to definition 1. \
             The NAGL model does not support element Mg of atom 1."
        );
    }
}
