//! Failures name every atom they concern, the model's element domain is
//! readable before charging, and the model meets Kekule's charge contract.

use kekule_nagl::{NaglErrorKind, NaglModel};

#[test]
fn a_missing_bundle_names_its_file() {
    let directory = std::env::temp_dir().join("kekule-nagl-no-such-bundle");
    let error = NaglModel::load(&directory).unwrap_err();
    assert_eq!(*error.kind(), NaglErrorKind::Io);
    let path = error.path().unwrap().to_owned();
    assert!(path.starts_with(&directory), "{}", path.display());
    assert_eq!(
        error.to_string(),
        format!("Cannot read \"{}\".", path.display())
    );
    assert!(std::error::Error::source(&error)
        .unwrap()
        .downcast_ref::<std::io::Error>()
        .is_some());
    assert_eq!(NaglErrorKind::Io.to_string(), "reading a file failed");
}

/// Tests of the bundled Ash model.
#[cfg(feature = "ash")]
mod ash {
    /// `error` and every error of its `source()` chain as consecutive sentences,
    /// as an application writes them: empty texts and a cause whose text repeats
    /// the previous one are skipped, and each sentence starts upper case and ends
    /// with a full stop.
    fn error_chain(error: &(dyn std::error::Error + 'static)) -> String {
        let mut chain = String::new();
        let mut previous: Option<String> = None;
        let mut next = Some(error);
        while let Some(error) = next {
            next = error.source();
            let text = error.to_string();
            let text = text.trim();
            if text.is_empty() || previous.as_deref() == Some(text) {
                continue;
            }
            if previous.is_some() {
                chain.push(' ');
            }
            let mut characters = text.chars();
            if let Some(first) = characters.next() {
                chain.extend(first.to_uppercase());
                chain.push_str(characters.as_str());
            }
            if !text.ends_with(['.', '!', '?']) {
                chain.push('.');
            }
            previous = Some(text.to_owned());
        }
        chain
    }

    use kekule::charges;
    use kekule::diagnostics::ChemistryErrorKind;
    use kekule::molecule::Element;
    use kekule::smiles;
    use kekule::topology::{AtomIndex, Topology, TopologyEditor};
    use kekule_nagl::{NaglError, NaglErrorKind, NaglModel, NaglOrigin, NaglSource};

    fn molecule(text: &str) -> Topology {
        smiles::read(text, &Default::default()).unwrap().topology
    }

    /// Charges the only molecule of `topology`.
    fn assign(ash: &NaglModel, topology: &Topology) -> Result<kekule_nagl::NaglCharges, NaglError> {
        ash.assign_charges(topology.molecule(0).unwrap())
    }

    /// The molecules of `parts`, one after another.
    fn combined(parts: &[&Topology]) -> Topology {
        let mut editor = TopologyEditor::new();
        for part in parts {
            editor.append(part).unwrap();
        }
        editor.finish().unwrap().0
    }

    fn ids(indices: &[u32]) -> Vec<AtomIndex> {
        indices.iter().map(|&i| AtomIndex::new(i)).collect()
    }

    #[test]
    fn elements_outside_the_charge_model_name_every_such_atom() {
        let ash = NaglModel::ash().unwrap();
        let magnesium = Element::from_symbol("Mg").unwrap();
        // H0 Mg1 O2 Mg3 H4
        let error = assign(&ash, &molecule("[H][Mg]O[Mg][H]")).unwrap_err();
        assert_eq!(*error.kind(), NaglErrorKind::UnsupportedMolecule);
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
        let error = assign(&ash, &molecule("COC")).unwrap_err();
        assert_eq!(*error.kind(), NaglErrorKind::UnsupportedMolecule);
        assert_eq!(error.atoms(), ids(&[0, 2]));
        assert_eq!(
            error.to_string(),
            "Atoms 0 and 2 have implicit hydrogens. Add them as explicit atoms."
        );
        assert!(error.path().is_none());
        assert!(std::error::Error::source(&error).is_none());
    }

    #[test]
    fn radicals_are_refused_but_bare_metal_ions_are_none() {
        let ash = NaglModel::ash().unwrap();
        // H0 C1 H2 H3: the carbon is a radical.
        let error = assign(&ash, &molecule("[H][C]([H])[H]")).unwrap_err();
        assert_eq!(*error.kind(), NaglErrorKind::UnsupportedMolecule);
        assert_eq!(error.atoms(), ids(&[1]));
        assert_eq!(error.to_string(), "Atom 1 is a radical.");
        // The unpaired electrons of a bare metal ion make no radical, so the
        // ion reaches the model's element domain.
        let error = assign(&ash, &molecule("[Cu+2]")).unwrap_err();
        assert_eq!(
            error.to_string(),
            "The NAGL model does not support element Cu of atom 0."
        );
        let error = assign(&ash, &molecule("[Cl]")).unwrap_err();
        assert_eq!(*error.kind(), NaglErrorKind::UnsupportedMolecule);
    }

    #[test]
    fn a_nitrogen_that_rdkit_separates_twice_is_refused() {
        // RDKit makes O=N#N [O-][N+]=[N-], which has a net charge.
        let ash = NaglModel::ash().unwrap();
        let error = assign(&ash, &molecule("O=N#N")).unwrap_err();
        assert_eq!(*error.kind(), NaglErrorKind::Chemistry);
        assert_eq!(
            error_chain(&error),
            "Cannot prepare the molecule. Separating the charges of pentavalent nitrogen \
             changes the total charge from 0 to -1."
        );
    }

    #[test]
    fn the_charge_model_charges_each_unique_molecule_once_and_names_failures() {
        let ash = NaglModel::ash().unwrap();
        let explicit = |text: &str| {
            let mut molecule = molecule(text);
            let perception = kekule::perception::Perception::of(&molecule).unwrap();
            kekule::hydrogens::add_hydrogens(&mut molecule, &perception, Default::default())
                .unwrap();
            molecule
        };
        let water = explicit("O");
        let topology = combined(&[&water, &explicit("CCO"), &water]);
        let assigned = charges::assign(&ash, topology).unwrap();
        let direct = assign(&ash, &explicit("O")).unwrap();
        assert_eq!(&assigned.charges()[..3], direct.charges);
        assert_eq!(&assigned.charges()[12..], direct.charges);
        assert_eq!(assigned.origins().len(), 3);
        for origin in assigned.origins() {
            assert_eq!(origin.model().as_str(), "openff.nagl");
            assert_eq!(origin.model_id(), Some("openff-gnn-am1bcc-1.0.0"));
            let detail = origin.detail::<NaglOrigin>().unwrap();
            assert!(matches!(detail.source, NaglSource::Lookup { .. }));
            assert_eq!(&detail.model, ash.identity());
        }
        // Both water molecules carry the origin of water charged alone.
        for water in [0, 2] {
            let detail = assigned.origins()[water].detail::<NaglOrigin>();
            assert_eq!(detail, Some(&direct.origin()));
        }

        // Water is atoms 0 to 2, and H3 Mg4 H5 the second molecule.
        let topology = combined(&[&explicit("O"), &molecule("[H][Mg][H]")]);
        let error = charges::assign(&ash, topology).unwrap_err();
        assert_eq!(
            error.kind(),
            &ChemistryErrorKind::ChargeModel { molecule: Some(1) },
            "{error}"
        );
        let source = std::error::Error::source(&error)
            .unwrap()
            .downcast_ref::<NaglError>()
            .unwrap();
        // Failures name atoms by their topology indices.
        assert_eq!(source.atoms(), ids(&[4]));
        assert_eq!(
            error_chain(&error),
            "Cannot assign charges to molecule 1. \
             The NAGL model does not support element Mg of atom 4."
        );
    }
}
