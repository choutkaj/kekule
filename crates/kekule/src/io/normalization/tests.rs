use super::*;

#[test]
fn aromatic_localization_limit_is_structured_and_transactional() {
    let mut molecule = crate::molecule::MoleculeEditor::new();
    let atoms = (0..6)
        .map(|_| {
            molecule
                .add_atom(Atom::new(
                    crate::molecule::Element::from_symbol("C").unwrap(),
                ))
                .unwrap()
        })
        .collect::<Vec<_>>();
    let aromatic_bonds = (0..6)
        .map(|index| {
            molecule
                .add_bond(atoms[index], atoms[(index + 1) % 6], BondOrder::Single)
                .unwrap()
        })
        .collect::<BTreeSet<_>>();
    let component = source_aromatic_bond_components(molecule.graph(), &aromatic_bonds)
        .into_iter()
        .next()
        .expect("imported aromatic component");
    let before = molecule.clone();

    let error =
        try_localize_aromatic_component_with_limit(&mut molecule, &component, &aromatic_bonds, 0)
            .expect_err("zero matching budget should fail structurally");

    assert!(matches!(
        error,
        NormalizationError::AromaticLocalizationLimit { limit, .. }
            if limit == LimitExceeded::new(Resource::SearchStates, 0, 1)
    ));
    assert_eq!(molecule, before);
}

#[test]
fn source_aromatic_bonds_count_once_whatever_order_they_hold() {
    // Localization alone orders source-aromatic bonds: a double bond another
    // step left on one, here two adjacent in benzene, counts as one unit and
    // gives way to a Kekule structure.
    let mut molecule = crate::molecule::MoleculeEditor::new();
    let atoms = (0..6)
        .map(|_| {
            let mut atom = Atom::new(crate::molecule::Element::from_symbol("C").unwrap());
            atom.hydrogens = crate::molecule::ImplicitHydrogens::Fixed(1);
            molecule.add_atom(atom).unwrap()
        })
        .collect::<Vec<_>>();
    let aromatic_bonds = (0..6)
        .map(|index| {
            let order = if index < 2 {
                BondOrder::Double
            } else {
                BondOrder::Single
            };
            molecule
                .add_bond(atoms[index], atoms[(index + 1) % 6], order)
                .unwrap()
        })
        .collect::<BTreeSet<_>>();

    localize_source_aromatic_bonds(&mut molecule, &aromatic_bonds).unwrap();

    for atom in atoms {
        let doubles = molecule
            .incident_bonds(atom)
            .into_iter()
            .flatten()
            .filter(|(_, bond)| bond.order == BondOrder::Double)
            .count();
        assert_eq!(doubles, 1);
    }
}

mod rewrites;
