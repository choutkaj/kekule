use super::{fallbacks, AlpbParameters};

#[test]
fn the_shipped_sets_cover_their_elements() {
    for set in [AlpbParameters::ash(), AlpbParameters::eeq_graph()] {
        for element in ["H", "C", "N", "O", "F", "P", "S", "Cl", "Br", "I"] {
            assert!(set.resolve(element).is_some(), "{set:?} {element}");
        }
        assert!(set.resolve("Si").is_none(), "{set:?}");
    }
}

#[test]
fn a_type_without_an_entry_takes_that_of_its_shortened_form() {
    assert_eq!(
        fallbacks("N.plus.am").collect::<Vec<_>>(),
        ["N.plus.am", "N.plus", "N"]
    );
    let set =
        AlpbParameters::from_json(include_str!("../../tests/fixtures/parameters.json")).unwrap();
    assert_eq!(set.globals().shift, -2.5);
    let radius = |atom_type| set.resolve(atom_type).map(|values| values.born_radius);
    assert_eq!(radius("N.plus.am"), Some(0.14));
    assert_eq!(radius("N.ar"), Some(0.155));
    assert_eq!(radius("H.N"), Some(0.12));
    assert_eq!(radius("C"), None);
}
