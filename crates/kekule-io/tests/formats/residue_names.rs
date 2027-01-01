//! Atom names a residue gives new atoms: numbered names of an element, and
//! names that avoid what the residue's templates place elsewhere.
use kekule_io::components::numbered;

#[test]
fn only_symbol_and_digits_are_numbered() {
    assert_eq!(numbered("C21", "C"), Some(21));
    assert_eq!(numbered("c7", "C"), Some(7));
    assert_eq!(numbered("CL1", "C"), None);
    assert_eq!(numbered("CA", "C"), None);
    assert_eq!(numbered("C", "C"), None);
    assert_eq!(numbered("CL12", "CL"), Some(12));
    assert_eq!(numbered("H", "HE"), None);
}

#[test]
fn new_atoms_never_take_a_name_the_template_places_elsewhere() {
    use kekule_core::molecule::Element;
    use kekule_io::components::ComponentLibrary;
    use kekule_io::components::ResidueNames;
    let library = ComponentLibrary::bundled();
    let templates = Some((
        library.get("LEU").unwrap(),
        library.variants("LEU").collect(),
    ));
    let mut names = ResidueNames::new(templates, ["N", "CA", "C", "O", "CB"].map(str::to_owned));
    let hydrogen = Element::from_atomic_number(1).unwrap();
    let mut allocate = |parent| names.allocate(hydrogen, Some(parent));
    // The template's own names, then the N terminus's conventional one.
    assert_eq!(
        ["N", "N", "N", "CA", "CB", "CB"].map(&mut allocate),
        ["H", "H2", "H1", "HA", "HB2", "HB3"]
    );
    // Elsewhere, numbers that no template name or terminal convention uses.
    assert_eq!(allocate("CB"), "H4");
    assert_eq!(allocate("N"), "H3");
}

#[test]
fn a_template_atom_taken_by_its_alternate_name_is_taken() {
    use kekule_core::molecule::Element;
    use kekule_io::components::ComponentLibrary;
    use kekule_io::components::ResidueNames;
    let library = ComponentLibrary::bundled();
    let templates = Some((
        library.get("LEU").unwrap(),
        library.variants("LEU").collect(),
    ));
    // `1HB` is the older name of `HB2`.
    let mut names = ResidueNames::new(templates, ["CA", "CB", "1HB"].map(str::to_owned));
    let hydrogen = Element::from_atomic_number(1).unwrap();
    assert_eq!(names.allocate(hydrogen, Some("CB")), "HB3");
}
