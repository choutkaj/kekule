use super::ComponentFinding;

#[test]
fn unstated_charges_name_one_atom_or_several() {
    let unknown = |names: &[&str]| {
        ComponentFinding::ChargesUnknown {
            atom_names: names.iter().map(|name| (*name).to_owned()).collect(),
        }
        .to_string()
    };
    assert_eq!(
        unknown(&["N"]),
        r#"Atom "N" has no stated charge. It is read as neutral."#
    );
    assert_eq!(
        unknown(&["N", "CA", "O"]),
        r#"Atoms "N", "CA" and "O" have no stated charge. They are read as neutral."#
    );
}
