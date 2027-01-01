//! Sequences of chains.

use kekule_io::sequence::component_code;

#[test]
fn codes_name_their_parents() {
    let parents = |id: &str| {
        component_code(id).map(|code| {
            (
                code.parents().collect::<Vec<_>>().join(","),
                code.is_modified(),
            )
        })
    };
    assert_eq!(parents("ALA"), Some((String::new(), false)));
    assert_eq!(parents("MSE"), Some(("MET".into(), true)));
    assert_eq!(parents("SEP"), Some(("SER".into(), true)));
    assert_eq!(parents("CRO"), Some(("THR,TYR,GLY".into(), true)));
    assert_eq!(parents("02O"), Some(("ALA".into(), true)));
    assert_eq!(parents("004"), Some((String::new(), false)));
}
