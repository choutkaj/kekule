use std::collections::BTreeMap;

use super::*;
use crate::components::{ComponentLinking, TemplateSources};

#[test]
fn stated_components_come_first() {
    let stated = BTreeMap::from([
        (
            "ALA".to_owned(),
            StatedComponent {
                linking: Some(ComponentLinking::Peptide),
                ..StatedComponent::default()
            },
        ),
        (
            "XYZ".to_owned(),
            StatedComponent {
                linking: Some(ComponentLinking::Nucleotide),
                parents: vec!["DA".to_owned()],
                ..StatedComponent::default()
            },
        ),
        (
            "QQQ".to_owned(),
            StatedComponent {
                linking: Some(ComponentLinking::Nucleotide),
                ..StatedComponent::default()
            },
        ),
        (
            "LOOP".to_owned(),
            StatedComponent {
                linking: Some(ComponentLinking::Peptide),
                parents: vec!["LOOP".to_owned()],
                ..StatedComponent::default()
            },
        ),
    ]);
    let sources = CodeSources::new(Some(&stated), TemplateSources::default());
    // A stated component without a code still takes the libraries' code.
    assert_eq!(
        sources.code("ALA", None).map(|code| code.code),
        Some("A".into())
    );
    let modified = sources.code("xyz", None).expect("stated parent");
    assert_eq!(
        (modified.as_str(), modified.origin()),
        ("A", CodeOrigin::Parent)
    );
    let unknown = sources.code("QQQ", Some("X")).expect("stated nucleotide");
    assert_eq!((unknown.as_str(), unknown.is_unknown()), ("N", true));
    assert_eq!(
        sources.code("LOOP", None).map(|code| code.code),
        Some("X".into())
    );
}
