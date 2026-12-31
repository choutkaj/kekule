use super::*;
use kekule_core::fixed_u32_id::FixedId;
use std::error::Error as _;

#[test]
fn transparent_edit_forwards_the_inner_cause() {
    let cause = EditError::missing_atom(AtomIndex::from_index(3));
    let inner = EditError::property(cause.clone());
    let error = AnalysisError::edit(inner.clone());

    assert_eq!(error.to_string(), inner.to_string());
    assert_eq!(*error.kind(), AnalysisErrorKind::Edit(inner));
    let source = error.source().expect("the inner error's cause");
    assert_eq!(source.downcast_ref::<EditError>(), Some(&cause));
    assert!(source.source().is_none());
}
