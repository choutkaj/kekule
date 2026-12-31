use std::error::Error;

use crate::diagnostics::{EditError, EditErrorKind, GeometryError, GeometryErrorKind};

#[test]
fn a_transparent_cell_error_keeps_the_cell_errors_cause() {
    let cell = GeometryError::invalid_cell(Some(GeometryError::degenerate_cell()));
    let error = EditError::cell(cell.clone());
    assert_eq!(
        error.kind(),
        &EditErrorKind::Cell(GeometryErrorKind::InvalidCell)
    );
    assert_eq!(error.to_string(), cell.to_string());
    let cause = error.source().expect("the cell error's cause");
    assert_eq!(
        cause.to_string(),
        GeometryError::degenerate_cell().to_string()
    );
    assert!(cause.source().is_none());
}
