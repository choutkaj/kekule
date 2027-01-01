//! Log weights of a structure set's geometries: how their failures read.

use std::error::Error;

use kekule_core::diagnostics::GeometryErrorKind;
use kekule_core::structure::observation::{check_log_weights, observations};

/// Accumulators once wrapped log-weight failures in a variant that displayed
/// the inner text; the failure is now the log-weight error itself, so its
/// text and its own cause, none, are what the chain shows.
#[test]
fn log_weight_failures_keep_their_text_and_cause() {
    let error = observations(3, Some(&[Some(0.0); 8])).unwrap_err();
    assert_eq!(
        error.kind(),
        &GeometryErrorKind::LogWeightCount {
            geometries: 3,
            log_weights: 8,
        }
    );
    assert_eq!(
        error.to_string(),
        "There are 8 log weights, but the structure set has 3 geometries."
    );
    assert!(error.source().is_none());

    let error = check_log_weights(1, &[Some(f64::NAN)]).unwrap_err();
    assert_eq!(
        error.kind(),
        &GeometryErrorKind::NonFiniteLogWeight { geometry: 0 }
    );
    assert_eq!(
        error.to_string(),
        "The log weight of geometry 0 is not finite."
    );
    assert!(error.source().is_none());

    let error = check_log_weights(1_001, &[None]).unwrap_err();
    assert_eq!(
        error.to_string(),
        "There are 1 log weight, but the structure set has 1,001 geometries."
    );
}
