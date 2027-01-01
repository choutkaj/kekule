//! Represented stereo: how its publication failures read.

use kekule_core::diagnostics::EditError;
use kekule_core::stereo::{StereoElementId, StereoGroupId, StereoViolation};

#[test]
fn stereo_publication_issues_have_diagnostic_display_messages() {
    let error = EditError::invalid_stereo(StereoViolation::DuplicateStereoGroupMember {
        group: StereoGroupId::new(2),
        element: StereoElementId::new(7),
    });
    assert_eq!(
        error.to_string(),
        "Stereo group 2 lists stereo element 7 twice."
    );
}
