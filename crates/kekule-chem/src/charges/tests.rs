use super::gasteiger::{parameters, Mode, PARAMETERS};

#[test]
fn the_gasteiger_table_is_rdkits_without_its_zero_row() {
    assert_eq!(PARAMETERS.len(), 31);
    for (index, (element, mode, _)) in PARAMETERS.iter().enumerate() {
        assert!(
            !PARAMETERS[..index]
                .iter()
                .any(|(other, other_mode, _)| other == element && other_mode == mode),
            "element {element} {mode:?} is listed twice"
        );
    }
    assert_eq!(parameters(6, Mode::Sp3), Some([7.98, 9.18, 1.88]));
    assert_eq!(
        parameters(16, Mode::SulfurDioxide),
        Some([12.00, 10.81, 1.20])
    );
    assert_eq!(parameters(13, Mode::Sp2), Some([5.795, 5.020, 0.695]));
    // RDKit's catch-all `X *` row has no counterpart, nor do rows RDKit lacks.
    assert_eq!(parameters(0, Mode::Any), None);
    assert_eq!(parameters(15, Mode::Sp), None);
    assert_eq!(parameters(11, Mode::Sp3), None);
}
