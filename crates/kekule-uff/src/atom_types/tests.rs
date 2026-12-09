use super::*;

#[test]
fn every_label_names_one_row() {
    let mut labels: Vec<&str> = table::TABLE.iter().map(|row| row.label).collect();
    labels.sort_unstable();
    labels.dedup();
    assert_eq!(labels.len(), table::TABLE.len());
    for row in &table::TABLE {
        assert!(std::ptr::eq(lookup(row.label).unwrap(), row));
        assert!(
            row.r1 > 0.0 && row.x1 > 0.0 && row.d1 >= 0.0,
            "{}",
            row.label
        );
    }
    // Labels typing can build but the table lacks.
    assert_eq!(lookup("S_6+6"), None);
    assert_eq!(lookup("Pb3+3"), None);
}

#[test]
fn rows_keep_rdkits_values_and_units() {
    let carbon = lookup("C_3").unwrap();
    assert_eq!(
        [
            carbon.r1,
            carbon.theta0,
            carbon.x1,
            carbon.d1,
            carbon.z1,
            carbon.v1,
            carbon.u1,
            carbon.xi
        ],
        [0.757, 109.47, 3.851, 0.105, 1.912, 2.119, 2.0, 5.343]
    );
    assert_eq!(
        carbon.theta0_radians(),
        109.47 * std::f64::consts::PI / 180.0
    );
    let kind = UffAtomType { parameters: carbon };
    assert_eq!(kind.bond_radius().into_value(), 0.757 * 0.1);
    assert_eq!(kind.vdw_distance().into_value(), 3.851 * 0.1);
    assert_eq!(kind.vdw_depth().into_value(), 0.105 * 4.184);
    assert_eq!(table::TABLE.first().unwrap().label, "H_");
}
