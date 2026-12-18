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

/// The row `nearest` takes, by label.
fn nearest_label(label: &str, perceived: i32) -> Option<&'static str> {
    nearest(label, perceived).map(|row| row.label)
}

#[test]
fn a_label_without_a_row_takes_a_row_of_its_element() {
    // The oxidation-state flag first, then the nearest hybridization digit.
    assert_eq!(nearest_label("S_6+6", 6), Some("S_3+6"));
    assert_eq!(nearest_label("Fe2+2", 2), Some("Fe3+2"));
    assert_eq!(nearest_label("Fe5+2", 5), Some("Fe6+2"));
    assert_eq!(nearest_label("Ti2+4", 2), Some("Ti3+4"));
    assert_eq!(nearest_label("C_5", 5), Some("C_3"));
    assert_eq!(nearest_label("B_1", 1), Some("B_2"));
    // s counts as 0 and more than six orbitals as 7.
    assert_eq!(nearest_label("Fe+2", 0), Some("Fe3+2"));
    assert_eq!(nearest_label("Mo+6", 7), Some("Mo6+6"));
    // Without a row flagged alike, every row of the element competes.
    assert_eq!(nearest_label("Pb3+3", 3), Some("Pb3"));
    // A tie goes to the first row in table order.
    assert_eq!(nearest_label("W_3", 3), Some("W_3+4"));
    // Rows typing never builds are never taken.
    assert_eq!(nearest_label("H_1", 1), Some("H_"));
    assert_eq!(nearest_label("O_5", 5), Some("O_3"));
    assert_eq!(nearest_label("P_1+5", 1), Some("P_3+5"));
    // Lawrencium's row carries its symbol.
    assert_eq!(nearest_label("Lr+3", 0), Some("Lr6+3"));
    // Elements without a row.
    assert_eq!(nearest_label("Rf1", 1), None);
    assert_eq!(nearest_label("*", 0), None);
}

#[test]
fn every_row_of_an_element_shares_its_van_der_waals_parameters() {
    // Why a free ion's row is not an approximation.
    for row in &table::TABLE {
        for other in table::TABLE
            .iter()
            .filter(|o| o.label[..2] == row.label[..2])
        {
            assert_eq!((row.x1, row.d1), (other.x1, other.d1), "{}", row.label);
        }
    }
}
