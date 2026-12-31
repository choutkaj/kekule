use super::parameters::{parameters, TABLE};
use super::{equilibrate, erf, Atom};

/// The equations at real distances and coordination numbers are those of the
/// published model. The molecule is `01` of the MB16-43 set, with coordinates
/// in bohr and coordination numbers as tad-mctc 0.11.3 gives them, and the
/// charges are the reference values of multicharge's own tests (both
/// Apache-2.0, Grimme group).
#[test]
fn the_equations_reproduce_the_published_model() {
    // Atomic number, x, y, z, coordination number, charge.
    #[rustfmt::skip]
    let rows: [(u8, [f64; 3], f64, f64); 16] = [
        (11, [-1.85528263484662, 3.58670515364616, -2.41763729306344], 4.018217243384953, 0.773347759615437),
        (1, [4.40178023537845, 0.02338844412653, -4.95457749372945], 0.972247109465168, 0.107626897257271),
        (8, [-2.98706033463438, 4.76252065456814, 1.27043301573532], 1.98487635195765, -0.366999554268267),
        (1, [0.79980886075526, 1.41103455609189, -5.04655321620119], 1.471998982913326, 0.0492833775451616),
        (9, [-4.20647469409936, 1.8427576754846, 4.55038084858449], 0.996978323172462, -0.183332153007808),
        (1, [-3.5435612184397, -3.18835665176557, 1.46240021785588], 0.996288834201663, 0.233302084420314),
        (1, [2.70032160109941, 1.06818452504054, -1.73234650374438], 1.450787998272808, 0.0661837602813735),
        (8, [3.73114088824361, -2.07001543363453, 2.23160937604731], 1.990550553747708, -0.543944147972069),
        (7, [-1.75306819230397, 0.35951417150421, 1.05323406177129], 3.830423341846616, -0.270264297953247),
        (1, [5.41755788583825, -1.57881830078929, 1.75394002750038], 1.001851319739228, 0.266618970100409),
        (1, [-2.23462868255966, -2.13856505054269, 4.10922285746451], 0.996142041368325, 0.262725030332215),
        (17, [1.01565866207568, -3.21952154552768, -3.36050963020778], 1.923091246255107, -0.0715315061940473),
        (5, [2.42119255723593, 0.26626435093114, -3.9186247436056], 4.587001171261909, -0.373300836681036),
        (5, [-3.02526098819107, 2.53667889095925, 2.31664984740423], 3.804891390492068, 0.0384585142200261),
        (7, [-2.00438948664892, -2.2923513697722, 2.19782807357059], 3.940050094303507, -0.50585107646889),
        (13, [1.12226554109716, -1.36942007032045, 0.48455055461782], 5.271441837885234, 0.517677178773158),
    ];
    let atoms: Vec<Atom> = rows
        .iter()
        .map(|row| Atom::new(&parameters(row.0).unwrap(), row.2))
        .collect();
    let charges = equilibrate(&atoms, 0.0, |i, distances| {
        for (distance, row) in distances.iter_mut().zip(&rows) {
            let [x, y, z] = std::array::from_fn(|axis| rows[i].1[axis] - row.1[axis]);
            *distance = f64::hypot(x, y).hypot(z);
        }
    })
    .unwrap();
    for (charge, row) in charges.iter().zip(&rows) {
        assert!((charge - row.3).abs() < 1e-12, "{charge} {}", row.3);
    }
}

#[test]
fn the_table_runs_from_hydrogen_to_lawrencium() {
    assert_eq!(parameters(0), None);
    assert_eq!(parameters(104), None);
    assert_eq!(parameters(1), Some(TABLE[0]));
    assert_eq!(parameters(103), Some(TABLE[102]));
    let zinc = parameters(30).unwrap();
    assert_eq!(
        (zinc.chi, zinc.hardness, zinc.coordination),
        (1.04712861, 0.18338109, 0.02431998)
    );
    assert_eq!(
        (zinc.charge_radius, zinc.covalent_radius),
        (1.47080755, 109)
    );
    for row in TABLE {
        assert!(row.charge_radius > 0.0 && row.covalent_radius > 0);
    }
}

#[test]
fn the_error_function_is_exact_to_rounding() {
    for (x, expected) in [
        (0.1, 0.1124629160182849),
        (0.5, 0.5204998778130465),
        (1.0, 0.8427007929497149),
        (2.0, 0.9953222650189527),
        (3.0, 0.9999779095030014),
        (4.5, 0.9999999998033839),
        (5.9, 1.0),
        (7.0, 1.0),
    ] {
        let value: f64 = erf(x);
        assert!((value - expected).abs() < 1e-14, "{x}: {value}");
    }
    assert_eq!(erf(0.0), 0.0);
}
