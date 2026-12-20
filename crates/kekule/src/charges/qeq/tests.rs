use super::coulomb::SlaterDensity;
use super::parameters::{parameters, TABLE};
use super::{
    equilibrate, reduced_gradient, reduced_hessian, repulsions, starting_charges, Cholesky,
    PlacedAtom, BOHR_PER_ANGSTROM, EXPONENT_SCALE, HARTREE, HYDROGEN_STARTS,
};

fn density(atomic_number: u8) -> SlaterDensity {
    let row = parameters(atomic_number).unwrap();
    let exponent =
        EXPONENT_SCALE * f64::from(2 * row.shell + 1) / (2.0 * row.radius * BOHR_PER_ANGSTROM);
    SlaterDensity::new(row.shell, exponent)
}

fn placed(atomic_number: u8, angstroms: [f64; 3]) -> PlacedAtom {
    let row = parameters(atomic_number).unwrap();
    PlacedAtom {
        chi: row.chi,
        hardness: row.hardness,
        density: density(atomic_number),
        hydrogen: atomic_number == 1,
        position: angstroms.map(|x| x * BOHR_PER_ANGSTROM),
    }
}

#[test]
fn the_table_runs_from_hydrogen_to_lawrencium() {
    assert_eq!(parameters(0), None);
    assert_eq!(parameters(104), None);
    for (number, chi, hardness, radius, shell) in [
        (1, 4.528, 13.8904, 0.371, 1),
        (6, 5.343, 10.126, 0.759, 2),
        (30, 5.106, 8.57, 1.22, 4),
        (55, 2.183, 3.422, 2.984, 6),
        (103, 3.5, 6.4, 1.64, 7),
    ] {
        let row = parameters(number).unwrap();
        assert_eq!(
            (row.chi, row.hardness, row.radius, row.shell),
            (chi, hardness, radius, shell)
        );
    }
    let shells = TABLE.map(|row| row.shell);
    assert!(shells.is_sorted());
}

/// `equilibrate` relies on this: the repulsions of densities are a positive
/// definite matrix, and a larger diagonal keeps it so.
#[test]
fn every_idempotential_but_hydrogens_is_at_least_its_densitys_self_repulsion() {
    for (index, row) in TABLE.iter().enumerate() {
        let number = u8::try_from(index + 1).unwrap();
        let density = density(number);
        let own = HARTREE * density.repulsion(density, 0.0);
        assert_eq!(own <= row.hardness, number != 1, "element {number}: {own}");
    }
}

/// Without hydrogens the energy has one minimum at any geometry, even with
/// atoms on top of one another.
#[test]
fn coincident_heavy_atoms_still_have_equilibrium_charges() {
    let atoms: Vec<_> = (2..=103).map(|number| placed(number, [0.0; 3])).collect();
    let charges = equilibrate(&atoms, -2.0).unwrap();
    assert!((charges.iter().sum::<f64>() + 2.0).abs() < 1e-9);
}

/// Four hydrogens crowded on one side of an oxygen: the energy is not convex
/// at the first starting charges, only at the second.
#[test]
fn crowded_hydrogens_reach_equilibrium_from_higher_charges() {
    let (sin, cos) = 0.39_f64.sin_cos();
    let (across, along) = (0.8 * sin, 0.8 * cos);
    let atoms = [
        placed(8, [0.0; 3]),
        placed(1, [along, across, 0.0]),
        placed(1, [along, -across, 0.0]),
        placed(1, [along, 0.0, across]),
        placed(1, [along, 0.0, -across]),
    ];
    let repulsion = repulsions(&atoms);
    let convex =
        |charges: &[f64]| Cholesky::new(reduced_hessian(&atoms, &repulsion, charges)).is_some();
    let starts = HYDROGEN_STARTS.map(|hydrogen| starting_charges(&atoms, 1.0, hydrogen));
    assert_eq!(starts.map(|charges| convex(&charges)), [false, true]);

    let charges = equilibrate(&atoms, 1.0).unwrap();
    assert!((charges.iter().sum::<f64>() - 1.0).abs() < 1e-12);
    assert!(convex(&charges));
    for difference in reduced_gradient(&atoms, &repulsion, &charges) {
        assert!(difference.abs() < 1e-10, "{difference}");
    }
}

/// Sodium and radium share their electronegativity but no other parameter.
#[test]
fn a_diatomic_of_two_elements_with_one_electronegativity_is_not_symmetric() {
    let atoms = [placed(11, [0.0; 3]), placed(88, [3.5, 0.0, 0.0])];
    assert_eq!(atoms[0].chi, atoms[1].chi);
    let charges = equilibrate(&atoms, 1.0).unwrap();
    assert!((charges[0] - charges[1]).abs() > 0.01, "{charges:?}");
    let [difference] = reduced_gradient(&atoms, &repulsions(&atoms), &charges)[..] else {
        panic!("two atoms have one reduced derivative");
    };
    assert!(difference.abs() < 1e-10, "{difference}");
}

/// Eight atoms, one lane block of the dot product, whose line search needs
/// every component of the slope.
#[test]
fn eight_atoms_reach_equilibrium() {
    let hydrogens = [
        [0.2, 0.5, 0.4],
        [1.2, 0.2, 0.7],
        [0.5, 1.3, 1.9],
        [1.5, 1.1, 0.4],
        [2.0, 0.1, 1.9],
        [1.5, 1.5, 1.3],
        [1.0, 0.1, 1.6],
    ];
    let mut atoms: Vec<_> = hydrogens.map(|position| placed(1, position)).into();
    atoms.insert(3, placed(8, [1.4, 2.0, 0.5]));
    let charges = equilibrate(&atoms, 2.0).unwrap();
    for difference in reduced_gradient(&atoms, &repulsions(&atoms), &charges) {
        assert!(difference.abs() < 1e-10, "{difference}");
    }
}
