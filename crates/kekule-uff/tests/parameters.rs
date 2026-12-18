//! UFF parameters by rule: bond stretches, angle forms and their special
//! cases, torsion barriers, inversions, exclusions and van der Waals terms.
//!
//! Expected values are UFF's formulas evaluated by hand in RDKit's units
//! (kcal/mol, Å) and converted; each case was also checked against RDKit
//! Release_2026_03_3 energies.

use std::f64::consts::PI;
use std::sync::Arc;

use kekule::math::Point3;
use kekule::molecule::AtomId;
use kekule::smiles;
use kekule::structure::{Positions, Structure};
use kekule::topology::{InstanceAtomId, MoleculeInstanceId, TopologyBuilder};
use kekule::units::{Quantity, NANOMETER};
use kekule_uff::UffParameters;

const KCAL: f64 = 4.184;

fn close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-12 * expected.abs().max(1.0),
        "{actual} != {expected}"
    );
}

/// `instances` copies of a SMILES molecule with explicit hydrogens, with
/// coordinates from `points` (one copy's worth, offset per copy) or at the
/// origin.
fn parameterize(text: &str, instances: usize, points: Option<&[[f64; 3]]>) -> UffParameters {
    let mut molecule = smiles::to_molecules(text).unwrap().remove(0);
    molecule.perceive().unwrap();
    molecule.add_hydrogens(Default::default()).unwrap();
    let mut builder = TopologyBuilder::new();
    let definition = builder.add_molecule_definition(molecule).unwrap();
    for _ in 0..instances {
        builder.add_instance(definition).unwrap();
    }
    let topology = Arc::new(builder.build().unwrap());
    let per_copy = topology.atom_count() / instances;
    let points = (0..topology.atom_count())
        .map(|i| match points {
            Some(points) => {
                let [x, y, z] = points[i % per_copy];
                Point3::new(x, y, z + (i / per_copy) as f64)
            }
            None => Point3::new(0.0, 0.0, 0.0),
        })
        .collect::<Vec<_>>();
    let structure = Structure::new(
        topology,
        Positions::new(Quantity::new(points, NANOMETER)).unwrap(),
    )
    .unwrap();
    kekule_uff::parameterize(structure.as_structure_view()).unwrap()
}

fn atom(instance: u32, local: u32) -> InstanceAtomId {
    InstanceAtomId::new(MoleculeInstanceId::new(instance), AtomId::new(local))
}

#[test]
fn bond_rest_lengths_and_force_constants_follow_uff() {
    // Ethane C0-C1: r0 = 2 * 0.757 Å, no electronegativity correction between
    // equal atoms; k = 2 * 332.06 * Z^2 / r0^3 with Z = 1.912.
    let p = parameterize("CC", 1, None);
    let bond = &p.bonds()[0];
    assert_eq!(bond.atoms(), [atom(0, 0), atom(0, 1)]);
    assert_eq!(bond.order(), 1.0);
    close(bond.length().into_value(), 0.1514);
    let k = 2.0 * 332.06 * 1.912 * 1.912 / 1.514_f64.powi(3);
    close(bond.k().into_value(), k * KCAL * 100.0);
    // C-H: the bond-order and electronegativity corrections of UFF's eq. 2-4.
    let (ri, rj, chi_i, chi_j) = (0.757_f64, 0.354_f64, 5.343_f64, 4.528_f64);
    let r_en = ri * rj * (chi_i.sqrt() - chi_j.sqrt()).powi(2) / (chi_i * ri + chi_j * rj);
    close(p.bonds()[1].length().into_value(), (ri + rj - r_en) / 10.0);
    // Benzene's aromatic bonds have order 1.5: r_BO = -0.1332 (2 ri) ln 1.5.
    let p = parameterize("c1ccccc1", 1, None);
    let ring = &p.bonds()[0];
    assert_eq!(ring.order(), 1.5);
    close(
        ring.length().into_value(),
        (2.0 * 0.729 - 0.1332 * 1.458 * 1.5_f64.ln()) / 10.0,
    );
}

#[test]
fn angle_forms_follow_the_central_atoms_geometry() {
    // Ethane: general form about sp3 carbon at 109.47 degrees.
    let p = parameterize("CC", 1, None);
    assert!(p.angles().iter().all(|a| a.periodicity().is_none()));
    close(p.angles()[0].angle().into_value(), 109.47_f64.to_radians());
    // Formaldehyde: trigonal carbon, periodicity 3.
    let p = parameterize("C=O", 1, None);
    assert!(p.angles().iter().all(|a| a.periodicity() == Some(3)));
    // Acetylene: linear carbon, periodicity 1.
    let p = parameterize("C#C", 1, None);
    assert!(p.angles().iter().all(|a| a.periodicity() == Some(1)));
    close(p.angles()[0].angle().into_value(), PI);
}

#[test]
fn sp2_atoms_in_small_rings_use_fixed_angles() {
    // Cyclopropene C0=C1-C2: the ring angle at an sp2 carbon is 60 degrees
    // and its exocyclic angles 150 degrees, both general-form; the sp3
    // carbon keeps its own angle.
    let p = parameterize("C1=CC1", 1, None);
    let at = |atoms: [u32; 3]| {
        p.angles()
            .iter()
            .find(|a| a.atoms() == atoms.map(|i| atom(0, i)))
            .unwrap()
    };
    let ring = at([1, 0, 2]);
    assert_eq!(ring.periodicity(), None);
    close(ring.angle().into_value(), 60_f64.to_radians());
    close(ring.k().into_value(), 1_472.701_055_808_008_5 * KCAL);
    close(at([1, 0, 3]).angle().into_value(), 150_f64.to_radians());
    close(at([1, 2, 0]).angle().into_value(), 109.47_f64.to_radians());
}

#[test]
fn trigonal_bipyramids_choose_their_axis_from_coordinates() {
    // PF5 with F2 and F4 axial (along z): bonds of P1 to F0, F2, F3, F4, F5.
    let points = [
        [0.158, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 0.158],
        [-0.079, 0.137, 0.0],
        [0.0, 0.0, -0.158],
        [-0.079, -0.137, 0.0],
    ];
    let p = parameterize("FP(F)(F)(F)F", 1, Some(&points));
    assert_eq!(p.angles().len(), 10);
    let axial = p
        .angles()
        .iter()
        .filter(|a| a.periodicity() == Some(2))
        .collect::<Vec<_>>();
    assert_eq!(axial.len(), 1);
    assert_eq!(axial[0].atoms(), [atom(0, 2), atom(0, 1), atom(0, 4)]);
    let equatorial = p.angles().iter().filter(|a| a.periodicity() == Some(3));
    assert_eq!(equatorial.count(), 3);
    let crossing = p.angles().iter().filter(|a| a.periodicity().is_none());
    assert_eq!(crossing.count(), 6);
}

#[test]
fn torsion_barriers_follow_the_central_bonds_hybridization() {
    // (SMILES, the first torsion's atoms, k in kcal/mol, n, phase)
    let cases: &[(&str, [u32; 4], f64, u8, f64)] = &[
        // sp3-sp3: V = sqrt(2.119 * 2.119), over nine torsions.
        ("CC", [2, 0, 1, 5], 2.119 / 9.0 / 2.0, 3, 0.0),
        // Two sp3 group 6 atoms: V = sqrt(2 * 2), n = 2.
        ("OO", [2, 0, 1, 3], 1.0, 2, 0.0),
        // sp2-sp2 single bond: eq. 17, V = 5 sqrt(2 * 2), over four.
        ("C=CC=C", [0, 1, 2, 3], 10.0 / 4.0 / 2.0, 2, PI),
        // The amide bond: eq. 17 between C_R and N_R.
        ("CC(N)=O", [0, 1, 2, 7], 10.0 / 4.0 / 2.0, 2, PI),
        // sp3 next to an sp2 atom bonded to another sp2 atom: V = 2, n = 3.
        ("C=CC", [0, 1, 2, 6], 2.0 / 6.0 / 2.0, 3, 0.0),
        // sp3-sp2 otherwise: V = 1, n = 6.
        ("C=CC", [5, 1, 2, 6], 1.0 / 6.0 / 2.0, 6, PI),
    ];
    for &(text, atoms, k, n, phase) in cases {
        let p = parameterize(text, 1, None);
        let torsion = p
            .torsions()
            .iter()
            .find(|t| t.atoms() == atoms.map(|i| atom(0, i)))
            .unwrap_or_else(|| panic!("{text}: no torsion {atoms:?}"));
        close(torsion.k().into_value(), k * KCAL);
        assert_eq!(
            (torsion.periodicity(), torsion.phase().into_value()),
            (n, phase),
            "{text}"
        );
    }
    // A triple bond's atoms have no torsions.
    assert!(parameterize("CC#CC", 1, None).torsions().is_empty());
}

#[test]
fn inversions_hold_trigonal_centers_planar() {
    // Acetamide's carbonyl carbon C1, bonded to sp2 oxygen: K = 50, and its
    // amide nitrogen N2: K = 6, each over three terms.
    let p = parameterize("CC(N)=O", 1, None);
    let center = |c: u32| {
        p.inversions()
            .iter()
            .filter(move |i| i.atoms()[1] == atom(0, c))
            .collect::<Vec<_>>()
    };
    let carbon = center(1);
    assert_eq!(carbon.len(), 3);
    for term in &carbon {
        close(term.k().into_value(), 50.0 / 3.0 * KCAL);
        assert_eq!(term.coefficients(), [1.0, -1.0, 0.0]);
    }
    let nitrogen = center(2);
    assert_eq!(nitrogen.len(), 3);
    close(nitrogen[0].k().into_value(), 2.0 * KCAL);
    // Phosphine's pyramidal phosphorus: w0 = 84.4339 degrees and
    // K = 22 / (C0 + C1 + C2).
    let p = parameterize("CP(C)C", 1, None);
    let w0 = 84.4339_f64.to_radians();
    let c1 = -4.0 * w0.cos();
    let c0 = -(c1 * w0.cos() + (2.0 * w0).cos());
    let term = &p.inversions()[0];
    let [a, b, c] = term.coefficients();
    close(a, c0);
    close(b, c1);
    close(c, 1.0);
    close(term.k().into_value(), 22.0 / (c0 + c1 + 1.0) / 3.0 * KCAL);
    // Saturated centers have none.
    assert!(parameterize("CC", 1, None).inversions().is_empty());
}

#[test]
fn instances_repeat_their_definitions_terms_and_exclusions() {
    let one = parameterize("CC", 1, None);
    let two = parameterize("CC", 2, None);
    // Ethane: 7 bonds, 12 angles, 9 torsions; 7 bonded and 12 1-3 pairs.
    assert_eq!(
        [
            one.bonds().len(),
            one.angles().len(),
            one.torsions().len(),
            one.excluded_pairs().len()
        ],
        [7, 12, 9, 19]
    );
    assert_eq!(two.bonds().len(), 14);
    assert_eq!(two.excluded_pairs().len(), 38);
    assert!(two
        .excluded_pairs()
        .iter()
        .all(|[a, b]| a.instance() == b.instance() && a.atom() < b.atom()));
    let second: Vec<_> = two.torsions()[9..]
        .iter()
        .map(|t| t.atoms().map(|a| (a.instance().index(), a.atom())))
        .collect();
    let first: Vec<_> = one
        .torsions()
        .iter()
        .map(|t| t.atoms().map(|a| (1, a.atom())))
        .collect();
    assert_eq!(second, first);
}

#[test]
fn atom_types_carry_van_der_waals_parameters() {
    let p = parameterize("C", 1, None);
    let [carbon, hydrogen] = [&p.atom_types()[0], &p.atom_types()[1]];
    assert_eq!((carbon.label(), hydrogen.label()), ("C_3", "H_"));
    close(carbon.vdw_distance().into_value(), 0.3851);
    close(carbon.vdw_depth().into_value(), 0.105 * KCAL);
    close(hydrogen.vdw_distance().into_value(), 0.2886);
    close(hydrogen.vdw_depth().into_value(), 0.044 * KCAL);
    close(carbon.bond_radius().into_value(), 0.0757);
    close(carbon.angle().into_value(), 109.47_f64.to_radians());
}

#[test]
fn approximated_atoms_keep_the_angle_form_of_their_hybridization() {
    // Dimethylzinc's sp zinc takes the Zn3+2 row, whose natural angle is
    // tetrahedral, but its angle is linear.
    let p = parameterize("C[Zn]C", 1, None);
    assert_eq!(p.atom_types()[1].label(), "Zn3+2");
    let at_zinc: Vec<_> = p
        .angles()
        .iter()
        .filter(|a| a.atoms()[1] == atom(0, 1))
        .collect();
    assert_eq!(at_zinc.len(), 1);
    assert_eq!(at_zinc[0].periodicity(), Some(1));
    // SF6's sulfur takes S_3+6 and stays octahedral.
    let p = parameterize("FS(F)(F)(F)(F)F", 1, None);
    assert_eq!(p.atom_types()[1].label(), "S_3+6");
    assert_eq!(p.angles().len(), 15);
    assert!(p.angles().iter().all(|a| a.periodicity() == Some(4)));
}
