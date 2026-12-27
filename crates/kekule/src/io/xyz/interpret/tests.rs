use super::*;

/// A deterministic linear congruential generator.
struct Lcg(u64);

impl Lcg {
    fn below(&mut self, bound: u64) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 33) % bound
    }
}

type Contacts = (Vec<XyzInferredBond>, Vec<XyzFinding>);

/// Every atom pair measured: each atom meets the later atoms within
/// bonding distance in atom-line order.
fn brute(
    elements: &[Element],
    points: &[Point3],
    max_contacts: usize,
) -> Result<Contacts, (LimitExceeded, usize)> {
    let radius = |atom: usize| covalent_bonding_radius(elements[atom]).0;
    let mut contacts = vec![0; points.len()];
    let mut contact_set = ContactSet::default();
    for left in 0..points.len() {
        for right in left + 1..points.len() {
            let (point, other) = (points[left], points[right]);
            let distance_squared = (point.x - other.x).powi(2)
                + (point.y - other.y).powi(2)
                + (point.z - other.z).powi(2);
            let radii = radius(left) + radius(right);
            let reach = radii + LONG_BOND_TOLERANCE_ANGSTROM;
            if distance_squared > reach * reach {
                continue;
            }
            for atom in [left, right] {
                contacts[atom] += 1;
                if contacts[atom] > max_contacts {
                    return Err((
                        LimitExceeded::new(Resource::CandidatePairs, max_contacts, contacts[atom]),
                        atom,
                    ));
                }
            }
            contact_set.add(elements, [left, right], distance_squared, radii);
        }
    }
    Ok(resolve_contacts(elements, contact_set))
}

/// The grid finds the contacts every pair gives, and with a low limit
/// fails at the same atom; atoms sit on cell boundaries and exactly at
/// bonding distance.
#[test]
fn contacts_match_every_pair() {
    let palette = ["H", "C", "O", "Fe", "Cl"]
        .map(|symbol| Element::from_symbol(symbol).expect("element symbol"));
    for seed in 0..12 {
        let mut random = Lcg(seed);
        let count = 300;
        let spread = [6, 12, 40][seed as usize % 3];
        let elements = (0..count)
            .map(|_| palette[random.below(palette.len() as u64) as usize])
            .collect::<Vec<_>>();
        let mut points = Vec::<Point3>::new();
        for index in 0..count {
            let point = if index % 7 == 3 {
                // Exactly at bonding distance from the previous atom.
                let previous = points[index - 1];
                let cutoff = covalent_bonding_radius(elements[index - 1]).0
                    + covalent_bonding_radius(elements[index]).0
                    + pair_tolerance(elements[index - 1], elements[index]).0;
                Point3::new(previous.x, previous.y + cutoff, previous.z)
            } else if index % 7 == 5 {
                // On half-ångström steps, often on cell boundaries.
                let mut axis = || random.below(spread * 2) as f64 * 0.5 - spread as f64 * 0.5;
                Point3::new(axis(), axis(), axis())
            } else {
                let mut axis = || random.below(spread * 1000) as f64 * 1e-3 - spread as f64 * 0.5;
                Point3::new(axis(), axis(), axis())
            };
            points.push(point);
        }
        let expected = brute(&elements, &points, usize::MAX).unwrap();
        assert!(!expected.0.is_empty(), "seed {seed}");
        assert_eq!(
            infer_contacts(&elements, &points, usize::MAX).unwrap(),
            expected,
            "seed {seed}"
        );
        for limit in 0..6 {
            let expected = brute(&elements, &points, limit).map(|_| ());
            let found = infer_contacts(&elements, &points, limit).map(|_| ());
            assert_eq!(found, expected, "seed {seed}, limit {limit}");
        }
    }
}

/// Findings number atoms from one, as their issues' messages read.
#[test]
fn findings_number_atoms_from_one() {
    use crate::units::{Quantity, ANGSTROM};
    let atom = TopologyAtomIndex::new;
    let atoms = [atom(1), atom(4)];
    let findings = [
        XyzFinding::FallbackCovalentRadius {
            atom: atom(0),
            element: Element::from_symbol("Og").unwrap(),
        },
        XyzFinding::CloseContact {
            atoms,
            distance: Quantity::new(0.314, ANGSTROM),
        },
        XyzFinding::LongContactNotBonded {
            atoms,
            distance: Quantity::new(1.8512, ANGSTROM),
        },
        XyzFinding::ValenceExceeded {
            atom: atom(2),
            element: Element::C,
            bonds: 6,
            maximum: 5,
        },
        XyzFinding::ExtraColumnsOmitted {
            atoms: vec![atom(2)],
            location: SourceLocation::at_line(5),
        },
        XyzFinding::ExtraColumnsOmitted {
            atoms: vec![atom(2), atom(3)],
            location: SourceLocation::at_line(5),
        },
    ];
    assert_eq!(
        findings.iter().map(ToString::to_string).collect::<Vec<_>>(),
        [
            "Atom 1 (Og) has no tabulated covalent radius. Its bonds use the fallback radius.",
            "Atoms 2 and 5 are only 0.31 Å apart. They are not bonded.",
            "Atoms 2 and 5 are 1.85 Å apart, near bonding distance. They are not bonded.",
            "Atom 3 (C) has 6 single bonds, more than its largest valence of 5. Its distances \
             do not give its connectivity.",
            "The columns after the coordinates of atom 3 at line 5 are not read.",
            "The columns after the coordinates of 2 atoms from line 5 are not read.",
        ]
    );
}
