use super::*;

#[test]
fn an_aromatic_donor_waits_for_localization_only_when_that_decides() {
    let nitrogen = Atom::new(Element::N);
    let mut bonds = DonorBonds::default();
    bonds.add_undecided();
    bonds.add(BondOrder::Single, true);
    bonds.add(BondOrder::Single, true);
    assert_eq!(bonds.reading(&nitrogen, true), None);
    // Without hydrogens, or with two metals, the source cannot tell.
    let unstated = Some(MetalBondReading::Unstated);
    assert_eq!(bonds.reading(&nitrogen, false), unstated);
    bonds.add_undecided();
    assert_eq!(bonds.reading(&nitrogen, true), unstated);
}

fn places(positions: &[i32]) -> Vec<PolymerPlace<char, usize>> {
    positions
        .iter()
        .enumerate()
        .map(|(residue, &position)| PolymerPlace {
            chain: 'A',
            position,
            residue,
        })
        .collect()
}

fn ends(
    positions: &[i32],
    length: Option<i32>,
    shown: &[[bool; 2]],
) -> Vec<([bool; 2], [bool; 2])> {
    let sides = polymer_sides(
        &places(positions),
        |_| length,
        |residue| Ok::<_, std::convert::Infallible>(Some(shown[residue])),
    )
    .unwrap();
    sides
        .into_values()
        .map(|sides| (sides.ends, sides.unmodelled))
        .collect()
}

#[test]
fn a_sequence_says_what_lies_beside_each_residue() {
    let shown = [[false; 2]; 3];
    assert_eq!(
        ends(&[1, 2, 4], Some(5), &shown),
        [
            ([false, true], [false, false]),
            ([true, true], [false, true]),
            ([true, true], [true, true]),
        ]
    );
    // Without one, only modelled residues count.
    assert_eq!(
        ends(&[1, 2, 4], None, &shown),
        [
            ([false, true], [false; 2]),
            ([true, false], [false; 2]),
            ([false, false], [false; 2]),
        ]
    );
    // A true end of either residue ends both.
    let shown = [[false, true], [false; 2], [false; 2]];
    assert_eq!(
        ends(&[1, 2, 3], None, &shown),
        [
            ([false, false], [false; 2]),
            ([false, true], [false; 2]),
            ([true, false], [false; 2]),
        ]
    );
}

#[test]
fn only_consecutive_places_are_adjacent() {
    assert_eq!(adjacent_residues(&places(&[2, 1, 4, 5])), [[1, 0], [2, 3]]);
}

#[test]
fn empty_hydrogens_of_observed_residues_are_unobserved() {
    let atoms = [
        ('a', Element::C, Some(1.0)),
        ('a', Element::H, Some(0.0)),
        ('a', Element::H, Some(0.5)),
        ('b', Element::C, Some(0.0)),
        ('b', Element::H, Some(0.0)),
    ];
    assert_eq!(
        unobserved_hydrogens(atoms.into_iter()),
        [false, true, false, false, false]
    );
}
