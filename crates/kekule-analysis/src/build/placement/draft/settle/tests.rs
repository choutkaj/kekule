use super::*;

#[test]
fn a_ring_side_that_met_itself_is_weighed_whole() {
    // Butylcyclohexane without hydrogens: at the ring atom that carries the
    // chain, the ring's five other atoms outweigh the chain's four, though
    // the ring's two branches finish first.
    let topology = kekule_chem::smiles::read("C1CCCCC1CCCC", &Default::default())
        .unwrap()
        .topology;
    let mut positions = vec![Point3::origin(); topology.atom_count()];
    let mut editor = topology.edit();
    let placement = Placement::new(&mut editor, &mut positions).unwrap();
    let center = placement.topology().atom_ids().nth(5).unwrap();
    let others = placement
        .topology()
        .neighbors(center)
        .unwrap()
        .collect::<Vec<_>>();
    let (sides, largest) = placement.neighbor_sides(center, &others).unwrap();
    assert_eq!(sides.len(), 2);
    assert_eq!(sides[largest].neighbors.len(), 2);
    assert_eq!(sides[largest].atoms.len(), 5);
}
