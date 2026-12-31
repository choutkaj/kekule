use super::*;

#[test]
fn long_paths_mark_each_bond_once() {
    let text = format!("[CH2-]{}", "C=C".repeat(5_000));
    let mol = crate::smiles::read(&text, &Default::default())
        .unwrap()
        .topology;
    let perception = crate::perception::Perception::of(&mol).unwrap();
    let perceived = Perceived::new(&mol, &perception).unwrap();
    let groups = delocalized_groups(perceived).unwrap();
    assert_eq!(groups.len(), 1);
    assert_eq!(groups[0].bonds.len(), mol.bond_count());
}
