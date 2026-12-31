use super::*;
use crate::diagnostics::ChemistryErrorKind;

#[test]
fn long_paths_mark_each_bond_once_and_poll_cancellation() {
    let text = format!("[CH2-]{}", "C=C".repeat(5_000));
    let mol = crate::smiles::read(&text, &Default::default())
        .unwrap()
        .topology;
    let perception = crate::molecule::Perception::of(&mol).unwrap();
    let perceived = Perceived::new(&mol, &perception).unwrap();
    let groups = delocalized_groups(perceived, None).unwrap();
    assert_eq!(groups.len(), 1);
    assert_eq!(groups[0].bonds.len(), mol.bond_count());
    let cancelled = Cancellation::new(|| true);
    assert!(matches!(
        delocalized_groups(perceived, Some(&cancelled)).map_err(|error| error.kind().clone()),
        Err(ChemistryErrorKind::Cancelled)
    ));
}
