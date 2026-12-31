use super::*;

fn prepared(smiles: &str) -> crate::model::Prepared {
    let topology = kekule_chem::smiles::read(smiles, &Default::default())
        .unwrap()
        .topology;
    crate::model::prepare_molecule(topology.molecule(0).unwrap()).unwrap()
}

fn entry(smiles: &str, position: usize) -> (Topology, Perception, usize) {
    let prepared = prepared(smiles);
    (prepared.topology, prepared.perception, position)
}

#[test]
fn selection_requires_the_exact_entry_molecule() {
    let index = LookupIndex::new([entry("[H:4][N:2]=[N:1][F:3]", 7), entry("[H]O[H]", 3)]).unwrap();
    let select = |s: &str| index.select(prepared(s).perceived()).unwrap();
    assert_eq!(select("FN=N[H]"), Some(7));
    assert_eq!(select("[H]O[H]"), Some(3));
    // Another charge placement, stereo, or constitution is not the entry.
    assert_eq!(select("[H][N-]N=[F+]"), None);
    assert_eq!(select("[H]/N=N/F"), None);
    assert_eq!(select("[H]N([H])F"), None);
}

#[test]
fn mapping_relaxes_charges_and_orders_then_stereo() {
    let entry = prepared("[H:4][N:2]=[N:1][F:3]");
    let query = prepared("[F+:3]=[N:1][N-:2][H:4]");
    let map = mapping(query.perceived(), entry.perceived()).unwrap();
    let elements = |m: &Topology, ids: Vec<AtomIndex>| {
        ids.into_iter()
            .map(|a| m.atom(a).unwrap().element())
            .collect::<Vec<_>>()
    };
    assert_eq!(
        elements(&query.topology, query.topology.atom_ids().collect()),
        elements(&entry.topology, map)
    );
    let other = prepared("[H]N([H])F");
    assert_eq!(
        mapping(other.perceived(), entry.perceived())
            .unwrap_err()
            .kind(),
        &ErrorKind::Identity
    );
}
