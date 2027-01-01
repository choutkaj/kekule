//! Shared by deterministic regressions and the SMILES fuzz target.
use std::collections::BTreeMap;

use kekule::perception::{Perceived, Perception};
use kekule::smiles;

#[derive(Debug, PartialEq, Eq, PartialOrd, Ord)]
struct AtomIdentity {
    element: String,
    isotope: Option<u16>,
    charge: i8,
    radical: Option<(u8, Option<u8>)>,
    map: Option<u32>,
}

// Independent of canonical labeling and atom numbering. Graph and non-graph
// ordinary hydrogens contribute to the same entry; isotope/map/spin information
// remains distinct. Aromatic syntax and fixed/inferred H storage may change.
fn composition(molecule: Perceived<'_>) -> BTreeMap<AtomIdentity, usize> {
    let mut result = BTreeMap::new();
    for (id, atom) in molecule.atoms() {
        *result
            .entry(AtomIdentity {
                element: atom.element().symbol().to_owned(),
                isotope: atom.isotope().map(std::num::NonZero::get),
                charge: atom.formal_charge(),
                radical: atom
                    .radical()
                    .map(|r| (r.electron_count(), r.spin_multiplicity())),
                map: atom.atom_map().map(std::num::NonZero::get),
            })
            .or_default() += 1;
        let hydrogens = molecule.implicit_hydrogens(id).expect("perceived H count");
        if hydrogens != 0 {
            *result
                .entry(AtomIdentity {
                    element: "H".to_owned(),
                    isotope: None,
                    charge: 0,
                    radical: None,
                    map: None,
                })
                .or_default() += hydrogens;
        }
    }
    result
}

pub(crate) fn assert_output(source: Perceived<'_>, written: &str, canonical: Option<&str>) {
    let restored = smiles::read(written).expect("successful writer output must read");
    assert!(
        restored.is_connected(),
        "one molecule must remain one component"
    );
    let perception =
        Perception::perceive(&restored).expect("writer output must remain perceivable");
    let restored = Perceived::new(&restored, &perception).unwrap();
    assert_eq!(
        composition(source),
        composition(restored),
        "composition changed: {written}"
    );
    if let Some(expected) = canonical {
        assert_eq!(
            smiles::write_with(
                (restored.topology(), restored.perception()),
                &smiles::SmilesWriteOptions::canonical()
            )
            .expect("canonical round trip must write"),
            expected,
            "connectivity/stereo or canonical fixed point changed: {written}"
        );
    }
}

pub(crate) fn check_molecule(source: Perceived<'_>) -> usize {
    let canonical = smiles::write_with(
        (source.topology(), source.perception()),
        &smiles::SmilesWriteOptions::canonical(),
    );
    let mut checked = 0;
    // Unsupported content and resource exhaustion are valid writer outcomes.
    // Once a writer succeeds, every subsequent round-trip check is mandatory.
    for written in [
        smiles::write_with(
            (source.topology(), source.perception()),
            &smiles::SmilesWriteOptions::ordinary(),
        ),
        smiles::write_with(
            (source.topology(), source.perception()),
            &smiles::SmilesWriteOptions::isomeric(),
        ),
        canonical.clone(),
    ]
    .into_iter()
    .flatten()
    {
        assert_output(source, &written, canonical.as_deref().ok());
        checked += 1;
    }
    checked
}
