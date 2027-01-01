//! Rejection of provenance that names items outside its structure, by the
//! writer and by the reader.

use crate::native::{self, NativeSource};
use crate::test_fixtures::provenance::{atom, parts, provenance};
use kekule_core::crystal::SymmetryCopy;
use kekule_core::diagnostics::DiagnosticKind;
use kekule_core::topology::{ChainIndex, ResidueIndex};
use kekule_io::provenance::StructureProvenance;

fn read(
    bytes: &[u8],
) -> Result<crate::native::NativeObject, kekule_core::diagnostics::FormatError> {
    native::read(bytes)
}

#[test]
fn stored_indices_outside_the_structure_fail() {
    let (structure, set) = parts();
    let bad = |change: fn(&mut StructureProvenance)| {
        let mut provenance = provenance(false);
        change(&mut provenance);
        provenance
    };
    let cases: [(StructureProvenance, &str); 6] = [
        (
            bad(|p| p.coordination[1][0] = atom(2)),
            "The provenance names atom 2.",
        ),
        (
            bad(|p| p.symmetry_links[0].atoms[1] = atom(2)),
            "The provenance names atom 2.",
        ),
        (
            bad(|p| p.symmetry_links[1].copies[0] = SymmetryCopy::new(4, [0; 3])),
            "symmetry operation 4.",
        ),
        (bad(|p| p.crystal = None), "symmetry operation 0."),
        (
            bad(|p| p.polymer_entities[0].instances[0].chain = Some(ChainIndex::new(2))),
            "The provenance names chain 2.",
        ),
        (
            bad(|p| {
                p.polymer_entities[3].instances[0].positions[1].residue =
                    Some(ResidueIndex::new(2));
            }),
            "The provenance names residue 2.",
        ),
    ];
    // The writer refuses such provenance, and the reader rejects the bytes
    // that encoding it anyway gives.
    let rejected = |source: NativeSource<'_>, message: &str| {
        let error = native::write(source).unwrap_err();
        assert_eq!(error.kind(), DiagnosticKind::Inconsistent, "{error}");
        let chain = crate::test_fixtures::error_chain(&error);
        assert!(chain.contains(message), "{chain}");

        let mut bytes = Vec::new();
        crate::native::encode::encode(&mut bytes, source).unwrap();
        let error = read(&bytes).unwrap_err();
        assert_eq!(error.kind(), DiagnosticKind::Inconsistent, "{error}");
        let chain = crate::test_fixtures::error_chain(&error);
        assert!(chain.contains(message), "{chain}");
    };
    for (provenance, message) in cases {
        rejected(
            NativeSource::sourced_structure(&structure, &provenance),
            message,
        );
        let provenances = vec![self::provenance(false), provenance];
        rejected(
            NativeSource::sourced_structure_set(&set, &provenances),
            message,
        );
    }
}
