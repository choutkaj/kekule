//! Codes the reader checks: a structural code of a newer Kekule refuses the
//! file, stored stereo is read in its canonical form, and a stored topology
//! that breaks a restore check reads as that violation.

use kekule_chem::smiles;
use kekule_core::diagnostics::{DiagnosticKind, FormatError};
use kekule_native::native::{self, NativeObject};

use super::native_versions::resealed;
use crate::support::{chain_text, read_smiles};

/// A code no Kekule assigns.
const UNKNOWN: u8 = 200;

fn find(bytes: &[u8], needle: &[u8]) -> usize {
    bytes
        .windows(needle.len())
        .position(|window| window == needle)
        .expect("the needle is in the encoding")
}

fn read(bytes: &[u8]) -> Result<NativeObject, FormatError> {
    native::read(bytes)
}

#[test]
fn an_unknown_bond_order_refuses_the_file() {
    let molecule = kekule_chem::smiles::read("CC").unwrap();
    let mut bytes = native::write(&molecule).unwrap().0;
    // One bond from atom 0 to atom 1 with a single bond's order code.
    let bond = [1u32.to_le_bytes(), 0u32.to_le_bytes(), 1u32.to_le_bytes()].concat();
    let code = find(&bytes, &bond) + bond.len();
    assert_eq!(bytes[code], 1, "a single bond");
    bytes[code] = UNKNOWN;
    let error = read(&resealed(bytes)).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::InvalidValue);
    assert!(
        error
            .to_string()
            .contains("Bond 0 has order code 200, which is unknown."),
        "{error}"
    );
}

#[test]
fn stored_stereo_is_canonicalized() {
    let molecule = smiles::read("F[C@](Cl)(Br)I").unwrap();
    let bytes = native::write(&molecule).unwrap().0;
    // The tetrahedral entry: its kind, its length, the center, then four
    // carriers of a tag and an atom each. Swapping the first two carriers
    // keeps the chirality only together with the opposite orientation, which
    // the restored element has.
    let entry = find(&bytes, &[0, 25, 0, 0, 0, 1, 0, 0, 0]);
    let carriers = entry + 9;
    let mut swapped = bytes.clone();
    let (first, second) = (carriers + 1..carriers + 5, carriers + 6..carriers + 10);
    let first_atom = bytes[first.clone()].to_vec();
    swapped[first.clone()].copy_from_slice(&bytes[second.clone()]);
    swapped[second].copy_from_slice(&first_atom);
    let orientation = carriers + 20;
    swapped[orientation] = 3 - swapped[orientation];
    let decoded = read(&resealed(swapped)).unwrap().into_topology().unwrap();
    assert_eq!(
        decoded.stereo_elements().collect::<Vec<_>>(),
        molecule.stereo_elements().collect::<Vec<_>>()
    );
    assert_eq!(decoded, molecule);
    let decoded = read(&bytes).unwrap().into_topology().unwrap();
    assert_eq!(decoded, molecule);
}

#[test]
fn reads_report_restore_violations_with_their_kind() {
    let topology = read_smiles("CO").unwrap();
    let bytes = native::write(&topology).unwrap().0;
    // The tag and block length, the atom count, twelve bytes of columns per
    // atom, then the bond count and the first bond's first atom.
    let atom = find(&bytes, b"TOPO") + 8 + 4 + 12 * topology.atom_count() + 4;
    assert_eq!(bytes[atom - 4..atom], 1u32.to_le_bytes(), "one bond");
    assert_eq!(bytes[atom..atom + 4], 0u32.to_le_bytes());
    let mut missing = bytes.clone();
    missing[atom] = 9;
    let error = read(&resealed(missing)).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::InvalidReference, "{error}");
    let text = chain_text(&error);
    assert!(
        text.contains("The stored topology is not valid.")
            && text.contains("Atom 9 does not exist."),
        "{text}"
    );
}
