//! Codes the reader checks: a structural code of a newer Kekule refuses the
//! file, and stored stereo is read in its canonical form.

use kekule::diagnostics::{DiagnosticKind, FormatError};
use kekule::native::{self, NativeObject, NativeReadOptions, NativeWriteOptions};
use kekule::perception::Perception;
use kekule::smiles;

use super::native_versions::resealed;

/// A code no Kekule assigns.
const UNKNOWN: u8 = 200;

fn find(bytes: &[u8], needle: &[u8]) -> usize {
    bytes
        .windows(needle.len())
        .position(|window| window == needle)
        .expect("the needle is in the encoding")
}

fn read(bytes: &[u8]) -> Result<NativeObject, FormatError> {
    native::read(bytes, NativeReadOptions::default())
}

#[test]
fn an_unknown_bond_order_refuses_the_file() {
    let molecule = kekule::smiles::to_molecules("CC").unwrap().remove(0);
    let mut bytes = native::write(&molecule, NativeWriteOptions::default())
        .unwrap()
        .0;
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
fn stored_stereo_is_canonicalized_and_drops_stored_cip() {
    let mut molecule = smiles::parse_str("F[C@](Cl)(Br)I", Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
        .into_molecule()
        .unwrap();
    molecule.perceive().unwrap();
    kekule::stereo::cip::assign_cip_descriptors(&mut molecule, Default::default()).unwrap();
    assert!(molecule.perception().cip().is_some());
    let bytes = native::write(&molecule, NativeWriteOptions::default())
        .unwrap()
        .0;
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
    let decoded = read(&resealed(swapped)).unwrap().into_molecule().unwrap();
    assert_eq!(
        decoded.stereo_elements().collect::<Vec<_>>(),
        molecule.stereo_elements().collect::<Vec<_>>()
    );
    // Only CIP goes; the other sections stay.
    assert!(decoded.perception().cip().is_none());
    assert_ne!(decoded.perception(), &Perception::default());
    assert_eq!(
        decoded.perception().aromaticity(),
        molecule.perception().aromaticity()
    );
    // As stored, the same file keeps its perception.
    let decoded = read(&bytes).unwrap().into_molecule().unwrap();
    assert_eq!(decoded.perception(), molecule.perception());
}
