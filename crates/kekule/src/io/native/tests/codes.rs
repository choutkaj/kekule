//! Unknown codes: an annotation code of a newer Kekule reads as its unknown
//! or default value, and a structural code refuses the file.

use super::provenance::{find, read, resealed};
use crate::diagnostics::DiagnosticKind;
use crate::native::{self, NativeWriteOptions};
use crate::topology::MoleculeClass;

/// A code no Kekule assigns.
const UNKNOWN: u8 = 200;

#[test]
fn an_unknown_molecule_class_reads_as_other() {
    let topology = crate::smiles::to_topology("O").unwrap();
    let class = topology.definitions().next().unwrap().class();
    assert_ne!(class, MoleculeClass::Other);
    let mut bytes = native::write(topology.as_ref(), NativeWriteOptions::default())
        .unwrap()
        .0;
    // The `TOPO` chunk's block opens with the definition count and then one
    // class code per definition.
    let code = find(&bytes, b"TOPO") + 8 + 4;
    assert_eq!(bytes[code - 4..code], 1u32.to_le_bytes());
    bytes[code] = UNKNOWN;
    let decoded = read(&resealed(bytes)).unwrap().into_topology().unwrap();
    let definition = decoded.definitions().next().unwrap();
    assert_eq!(definition.class(), MoleculeClass::Other);
    assert_eq!(
        decoded.definition_class_is_explicit(definition.id()),
        topology.definition_class_is_explicit(definition.id())
    );
}

#[test]
fn an_unknown_bond_order_refuses_the_file() {
    let molecule = crate::smiles::to_molecules("CC").unwrap().remove(0);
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
