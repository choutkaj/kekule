//! The restore checks: what a stored molecule or topology must satisfy to
//! load, and what loads although publication rejects it today.
//!
//! The checks are frozen. Removing a check is allowed, adding one is a
//! format break: files that loaded before would fail to load.

use super::reports::{find, read, resealed};
use crate::diagnostics::DiagnosticKind;
use crate::molecule::{Atom, BondOrder, Element, Molecule, MoleculeEditor};
use crate::native::{self, NativeWriteOptions};
use crate::perception::Perception;
use crate::test_fixtures::{chain_text, perceive, read_smiles};
use crate::topology::Topology;

/// Where a molecule file's `MOLE` payload starts: after the header, the
/// chunk tag, and the block length.
const PAYLOAD: usize = 21;

/// The offset in a molecule file of the hydrogen count of atom `atom` of
/// `atoms`: after the atom count and the columns of elements, isotopes,
/// charges, radical electrons, spins, and hydrogen kinds.
fn hydrogen_count(atoms: usize, atom: usize) -> usize {
    PAYLOAD + 4 + 7 * atoms + atom
}

/// The offset in a molecule file of the order of bond `bond` of `bonds`, in
/// a molecule of `atoms`.
fn bond_order(atoms: usize, bonds: usize, bond: usize) -> usize {
    PAYLOAD + 4 + 12 * atoms + 4 + 8 * bonds + bond
}

/// `molecule` stored as it is, without the checks of publication.
fn stored(molecule: Molecule) -> Vec<u8> {
    native::write(&molecule, NativeWriteOptions::default()).unwrap()
}

fn patched(mut bytes: Vec<u8>, offset: usize, value: u8) -> Vec<u8> {
    bytes[offset] = value;
    resealed(bytes)
}

fn element(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).unwrap())
}

#[test]
fn the_molecule_restore_checks_are_these() {
    // Removing a check is allowed, adding one is a format break.
    let disconnected = {
        let mut editor = MoleculeEditor::new();
        editor.add_atom(element("C")).unwrap();
        editor.add_atom(element("O")).unwrap();
        editor.into_unchecked()
    };
    let molecule = "The stored chemistry does not form a molecule.";
    let stereo = "Cannot add a stored stereo element.";
    let cases = [
        (
            "no atoms",
            stored(MoleculeEditor::new().into_unchecked()),
            molecule,
            "The molecule has no atoms.",
        ),
        (
            "two components",
            stored(disconnected),
            molecule,
            "The molecule is not connected. It has 2 components.",
        ),
        (
            // The stored double bond of `F/C=C/F` made single.
            "double-bond stereo on a single bond",
            patched(
                stored(read_smiles("F/C=C/F").unwrap()),
                bond_order(4, 3, 1),
                1,
            ),
            stereo,
            "not a double bond.",
        ),
        (
            // The center of `F[C@H](Cl)Br` without its stated hydrogen.
            "an implicit hydrogen carrier without a hydrogen",
            patched(
                stored(read_smiles("F[C@H](Cl)Br").unwrap()),
                hydrogen_count(4, 1),
                0,
            ),
            stereo,
            "do not match its 0 fixed implicit hydrogens.",
        ),
    ];
    for (case, bytes, context, message) in cases {
        let error = read(&bytes).unwrap_err();
        assert_eq!(error.kind(), DiagnosticKind::Chemistry, "{case}: {error}");
        let text = chain_text(&error);
        assert!(text.contains(context), "{case}: {text}");
        assert!(text.contains(message), "{case}: {text}");
    }
}

#[test]
fn the_topology_restore_checks_references_and_counts() {
    // Removing a check is allowed, adding one is a format break.
    let topology =
        Topology::from_molecules(vec![read_smiles("C").unwrap(), read_smiles("O").unwrap()])
            .unwrap();
    let bytes = native::write(&topology, NativeWriteOptions::default()).unwrap();
    // The definition count, two classes, the explicit flags, the instance
    // count, then the instances' definitions.
    let instances = find(&bytes, b"TOPO") + 8 + 4 + 2 + 1 + 4;
    assert_eq!(bytes[instances..instances + 8], [0, 0, 0, 0, 1, 0, 0, 0]);
    let unused = patched(bytes.clone(), instances + 4, 0);
    let error = read(&unused).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Inconsistent, "{error}");
    assert!(
        chain_text(&error).contains("The stored topology is not valid."),
        "{error}"
    );
    let missing = patched(bytes, instances + 4, 2);
    let error = read(&missing).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::InvalidReference, "{error}");
}

#[test]
fn molecules_publication_rejects_today_still_load() {
    // Perchlorate with oxo double bonds: publication asks for the charged
    // form, and a file holding this form still loads as it is.
    let mut editor = MoleculeEditor::new();
    let chlorine = editor.add_atom(element("Cl")).unwrap();
    for order in [
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Double,
        BondOrder::Double,
    ] {
        let oxygen = editor.add_atom(element("O")).unwrap();
        editor.add_bond(chlorine, oxygen, order).unwrap();
    }
    assert!(editor.validate().is_err());
    let unnormalized = editor.into_unchecked();
    let decoded = read(&stored(unnormalized.clone()))
        .unwrap()
        .into_molecule()
        .unwrap();
    assert_eq!(decoded, unnormalized);
    // An editor repairs it.
    let mut editor = decoded.into_editor();
    assert_eq!(editor.normalize_oxohalogens(), [chlorine]);
    editor.finish().unwrap();
}

#[test]
fn stored_stereo_is_canonicalized_and_drops_stored_perception() {
    let mut molecule = read_smiles("F[C@](Cl)(Br)I").unwrap();
    perceive(&mut molecule).unwrap();
    assert_ne!(molecule.perception(), &Perception::default());
    let bytes = stored(molecule.clone());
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
    assert_eq!(decoded.perception(), &Perception::default());
    // As stored, the same file keeps its perception.
    let decoded = read(&bytes).unwrap().into_molecule().unwrap();
    assert_eq!(decoded.perception(), molecule.perception());
}
