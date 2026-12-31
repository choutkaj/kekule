//! The restore path: each check a stored topology can fail, with the
//! diagnostic kind a read reports, and the indices a restored topology
//! keeps.

use super::provenance::{find, read, resealed};
use crate::native::restore::{self, ChainParts, ResidueParts, TopologyParts};
use crate::native::{self, NativeWriteOptions};
use crate::test_fixtures::{chain_text, read_smiles};
use kekule_core::diagnostics::{DiagnosticKind, EditError, EditErrorKind, FormatError};
use kekule_core::topology::{
    AtomIndex, ChainIndex, ResidueIndex, ResidueLabels, TopologyProperties,
};
use kekule_core::{
    molecule::{Atom, Bond, BondOrder, Element},
    stereo::{StereoElementId, StereoGroup, StereoGroupKind},
};

fn bond(a: u32, b: u32) -> Bond {
    Bond::new(AtomIndex::new(a), AtomIndex::new(b), BondOrder::Single)
}

fn residue(chain: u32, name: &str) -> ResidueParts {
    ResidueParts {
        chain: ChainIndex::new(chain),
        labels: ResidueLabels::new(name.to_owned(), Some(1), Some("1".to_owned()), None),
    }
}

fn chain(label: &str) -> ChainParts {
    ChainParts {
        label_id: label.to_owned(),
        author_id: None,
    }
}

/// Methanol and water: one chain of two residues, the first holding the
/// methanol atoms and the second the water; `change` edits the parts. The
/// property tables are sized to the changed parts.
fn parts(change: impl FnOnce(&mut TopologyParts<'static>)) -> TopologyParts<'static> {
    let mut parts = TopologyParts {
        atoms: vec![
            Atom::new(Element::C),
            Atom::new(Element::O),
            Atom::new(Element::O),
        ],
        bonds: vec![bond(0, 1)],
        stereo: Vec::new(),
        groups: Vec::new(),
        chains: vec![ChainParts {
            label_id: "A".to_owned(),
            author_id: Some("Z".to_owned()),
        }],
        residues: vec![residue(0, "MOH"), residue(0, "HOH")],
        atom_residues: vec![
            Some(ResidueIndex::new(0)),
            Some(ResidueIndex::new(0)),
            Some(ResidueIndex::new(1)),
        ],
        label_names: vec![Some("C1"), Some("O1"), Some("O")],
        author_names: vec![None, Some("OH"), None],
        properties: TopologyProperties::default(),
    };
    change(&mut parts);
    parts.properties = TopologyProperties::with_rows(
        parts.atoms.len(),
        parts.bonds.len(),
        parts.chains.len(),
        parts.residues.len(),
    );
    parts
}

#[test]
fn restore_keeps_every_stored_index_and_label() {
    let topology = restore::topology(parts(|_| {})).unwrap();
    assert_eq!(topology.atom_count(), 3);
    assert_eq!(topology.bond_count(), 1);
    let first = topology.chain(ChainIndex::new(0)).unwrap();
    assert_eq!((first.label_id(), first.author_id()), ("A", Some("Z")));
    let names = topology
        .residues()
        .map(|residue| residue.name())
        .collect::<Vec<_>>();
    assert_eq!(names, ["MOH", "HOH"]);
    let water = AtomIndex::new(2);
    assert_eq!(
        topology.residue_of(water).map(|residue| residue.index()),
        Some(ResidueIndex::new(1))
    );
    assert_eq!(topology.label_atom_name(water), Some("O"));
    assert_eq!(topology.author_atom_name(AtomIndex::new(1)), Some("OH"));
    assert_eq!(topology.author_atom_name(AtomIndex::new(0)), None);

    // An atom in no residue, and residues of two chains in chain order.
    let topology = restore::topology(parts(|parts| {
        parts.chains.push(chain("B"));
        parts.residues[1].chain = ChainIndex::new(1);
        parts.atom_residues[1] = None;
    }))
    .unwrap();
    assert!(topology.residue_of(AtomIndex::new(1)).is_none());
    assert_eq!(
        topology.chain_of(AtomIndex::new(2)).unwrap().label_id(),
        "B"
    );
}

/// A rejected part, a test of the error it must fail with, and its kind.
type Rejected = (
    TopologyParts<'static>,
    fn(&FormatError) -> bool,
    DiagnosticKind,
);

/// The editor's rejection that caused `error`, if any.
fn edit(error: &FormatError) -> Option<&EditErrorKind> {
    let source = std::error::Error::source(error)?;
    Some(source.downcast_ref::<EditError>()?.kind())
}

/// Whether `error` reads as `expected`, without a cause.
fn reads_as(error: &FormatError, expected: &FormatError) -> bool {
    error.message() == expected.message() && std::error::Error::source(error).is_none()
}

/// The parts restore rejects, each with what it must fail with.
fn rejected() -> Vec<Rejected> {
    use DiagnosticKind::{Chemistry, Inconsistent, InvalidReference};
    vec![
        (
            parts(|parts| parts.bonds.push(bond(1, 5))),
            |error| matches!(edit(error), Some(EditErrorKind::MissingAtom(_))),
            InvalidReference,
        ),
        (
            parts(|parts| parts.bonds.push(bond(2, 2))),
            |error| matches!(edit(error), Some(EditErrorKind::SelfBond(_))),
            Chemistry,
        ),
        (
            parts(|parts| parts.bonds.push(bond(1, 0))),
            |error| matches!(edit(error), Some(EditErrorKind::DuplicateBond { .. })),
            Chemistry,
        ),
        (
            parts(|parts| {
                parts.groups.push(StereoGroup::new(
                    StereoGroupKind::Absolute,
                    vec![StereoElementId::new(0)],
                ));
            }),
            |error| matches!(edit(error), Some(EditErrorKind::MissingStereoElement(_))),
            InvalidReference,
        ),
        (
            parts(|parts| parts.residues[1].chain = ChainIndex::new(3)),
            |error| matches!(edit(error), Some(EditErrorKind::MissingChain(_))),
            InvalidReference,
        ),
        (
            parts(|parts| parts.atom_residues[2] = Some(ResidueIndex::new(5))),
            |error| matches!(edit(error), Some(EditErrorKind::MissingResidue(_))),
            InvalidReference,
        ),
        (
            parts(|parts| parts.atom_residues[2] = Some(ResidueIndex::new(0))),
            |error| reads_as(error, &restore::empty_residue(ResidueIndex::new(1))),
            Inconsistent,
        ),
        (
            parts(|parts| parts.chains.push(chain("B"))),
            |error| reads_as(error, &restore::empty_chain(ChainIndex::new(1))),
            Inconsistent,
        ),
        (
            parts(|parts| {
                parts.chains.push(chain("B"));
                parts.residues[0].chain = ChainIndex::new(1);
            }),
            |error| reads_as(error, &restore::residue_order(ResidueIndex::new(0))),
            Inconsistent,
        ),
    ]
}

#[test]
fn every_restore_check_rejects_its_case() {
    for (index, (parts, expected, kind)) in rejected().into_iter().enumerate() {
        let Err(error) = restore::topology(parts) else {
            panic!("case {index} restores");
        };
        assert!(expected(&error), "case {index}: {error:?}");
        assert_eq!(error.kind(), kind, "case {index}: {error}");
    }
}

#[test]
fn restore_violations_read_as_plain_sentences() {
    let cases = [
        (
            restore::empty_residue(ResidueIndex::new(1)),
            "Residue 1 holds no atoms.",
        ),
        (
            restore::empty_chain(ChainIndex::new(2)),
            "Chain 2 holds no residues.",
        ),
        (
            restore::residue_order(ResidueIndex::new(0)),
            "Residue 0 is out of chain order. Residues are numbered chain by chain.",
        ),
        (restore::moved("Atom", 3), "Atom 3 does not keep its index."),
        (
            restore::stereo_lost(4, 3),
            "The topology keeps 3 of its 4 stored stereo elements.",
        ),
    ];
    for (error, text) in cases {
        assert_eq!(
            error.message(),
            format!("The stored topology is not valid. {text}")
        );
        assert_eq!(error.kind(), DiagnosticKind::Inconsistent, "{error}");
    }
}

#[test]
fn reads_report_restore_violations_with_their_kind() {
    let topology = read_smiles("CO").unwrap();
    let bytes = native::write(&topology, NativeWriteOptions::default())
        .unwrap()
        .0;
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
