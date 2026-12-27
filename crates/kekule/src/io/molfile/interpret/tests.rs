use super::*;
use crate::molecule::{AxisOrientation, AxisStereo, StereoCarrier};

#[test]
fn enhanced_group_rejects_an_endpoint_shared_by_two_axes() {
    // This represented graph tests source-member identity, independently
    // of the chemical stability or coordinate perception of either axis.
    let mut editor = MoleculeEditor::new();
    let atoms = (0..5)
        .map(|_| {
            editor
                .add_atom(Atom::new(Element::from_symbol("C").unwrap()))
                .unwrap()
        })
        .collect::<Vec<_>>();
    let bonds = atoms
        .windows(2)
        .map(|pair| {
            editor
                .add_bond(pair[0], pair[1], BondOrder::Single)
                .unwrap()
        })
        .collect::<Vec<_>>();
    let mut axes = Vec::new();
    for (bond, left, right) in [
        (bonds[1], atoms[0], atoms[3]),
        (bonds[2], atoms[1], atoms[4]),
    ] {
        axes.push(
            editor
                .add_stereo_element(StereoElement::new(StereoElementKind::Axis(AxisStereo {
                    axis: bond,
                    carriers: [StereoCarrier::Atom(left), StereoCarrier::Atom(right)],
                    orientation: Some(AxisOrientation::Clockwise),
                })))
                .unwrap(),
        );
    }
    let mut molecule = editor.finish().unwrap().into_editor();
    assert_eq!(
        molfile_stereo_group_members_at_atom(molecule.graph(), atoms[2]),
        axes
    );
    assert_eq!(
        molfile_stereo_group_members_at_atom(molecule.graph(), atoms[1]),
        [axes[0]]
    );
    assert_eq!(
        molfile_stereo_group_members_at_atom(molecule.graph(), atoms[3]),
        [axes[1]]
    );
    let atom_map = atoms.iter().copied().map(|atom| (atom, atom)).collect();
    let mut group = MolfileStereoGroup {
        kind: MolfileStereoGroupKind::And(1),
        atoms: vec![atoms[2].index()],
        location: SourceLocation::at_line(73),
    };
    let error =
        install_molfile_stereo_groups(&mut molecule, &atom_map, &[group.clone()]).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Chemistry);
    assert_eq!(error.location(), Some(SourceLocation::at_line(73)));
    assert_eq!(
        error.message(),
        "A V3000 stereo group atom is not one stereocenter or atropisomeric axis."
    );
    assert_eq!(molecule.stereo_groups().count(), 0);

    // The other endpoint of each axis identifies that member uniquely.
    group.atoms = vec![atoms[1].index(), atoms[3].index()];
    install_molfile_stereo_groups(&mut molecule, &atom_map, &[group]).unwrap();
    assert_eq!(molecule.stereo_groups().next().unwrap().1.members, axes);
}

/// Findings of every kind, as their issues' messages read.
#[test]
fn findings_name_atoms_and_bonds_by_line() {
    use crate::perception::valence::{ValenceError, ValenceViolation};
    use crate::stereo::StereoElementId;
    let line = SourceLocation::at_line;
    let mut findings = vec![
        MolfileFinding::ConflictingAtropisomericWedgeMarks {
            axis: BondId::new(2),
            location: line(14),
            mark_count: 2,
        },
        MolfileFinding::CoordinateStereoValenceUnsupported {
            atom: AtomId::new(3),
            location: line(8),
            error: ValenceError {
                violations: vec![ValenceViolation::ValenceExceeded {
                    atom: AtomId::new(3),
                    explicit_valence: 5,
                    max_allowed: 4,
                }],
            },
        },
        MolfileFinding::CoordinateStereoValenceUnsupported {
            atom: AtomId::new(0),
            location: line(6),
            error: ValenceError {
                violations: Vec::new(),
            },
        },
        MolfileFinding::ChargesSeparated {
            atom: AtomId::new(0),
            acceptor: AtomId::new(1),
            location: line(5),
            acceptor_location: line(6),
        },
    ];
    for charge in [1, -1] {
        findings.push(MolfileFinding::ChargeFromBonds {
            atom: AtomId::new(0),
            location: line(5),
            charge,
        });
    }
    for mark_count in [1, 3] {
        findings.push(MolfileFinding::AmbiguousTetrahedralWedgeMarks {
            center: AtomId::new(2),
            location: line(7),
            mark_count,
        });
    }
    findings.push(MolfileFinding::UnrepresentableStereo {
        atom: AtomId::new(0),
        bond: BondId::new(1),
        reason: crate::io::UnrepresentableStereoReason::MoreThanFourNeighbors,
        location: line(14),
    });
    for count in [1, 2] {
        findings.push(MolfileFinding::AbsoluteStereoWithoutChiralFlag {
            elements: (0..count).map(StereoElementId::new).collect(),
        });
    }
    let texts = findings.iter().map(ToString::to_string).collect::<Vec<_>>();
    assert_eq!(
        texts,
        [
            "The axis bond at line 14 has 2 conflicting wedge marks. Its configuration is not \
             read.",
            "The atom at line 8 has valence 5, more than the allowed 4. No stereo is read from \
             the coordinates.",
            "The atom at line 6 has an invalid valence state. No stereo is read from the \
             coordinates.",
            "The atom at line 5 takes charge +1 from its bonds. Its neighbor at line 6 takes \
             charge -1.",
            "The atom at line 5 takes charge +1 from its bonds.",
            "The atom at line 5 takes charge -1 from its bonds.",
            "The wedge mark at the atom at line 7 does not set one configuration. Its \
             configuration is not read.",
            "The 3 wedge marks at the atom at line 7 do not set one configuration. Its \
             configuration is not read.",
            "The stereo mark on the bond at line 14 is not read. The marked atom has more than \
             four neighbors.",
            "The chiral flag is unset, but 1 drawn configuration is read as absolute.",
            "The chiral flag is unset, but 2 drawn configurations are read as absolute.",
        ]
    );
}
