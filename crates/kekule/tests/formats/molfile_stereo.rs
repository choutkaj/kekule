//! Molfile stereo marks and the chiral flag at interpretation.

use kekule::diagnostics::{DiagnosticKind, Severity, SourceLocation};
use kekule::molecule::ImplicitHydrogens;
use kekule::molfile::{self, MolfileInterpretation, MolfileInterpretationReport};
use kekule::perception::Perception;
use kekule::stereo::marks::UnrepresentableStereoReason;
use kekule::stereo::{self, StereoCarrier, StereoDescriptor, StereoElementKind};
use kekule::topology::{AtomIndex, Topology};

/// A V2000 record of `atoms` (symbol, x, y) and `bonds` (from, to, order,
/// stereo code), one-based, with the counts-line chiral flag `chiral`.
fn v2000(atoms: &[(&str, f64, f64)], bonds: &[(usize, usize, u8, u8)], chiral: bool) -> String {
    let mut text = format!(
        "marks\nkekule\n\n{:>3}{:>3}  0  0{:>3}  0            999 V2000\n",
        atoms.len(),
        bonds.len(),
        u8::from(chiral)
    );
    for (symbol, x, y) in atoms {
        text.push_str(&format!(
            "{x:>10.4}{y:>10.4}{:>10.4} {symbol:<3} 0  0  0  0  0  0\n",
            0.0
        ));
    }
    for (from, to, order, stereo) in bonds {
        text.push_str(&format!("{from:>3}{to:>3}{order:>3}{stereo:>3}  0  0  0\n"));
    }
    text.push_str("M  END\n");
    text
}

fn interpret(text: &str) -> MolfileInterpretation {
    molfile::parse_str(text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap_or_else(|error| panic!("{error}\n{text}"))
}

/// Bromochlorofluoromethane with a wedge from carbon to fluorine.
fn wedged_center(chiral: bool) -> String {
    v2000(
        &[
            ("C", 0.0, 0.0),
            ("F", 0.0, 1.0),
            ("Cl", 0.87, -0.5),
            ("Br", -0.87, -0.5),
        ],
        &[(1, 2, 1, 1), (1, 3, 1, 0), (1, 4, 1, 0)],
        chiral,
    )
}

#[test]
fn an_unset_chiral_flag_keeps_wedged_stereo_and_reports_it() {
    let interpretation = interpret(&wedged_center(false));
    let report = interpretation.report();
    let molecule = interpretation.topology();
    let elements = molecule
        .stereo_elements()
        .filter(|(_, element)| element.is_specified())
        .map(|(id, _)| id)
        .collect::<Vec<_>>();
    assert_eq!(elements.len(), 1);
    let [issue] = report.issues.as_slice() else {
        panic!("{:?}", report.issues);
    };
    assert_eq!(
        issue.message(),
        "The chiral flag is unset, but 1 drawn configuration is read as absolute."
    );
    assert_eq!(issue.severity(), Severity::Note);
    assert_eq!((issue.location(), issue.atoms()), (None, &[][..]));

    let interpretation = interpret(&wedged_center(true));
    assert!(interpretation.report().issues.is_empty());
    let molecule = interpretation.topology();
    assert_eq!(molecule.stereo_elements().count(), 1);

    // Without stereo, the flag means nothing.
    let unmarked = wedged_center(false).replace("  1  2  1  1", "  1  2  1  0");
    assert!(interpret(&unmarked).report().issues.is_empty());
}

#[test]
fn wedges_at_atoms_without_stereo_are_dropped() {
    let cases = [
        // Ethanol, wedged from the methylene carbon to oxygen.
        (
            vec![("C", 0.0, 0.0), ("C", 1.3, 0.75), ("O", 2.6, 0.0)],
            vec![(1, 2, 1, 0), (2, 3, 1, 1)],
        ),
        // Ethanol, hashed from the methyl carbon.
        (
            vec![("C", 0.0, 0.0), ("C", 1.3, 0.75), ("O", 2.6, 0.0)],
            vec![(1, 2, 1, 6), (2, 3, 1, 0)],
        ),
        // Propene, wedged from the sp2 carbon to the methyl.
        (
            vec![("C", 0.0, 0.0), ("C", 1.3, 0.75), ("C", 2.6, 0.0)],
            vec![(1, 2, 2, 0), (2, 3, 1, 1)],
        ),
        // Trimethylamine, whose nitrogen inverts.
        (
            vec![
                ("N", 0.0, 0.0),
                ("C", 0.0, 1.0),
                ("C", 0.87, -0.5),
                ("C", -0.87, -0.5),
            ],
            vec![(1, 2, 1, 1), (1, 3, 1, 0), (1, 4, 1, 0)],
        ),
    ];
    for (atoms, bonds) in cases {
        let text = v2000(&atoms, &bonds, true);
        let interpretation = interpret(&text);
        let molecule = interpretation.topology();
        assert_eq!(molecule.stereo_elements().count(), 0, "{text}");
        assert!(bonds.iter().any(|bond| bond.3 != 0), "{text}");
        assert_eq!(interpretation.report().issues, [], "{text}");
    }
}

#[test]
fn an_unset_chiral_flag_on_3d_coordinates_is_not_reported() {
    // Bromochlorofluoromethane as a conformation, as RDKit and docking
    // programs write it: the flag unset and no marks.
    let text = "conformation\n  kekule            3D\n\n  5  4  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\n    0.6000    0.6000    0.6000 F   0  0  0  0  0  0\n    0.6000   -0.6000   -0.6000 Cl  0  0  0  0  0  0\n   -0.6000    0.6000   -0.6000 Br  0  0  0  0  0  0\n   -0.6000   -0.6000    0.6000 H   0  0  0  0  0  0\n  1  2  1  0  0  0  0\n  1  3  1  0  0  0  0\n  1  4  1  0  0  0  0\n  1  5  1  0  0  0  0\nM  END\n";
    let interpretation = interpret(text);
    let molecule = interpretation.topology();
    assert_eq!(
        molecule
            .stereo_elements()
            .filter(|(_, element)| element.is_specified())
            .count(),
        1
    );
    assert!(interpretation.report().issues.is_empty());
}

/// The atoms of a regular hexagon of carbons, 1.4 Å from `center`, the
/// first at `start` degrees and the rest counterclockwise.
fn hexagon(center: (f64, f64), start: f64) -> Vec<(&'static str, f64, f64)> {
    (0..6)
        .map(|k| {
            let angle = (start + 60.0 * f64::from(k)).to_radians();
            (
                "C",
                center.0 + 1.4 * angle.cos(),
                center.1 + 1.4 * angle.sin(),
            )
        })
        .collect()
}

/// A point `distance` beyond `atom` on the line from `center`.
fn outward(
    symbol: &'static str,
    center: (f64, f64),
    atom: (&str, f64, f64),
    distance: f64,
) -> (&'static str, f64, f64) {
    let (dx, dy) = (atom.1 - center.0, atom.2 - center.1);
    let scale = 1.0 + distance / dx.hypot(dy);
    (symbol, center.0 + dx * scale, center.1 + dy * scale)
}

/// The six ring bonds of the hexagon whose first atom is `first`, the bond
/// to the last atom drawn from the first, all of V2000 type `order`.
fn hexagon_bonds(first: usize, order: u8) -> Vec<(usize, usize, u8, u8)> {
    let mut bonds = (0..5)
        .map(|k| (first + k, first + k + 1, order, 0))
        .collect::<Vec<_>>();
    bonds.push((first, first + 5, order, 0));
    bonds
}

/// 2-Chloro-6-fluoro-2'-bromo-6'-iodobiphenyl with aromatic (type 4)
/// rings. Atom 1 ends the axis, atoms 2 and 6 are its ring neighbors.
fn biphenyl(marked: usize, stereo: u8) -> String {
    let (left, right) = ((-1.4, 0.0), (2.9, 0.0));
    let mut atoms = hexagon(left, 0.0);
    atoms.push(outward("Cl", left, atoms[1], 1.0));
    atoms.push(outward("F", left, atoms[5], 1.0));
    let ring = hexagon(right, 180.0);
    atoms.extend(ring.iter().copied());
    atoms.push(outward("Br", right, ring[1], 1.0));
    atoms.push(outward("I", right, ring[5], 1.0));
    let mut bonds = hexagon_bonds(1, 4);
    bonds.extend([(2, 7, 1, 0), (6, 8, 1, 0)]);
    bonds.extend(hexagon_bonds(9, 4));
    bonds.extend([(10, 15, 1, 0), (14, 16, 1, 0), (1, 9, 1, 0)]);
    for bond in &mut bonds {
        if (bond.0, bond.1) == (1, marked) {
            bond.3 = stereo;
        }
    }
    v2000(&atoms, &bonds, true)
}

#[test]
fn axis_wedges_on_aromatic_bonds_do_not_depend_on_the_kekule_structure() {
    // V2000 stereo code 1 is a wedge and 6 a hash.
    let axis = |marked: usize, stereo: u8| {
        let text = biphenyl(marked, stereo);
        let interpretation = interpret(&text);
        assert!(interpretation.report().issues.is_empty(), "{text}");
        let molecule = interpretation.topology();
        let elements = molecule
            .stereo_elements()
            .map(|(_, element)| element.clone())
            .collect::<Vec<_>>();
        let [element] = elements.as_slice() else {
            panic!("one axis: {elements:?}\n{text}");
        };
        assert!(
            matches!(element.kind, StereoElementKind::Axis(_)) && element.is_specified(),
            "{element:?}"
        );
        element.clone()
    };
    // A wedge to one ring neighbor states what a hash to the other does,
    // whichever of the two ring bonds localization makes double.
    assert_eq!(axis(2, 1), axis(6, 6));
    assert_eq!(axis(2, 6), axis(6, 1));
    assert_ne!(axis(2, 1), axis(2, 6));
}

#[test]
fn conflicting_axis_wedges_are_dropped_and_reported() {
    // Wedges to both ring neighbors of the axis's first atom state opposite
    // configurations.
    let text = biphenyl(2, 1).replace("  1  6  4  0", "  1  6  4  1");
    let interpretation = interpret(&text);
    let molecule = interpretation.topology();
    assert_eq!(molecule.stereo_elements().count(), 0, "{text}");
    let report = interpretation.report();
    // Sixteen atoms, then the axis bond is the seventeenth bond.
    let axis = report.bond_mappings[16];
    assert_eq!(axis.location, SourceLocation::at_line(37));
    let [issue] = report.issues.as_slice() else {
        panic!("{:?}\n{text}", report.issues);
    };
    assert_eq!(
        issue.message(),
        "The axis bond at line 37 has 2 conflicting wedge marks. Its configuration is not read."
    );
    assert_eq!(issue.severity(), Severity::Warning);
    assert_eq!(issue.location(), Some(axis.location));
    assert_eq!(issue.atoms(), [AtomIndex::new(0), AtomIndex::new(8)]);
}

#[test]
fn wedges_marking_stereo_kekule_cannot_represent_are_reported() {
    let ring = hexagon((1.4, 0.0), 180.0);
    let mut borane = vec![("B", 0.0, 0.0)];
    let mut borane_bonds = Vec::new();
    for (index, angle) in [0.0_f64, 120.0, 240.0].into_iter().enumerate() {
        let (sin, cos) = angle.to_radians().sin_cos();
        let first = borane.len() + 1;
        borane.extend(
            ring.iter()
                .map(|(symbol, x, y)| (*symbol, x * cos - y * sin, x * sin + y * cos)),
        );
        borane_bonds.extend(hexagon_bonds(first, 4));
        // V2000 stereo code 4 is a wavy bond.
        borane_bonds.push((1, first, 1, if index == 0 { 4 } else { 0 }));
    }
    let cases = [
        // A P-stereogenic phosphine bound to rhodium by a coordination
        // (type 9) bond.
        (
            vec![
                ("P", 0.0, 0.0),
                ("C", 0.0, 1.5),
                ("C", 1.3, -0.75),
                ("C", 2.6, 0.0),
                ("F", -1.3, -0.75),
                ("Rh", 0.0, -2.2),
            ],
            vec![
                (1, 2, 1, 1),
                (1, 3, 1, 0),
                (3, 4, 1, 0),
                (1, 5, 1, 0),
                (1, 6, 9, 0),
            ],
            UnrepresentableStereoReason::ZeroOrDativeBond,
        ),
        // A trigonal-bipyramidal phosphorus.
        (
            vec![
                ("P", 0.0, 0.0),
                ("F", 0.0, 1.6),
                ("Cl", 1.5, 0.3),
                ("Br", -1.5, 0.3),
                ("I", 0.9, -1.3),
                ("C", -0.9, -1.3),
            ],
            vec![
                (1, 2, 1, 1),
                (1, 3, 1, 0),
                (1, 4, 1, 0),
                (1, 5, 1, 0),
                (1, 6, 1, 0),
            ],
            UnrepresentableStereoReason::MoreThanFourNeighbors,
        ),
        // Triphenylborane, wavy from boron to one ring: both other
        // boron-carbon bonds could be the axis.
        (
            borane,
            borane_bonds,
            UnrepresentableStereoReason::SeveralCandidateAxes,
        ),
    ];
    for (atoms, bonds, reason) in cases {
        let text = v2000(&atoms, &bonds, true);
        let interpretation = interpret(&text);
        let molecule = interpretation.topology();
        assert_eq!(molecule.stereo_elements().count(), 0, "{text}");
        let marked = bonds
            .iter()
            .position(|bond| bond.3 != 0)
            .expect("one marked bond");
        let report = interpretation.report();
        let mapping = report.bond_mappings[marked];
        let line = 5 + atoms.len() + marked;
        assert_eq!(mapping.location, SourceLocation::at_line(line), "{text}");
        let [issue] = report.issues.as_slice() else {
            panic!("{:?}\n{text}", report.issues);
        };
        assert_eq!(
            issue.message(),
            format!("The stereo mark on the bond at line {line} is not read. {reason}"),
            "{text}"
        );
        assert_eq!(issue.severity(), Severity::Warning, "{text}");
        assert_eq!(issue.location(), Some(mapping.location), "{text}");
        // The marked atom is the first; the bond's other end is the second
        // atom of its record.
        let other = AtomIndex::new(u32::try_from(bonds[marked].1 - 1).unwrap());
        assert_eq!(issue.atoms(), [AtomIndex::new(0), other], "{text}");
    }
}

/// The published molecule and report of a one-component record.
fn read_with_report(text: &str) -> (Topology, MolfileInterpretationReport) {
    let interpretation = interpret(text);
    assert_eq!(interpretation.topology().molecule_count(), 1, "{text}");
    let (structure, report, _) = interpretation.into_parts();
    (structure.topology().clone(), report)
}

fn chain_text(error: &(dyn std::error::Error + 'static)) -> String {
    let mut text = error.to_string();
    let mut source = error.source();
    while let Some(cause) = source {
        text.push_str(": ");
        text.push_str(&cause.to_string());
        source = cause.source();
    }
    text
}

/// A V2000 tetrahedron of `symbol` with V2000 charge code `charge_code`,
/// wedged from the center to fluorine, with the chiral flag set.
fn wedged_tetrahedron(symbol: &str, charge_code: u8, mirror: bool) -> String {
    let y = if mirror { -1.0 } else { 1.0 };
    format!(
        "stereo drawing\nkekule\n\n  4  3  0  0  1  0            999 V2000\n    0.0000    0.0000    0.0000 {symbol:<3} 0  {charge_code}  0  0  0  0\n    1.0000    0.0000    0.0000 F   0  0  0  0  0  0\n   -1.0000    0.0000    0.0000 Cl  0  0  0  0  0  0\n    0.0000{y:10.4}    0.0000 Br  0  0  0  0  0  0\n  1  2  1  1  0  0  0\n  1  3  1  0  0  0  0\n  1  4  1  0  0  0  0\nM  END\n"
    )
}

/// A carbon at `points[0]` bonded to F, Cl, Br, and I at the other points,
/// wedged to fluorine, with the chiral flag set.
fn wedge_drawing(points: &[[f64; 2]], scale: f64, mirror: f64, v3000: bool) -> String {
    let symbols = ["C", "F", "Cl", "Br", "I"];
    let mut source = format!(
        "drawing\nkekule\n\n{:3}{:3}  0  0  1  0            999 V2000\n",
        points.len(),
        points.len() - 1
    );
    if v3000 {
        source = format!("drawing\nkekule\n\n  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS {} {} 0 0 1\nM  V30 BEGIN ATOM\n", points.len(), points.len() - 1);
    }
    for (index, [x, y]) in points.iter().enumerate() {
        let (x, y) = (scale * (x + 3.0), scale * (mirror * y - 2.0));
        if v3000 {
            source += &format!("M  V30 {} {} {x} {y} 0 0\n", index + 1, symbols[index]);
        } else {
            source += &format!(
                "{x:10.4}{y:10.4}    0.0000 {:<3} 0  0  0  0  0  0\n",
                symbols[index]
            );
        }
    }
    if v3000 {
        source += "M  V30 END ATOM\nM  V30 BEGIN BOND\n";
    }
    for index in 1..points.len() {
        if v3000 {
            source += &format!(
                "M  V30 {index} 1 1 {}{}\n",
                index + 1,
                if index == 1 { " CFG=1" } else { "" }
            );
        } else {
            source += &format!(
                "  1{:3}  1{:3}  0  0  0\n",
                index + 1,
                usize::from(index == 1)
            );
        }
    }
    if v3000 {
        source += "M  V30 END BOND\nM  V30 END CTAB\n";
    }
    source + "M  END\n"
}

#[test]
fn bond_stereo_needs_enough_source_context() {
    // A wedge at a methyl is dropped; a crossed double bond without
    // carriers fails.
    let input = |order_code: u8, stereo_code: u8| {
        format!(
            "stereo\nkekule\n\n  2  1  0  0  0  0            999 V2000\n   -1.2500    0.0000    0.0000 C   0  0  0  0  0  0\n    1.2500    0.0000    0.0000 C   0  0  0  0  0  0\n  1  2  {order_code}  {stereo_code}  0  0  0\nM  END\n"
        )
    };
    for stereo_code in [1, 4, 6] {
        let interpretation = interpret(&input(1, stereo_code));
        let molecule = interpretation.topology();
        assert_eq!(molecule.stereo_elements().count(), 0);
        assert_eq!(
            interpretation.report().issues,
            [],
            "stereo code {stereo_code}"
        );
    }
    let error = molfile::parse_str(&input(2, 3), Default::default())
        .expect("bond stereo syntax should parse")
        .interpret(Default::default())
        .expect_err("under-specified stereo must not publish a molecule");
    assert_eq!(error.kind(), DiagnosticKind::Chemistry);
    assert_eq!(error.location(), Some(SourceLocation::at_line(7)));
    let text = chain_text(&error);
    assert!(text.contains("on bond 0"), "{text}");
}

#[test]
fn omitted_tetrahedral_hydrogens_come_from_source_valence() {
    for symbol in ["C", "N", "S", "P"] {
        let input = format!(
            "stereo hydrogen\nkekule\n\n  4  3  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 {symbol:<3} 0  0  0  0  0  0\n    1.0000    0.0000    0.0000 F   0  0  0  0  0  0\n   -1.0000    0.0000    0.0000 Cl  0  0  0  0  0  0\n    0.0000    1.0000    0.0000 Br  0  0  0  0  0  0\n  1  2  1  1  0  0  0\n  1  3  1  0  0  0  0\n  1  4  1  0  0  0  0\nM  END\n"
        );
        let molecule = interpret(&input).into_topology();
        if symbol == "N" {
            // An amine nitrogen inverts, so its wedge marks no stereo center.
            assert_eq!(molecule.stereo_elements().count(), 0);
            continue;
        }
        // Neutral sulfur with three neighbors is a sulfonium drawn without
        // its charge: it takes +1 and keeps its lone pair.
        let charge = i8::from(symbol == "S");
        assert_eq!(
            molecule.atom(AtomIndex::new(0)).unwrap().formal_charge(),
            charge
        );
        let expected_carrier = if symbol == "P" || symbol == "S" {
            StereoCarrier::ImplicitLonePair
        } else {
            assert_eq!(
                molecule.atom(AtomIndex::new(0)).unwrap().hydrogens(),
                ImplicitHydrogens::Fixed(1)
            );
            StereoCarrier::ImplicitHydrogen
        };
        assert_eq!(molecule.stereo_elements().count(), 1);
        assert!(molecule.stereo_elements().any(|(_, element)| {
            matches!(
                &element.kind,
                StereoElementKind::Tetrahedral(stereo)
                    if stereo.carriers.contains(&expected_carrier)
            )
        }));
    }
}

#[test]
fn valid_wedge_geometry_is_scale_and_reflection_consistent() {
    // RDKit 2026.03.3 independently checks these drawing configurations.
    for (points, original) in [
        (
            vec![[0.0, 0.0], [1.0, 0.0], [-1.0, 0.0], [0.0, 1.0]],
            StereoDescriptor::S,
        ),
        (
            vec![[0.0, 0.0], [1.0, 0.0], [-1.0, 0.0], [0.0, 1.0], [0.0, -1.0]],
            StereoDescriptor::R,
        ),
        (
            vec![[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [0.0, 1.0]],
            StereoDescriptor::R,
        ),
        (
            vec![[0.0, 0.0], [0.0, 0.0], [-1.0, 0.0], [0.0, 1.0]],
            StereoDescriptor::S,
        ),
        // Local drawings from PubChem 10524, with distinct test ligands.
        // The three unmarked bonds lie on the same side of the center;
        // their drawing order must not be read as a displaced tetrahedron.
        (
            vec![
                [6.3981, -0.4499],
                [6.3820, -1.4914],
                [7.2641, 0.0501],
                [6.1950, -0.0800],
                [5.5320, 0.0501],
            ],
            StereoDescriptor::S,
        ),
        (
            vec![
                [7.2641, 1.0501],
                [7.6891, 1.7862],
                [6.8422, 1.0410],
                [7.2641, 0.0501],
                [6.3981, 1.5501],
            ],
            StereoDescriptor::S,
        ),
    ] {
        for v3000 in [false, true] {
            for scale in [0.1, 1.0, 10.0] {
                for mirror in [-1.0, 1.0] {
                    let source = wedge_drawing(&points, scale, mirror, v3000);
                    let (molecule, report) = read_with_report(&source);
                    assert!(report.issues.is_empty(), "{source}");
                    let mut perception = Perception::of(&molecule).unwrap();
                    let assignment = stereo::cip::assign_cip_descriptors(
                        &molecule,
                        &mut perception,
                        Default::default(),
                    )
                    .unwrap();
                    let expected = if mirror > 0.0 {
                        original
                    } else if original == StereoDescriptor::R {
                        StereoDescriptor::S
                    } else {
                        StereoDescriptor::R
                    };
                    assert_eq!(assignment.assigned.len(), 1, "{source}");
                    assert_eq!(assignment.assigned[0].descriptor, expected, "{source}");
                }
            }
        }
    }
}

#[test]
fn redundant_wedges_preserve_consistent_and_unknown_configurations() {
    let source = wedged_tetrahedron("C", 0, false)
        .replace("   -1.0000    0.0000", "   -0.5000    0.8660")
        .replace("    0.0000    1.0000", "   -0.5000   -0.8660");
    let original = interpret(&source).into_topology();
    let redundant = source.replace("  1  3  1  0", "  1  3  1  1");
    let (molecule, report) = read_with_report(&redundant);
    assert!(report.issues.is_empty());
    assert_eq!(
        molecule.stereo_elements().next().unwrap().1.kind,
        original.stereo_elements().next().unwrap().1.kind
    );

    let unknown = source.replace("  1  3  1  0", "  1  3  1  4");
    let molecule = interpret(&unknown).into_topology();
    assert!(molecule
        .stereo_elements()
        .next()
        .unwrap()
        .1
        .is_explicitly_unknown());

    let degenerate = unknown
        .replace("    1.0000    0.0000", "    0.0000    0.0000")
        .replace("   -0.5000    0.8660", "    0.0000    0.0000")
        .replace("   -0.5000   -0.8660", "    0.0000    0.0000");
    let (molecule, report) = read_with_report(&degenerate);
    assert!(report.issues.is_empty());
    assert!(molecule
        .stereo_elements()
        .next()
        .unwrap()
        .1
        .is_explicitly_unknown());

    let conflicting = source.replace("  1  3  1  0", "  1  3  1  6");
    let (molecule, report) = read_with_report(&conflicting);
    let [issue] = report.issues.as_slice() else {
        panic!("{:?}", report.issues);
    };
    assert_eq!(
        issue.message(),
        "The 2 wedge marks at the atom at line 5 do not set one configuration. Its \
         configuration is not read."
    );
    assert_eq!(issue.severity(), Severity::Warning);
    assert_eq!(issue.location(), Some(SourceLocation::at_line(5)));
    assert_eq!(issue.atoms(), [AtomIndex::new(0)]);
    assert!(molecule.stereo_elements().next().is_none());
}

#[test]
fn a_wedge_at_a_protonated_amine_is_dropped() {
    // Methylethylpropylammonium: its hydrogen exchanges, so the nitrogen
    // keeps no configuration.
    let atoms = [
        ("N", 0.0, 0.0),
        ("C", 0.0, 1.0),
        ("C", 0.87, -0.5),
        ("C", 1.74, 0.0),
        ("C", -0.87, -0.5),
        ("C", -1.74, 0.0),
        ("C", -2.61, -0.5),
    ];
    let bonds = [
        (1, 2, 1, 1),
        (1, 3, 1, 0),
        (3, 4, 1, 0),
        (1, 5, 1, 0),
        (5, 6, 1, 0),
        (6, 7, 1, 0),
    ];
    let text = v2000(&atoms, &bonds, true).replace("M  END", "M  CHG  1   1   1\nM  END");
    let interpretation = interpret(&text);
    let molecule = interpretation.topology();
    assert_eq!(molecule.stereo_elements().count(), 0);
    assert_eq!(interpretation.report().issues, []);
}

#[test]
fn a_wedge_at_a_center_with_two_equivalent_ligands_is_dropped() {
    // Dimethyl(ethyl)phosphine oxide: its methyls are one ligand.
    let atoms = [
        ("P", 0.0, 0.0),
        ("C", 0.0, 1.0),
        ("C", 0.87, -0.5),
        ("O", -0.87, -0.5),
        ("C", 0.0, -1.0),
        ("C", 0.87, -1.5),
    ];
    let bonds = [
        (1, 2, 1, 1),
        (1, 3, 1, 0),
        (1, 4, 2, 0),
        (1, 5, 1, 0),
        (5, 6, 1, 0),
    ];
    let interpretation = interpret(&v2000(&atoms, &bonds, true));
    assert_eq!(interpretation.topology().stereo_elements().count(), 0);
    assert_eq!(interpretation.report().issues, []);
}

/// N-methyl-N-ethyl-2-phenylethylamine as RDKit writes it from 3D, with an
/// atom parity and a hash at its nitrogen, protonated or not.
fn amine_with_parity(protonated: bool) -> String {
    format!(
        "\n     RDKit          3D\n\n  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 12 12 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C -2.871470 1.836613 0.556030 0
M  V30 2 C -2.803581 0.477321 -0.064249 0
M  V30 3 N -1.928204 -0.418900 0.697586 0 CFG=1{}
M  V30 4 C -2.282188 -1.769913 0.414814 0
M  V30 5 C -0.577674 -0.041360 0.478588 0
M  V30 6 C 0.341977 -1.084319 -0.049855 0
M  V30 7 C 1.693192 -0.433690 -0.189391 0
M  V30 8 C 2.550682 -0.488268 0.893231 0
M  V30 9 C 3.802186 0.103578 0.790911 0
M  V30 10 C 4.181400 0.735743 -0.374634 0
M  V30 11 C 3.316938 0.792085 -1.469352 0
M  V30 12 C 2.077731 0.199813 -1.352400 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 1 2 3
M  V30 3 1 3 4 CFG=3
M  V30 4 1 3 5
M  V30 5 1 5 6
M  V30 6 1 6 7
M  V30 7 2 7 8
M  V30 8 1 8 9
M  V30 9 2 9 10
M  V30 10 1 10 11
M  V30 11 2 11 12
M  V30 12 1 12 7
M  V30 END BOND
M  V30 END CTAB
M  END
",
        if protonated { " CHG=1" } else { "" }
    )
}

#[test]
fn a_parity_at_an_amine_nitrogen_is_dropped() {
    // A protonated amine exchanges its hydrogen and a neutral one inverts,
    // so neither the parity nor the hash marks a stereocenter.
    for protonated in [true, false] {
        let interpretation = interpret(&amine_with_parity(protonated));
        let molecule = interpretation.topology();
        assert_eq!(molecule.stereo_elements().count(), 0, "{protonated}");
        assert_eq!(interpretation.report().issues, [], "{protonated}");
    }
}

#[test]
fn a_parity_at_a_phosphate_is_dropped() {
    // Ethyl methyl phosphate drawn flat, with a parity at its phosphorus.
    let text = "phosphate\nkekule\n\n  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 7 6 0 0 1
M  V30 BEGIN ATOM
M  V30 1 C -2.5 0 0 0
M  V30 2 O -1.25 0 0 0
M  V30 3 P 0 0 0 0 CFG=1
M  V30 4 O 0 1.25 0 0
M  V30 5 O 0 -1.25 0 0
M  V30 6 O 1.25 0 0 0
M  V30 7 C 2.5 0 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 1 2 3
M  V30 3 2 3 4
M  V30 4 1 3 5
M  V30 5 1 3 6
M  V30 6 1 6 7
M  V30 END BOND
M  V30 END CTAB
M  END
";
    let interpretation = interpret(text);
    assert_eq!(interpretation.topology().stereo_elements().count(), 0);
    assert_eq!(interpretation.report().issues, []);
}

#[test]
fn v3000_stereo_groups_may_span_molecules() {
    let one = v2000(
        &[
            ("C", 0.0, 0.0),
            ("F", 1.0, 0.0),
            ("Cl", -1.0, 0.0),
            ("Br", 0.0, 1.0),
        ],
        &[(1, 2, 1, 1), (1, 3, 1, 0), (1, 4, 1, 0)],
        false,
    );
    let interpreted = molfile::parse_str(&one, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap();
    let v3000 = molfile::MolfileWriteOptions {
        version: molfile::MolfileWriteVersion::V3000,
        ..molfile::MolfileWriteOptions::default()
    };
    let source = molfile::write(interpreted.structure(), v3000)
        .unwrap()
        .0
        .replace("COUNTS 4 3", "COUNTS 8 6")
        .replace(
            "M  V30 END ATOM",
            "M  V30 5 C 5 0 0 0\nM  V30 6 F 6 0 0 0\nM  V30 7 Cl 4 0 0 0\nM  V30 8 Br 5 1 0 0\nM  V30 END ATOM",
        )
        .replace(
            "M  V30 END BOND",
            "M  V30 4 1 5 6 CFG=1\nM  V30 5 1 5 7\nM  V30 6 1 5 8\nM  V30 END BOND",
        );
    for (group, kind) in [
        ("MDLV30/STERAC1", stereo::StereoGroupKind::And),
        ("MDLV30/STEREL1", stereo::StereoGroupKind::Or),
        ("MDLV30/STEABS", stereo::StereoGroupKind::Absolute),
    ] {
        let source = source.replace(
            "M  V30 END CTAB",
            &format!("M  V30 BEGIN COLLECTION\nM  V30 {group} ATOMS=(2 1 5)\nM  V30 END COLLECTION\nM  V30 END CTAB"),
        );
        let interpreted = molfile::parse_str(&source, Default::default())
            .unwrap()
            .interpret(Default::default())
            .unwrap();
        let topology = interpreted.topology();
        assert_eq!(topology.molecule_count(), 2, "{group}");
        // One group holds the centers of both molecules.
        let groups = topology.stereo_groups().collect::<Vec<_>>();
        assert_eq!(groups.len(), 1, "{group}");
        assert_eq!(groups[0].1.kind, kind, "{group}");
        assert_eq!(groups[0].1.members.len(), 2, "{group}");
        let output = molfile::write(interpreted.structure(), v3000).unwrap().0;
        assert_eq!(output.matches(group).count(), 1, "{group}");
        assert!(
            output.contains(&format!("{group} ATOMS=(2 1 5)")),
            "{group}"
        );
        let again = molfile::parse_str(&output, Default::default())
            .unwrap()
            .interpret(Default::default())
            .unwrap();
        assert_eq!(again.topology().molecule_count(), 2, "{group}");
        assert_eq!(again.topology().stereo_groups().count(), 1, "{group}");
    }
}
