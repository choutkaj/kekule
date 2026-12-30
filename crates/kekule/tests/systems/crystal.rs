//! Space groups, symmetry operations, and the symmetry mates of a structure.

use std::error::Error;
use std::num::NonZeroUsize;
use std::sync::Arc;

use kekule::crystal::{
    symmetry_mates, symmetry_mates_with, Crystal, MateScope, SpaceGroup, SymmetryCopy,
    SymmetryMates, SymmetryOperation,
};
use kekule::diagnostics::GeometryErrorKind;
use kekule::formats::StructureInterpretOptions;
use kekule::interactions::{
    find_interactions_within, InteractionCriteria, InteractionFeatures, InteractionKind,
};
use kekule::math::{CellParameters, PeriodicCell, Point3};
use kekule::parallel::{Run, ScopedThreads};
use kekule::structure::Structure;
use kekule::units::Length;

fn operation(text: &str) -> SymmetryOperation {
    text.parse().unwrap()
}

fn cell(lengths: [f64; 3], angles: [f64; 3]) -> PeriodicCell {
    PeriodicCell::from_parameters(CellParameters { lengths, angles }).unwrap()
}

fn crystal_of(lengths: [f64; 3], angles: [f64; 3], group: &str) -> Crystal {
    Crystal::new(cell(lengths, angles), SpaceGroup::from_name(group).unwrap()).unwrap()
}

/// One `HETATM` record; `name` is the atom name as columns 13-16 hold it.
fn hetatm(serial: usize, name: &str, residue: &str, number: i32, [x, y, z]: [f64; 3]) -> String {
    // A name that starts in column 13 is a two-letter element's.
    let element = match name.strip_prefix(' ') {
        Some(name) => &name[..1],
        None => name,
    };
    format!(
        "HETATM{serial:>5} {name:<4} {residue:>3} A{number:>4}    {x:>8.3}{y:>8.3}{z:>8.3}  1.00 10.00          {element:>2}\n"
    )
}

/// The structure of PDB atom records, without a cell.
fn read_structure(records: &str) -> Structure {
    kekule::pdb::parse_str(&format!("{records}END\n"), Default::default())
        .unwrap()
        .interpret(StructureInterpretOptions::default())
        .unwrap()
        .into_structure()
}

fn angstroms(structure: &Structure) -> Vec<Point3> {
    structure
        .positions()
        .values()
        .iter()
        .map(|point| Point3::new(point.x * 10.0, point.y * 10.0, point.z * 10.0))
        .collect()
}

#[test]
fn operations_read_and_write_the_international_tables_notation() {
    let screw = operation("-x+1/2,-y,z+1/2");
    assert_eq!(screw.to_string(), "-x+1/2,-y,z+1/2");
    assert_eq!(screw.rotation(), [[-1, 0, 0], [0, -1, 0], [0, 0, 1]]);
    assert_eq!(screw.translation(), [0.5, 0.0, 0.5]);
    assert!(screw.is_proper());
    // The archive writes capitals and the translation first or last.
    assert_eq!(operation("-X+1/2,-Y,Z+1/2"), screw);
    assert_eq!(operation("1/2-x, -y, 1/2+z"), screw);
    assert_eq!(operation("-x+0.5,-y,z+.5"), screw);
    assert_eq!(operation("x-y,x,z+5/6").to_string(), "x-y,x,z+5/6");
    assert_eq!(operation("-y,x-y,z+0.3333").to_string(), "-y,x-y,z+1/3");
    assert!(!operation("x,-y,z").is_proper());
    assert!(!operation("-x,-y,-z").is_proper());
    assert_eq!(SymmetryOperation::default(), operation("x,y,z"));
    for text in [
        "",
        "x,y",
        "x,y,z,x",
        "x,y,w",
        "x,x,z",
        "x+1/7,y,z",
        "x,y,z+",
    ] {
        let error = text.parse::<SymmetryOperation>().unwrap_err();
        assert_eq!(error.kind(), &GeometryErrorKind::InvalidOperation);
        assert_eq!(
            error.to_string(),
            format!("{text:?} is not a symmetry operation.")
        );
    }
}

#[test]
fn operations_compose_and_invert() {
    let screw = operation("-x,y+1/2,-z");
    assert_eq!(screw.apply([0.1, 0.2, 0.3]), [-0.1, 0.7, -0.3]);
    // Twice a twofold screw is one cell along its axis.
    assert_eq!(screw.compose(screw), operation("x,y+1,z"));
    assert_eq!(
        screw.compose(screw).within_cell(),
        SymmetryOperation::identity()
    );
    assert_eq!(screw.inverse(), operation("-x,y-1/2,-z"));
    let threefold = operation("-y,x-y,z+1/3");
    assert_eq!(
        threefold.inverse().compose(threefold),
        SymmetryOperation::identity()
    );
    assert_eq!(
        threefold.compose(threefold).compose(threefold),
        operation("x,y,z+1")
    );
    // `a.compose(b)` applies `b` first.
    let (a, b) = (operation("-x,-y,z"), operation("y,x,-z+1/4"));
    let point = [0.11, 0.23, 0.37];
    let composed = a.compose(b).apply(point);
    let stepwise = a.apply(b.apply(point));
    for axis in 0..3 {
        assert!((composed[axis] - stepwise[axis]).abs() < 1e-12);
    }
}

#[test]
fn the_names_of_the_archive_read_their_settings() {
    // Name, number, operations, and the name of the setting.
    for (name, number, operations, setting) in [
        ("P 1", 1, 1, "P 1"),
        ("P 1-", 2, 2, "P -1"),
        ("P -1", 2, 2, "P -1"),
        ("P 1 21 1", 4, 2, "P 1 21 1"),
        ("P 21", 4, 2, "P 1 21 1"),
        ("P 1 1 21", 4, 2, "P 1 1 21"),
        ("C 1 2 1", 5, 4, "C 1 2 1"),
        ("C 2", 5, 4, "C 1 2 1"),
        ("I 1 2 1", 5, 4, "I 1 2 1"),
        ("A 1 2 1", 5, 4, "A 1 2 1"),
        ("C 1 21 1", 5, 4, "C 1 21 1"),
        ("I 1 21 1", 5, 4, "I 1 21 1"),
        ("P 1 21/c 1", 14, 4, "P 1 21/c 1"),
        ("P 21 21 2 A", 18, 4, "P 21 21 2 A"),
        ("P 21 21 21", 19, 4, "P 21 21 21"),
        ("p212121", 19, 4, "P 21 21 21"),
        ("P2(1)2(1)2(1)", 19, 4, "P 21 21 21"),
        ("P_21_21_21", 19, 4, "P 21 21 21"),
        ("P b c a", 61, 8, "P b c a"),
        ("I 41/a", 88, 16, "I 41/a :1"),
        ("I 41/a :2", 88, 16, "I 41/a :2"),
        ("C 4 21 2", 89, 16, "C 4 21 2"),
        ("F 4 2 2", 97, 32, "F 4 2 2"),
        ("H 3", 146, 9, "R 3 :H"),
        ("R 3 :H", 146, 9, "R 3 :H"),
        ("R 3", 146, 3, "R 3 :R"),
        ("R 3 :R", 146, 3, "R 3 :R"),
        ("H 3 2", 155, 18, "R 3 2 :H"),
        ("H -3", 148, 18, "R -3 :H"),
        ("P 61 2 2", 178, 12, "P 61 2 2"),
        ("P m 3 m", 221, 48, "P m -3 m"),
        ("F m -3 m", 225, 192, "F m -3 m"),
    ] {
        let group = SpaceGroup::from_name(name).unwrap_or_else(|error| panic!("{name}: {error}"));
        assert_eq!(group.number(), Some(number), "{name}");
        assert_eq!(group.operations().len(), operations, "{name}");
        assert_eq!(group.name(), Some(setting), "{name}");
        assert_eq!(
            group.operations()[0],
            SymmetryOperation::identity(),
            "{name}"
        );
    }
    let error = SpaceGroup::from_name("P 5").unwrap_err();
    assert_eq!(error.kind(), &GeometryErrorKind::UnknownSpaceGroup);
    assert_eq!(
        error.to_string(),
        "No space group setting is named \"P 5\"."
    );
}

#[test]
fn operations_number_as_the_archive_lists_them() {
    // `REMARK 290` of entries in these groups.
    let listed = |name: &str| {
        SpaceGroup::from_name(name)
            .unwrap()
            .operations()
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
    };
    assert_eq!(
        listed("P 21 21 21"),
        [
            "x,y,z",
            "-x+1/2,-y,z+1/2",
            "-x,y+1/2,-z+1/2",
            "x+1/2,-y+1/2,-z"
        ]
    );
    assert_eq!(
        listed("C 1 2 1"),
        ["x,y,z", "-x,y,-z", "x+1/2,y+1/2,z", "-x+1/2,y+1/2,-z"]
    );
    assert_eq!(listed("R 3"), ["x,y,z", "z,x,y", "y,z,x"]);
    assert_eq!(
        listed("P 31 2 1"),
        [
            "x,y,z",
            "-y,x-y,z+1/3",
            "-x+y,-x,z+2/3",
            "y,x,-z",
            "x-y,-y,-z+2/3",
            "-x,-x+y,-z+1/3"
        ]
    );
}

#[test]
fn operations_that_are_a_group_are_a_space_group() {
    let group = SpaceGroup::from_operations(
        [
            "x,y,z",
            "x+1/2,-y+1/2,-z",
            "-x,y+1/2,-z+1/2",
            "-x+1/2,-y,z+1/2",
        ]
        .map(operation),
    )
    .unwrap();
    assert_eq!(group.number(), Some(19));
    assert_eq!(group.name(), Some("P 21 21 21"));
    assert_eq!(group.hall_symbol(), Some("P 2ac 2ab"));
    // The order given is kept: it numbers the copies.
    assert_eq!(group.operations()[1], operation("x+1/2,-y+1/2,-z"));
    let named = SpaceGroup::from_name("P 21 21 21").unwrap();
    assert!(group.has_operations_of(&named));
    assert_ne!(group, named);
    assert!(group.is_sohncke());
    assert!(!SpaceGroup::from_name("P 1 21/c 1").unwrap().is_sohncke());
    // No setting of the tables: a twofold axis off the origin.
    let shifted = SpaceGroup::from_operations(["x,y,z", "-x+1/4,y,-z"].map(operation)).unwrap();
    assert_eq!((shifted.number(), shifted.name()), (None, None));
    for operations in [
        vec![],
        vec!["-x,y,-z"],
        vec!["x,y,z", "-x,y+1/2,-z", "-x,y,-z"],
        vec!["x,y,z", "x,y,z"],
        vec!["x,y,z", "x+1,y,z"],
        vec!["x,y,z", "-y,x-y,z"],
    ] {
        let count = operations.len();
        let error = SpaceGroup::from_operations(operations.into_iter().map(operation)).unwrap_err();
        assert_eq!(
            error.kind(),
            &GeometryErrorKind::NotAGroup { operations: count }
        );
    }
}

#[test]
fn the_identity_may_be_listed_anywhere() {
    let named = SpaceGroup::from_name("P 1 21 1").unwrap();
    assert_eq!(named.identity_copy(), SymmetryCopy::new(0, [0; 3]));
    // Listed second, and a cell along a away.
    let listed = SpaceGroup::from_operations(["-x,y+1/2,-z", "x+1,y,z"].map(operation)).unwrap();
    assert_eq!(listed.number(), Some(4));
    assert_eq!(listed.identity_copy().to_string(), "2_455");

    // The structure itself is no mate of it, and the mates are the same
    // atoms at the same places under other names.
    let structure = small_model();
    let lattice = cell([10.0, 12.0, 14.0], [90.0, 105.0, 90.0]);
    let distance = Length::from_angstrom(6.0);
    let search = |group: SpaceGroup| {
        let crystal = Crystal::new(lattice, group).unwrap();
        let mates = symmetry_mates(&structure, &crystal, distance).unwrap();
        let mut places = mates
            .mates()
            .map(|mate| {
                let point = mate.position.scaled(Length::from_nm(1.0).as_angstrom());
                (
                    mate.atom.index(),
                    [point.x, point.y, point.z].map(|value| (value * 1e6).round() as i64),
                )
            })
            .collect::<Vec<_>>();
        places.sort_unstable();
        (places, mates.copies().to_vec())
    };
    let (expected, _) = search(named);
    let (found, copies) = search(listed.clone());
    assert!(!expected.is_empty());
    assert_eq!(found, expected);
    assert!(!copies.contains(&listed.identity_copy()));
}

#[test]
fn copies_read_the_notations_of_both_formats() {
    let copy = |text: &str| text.parse::<SymmetryCopy>().unwrap();
    assert_eq!(copy("1_555"), SymmetryCopy::new(0, [0, 0, 0]));
    assert_eq!(copy("2_655"), SymmetryCopy::new(1, [1, 0, 0]));
    assert_eq!(copy("12_346"), SymmetryCopy::new(11, [-2, -1, 1]));
    // A `LINK` record's field.
    assert_eq!(copy("2655"), SymmetryCopy::new(1, [1, 0, 0]));
    assert_eq!(copy(" 12564"), SymmetryCopy::new(11, [0, 1, -1]));
    assert_eq!(copy("3_(15,5,-1)"), SymmetryCopy::new(2, [10, 0, -6]));
    assert_eq!(SymmetryCopy::new(1, [1, 0, -1]).to_string(), "2_654");
    assert_eq!(SymmetryCopy::new(2, [10, 0, -6]).to_string(), "3_(15,5,-1)");
    assert_eq!(copy("2_654").operation(), 1);
    assert_eq!(copy("2_654").translation(), [1, 0, -1]);
    for text in [
        "", "555", "0_555", "2_55", "2_5555", "x_555", "2_5a5", "2-555",
    ] {
        let error = text.parse::<SymmetryCopy>().unwrap_err();
        assert_eq!(error.kind(), &GeometryErrorKind::InvalidCopy, "{text:?}");
        assert_eq!(
            error.to_string(),
            format!("{text:?} is not a symmetry copy such as \"2_655\"."),
        );
    }
}

#[test]
fn an_image_is_the_operation_then_the_cells() {
    let crystal = crystal_of([10.0, 20.0, 30.0], [90.0; 3], "P 21 21 21");
    let image = |copy: &str, point: [f64; 3]| {
        let image = crystal
            .image(
                copy.parse().unwrap(),
                (Point3::new(point[0], point[1], point[2]))
                    .scaled(Length::from_angstrom(1.0).as_nm()),
            )
            .unwrap()
            .scaled(Length::from_nm(1.0).as_angstrom());
        [image.x, image.y, image.z].map(|value| (value * 1e9).round() / 1e9)
    };
    assert_eq!(image("1_555", [1.0, 2.0, 3.0]), [1.0, 2.0, 3.0]);
    // -x+1/2,-y,z+1/2
    assert_eq!(image("2_555", [1.0, 2.0, 3.0]), [4.0, -2.0, 18.0]);
    assert_eq!(image("2_655", [1.0, 2.0, 3.0]), [14.0, -2.0, 18.0]);
    assert_eq!(image("1_546", [1.0, 2.0, 3.0]), [1.0, -18.0, 33.0]);
    let error = crystal
        .image(
            "5_555".parse().unwrap(),
            Point3::origin().scaled(Length::from_angstrom(1.0).as_nm()),
        )
        .unwrap_err();
    assert_eq!(
        error.kind(),
        &GeometryErrorKind::UnknownOperation {
            operation: 5,
            operations: 4
        }
    );
    // An oblique cell: the operation acts on fractional coordinates.
    let monoclinic = crystal_of_monoclinic();
    let point = (Point3::new(3.0, 4.0, 5.0)).scaled(Length::from_angstrom(1.0).as_nm());
    let moved = monoclinic.image("2_555".parse().unwrap(), point).unwrap();
    let back = monoclinic.image("2_545".parse().unwrap(), moved).unwrap();
    let (point, back) = (
        point.scaled(Length::from_nm(1.0).as_angstrom()),
        back.scaled(Length::from_nm(1.0).as_angstrom()),
    );
    assert!((point - back).norm() < 1e-9);
}

fn crystal_of_monoclinic() -> Crystal {
    crystal_of([30.0, 40.0, 50.0], [90.0, 105.0, 90.0], "P 1 21 1")
}

#[test]
fn a_crystal_needs_a_cell_its_group_keeps() {
    let group = |name: &str| SpaceGroup::from_name(name).unwrap();
    // A fourfold axis, the third operation of P 41, needs a = b.
    let error = Crystal::new(cell([10.0, 12.0, 30.0], [90.0; 3]), group("P 41")).unwrap_err();
    assert_eq!(
        error.kind(),
        &GeometryErrorKind::CellContradictsSpaceGroup { operation: 3 }
    );
    assert_eq!(
        error.to_string(),
        "Symmetry operation 3 does not keep the lengths and angles of the cell."
    );
    // The lengths of an entry are rounded to three decimals.
    Crystal::new(cell([57.127, 57.128, 150.0], [90.0; 3]), group("P 41")).unwrap();
    assert!(Crystal::new(cell([10.0, 10.0, 30.0], [90.0, 90.0, 120.0]), group("P 41")).is_err());
    Crystal::new(cell([10.0, 10.0, 30.0], [90.0, 90.0, 120.0]), group("H 3")).unwrap();
    assert!(Crystal::new(cell([10.0, 10.0, 30.0], [90.0, 90.0, 120.0]), group("R 3")).is_err());
    Crystal::new(cell([10.0, 10.0, 10.0], [75.0; 3]), group("R 3")).unwrap();
    // Every cell keeps P 1 and P -1.
    Crystal::new(cell([10.0, 12.0, 14.0], [80.0, 95.0, 100.0]), group("P -1")).unwrap();
    let slab = PeriodicCell::new(
        cell([10.0, 12.0, 14.0], [90.0; 3]).vectors(),
        [true, true, false],
    )
    .unwrap();
    let error = Crystal::new(slab, group("P 1")).unwrap_err();
    assert_eq!(error.kind(), &GeometryErrorKind::InvalidCell);
    assert!(error.source().is_none());
    assert_eq!(error.to_string(), "The cell is not that of a crystal.");
}

/// Two waters and a sodium ion in an oblique cell.
fn small_model() -> Structure {
    read_structure(
        &[
            hetatm(1, " O", "HOH", 1, [1.0, 2.0, 1.5]),
            hetatm(2, " O", "HOH", 2, [9.0, 11.5, 3.0]),
            hetatm(3, "NA", " NA", 3, [5.0, 6.0, 9.5]),
        ]
        .concat(),
    )
}

/// Every image within `distance` Å of the model, found copy by copy.
fn direct_search(
    structure: &Structure,
    crystal: &Crystal,
    distance: f64,
) -> Vec<(SymmetryCopy, usize, Point3)> {
    let points = angstroms(structure);
    let mut found = Vec::new();
    for operation in 0..crystal.space_group().operations().len() {
        for a in -3..=3 {
            for b in -3..=3 {
                for c in -3..=3 {
                    let copy = SymmetryCopy::new(operation, [a, b, c]);
                    if copy == SymmetryCopy::new(0, [0; 3]) {
                        continue;
                    }
                    for (atom, &point) in points.iter().enumerate() {
                        let image = crystal
                            .image(copy, point.scaled(Length::from_angstrom(1.0).as_nm()))
                            .unwrap()
                            .scaled(Length::from_nm(1.0).as_angstrom());
                        if points.iter().any(|near| (*near - image).norm() <= distance) {
                            found.push((copy, atom, image));
                        }
                    }
                }
            }
        }
    }
    found
}

fn found(mates: &SymmetryMates) -> Vec<(SymmetryCopy, usize, Point3)> {
    mates
        .mates()
        .map(|mate| {
            (
                mate.copy,
                mate.atom.index(),
                mate.position.scaled(Length::from_nm(1.0).as_angstrom()),
            )
        })
        .collect()
}

#[test]
fn mates_are_the_images_a_direct_search_finds() {
    let structure = small_model();
    for (lengths, angles, group) in [
        ([12.0, 13.0, 14.0], [90.0, 105.0, 90.0], "P 1 21 1"),
        ([12.0, 13.0, 14.0], [90.0, 105.0, 90.0], "C 1 2 1"),
        ([12.0, 13.0, 14.0], [90.0; 3], "P 21 21 21"),
        ([12.0, 13.0, 14.0], [80.0, 95.0, 100.0], "P 1"),
        ([13.0, 13.0, 14.0], [90.0, 90.0, 120.0], "P 61 2 2"),
        ([13.0, 13.0, 13.0], [90.0; 3], "I 2 3"),
        ([13.0, 13.0, 13.0], [75.0; 3], "R 3"),
    ] {
        let crystal = crystal_of(lengths, angles, group);
        for distance in [3.0, 6.0, 12.5] {
            let mates =
                symmetry_mates(&structure, &crystal, Length::from_angstrom(distance)).unwrap();
            let expected = direct_search(&structure, &crystal, distance);
            let found = found(&mates);
            assert_eq!(found.len(), expected.len(), "{group} at {distance} Å");
            for (found, expected) in found.iter().zip(&expected) {
                assert_eq!((found.0, found.1), (expected.0, expected.1), "{group}");
                assert!((found.2 - expected.2).norm() < 1e-9, "{group}");
            }
            // By copy, operation first and then the cells, then by atom.
            let order = found
                .iter()
                .map(|(copy, atom, _)| (copy.operation(), copy.translation(), *atom))
                .collect::<Vec<_>>();
            assert!(order.windows(2).all(|pair| pair[0] < pair[1]), "{group}");
            assert_eq!(mates.atom_count(), found.len());
            assert_eq!(mates.atoms().len(), found.len());
            assert_eq!(mates.positions().len(), found.len());
            let copies = mates
                .atom_copies()
                .iter()
                .map(|&copy| mates.copies()[copy])
                .collect::<Vec<_>>();
            assert_eq!(copies, found.iter().map(|mate| mate.0).collect::<Vec<_>>());
            assert!(mates.special_positions().is_empty(), "{group}");
        }
    }
}

#[test]
fn an_atom_on_a_symmetry_axis_is_not_its_own_mate() {
    // The twofold axis of C 1 2 1 runs along b through the origin; the ion
    // sits 0.1 Å off it, as refinement leaves it.
    let structure = read_structure(
        &[
            hetatm(1, " O", "HOH", 1, [2.0, 3.0, 1.0]),
            hetatm(2, "NA", " NA", 2, [0.1, 5.0, 0.0]),
        ]
        .concat(),
    );
    let crystal = crystal_of([30.0, 31.0, 32.0], [90.0, 100.0, 90.0], "C 1 2 1");
    let mates = symmetry_mates(&structure, &crystal, Length::from_angstrom(5.0)).unwrap();
    let special = mates
        .special_positions()
        .iter()
        .map(|special| (special.atom.index(), special.copy.to_string()))
        .collect::<Vec<_>>();
    assert_eq!(special, [(1, "2_555".to_owned())]);
    // The water's copy across the axis is a mate; the ion's is the ion.
    let listed = found(&mates)
        .into_iter()
        .map(|(copy, atom, _)| (copy.to_string(), atom))
        .collect::<Vec<_>>();
    assert_eq!(listed, [("2_555".to_owned(), 0)]);

    // In P 2 2 2 the ion at the origin is on three axes: its copies under
    // them are the ion, and a farther copy comes back once, not four times.
    let ion = read_structure(&hetatm(1, "NA", " NA", 1, [0.05, 0.05, 0.0]));
    let orthorhombic = crystal_of([4.0, 30.0, 30.0], [90.0; 3], "P 2 2 2");
    let mates = symmetry_mates(&ion, &orthorhombic, Length::from_angstrom(4.5)).unwrap();
    assert_eq!(mates.special_positions().len(), 3);
    let copies = found(&mates)
        .into_iter()
        .map(|(copy, _, _)| copy.to_string())
        .collect::<Vec<_>>();
    assert_eq!(copies, ["1_455", "1_655"]);
}

#[test]
fn the_search_does_not_depend_on_the_threads() {
    // A model that a hundred copies reach.
    let mut records = String::new();
    let mut serial = 0_u32;
    for x in 0..20_u32 {
        for y in 0..20_u32 {
            for z in 0..15_u32 {
                serial += 1;
                let jitter = f64::from((serial * 7919) % 97) / 97.0;
                records.push_str(&hetatm(
                    serial as usize,
                    " O",
                    "HOH",
                    (serial % 9_999) as i32,
                    [
                        f64::from(x) * 3.1 + jitter,
                        f64::from(y) * 3.1 - jitter,
                        f64::from(z) * 3.1 + 0.5 * jitter,
                    ],
                ));
            }
        }
    }
    let structure = read_structure(&records);
    assert_eq!(structure.atom_count(), 6000);
    let crystal = crystal_of([64.0, 64.0, 49.0], [90.0, 90.0, 120.0], "P 61 2 2");
    let distance = Length::from_angstrom(8.0);
    let single = symmetry_mates(&structure, &crystal, distance).unwrap();
    assert!(single.atom_count() > 1000);
    for threads in [1, 2, 12] {
        let executor = ScopedThreads::new(NonZeroUsize::new(threads).unwrap());
        let threaded = symmetry_mates_with(
            &structure,
            &crystal,
            distance,
            Run::new().with_executor(&executor),
        )
        .unwrap();
        assert_eq!(threaded.copies(), single.copies(), "{threads} threads");
        assert_eq!(threaded.atoms(), single.atoms(), "{threads} threads");
        assert_eq!(
            threaded.atom_copies(),
            single.atom_copies(),
            "{threads} threads"
        );
        assert_eq!(
            threaded.positions(),
            single.positions(),
            "{threads} threads"
        );
        assert_eq!(
            threaded.special_positions(),
            single.special_positions(),
            "{threads} threads"
        );
    }
}

#[test]
fn a_search_needs_a_positive_distance() {
    let structure = small_model();
    let crystal = crystal_of_monoclinic();
    for distance in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let error =
            symmetry_mates(&structure, &crystal, Length::from_angstrom(distance)).unwrap_err();
        assert_eq!(error.kind(), &GeometryErrorKind::InvalidCutoff);
        assert_eq!(error.to_string(), "The distance is not a positive length.");
    }
}

/// Two waters with hydrogens. Water 2 donates to the copy of water 1 under
/// the screw axis of P 1 21 1, 2.8 Å away; within the model they are 13 Å
/// apart.
fn waters() -> (Structure, Crystal) {
    let structure = read_structure(
        &[
            hetatm(1, " O", "HOH", 1, [1.0, 5.0, 1.0]),
            hetatm(2, " H1", "HOH", 1, [1.96, 5.0, 1.0]),
            hetatm(3, " H2", "HOH", 1, [0.76, 5.0, 1.929]),
            hetatm(4, " O", "HOH", 2, [-1.0, 17.8, -1.0]),
            hetatm(5, " H1", "HOH", 2, [-1.0, 16.84, -1.0]),
            hetatm(6, " H2", "HOH", 2, [-0.071, 18.04, -1.0]),
        ]
        .concat(),
    );
    (
        structure,
        crystal_of([20.0, 20.0, 20.0], [90.0; 3], "P 1 21 1"),
    )
}

#[test]
fn the_environment_is_the_model_then_the_residues_of_its_mates() {
    let (structure, crystal) = waters();
    assert_eq!(structure.atom_count(), 6);
    let mates = symmetry_mates(&structure, &crystal, Length::from_angstrom(3.0)).unwrap();
    // Water 1 under 2_555 lies near water 2, and water 2 under 2_545 near
    // water 1, but for its second hydrogen, 3.2 Å away.
    let listed = mates
        .mates()
        .map(|mate| (mate.copy.to_string(), mate.atom.index()))
        .collect::<Vec<_>>();
    assert_eq!(
        listed,
        [
            ("2_545".to_owned(), 3),
            ("2_545".to_owned(), 4),
            ("2_555".to_owned(), 0),
            ("2_555".to_owned(), 1),
            ("2_555".to_owned(), 2),
        ]
    );
    let environment = mates.to_structure(&structure, MateScope::Residues).unwrap();
    // Whole residues: both waters come with their hydrogens.
    let built = environment.structure();
    assert_eq!(built.atom_count(), 12);
    assert_eq!(
        environment
            .copies()
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>(),
        ["2_545", "2_555"]
    );
    assert_eq!(
        environment
            .sources()
            .iter()
            .map(|atom| atom.index())
            .collect::<Vec<_>>(),
        [0, 1, 2, 3, 4, 5, 3, 4, 5, 0, 1, 2]
    );
    assert_eq!(
        environment.atom_copies(),
        [
            None,
            None,
            None,
            None,
            None,
            None,
            Some(0),
            Some(0),
            Some(0),
            Some(1),
            Some(1),
            Some(1)
        ]
    );
    assert_eq!(environment.model().len(), 6);
    assert_eq!(environment.environment().len(), 6);
    // The model keeps its atoms' places; each copied atom is its source's
    // image.
    let (source, placed) = (angstroms(&structure), angstroms(built));
    assert_eq!(&placed[..6], &source[..]);
    for (atom, &copy) in environment.atom_copies().iter().enumerate().skip(6) {
        let copy = environment.copies()[copy.unwrap()];
        let image = crystal
            .image(
                copy,
                (source[environment.sources()[atom].index()])
                    .scaled(Length::from_angstrom(1.0).as_nm()),
            )
            .unwrap()
            .scaled(Length::from_nm(1.0).as_angstrom());
        assert!((placed[atom] - image).norm() < 1e-9, "atom {atom}");
    }
    // A copy's chains carry its name.
    let chains = built
        .topology()
        .chains()
        .map(|chain| chain.label_id().to_owned())
        .collect::<Vec<_>>();
    assert!(
        chains.iter().any(|chain| chain.ends_with("-2_545")),
        "{chains:?}"
    );
    assert!(
        chains.iter().any(|chain| chain.ends_with("-2_555")),
        "{chains:?}"
    );
    // Elements, bonds and residues come with the copies.
    let elements = built
        .topology()
        .atoms()
        .map(|(_, atom)| atom.element().symbol().to_owned())
        .collect::<Vec<_>>();
    assert_eq!(
        elements,
        ["O", "H", "H", "O", "H", "H", "O", "H", "H", "O", "H", "H"]
    );
    assert_eq!(built.topology().bond_count(), 8);
    assert!(built.cell().is_none());
}

#[test]
fn a_hydrogen_bond_is_found_across_a_crystal_contact() {
    let (structure, crystal) = waters();
    // Within the model the waters do not meet.
    let topology = structure.shared_topology();
    let features = InteractionFeatures::new(Arc::clone(&topology), None).unwrap();
    let all = kekule::topology::AtomSelection::all(Arc::clone(&topology));
    let within = find_interactions_within(
        &features,
        &structure,
        &all,
        &all,
        &InteractionCriteria::default(),
    )
    .unwrap();
    assert!(within.interactions().is_empty());

    let mates = symmetry_mates(&structure, &crystal, Length::from_angstrom(6.0)).unwrap();
    let environment = mates.to_structure(&structure, MateScope::Residues).unwrap();
    let built = environment.structure();
    let features = InteractionFeatures::new(built.shared_topology(), None).unwrap();
    let across = find_interactions_within(
        &features,
        built,
        &environment.model(),
        &environment.environment(),
        &InteractionCriteria::default(),
    )
    .unwrap();
    let bonds = across
        .interactions()
        .iter()
        .filter(|interaction| interaction.kind == InteractionKind::HydrogenBond)
        .map(|interaction| {
            let source = |end: &kekule::interactions::InteractionEnd| {
                end.atoms
                    .iter()
                    .map(|atom| {
                        let copy = environment.atom_copies()[atom.index()]
                            .map_or("1_555".to_owned(), |copy| {
                                environment.copies()[copy].to_string()
                            });
                        (environment.sources()[atom.index()].index(), copy)
                    })
                    .collect::<Vec<_>>()
            };
            (source(&interaction.first), source(&interaction.second))
        })
        .collect::<Vec<_>>();
    // Water 2 donates to water 1 of copy 2_555, and water 1 accepts from
    // water 2 of copy 2_545: the same bond seen from its two ends.
    assert_eq!(bonds.len(), 2, "{bonds:?}");
    assert!(
        bonds.contains(&(vec![(3, "1_555".to_owned())], vec![(0, "2_555".to_owned())]))
            || bonds.contains(&(vec![(0, "2_555".to_owned())], vec![(3, "1_555".to_owned())])),
        "{bonds:?}"
    );
}

#[test]
fn an_environment_takes_whole_molecules_and_refuses_mirror_images() {
    let (structure, crystal) = waters();
    let mates = symmetry_mates(&structure, &crystal, Length::from_angstrom(3.0)).unwrap();
    let molecules = mates
        .to_structure(&structure, MateScope::Molecules)
        .unwrap();
    assert_eq!(molecules.structure().atom_count(), 12);
    // Another structure cannot take these mates.
    let other = small_model();
    assert!(matches!(
        mates
            .to_structure(&other, MateScope::Residues)
            .unwrap_err()
            .kind(),
        GeometryErrorKind::TopologyMismatch(_)
    ));
    // The inversion of P -1 would turn every stereocentre of a copy.
    let centred = Crystal::new(
        cell([20.0, 20.0, 20.0], [90.0; 3]),
        SpaceGroup::from_name("P -1").unwrap(),
    )
    .unwrap();
    let mates = symmetry_mates(&structure, &centred, Length::from_angstrom(6.0)).unwrap();
    assert!(mates.atom_count() > 0);
    let error = mates
        .to_structure(&structure, MateScope::Residues)
        .unwrap_err();
    assert_eq!(
        error.kind(),
        &GeometryErrorKind::ImproperCopy { operation: 2 }
    );
    // The positions and identities of such mates are there all the same.
    assert!(mates.mates().all(|mate| mate.copy.operation() == 1));
}
