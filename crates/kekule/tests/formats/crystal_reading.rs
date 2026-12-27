//! The crystal a PDB or mmCIF entry states: cell, space group, operations,
//! fractionalization, and links to symmetry mates.

use kekule::crystal::{symmetry_mates, Crystal};
use kekule::diagnostics::{Issue, Severity};
use kekule::macromolecular::{StructureInterpretOptions, StructureInterpretation};
use kekule::math::Point3;
use kekule::units::{Quantity, ANGSTROM};

fn cryst1(lengths: [f64; 3], angles: [f64; 3], group: &str) -> String {
    let ([a, b, c], [alpha, beta, gamma]) = (lengths, angles);
    format!(
        "CRYST1{a:>9.3}{b:>9.3}{c:>9.3}{alpha:>7.2}{beta:>7.2}{gamma:>7.2} {group:<11}{:>4}\n",
        4
    )
}

/// One `HETATM` record; `name` is the atom name as columns 13-16 hold it.
fn hetatm(serial: usize, name: &str, residue: &str, number: i32, [x, y, z]: [f64; 3]) -> String {
    let element = name.trim();
    format!(
        "HETATM{serial:>5} {name:<4} {residue:>3} A{number:>4}    {x:>8.3}{y:>8.3}{z:>8.3}  1.00 10.00          {element:>2}\n"
    )
}

/// A water and a zinc ion.
fn atoms() -> String {
    [
        hetatm(1, " O", "HOH", 1, [1.0, 2.0, 3.0]),
        hetatm(2, "ZN", " ZN", 2, [8.5, 2.5, 13.0]),
    ]
    .concat()
}

/// A `LINK` record between the water's oxygen and the zinc ion.
fn link(symmetry: [&str; 2], distance: f64) -> String {
    let [first, second] = symmetry;
    format!(
        "LINK         O   HOH A   1                ZN    ZN A   2  {first:>6} {second:>6} {distance:>5.2}\n"
    )
}

fn interpret(entry: &str) -> StructureInterpretation {
    kekule::pdb::parse_str(&format!("{entry}END\n"), Default::default())
        .unwrap()
        .interpret(StructureInterpretOptions::default())
        .unwrap()
}

/// Whether the issue is about the crystal: its space group, operations,
/// cell, fractionalization, non-crystallographic copies, or a link to a
/// symmetry mate.
fn is_crystal_issue(issue: &Issue) -> bool {
    [
        "Space group ",
        "symmetry operations",
        "Symmetry operation ",
        "The cell lengths and angles",
        "fractionalization",
        "non-crystallographic operators",
        "Symmetry copies ",
    ]
    .iter()
    .any(|needle| issue.message().contains(needle))
}

/// The messages of the crystal's issues, in order. Each is a note but a
/// link to a symmetry mate, which is a warning.
fn crystal_issues(interpretation: &StructureInterpretation) -> Vec<String> {
    let issues = (interpretation.report().issues().iter())
        .filter(|issue| is_crystal_issue(issue))
        .collect::<Vec<_>>();
    for issue in &issues {
        let link = issue.message().starts_with("Symmetry copies ");
        let severity = if link {
            Severity::Warning
        } else {
            Severity::Note
        };
        assert_eq!(issue.severity(), severity, "{}", issue.message());
    }
    issues
        .into_iter()
        .map(|issue| issue.message().to_owned())
        .collect()
}

/// Whether the report says why the stated cell is not the structure's
/// periodic cell, which it no longer does.
fn reports_cell_omission(interpretation: &StructureInterpretation) -> bool {
    crate::support::has_issue(
        interpretation.report().issues(),
        "is not the structure's periodic cell",
    )
}

/// The message of a link to a symmetry mate; `connection` names the record
/// as `connection "metalc1" of type "metalc"`, and `issue` gives its line.
fn symmetry_link_message(
    issue: &Issue,
    connection: &str,
    [left, right]: [&str; 2],
    distance: f64,
) -> String {
    let line = (issue.location())
        .map(|location| format!(" at line {}", location.line()))
        .unwrap_or_default();
    format!(
        "Symmetry copies {left} and {right} meet in {connection}{line}, {distance:.2} Å apart. \
         It is not a bond."
    )
}

fn space_group_unknown(name: &str) -> String {
    format!("Space group {name:?} is not known. The crystal's symmetry is not read.")
}

fn operations_differ_from_name(name: &str) -> String {
    format!(
        "The listed symmetry operations are not those of space group {name:?}. The operations \
         are used."
    )
}

const FRACTIONALIZATION_STATED: &str =
    "The stated fractionalization places the cell another way than the standard one. It is used.";

const NCS_COPIES_ABSENT: &str =
    "2 non-crystallographic operators make copies that are not given. Symmetry mates lack them.";

fn operations(crystal: &Crystal) -> Vec<String> {
    crystal
        .space_group()
        .operations()
        .iter()
        .map(ToString::to_string)
        .collect()
}

const ORTHORHOMBIC: ([f64; 3], [f64; 3]) = ([10.0, 20.0, 30.0], [90.0; 3]);

#[test]
fn an_entry_states_its_crystal() {
    let (lengths, angles) = ORTHORHOMBIC;
    let interpretation = interpret(&[cryst1(lengths, angles, "P 21 21 21"), atoms()].concat());
    let provenance = interpretation.provenance();
    let crystal = provenance.crystal().expect("a crystal");
    assert_eq!(crystal.space_group().number(), Some(19));
    assert_eq!(crystal.space_group().name(), Some("P 21 21 21"));
    assert_eq!(
        operations(crystal),
        [
            "x,y,z",
            "-x+1/2,-y,z+1/2",
            "-x,y+1/2,-z+1/2",
            "x+1/2,-y+1/2,-z"
        ]
    );
    let vectors = crystal.cell().vectors().value_in(ANGSTROM).unwrap();
    assert!((vectors[0].x - 10.0).abs() < 1e-12 && (vectors[2].z - 30.0).abs() < 1e-12);
    assert!(crystal.cell().is_at_coordinate_origin());
    assert!(crystal_issues(&interpretation).is_empty());
    // The model is an asymmetric unit, so the structure itself has no
    // periodic cell; the provenance names the space group that says why.
    assert!(interpretation.structure().cell().is_none());
    assert_eq!(provenance.space_group(), Some("P 21 21 21"));
    assert!(!reports_cell_omission(&interpretation));
    // The crystal finds the model's neighbours.
    let mates = symmetry_mates(
        interpretation.structure(),
        crystal,
        Quantity::new(9.0, ANGSTROM),
    )
    .unwrap();
    assert!(mates.atom_count() > 0);

    // In P 1 the model is the cell: the structure has it, and so has the
    // crystal.
    let interpretation = interpret(&[cryst1(lengths, angles, "P 1"), atoms()].concat());
    assert!(interpretation.structure().cell().is_some());
    let crystal = interpretation.provenance().crystal().expect("a crystal");
    assert_eq!(operations(crystal), ["x,y,z"]);
    assert_eq!(interpretation.provenance().space_group(), None);

    // The 1 Å cube of NMR and EM entries is no crystal, nor is no cell.
    for entry in [
        [cryst1([1.0; 3], [90.0; 3], "P 1"), atoms()].concat(),
        atoms(),
    ] {
        let interpretation = interpret(&entry);
        assert!(interpretation.provenance().crystal().is_none());
        assert!(crystal_issues(&interpretation).is_empty());
    }
}

#[test]
fn a_name_that_cannot_be_read_is_reported() {
    let (lengths, angles) = ORTHORHOMBIC;
    let interpretation = interpret(&[cryst1(lengths, angles, "P 5 5 5"), atoms()].concat());
    assert!(interpretation.provenance().crystal().is_none());
    assert_eq!(
        crystal_issues(&interpretation),
        [space_group_unknown("P 5 5 5")]
    );
    // A fourfold axis, the third operation of P 41, in a cell with a ≠ b.
    let interpretation = interpret(&[cryst1(lengths, angles, "P 41"), atoms()].concat());
    assert!(interpretation.provenance().crystal().is_none());
    assert_eq!(
        crystal_issues(&interpretation),
        [
            "Symmetry operation 3 does not keep the lengths and angles of the cell. The crystal's \
          symmetry is not read."
        ]
    );
}

#[test]
fn a_rhombohedral_group_takes_the_axes_of_its_cell() {
    let hexagonal = ([40.0, 40.0, 90.0], [90.0, 90.0, 120.0]);
    let rhombohedral = ([30.0, 30.0, 30.0], [80.0; 3]);
    let read = |(lengths, angles): ([f64; 3], [f64; 3]), group: &str| {
        let interpretation = interpret(&[cryst1(lengths, angles, group), atoms()].concat());
        let crystal = interpretation.provenance().crystal().expect("a crystal");
        (
            crystal.space_group().name().unwrap().to_owned(),
            crystal_issues(&interpretation),
        )
    };
    assert_eq!(read(hexagonal, "H 3"), ("R 3 :H".to_owned(), vec![]));
    assert_eq!(read(rhombohedral, "R 3"), ("R 3 :R".to_owned(), vec![]));
    // Some entries write `R 3` for the hexagonal setting.
    assert_eq!(
        read(hexagonal, "R 3"),
        (
            "R 3 :H".to_owned(),
            vec!["Space group \"R 3\" is read on hexagonal axes, which the cell has.".to_owned()]
        )
    );
    assert_eq!(read(hexagonal, "R 3 2").0, "R 3 2 :H");
}

fn remark_290(operations: &[&str]) -> String {
    operations
        .iter()
        .enumerate()
        .map(|(index, operation)| format!("REMARK 290    {:>4}555   {operation}\n", index + 1))
        .collect()
}

#[test]
fn listed_operations_outrank_the_name() {
    let (lengths, angles) = ORTHORHOMBIC;
    // The operations of the named group, in another order: used, and their
    // order numbers the copies.
    let reordered = [
        "X,Y,Z",
        "X+1/2,-Y+1/2,-Z",
        "-X,Y+1/2,-Z+1/2",
        "-X+1/2,-Y,Z+1/2",
    ];
    let interpretation = interpret(
        &[
            remark_290(&reordered),
            cryst1(lengths, angles, "P 21 21 21"),
            atoms(),
        ]
        .concat(),
    );
    let crystal = interpretation.provenance().crystal().expect("a crystal");
    assert_eq!(
        operations(crystal),
        [
            "x,y,z",
            "x+1/2,-y+1/2,-z",
            "-x,y+1/2,-z+1/2",
            "-x+1/2,-y,z+1/2"
        ]
    );
    assert_eq!(crystal.space_group().number(), Some(19));
    assert!(crystal_issues(&interpretation).is_empty());

    // The operations of another group than the named one: used, and
    // reported.
    let interpretation = interpret(
        &[
            remark_290(&["X,Y,Z", "-X,Y+1/2,-Z"]),
            cryst1(lengths, angles, "P 21 21 21"),
            atoms(),
        ]
        .concat(),
    );
    let crystal = interpretation.provenance().crystal().expect("a crystal");
    assert_eq!(crystal.space_group().name(), Some("P 1 21 1"));
    assert_eq!(
        crystal_issues(&interpretation),
        [operations_differ_from_name("P 21 21 21")]
    );

    // Operations that are no group: the name is used.
    let interpretation = interpret(
        &[
            remark_290(&["X,Y,Z", "-X,Y+1/2,-Z", "-X,-Y,Z"]),
            cryst1(lengths, angles, "P 21 21 21"),
            atoms(),
        ]
        .concat(),
    );
    let crystal = interpretation.provenance().crystal().expect("a crystal");
    assert_eq!(crystal.space_group().number(), Some(19));
    assert_eq!(
        crystal_issues(&interpretation),
        ["The 3 listed symmetry operations are not those of a space group. The space-group name \
          is used."]
    );

    // Operations alone state the group of a name that cannot be read.
    let interpretation = interpret(
        &[
            remark_290(&["X,Y,Z", "-X,Y+1/2,-Z"]),
            cryst1(lengths, angles, "P 5"),
            atoms(),
        ]
        .concat(),
    );
    let crystal = interpretation.provenance().crystal().expect("a crystal");
    assert_eq!(crystal.space_group().name(), Some("P 1 21 1"));
    assert!(crystal_issues(&interpretation).is_empty());
}

fn scale(rows: [[f64; 4]; 3]) -> String {
    rows.iter()
        .enumerate()
        .map(|(index, [a, b, c, u])| {
            format!(
                "SCALE{}    {a:>10.6}{b:>10.6}{c:>10.6}     {u:>10.5}\n",
                index + 1
            )
        })
        .collect()
}

#[test]
fn a_stated_fractionalization_places_the_cell() {
    let (lengths, angles) = ORTHORHOMBIC;
    let entry = |rows| [cryst1(lengths, angles, "P 21 21 21"), scale(rows), atoms()].concat();
    // The standard fractionalization of the cell.
    let standard = [
        [0.1, 0.0, 0.0, 0.0],
        [0.0, 0.05, 0.0, 0.0],
        [0.0, 0.0, 0.033333, 0.0],
    ];
    let interpretation = interpret(&entry(standard));
    assert!(crystal_issues(&interpretation).is_empty());
    let unshifted = interpretation.provenance().crystal().unwrap().clone();
    assert!(unshifted.cell().is_at_coordinate_origin());

    // The same cell with its origin a quarter of a along x: fractional
    // x = X/10 + 1/4.
    let mut shifted = standard;
    shifted[0][3] = 0.25;
    let interpretation = interpret(&entry(shifted));
    assert_eq!(crystal_issues(&interpretation), [FRACTIONALIZATION_STATED]);
    let crystal = interpretation.provenance().crystal().unwrap();
    let origin = crystal.cell().origin().value_in(ANGSTROM).unwrap();
    assert!(
        (origin - Point3::new(-2.5, 0.0, 0.0)).norm() < 1e-9,
        "{origin:?}"
    );
    // -x+1/2,-y,z+1/2 about the shifted origin: X goes to -X instead of
    // 5 - X.
    let point = Quantity::new(Point3::new(1.0, 2.0, 3.0), ANGSTROM);
    let image = |crystal: &Crystal| {
        let image = crystal
            .image("2_555".parse().unwrap(), point)
            .unwrap()
            .value_in(ANGSTROM)
            .unwrap();
        [image.x, image.y, image.z].map(|value| (value * 1e6).round() / 1e6)
    };
    assert_eq!(image(&unshifted), [4.0, -2.0, 18.0]);
    assert_eq!(image(crystal), [-1.0, -2.0, 18.0]);

    // A matrix written from other digits than the cell's is the standard
    // one: the stated lengths are the cell.
    let mut rounded = standard;
    rounded[0][0] = 0.100_02;
    rounded[1][1] = 0.049_99;
    let interpretation = interpret(&entry(rounded));
    assert!(crystal_issues(&interpretation).is_empty());
    assert_eq!(interpretation.provenance().crystal().unwrap(), &unshifted);

    // A matrix that turns the cell a quarter about z: a lies along y.
    let turned = [
        [0.0, 0.1, 0.0, 0.0],
        [-0.05, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.033333, 0.0],
    ];
    let interpretation = interpret(&entry(turned));
    assert_eq!(crystal_issues(&interpretation), [FRACTIONALIZATION_STATED]);
    let vectors = interpretation
        .provenance()
        .crystal()
        .unwrap()
        .cell()
        .vectors()
        .value_in(ANGSTROM)
        .unwrap();
    assert!((vectors[0] - kekule::math::Vector3::new(0.0, 10.0, 0.0)).norm() < 1e-9);
    assert!((vectors[1] - kekule::math::Vector3::new(-20.0, 0.0, 0.0)).norm() < 1e-9);
    assert!((vectors[2] - kekule::math::Vector3::new(0.0, 0.0, 30.0)).norm() < 1e-9);

    // A matrix of another cell is not used.
    let mut other = standard;
    other[0][0] = 0.08;
    let interpretation = interpret(&entry(other));
    assert_eq!(
        crystal_issues(&interpretation),
        ["The stated fractionalization is not one of the cell. The standard one is used."]
    );
    assert_eq!(interpretation.provenance().crystal().unwrap(), &unshifted);

    // Nor is a matrix of zeros, which some entries hold.
    let interpretation = interpret(&entry([[0.0; 4]; 3]));
    assert!(crystal_issues(&interpretation).is_empty());
}

fn mtrix(serial: usize, given: bool) -> String {
    let rows = [[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]];
    rows.iter()
        .enumerate()
        .map(|(index, [a, b, c])| {
            format!(
                "MTRIX{} {serial:>3}{a:>10.6}{b:>10.6}{c:>10.6}     {:>10.5}    {}\n",
                index + 1,
                0.0,
                if given { "1" } else { " " }
            )
        })
        .collect()
}

#[test]
fn copies_the_entry_leaves_to_ncs_operators_are_reported() {
    let (lengths, angles) = ORTHORHOMBIC;
    let entry =
        |records: String| [cryst1(lengths, angles, "P 21 21 21"), records, atoms()].concat();
    let interpretation = interpret(&entry(
        [mtrix(1, true), mtrix(2, false), mtrix(3, false)].concat(),
    ));
    assert_eq!(crystal_issues(&interpretation), [NCS_COPIES_ABSENT]);
    assert!(interpretation.provenance().crystal().is_some());
    let interpretation = interpret(&entry([mtrix(1, true), mtrix(2, true)].concat()));
    assert!(crystal_issues(&interpretation).is_empty());
}

#[test]
fn a_link_to_a_symmetry_mate_is_a_crystal_contact() {
    let (lengths, angles) = ORTHORHOMBIC;
    // The zinc of copy 2_555 is at (-3.5, -2.5, 28) and, a cell back along
    // c, at (-3.5, -2.5, -2): 2.5 Å... from the water at (1, 2, 3) it is
    // the copy 2_654 at (6.5, -2.5, -2) that the record names.
    let entry = [
        cryst1(lengths, angles, "P 21 21 21"),
        atoms(),
        link(["1555", "2654"], 8.69),
    ]
    .concat();
    let interpretation = interpret(&entry);
    // -x+1/2,-y,z+1/2 and a cell along a, a cell back along c.
    let zinc = Point3::new(-8.5 + 5.0 + 10.0, -2.5, 13.0 + 15.0 - 30.0);
    let expected = (zinc - Point3::new(1.0, 2.0, 3.0)).norm();
    assert_eq!(
        crystal_issues(&interpretation),
        [format!(
            "Symmetry copies 1_555 and 2_654 meet in a connection of type \"LINK\" at line 4, \
             {expected:.2} Å apart. It is not a bond."
        )]
    );
    let issue =
        crate::support::issue_containing(interpretation.report().issues(), "Symmetry copies");
    assert_eq!(issue.location().map(|location| location.line()), Some(4));
    // The link is no bond and joins no molecules, and the provenance keeps
    // it with its atoms.
    assert_eq!(interpretation.report().applied_connections(), 0);
    assert_eq!(interpretation.structure().topology().bond_count(), 0);
    let links = interpretation.provenance().symmetry_links();
    assert_eq!(links.len(), 1);
    let topology = interpretation.structure().topology();
    let elements = links[0].atoms().map(|atom| {
        topology
            .atom(atom)
            .unwrap()
            .atom()
            .element()
            .symbol()
            .to_owned()
    });
    assert_eq!(elements, ["O", "Zn"]);
    assert_eq!(
        links[0].copies().map(|copy| copy.to_string()),
        ["1_555", "2_654"]
    );
    assert_eq!(links[0].connection_type(), "LINK");
    assert_eq!(links[0].connection_id(), None);
    assert_eq!(links[0].source_line(), Some(4));
    let crystal = interpretation.provenance().crystal().unwrap();
    let positions = interpretation.structure().positions();
    let placed = [0, 1].map(|partner| {
        let index = topology.atom_index(links[0].atoms()[partner]).unwrap();
        crystal
            .image(
                links[0].copies()[partner],
                Quantity::new(
                    positions.values().into_value()[index.index()],
                    kekule::units::NANOMETER,
                ),
            )
            .unwrap()
            .value_in(ANGSTROM)
            .unwrap()
    });
    assert!(((placed[0] - placed[1]).norm() - expected).abs() < 1e-9);

    // A record that names the same copy for both partners is a bond of
    // the model.
    let entry = [
        cryst1(lengths, angles, "P 21 21 21"),
        atoms(),
        link(["2555", "2555"], 2.2),
    ]
    .concat();
    let interpretation = interpret(&entry);
    assert!(crystal_issues(&interpretation).is_empty());
    assert_eq!(interpretation.report().applied_connections(), 1);
    assert!(interpretation.provenance().symmetry_links().is_empty());

    // A mate the crystal cannot place stays unresolved: an operation the
    // group lacks, and any mate without a crystal.
    for entry in [
        [
            cryst1(lengths, angles, "P 21 21 21"),
            atoms(),
            link(["1555", "7555"], 2.2),
        ]
        .concat(),
        [atoms(), link(["1555", "2655"], 2.2)].concat(),
    ] {
        let interpretation = interpret(&entry);
        assert!(interpretation.provenance().symmetry_links().is_empty());
        let issues = interpretation.report().issues();
        let unresolved = issues.iter().find(|issue| {
            let message = issue.message();
            message.starts_with("Partner 2 of a connection of type \"LINK\" at line ")
                && message.contains(" is not found. The partner is symmetry mate \"")
                && message.ends_with("\", which cannot be placed.")
        });
        let unresolved =
            unresolved.unwrap_or_else(|| panic!("{:#?}", crate::support::issue_messages(issues)));
        assert_eq!(unresolved.severity(), Severity::Note);
    }
}

const MMCIF: &str = r#"
data_demo
_cell.length_a 10.000
_cell.length_b 20.000
_cell.length_c 30.000
_cell.angle_alpha 90.00
_cell.angle_beta 90.00
_cell.angle_gamma 90.00
_symmetry.space_group_name_H-M 'P 21 21 21'
loop_
_entity.id
_entity.type
1 water
2 non-polymer
loop_
_struct_asym.id
_struct_asym.entity_id
W 1
Z 2
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.pdbx_PDB_model_num
HETATM 1 O O HOH W 1 . 1.0 2.0 3.0 1
HETATM 2 ZN ZN ZN Z 2 . 8.5 2.5 13.0 1
"#;

fn interpret_mmcif(text: &str) -> StructureInterpretation {
    kekule::mmcif::parse_str(text, Default::default())
        .unwrap()
        .interpret(StructureInterpretOptions::default())
        .unwrap()
}

#[test]
fn an_mmcif_block_states_its_crystal() {
    let interpretation = interpret_mmcif(MMCIF);
    let crystal = interpretation.provenance().crystal().expect("a crystal");
    assert_eq!(crystal.space_group().number(), Some(19));
    assert!(crystal_issues(&interpretation).is_empty());

    // Its own operations, numbered by their identifiers, outrank the name.
    let listed = r#"
loop_
_space_group_symop.id
_space_group_symop.operation_xyz
2 x+1/2,-y+1/2,-z
1 x,y,z
4 -x+1/2,-y,z+1/2
3 -x,y+1/2,-z+1/2
"#;
    let interpretation = interpret_mmcif(&format!("{MMCIF}{listed}"));
    let crystal = interpretation.provenance().crystal().expect("a crystal");
    assert_eq!(
        operations(crystal),
        [
            "x,y,z",
            "x+1/2,-y+1/2,-z",
            "-x,y+1/2,-z+1/2",
            "-x+1/2,-y,z+1/2"
        ]
    );
    assert!(crystal_issues(&interpretation).is_empty());
    let listed = r#"
loop_
_symmetry_equiv.id
_symmetry_equiv.pos_as_xyz
1 x,y,z
2 -x,y+1/2,-z
"#;
    let interpretation = interpret_mmcif(&format!("{MMCIF}{listed}"));
    assert_eq!(
        interpretation
            .provenance()
            .crystal()
            .unwrap()
            .space_group()
            .name(),
        Some("P 1 21 1")
    );
    assert_eq!(
        crystal_issues(&interpretation),
        [operations_differ_from_name("P 21 21 21")]
    );

    // Its fractionalization and the operators whose copies it leaves out.
    let stated = r#"
_atom_sites.fract_transf_matrix[1][1] 0.100000
_atom_sites.fract_transf_matrix[1][2] 0.000000
_atom_sites.fract_transf_matrix[1][3] 0.000000
_atom_sites.fract_transf_matrix[2][1] 0.000000
_atom_sites.fract_transf_matrix[2][2] 0.050000
_atom_sites.fract_transf_matrix[2][3] 0.000000
_atom_sites.fract_transf_matrix[3][1] 0.000000
_atom_sites.fract_transf_matrix[3][2] 0.000000
_atom_sites.fract_transf_matrix[3][3] 0.033333
_atom_sites.fract_transf_vector[1] 0.25000
_atom_sites.fract_transf_vector[2] 0.00000
_atom_sites.fract_transf_vector[3] 0.00000
loop_
_struct_ncs_oper.id
_struct_ncs_oper.code
1 given
2 generate
3 generate
"#;
    let interpretation = interpret_mmcif(&format!("{MMCIF}{stated}"));
    assert_eq!(
        crystal_issues(&interpretation),
        [FRACTIONALIZATION_STATED, NCS_COPIES_ABSENT]
    );
    let origin = interpretation
        .provenance()
        .crystal()
        .unwrap()
        .cell()
        .origin()
        .value_in(ANGSTROM)
        .unwrap();
    assert!((origin - Point3::new(-2.5, 0.0, 0.0)).norm() < 1e-9);
}

#[test]
fn an_mmcif_link_to_a_symmetry_mate_is_a_crystal_contact() {
    let connection = r#"
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr1_symmetry
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_atom_id
_struct_conn.ptnr2_symmetry
metalc1 metalc W HOH O 1_555 Z ZN ZN 2_654
"#;
    let interpretation = interpret_mmcif(&format!("{MMCIF}{connection}"));
    let links = symmetry_links(&interpretation);
    let [(id, copies, distance)] = links.as_slice() else {
        panic!("{links:?}");
    };
    assert_eq!(id, "metalc1");
    assert_eq!(copies, &["1_555", "2_654"]);
    let zinc = Point3::new(6.5, -2.5, -2.0);
    let expected = (zinc - Point3::new(1.0, 2.0, 3.0)).norm();
    assert!((distance - expected).abs() < 1e-9);
    let links = interpretation.provenance().symmetry_links();
    assert_eq!(links.len(), 1);
    assert_eq!(links[0].connection_id(), Some("metalc1"));
    assert_eq!(links[0].connection_type(), "metalc");
    // It is not recorded as coordination within the model.
    assert!(interpretation.provenance().coordination().is_empty());
}

/// `_struct_conn` rows between the water and the zinc, each with the copy
/// of either partner.
fn struct_conn(rows: &[(&str, [&str; 2])]) -> String {
    let mut text = "
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr1_symmetry
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_atom_id
_struct_conn.ptnr2_symmetry
"
    .to_owned();
    for (id, [water, zinc]) in rows {
        text.push_str(&format!("{id} metalc W HOH O {water} Z ZN ZN {zinc}\n"));
    }
    text
}

/// The links to symmetry mates of `_struct_conn` rows of type `metalc`, as
/// the provenance keeps them: the record, the copies, and the distance in Å
/// between the partners where the copies place them. Each is reported,
/// in order, by one issue that names the record, the copies, and the
/// distance.
fn symmetry_links(interpretation: &StructureInterpretation) -> Vec<(String, [String; 2], f64)> {
    let topology = interpretation.structure().topology();
    let positions = interpretation.structure().positions().values().into_value();
    let crystal = interpretation.provenance().crystal().expect("a crystal");
    let links = interpretation
        .provenance()
        .symmetry_links()
        .iter()
        .map(|link| {
            let [left, right] = [0, 1].map(|partner| {
                let index = topology.atom_index(link.atoms()[partner]).unwrap();
                crystal
                    .image(
                        link.copies()[partner],
                        Quantity::new(positions[index.index()], kekule::units::NANOMETER),
                    )
                    .unwrap()
                    .value_in(ANGSTROM)
                    .unwrap()
            });
            (
                link.connection_id().unwrap_or_default().to_owned(),
                link.copies().map(|copy| copy.to_string()),
                (left - right).norm(),
            )
        })
        .collect::<Vec<_>>();
    let issues = (interpretation.report().issues().iter())
        .filter(|issue| issue.message().starts_with("Symmetry copies "))
        .collect::<Vec<_>>();
    assert_eq!(issues.len(), links.len(), "{issues:#?}");
    for (issue, (id, [left, right], distance)) in issues.iter().zip(&links) {
        let connection = format!("connection {id:?} of type \"metalc\"");
        assert_eq!(
            issue.message(),
            symmetry_link_message(
                issue,
                &connection,
                [left.as_str(), right.as_str()],
                *distance
            )
        );
        assert_eq!(issue.severity(), Severity::Warning);
    }
    links
}

#[test]
fn connection_records_name_operations_by_their_listed_numbers() {
    // Identifiers that are not one to four still number the operations.
    let listed = r#"
loop_
_space_group_symop.id
_space_group_symop.operation_xyz
7 x+1/2,-y+1/2,-z
1 x,y,z
5 -x,y+1/2,-z+1/2
3 -x+1/2,-y,z+1/2
"#;
    let connections = struct_conn(&[
        ("metalc1", ["1_555", "3_654"]),
        ("metalc2", ["1_555", "2_654"]),
    ]);
    let interpretation = interpret_mmcif(&format!("{MMCIF}{listed}{connections}"));
    let crystal = interpretation.provenance().crystal().expect("a crystal");
    assert_eq!(operations(crystal)[1], "-x+1/2,-y,z+1/2");
    // Operation 3 of the block is the crystal's second.
    let links = symmetry_links(&interpretation);
    let [(id, copies, distance)] = links.as_slice() else {
        panic!("{links:?}");
    };
    assert_eq!(id, "metalc1");
    assert_eq!(copies, &["1_555", "2_654"]);
    let zinc = Point3::new(6.5, -2.5, -2.0);
    let expected = (zinc - Point3::new(1.0, 2.0, 3.0)).norm();
    assert!((distance - expected).abs() < 1e-9);
    // The block numbers no operation 2.
    let unresolved = interpretation
        .report()
        .issues()
        .iter()
        .filter(|issue| {
            issue.message().starts_with("Partner ") && issue.message().contains(" is not found. ")
        })
        .collect::<Vec<_>>();
    let [unresolved] = unresolved.as_slice() else {
        panic!("{unresolved:#?}");
    };
    let line = (unresolved.location())
        .map(|location| format!(" at line {}", location.line()))
        .unwrap_or_default();
    assert_eq!(
        unresolved.message(),
        format!(
            "Partner 2 of connection \"metalc2\" of type \"metalc\"{line} is not found. The \
             partner is symmetry mate \"2_654\", which cannot be placed."
        )
    );
    assert_eq!(unresolved.severity(), Severity::Note);
}

#[test]
fn the_model_is_the_copy_of_the_identity_wherever_it_is_listed() {
    let listed = r#"
loop_
_space_group_symop.id
_space_group_symop.operation_xyz
1 -x+1/2,-y,z+1/2
2 x,y,z
3 -x,y+1/2,-z+1/2
4 x+1/2,-y+1/2,-z
"#;
    // A partner without a copy is the model, the block's operation 2; its
    // operation 1 is the screw axis.
    let connections = struct_conn(&[
        ("metalc1", [".", "1_654"]),
        ("metalc2", ["2_555", "1_555"]),
        ("metalc3", ["2_555", "."]),
    ]);
    let interpretation = interpret_mmcif(&format!("{MMCIF}{listed}{connections}"));
    let crystal = interpretation.provenance().crystal().expect("a crystal");
    assert_eq!(crystal.space_group().identity_copy().to_string(), "2_555");
    let links = symmetry_links(&interpretation);
    let water = Point3::new(1.0, 2.0, 3.0);
    let expected = [
        ("metalc1", "1_654", Point3::new(6.5, -2.5, -2.0)),
        ("metalc2", "1_555", Point3::new(-3.5, -2.5, 28.0)),
    ];
    assert_eq!(links.len(), expected.len(), "{links:?}");
    for ((id, copies, distance), (expected_id, copy, zinc)) in links.iter().zip(expected) {
        assert_eq!(id, expected_id);
        assert_eq!(copies, &["2_555", copy]);
        assert!((distance - (zinc - water).norm()).abs() < 1e-9, "{id}");
    }
    // Both partners of the third record are the model: it is coordination.
    assert_eq!(interpretation.provenance().symmetry_links().len(), 2);
    assert_eq!(interpretation.provenance().coordination().len(), 1);
}

#[test]
fn listed_operations_decide_whether_the_cell_is_periodic() {
    let screw = r#"
loop_
_space_group_symop.id
_space_group_symop.operation_xyz
1 x,y,z
2 -x,y+1/2,-z
"#;
    let unnamed = MMCIF.replace("_symmetry.space_group_name_H-M 'P 21 21 21'\n", "");
    let triclinic = MMCIF.replace("'P 21 21 21'", "'P 1'");
    assert_ne!(unnamed, MMCIF);
    assert_ne!(triclinic, MMCIF);

    // Without operations the coordinates are a whole cell.
    for block in [&unnamed, &triclinic] {
        let interpretation = interpret_mmcif(block);
        assert!(interpretation.structure().cell().is_some());
        assert!(!reports_cell_omission(&interpretation));
    }
    // Under listed operations they are an asymmetric unit, whatever the
    // name says.
    for (block, issues) in [
        (&unnamed, vec![]),
        (&triclinic, vec![operations_differ_from_name("P 1")]),
    ] {
        let interpretation = interpret_mmcif(&format!("{block}{screw}"));
        assert!(interpretation.structure().cell().is_none());
        assert!(!reports_cell_omission(&interpretation));
        assert_eq!(crystal_issues(&interpretation), issues);
        let crystal = interpretation.provenance().crystal().expect("a crystal");
        assert_eq!(crystal.space_group().name(), Some("P 1 21 1"));
    }
    // The identity alone leaves the cell periodic.
    let identity = "
loop_
_space_group_symop.id
_space_group_symop.operation_xyz
1 x,y,z
";
    let interpretation = interpret_mmcif(&format!("{triclinic}{identity}"));
    assert!(interpretation.structure().cell().is_some());

    // PDB format: `REMARK 290` beside the name `P 1`.
    let (lengths, angles) = ORTHORHOMBIC;
    let entry = [
        remark_290(&["X,Y,Z", "-X,Y+1/2,-Z"]),
        cryst1(lengths, angles, "P 1"),
        atoms(),
    ]
    .concat();
    let interpretation = interpret(&entry);
    assert!(interpretation.structure().cell().is_none());
    assert!(!reports_cell_omission(&interpretation));
    let entry = [cryst1(lengths, angles, "P 1"), atoms()].concat();
    assert!(interpret(&entry).structure().cell().is_some());
}

#[test]
fn the_native_format_keeps_the_crystal_and_its_links() {
    let (lengths, angles) = ORTHORHOMBIC;
    let mut shifted = [
        [0.1, 0.0, 0.0, 0.25],
        [0.0, 0.05, 0.0, 0.0],
        [0.0, 0.0, 0.033333, 0.0],
    ];
    shifted[1][3] = 0.5;
    let entry = [
        remark_290(&[
            "X,Y,Z",
            "X+1/2,-Y+1/2,-Z",
            "-X,Y+1/2,-Z+1/2",
            "-X+1/2,-Y,Z+1/2",
        ]),
        cryst1(lengths, angles, "P 21 21 21"),
        scale(shifted),
        atoms(),
        link(["1555", "4654"], 8.69),
    ]
    .concat();
    let interpretation = interpret(&entry);
    let provenance = interpretation.provenance();
    assert!(provenance.crystal().is_some());
    assert_eq!(provenance.symmetry_links().len(), 1);
    let sourced = interpretation.clone().into_sourced();
    let bytes = kekule::native::write(&sourced, Default::default())
        .unwrap()
        .0;
    let kekule::native::NativeObject::SourcedStructure(restored) =
        kekule::native::read(bytes.as_slice(), Default::default()).unwrap()
    else {
        panic!("a sourced structure");
    };
    assert_eq!(restored.provenance().crystal(), provenance.crystal());
    assert_eq!(
        restored.provenance().symmetry_links(),
        provenance.symmetry_links()
    );
    assert_eq!(restored.provenance(), provenance);
}
