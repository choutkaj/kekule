//! The public XYZ frame grammar (`kekule::xyz::frame`), the frame writer, and
//! the state checks a frame writer applies before it writes.

use kekule::diagnostics::{
    Carries, GeometryField, StatePolicies, UnrepresentablePolicy, WriteOmission,
};
use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::molecule::Element;
use kekule::smiles;
use kekule::structure::{Positions, Structure, Velocities};
use kekule::units::{LengthUnit, Time};
use kekule::xyz::frame::{
    looks_like_xyz, read_frame, read_tail, AtomLine, AtomLineFault, FrameError, FrameLine,
    FrameLines, FrameSink, LineRole, XyzFault,
};
use kekule::xyz::{self, XyzWriteOptions};

/// Lines of a text, with the role each was read as.
struct Lines<'a> {
    lines: std::vec::IntoIter<&'a str>,
    roles: Vec<LineRole>,
}

impl<'a> Lines<'a> {
    fn of(text: &'a str) -> Self {
        Self {
            lines: text.lines().collect::<Vec<_>>().into_iter(),
            roles: Vec::new(),
        }
    }
}

impl FrameLines for Lines<'_> {
    type Error = FrameError;

    fn next_line(&mut self, role: LineRole) -> Result<Option<&str>, FrameError> {
        self.roles.push(role);
        Ok(self.lines.next())
    }
}

/// An atom line as a sink saw it: its line, atom, element token and
/// element, position, and the text after the coordinates.
type ReadAtom = (
    FrameLine,
    usize,
    String,
    Option<Element>,
    Point3,
    Option<String>,
);

/// What a frame held: its count, comment, and atoms with their lines.
#[derive(Debug, Default, PartialEq)]
struct Frame {
    count: usize,
    comment: String,
    atoms: Vec<ReadAtom>,
}

impl FrameSink for Frame {
    type Error = FrameError;

    fn reject(&mut self, error: FrameError) -> FrameError {
        error
    }

    fn count(&mut self, count: usize) -> Result<(), FrameError> {
        self.count = count;
        Ok(())
    }

    fn comment(&mut self, comment: &str) -> Result<(), FrameError> {
        comment.clone_into(&mut self.comment);
        Ok(())
    }

    fn atom(
        &mut self,
        line: FrameLine,
        atom: usize,
        parsed: AtomLine<'_>,
    ) -> Result<(), FrameError> {
        self.atoms.push((
            line,
            atom,
            parsed.element_token().to_owned(),
            parsed.element(),
            parsed.position(),
            parsed.extra().map(str::to_owned),
        ));
        Ok(())
    }
}

fn first_frame(text: &str) -> Result<Frame, FrameError> {
    let mut frame = Frame::default();
    assert!(read_frame(&mut Lines::of(text), &mut frame)?);
    Ok(frame)
}

#[test]
fn frames_are_read_line_by_line_into_a_sink() {
    let text = "2\nwater part\n  O 0.0 0.1 -2.5\n8 1 2 3 extra 4\n1\nsecond\nHe 0 0 0\n\n\n";
    let mut lines = Lines::of(text);
    let mut frame = Frame::default();
    assert!(read_frame(&mut lines, &mut frame).unwrap());
    assert_eq!(frame.count, 2);
    assert_eq!(frame.comment, "water part");
    assert_eq!(
        frame.atoms,
        [
            (
                2,
                0,
                "O".to_owned(),
                Some(Element::O),
                Point3::new(0.0, 0.1, -2.5),
                None
            ),
            (
                3,
                1,
                "8".to_owned(),
                Some(Element::O),
                Point3::new(1.0, 2.0, 3.0),
                Some("extra 4".to_owned())
            ),
        ]
    );
    use LineRole::{Atom, Comment, Count, Tail};
    assert_eq!(lines.roles, [Count, Comment, Atom, Atom]);
    let mut second = Frame::default();
    assert!(read_frame(&mut lines, &mut second).unwrap());
    assert_eq!(second.atoms[0].2, "He");
    // Blank lines where a frame would start end the input.
    assert!(!read_frame(&mut lines, &mut Frame::default()).unwrap());
    assert_eq!(lines.roles[4..], [Count, Comment, Atom, Count, Tail, Tail]);

    // An element token no element has is the sink's to judge.
    let frame = first_frame("1\n\nXx 0 0 0\n").unwrap();
    assert_eq!(frame.atoms[0].3, None);
    assert!(!read_frame(&mut Lines::of(""), &mut Frame::default()).unwrap());
}

#[test]
fn each_fault_of_a_frame_is_rejected_once() {
    let cases = [
        ("x\n", FrameError::CountLine),
        ("0\n\n", FrameError::ZeroAtoms),
        ("1\n", FrameError::NoComment),
        (
            "3\n\nH 0 0 0\n",
            FrameError::EndsBeforeAtom {
                declared: 3,
                read: 1,
            },
        ),
        (
            "2\n\nH 0 0 0\nH 0 0\n",
            FrameError::AtomLine {
                line: 3,
                atom: 1,
                error: AtomLineFault::MissingField,
            },
        ),
        (
            "1\n\nH 0 y 0\n",
            FrameError::AtomLine {
                line: 2,
                atom: 0,
                error: AtomLineFault::NotNumber("y".to_owned()),
            },
        ),
        (
            "1\n\nH 0 0 1e999\n",
            FrameError::AtomLine {
                line: 2,
                atom: 0,
                error: AtomLineFault::NotFinite("1e999".to_owned()),
            },
        ),
        ("\n\n1\n", FrameError::ContentAfterBlank { line: 2 }),
    ];
    for (text, expected) in cases {
        let mut frame = Frame::default();
        let error = read_frame(&mut Lines::of(text), &mut frame).unwrap_err();
        assert_eq!(error, expected, "{text:?}");
    }
    // A reader that has read a blank line itself checks the rest with
    // `read_tail`, counting lines on from it.
    let mut lines = Lines::of("\n \nH\n");
    lines.lines.next();
    let error = read_tail(&mut lines, &mut Frame::default(), 1).unwrap_err();
    assert_eq!(error, FrameError::ContentAfterBlank { line: 2 });
}

#[test]
fn faults_read_as_the_xyz_reader_words_them() {
    let fault = XyzFault::from(AtomLineFault::NotNumber("y".to_owned()));
    assert_eq!(
        fault.clone().at(Some(3)).to_string(),
        "Atom line 3 has the coordinate \"y\". It is not a number."
    );
    assert_eq!(
        fault.to_string(),
        "The atom line has the coordinate \"y\". It is not a number."
    );
    let ends = XyzFault::EndsBeforeAtom {
        declared: 3,
        read: 1,
    };
    assert_eq!(
        ends.to_string(),
        "The frame declares 3 atoms but ends after 1."
    );
}

#[test]
fn a_frame_error_names_its_fault_and_whether_the_input_was_cut() {
    let atom_line = FrameError::AtomLine {
        line: 3,
        atom: 1,
        error: AtomLineFault::MissingField,
    };
    // The atom line is counted from 1 within the frame.
    assert_eq!(
        atom_line.fault().to_string(),
        "Atom line 2 lacks an element or one of three coordinates."
    );
    assert!(!atom_line.is_truncated());
    let ends = FrameError::EndsBeforeAtom {
        declared: 2,
        read: 0,
    };
    assert_eq!(
        ends.fault().to_string(),
        "The frame declares 2 atoms but ends after 0."
    );
    assert!(ends.is_truncated());
    assert!(FrameError::NoComment.is_truncated());
    for error in [
        FrameError::CountLine,
        FrameError::ZeroAtoms,
        FrameError::ContentAfterBlank { line: 4 },
    ] {
        assert!(!error.is_truncated(), "{error:?}");
    }
    assert_eq!(
        FrameError::ContentAfterBlank { line: 4 }
            .fault()
            .to_string(),
        "Content follows a blank line after the last frame."
    );
}

#[test]
fn xyz_detection_needs_a_count_a_comment_and_a_known_element() {
    assert!(looks_like_xyz(b"2\r\ncomment\r\nO 0 0 0\r\n"));
    assert!(looks_like_xyz(b"1\n\n8 0 0 0"));
    assert!(!looks_like_xyz(b"0\n\nO 0 0 0\n"));
    assert!(!looks_like_xyz(b"1\n\nXx 0 0 0\n"));
    assert!(!looks_like_xyz(b"data_entry\n"));
    assert!(!looks_like_xyz(&[0xff, b'\n']));
}

#[test]
fn a_frame_is_written_in_the_output_unit_and_reads_back() {
    let topology = smiles::to_topology("[H]O[H]").unwrap();
    let points = [
        Point3::new(0.1, 0.0, 0.0),
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.0, -0.1, 0.25),
    ];
    let structure = Structure::new(topology, Positions::from_nm(points).unwrap()).unwrap();
    let options = XyzWriteOptions::default()
        .with_comment("frame 1")
        .unwrap()
        .with_decimal_places(3)
        .unwrap();
    let mut text = Vec::new();
    xyz::write_frame(&mut text, structure.as_structure_view(), &options).unwrap();
    let text = String::from_utf8(text).unwrap();
    assert_eq!(
        text,
        "3\nframe 1\nH 1.000 0.000 0.000\nO 0.000 0.000 0.000\nH 0.000 -1.000 2.500\n"
    );
    let frame = first_frame(&text).unwrap();
    assert_eq!(frame.comment, "frame 1");
    assert_eq!(frame.atoms[2].4, Point3::new(0.0, -1.0, 2.5));
    // The whole-structure writer writes the same frame.
    let (whole, _) = xyz::write(&structure, options.clone()).unwrap();
    assert_eq!(whole, text);

    let options = options.with_length_unit(LengthUnit::Nanometer);
    let mut text = Vec::new();
    xyz::write_frame(&mut text, structure.as_structure_view(), &options).unwrap();
    assert!(String::from_utf8(text)
        .unwrap()
        .contains("H 0.000 -0.100 0.250"));
}

#[test]
fn a_coordinate_not_finite_in_the_output_unit_writes_nothing() {
    let topology = smiles::to_topology("[He]").unwrap();
    let positions = Positions::from_nm([Point3::new(f64::MAX, 0.0, 0.0)]).unwrap();
    let structure = Structure::new(topology, positions).unwrap();
    let mut text = Vec::new();
    let error = xyz::write_frame(
        &mut text,
        structure.as_structure_view(),
        &XyzWriteOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.kind(), std::io::ErrorKind::InvalidInput);
    assert_eq!(
        error.to_string(),
        "A coordinate is not finite in the output unit."
    );
    assert!(text.is_empty());
}

#[test]
fn topology_omissions_start_the_report_of_an_xyz_file() {
    for smiles_text in ["[He]", "CC(=O)[O-]", "C[C@H](N)O"] {
        let topology = smiles::to_topology(smiles_text).unwrap();
        let positions =
            Positions::from_nm(vec![Point3::new(0.0, 0.0, 0.0); topology.atom_count()]).unwrap();
        let structure = Structure::new(topology, positions).unwrap();
        let (_, report) = xyz::write(&structure, XyzWriteOptions::default()).unwrap();
        let omissions = xyz::topology_omissions(structure.topology());
        assert_eq!(report.omissions(), omissions.omissions(), "{smiles_text}");
    }
    let bonded = smiles::to_topology("CC").unwrap();
    assert!(!xyz::topology_omissions(&bonded).is_empty());
}

#[test]
fn state_policies_fail_or_omit_what_a_format_cannot_carry() {
    let topology = smiles::to_topology("[He]").unwrap();
    let positions = Positions::from_nm([Point3::new(0.0, 0.0, 0.0)]).unwrap();
    let mut structure = Structure::new(topology, positions).unwrap();
    let view = structure.as_structure_view();
    // Positions alone lose nothing.
    assert_eq!(
        StatePolicies::new(Carries::POSITIONS).check(view),
        Ok(Vec::new())
    );

    let mut geometry = structure.geometry_mut();
    geometry.set_time(Some(Time::from_ps(1.0))).unwrap();
    geometry.set_step(Some(3));
    geometry
        .set_velocities(Some(
            Velocities::new([Vector3::new(1.0, 0.0, 0.0)]).unwrap(),
        ))
        .unwrap();
    geometry.set_cell(Some(
        PeriodicCell::orthorhombic(Vector3::new(1.0, 1.0, 1.0), [true; 3]).unwrap(),
    ));
    let view = structure.as_structure_view();
    let failing = StatePolicies::new(Carries::POSITIONS);
    // The cell is checked first, then times, steps, and vectors.
    assert_eq!(failing.check(view), Err(GeometryField::Cell));
    let cell_omitted = failing.with_cell(UnrepresentablePolicy::Omit);
    assert_eq!(cell_omitted.check(view), Err(GeometryField::Time));
    let carried = Carries::POSITIONS
        .with_cell(true)
        .with_time(true)
        .with_step(true);
    assert_eq!(
        StatePolicies::new(carried).check(view),
        Err(GeometryField::Velocities)
    );
    let all = carried.with_velocities(true).with_forces(true);
    assert_eq!(StatePolicies::new(all).check(view), Ok(Vec::new()));

    let omitting = cell_omitted.with_geometry_metadata(UnrepresentablePolicy::Omit);
    let omitted = |field| WriteOmission::GeometryState {
        field,
        geometries: 1,
    };
    assert_eq!(
        omitting.check(view),
        Ok(vec![
            WriteOmission::Cell { structures: 1 },
            omitted(GeometryField::Time),
            omitted(GeometryField::Step),
            omitted(GeometryField::Velocities),
        ])
    );
    // The properties policy decides only about properties.
    let properties =
        StatePolicies::new(Carries::POSITIONS).with_properties(UnrepresentablePolicy::Omit);
    assert_eq!(properties.check(view), Err(GeometryField::Cell));
    let _ = Carries::POSITIONS.with_sites(true).with_properties(true);
}
