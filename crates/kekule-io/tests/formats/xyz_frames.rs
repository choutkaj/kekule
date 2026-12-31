//! The public XYZ frame grammar (`kekule::xyz::frame`), the frame writer, and
//! the state checks a frame writer applies before it writes.

use kekule_chem::smiles;
use kekule_core::diagnostics::{
    Carries, GeometryField, StatePolicies, UnrepresentablePolicy, WriteOmission,
};
use kekule_core::math::{PeriodicCell, Point3, Vector3};
use kekule_core::molecule::Element;
use kekule_core::structure::{Positions, Structure, Velocities};
use kekule_core::units::Time;
use kekule_io::xyz::frame::{
    looks_like_xyz, read_frame, read_tail, AtomLine, AtomLineFault, FrameLine, FrameLines,
    FrameSink, LineRole, XyzFault,
};
use kekule_io::xyz::{self, XyzFrameWriter, XyzWriteOptions};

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

/// A fault as a sink receives it: the fault and the line of the frame it
/// names.
type Rejected = (XyzFault, Option<FrameLine>);

impl FrameLines for Lines<'_> {
    type Error = Rejected;

    fn next_line(&mut self, role: LineRole) -> Result<Option<&str>, Rejected> {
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
    type Error = Rejected;

    fn reject(&mut self, fault: XyzFault, line: Option<FrameLine>) -> Rejected {
        (fault, line)
    }

    fn count(&mut self, count: usize) -> Result<(), Rejected> {
        self.count = count;
        Ok(())
    }

    fn comment(&mut self, comment: &str) -> Result<(), Rejected> {
        comment.clone_into(&mut self.comment);
        Ok(())
    }

    fn atom(&mut self, line: FrameLine, atom: usize, parsed: AtomLine<'_>) -> Result<(), Rejected> {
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

fn first_frame(text: &str) -> Result<Frame, Rejected> {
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
        ("x\n", (XyzFault::CountLine, None)),
        ("0\n\n", (XyzFault::ZeroAtoms, None)),
        ("1\n", (XyzFault::NoComment, None)),
        (
            "3\n\nH 0 0 0\n",
            (
                XyzFault::EndsBeforeAtom {
                    declared: 3,
                    read: 1,
                },
                None,
            ),
        ),
        // Atom lines start at line 2 of their frame: line 3 is atom 1.
        (
            "2\n\nH 0 0 0\nH 0 0\n",
            (XyzFault::AtomLine(AtomLineFault::MissingField), Some(3)),
        ),
        (
            "1\n\nH 0 y 0\n",
            (
                XyzFault::AtomLine(AtomLineFault::NotNumber("y".to_owned())),
                Some(2),
            ),
        ),
        (
            "1\n\nH 0 0 1e999\n",
            (
                XyzFault::AtomLine(AtomLineFault::NotFinite("1e999".to_owned())),
                Some(2),
            ),
        ),
        ("\n\n1\n", (XyzFault::ContentAfterBlank, Some(2))),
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
    assert_eq!(error, (XyzFault::ContentAfterBlank, Some(2)));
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
fn a_frame_fault_names_its_line_and_whether_the_input_was_cut() {
    let atom_line = XyzFault::AtomLine(AtomLineFault::MissingField);
    assert!(!atom_line.is_truncated());
    // The atom line at line 3 of the frame is counted from 1 among the atom
    // lines.
    assert_eq!(
        atom_line.in_frame(Some(3)).to_string(),
        "Atom line 2 lacks an element or one of three coordinates."
    );
    let ends = XyzFault::EndsBeforeAtom {
        declared: 2,
        read: 0,
    };
    assert!(ends.is_truncated());
    assert_eq!(
        ends.in_frame(None).to_string(),
        "The frame declares 2 atoms but ends after 0."
    );
    assert!(XyzFault::NoComment.is_truncated());
    for fault in [
        XyzFault::CountLine,
        XyzFault::ZeroAtoms,
        XyzFault::ContentAfterBlank,
    ] {
        assert!(!fault.is_truncated(), "{fault:?}");
    }
    assert_eq!(
        XyzFault::ContentAfterBlank.in_frame(Some(4)).to_string(),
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
fn frames_streamed_one_by_one_read_back_through_the_grammar() {
    let topology = smiles::read("[H]O[H]", &Default::default())
        .unwrap()
        .topology;
    let points = [
        Point3::new(0.1, 0.0, 0.0),
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.0, -0.1, 0.25),
    ];
    let structure = Structure::new(topology, Positions::from_nm(points).unwrap()).unwrap();
    let options = XyzWriteOptions {
        comment: "frame 1".into(),
        decimal_places: 3,
        ..XyzWriteOptions::default()
    };
    // A stream writes each frame with one frame writer.
    let frames = XyzFrameWriter::new(structure.shared_topology(), options, None).unwrap();
    let mut text = Vec::new();
    for _ in 0..2 {
        frames
            .write_frame(&mut text, structure.as_structure_view())
            .unwrap();
    }
    let text = String::from_utf8(text).unwrap();
    let frame_text = "3\nframe 1\nH 1.000 0.000 0.000\nO 0.000 0.000 0.000\nH 0.000 -1.000 2.500\n";
    assert_eq!(text, frame_text.repeat(2));
    let mut lines = Lines::of(&text);
    for _ in 0..2 {
        let mut frame = Frame::default();
        assert!(read_frame(&mut lines, &mut frame).unwrap());
        assert_eq!(frame.comment, "frame 1");
        assert_eq!(frame.atoms[2].4, Point3::new(0.0, -1.0, 2.5));
    }
    assert!(!read_frame(&mut lines, &mut Frame::default()).unwrap());
}

#[test]
fn a_streamed_frame_fails_or_reports_what_the_options_refuse() {
    let topology = smiles::read("[He]", &Default::default()).unwrap().topology;
    let positions = Positions::from_nm([Point3::new(0.0, 0.0, 0.0)]).unwrap();
    let mut structure = Structure::new(topology, positions).unwrap();
    structure.geometry_mut().set_cell(Some(
        PeriodicCell::orthorhombic(Vector3::new(1.0, 1.0, 1.0), [true; 3]).unwrap(),
    ));
    // The default options fail on every cell, and nothing is written.
    let mut text = Vec::new();
    let error = xyz::write_to(&mut text, &structure, XyzWriteOptions::default()).unwrap_err();
    assert_eq!(
        error.detail(),
        Some(
            &kekule_core::diagnostics::FormatErrorDetail::UnrepresentableState(GeometryField::Cell)
        )
    );
    assert!(text.is_empty());
    let omit = XyzWriteOptions {
        cell: UnrepresentablePolicy::Omit,
        ..XyzWriteOptions::default()
    };
    let report = xyz::write_to(&mut text, &structure, omit).unwrap();
    assert!(
        report
            .omissions
            .contains(&WriteOmission::Cell { structures: 1 }),
        "{report:?}"
    );

    // So does a coordinate that is not finite in the output unit.
    let huge = Positions::from_nm([Point3::new(f64::MAX, 0.0, 0.0)]).unwrap();
    let structure = Structure::new(structure.shared_topology(), huge).unwrap();
    let mut text = Vec::new();
    let error = xyz::write_to(&mut text, &structure, XyzWriteOptions::default()).unwrap_err();
    assert!(
        error.to_string().contains("not finite in the output unit"),
        "{error}"
    );
    assert!(text.is_empty());
}

#[test]
fn a_frame_writer_reports_the_topology_once_and_each_frame_on_its_own() {
    for smiles_text in ["[He]", "CC(=O)[O-]", "C[C@H](N)O"] {
        let topology = smiles::read(smiles_text, &Default::default())
            .unwrap()
            .topology;
        let positions =
            Positions::from_nm(vec![Point3::new(0.0, 0.0, 0.0); topology.atom_count()]).unwrap();
        let structure = Structure::new(topology, positions).unwrap();
        let (text, report) = xyz::write(&structure, XyzWriteOptions::default()).unwrap();
        let frames = XyzFrameWriter::new(
            structure.shared_topology(),
            XyzWriteOptions::default(),
            None,
        )
        .unwrap();
        // A structure leaves out nothing but its topology content.
        assert_eq!(
            report.omissions,
            frames.topology_omissions().omissions,
            "{smiles_text}"
        );
        let mut written = Vec::new();
        let frame = frames
            .write_frame(&mut written, structure.as_structure_view())
            .unwrap();
        assert!(frame.is_empty(), "{frame:?}");
        assert_eq!(String::from_utf8(written).unwrap(), text);
    }
    let bonded = smiles::read("CC", &Default::default()).unwrap().topology;
    let frames = XyzFrameWriter::new(bonded, XyzWriteOptions::default(), None).unwrap();
    assert!(!frames.topology_omissions().is_empty());

    // A frame of another topology, or a topology without atoms, is refused.
    let other = Structure::new(
        smiles::read("[He]", &Default::default()).unwrap().topology,
        Positions::from_nm([Point3::new(0.0, 0.0, 0.0)]).unwrap(),
    )
    .unwrap();
    let mut written = Vec::new();
    let error = frames
        .write_frame(&mut written, other.as_structure_view())
        .unwrap_err();
    assert_eq!(
        error.kind(),
        kekule_core::diagnostics::DiagnosticKind::Inconsistent
    );
    assert!(written.is_empty());
    // An empty topology is refused when the writer is made, as `write`
    // refuses it, since a frame of no atoms does not read back.
    let empty = kekule_core::topology::TopologyEditor::new()
        .finish()
        .unwrap()
        .0;
    let structure =
        Structure::new(empty, Positions::from_nm(Vec::<Point3>::new()).unwrap()).unwrap();
    let refused = XyzFrameWriter::new(
        structure.shared_topology(),
        XyzWriteOptions::default(),
        None,
    )
    .unwrap_err();
    let written = xyz::write(&structure, XyzWriteOptions::default()).unwrap_err();
    assert_eq!(
        refused.kind(),
        kekule_core::diagnostics::DiagnosticKind::Unsupported
    );
    assert_eq!(
        (refused.kind(), refused.to_string()),
        (written.kind(), written.to_string())
    );
}

#[test]
fn state_policies_fail_or_omit_what_a_format_cannot_carry() {
    let topology = smiles::read("[He]", &Default::default()).unwrap().topology;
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
    let cell_omitted = StatePolicies {
        cell: UnrepresentablePolicy::Omit,
        ..failing
    };
    assert_eq!(cell_omitted.check(view), Err(GeometryField::Time));
    let carried = Carries {
        cell: true,
        time: true,
        step: true,
        ..Carries::POSITIONS
    };
    assert_eq!(
        StatePolicies::new(carried).check(view),
        Err(GeometryField::Velocities)
    );
    let all = Carries {
        velocities: true,
        forces: true,
        ..carried
    };
    assert_eq!(StatePolicies::new(all).check(view), Ok(Vec::new()));

    let omitting = StatePolicies {
        geometry_metadata: UnrepresentablePolicy::Omit,
        ..cell_omitted
    };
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
    let properties = StatePolicies {
        properties: UnrepresentablePolicy::Omit,
        ..StatePolicies::new(Carries::POSITIONS)
    };
    assert_eq!(properties.check(view), Err(GeometryField::Cell));
    let _ = Carries {
        sites: true,
        properties: true,
        ..Carries::POSITIONS
    };
}

#[test]
fn line_numbers_past_the_last_countable_one_are_refused() {
    // A blank line at the last countable line number may be read; the line
    // after it has no number.
    let mut lines = Lines::of("\n\n");
    let (fault, line) = read_tail(&mut lines, &mut Frame::default(), usize::MAX).unwrap_err();
    assert_eq!((&fault, line), (&XyzFault::TooManyLines, None));
    assert!(!fault.is_truncated());
    assert_eq!(
        fault.in_frame(line).to_string(),
        "The frame has more lines than can be counted."
    );
    let mut lines = Lines::of("\n");
    read_tail(&mut lines, &mut Frame::default(), usize::MAX).unwrap();
    // Content there is still content after a blank line.
    let mut lines = Lines::of("H\n");
    let error = read_tail(&mut lines, &mut Frame::default(), usize::MAX).unwrap_err();
    assert_eq!(error, (XyzFault::ContentAfterBlank, Some(usize::MAX)));
}

#[test]
fn a_supplied_perception_makes_inferred_hydrogen_omissions_exact() {
    use kekule_chem::perception::Perception;
    use kekule_core::diagnostics::TopologyMismatch;
    use kekule_core::topology::AtomIndex;
    use kekule_io::xyz::XyzSource;

    // Acetate labeled with carbon-13.
    let topology = smiles::read("[13CH3]C(=O)[O-]", &Default::default())
        .unwrap()
        .topology;
    let points = [Point3::new(0.0, 0.0, 0.0); 4];
    let structure = Structure::new(topology, Positions::from_nm(points).unwrap()).unwrap();
    let omissions = |hydrogens| {
        [
            WriteOmission::Bonds { bonds: 3 },
            WriteOmission::ImplicitHydrogens { atoms: hydrogens },
            WriteOmission::FormalCharges {
                atoms: 1,
                first: Some(AtomIndex::new(3)),
            },
            WriteOmission::Isotopes { atoms: 1 },
        ]
    };
    // Without a perception the inferred counts of the carbonyl carbon and the
    // oxygens are unknown, and the methyl carbon has three fixed hydrogens.
    let (text, report) = xyz::write(&structure, XyzWriteOptions::default()).unwrap();
    assert_eq!(report.omissions, omissions(3));

    // Perceived counts are known: only the methyl carbon has hydrogens, and
    // the text is the same.
    let perception = Perception::of(structure.topology()).unwrap();
    let mut source = XyzSource::structure(&structure);
    source.perception = Some(&perception);
    let (perceived_text, perceived) = xyz::write(source, XyzWriteOptions::default()).unwrap();
    assert_eq!(perceived.omissions, omissions(1));
    assert_eq!(perceived_text, text);

    // A frame writer reads the same counts.
    let frames = XyzFrameWriter::new(
        structure.shared_topology(),
        XyzWriteOptions::default(),
        Some(&perception),
    )
    .unwrap();
    assert_eq!(frames.topology_omissions().omissions, omissions(1));

    // The perception of an equal topology built again does not fit.
    let rebuilt = smiles::read("[13CH3]C(=O)[O-]", &Default::default())
        .unwrap()
        .topology;
    let foreign = Perception::of(&rebuilt).unwrap();
    let mismatch = |error: &kekule_core::diagnostics::FormatError| {
        assert_eq!(
            error.kind(),
            kekule_core::diagnostics::DiagnosticKind::Inconsistent
        );
        std::error::Error::source(error)
            .and_then(|source| source.downcast_ref::<TopologyMismatch>())
            .copied()
    };
    let mut source = XyzSource::structure(&structure);
    source.perception = Some(&foreign);
    assert_eq!(
        mismatch(&xyz::write(source, XyzWriteOptions::default()).unwrap_err()),
        Some(TopologyMismatch::Perception)
    );
    assert_eq!(
        mismatch(
            &XyzFrameWriter::new(
                structure.shared_topology(),
                XyzWriteOptions::default(),
                Some(&foreign),
            )
            .unwrap_err()
        ),
        Some(TopologyMismatch::Perception)
    );
}
