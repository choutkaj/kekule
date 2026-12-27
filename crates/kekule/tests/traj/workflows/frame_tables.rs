//! Frame tables: exact round trips, crash and NUL tails, corrupt rows,
//! continuing at a checkpoint, following a growing file, periodic columns,
//! and joining a table into sets in memory and in files by step, and bias
//! weights of a set over a growing file.

use std::fs;
use std::io::Write;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;

use kekule::math::Point3;
use kekule::properties::{Period, PropertyColumn, PropertyKey, PropertyValue};
use kekule::statistics::Weights;
use kekule::structure::{
    ColumnRef, Geometry, Order, Positions, Sampling, StructureSet, StructureSetError,
    ThermodynamicState,
};
use kekule::traj::frames::{
    append_frame_table, create_frame_table, read_frame_table, read_frame_table_from, ColumnSpec,
    ColumnType, FrameTable, FrameTableErrorKind, FrameTableHeader, FrameTableReader,
    FrameTableWriter, KeepRows,
};
use kekule::traj::io::trr::{TrrLambdaPolicy, TrrWriteOptions};
use kekule::traj::io::{
    open_indexed_trajectory, write_structure_set, IndexedFileTrajectoryReader,
    TrajectoryOpenOptions, TrajectoryWriteOptions,
};
use kekule::traj::TrajectoryFormat;
use kekule::units::{
    Quantity, BAR, DEGREE, DIMENSIONLESS, KELVIN, KILOCALORIE_PER_MOLE, KILOJOULE_PER_MOLE,
    NANOMETER, PICOSECOND, RADIAN,
};

use crate::support::{linear_carbon_topology, time_ordered, Frame};

/// A scratch directory removed on drop.
struct Directory(PathBuf);

impl Directory {
    fn new() -> Self {
        static SEQUENCE: AtomicU64 = AtomicU64::new(0);
        let path = std::env::temp_dir().join(format!(
            "kekule-frame-tables-{}-{}",
            std::process::id(),
            SEQUENCE.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&path).unwrap();
        Self(path)
    }

    fn path(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl Drop for Directory {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn key(name: &str) -> PropertyKey {
    PropertyKey::new(name).unwrap()
}

fn kj(value: f64) -> PropertyValue {
    PropertyValue::Real {
        value,
        unit: KILOJOULE_PER_MOLE,
    }
}

/// A GaMD-like header: time, stage, energies, a flag, a count, and the
/// sampling record of an NpT run with two bias terms.
fn header() -> FrameTableHeader {
    let state = ThermodynamicState::isothermal_isobaric(
        Quantity::new(300.0, KELVIN),
        Quantity::new(1.0, BAR),
    )
    .unwrap();
    let sampling = Sampling::new(state)
        .with_from_step(2_000)
        .with_method("GaMD dual boost\twith\\tabs")
        .with_potential_energy(key("potential_energy"))
        .unwrap()
        .with_bias([key("bias.potential"), key("bias.dihedral")])
        .unwrap();
    FrameTableHeader::new(vec![
        ColumnSpec::new(key("time"), ColumnType::Real(PICOSECOND)),
        ColumnSpec::new(key("stage"), ColumnType::Text),
        ColumnSpec::new(
            key("potential_energy"),
            ColumnType::Real(KILOJOULE_PER_MOLE),
        ),
        ColumnSpec::new(key("bias.potential"), ColumnType::Real(KILOJOULE_PER_MOLE)),
        ColumnSpec::new(key("bias.dihedral"), ColumnType::Real(KILOJOULE_PER_MOLE)),
        ColumnSpec::new(key("gamd.potential.k0"), ColumnType::Real(DIMENSIONLESS)),
        ColumnSpec::new(key("boosted"), ColumnType::Bool),
        ColumnSpec::new(key("replica"), ColumnType::Int),
    ])
    .unwrap()
    .with_time(key("time"))
    .unwrap()
    .with_sampling(sampling)
    .unwrap()
}

/// Writes rows of steps `steps`, 500 apart from 0, to `writer`.
fn write_rows<W: Write>(writer: &mut FrameTableWriter<W>, steps: impl IntoIterator<Item = u64>) {
    let mut row = writer.row();
    for index in steps {
        let step = 500 * index;
        row.clear();
        row.set_step(step);
        let x = index as f64;
        let set = |row: &mut kekule::traj::frames::FrameRow, name: &str, value| {
            row.set(&key(name), value).unwrap();
        };
        set(
            &mut row,
            "time",
            PropertyValue::Real {
                value: 0.002 * step as f64,
                unit: PICOSECOND,
            },
        );
        set(
            &mut row,
            "stage",
            PropertyValue::String(if index < 4 { "nvt" } else { "md" }.into()),
        );
        set(
            &mut row,
            "potential_energy",
            kj(-30_521.441_098_1 + x / 3.0),
        );
        set(&mut row, "bias.potential", kj(0.1 * x));
        if index % 3 != 1 {
            set(&mut row, "bias.dihedral", kj(1e-300 * x));
        }
        set(&mut row, "boosted", PropertyValue::Bool(index >= 4));
        set(&mut row, "replica", PropertyValue::Int(-(index as i64)));
        writer.write_row(&row).unwrap();
    }
}

fn real_values(table: &FrameTable, name: &str) -> Vec<Option<f64>> {
    match table.column(&key(name)).unwrap() {
        PropertyColumn::Real { values, .. } => values.clone(),
        other => panic!("{name} is not real: {other:?}"),
    }
}

#[test]
fn a_table_round_trips_its_header_and_every_bit_of_its_values() {
    let tricky = [
        -0.0,
        0.0,
        f64::MIN_POSITIVE,
        5e-324,
        -1e-300,
        1e300,
        -1.797_693_134_862_315_7e308,
        1.0 / 3.0,
        1e-4,
        9.999_999_999_999_999e-5,
        1e16,
        9_999_999_999_999_998.0,
        -30_521.441_098_1,
    ];
    let energy = key("energy");
    let label = key("label");
    let header = FrameTableHeader::new(vec![
        ColumnSpec::new(energy.clone(), ColumnType::Real(KILOJOULE_PER_MOLE)),
        ColumnSpec::new(label.clone(), ColumnType::Text),
    ])
    .unwrap();
    let texts = [
        Some("\\N"),
        Some(""),
        Some("tab\there"),
        Some("line\nbreak\r"),
        Some("back\\slash"),
        None,
        Some("ünïcode"),
    ];
    let mut writer = FrameTableWriter::new(Vec::new(), header.clone()).unwrap();
    let mut row = writer.row();
    for (index, value) in tricky.iter().chain(&[f64::NAN, f64::INFINITY]).enumerate() {
        row.clear();
        row.set_step(index as u64);
        row.set(&energy, kj(*value)).unwrap();
        if let Some(text) = texts.get(index).copied().flatten() {
            row.set(&label, PropertyValue::String(text.into())).unwrap();
        }
        writer.write_row(&row).unwrap();
    }
    let bytes = writer.into_inner().unwrap();
    let table = read_frame_table_from(bytes.as_slice()).unwrap();
    assert_eq!(table.header(), &header);
    let values = real_values(&table, "energy");
    for (read, written) in values.iter().zip(&tricky) {
        assert_eq!(read.unwrap().to_bits(), written.to_bits(), "{written:e}");
    }
    // Values that are not finite are written as missing.
    assert_eq!(&values[tricky.len()..], [None, None]);
    let PropertyColumn::String(labels) = table.column(&label).unwrap() else {
        panic!("text columns read as strings");
    };
    let expected = (0..values.len())
        .map(|index| texts.get(index).copied().flatten().map(str::to_owned))
        .collect::<Vec<_>>();
    assert_eq!(labels, &expected);
    let text = String::from_utf8(bytes).unwrap();
    assert!(text.contains("\n0\t-0\t\\\\N\n"), "{text}");
    assert!(text.contains("\t5e-324\t"), "{text}");
    assert!(text.contains("\n5\t1e300\t\\N\n"), "{text}");
}

#[test]
fn the_header_records_the_sampling_record_and_names_the_columns() {
    let mut writer = FrameTableWriter::new(Vec::new(), header()).unwrap();
    write_rows(&mut writer, 0..3);
    let bytes = writer.into_inner().unwrap();
    let text = String::from_utf8(bytes.clone()).unwrap();
    let lines = text.lines().collect::<Vec<_>>();
    assert_eq!(lines[0], "#kekule-frames\t1");
    assert_eq!(lines[1], "#column\tstep\tint");
    assert!(lines.contains(&"#column\tgamd.potential.k0\treal\t1"));
    assert!(lines.contains(&"#time\ttime"));
    assert!(lines.contains(&"#state\ttemperature\t300\tK"));
    assert!(lines.contains(&"#state\tpressure\t1\tbar"));
    assert!(lines.contains(&"#sampling\tfrom_step\t2000"));
    assert!(lines.contains(&"#sampling\tmethod\tGaMD dual boost\\twith\\\\tabs"));
    assert!(lines.contains(&"#bias\tbias.dihedral"));
    assert_eq!(
        lines[lines.len() - 4],
        "step\ttime\tstage\tpotential_energy\tbias.potential\tbias.dihedral\tgamd.potential.k0\tboosted\treplica"
    );
    let table = read_frame_table_from(bytes.as_slice()).unwrap();
    assert_eq!(table.header(), &header());
    assert_eq!(
        table.header().sampling().unwrap().method(),
        Some("GaMD dual boost\twith\\tabs")
    );
    assert_eq!(table.steps(), [0, 500, 1000]);
    // A missing real is an empty cell.
    assert_eq!(real_values(&table, "bias.dihedral")[1], None);

    // Comments in the header are ignored.
    let commented = text.replacen("#time", "## a note\n#time", 1);
    assert_eq!(read_frame_table_from(commented.as_bytes()).unwrap(), table);
}

#[test]
fn the_output_holds_every_row_after_a_flush() {
    let mut writer = FrameTableWriter::new(Vec::new(), header()).unwrap();
    write_rows(&mut writer, 0..3);
    writer.flush().unwrap();
    let table = read_frame_table_from(writer.get_ref().as_slice()).unwrap();
    assert_eq!(table.steps(), [0, 500, 1000]);
    let seen = writer.get_ref().clone();
    assert_eq!(writer.into_inner().unwrap(), seen);
}

#[test]
fn a_file_table_syncs_its_rows() {
    let directory = Directory::new();
    let path = directory.path("frames.tsv");
    let mut writer = create_frame_table(&path, header()).unwrap();
    write_rows(&mut writer, 0..3);
    writer.sync().unwrap();
    assert_eq!(read_frame_table(&path).unwrap().steps(), [0, 500, 1000]);
    drop(writer);

    let (mut writer, _) = append_frame_table(&path, &header(), KeepRows::All).unwrap();
    write_rows(&mut writer, 3..4);
    writer.sync().unwrap();
    assert_eq!(
        read_frame_table(&path).unwrap().steps(),
        [0, 500, 1000, 1500]
    );
}

#[test]
fn readers_leave_out_an_unfinished_line_and_nul_blocks() {
    let mut writer = FrameTableWriter::new(Vec::new(), header()).unwrap();
    write_rows(&mut writer, 0..3);
    let complete = writer.into_inner().unwrap();
    let table = read_frame_table_from(complete.as_slice()).unwrap();
    assert_eq!(table.pending_bytes(), 0);

    let mut crashed = complete.clone();
    crashed.extend_from_slice(b"1500\t3\tm");
    let read = read_frame_table_from(crashed.as_slice()).unwrap();
    assert_eq!(read.steps(), table.steps());
    assert_eq!(read.pending_bytes(), 8);

    let mut lost = complete.clone();
    lost.extend_from_slice(&[0; 4096]);
    let read = read_frame_table_from(lost.as_slice()).unwrap();
    assert_eq!(read, FrameTable::clone(&read));
    assert_eq!(read.steps(), table.steps());
    assert_eq!(read.pending_bytes(), 4096);

    // A header that is not complete is pending; a file of NUL blocks too.
    for bytes in [&complete[..40], &[0; 512][..], b""] {
        let error = read_frame_table_from(bytes).unwrap_err();
        assert_eq!(error.kind(), FrameTableErrorKind::Pending);
    }
    let error = read_frame_table_from(b"step\tbias".as_slice()).unwrap_err();
    assert_eq!(error.kind(), FrameTableErrorKind::Corrupt);
}

#[test]
fn a_complete_row_that_does_not_parse_is_corrupt() {
    let mut writer = FrameTableWriter::new(Vec::new(), header()).unwrap();
    write_rows(&mut writer, 0..6);
    let text = String::from_utf8(writer.into_inner().unwrap()).unwrap();
    let names = text
        .lines()
        .position(|line| line.starts_with("step"))
        .unwrap()
        + 1;
    for (damage, line) in [
        (text.replacen("\n500\t1\t", "\n500\t1x\t", 1), names + 2),
        (text.replacen("\n500\t", "\n-500\t", 1), names + 2),
        (text.replacen("\n1000\t", "\n400\t", 1), names + 3),
        (text.replacen("\tnvt\t", "\tnvt\textra\t", 1), names + 1),
        (text.replacen("\ttrue\t", "\tyes\t", 1), names + 5),
        (text.replacen("\tnvt\t", "\tn\\xvt\t", 1), names + 1),
    ] {
        let error = read_frame_table_from(damage.as_bytes()).unwrap_err();
        assert_eq!(error.kind(), FrameTableErrorKind::Corrupt, "{error}");
        assert_eq!(error.line(), Some(line), "{error}");
    }
    let names_line = text.replacen("step\ttime", "step\tthyme", 1);
    let error = read_frame_table_from(names_line.as_bytes()).unwrap_err();
    assert_eq!(error.kind(), FrameTableErrorKind::Corrupt);
    assert_eq!(error.line(), Some(names));
}

#[test]
fn other_versions_are_unsupported() {
    let text = String::from_utf8(
        FrameTableWriter::new(Vec::new(), header())
            .unwrap()
            .into_inner()
            .unwrap(),
    )
    .unwrap();
    let newer = text.replacen("#kekule-frames\t1", "#kekule-frames\t2", 1);
    let error = read_frame_table_from(newer.as_bytes()).unwrap_err();
    assert_eq!(error.kind(), FrameTableErrorKind::Unsupported);
    assert_eq!(
        error.to_string(),
        "The frame table has version \"2\". Only version 1 is read."
    );
}

/// A table of `header()` as a newer writer might write it: with records
/// this version does not know, fields after those of known records, a
/// state in an unknown unit, and columns it does not know: one of an
/// unknown type after `stage`, and one of an unknown type and one of an
/// unknown unit last.
fn with_newer_records(text: &str) -> String {
    // The cells of the unknown columns, after the cell at `stage` and last.
    let cells = |line: &str, stage: &str, last: [&str; 2]| {
        let mut fields = line.split('\t').map(str::to_owned).collect::<Vec<_>>();
        fields.insert(3, stage.to_owned());
        fields.extend(last.map(str::to_owned));
        fields.join("\t")
    };
    let lines = text
        .lines()
        .map(|line| match line.split('\t').next() {
            Some("#kekule-frames" | "#time" | "#bias") => format!("{line}\tnewer"),
            Some("#column") if line.contains("\tstage\t") => {
                format!("{line}\tnewer\tfields\n#column\tforce\tvector3\tkJ/mol/nm")
            }
            Some("#column") if line.contains("\tbias.potential\t") => format!(
                "{line}\tnewer\n#future\trecord\n#state\tchemical_potential\t1\tkJ/mol\n\
                 #sampling\treplicas\t4\n#\n#state\ttemperature\t540\tdegR"
            ),
            Some("#column") if line.contains("\treplica\t") => format!(
                "{line}\n#column\tspectrum\tcomplex\n#column\tflux\treal\tfurlong/fortnight"
            ),
            Some("step") => cells(line, "force", ["spectrum", "flux"]),
            Some(step) if step.parse::<u64>().is_ok() => {
                cells(line, "1 -2 3", ["not checked", "2.5"])
            }
            _ => line.to_owned(),
        })
        .collect::<Vec<_>>();
    lines.join("\n") + "\n"
}

#[test]
fn readers_skip_unknown_records_fields_columns_and_units() {
    let mut writer = FrameTableWriter::new(Vec::new(), header()).unwrap();
    write_rows(&mut writer, 0..6);
    let text = String::from_utf8(writer.into_inner().unwrap()).unwrap();
    let newer = with_newer_records(&text);
    assert_ne!(newer, text);
    assert!(newer.contains("#future\trecord\n"));
    assert!(newer.contains("\tstage\tforce\t"));
    assert!(newer.contains("\treplica\tspectrum\tflux\n"));
    assert!(newer.contains("#state\ttemperature\t540\tdegR\n"));
    let read = read_frame_table_from(text.as_bytes()).unwrap();
    assert_eq!(read_frame_table_from(newer.as_bytes()).unwrap(), read);

    // A growing reader skips them too, and reads the rows appended later.
    let directory = Directory::new();
    let path = directory.path("frames.tsv");
    let header_end = newer.find("\n0\t").unwrap() + 1;
    fs::write(&path, &newer[..header_end]).unwrap();
    let mut reader = FrameTableReader::open(&path).unwrap();
    assert!(reader.table().is_empty());
    fs::write(&path, &newer).unwrap();
    assert_eq!(reader.refresh().unwrap(), 6);
    assert_eq!(reader.table(), &read);

    // Fields missing from a known record are still corrupt.
    let short = text.replacen("#time\ttime", "#time", 1);
    let error = read_frame_table_from(short.as_bytes()).unwrap_err();
    assert_eq!(error.kind(), FrameTableErrorKind::Corrupt);
    // So is a row without the cells of a skipped column.
    let line = newer
        .lines()
        .position(|line| line.starts_with("500\t"))
        .unwrap();
    let cut = newer.replacen("\t2.5\n500\t", "\n500\t", 1);
    let error = read_frame_table_from(cut.as_bytes()).unwrap_err();
    assert_eq!(error.kind(), FrameTableErrorKind::Corrupt);
    assert_eq!(error.line(), Some(line));
    // A line number counted from 1: the first starting with `start`.
    let record = |table: &str, start: &str| {
        1 + table
            .lines()
            .position(|line| line.starts_with(start))
            .unwrap()
    };
    // A state in a known unit of another dimension is corrupt.
    let wrong = newer.replacen(
        "#state\ttemperature\t300\tK",
        "#state\ttemperature\t300\tps",
        1,
    );
    let error = read_frame_table_from(wrong.as_bytes()).unwrap_err();
    assert_eq!(error.kind(), FrameTableErrorKind::Corrupt);
    assert_eq!(
        error.line(),
        Some(record(&wrong, "#state\ttemperature\t300"))
    );

    // A skipped column's name is still a column name: it may not repeat a
    // known column's, nor a later known column take it.
    let repeats = |table: &str, line: usize| {
        let error = read_frame_table_from(table.as_bytes()).unwrap_err();
        assert_eq!(error.kind(), FrameTableErrorKind::Corrupt);
        assert_eq!(
            error.to_string(),
            format!("Line {line} of the frame table repeats a header record.")
        );
    };
    let skipped = newer
        .replacen("#column\tforce\tvector3", "#column\tstage\tvector3", 1)
        .replacen("\tstage\tforce\t", "\tstage\tstage\t", 1);
    repeats(&skipped, record(&skipped, "#column\tstage\tvector3"));
    let known = newer
        .replacen("#column\treplica\tint", "#column\tforce\tint", 1)
        .replacen("\treplica\tspectrum\t", "\tforce\tspectrum\t", 1);
    repeats(&known, record(&known, "#column\tforce\tint"));
}

#[test]
fn a_table_with_unknown_records_columns_or_units_is_not_continued() {
    let directory = Directory::new();
    let path = directory.path("frames.tsv");
    let mut writer = create_frame_table(&path, header()).unwrap();
    write_rows(&mut writer, 0..3);
    drop(writer);
    let plain = fs::read_to_string(&path).unwrap();
    let newer = with_newer_records(&plain);
    fs::write(&path, &newer).unwrap();
    let error = append_frame_table(&path, &header(), KeepRows::All).unwrap_err();
    assert_eq!(error.kind(), FrameTableErrorKind::Mismatch);
    assert_eq!(
        error.to_string(),
        "The header of the frame table holds records, fields, column types, or units this version of Kekule does not know."
    );
    assert_eq!(fs::read_to_string(&path).unwrap(), newer);

    // A column of an unknown type or unit alone is enough, and so is a
    // state in an unknown unit.
    let with_last_column = |record: &str| {
        let lines = plain
            .lines()
            .map(|line| match line.split('\t').next() {
                Some("#column") if line.contains("\treplica\t") => format!("{line}\n{record}"),
                Some("step") => format!("{line}\tnewer"),
                Some(step) if step.parse::<u64>().is_ok() => format!("{line}\t"),
                _ => line.to_owned(),
            })
            .collect::<Vec<_>>();
        lines.join("\n") + "\n"
    };
    for table in [
        with_last_column("#column\tnewer\tcomplex"),
        with_last_column("#column\tnewer\treal\tfurlong/fortnight"),
        plain.replacen(
            "#state\ttemperature\t300\tK\n",
            "#state\ttemperature\t300\tK\n#state\ttemperature\t540\tdegR\n",
            1,
        ),
    ] {
        assert_ne!(table, plain);
        let read = read_frame_table_from(table.as_bytes()).unwrap();
        assert_eq!(read.header(), &header());
        fs::write(&path, &table).unwrap();
        let error = append_frame_table(&path, &header(), KeepRows::All).unwrap_err();
        assert_eq!(error.kind(), FrameTableErrorKind::Mismatch);
    }
}

#[test]
fn writers_and_headers_refuse_what_the_format_cannot_hold() {
    let error =
        FrameTableHeader::new(vec![ColumnSpec::new(key("step"), ColumnType::Int)]).unwrap_err();
    assert_eq!(error.kind(), FrameTableErrorKind::Invalid);
    let twice = || ColumnSpec::new(key("x"), ColumnType::Int);
    let error = FrameTableHeader::new(vec![twice(), twice()]).unwrap_err();
    assert_eq!(error.column(), Some(&key("x")));
    let unnamed = kekule::units::Unit::new(NANOMETER.dimension(), 2e-9, None).unwrap();
    let error = FrameTableHeader::new(vec![ColumnSpec::new(key("x"), ColumnType::Real(unnamed))])
        .unwrap_err();
    assert_eq!(error.column(), Some(&key("x")));
    let energies = FrameTableHeader::new(vec![
        ColumnSpec::new(key("e"), ColumnType::Real(KILOJOULE_PER_MOLE)),
        ColumnSpec::new(key("d"), ColumnType::Real(NANOMETER)),
    ])
    .unwrap();
    assert!(energies.clone().with_time(key("e")).is_err());
    assert!(energies.clone().with_time(key("t")).is_err());
    let state = ThermodynamicState::canonical(Quantity::new(300.0, KELVIN)).unwrap();
    let biased = |name: &str| Sampling::new(state).with_bias([key(name)]).unwrap();
    assert_eq!(
        energies
            .clone()
            .with_sampling(biased("d"))
            .unwrap_err()
            .column(),
        Some(&key("d"))
    );
    assert!(energies.clone().with_sampling(biased("q")).is_err());

    let mut writer = FrameTableWriter::new(Vec::new(), energies.clone()).unwrap();
    let mut row = writer.row();
    assert_eq!(
        row.set(&key("d"), kj(1.0)).unwrap_err().kind(),
        FrameTableErrorKind::Invalid
    );
    assert!(row.set(&key("e"), PropertyValue::Int(1)).is_err());
    assert!(row.set(&key("q"), kj(1.0)).is_err());
    // A value converts to its column's unit.
    row.set(
        &key("e"),
        PropertyValue::Real {
            value: 1.0,
            unit: KILOCALORIE_PER_MOLE,
        },
    )
    .unwrap();
    assert_eq!(row.value(&key("e")), Some(&kj(4.184)));
    assert!(writer.write_row(&row).is_err(), "a row needs a step");
    row.set_step(10);
    writer.write_row(&row).unwrap();
    let error = writer.write_row(&row).unwrap_err();
    assert_eq!(error.to_string(), "Step 10 does not follow step 10.");
    let other = FrameTableWriter::new(Vec::new(), header()).unwrap().row();
    assert!(writer.write_row(&other).is_err());
    assert_eq!(writer.last_step(), Some(10));
}

#[test]
fn a_table_continued_at_a_checkpoint_equals_one_written_straight_through() {
    let directory = Directory::new();
    let straight = directory.path("straight.tsv");
    let mut writer = create_frame_table(&straight, header()).unwrap();
    write_rows(&mut writer, 0..10);
    drop(writer);

    let continued = directory.path("continued.tsv");
    let mut writer = create_frame_table(&continued, header()).unwrap();
    write_rows(&mut writer, 0..7);
    drop(writer);
    // The run died while writing a row.
    let mut file = fs::OpenOptions::new()
        .append(true)
        .open(&continued)
        .unwrap();
    file.write_all(b"3500\t7\tm").unwrap();
    file.write_all(&[0; 100]).unwrap();
    drop(file);

    let (mut writer, report) =
        append_frame_table(&continued, &header(), KeepRows::ThroughStep(2_000)).unwrap();
    assert_eq!(report.kept_rows(), 5);
    assert_eq!(report.last_step(), Some(2_000));
    assert_eq!(report.dropped_lines(), 2);
    assert!(report.dropped_bytes() > 108);
    assert_eq!(writer.last_step(), Some(2_000));
    write_rows(&mut writer, 5..10);
    drop(writer);
    assert_eq!(fs::read(&continued).unwrap(), fs::read(&straight).unwrap());

    // Keeping every row cuts only the pending tail.
    let mut file = fs::OpenOptions::new()
        .append(true)
        .open(&continued)
        .unwrap();
    file.write_all(b"5000\t").unwrap();
    drop(file);
    let (writer, report) = append_frame_table(&continued, &header(), KeepRows::All).unwrap();
    assert_eq!((report.kept_rows(), report.dropped_bytes()), (10, 5));
    drop(writer);
    assert_eq!(fs::read(&continued).unwrap(), fs::read(&straight).unwrap());

    // A checkpoint before the first row keeps the header alone.
    let (mut writer, report) =
        append_frame_table(&continued, &header(), KeepRows::ThroughStep(0)).unwrap();
    assert_eq!(report.kept_rows(), 1);
    write_rows(&mut writer, 1..10);
    drop(writer);
    assert_eq!(fs::read(&continued).unwrap(), fs::read(&straight).unwrap());
}

#[test]
fn a_checkpoint_keeps_the_rows_before_a_damaged_line() {
    let directory = Directory::new();
    let straight = directory.path("straight.tsv");
    let mut writer = create_frame_table(&straight, header()).unwrap();
    write_rows(&mut writer, 0..10);
    drop(writer);
    let text = String::from_utf8(fs::read(&straight).unwrap()).unwrap();
    let path = directory.path("frames.tsv");

    // A corrupt line after the checkpoint is cut with the rows after it.
    fs::write(&path, text.replacen("\n3000\t", "\n3000x\t", 1)).unwrap();
    let error = append_frame_table(&path, &header(), KeepRows::All).unwrap_err();
    assert_eq!(error.kind(), FrameTableErrorKind::Corrupt);
    let (mut writer, report) =
        append_frame_table(&path, &header(), KeepRows::ThroughStep(2_000)).unwrap();
    assert_eq!(report.kept_rows(), 5);
    assert_eq!(report.last_step(), Some(2_000));
    assert_eq!(report.dropped_lines(), 5);
    write_rows(&mut writer, 5..10);
    drop(writer);
    assert_eq!(fs::read(&path).unwrap(), fs::read(&straight).unwrap());

    // A zeroed block followed by data ends the kept rows before the
    // checkpoint; the last step shows the rows that are missing.
    let row = text.find("\n1500\t").unwrap() + 1;
    let mut bytes = text.clone().into_bytes();
    bytes[row..row + 8].fill(0);
    fs::write(&path, &bytes).unwrap();
    let (mut writer, report) =
        append_frame_table(&path, &header(), KeepRows::ThroughStep(2_000)).unwrap();
    assert_eq!(report.kept_rows(), 3);
    assert_eq!(report.last_step(), Some(1_000));
    assert_eq!(report.dropped_lines(), 7);
    write_rows(&mut writer, 3..10);
    drop(writer);
    assert_eq!(fs::read(&path).unwrap(), fs::read(&straight).unwrap());

    // So does a row out of order.
    fs::write(&path, text.replacen("\n1000\t", "\n100\t", 1)).unwrap();
    let (_, report) = append_frame_table(&path, &header(), KeepRows::ThroughStep(2_000)).unwrap();
    assert_eq!(report.last_step(), Some(500));
}

#[test]
fn readers_take_crlf_line_ends_and_refuse_a_first_line_of_another_file() {
    let mut writer = FrameTableWriter::new(Vec::new(), header()).unwrap();
    write_rows(&mut writer, 0..3);
    let text = String::from_utf8(writer.into_inner().unwrap()).unwrap();
    let crlf = text.replace('\n', "\r\n");
    assert_eq!(
        read_frame_table_from(crlf.as_bytes()).unwrap(),
        read_frame_table_from(text.as_bytes()).unwrap()
    );
    for (partial, kind) in [
        ("#kekule-fr", FrameTableErrorKind::Pending),
        ("#kekule-frames", FrameTableErrorKind::Pending),
        ("#kekule-frames\t1", FrameTableErrorKind::Pending),
        ("#kekule-framesX", FrameTableErrorKind::Corrupt),
        ("step\tbias", FrameTableErrorKind::Corrupt),
    ] {
        let error = read_frame_table_from(partial.as_bytes()).unwrap_err();
        assert_eq!(error.kind(), kind, "{partial:?}");
    }
}

#[test]
fn the_fuzz_seeds_read_as_their_names_say() {
    let seeds = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../fuzz/corpus/frame_table");
    let read = |name: &str| read_frame_table_from(fs::read(seeds.join(name)).unwrap().as_slice());
    let table = read("sampling.tsv").unwrap();
    assert_eq!(table.steps(), [0, 500, 1_000]);
    assert!(table.header().sampling().is_some());
    assert_eq!(table.pending_bytes(), 0);
    assert_eq!(read("pending.tsv").unwrap().pending_bytes(), 12);
    assert_eq!(read("nul_blocks.tsv").unwrap().pending_bytes(), 70);
    let text = read("text_missing.tsv").unwrap();
    assert_eq!(
        text.column(&key("label")),
        Some(&PropertyColumn::String(vec![
            None,
            Some(String::new()),
            Some("\\N".into()),
            Some("a\nb\rc".into()),
        ]))
    );
    assert_eq!(
        read("pending_header.tsv").unwrap_err().kind(),
        FrameTableErrorKind::Pending
    );
    // A `#periodic` record before its column's, and one of a skipped column.
    let periodic = read("periodic.tsv").unwrap();
    assert_eq!(periodic.period(&key("cv.phi")), Some(degrees()));
    assert_eq!(periodic.period(&key("cv.psi")).unwrap().unit(), RADIAN);
    assert!(periodic.column(&key("cv.future")).is_none());
}

#[test]
fn a_header_that_differs_leaves_the_file_unchanged() {
    let directory = Directory::new();
    let path = directory.path("frames.tsv");
    let mut writer = create_frame_table(&path, header()).unwrap();
    write_rows(&mut writer, 0..3);
    drop(writer);
    let mut file = fs::OpenOptions::new().append(true).open(&path).unwrap();
    file.write_all(b"1500\t").unwrap();
    drop(file);
    let before = fs::read(&path).unwrap();
    let state = ThermodynamicState::canonical(Quantity::new(310.0, KELVIN)).unwrap();
    let other = FrameTableHeader::new(header().columns().to_vec())
        .unwrap()
        .with_sampling(Sampling::new(state))
        .unwrap();
    let error = append_frame_table(&path, &other, KeepRows::ThroughStep(500)).unwrap_err();
    assert_eq!(error.kind(), FrameTableErrorKind::Mismatch);
    assert_eq!(fs::read(&path).unwrap(), before);

    // A corrupt row leaves it unchanged too.
    let corrupt = String::from_utf8(before.clone())
        .unwrap()
        .replacen("\n500\t", "\n500x\t", 1);
    fs::write(&path, &corrupt).unwrap();
    let error = append_frame_table(&path, &header(), KeepRows::All).unwrap_err();
    assert_eq!(error.kind(), FrameTableErrorKind::Corrupt);
    assert_eq!(fs::read(&path).unwrap(), corrupt.as_bytes());
}

#[test]
fn a_table_without_a_complete_header_is_started_again() {
    let directory = Directory::new();
    let path = directory.path("frames.tsv");
    let straight = FrameTableWriter::new(Vec::new(), header())
        .unwrap()
        .into_inner()
        .unwrap();
    fs::write(&path, &straight[..30]).unwrap();
    let (writer, report) = append_frame_table(&path, &header(), KeepRows::ThroughStep(0)).unwrap();
    assert_eq!(report.kept_rows(), 0);
    assert_eq!(report.last_step(), None);
    assert_eq!(report.dropped_bytes(), 30);
    drop(writer);
    assert_eq!(fs::read(&path).unwrap(), straight);
}

#[test]
fn a_growing_table_is_read_row_by_row_until_it_is_cut() {
    let directory = Directory::new();
    let path = directory.path("frames.tsv");
    let mut writer = create_frame_table(&path, header()).unwrap();
    let mut reader = FrameTableReader::open(&path).unwrap();
    assert!(reader.table().is_empty());
    write_rows(&mut writer, 0..2);
    assert_eq!(reader.refresh().unwrap(), 2);
    assert_eq!(reader.refresh().unwrap(), 0);
    write_rows(&mut writer, 2..5);
    writer.get_mut().write_all(b"2500\t5").unwrap();
    assert_eq!(reader.refresh().unwrap(), 3);
    assert_eq!(reader.table().pending_bytes(), 6);
    assert_eq!(reader.table(), &read_frame_table(&path).unwrap());
    drop(writer);

    // The run continues from its checkpoint at step 1000.
    let (mut writer, _) =
        append_frame_table(&path, &header(), KeepRows::ThroughStep(1_000)).unwrap();
    write_rows(&mut writer, 3..4);
    let before = reader.table().clone();
    let error = reader.refresh().unwrap_err();
    assert_eq!(error.kind(), FrameTableErrorKind::Changed);
    assert_eq!(reader.table(), &before);
    let reopened = FrameTableReader::open(&path).unwrap();
    assert_eq!(reopened.table().steps(), [0, 500, 1000, 1500]);
}

/// A table of `rows` rows 500 steps apart, with a bias in every row.
fn bias_table(rows: u64) -> FrameTable {
    let mut writer = FrameTableWriter::new(Vec::new(), header()).unwrap();
    write_rows(&mut writer, 0..rows);
    read_frame_table_from(writer.into_inner().unwrap().as_slice()).unwrap()
}

/// Geometries of a twelve-atom chain at steps `steps`.
fn frames(steps: &[u64]) -> StructureSet {
    let topology = linear_carbon_topology(12);
    time_ordered(
        Arc::clone(&topology),
        steps.iter().map(|&step| {
            let points = (0..12)
                .map(|atom| Point3::new(0.15 * atom as f64, 0.01 * step as f64 / 500.0, 0.0))
                .collect();
            let mut frame =
                Frame::new(Positions::from_vec(Quantity::new(points, NANOMETER)).unwrap());
            frame.set_step(Some(step));
            frame
                .set_time(Some(Quantity::new(0.002 * step as f64, PICOSECOND)))
                .unwrap();
            frame
        }),
    )
}

#[test]
fn joining_a_table_fills_columns_by_step_and_installs_its_sampling_record() {
    let mut set = frames(&[0, 1_000, 2_000, 2_250]);
    let table = bias_table(5);
    let report = set.join_frames(&table).unwrap();
    assert_eq!((report.matched(), report.unmatched()), (3, 1));
    assert_eq!(
        report.columns(),
        [
            key("potential_energy"),
            key("bias.potential"),
            key("bias.dihedral"),
            key("replica"),
        ]
    );
    // The time, text, and boolean columns stay in the table.
    for skipped in ["time", "stage", "boosted", "step"] {
        assert!(set.columns().get(&key(skipped)).is_none(), "{skipped}");
    }
    let bias = set
        .column_values(&ColumnRef::Key(key("bias.potential")))
        .unwrap();
    assert_eq!(bias.value(), &[Some(0.0), Some(0.2), Some(0.4), None]);
    assert_eq!(set.sampling(), table.header().sampling());
    // The k0 column is all missing in the table, so the set has none and the
    // report leaves it out.
    assert!(set.columns().get(&key("gamd.potential.k0")).is_none());

    // A grown table fills the cells its new rows hold; joining is idempotent.
    let mut grown = set.clone();
    let mut longer = frames(&[0, 1_000, 2_000, 2_250, 2_500]);
    longer.join_frames(&bias_table(5)).unwrap();
    grown.join_frames(&bias_table(4)).unwrap();
    longer.join_frames(&bias_table(7)).unwrap();
    let again = longer.clone();
    longer.join_frames(&bias_table(7)).unwrap();
    assert_eq!(longer.columns(), again.columns());
    assert_eq!(
        longer
            .column_values(&ColumnRef::Key(key("bias.potential")))
            .unwrap()
            .value(),
        &[Some(0.0), Some(0.2), Some(0.4), None, Some(0.5)]
    );

    // A different sampling record is refused and changes nothing.
    let state = ThermodynamicState::canonical(Quantity::new(310.0, KELVIN)).unwrap();
    let other = FrameTableHeader::new(header().columns().to_vec())
        .unwrap()
        .with_sampling(Sampling::new(state))
        .unwrap();
    let mut writer = FrameTableWriter::new(Vec::new(), other).unwrap();
    write_rows(&mut writer, 0..2);
    let other = read_frame_table_from(writer.into_inner().unwrap().as_slice()).unwrap();
    let before = set.clone();
    assert_eq!(
        set.join_frames(&other).unwrap_err(),
        StructureSetError::SamplingMismatch
    );
    assert_eq!(set.columns(), before.columns());
    assert_eq!(set.sampling(), before.sampling());
}

#[test]
fn a_set_without_order_steps_joins_by_its_step_column() {
    let topology = linear_carbon_topology(12);
    let geometry = || Geometry::new(Positions::zeros(topology.atom_count()));
    let mut set =
        StructureSet::from_geometries(Arc::clone(&topology), [geometry(), geometry()]).unwrap();
    assert_eq!(
        set.join_frames(&bias_table(3)).unwrap_err(),
        StructureSetError::Missing(kekule::structure::SetRequirement::Steps)
    );
    set.columns_mut()
        .insert(
            key("step"),
            PropertyColumn::Int(vec![Some(1_000), Some(-1)]),
        )
        .unwrap();
    let report = set.join_frames(&bias_table(3)).unwrap();
    assert_eq!((report.matched(), report.unmatched()), (1, 1));
    set.set_order(Some(Order::Step(vec![0, 500]))).unwrap();
    set.join_frames(&bias_table(3)).unwrap();
    assert_eq!(
        set.column_values(&ColumnRef::Key(key("bias.potential")))
            .unwrap()
            .value(),
        &[Some(0.0), Some(0.1)]
    );
}

#[test]
fn a_set_read_from_a_file_joins_the_table_and_keeps_it_on_refresh() {
    let directory = Directory::new();
    let path = directory.path("run.trr");
    let options = TrajectoryWriteOptions::new(TrajectoryFormat::Trr).with_trr_options(
        TrrWriteOptions::default().with_lambda_policy(TrrLambdaPolicy::RequireZero),
    );
    write_structure_set(&path, &frames(&[0, 1_000, 2_000]), options).unwrap();
    let topology = linear_carbon_topology(12);
    let growing = TrajectoryOpenOptions::default().with_growing(true);
    let mut set = open_indexed_trajectory(&path, topology, growing)
        .map(IndexedFileTrajectoryReader::into_structure_set)
        .unwrap();
    let report = set.join_frames(&bias_table(4)).unwrap();
    assert_eq!(report.matched(), 2);
    assert_eq!(
        set.column_values(&ColumnRef::Key(key("potential_energy")))
            .unwrap()
            .value()
            .iter()
            .map(Option::is_some)
            .collect::<Vec<_>>(),
        [true, true, false]
    );
    let sampling = set.sampling().cloned();
    assert!(sampling.is_some());
    let loaded = StructureSet::from_reader(&set, [2, 0]).unwrap();
    assert_eq!(loaded.sampling(), sampling.as_ref());
    set.join_frames(&bias_table(5)).unwrap();
    assert_eq!(
        set.column_values(&ColumnRef::Key(key("bias.potential")))
            .unwrap()
            .value(),
        &[Some(0.0), Some(0.2), Some(0.4)]
    );
    assert_eq!(set.refresh().unwrap(), 0);
    assert_eq!(set.sampling(), sampling.as_ref());
}

#[test]
fn bias_weights_over_a_growing_file_leave_new_frames_out() {
    let directory = Directory::new();
    let path = directory.path("run.trr");
    let options = TrajectoryWriteOptions::new(TrajectoryFormat::Trr).with_trr_options(
        TrrWriteOptions::default().with_lambda_policy(TrrLambdaPolicy::RequireZero),
    );
    // Step 1500 is before sampling, 3500 has no dihedral bias.
    write_structure_set(
        &path,
        &frames(&[1_500, 2_500, 3_000, 3_500]),
        options.clone(),
    )
    .unwrap();
    let topology = linear_carbon_topology(12);
    let growing = TrajectoryOpenOptions::default().with_growing(true);
    let mut set = open_indexed_trajectory(&path, Arc::clone(&topology), growing)
        .map(IndexedFileTrajectoryReader::into_structure_set)
        .unwrap();
    set.join_frames(&bias_table(12)).unwrap();
    let weights = Weights::from_bias(&set).unwrap().into_weights();
    assert_eq!(weights.samples().collect::<Vec<_>>(), [1, 2]);
    // The run goes on: the file grows by two frames.
    let longer = directory.path("longer.trr");
    write_structure_set(
        &longer,
        &frames(&[1_500, 2_500, 3_000, 3_500, 4_000, 4_500]),
        options,
    )
    .unwrap();
    fs::copy(&longer, &path).unwrap();
    assert_eq!(set.refresh().unwrap(), 2);
    assert_eq!(set.len(), 6);
    // Extended over the grown set, the weights keep their samples.
    let extended = weights.clone().extended_to(set.len()).unwrap();
    assert_eq!(extended.samples().collect::<Vec<_>>(), [1, 2]);
    assert_eq!(extended.log_weight(1), weights.log_weight(1));
    assert_eq!(extended.log_weight(5), None);
}

/// The period of a dihedral in degrees, from −180° to 180°.
fn degrees() -> Period {
    Period::new(Quantity::new(-180.0, DEGREE), Quantity::new(180.0, DEGREE)).unwrap()
}

/// A metadynamics header: two dihedral collective variables, `cv.phi` in
/// degrees and `cv.psi` in radians, both periodic, a distance that is not,
/// and the bias.
fn metad_header() -> FrameTableHeader {
    let radians = Period::new(
        Quantity::new(-std::f64::consts::PI, RADIAN),
        Quantity::new(std::f64::consts::PI, RADIAN),
    )
    .unwrap();
    FrameTableHeader::new(vec![
        ColumnSpec::new(key("cv.phi"), ColumnType::Real(DEGREE)).with_period(degrees()),
        ColumnSpec::new(key("cv.psi"), ColumnType::Real(RADIAN)).with_period(radians),
        ColumnSpec::new(key("cv.d"), ColumnType::Real(NANOMETER)),
        ColumnSpec::new(key("bias"), ColumnType::Real(KILOJOULE_PER_MOLE)),
    ])
    .unwrap()
}

/// Writes metadynamics rows of steps `steps`, 500 apart from 0.
fn write_metad_rows<W: Write>(
    writer: &mut FrameTableWriter<W>,
    steps: impl IntoIterator<Item = u64>,
) {
    let mut row = writer.row();
    for index in steps {
        row.clear();
        row.set_step(500 * index);
        let x = index as f64;
        let real = |value, unit| PropertyValue::Real { value, unit };
        row.set(&key("cv.phi"), real(179.5 - 90.0 * x, DEGREE))
            .unwrap();
        row.set(&key("cv.psi"), real(3.1 - 0.5 * x, RADIAN))
            .unwrap();
        row.set(&key("cv.d"), real(0.3 + 0.01 * x, NANOMETER))
            .unwrap();
        row.set(&key("bias"), kj(0.25 * x)).unwrap();
        writer.write_row(&row).unwrap();
    }
}

#[test]
fn a_table_with_periodic_columns_round_trips_and_continues() {
    let directory = Directory::new();
    let path = directory.path("metad.frames.tsv");
    let header = metad_header();
    let mut writer = create_frame_table(&path, header.clone()).unwrap();
    write_metad_rows(&mut writer, 0..6);
    drop(writer);

    let text = fs::read_to_string(&path).unwrap();
    assert!(text.contains(
        "#column\tcv.d\treal\tnm\n#column\tbias\treal\tkJ/mol\n\
         #periodic\tcv.phi\t-180\t180\n\
         #periodic\tcv.psi\t-3.141592653589793\t3.141592653589793\n"
    ));
    let table = read_frame_table(&path).unwrap();
    assert_eq!(table.header(), &header);
    assert_eq!(table.period(&key("cv.phi")), Some(degrees()));
    assert_eq!(
        table.header().columns()[1].period(),
        header.columns()[1].period()
    );
    assert_eq!(table.period(&key("cv.d")), None);
    assert_eq!(table.period(&key("absent")), None);
    // The values are as written: a period neither wraps nor checks them.
    assert_eq!(real_values(&table, "cv.phi")[5], Some(179.5 - 450.0));

    // A run restarted at step 1500 continues the table under the same
    // header, and the file equals one written straight through.
    let (mut writer, report) =
        append_frame_table(&path, &header, KeepRows::ThroughStep(1_500)).unwrap();
    assert_eq!(report.last_step(), Some(1_500));
    write_metad_rows(&mut writer, 4..6);
    drop(writer);
    assert_eq!(fs::read_to_string(&path).unwrap(), text);

    // The period is part of the header: another period, or none, is a
    // different header and leaves the file unchanged.
    let shifted = Period::new(Quantity::new(0.0, DEGREE), Quantity::new(360.0, DEGREE)).unwrap();
    let mut columns = header.columns().to_vec();
    columns[0] = ColumnSpec::new(key("cv.phi"), ColumnType::Real(DEGREE)).with_period(shifted);
    let other = FrameTableHeader::new(columns.clone()).unwrap();
    columns[0] = ColumnSpec::new(key("cv.phi"), ColumnType::Real(DEGREE));
    let plain = FrameTableHeader::new(columns).unwrap();
    for differs in [other, plain] {
        let error = append_frame_table(&path, &differs, KeepRows::All).unwrap_err();
        assert_eq!(error.kind(), FrameTableErrorKind::Mismatch);
    }
    assert_eq!(fs::read_to_string(&path).unwrap(), text);

    // A growing reader keeps the periods.
    let reader = FrameTableReader::open(&path).unwrap();
    assert_eq!(reader.table().period(&key("cv.phi")), Some(degrees()));
}

#[test]
fn a_reader_that_skips_the_periodic_record_still_reads_every_value() {
    let mut writer = FrameTableWriter::new(Vec::new(), metad_header()).unwrap();
    write_metad_rows(&mut writer, 0..4);
    let text = String::from_utf8(writer.into_inner().unwrap()).unwrap();
    let periodic = read_frame_table_from(text.as_bytes()).unwrap();
    // A reader of today takes `#periodic` as a record it does not know, as
    // this one takes a record of a name it does not know.
    let unknown = text.replace("#periodic\t", "#periodicity\t");
    let skipped = read_frame_table_from(unknown.as_bytes()).unwrap();
    // Without the record at all, the table is the same.
    let without = text
        .lines()
        .filter(|line| !line.starts_with("#periodic\t"))
        .map(|line| format!("{line}\n"))
        .collect::<String>();
    let plain = read_frame_table_from(without.as_bytes()).unwrap();
    assert_eq!(skipped, plain);
    assert_eq!(skipped.steps(), periodic.steps());
    for spec in periodic.header().columns() {
        assert_eq!(skipped.column(spec.key()), periodic.column(spec.key()));
        assert_eq!(skipped.period(spec.key()), None);
    }
    // Fields a newer version adds after a `#periodic` record's are skipped.
    let newer = text.replace("\t-180\t180\n", "\t-180\t180\tnewer\n");
    assert_eq!(read_frame_table_from(newer.as_bytes()).unwrap(), periodic);
}

#[test]
fn a_periodic_record_of_a_column_that_is_not_real_or_of_no_circle_is_corrupt() {
    let text = "#kekule-frames\t1\n#column\tstep\tint\n#column\tphi\treal\tdeg\n\
                #column\tstage\ttext\n#column\tcount\tint\n#column\tflag\tbool\n\
                #periodic\tphi\t-180\t180\nstep\tphi\tstage\tcount\tflag\n\
                0\t1.5\tmd\t3\ttrue\n";
    let table = read_frame_table_from(text.as_bytes()).unwrap();
    assert_eq!(table.period(&key("phi")), Some(degrees()));
    let record_line = 7;
    for record in [
        "#periodic\tstage\t-180\t180",
        "#periodic\tcount\t-180\t180",
        "#periodic\tflag\t0\t1",
        "#periodic\tstep\t0\t1",
        "#periodic\tphi\t180\t180",
        "#periodic\tphi\t180\t-180",
        "#periodic\tphi\t-180\tinf",
        "#periodic\tphi\tNaN\t180",
        "#periodic\tphi\tsouth\t180",
        "#periodic\tphi\t-180",
        "#periodic\tpsi\t-180\t180",
        "#periodic\tnot a key\t-180\t180",
    ] {
        let damaged = text.replacen("#periodic\tphi\t-180\t180", record, 1);
        let error = read_frame_table_from(damaged.as_bytes()).unwrap_err();
        assert_eq!(error.kind(), FrameTableErrorKind::Corrupt, "{record}");
        assert_eq!(error.line(), Some(record_line), "{record}");
        assert_eq!(
            error.to_string(),
            "Line 7 of the frame table is not a valid header record.",
            "{record}"
        );
    }
    // A column has one period.
    let twice = text.replacen(
        "#periodic\tphi\t-180\t180\n",
        "#periodic\tphi\t-180\t180\n#periodic\tphi\t0\t360\n",
        1,
    );
    let error = read_frame_table_from(twice.as_bytes()).unwrap_err();
    assert_eq!(error.kind(), FrameTableErrorKind::Corrupt);
    assert_eq!(error.line(), Some(8));

    // A writer cannot state such a header either.
    let invalid = |spec: ColumnSpec| FrameTableHeader::new(vec![spec]).unwrap_err();
    let error = invalid(ColumnSpec::new(key("count"), ColumnType::Int).with_period(degrees()));
    assert_eq!(error.kind(), FrameTableErrorKind::Invalid);
    assert_eq!(error.column(), Some(&key("count")));
    assert_eq!(
        error.to_string(),
        "The column \"count\" has a period but holds no real numbers."
    );
    let error = invalid(ColumnSpec::new(key("stage"), ColumnType::Text).with_period(degrees()));
    assert_eq!(error.column(), Some(&key("stage")));
    // A period is in its column's unit.
    let error =
        invalid(ColumnSpec::new(key("psi"), ColumnType::Real(RADIAN)).with_period(degrees()));
    assert_eq!(error.kind(), FrameTableErrorKind::Invalid);
    assert_eq!(
        error.to_string(),
        "The period of the column \"psi\" is in another unit than the column."
    );
}

#[test]
fn a_set_joined_from_a_table_reports_its_columns_periods() {
    let mut writer = FrameTableWriter::new(Vec::new(), metad_header()).unwrap();
    write_metad_rows(&mut writer, 0..5);
    let table = read_frame_table_from(writer.into_inner().unwrap().as_slice()).unwrap();
    let mut set = frames(&[0, 1_000, 2_000]);
    set.join_frames(&table).unwrap();
    assert_eq!(set.period(&key("cv.phi")), Some(degrees()));
    assert_eq!(set.period(&key("cv.psi")), table.period(&key("cv.psi")));
    assert_eq!(set.period(&key("cv.d")), None);
    assert_eq!(
        set.periods()
            .iter()
            .map(|(key, _)| key.as_str())
            .collect::<Vec<_>>(),
        ["cv.phi", "cv.psi"]
    );
    // The joined column keeps its period.
    assert!(set
        .columns_mut()
        .insert(key("cv.phi"), PropertyColumn::Int(vec![Some(1); 3]))
        .is_err());

    // Joining a table whose column has no period takes the set's away.
    let mut columns = metad_header().columns().to_vec();
    columns[0] = ColumnSpec::new(key("cv.phi"), ColumnType::Real(DEGREE));
    let mut writer =
        FrameTableWriter::new(Vec::new(), FrameTableHeader::new(columns).unwrap()).unwrap();
    write_metad_rows(&mut writer, 0..5);
    let plain = read_frame_table_from(writer.into_inner().unwrap().as_slice()).unwrap();
    set.join_frames(&plain).unwrap();
    assert_eq!(set.period(&key("cv.phi")), None);
    assert_eq!(set.period(&key("cv.psi")), table.period(&key("cv.psi")));
    set.join_frames(&table).unwrap();
    assert_eq!(set.period(&key("cv.phi")), Some(degrees()));

    // A set in a file joins the table too; loading and refreshing keep the
    // periods.
    let directory = Directory::new();
    let path = directory.path("metad.trr");
    let options = TrajectoryWriteOptions::new(TrajectoryFormat::Trr).with_trr_options(
        TrrWriteOptions::default().with_lambda_policy(TrrLambdaPolicy::RequireZero),
    );
    write_structure_set(&path, &frames(&[0, 1_000]), options).unwrap();
    let growing = TrajectoryOpenOptions::default().with_growing(true);
    let mut file = open_indexed_trajectory(&path, linear_carbon_topology(12), growing)
        .map(IndexedFileTrajectoryReader::into_structure_set)
        .unwrap();
    file.join_frames(&table).unwrap();
    assert_eq!(file.period(&key("cv.phi")), Some(degrees()));
    let loaded = StructureSet::from_reader(&file, [1]).unwrap();
    assert_eq!(loaded.periods(), file.periods());
    assert_eq!(file.refresh().unwrap(), 0);
    assert_eq!(file.period(&key("cv.phi")), Some(degrees()));
}
