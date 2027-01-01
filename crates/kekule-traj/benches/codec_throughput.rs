//! Informational trajectory codec throughput, indexing, and random-access run.

use std::error::Error;
use std::hint::black_box;
use std::io::Cursor;
use std::sync::Arc;
use std::time::{Duration, Instant};

use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::molecule::{Atom, Element};
use kekule::structure::{Geometry, Positions, StructureView};
use kekule::topology::Topology;
use kekule::units::Time;
use kekule_traj::io::dcd::{DcdReader, DcdWriteOptions, DcdWriter, IndexedDcdReader};
use kekule_traj::io::trr::{
    IndexedTrrReader, TrrLambdaPolicy, TrrReadOptions, TrrReader, TrrWriteOptions, TrrWriter,
};
use kekule_traj::io::xtc::{IndexedXtcReader, XtcReader, XtcWriter};
use kekule_traj::io::xyz::{IndexedXyzReader, XyzReader, XyzWriter};
use kekule_traj::io::{TrajectoryIoLimits, TrajectoryOpenOptions, TrajectoryWriteOptions};
use kekule_traj::TrajectoryFormat;
use kekule_traj::{SeekableTrajectoryReader, TrajectoryReader, TrajectoryWriter};

#[derive(Clone, Copy)]
struct Profile {
    name: &'static str,
    atoms: usize,
    frames: usize,
    passes: usize,
    random_reads: usize,
}

fn main() -> Result<(), Box<dyn Error>> {
    println!(
        "informational only; target={}-{}; parallelism={}",
        std::env::consts::OS,
        std::env::consts::ARCH,
        std::thread::available_parallelism()?.get()
    );
    println!(
        "| codec | profile | atoms | frames | MiB | sequential frames/s | sequential MiB/s | index ms | index KiB | random us/frame | writer MiB/s |"
    );
    println!("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|");
    for profile in [
        Profile {
            name: "small",
            atoms: 64,
            frames: 256,
            passes: 5,
            random_reads: 256,
        },
        Profile {
            name: "large",
            atoms: 4096,
            frames: 32,
            passes: 3,
            random_reads: 64,
        },
        Profile {
            name: "high-frame",
            atoms: 1,
            frames: 100_000,
            passes: 1,
            random_reads: 1_000,
        },
    ] {
        benchmark_xyz(profile)?;
        benchmark_dcd(profile)?;
        benchmark_trr(profile)?;
        benchmark_xtc(profile)?;
    }
    Ok(())
}

fn benchmark_xyz(profile: Profile) -> Result<(), Box<dyn Error>> {
    let topology = topology(profile.atoms)?;
    let bytes = encode_xyz(&topology, profile.frames)?;
    let writer_start = Instant::now();
    for _ in 0..profile.passes {
        black_box(encode_xyz(&topology, profile.frames)?);
    }
    let writer_elapsed = writer_start.elapsed();
    benchmark_readers(
        "XYZ",
        profile,
        &bytes,
        writer_elapsed,
        || {
            XyzReader::new_with(
                Cursor::new(bytes.as_slice()),
                Arc::clone(&topology),
                &TrajectoryOpenOptions {
                    limits: TrajectoryIoLimits::default(),
                    source_label: Some("bench.xyz".into()),
                    ..Default::default()
                },
            )
            .expect("benchmark XYZ reader")
        },
        || {
            IndexedXyzReader::new_with(
                Cursor::new(bytes.as_slice()),
                Arc::clone(&topology),
                &TrajectoryOpenOptions {
                    limits: TrajectoryIoLimits::default(),
                    source_label: Some("bench.xyz".into()),
                    ..Default::default()
                },
            )
            .expect("benchmark XYZ index")
        },
    )
}

fn benchmark_dcd(profile: Profile) -> Result<(), Box<dyn Error>> {
    let topology = topology(profile.atoms)?;
    let bytes = encode_dcd(&topology, profile.frames)?;
    let writer_start = Instant::now();
    for _ in 0..profile.passes {
        black_box(encode_dcd(&topology, profile.frames)?);
    }
    let writer_elapsed = writer_start.elapsed();
    benchmark_readers(
        "DCD",
        profile,
        &bytes,
        writer_elapsed,
        || {
            DcdReader::new_with(
                Cursor::new(bytes.as_slice()),
                Arc::clone(&topology),
                &TrajectoryOpenOptions {
                    limits: TrajectoryIoLimits::default(),
                    source_label: Some("bench.dcd".into()),
                    ..Default::default()
                },
            )
            .expect("benchmark DCD reader")
        },
        || {
            IndexedDcdReader::new_with(
                Cursor::new(bytes.as_slice()),
                Arc::clone(&topology),
                &TrajectoryOpenOptions {
                    limits: TrajectoryIoLimits::default(),
                    source_label: Some("bench.dcd".into()),
                    ..Default::default()
                },
            )
            .expect("benchmark DCD index")
        },
    )
}

fn benchmark_trr(profile: Profile) -> Result<(), Box<dyn Error>> {
    let topology = topology(profile.atoms)?;
    let bytes = encode_trr(&topology, profile.frames)?;
    let writer_start = Instant::now();
    for _ in 0..profile.passes {
        black_box(encode_trr(&topology, profile.frames)?);
    }
    let writer_elapsed = writer_start.elapsed();
    benchmark_readers(
        "TRR-f32",
        profile,
        &bytes,
        writer_elapsed,
        || {
            TrrReader::new_with(
                Cursor::new(bytes.as_slice()),
                Arc::clone(&topology),
                &TrajectoryOpenOptions {
                    limits: TrajectoryIoLimits::default(),
                    source_label: Some("bench.trr".into()),
                    ..TrajectoryOpenOptions::from(TrrReadOptions {
                        lambda_policy: TrrLambdaPolicy::RequireZero,
                        ..Default::default()
                    })
                },
            )
            .expect("benchmark TRR reader")
        },
        || {
            IndexedTrrReader::new_with(
                Cursor::new(bytes.as_slice()),
                Arc::clone(&topology),
                &TrajectoryOpenOptions {
                    limits: TrajectoryIoLimits::default(),
                    source_label: Some("bench.trr".into()),
                    ..TrajectoryOpenOptions::from(TrrReadOptions {
                        lambda_policy: TrrLambdaPolicy::RequireZero,
                        ..Default::default()
                    })
                },
            )
            .expect("benchmark TRR index")
        },
    )
}

fn benchmark_xtc(profile: Profile) -> Result<(), Box<dyn Error>> {
    let topology = topology(profile.atoms)?;
    let bytes = encode_xtc(&topology, profile.frames)?;
    let writer_start = Instant::now();
    for _ in 0..profile.passes {
        black_box(encode_xtc(&topology, profile.frames)?);
    }
    let writer_elapsed = writer_start.elapsed();
    benchmark_readers(
        "XTC-0.001nm",
        profile,
        &bytes,
        writer_elapsed,
        || {
            XtcReader::new_with(
                Cursor::new(bytes.as_slice()),
                Arc::clone(&topology),
                &TrajectoryOpenOptions {
                    limits: TrajectoryIoLimits::default(),
                    source_label: Some("bench.xtc".into()),
                    ..Default::default()
                },
            )
            .expect("benchmark XTC reader")
        },
        || {
            IndexedXtcReader::new_with(
                Cursor::new(bytes.as_slice()),
                Arc::clone(&topology),
                &TrajectoryOpenOptions {
                    limits: TrajectoryIoLimits::default(),
                    source_label: Some("bench.xtc".into()),
                    ..Default::default()
                },
            )
            .expect("benchmark XTC index")
        },
    )
}

#[allow(clippy::too_many_arguments)]
fn benchmark_readers<Sequential, Indexed, MakeSequential, MakeIndexed>(
    codec: &str,
    profile: Profile,
    bytes: &[u8],
    writer_elapsed: Duration,
    mut make_sequential: MakeSequential,
    mut make_indexed: MakeIndexed,
) -> Result<(), Box<dyn Error>>
where
    Sequential: TrajectoryReader,
    Indexed: SeekableTrajectoryReader,
    MakeSequential: FnMut() -> Sequential,
    MakeIndexed: FnMut() -> Indexed,
{
    let mut destination = Geometry::default();
    let sequential_start = Instant::now();
    let mut decoded_frames = 0_usize;
    for _ in 0..profile.passes {
        let mut reader = make_sequential();
        while reader.read_next(&mut destination)? {
            decoded_frames += 1;
            black_box(&destination);
        }
    }
    let sequential_elapsed = sequential_start.elapsed();

    let index_start = Instant::now();
    for _ in 0..profile.passes {
        let reader = make_indexed();
        black_box(reader.frame_count());
    }
    let index_elapsed = index_start.elapsed();

    let mut indexed = make_indexed();
    let random_start = Instant::now();
    let mut state = 0x9e37_79b9_u64;
    for _ in 0..profile.random_reads {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1);
        let index = (state % profile.frames as u64) as usize;
        indexed.read_frame(index, &mut destination)?;
        black_box(&destination);
    }
    let random_elapsed = random_start.elapsed();

    let mib = bytes.len() as f64 / (1024.0 * 1024.0);
    let sequential_seconds = sequential_elapsed.as_secs_f64();
    let writer_seconds = writer_elapsed.as_secs_f64();
    println!(
        "| {codec} | {} | {} | {} | {:.3} | {:.0} | {:.1} | {:.3} | {:.3} | {:.2} | {:.1} |",
        profile.name,
        profile.atoms,
        profile.frames,
        mib,
        decoded_frames as f64 / sequential_seconds,
        mib * profile.passes as f64 / sequential_seconds,
        index_elapsed.as_secs_f64() * 1000.0 / profile.passes as f64,
        profile.frames as f64 * std::mem::size_of::<u64>() as f64 / 1024.0,
        random_elapsed.as_secs_f64() * 1_000_000.0 / profile.random_reads as f64,
        mib * profile.passes as f64 / writer_seconds,
    );
    Ok(())
}

fn topology(atom_count: usize) -> Result<Arc<Topology>, Box<dyn Error>> {
    let mut editor = kekule::topology::TopologyEditor::new();
    let carbon = Element::from_symbol("C").expect("carbon is a built-in element");
    let mut previous = None;
    for _ in 0..atom_count {
        let atom = editor.add_atom(Atom::new(carbon))?;
        if let Some(parent) = previous {
            editor.add_bond(parent, atom, kekule::molecule::BondOrder::Single)?;
        }
        previous = Some(atom);
    }
    Ok(Arc::new(editor.finish()?.0))
}

fn positions(topology: &Topology) -> Vec<Point3> {
    (0..topology.atom_count())
        .map(|index| {
            let index = index as f64;
            Point3::new(
                (index % 97.0) * 0.001,
                (index % 89.0) * 0.001,
                (index % 83.0) * 0.001,
            )
        })
        .collect()
}

fn base_frame(topology: &Arc<Topology>) -> Result<Geometry, Box<dyn Error>> {
    Ok(Geometry::new(Positions::from_nm(positions(topology))?))
}

fn dynamic_frame(topology: &Arc<Topology>) -> Result<Geometry, Box<dyn Error>> {
    let mut frame = base_frame(topology)?;
    frame.set_cell(Some(PeriodicCell::new(
        [
            Vector3::new(5.0, 0.0, 0.0),
            Vector3::new(0.2, 5.1, 0.0),
            Vector3::new(0.1, 0.3, 5.2),
        ],
        [true; 3],
    )?));
    frame.set_step(Some(0));
    frame.set_time(Some(Time::from_ps(0.0)))?;
    Ok(frame)
}

fn encode_xyz(topology: &Arc<Topology>, frames: usize) -> Result<Vec<u8>, Box<dyn Error>> {
    let mut writer = XyzWriter::new_with(
        Cursor::new(Vec::new()),
        Arc::clone(topology),
        None,
        &TrajectoryWriteOptions {
            source_label: Some("bench.xyz".into()),
            ..TrajectoryWriteOptions::new(TrajectoryFormat::Xyz)
        },
    )?;
    let frame = base_frame(topology)?;
    for _ in 0..frames {
        writer.write_frame(StructureView::new(topology, &frame)?)?;
    }
    Ok(writer.finish()?.into_inner())
}

fn encode_dcd(topology: &Arc<Topology>, frames: usize) -> Result<Vec<u8>, Box<dyn Error>> {
    let mut writer = DcdWriter::new_with(
        Cursor::new(Vec::new()),
        Arc::clone(topology),
        &TrajectoryWriteOptions {
            source_label: Some("bench.dcd".into()),
            ..TrajectoryWriteOptions::from(DcdWriteOptions {
                start_step: 0,
                step_interval: 1,
                ..Default::default()
            })
        },
    )?;
    let mut frame = base_frame(topology)?;
    for index in 0..frames {
        frame.set_step(Some(index as u64));
        writer.write_frame(StructureView::new(topology, &frame)?)?;
    }
    Ok(writer.finish()?.into_inner())
}

fn encode_trr(topology: &Arc<Topology>, frames: usize) -> Result<Vec<u8>, Box<dyn Error>> {
    let mut writer = TrrWriter::new_with(
        Cursor::new(Vec::new()),
        Arc::clone(topology),
        &TrajectoryWriteOptions {
            source_label: Some("bench.trr".into()),
            ..TrajectoryWriteOptions::from(TrrWriteOptions {
                lambda_policy: TrrLambdaPolicy::RequireZero,
                ..Default::default()
            })
        },
    )?;
    let mut frame = dynamic_frame(topology)?;
    for index in 0..frames {
        frame.set_step(Some(index as u64));
        frame.set_time(Some(Time::from_ps(index as f64 * 0.002)))?;
        writer.write_frame(StructureView::new(topology, &frame)?)?;
    }
    Ok(writer.finish()?.into_inner())
}

fn encode_xtc(topology: &Arc<Topology>, frames: usize) -> Result<Vec<u8>, Box<dyn Error>> {
    let mut writer = XtcWriter::new_with(
        Cursor::new(Vec::new()),
        Arc::clone(topology),
        &TrajectoryWriteOptions {
            source_label: Some("bench.xtc".into()),
            ..TrajectoryWriteOptions::new(TrajectoryFormat::Xtc)
        },
    )?;
    let mut frame = dynamic_frame(topology)?;
    for index in 0..frames {
        frame.set_step(Some(index as u64));
        frame.set_time(Some(Time::from_ps(index as f64 * 0.002)))?;
        writer.write_frame(StructureView::new(topology, &frame)?)?;
    }
    Ok(writer.finish()?.into_inner())
}
