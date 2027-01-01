#![no_main]
use kekule::mmcif::MmcifBlockSource;
use kekule::molfile::{MolfileWriteOptions, MolfileWriteVersion};
use kekule::native::{self, NativeObject, NativeReadOptions};
use kekule::pdb::PdbSource;
use kekule::perception::Perception;
use kekule::smiles::SmilesWriteOptions;
use kekule::stereo::{cip, cleanup};
use kekule::structure::{Positions, Structure};
use kekule::topology::Topology;
use libfuzzer_sys::fuzz_target;

fn encode(object: &NativeObject) -> Option<Vec<u8>> {
    let bytes = match object {
        NativeObject::Topology(value) => native::write(value.as_ref()),
        NativeObject::Structure(value) => native::write(value.as_ref()),
        NativeObject::SourcedStructure(value) => native::write(value.as_ref()),
        NativeObject::StructureSet(value) => native::write(value.as_ref()),
        NativeObject::SourcedStructureSet(value) => native::write(value.as_ref()),
        NativeObject::MultiTopologySet(value) => native::write(value.as_ref()),
    };
    Some(bytes.expect("a decoded object encodes"))
}

/// The topology of a decoded object, if it has one.
fn topology(object: &NativeObject) -> Option<&Topology> {
    Some(match object {
        NativeObject::Topology(value) => value,
        NativeObject::Structure(value) => value.topology(),
        NativeObject::SourcedStructure(value) => value.structure().topology(),
        NativeObject::StructureSet(value) => value.topology(),
        NativeObject::SourcedStructureSet(value) => value.structure_set().topology(),
        NativeObject::MultiTopologySet(value) => &value.topologies()[0],
    })
}

/// Sends a restored topology through the paths that read its chemistry. A
/// restored topology may break rules that publication enforces today, and
/// none of these paths may panic on it.
fn exercise(molecule: &Topology) {
    let _ = kekule::smiles::write_with(molecule, &SmilesWriteOptions::isomeric());
    let _ = kekule::smiles::write_with(molecule, &SmilesWriteOptions::canonical());
    for version in [MolfileWriteVersion::V2000, MolfileWriteVersion::V3000] {
        let _ = kekule::molfile::write_with(
            molecule,
            &MolfileWriteOptions {
                version,
                ..MolfileWriteOptions::default()
            },
        );
    }
    let _ = cleanup::detect_stereo_candidates(molecule);
    if let Ok(mut perception) = Perception::perceive(molecule) {
        let _ = cip::assign_cip_descriptors(molecule, &mut perception);
        let perceived = (molecule, &perception);
        let _ = kekule::smiles::write_with(perceived, &SmilesWriteOptions::isomeric());
        let _ = kekule::smiles::write_with(perceived, &SmilesWriteOptions::canonical());
    }
    let _ = cleanup::cleanup_stereo(molecule);
}

/// Sends a restored topology through perception and an editor round trip.
fn exercise_topology(topology: &Topology) {
    let _ = Perception::perceive(topology);
    let _ = topology.edit().finish();
}

/// Writes a restored topology without coordinates at the origin, since the
/// writers need coordinates.
fn write_at_origin(topology: &Topology) {
    let positions = Positions::zeros(topology.atom_count());
    if let Ok(structure) = Structure::new(topology.clone(), positions) {
        write_structure(&structure);
    }
}

/// Writes a restored structure or structure set as mmCIF and PDB.
fn write_structure<'a, S>(source: S)
where
    S: Copy + Into<MmcifBlockSource<'a>> + Into<PdbSource<'a>>,
{
    let _ = kekule::mmcif::write([source]);
    let _ = kekule::pdb::write(source);
}

fuzz_target!(|data: &[u8]| {
    let options = NativeReadOptions {
        max_input_bytes: 1 << 16,
        max_atoms: 4096,
        max_bonds: 8192,
        max_items: 256,
        max_string_bytes: 256,
    };
    let mut input = data;
    let Ok(object) = native::read_with(&mut input, &options) else {
        return;
    };
    // A decoded object is valid: it encodes, decodes again, and reaches a
    // fixed point, since equal values encode to equal bytes.
    let Some(bytes) = encode(&object) else {
        return;
    };
    let again = native::read(bytes.as_slice()).expect("an encoded object decodes");
    assert!(
        encode(&again).as_ref() == Some(&bytes),
        "re-encoding is not a fixed point"
    );
    if let Some(topology) = topology(&object) {
        exercise(topology);
    }
    match &object {
        NativeObject::Structure(value) => write_structure(value.as_ref()),
        NativeObject::SourcedStructure(value) => write_structure(value.as_ref()),
        NativeObject::StructureSet(value) => write_structure(value.as_ref()),
        NativeObject::SourcedStructureSet(value) => write_structure(value.as_ref()),
        NativeObject::Topology(value) => write_at_origin(value),
        NativeObject::MultiTopologySet(value) => {
            for topology in &value.topologies()[1..] {
                exercise(topology);
            }
        }
    }
    if let Some(topology) = topology(&object) {
        exercise_topology(topology);
    }
});
