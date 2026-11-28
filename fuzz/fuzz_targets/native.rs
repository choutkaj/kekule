#![no_main]
use kekule::molecule::Molecule;
use kekule::molfile::{MolfileWriteOptions, MolfileWriteVersion};
use kekule::native::{self, NativeObject, NativeReadOptions, NativeWriteOptions};
use kekule::smiles::SmilesWriteOptions;
use kekule::stereo::{cip, cleanup, StereoSearchOptions};
use kekule::topology::Topology;
use libfuzzer_sys::fuzz_target;

fn encode(object: &NativeObject) -> Option<Vec<u8>> {
    let options = NativeWriteOptions::default();
    let bytes = match object {
        NativeObject::Molecule(value) => native::write(value.as_ref(), options),
        NativeObject::Topology(value) => native::write(value, options),
        NativeObject::Structure(value) => native::write(value, options),
        NativeObject::StructureInterpretation(value) => native::write(value.as_ref(), options),
        NativeObject::StructureSet(value) => native::write(value, options),
        NativeObject::StructureSetInterpretation(value) => native::write(value.as_ref(), options),
        NativeObject::StructureSetDescription(value) => native::write(value.as_ref(), options),
        NativeObject::Weights(value) => native::write(value.as_ref(), options),
        NativeObject::Clustering(value) => native::write(value.as_ref(), options),
        _ => return None,
    };
    Some(bytes.expect("a decoded object encodes"))
}

/// The topology of a decoded object, if it has one.
fn topology(object: &NativeObject) -> Option<&Topology> {
    Some(match object {
        NativeObject::Topology(value) => value,
        NativeObject::Structure(value) => value.topology(),
        NativeObject::StructureInterpretation(value) => value.structure().topology(),
        NativeObject::StructureSet(value) => value.topology(),
        NativeObject::StructureSetInterpretation(value) => value.structure_set().topology(),
        NativeObject::StructureSetDescription(value) => value.topology(),
        _ => return None,
    })
}

/// Sends a restored molecule through the paths that read its chemistry. A
/// restored molecule may break rules that publication enforces today, and
/// none of these paths may panic on it.
fn exercise(molecule: &Molecule) {
    let _ = kekule::smiles::write(molecule, SmilesWriteOptions::isomeric());
    for version in [MolfileWriteVersion::V2000, MolfileWriteVersion::V3000] {
        let _ = kekule::molfile::write(
            molecule,
            MolfileWriteOptions::default().with_version(version),
        );
    }
    let _ = cleanup::detect_stereo_candidates(molecule, StereoSearchOptions::default());
    let mut perceived = molecule.clone();
    if perceived.perceive().is_ok() {
        let _ = cip::assign_cip_descriptors(&mut perceived, Default::default());
        let _ = kekule::smiles::write(&perceived, SmilesWriteOptions::isomeric());
    }
    let mut editor = molecule.clone().into_editor();
    let _ = cleanup::cleanup_stereo(&mut editor, StereoSearchOptions::default());
    let _ = editor.finish();
}

fuzz_target!(|data: &[u8]| {
    let options = NativeReadOptions::default()
        .with_max_input_bytes(1 << 16)
        .expect("positive fuzz bounds")
        .with_max_atoms(4096)
        .expect("positive fuzz bounds")
        .with_max_bonds(8192)
        .expect("positive fuzz bounds")
        .with_max_items(256)
        .expect("positive fuzz bounds")
        .with_max_string_bytes(256)
        .expect("positive fuzz bounds");
    let mut input = data;
    let Ok(object) = native::read(&mut input, options) else {
        return;
    };
    // A decoded object is valid: it encodes, decodes again, and reaches a
    // fixed point, since equal values encode to equal bytes.
    let Some(bytes) = encode(&object) else {
        return;
    };
    let again = native::read(bytes.as_slice(), NativeReadOptions::default())
        .expect("an encoded object decodes");
    assert!(
        encode(&again).as_ref() == Some(&bytes),
        "re-encoding is not a fixed point"
    );
    match &object {
        NativeObject::Molecule(molecule) => exercise(molecule),
        object => {
            for definition in topology(object).into_iter().flat_map(Topology::definitions) {
                exercise(definition.molecule());
            }
        }
    }
});
