//! Telling structure formats apart by file name and content.

use kekule_native::formats::{detect_structure_format, StructureFormat};

use crate::support::fixture;

fn read(relative: &str) -> Vec<u8> {
    std::fs::read(fixture(relative)).unwrap_or_else(|error| panic!("{relative}: {error}"))
}

#[test]
fn extensions_name_the_format() {
    let cases = [
        ("ligand.smi", StructureFormat::Smiles),
        ("ligand.SMILES", StructureFormat::Smiles),
        ("ligand.mol", StructureFormat::Molfile),
        ("library.sdf", StructureFormat::Sdf),
        ("library.sd", StructureFormat::Sdf),
        ("entry.cif", StructureFormat::Mmcif),
        ("entry.mmcif", StructureFormat::Mmcif),
        ("entry.pdb", StructureFormat::Pdb),
        ("pdb1abc.ent", StructureFormat::Pdb),
        ("frames.xyz", StructureFormat::Xyz),
        ("project/system.kekule", StructureFormat::Native),
    ];
    for (name, format) in cases {
        assert_eq!(detect_structure_format(name, b""), Some(format), "{name}");
    }
    assert_eq!(detect_structure_format("run.xtc", b""), None);
}

#[test]
fn a_cif_file_is_a_component_when_it_has_component_atoms_and_no_atom_sites() {
    let component = read("components/caps.cif");
    assert_eq!(
        detect_structure_format("caps.cif", &component),
        Some(StructureFormat::Component)
    );
    assert_eq!(
        detect_structure_format("", &component),
        Some(StructureFormat::Component)
    );
    let entry = read("mmcif/1CRN.cif");
    assert_eq!(
        detect_structure_format("1CRN.cif", &entry),
        Some(StructureFormat::Mmcif)
    );
}

#[test]
fn content_names_the_format_without_an_extension() {
    let cases = [
        ("mmcif/1CRN.cif", StructureFormat::Mmcif),
        ("pdb/1CRN.pdb", StructureFormat::Pdb),
        ("cip/VS132.sdf", StructureFormat::Sdf),
        (
            "corpus/rdkit-structures/data/atropisomers/BMS-986142.mol",
            StructureFormat::Molfile,
        ),
        ("bond_orders/functional_groups.xyz", StructureFormat::Xyz),
        ("native/v2/topology.kekule", StructureFormat::Native),
    ];
    for (relative, format) in cases {
        let bytes = read(relative);
        assert_eq!(
            detect_structure_format("", &bytes),
            Some(format),
            "{relative}"
        );
        // A few kilobytes are enough.
        let prefix = &bytes[..bytes.len().min(4096)];
        assert_eq!(
            detect_structure_format("pasted", prefix),
            Some(format),
            "{relative}"
        );
    }
}

#[test]
fn a_smiles_line_is_the_last_resort() {
    assert_eq!(
        detect_structure_format("", b"c1ccccc1O phenol\nCCO ethanol\n"),
        Some(StructureFormat::Smiles)
    );
    assert_eq!(detect_structure_format("", b"Not a molecule."), None);
    assert_eq!(detect_structure_format("", b""), None);
    assert_eq!(detect_structure_format("", &[0xff, 0xfe, 0x00, 0x01]), None);
}

#[test]
fn a_prefix_may_cut_a_character() {
    let text = "1\ncomment: \u{e9}t\u{e9}\nO 0 0 0\n".as_bytes();
    let cut = text.iter().position(|&byte| byte == 0xc3).unwrap() + 1;
    assert_eq!(detect_structure_format("", &text[..cut]), None);
    assert_eq!(
        detect_structure_format("", text),
        Some(StructureFormat::Xyz)
    );
}

#[test]
fn format_names_read_back() {
    for format in StructureFormat::ALL {
        assert_eq!(format.name().parse::<StructureFormat>(), Ok(format));
    }
    assert_eq!(StructureFormat::Mmcif.to_string(), "mmCIF");
}
