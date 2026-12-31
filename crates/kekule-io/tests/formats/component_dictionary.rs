//! Component dictionary files: what they hold, how damage is found, and how
//! readers and writers use their templates.
//!
//! The entries are excerpts of the wwPDB dictionaries (see
//! `fixtures/components/provenance.toml`).

use std::io::{Cursor, Read, Seek, SeekFrom};
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;

use kekule_chem::perception::{Perceived, Perception};
use kekule_core::diagnostics::{DiagnosticKind, Format, FormatError};
use kekule_core::molecule::BondOrder;
use kekule_core::topology::{polymer, AtomIndex, Topology};
use kekule_core::units::Length;
use kekule_io::components::{
    Component, ComponentBondOrder, ComponentCoordinates, ComponentDetails, ComponentDictionary,
    ComponentDictionaryEntry, ComponentDictionaryWriter, ComponentLibrary,
};
use kekule_io::formats::{ConnectivityOptions, StructureInterpretOptions, StructureInterpretation};
use kekule_io::mmcif::{self, MmcifDocument, MmcifWriteOptions};
use kekule_io::pdb::{self, PdbWriteOptions};

use crate::dictionary_contract as contract;
use crate::support::{fixture, issue_containing};

pub(crate) fn document(name: &str) -> MmcifDocument {
    let text = std::fs::read_to_string(fixture("components").join(name)).unwrap();
    mmcif::parse_str(&text, Default::default()).unwrap()
}

/// The excerpt's entries, histidine with its protonation variants.
fn entries() -> Vec<ComponentDictionaryEntry> {
    let variants = document("aa-variants.cif");
    document("components.cif")
        .blocks()
        .iter()
        .map(|block| {
            let mut entry = ComponentDictionaryEntry::from_mmcif_block(block).unwrap();
            if entry.component().id() == "HIS" {
                for variant in variants.blocks() {
                    entry.add_variant_from_mmcif_block(variant).unwrap();
                }
            }
            entry
        })
        .collect()
}

pub(crate) fn file(entries: &[ComponentDictionaryEntry]) -> Vec<u8> {
    let mut writer = ComponentDictionaryWriter::new(Vec::new()).unwrap();
    for entry in entries {
        writer.add(entry).unwrap();
    }
    writer.finish().unwrap()
}

pub(crate) fn open(file: Vec<u8>) -> Result<ComponentDictionary, FormatError> {
    ComponentDictionary::from_reader(Cursor::new(file))
}

fn dictionary() -> Arc<ComponentDictionary> {
    Arc::new(open(file(&entries())).unwrap())
}

#[test]
fn every_entry_reads_back_as_it_was_written() {
    let entries = entries();
    let bytes = file(&entries);
    assert_eq!(bytes, file(&entries));
    let dictionary = open(bytes).unwrap();
    assert_eq!(dictionary.len(), entries.len());
    assert_eq!(
        dictionary.ids().collect::<Vec<_>>(),
        ["A1A0I", "ACN", "BO3", "HIS", "MAN", "SEP", "TRS", "ZN2"]
    );
    for entry in &entries {
        let id = entry.component().id();
        assert_eq!(*dictionary.get(id).unwrap().unwrap(), *entry, "{id}");
    }
    let read = dictionary.entries().collect::<Result<Vec<_>, _>>().unwrap();
    assert_eq!(read, entries);
    assert_eq!(dictionary, *self::dictionary());
}

#[test]
fn components_are_found_by_name_in_any_case() {
    let dictionary = dictionary();
    assert!(dictionary.contains("a1a0i"));
    let entry = dictionary.get("a1a0i").unwrap().unwrap();
    assert_eq!(entry.component().id(), "A1A0I");
    assert!(!dictionary.contains("A1A0"));
    assert!(dictionary.get("XYZ").unwrap().is_none());
    let library = dictionary.library(["sep", "XYZ", "SEP", "HIS"]).unwrap();
    assert_eq!(library.components().count(), 2);
    assert_eq!(library.get("SEP").unwrap().parent_ids(), ["SER"]);
    // Interpretation needs the neutral tautomers, as the bundled library has.
    assert_eq!(library.variants("HIS").count(), 2);
}

#[test]
fn entries_state_what_the_dictionary_does_beside_the_template() {
    let dictionary = dictionary();
    let withdrawn = dictionary.get("ZN2").unwrap().unwrap();
    assert!(withdrawn.details().is_obsolete());
    assert_eq!(withdrawn.details().replaced_by(), ["ZN"]);
    let mannose = dictionary.get("MAN").unwrap().unwrap();
    let details = mannose.details();
    assert_eq!(details.release_status(), Some("REL"));
    assert!(!details.is_obsolete());
    assert_eq!(
        details.synonyms(),
        ["alpha-D-mannose", "D-mannose", "mannose"]
    );
    assert_eq!(
        details.smiles(),
        Some("C([C@@H]1[C@H]([C@@H]([C@@H]([C@H](O1)O)O)O)O)O")
    );
    assert_eq!(details.inchi_key(), Some("WQZGKKKJIJFFOK-PQMKYFCFSA-N"));
    let latest = entries()
        .iter()
        .filter_map(|entry| entry.details().modified().map(str::to_owned))
        .max();
    assert_eq!(Some(dictionary.release().to_owned()), latest);
}

type NamedCharges = Vec<(String, Option<i8>)>;
type NamedBonds = Vec<(String, String, bool)>;

/// The heavy atoms' charges and bond orders of a template.
fn heavy_state(component: &Component) -> (NamedCharges, NamedBonds) {
    let heavy = |index: usize| component.atoms()[index].element().atomic_number() != 1;
    let mut atoms = component
        .atoms()
        .iter()
        .filter(|atom| atom.element().atomic_number() != 1)
        .map(|atom| (atom.name().to_owned(), atom.formal_charge()))
        .collect::<Vec<_>>();
    let mut bonds = component
        .bonds()
        .iter()
        .filter(|bond| bond.atoms().into_iter().all(heavy))
        .map(|bond| {
            let mut names = bond.atoms().map(|index| component.atoms()[index].name());
            names.sort_unstable();
            let double = bond.order() == ComponentBondOrder::Double;
            (names[0].to_owned(), names[1].to_owned(), double)
        })
        .collect::<Vec<_>>();
    atoms.sort();
    bonds.sort();
    (atoms, bonds)
}

#[test]
fn companion_variants_agree_with_the_bundled_ones() {
    let histidine = dictionary().get("HIS").unwrap().unwrap();
    assert_eq!(
        histidine
            .variants()
            .map(|variant| variant.variant().unwrap())
            .collect::<Vec<_>>(),
        ["LFOH_DHD1", "LFOH_DHE2", "LL", "LL_DHD1", "LL_DHE2", "LSN3"]
    );
    let bundled = ComponentLibrary::bundled();
    for (ours, companions) in [
        ("NE2-protonated", "LFOH_DHD1"),
        ("ND1-protonated", "LFOH_DHE2"),
    ] {
        let ours = bundled
            .variants("HIS")
            .find(|variant| variant.variant() == Some(ours))
            .unwrap();
        let companion = histidine.variant(companions).unwrap();
        assert_eq!(heavy_state(ours), heavy_state(companion), "{companions}");
    }
    // An open valence of a residue cut out of its chain is no charge.
    let within = histidine.variant("LL").unwrap();
    assert_eq!(within.atom("N").unwrap().1.formal_charge(), Some(0));
    assert_eq!(within.atom("C").unwrap().1.formal_charge(), Some(0));
    assert_eq!(within.atom("ND1").unwrap().1.formal_charge(), Some(1));
    let terminal = histidine.variant("LSN3").unwrap();
    assert_eq!(terminal.atom("N").unwrap().1.formal_charge(), Some(1));
    assert!(histidine
        .variant("LFOH_DHD1")
        .unwrap()
        .atom("OXT")
        .unwrap()
        .1
        .leaving());
}

#[test]
fn variants_belong_to_their_parent_once() {
    let variants = document("aa-variants.cif");
    let mut entries = entries();
    let error = entries[0]
        .add_variant_from_mmcif_block(&variants.blocks()[0])
        .unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::InvalidReference);
    assert!(error
        .to_string()
        .contains("Component \"HIS_LFOH_DHD1\" is no protonation variant of component \"A1A0I\"."));
    let error = entries[3]
        .add_variant_from_mmcif_block(&variants.blocks()[0])
        .unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Inconsistent);
    assert!(error
        .to_string()
        .contains("Component \"HIS\" repeats variant \"LFOH_DHD1\"."));
}

#[test]
fn a_file_takes_whole_components_in_order() {
    let entries = entries();
    let mut writer = ComponentDictionaryWriter::new(Vec::new()).unwrap();
    writer.add(&entries[1]).unwrap();
    for entry in [&entries[1], &entries[0]] {
        let error = writer.add(entry).unwrap_err();
        assert_eq!(error.kind(), DiagnosticKind::Inconsistent);
        assert!(error.to_string().contains("Sort the entries."), "{error}");
    }
    let variant = entries[3].variant("LL").unwrap().clone();
    let error = writer
        .add(&ComponentDictionaryEntry::new(
            variant,
            ComponentDetails::default(),
        ))
        .unwrap_err();
    assert!(error
        .to_string()
        .contains("Component \"HIS\" is a protonation variant."));
}

/// The first error of opening `file` and reading all of it.
fn failure(file: Vec<u8>) -> Option<FormatError> {
    match open(file) {
        Ok(dictionary) => dictionary.entries().find_map(Result::err),
        Err(error) => Some(error),
    }
}

#[test]
fn every_cut_and_every_damaged_byte_is_found() {
    let bytes = file(&entries()[1..4]);
    assert!(failure(bytes.clone()).is_none());
    for length in 0..bytes.len() {
        let error = failure(bytes[..length].to_vec());
        assert!(error.is_some(), "cut to {length} bytes");
    }
    for index in 0..bytes.len() {
        let mut damaged = bytes.clone();
        damaged[index] ^= 1 << (index % 8);
        let error = failure(damaged).unwrap_or_else(|| panic!("byte {index}"));
        assert_eq!(error.format(), Format::ComponentDictionary);
    }
}

#[test]
fn damage_behind_right_checksums_is_an_error_or_another_entry() {
    let entries = entries();
    let mut read = 0;
    for pair in entries.chunks(2) {
        let bytes = file(pair);
        assert_eq!(contract::check(bytes.clone()), 2);
        // A sample; the fuzz target reaches the rest.
        for index in (12..bytes.len() - 24).step_by(5) {
            let change = [1u8 << (index % 8), 0xFF][index % 2];
            let mut damaged = bytes.clone();
            damaged[index] ^= change;
            contract::seal(&mut damaged);
            read += contract::check(damaged);
        }
    }
    assert!(read > 0);
}

/// The seeds of the `component_dictionary` fuzz target: the path and bytes
/// of each file these tests damage.
fn fuzz_seeds() -> Vec<(PathBuf, Vec<u8>)> {
    let folder = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let folder = folder.join("../../fuzz/corpus/component_dictionary");
    entries()
        .chunks(2)
        .enumerate()
        .map(|(index, pair)| {
            let path = folder.join(format!("v1_excerpt_{index}.kekccd"));
            (path, file(pair))
        })
        .collect()
}

/// `cargo test -p kekule --test formats record_fuzz_seeds -- --ignored`
/// writes the seeds after a change of the format or the excerpts.
#[test]
#[ignore = "writes the fuzz seeds"]
fn record_fuzz_seeds() {
    for (path, bytes) in fuzz_seeds() {
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(path, bytes).unwrap();
    }
}

#[test]
fn the_fuzz_seeds_are_current() {
    for (path, bytes) in fuzz_seeds() {
        assert!(std::fs::read(&path).unwrap() == bytes, "{path:?}");
    }
}

#[test]
fn files_of_other_formats_and_versions_say_so() {
    let bytes = file(&entries()[..1]);
    let error = open(b"data_ATP\n_chem_comp.id ATP\n".to_vec()).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Syntax);
    assert!(error
        .to_string()
        .contains("The input is not a component dictionary."));
    let mut newer = bytes.clone();
    newer[8] = 2;
    let error = open(newer).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Unsupported);
    assert!(error.to_string().contains("Update Kekule to read it."));
    let error = open(bytes[..bytes.len() - 1].to_vec()).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Syntax);
    assert!(error.to_string().contains("The input ends early."));
    let missing = fixture("components").join("no-such-file.kekccd");
    let error = ComponentDictionary::open(missing).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Io);
}

#[test]
fn threads_share_one_dictionary() {
    let dictionary = dictionary();
    let entries = entries();
    std::thread::scope(|scope| {
        for start in 0..4 {
            let (dictionary, entries) = (&dictionary, &entries);
            scope.spawn(move || {
                for index in 0..200 {
                    let entry = &entries[(start + index) % entries.len()];
                    let read = dictionary.get(entry.component().id()).unwrap().unwrap();
                    assert_eq!(*read, *entry);
                }
            });
        }
    });
    let [first, again] = [0, 1].map(|_| dictionary.get("TRS").unwrap().unwrap());
    assert!(Arc::ptr_eq(&first, &again));
}

/// The heavy atoms of a component's ideal model, moved by `offset`.
pub(crate) fn heavy_atoms(
    component: &Component,
    offset: [f64; 3],
) -> Vec<(String, String, [f64; 3])> {
    component
        .atoms()
        .iter()
        .filter(|atom| atom.element().atomic_number() != 1)
        .map(|atom| {
            let point = atom
                .position(ComponentCoordinates::Ideal)
                .unwrap()
                .scaled(Length::from_nm(1.0).as_angstrom());
            (
                atom.name().to_owned(),
                atom.element().symbol().to_owned(),
                [
                    point.x + offset[0],
                    point.y + offset[1],
                    point.z + offset[2],
                ],
            )
        })
        .collect()
}

/// `HETATM` records of one residue without charges.
pub(crate) fn hetatm(
    residue: &str,
    sequence: usize,
    atoms: &[(String, String, [f64; 3])],
) -> String {
    atoms
        .iter()
        .enumerate()
        .map(|(index, (name, element, [x, y, z]))| {
            format!(
                "HETATM{:>5}  {name:<3} {residue:>3} A{sequence:>4}    {x:>8.3}{y:>8.3}{z:>8.3}  1.00  0.00          {element:>2}\n",
                sequence * 100 + index + 1,
            )
        })
        .collect()
}

fn options(connectivity: ConnectivityOptions) -> StructureInterpretOptions {
    StructureInterpretOptions {
        connectivity,
        ..StructureInterpretOptions::default()
    }
}

pub(crate) fn read_pdb(text: &str, connectivity: ConnectivityOptions) -> StructureInterpretation {
    pdb::parse_str(text, Default::default())
        .unwrap()
        .interpret(options(connectivity))
        .unwrap()
}

fn with_dictionary() -> ConnectivityOptions {
    ConnectivityOptions {
        dictionary: Some(dictionary()),
        ..ConnectivityOptions::default()
    }
}

pub(crate) fn name_of(topology: &Topology, atom: AtomIndex) -> String {
    polymer::atom_name(topology, atom).unwrap().to_owned()
}

/// Each atom's name and charge, and each double bond's atom names, sorted.
fn chemistry(result: &StructureInterpretation) -> (Vec<(String, i8)>, Vec<[String; 2]>) {
    let topology = result.topology();
    let mut charges = topology
        .atoms()
        .map(|(atom, chemistry)| (name_of(topology, atom), chemistry.formal_charge()))
        .collect::<Vec<_>>();
    let mut doubles = topology
        .bonds()
        .filter(|(_, bond)| bond.order() == BondOrder::Double)
        .map(|(_, bond)| {
            let mut names = [bond.a(), bond.b()].map(|atom| name_of(topology, atom));
            names.sort();
            names
        })
        .collect::<Vec<_>>();
    charges.sort();
    doubles.sort();
    (charges, doubles)
}

fn charges_of(result: &StructureInterpretation) -> Vec<(String, i8)> {
    let mut charges = chemistry(result).0;
    charges.retain(|&(_, charge)| charge != 0);
    charges
}

fn strings<const N: usize>(names: [&str; N]) -> [String; N] {
    names.map(str::to_owned)
}

#[test]
fn a_dictionary_gives_pdb_residues_their_bond_orders_and_charges() {
    let entry = dictionary().get("SEP").unwrap().unwrap();
    let text = hetatm("SEP", 1, &heavy_atoms(entry.component(), [0.0; 3])) + "END\n";
    let without = read_pdb(&text, ConnectivityOptions::default());
    assert_eq!(chemistry(&without).1, Vec::<[String; 2]>::new());
    let with = read_pdb(&text, with_dictionary());
    let (_, doubles) = chemistry(&with);
    assert_eq!(doubles, [strings(["C", "O"]), strings(["O1P", "P"])]);
    // The acids of a phosphoserine are charged at pH 7, as is the N terminus.
    assert_eq!(
        charges_of(&with),
        [("N", 1), ("O2P", -1), ("O3P", -1), ("OXT", -1)]
            .map(|(name, charge)| (name.to_owned(), charge))
    );
}

/// An `_atom_site` table of one non-polymer residue without a component
/// table, as programs other than the PDB write it.
fn atom_site(residue: &str, atoms: &[(String, String, [f64; 3])]) -> String {
    let mut text = String::from(
        "data_x\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n\
         _atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n\
         _atom_site.label_entity_id\n_atom_site.label_seq_id\n_atom_site.Cartn_x\n\
         _atom_site.Cartn_y\n_atom_site.Cartn_z\n",
    );
    for (index, (name, element, [x, y, z])) in atoms.iter().enumerate() {
        text += &format!(
            "HETATM {} {element} {name} {residue} A 1 . {x:.3} {y:.3} {z:.3}\n",
            index + 1
        );
    }
    text
}

fn read_mmcif(text: &str, connectivity: ConnectivityOptions) -> StructureInterpretation {
    mmcif::parse_str(text, Default::default())
        .unwrap()
        .interpret(options(connectivity))
        .unwrap()
}

#[test]
fn five_character_components_apply_to_mmcif_residues() {
    let entry = dictionary().get("A1A0I").unwrap().unwrap();
    let text = atom_site("A1A0I", &heavy_atoms(entry.component(), [0.0; 3]));
    let without = read_mmcif(&text, ConnectivityOptions::default());
    assert!(chemistry(&without).1.is_empty());
    let with = read_mmcif(&text, with_dictionary());
    // Three of the phenyl ring and two of the tetrazole.
    assert_eq!(chemistry(&with).1.len(), 5);
    assert!(Perception::of(with.structure().topology()).is_ok());
}

#[test]
fn a_dictionary_template_applies_only_to_atoms_it_names() {
    // Someone's own molecule under a name the dictionary defines.
    let entry = dictionary().get("ACN").unwrap().unwrap();
    let mut atoms = heavy_atoms(entry.component(), [0.0; 3]);
    atoms[3].0 = "CX".into();
    let text = hetatm("ACN", 1, &atoms) + "END\n";
    let without = read_pdb(&text, ConnectivityOptions::default());
    let with = read_pdb(&text, with_dictionary());
    assert_eq!(chemistry(&with), chemistry(&without));
    let issues = (with.report().issues.iter())
        .filter(|issue| {
            issue
                .message()
                .starts_with("The Chemical Component Dictionary entry of component ")
                && issue.message().contains(" does not name ")
        })
        .map(ToString::to_string)
        .collect::<Vec<_>>();
    assert_eq!(
        issues,
        [
            "The Chemical Component Dictionary entry of component \"ACN\" does not name atom \
          \"CX\" of author residue \"1\" of chain \"A\" in model \"1\". The residue takes nothing \
          from it."
        ]
    );
}

/// The atoms of an acetone that is an enol: `HO` in place of a hydrogen of
/// `C1`.
fn enol() -> Vec<(String, String, [f64; 3])> {
    let entry = dictionary().get("ACN").unwrap().unwrap();
    let atoms = entry.component().atoms().iter();
    let mut atoms = atoms
        .map(|atom| {
            let point = atom.position(ComponentCoordinates::Ideal).unwrap();
            let point = point.scaled(Length::from_nm(1.0).as_angstrom());
            let element = atom.element().symbol().to_owned();
            (atom.name().to_owned(), element, [point.x, point.y, point.z])
        })
        .collect::<Vec<_>>();
    let place = |name: &str| atoms.iter().position(|atom| atom.0 == name).unwrap();
    let ([carbon, oxygen], moved) = (["C", "O"].map(|name| atoms[place(name)].2), place("H11"));
    let beyond = |axis: usize| oxygen[axis] + (oxygen[axis] - carbon[axis]) * 0.8;
    atoms[moved] = ("HO".to_owned(), "H".to_owned(), [0, 1, 2].map(beyond));
    atoms
}

#[test]
fn a_dictionary_template_never_replaces_the_hydrogens_of_a_model() {
    let text = hetatm("ACN", 1, &enol()) + "END\n";
    let without = read_pdb(&text, ConnectivityOptions::default());
    let with = read_pdb(&text, with_dictionary());
    assert_eq!(with.topology(), without.topology());
    assert_eq!(chemistry(&with), chemistry(&without));
    let mismatch = issue_containing(&with.report().issues, "has no room for the hydrogens");
    assert_eq!(
        mismatch.message(),
        "The Chemical Component Dictionary entry of component \"ACN\" has no room for the \
         hydrogens of atom \"O\" of author residue \"1\" of chain \"A\" in model \"1\". The \
         residue is read without it."
    );
    assert_eq!(mismatch.residues().len(), 1);

    // Writers with the dictionary state what it does not give back.
    let options = PdbWriteOptions {
        dictionary: Some(dictionary()),
        ..PdbWriteOptions::default()
    };
    let (text, _) = pdb::write(with.structure(), options).unwrap();
    let again = read_pdb(&text, with_dictionary());
    assert_eq!(chemistry(&again), chemistry(&with));
    let options = MmcifWriteOptions {
        dictionary: Some(dictionary()),
        ..MmcifWriteOptions::default()
    };
    let (text, _) = mmcif::write([with.structure()], options).unwrap();
    let again = read_mmcif(&text, with_dictionary());
    assert_eq!(chemistry(&again), chemistry(&with));
}

#[test]
fn a_callers_library_and_the_bundled_one_come_before_the_dictionary() {
    let dictionary = dictionary();
    let entry = dictionary.get("ACN").unwrap().unwrap();
    let text = hetatm("ACN", 1, &heavy_atoms(entry.component(), [0.0; 3])) + "END\n";
    // The caller's acetone is an enol.
    let source = std::fs::read_to_string(fixture("components/components.cif")).unwrap();
    let start = source.find("data_ACN").unwrap();
    let end = source.find("data_BO3").unwrap();
    let enol = source[start..end]
        .replace("ACN C  O   DOUB", "ACN C  O   SING")
        .replace("ACN C  C1  SING", "ACN C  C1  DOUB");
    let mut library = ComponentLibrary::new();
    let enol = mmcif::parse_str(&enol, Default::default()).unwrap();
    library.insert(Component::from_mmcif_block(&enol.blocks()[0]).unwrap());
    let read = |options| chemistry(&read_pdb(&text, options)).1;
    let both = ConnectivityOptions {
        components: Some(Arc::new(library)),
        ..with_dictionary()
    };
    assert_eq!(read(both), [strings(["C", "C1"])]);
    assert_eq!(read(with_dictionary()), [strings(["C", "O"])]);

    // Lysozyme-like entries of standard residues read the same.
    let text = std::fs::read_to_string(fixture("pdb/1CRN.pdb")).unwrap();
    let without = read_pdb(&text, ConnectivityOptions::default());
    let with = read_pdb(&text, with_dictionary());
    assert_eq!(with.topology(), without.topology());
    assert_eq!(chemistry(&with), chemistry(&without));
    assert_eq!(with.report(), without.report());
}

/// A file that cannot be read once `failing` is set.
struct Unplugged {
    file: Cursor<Vec<u8>>,
    failing: Arc<AtomicBool>,
}

impl Read for Unplugged {
    fn read(&mut self, buffer: &mut [u8]) -> std::io::Result<usize> {
        if self.failing.load(Ordering::Relaxed) {
            return Err(std::io::Error::other("the drive is gone"));
        }
        self.file.read(buffer)
    }
}

impl Seek for Unplugged {
    fn seek(&mut self, position: SeekFrom) -> std::io::Result<u64> {
        self.file.seek(position)
    }
}

#[test]
fn a_dictionary_that_cannot_be_read_fails_the_interpretation() {
    let failing = Arc::new(AtomicBool::new(false));
    let source = Unplugged {
        file: Cursor::new(file(&entries())),
        failing: Arc::clone(&failing),
    };
    let dictionary = Arc::new(ComponentDictionary::from_reader(source).unwrap());
    let entry = dictionary.get("ACN").unwrap().unwrap();
    let acetone = hetatm("ACN", 1, &heavy_atoms(entry.component(), [0.0; 3])) + "END\n";
    let connectivity = ConnectivityOptions {
        dictionary: Some(dictionary),
        ..ConnectivityOptions::default()
    };
    failing.store(true, Ordering::Relaxed);
    // An entry in memory needs no file.
    read_pdb(&acetone, connectivity.clone());
    let text = acetone.replace("ACN", "TRS");
    let error = pdb::parse_str(&text, Default::default())
        .unwrap()
        .interpret(options(connectivity))
        .unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Io);
    assert!(error
        .to_string()
        .contains("The component dictionary cannot be read."));
    let mut cause = std::error::Error::source(&error);
    let mut innermost = None;
    while let Some(error) = cause {
        innermost = Some(error.to_string());
        cause = error.source();
    }
    assert_eq!(innermost.as_deref(), Some("the drive is gone"));
}

#[test]
fn written_files_leave_out_what_a_dictionary_gives_back() {
    // Acetone has a double bond, and tris a charge.
    let text = [("ACN", 1), ("TRS", 2)].map(|(id, number)| {
        let entry = dictionary().get(id).unwrap().unwrap();
        let offset = [20.0 * number as f64, 0.0, 0.0];
        hetatm(id, number, &heavy_atoms(entry.component(), offset))
    });
    let source = read_pdb(&(text.concat() + "END\n"), with_dictionary());
    let structure = source.structure();

    // PDB files list every bond of `HETATM` residues in any case.
    let options = PdbWriteOptions {
        dictionary: Some(dictionary()),
        ..PdbWriteOptions::default()
    };
    for options in [PdbWriteOptions::default(), options] {
        let (text, _) = pdb::write(structure, options).unwrap();
        assert_eq!(
            chemistry(&read_pdb(&text, with_dictionary())),
            chemistry(&source)
        );
    }

    let options = MmcifWriteOptions {
        dictionary: Some(dictionary()),
        ..MmcifWriteOptions::default()
    };
    for (options, states_bonds) in [(MmcifWriteOptions::default(), true), (options, false)] {
        let (text, _) = mmcif::write([structure], options).unwrap();
        assert_eq!(text.contains("_chem_comp_bond."), states_bonds);
        assert_eq!(
            chemistry(&read_mmcif(&text, with_dictionary())),
            chemistry(&source)
        );
    }
}

/// A serine whose `OG` lies 1.5 Å above atom `target` of `component`, and a
/// `LINK` record that bonds them.
fn bound_to_serine(component: &Component, target: &str) -> String {
    let serine = ComponentLibrary::bundled().get("SER").unwrap();
    let place = |component: &Component, name: &str| {
        heavy_atoms(component, [0.0; 3])
            .into_iter()
            .find(|(atom, ..)| atom == name)
            .unwrap()
            .2
    };
    let oxygen = place(serine, "OG");
    let site = place(component, target);
    let offset = [0, 1, 2].map(|axis| site[axis] - oxygen[axis] + [0.0, 1.5, 0.0][axis]);
    format!(
        "LINK         OG  SER A   1                 {target:<3} {:>3} A   2     1555   1555  1.50  \n{}{}END\n",
        component.id(),
        hetatm("SER", 1, &heavy_atoms(serine, offset)),
        hetatm(component.id(), 2, &heavy_atoms(component, [0.0; 3])),
    )
}

/// The atoms that take another charge than their template's, with that
/// charge, and the bonds that lose an order, by atom name.
pub(crate) type NamedExcess = (Vec<(String, i8)>, Vec<[String; 2]>);

/// What each issue of links exceeding a residue's template names, read
/// back from its message: `Bonds to other residues give … more bonds than
/// its template allows.`, then `Atom "B" (-1) takes that charge.` or
/// `Atoms … take those charges.`, then one `The multiple bond from "C" to
/// "O" loses one order.` per bond.
pub(crate) fn excess(result: &StructureInterpretation) -> Vec<NamedExcess> {
    let excess = |message: &str| {
        let rest = message.strip_prefix("Bonds to other residues give ")?;
        let (_, mut rest) = rest.split_once(" more bonds than its template allows.")?;
        let mut charged = Vec::new();
        for (start, end) in [
            (" Atom ", " takes that charge."),
            (" Atoms ", " take those charges."),
        ] {
            if let Some(list) = rest.strip_prefix(start) {
                let (list, after) = list.split_once(end).expect("a charged-atom sentence");
                // `"B" (-1)`, `"A" (+1) and "B" (-1)` or `"A" (+1), "B" (0), and …`.
                let parts = list.split('"').collect::<Vec<_>>();
                for pair in parts[1..].chunks(2) {
                    let charge = pair[1]
                        .split_once('(')
                        .unwrap()
                        .1
                        .split_once(')')
                        .unwrap()
                        .0;
                    charged.push((pair[0].to_owned(), charge.parse::<i8>().unwrap()));
                }
                rest = after;
            }
        }
        let mut opened = Vec::new();
        while let Some(bond) = rest.strip_prefix(" The multiple bond from \"") {
            let (carbon, bond) = bond.split_once("\" to \"").expect("an opened bond");
            let (end, after) = bond
                .split_once("\" loses one order.")
                .expect("an opened bond");
            opened.push([carbon.to_owned(), end.to_owned()]);
            rest = after;
        }
        assert_eq!(rest, "", "{message}");
        Some((charged, opened))
    };
    (result.report().issues.iter())
        .filter_map(|issue| excess(issue.message()))
        .collect()
}

#[test]
fn a_boronic_acid_bound_to_a_serine_is_a_borate() {
    let entry = dictionary().get("BO3").unwrap().unwrap();
    let text = bound_to_serine(entry.component(), "B");
    let read = read_pdb(&text, with_dictionary());
    assert!(charges_of(&read).contains(&("B".to_owned(), -1)));
    assert_eq!(excess(&read), [(vec![("B".to_owned(), -1)], vec![])]);
    // It reads back from what the writer makes of it.
    let options = PdbWriteOptions {
        dictionary: Some(dictionary()),
        ..PdbWriteOptions::default()
    };
    let (text, _) = pdb::write(read.structure(), options).unwrap();
    assert_eq!(
        chemistry(&read_pdb(&text, with_dictionary())),
        chemistry(&read)
    );
    assert!(Perception::of(read.structure().topology()).is_ok());
}

#[test]
fn a_ketone_bound_to_a_serine_is_a_hemiketal() {
    let entry = dictionary().get("ACN").unwrap().unwrap();
    let text = bound_to_serine(entry.component(), "C");
    let read = read_pdb(&text, with_dictionary());
    // The serine keeps its own carbonyl.
    assert_eq!(chemistry(&read).1, [strings(["C", "O"])]);
    assert_eq!(excess(&read), [(vec![], vec![strings(["C", "O"])])]);
    let options = PdbWriteOptions {
        dictionary: Some(dictionary()),
        ..PdbWriteOptions::default()
    };
    let (text, _) = pdb::write(read.structure(), options).unwrap();
    assert_eq!(
        chemistry(&read_pdb(&text, with_dictionary())),
        chemistry(&read)
    );
    let structure = read.into_structure();
    let perception = Perception::of(structure.topology()).unwrap();
    let topology = Perceived::new(structure.topology(), &perception).unwrap();
    let hydroxyl = topology
        .atom_ids()
        .find(|&atom| {
            name_of(&topology, atom) == "O" && topology.residue_of(atom).unwrap().name() == "ACN"
        })
        .unwrap();
    assert_eq!(topology.total_hydrogens(hydroxyl), Some(1));
}
