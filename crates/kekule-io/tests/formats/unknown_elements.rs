//! Atoms the wwPDB marks with the element symbol `X`.

use kekule_core::diagnostics::Severity;
use kekule_io::formats::{
    StructureInterpretOptions, StructureInterpretation, StructureSetInterpretOptions,
    UnknownElementPolicy,
};

/// Atoms of PDB entry 5PTI: two of alanine 58, the unknown one, and a water
/// oxygen. The CONECT record is added.
const PDB: &str = "\
ATOM    899  N   ALA A  58      21.533  15.450 -14.175  1.00 46.32           N
ATOM    900  CA  ALA A  58      20.058  15.148 -14.143  1.00 46.11           C
HETATM  916  UNK UNX A 324      23.599  13.195  -7.043  1.00 45.42           X
HETATM  917  O   DOD A  80      23.194  15.839   8.222  0.40 22.37           O
CONECT  916  917
END
";

const MMCIF: &str = "data_5PTI
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
ATOM 899 N N . ALA A 58 21.533 15.450 -14.175 58 A 1
ATOM 900 C CA . ALA A 58 20.058 15.148 -14.143 58 A 1
HETATM 915 X UNK . UNX C . 23.599 13.195 -7.043 324 A 1
HETATM 916 O O . DOD D . 23.194 15.839 8.222 80 A 1
";

fn omit() -> StructureInterpretOptions {
    StructureInterpretOptions {
        unknown_elements: UnknownElementPolicy::Omit,
        ..StructureInterpretOptions::default()
    }
}

fn check(read: &StructureInterpretation, line: usize) {
    assert_eq!(read.structure().atom_count(), 3);
    let names = read
        .structure()
        .topology()
        .residues()
        .map(|residue| residue.name().to_owned())
        .collect::<Vec<_>>();
    assert_eq!(names, ["ALA", "DOD"]);
    let omitted = read
        .report()
        .issues
        .iter()
        .filter(|issue| {
            issue
                .message()
                .contains("has an unknown element and is not read.")
        })
        .inspect(|issue| assert_eq!(issue.severity(), Severity::Warning))
        .map(ToString::to_string)
        .collect::<Vec<_>>();
    assert_eq!(
        omitted,
        [format!(
            "Atom \"UNK\" at line {line} has an unknown element and is not read. \
             The atom is in author residue \"324\" of chain \"A\" in model \"1\"."
        )]
    );
}

#[test]
fn atoms_of_unknown_elements_are_left_out_on_request() {
    let pdb = kekule_io::pdb::parse_str(PDB, Default::default()).unwrap();
    assert_eq!(
        pdb.interpret(Default::default()).unwrap_err().message(),
        "The element symbol \"X\" is unknown."
    );
    let read = pdb.interpret(omit()).unwrap();
    check(&read, 3);
    // The bond that named the atom is reported, not dropped.
    assert!(read
        .report()
        .issues
        .iter()
        .any(|issue| issue.message().starts_with("Partner ")
            && issue.message().contains(" is not found.")));

    let mmcif = kekule_io::mmcif::parse_str(MMCIF, Default::default()).unwrap();
    assert!(mmcif.interpret(Default::default()).is_err());
    check(&mmcif.interpret(omit()).unwrap(), 19);

    let set = StructureSetInterpretOptions::default();
    assert!(mmcif.interpret_structure_set(set.clone()).is_err());
    let set = StructureSetInterpretOptions {
        unknown_elements: UnknownElementPolicy::Omit,
        ..set
    };
    for read in [
        mmcif.interpret_structure_set(set.clone()).unwrap(),
        pdb.interpret_structure_set(set).unwrap(),
    ] {
        assert_eq!(read.structure_set().topology().atom_count(), 3);
    }
}

#[test]
fn only_the_unknown_symbol_is_left_out() {
    let garbled = PDB.replace("           X", "          Xx");
    let error = kekule_io::pdb::parse_str(&garbled, Default::default())
        .unwrap()
        .interpret(omit())
        .unwrap_err();
    assert_eq!(error.message(), "The element symbol \"Xx\" is unknown.");

    let alone = PDB
        .lines()
        .filter(|line| line.contains("UNX"))
        .collect::<Vec<_>>()
        .join("\n");
    let error = kekule_io::pdb::parse_str(&alone, Default::default())
        .unwrap()
        .interpret(omit())
        .unwrap_err();
    assert_eq!(error.message(), "No atom has a known element.");
}
