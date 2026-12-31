//! What writers make of single values: B factors after their unit conversion,
//! the charges of neutral atoms, and the hydrogen counts of metal donors.
use kekule_core::molecule::ImplicitHydrogens;
use kekule_io::formats::StructureInterpretation;
use kekule_io::{mmcif, pdb};

/// Atoms of PDB entry 1D12: two of a nucleotide, and its sodium ion.
const DC: &str = "\
ATOM      1  O5'  DC A   1       9.479  20.466  23.105  1.00 13.77           O
ATOM      9  N1   DC A   1      11.941  17.733  24.706  1.00  7.92           N
HETATM  175 NA    NA A   9      19.807  14.796   2.528  1.00 35.33          NA
END
";

/// The iron-molybdenum cofactor of PDB entry 3U7Q, chain A, with its own CONECT
/// records.
const ICS: &str = "\
HETATM16204 FE1  ICS A6496      10.018  -7.568  56.109  1.00  5.97          FE
HETATM16205 MO1  ICS A6496      16.132  -5.638  53.306  1.00  5.97          MO
HETATM16206 FE2  ICS A6496      11.990  -5.771  56.166  1.00  5.67          FE
HETATM16207 FE3  ICS A6496      11.277  -6.902  53.853  1.00  5.89          FE
HETATM16208 FE4  ICS A6496      12.528  -8.326  55.692  1.00  5.60          FE
HETATM16209 FE5  ICS A6496      14.820  -7.601  54.671  1.00  5.49          FE
HETATM16210 FE6  ICS A6496      14.226  -5.072  55.094  1.00  5.59          FE
HETATM16211 FE7  ICS A6496      13.550  -6.198  52.849  1.00  5.70          FE
HETATM16212  CX  ICS A6496      13.044  -6.665  54.724  1.00  7.04           C
HETATM16213  S1A ICS A6496      11.719  -7.459  57.646  1.00  5.97           S
HETATM16214  S1B ICS A6496      16.169  -6.043  55.618  1.00  5.53           S
HETATM16215  S2A ICS A6496      10.001  -5.522  55.135  1.00  6.15           S
HETATM16216  S2B ICS A6496      13.162  -3.960  56.628  1.00  5.87           S
HETATM16217  S3A ICS A6496      14.407  -9.544  55.751  1.00  5.69           S
HETATM16218  S3B ICS A6496      14.337  -4.109  53.098  1.00  5.78           S
HETATM16219  S4A ICS A6496      10.718  -8.998  54.467  1.00  6.10           S
HETATM16220  S4B ICS A6496      15.203  -7.626  52.454  1.00  5.79           S
HETATM16221  S5A ICS A6496      11.674  -6.465  51.712  1.00  6.19           S
CONECT16204162131621516219
CONECT1620516214
CONECT162051621816220
CONECT1620616212162131621516216
CONECT1620716212162151621916221
CONECT1620816212162131621716219
CONECT1620916212162141621716220
CONECT1621016212162141621616218
CONECT1621116212162181622016221
CONECT1621216206162071620816209
CONECT162121621016211
CONECT16213162041620616208
CONECT16214162051620916210
CONECT16215162041620616207
CONECT162161620616210
CONECT162171620816209
CONECT16218162051621016211
CONECT16219162041620716208
CONECT16220162051620916211
CONECT162211620716211
END
";

fn read(text: &str) -> StructureInterpretation {
    pdb::parse_str(text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
}

/// The charge columns of each coordinate record.
fn charges(text: &str) -> Vec<&str> {
    text.lines()
        .filter(|line| line.starts_with("ATOM") || line.starts_with("HETATM"))
        .map(|line| line.get(78..).unwrap_or(""))
        .collect()
}

#[test]
fn b_factors_are_written_without_conversion_noise() {
    let source = read(DC);
    let (written, _) = mmcif::write([&source], Default::default()).unwrap();
    let texts = written
        .lines()
        .filter(|line| line.starts_with("ATOM") || line.starts_with("HETATM"))
        .map(|line| line.split_whitespace().nth(14).unwrap())
        .collect::<Vec<_>>();
    assert_eq!(texts, ["13.77", "7.92", "35.33"], "{written}");
    // The text reads back as the value it was written from.
    let read = mmcif::parse_str(&written, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap();
    let factors = |read: &StructureInterpretation| {
        let factors = read.structure().b_factors().unwrap();
        factors.to_vec()
    };
    assert_eq!(factors(&read), factors(&source));
}

#[test]
fn neutral_atoms_leave_the_pdb_charge_columns_blank() {
    let source = read(DC);
    let (written, _) = pdb::write(&source, Default::default()).unwrap();
    assert_eq!(charges(&written), ["", "", "1+"], "{written}");
}

#[test]
fn a_neutral_atom_readers_would_charge_states_its_zero() {
    // The component dictionary charges molybdenum in `4MO`, 4+.
    let text =
        "HETATM    1 MO   4MO A   1       0.000   0.000   0.000  1.00 10.00          MO 0\nEND\n";
    let source = read(text);
    let charge = |read: &StructureInterpretation| {
        read.structure()
            .topology()
            .atoms()
            .next()
            .unwrap()
            .1
            .formal_charge()
    };
    assert_eq!(charge(&source), 0);
    assert_eq!(charge(&read(&text.replace("MO 0", "MO"))), 4);
    let (written, _) = pdb::write(&source, Default::default()).unwrap();
    assert_eq!(charges(&written), ["0"], "{written}");
    assert_eq!(charge(&read(&written)), 0);
}

#[test]
fn a_cluster_without_a_template_writes_the_hydrogen_counts_readers_fix() {
    // The carbide and the sulfides donate to several metals, so the reader
    // fixes them at no hydrogens.
    let source = read(ICS);
    let fixed = |read: &StructureInterpretation| {
        let atoms = read.structure().topology().atoms();
        atoms
            .filter(|(_, atom)| atom.hydrogens() == ImplicitHydrogens::Fixed(0))
            .count()
    };
    assert_eq!(fixed(&source), 10);
    let (written, _) = mmcif::write([&source], Default::default()).unwrap();
    let reread = mmcif::parse_str(&written, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap();
    assert_eq!(fixed(&reread), 10, "{written}");
    let (written, _) = pdb::write(&source, Default::default()).unwrap();
    assert_eq!(fixed(&read(&written)), 10, "{written}");

    // A count no reader gives an atom is still refused.
    let mut editor = source.structure().topology().edit();
    let (iron, atom) = editor.atoms().next().unwrap();
    let hydride = atom.clone().with_hydrogens(ImplicitHydrogens::Fixed(1));
    editor.replace_atom(iron, hydride).unwrap();
    let (topology, map) = editor.finish().unwrap();
    let edited = source.structure().edited(topology, &map, &[]).unwrap();
    assert!(mmcif::write([&edited], Default::default()).is_err());
    assert!(pdb::write(&edited, Default::default()).is_err());
}
