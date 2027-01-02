//! Bond orders of mmCIF and PDB residues without a template, perceived from
//! their coordinates when the caller asks for it.
use kekule_core::diagnostics::Issue;
use kekule_core::molecule::{BondOrder, Element};
use kekule_io::interpretation::{
    ConnectivityOptions, StructureInterpretOptions, StructureInterpretation,
};
use kekule_io::mmcif;

use crate::support::{self, read_smiles, CoordinateCase};

/// A minimal block of `HETATM` records, after the categories in `extra`.
/// Each row is `element name component asym x y z`.
fn block(rows: &[String], extra: &str) -> String {
    let mut text = format!(
        "data_test\n{extra}loop_\n_atom_site.group_PDB\n_atom_site.id\n\
         _atom_site.type_symbol\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n\
         _atom_site.label_asym_id\n_atom_site.label_seq_id\n_atom_site.Cartn_x\n\
         _atom_site.Cartn_y\n_atom_site.Cartn_z\n"
    );
    for (index, row) in rows.iter().enumerate() {
        let mut fields = row.split(' ');
        let mut field = || fields.next().unwrap();
        let (element, name, component, asym) = (field(), field(), field(), field());
        let rest = fields.collect::<Vec<_>>().join(" ");
        text.push_str(&format!(
            "HETATM {} {element} {name} {component} {asym} 1 {rest}\n",
            index + 1
        ));
    }
    text
}

/// The atoms of a fixture molecule as rows of [`block`], named by element
/// and place, in residue `component` of chain `asym`.
fn rows(case: &CoordinateCase, hydrogens: bool, component: &str, asym: &str) -> Vec<String> {
    case.atoms
        .iter()
        .enumerate()
        .filter(|(_, (element, _))| hydrogens || element != "H")
        .map(|(index, (element, [x, y, z]))| {
            format!(
                "{element} {element}{} {component} {asym} {x:.3} {y:.3} {z:.3}",
                index + 1
            )
        })
        .collect()
}

fn perceiving() -> StructureInterpretOptions {
    StructureInterpretOptions {
        connectivity: ConnectivityOptions {
            perceive_bond_orders: true,
            ..ConnectivityOptions::default()
        },
        ..StructureInterpretOptions::default()
    }
}

fn interpret(text: &str, options: StructureInterpretOptions) -> StructureInterpretation {
    mmcif::parse(text)
        .unwrap()
        .interpret_with(&options)
        .unwrap()
}

/// The canonical SMILES of the molecules, sorted and joined by dots.
fn molecules(result: &StructureInterpretation) -> String {
    let mut parts = result
        .topology()
        .molecules()
        .map(|molecule| support::stated_hydrogen_smiles(&molecule.to_topology().0))
        .collect::<Vec<_>>();
    parts.sort();
    parts.join(".")
}

fn canonical(source: &str) -> String {
    support::stated_hydrogen_smiles(&read_smiles(source).unwrap())
}

/// The issues that say a residue takes its bond orders from its coordinates.
fn perceived(result: &StructureInterpretation) -> Vec<&Issue> {
    result
        .report()
        .issues
        .iter()
        .filter(|issue| Perceived::of(issue).is_some())
        .collect()
}

/// What an issue of [`perceived`] says: `<residue> (component "LIG") takes
/// its bond orders from its coordinates: 1 multiple bond, charged "O3" (-1).`,
/// then the atoms without a valence and the other readings.
#[derive(Debug)]
struct Perceived {
    component_id: String,
    multiple_bonds: usize,
    /// The charged atoms as listed, such as `"O3" (-1)`; empty without any.
    charged_atoms: String,
    /// The sentences after the first.
    rest: String,
}

impl Perceived {
    fn of(issue: &Issue) -> Option<Self> {
        let (head, tail) =
            (issue.message()).split_once(") takes its bond orders from its coordinates: ")?;
        let (_, component_id) = head.rsplit_once("(component \"")?;
        let component_id = component_id.strip_suffix('"')?;
        let (count, tail) = tail.split_once(" multiple bond")?;
        let tail = tail.strip_prefix('s').unwrap_or(tail);
        let (charged_atoms, rest) = tail.split_once('.')?;
        let charged_atoms = match charged_atoms {
            "" => "",
            charged => charged.strip_prefix(", charged ")?,
        };
        Some(Self {
            component_id: component_id.to_owned(),
            multiple_bonds: count.parse().ok()?,
            charged_atoms: charged_atoms.to_owned(),
            rest: rest.to_owned(),
        })
    }

    /// Whether every atom has a valence its element allows.
    fn resolved(&self) -> bool {
        !self.rest.contains(" no valence.")
    }
}

#[test]
fn residues_without_a_template_keep_single_bonds_unless_perception_is_asked_for() {
    let aspirin = support::coordinate_case("aspirin");
    let text = block(&rows(&aspirin, false, "LIG", "A"), "");

    let unperceived = interpret(&text, Default::default());
    assert!(perceived(&unperceived).is_empty());
    let single = |result: &StructureInterpretation| {
        result
            .topology()
            .bonds()
            .filter(|(_, bond)| bond.order() == BondOrder::Single)
            .count()
    };
    assert_eq!(single(&unperceived), 13);

    let result = interpret(&text, perceiving());
    assert_eq!(molecules(&result), canonical(&aspirin.drawn));
    assert_eq!(single(&result), 8);
    // The issue follows the one that reports the residue's unknown orders.
    let issues = &result.report().issues;
    let place = issues
        .iter()
        .position(|issue| {
            (issue.message()).contains(") has no template or bond table. Its bonds come from atom")
        })
        .unwrap();
    let issue = &issues[place + 1];
    let Some(found) = Perceived::of(issue) else {
        panic!("{issue:?}");
    };
    assert_eq!(found.component_id, "LIG");
    assert_eq!(found.multiple_bonds, 5);
    assert!(found.charged_atoms.is_empty());
    assert!(found.resolved());
    assert_eq!(issue.residues().len(), 1);
    let text = issue.to_string();
    let expected = "Residue 1 of chain \"A\" in model \"1\" (component \"LIG\") takes its bond \
                    orders from its coordinates: 5 multiple bonds.";
    // Then nothing, or the number of other readings nearly as plausible.
    let alternatives = text
        .strip_prefix(expected)
        .unwrap_or_else(|| panic!("{text}"));
    assert!(
        alternatives.is_empty()
            || alternatives == " 1 other reading is nearly as plausible."
            || (alternatives.starts_with(' ')
                && alternatives.ends_with(" other readings are nearly as plausible.")),
        "{text}"
    );
}

#[test]
fn explicit_hydrogens_decide_charges() {
    let acetate = support::coordinate_case("acetate");
    let result = interpret(&block(&rows(&acetate, true, "LIG", "A"), ""), perceiving());
    assert_eq!(molecules(&result), canonical("CC(=O)[O-]"));
    let [issue] = perceived(&result)[..] else {
        panic!("{:?}", perceived(&result));
    };
    let found = Perceived::of(issue).unwrap();
    assert_eq!(found.multiple_bonds, 1);
    // One atom, an oxygen, with charge -1.
    let charged = &found.charged_atoms;
    assert!(!charged.contains(" and "), "{charged}");
    assert!(charged.starts_with("\"O"), "{charged}");
    assert!(charged.ends_with("\" (-1)"), "{charged}");

    // Without them the group is the neutral acid.
    let result = interpret(&block(&rows(&acetate, false, "LIG", "A"), ""), perceiving());
    assert_eq!(molecules(&result), canonical("CC(=O)O"));
}

#[test]
fn residues_with_a_template_are_left_alone() {
    // A water and an alanine beside the ligand.
    let mut all = rows(&support::coordinate_case("acetone"), false, "LIG", "A");
    all.push("O O HOH B 20.000 0.000 0.000".to_owned());
    all.extend(
        [
            "N N ALA C 30.000 0.000 0.000",
            "C CA ALA C 31.458 0.000 0.000",
            "C C ALA C 32.009 1.420 0.000",
            "O O ALA C 31.250 2.390 0.000",
            "C CB ALA C 31.990 -0.770 -1.210",
        ]
        .map(str::to_owned),
    );
    let text = block(&all, "");
    let result = interpret(&text, perceiving());
    let issues = perceived(&result);
    assert_eq!(issues.len(), 1, "{issues:?}");
    assert_eq!(Perceived::of(issues[0]).unwrap().component_id, "LIG");
    // The other residues read as they do without the option: the ligand is
    // the molecule of four atoms.
    let unperceived = interpret(&text, Default::default());
    let others = |result: &StructureInterpretation| {
        result
            .topology()
            .molecules()
            .filter(|molecule| molecule.atom_count() != 4)
            .map(|molecule| molecule.to_topology().0)
            .collect::<Vec<_>>()
    };
    assert_eq!(others(&result), others(&unperceived));
    assert_eq!(others(&result).len(), 2);
    let ligand = result
        .topology()
        .molecules()
        .find(|molecule| molecule.atom_count() == 4)
        .unwrap()
        .to_topology()
        .0;
    assert_eq!(
        support::stated_hydrogen_smiles(&ligand),
        canonical("CC(C)=O")
    );
}

#[test]
fn bonds_to_other_residues_keep_their_order_and_count_as_valence() {
    // N-methylacetamide as two residues that a covalent link joins: an
    // acetyl and a methylamine.
    let amide = support::coordinate_case("n_methylacetamide");
    let heavy = amide
        .atoms
        .iter()
        .filter(|(element, _)| element != "H")
        .collect::<Vec<_>>();
    // Atom order of the SMILES `CNC(C)=O`.
    let names = [
        ("C", "C1", "NMX", "B"),
        ("N", "N1", "NMX", "B"),
        ("C", "C2", "ACX", "A"),
        ("C", "C3", "ACX", "A"),
        ("O", "O1", "ACX", "A"),
    ];
    let all = heavy
        .iter()
        .zip(names)
        .map(
            |((element, [x, y, z]), (expected, name, component, asym))| {
                assert_eq!(element, expected);
                format!("{element} {name} {component} {asym} {x:.3} {y:.3} {z:.3}")
            },
        )
        .collect::<Vec<_>>();
    let link = "loop_\n_struct_conn.id\n_struct_conn.conn_type_id\n\
                _struct_conn.ptnr1_label_asym_id\n_struct_conn.ptnr1_label_comp_id\n\
                _struct_conn.ptnr1_label_atom_id\n_struct_conn.ptnr1_label_seq_id\n\
                _struct_conn.ptnr2_label_asym_id\n_struct_conn.ptnr2_label_comp_id\n\
                _struct_conn.ptnr2_label_atom_id\n_struct_conn.ptnr2_label_seq_id\n\
                covale1 covale A ACX C2 1 B NMX N1 1\n";
    let result = interpret(&block(&all, link), perceiving());
    assert_eq!(molecules(&result), canonical("CNC(C)=O"));
    let issues = perceived(&result);
    assert_eq!(issues.len(), 2, "{issues:?}");
    let multiple = issues
        .iter()
        .map(|issue| {
            let found = Perceived::of(issue).unwrap();
            assert!(found.resolved());
            (found.component_id, found.multiple_bonds)
        })
        .collect::<Vec<_>>();
    assert!(multiple.contains(&("ACX".to_owned(), 1)));
    assert!(multiple.contains(&("NMX".to_owned(), 0)));
}

#[test]
fn an_order_that_a_record_states_outranks_the_coordinates() {
    // N-methylacetamide as one residue whose bonds are listed. The record of
    // the carbonyl states a single bond; the others state no order.
    let amide = support::coordinate_case("n_methylacetamide");
    // Atom order of the SMILES `CNC(C)=O`.
    let names = ["C1", "N1", "C2", "C3", "O1"];
    let all = amide
        .atoms
        .iter()
        .filter(|(element, _)| element != "H")
        .zip(names)
        .map(|((element, [x, y, z]), name)| format!("{element} {name} LIG A {x:.3} {y:.3} {z:.3}"))
        .collect::<Vec<_>>();
    let listed = |carbonyl: &str| {
        format!(
            "loop_\n_struct_conn.id\n_struct_conn.conn_type_id\n\
             _struct_conn.ptnr1_label_asym_id\n_struct_conn.ptnr1_label_comp_id\n\
             _struct_conn.ptnr1_label_atom_id\n_struct_conn.ptnr1_label_seq_id\n\
             _struct_conn.ptnr2_label_asym_id\n_struct_conn.ptnr2_label_comp_id\n\
             _struct_conn.ptnr2_label_atom_id\n_struct_conn.ptnr2_label_seq_id\n\
             _struct_conn.pdbx_value_order\n\
             covale1 covale A LIG C1 1 A LIG N1 1 ?\n\
             covale2 covale A LIG N1 1 A LIG C2 1 ?\n\
             covale3 covale A LIG C2 1 A LIG C3 1 ?\n\
             covale4 covale A LIG C2 1 A LIG O1 1 {carbonyl}\n"
        )
    };
    let carbonyl = |result: &StructureInterpretation| {
        let topology = result.topology();
        let molecule = topology.molecules().next().unwrap();
        let oxygen = *molecule
            .atom_indices()
            .iter()
            .find(|&&atom| topology.atom(atom).unwrap().element() == Element::O)
            .unwrap();
        molecule
            .bond_indices()
            .iter()
            .map(|&bond| topology.bond(bond).unwrap())
            .find(|bond| bond.a() == oxygen || bond.b() == oxygen)
            .map(|bond| bond.order())
            .unwrap()
    };

    // Unstated, the carbonyl is read from the coordinates.
    let free = interpret(&block(&all, &listed("?")), perceiving());
    assert_eq!(carbonyl(&free), BondOrder::Double);
    assert_eq!(molecules(&free), canonical("CNC(C)=O"));

    // Stated, it stays as the record gives it, and the rest is still read.
    let stated = interpret(&block(&all, &listed("sing")), perceiving());
    assert_eq!(carbonyl(&stated), BondOrder::Single);
    assert_eq!(perceived(&stated).len(), 1);
}

#[test]
fn a_residue_reads_as_the_same_atoms_do_alone() {
    // Every functional group of the fixture, as a residue without a
    // template: the charges that residues take from their bonds do not
    // disturb the perceived ones.
    let mut wrong = Vec::new();
    let cases = support::coordinate_cases()
        .into_iter()
        .filter(|case| case.atoms.len() <= 40);
    for case in cases {
        for (hydrogens, expected) in [(true, &case.drawn), (false, &case.heavy)] {
            let text = block(&rows(&case, hydrogens, "LIG", "A"), "");
            let found = molecules(&interpret(&text, perceiving()));
            let expected = canonical(expected);
            if found != expected {
                wrong.push(format!(
                    "{} (hydrogens: {hydrogens}): {found}, not {expected}",
                    case.name
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
