//! Charges and protonation of templated residues: hydrogens decide where the
//! model has them, the usual pH 7 states where it has none, and every
//! difference from the template or the source is reported.

use kekule::components::{ComponentBondOrder, ComponentLibrary};
use kekule::hydrogens::AddHydrogensOptions;
use kekule::macromolecular::{
    BondEvidence, SourceResidueId, SourceResiduePosition, StructureInterpretation,
};
use kekule::mmcif;
use kekule::molecule::BondOrder;
use kekule::structure::Structure;
use kekule::topology::{AtomSelection, AtomView};
use std::collections::BTreeMap;

/// One atom-site row.
#[derive(Clone)]
pub(super) struct Site {
    pub(super) element: String,
    pub(super) name: String,
    pub(super) component: String,
    pub(super) asym: String,
    pub(super) sequence: i32,
    pub(super) point: [f64; 3],
    pub(super) occupancy: Option<f64>,
    pub(super) charge: Option<i8>,
}

impl Site {
    fn occupancy(mut self, occupancy: f64) -> Self {
        self.occupancy = Some(occupancy);
        self
    }
}

/// Sets the stated charge of the named site.
fn state_charge(sites: &mut [Site], name: &str, charge: i8) {
    sites
        .iter_mut()
        .find(|site| site.name == name)
        .unwrap()
        .charge = Some(charge);
}

/// The atoms of a bundled template at its ideal coordinates, moved by
/// `offset`, as residue `sequence` of chain `asym`.
pub(super) fn residue_sites(
    component: &str,
    asym: &str,
    sequence: i32,
    offset: [f64; 3],
) -> Vec<Site> {
    let path = format!(
        "{}/data/components/{component}.cif",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(path).unwrap();
    let ideal = text
        .lines()
        .filter(|line| line.starts_with("_chem_comp_atom."))
        .position(|line| line.trim_end() == "_chem_comp_atom.pdbx_model_Cartn_x_ideal")
        .unwrap();
    text.lines()
        .filter_map(|line| {
            let fields = line.split_whitespace().collect::<Vec<_>>();
            if fields.len() < ideal + 3 || fields[0] != component {
                return None;
            }
            let coordinate = |index: usize| fields[index].parse::<f64>().ok();
            let point = [
                coordinate(ideal)? + offset[0],
                coordinate(ideal + 1)? + offset[1],
                coordinate(ideal + 2)? + offset[2],
            ];
            Some(Site {
                element: fields[3].to_owned(),
                name: fields[1].trim_matches('"').to_owned(),
                component: component.to_owned(),
                asym: asym.to_owned(),
                sequence,
                point,
                occupancy: None,
                charge: None,
            })
        })
        .collect()
}

pub(super) fn sites(component: &str) -> Vec<Site> {
    residue_sites(component, "A", 1, [0.0; 3])
}

pub(super) fn without(sites: Vec<Site>, names: &[&str]) -> Vec<Site> {
    sites
        .into_iter()
        .filter(|site| !names.contains(&site.name.as_str()))
        .collect()
}

pub(super) fn heavy(sites: Vec<Site>) -> Vec<Site> {
    sites
        .into_iter()
        .filter(|site| site.element != "H")
        .collect()
}

fn site<'a>(sites: &'a [Site], name: &str) -> &'a Site {
    sites.iter().find(|site| site.name == name).unwrap()
}

pub(super) fn point(sites: &[Site], name: &str) -> [f64; 3] {
    site(sites, name).point
}

/// A hydrogen named `name` on `anchor`, 0.97 Å from it away from `away`.
pub(super) fn hydrogen(sites: &[Site], name: &str, anchor: &str, away: &str) -> Site {
    let (a, b) = (point(sites, anchor), point(sites, away));
    let direction = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let length = direction
        .iter()
        .map(|value| value * value)
        .sum::<f64>()
        .sqrt();
    let anchor_site = site(sites, anchor);
    Site {
        element: "H".to_owned(),
        name: name.to_owned(),
        point: [0, 1, 2].map(|axis| a[axis] + 0.97 * direction[axis] / length),
        ..anchor_site.clone()
    }
}

pub(super) fn block(sites: &[Site], extra: &str) -> String {
    let mut text = format!(
        "data_test\n{extra}\nloop_\n_atom_site.group_PDB\n_atom_site.id\n\
         _atom_site.type_symbol\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n\
         _atom_site.label_asym_id\n_atom_site.label_seq_id\n_atom_site.Cartn_x\n\
         _atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n\
         _atom_site.pdbx_formal_charge\n"
    );
    for (index, site) in sites.iter().enumerate() {
        let optional = |value: Option<String>| value.unwrap_or_else(|| "?".to_owned());
        text.push_str(&format!(
            "ATOM {} {} \"{}\" {} {} {} {:.3} {:.3} {:.3} {} {}\n",
            index + 1,
            site.element,
            site.name,
            site.component,
            site.asym,
            // A ligand has no sequence position.
            if site.sequence == 0 {
                ".".to_owned()
            } else {
                site.sequence.to_string()
            },
            site.point[0],
            site.point[1],
            site.point[2],
            optional(site.occupancy.map(|value| format!("{value:.2}"))),
            optional(site.charge.map(|value| value.to_string())),
        ));
    }
    text
}

pub(super) fn read(sites: &[Site], extra: &str) -> StructureInterpretation {
    mmcif::parse_str(&block(sites, extra), Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
}

/// The messages of issues other than the entity types these minimal blocks
/// always lack.
fn issues(result: &StructureInterpretation) -> Vec<String> {
    result
        .report()
        .issues()
        .iter()
        .map(|issue| issue.message().to_owned())
        .filter(|message| !message.contains(" has no entity type."))
        .collect()
}

fn has_issue(result: &StructureInterpretation, matches: impl Fn(&str) -> bool) -> bool {
    issues(result).iter().any(|message| matches(message))
}

/// Atom names in double quotes, listed as a message lists them.
fn quoted(names: &[&str]) -> String {
    let names = names
        .iter()
        .map(|name| format!("{name:?}"))
        .collect::<Vec<_>>();
    match names.as_slice() {
        [] => String::new(),
        [only] => only.clone(),
        [rest @ .., last] => format!("{} and {last}", rest.join(", ")),
    }
}

/// The residue as a noun phrase that starts a sentence.
fn capitalized(residue: &SourceResidueId) -> String {
    let text = residue.to_string();
    let mut characters = text.chars();
    characters
        .next()
        .map(|first| first.to_uppercase().chain(characters).collect())
        .unwrap_or_default()
}

/// The message of heteroatoms of a residue that lack hydrogens.
fn hydrogens_missing(residue: &SourceResidueId, component: &str, atoms: &[&str]) -> String {
    let (noun, pronoun) = if atoms.len() == 1 {
        ("atom", "It takes")
    } else {
        ("atoms", "They take")
    };
    format!(
        "{} (component {component:?}) lacks hydrogens on {noun} {}. {pronoun} hydrogens by \
         valence.",
        capitalized(residue),
        quoted(atoms)
    )
}

/// Whether a message says heteroatoms of a residue lack hydrogens.
fn is_hydrogens_missing(message: &str) -> bool {
    message.contains(") lacks hydrogens on ")
}

/// The message of the components of the residues that took an assumed
/// protonation, each with its number of residues.
fn protonation_assumed(components: &[(&str, usize)]) -> String {
    let residues = components.iter().map(|(_, count)| count).sum::<usize>();
    let (counted, take) = if residues == 1 {
        ("1 residue has".to_owned(), "It takes its")
    } else {
        (format!("{residues} residues have"), "They take their")
    };
    let counts = components
        .iter()
        .map(|(component, count)| format!("{component:?} ({count})"))
        .collect::<Vec<_>>();
    let listed = match counts.as_slice() {
        [only] => only.clone(),
        [rest @ .., last] => format!("{} and {last}", rest.join(", ")),
        [] => String::new(),
    };
    format!(
        "{counted} no hydrogens on heteroatoms. {take} assumed protonation: {listed}. Acid \
         groups take their state at pH 7, and residues of polymer templates their usual one. \
         Other ligands take nothing else."
    )
}

/// Whether a message says residues took an assumed protonation.
fn is_protonation_assumed(message: &str) -> bool {
    message.contains(" no hydrogens on heteroatoms. ")
}

/// Whether a message says the hydrogens of a residue differ from its
/// template.
fn is_protonation_from_hydrogens(message: &str) -> bool {
    message.starts_with("The hydrogens of ") && message.contains(") differ from its template.")
}

/// Whether a message says a stated charge was kept or rejected.
fn is_stated_charge(message: &str) -> bool {
    message.starts_with("Atom ") && message.contains(") states charge ")
}

/// Whether a message says a stated charge was rejected.
fn is_stated_charge_rejected(message: &str) -> bool {
    is_stated_charge(message) && message.contains(", which no hydrogen count it can have holds.")
}

/// The message with each residue named by its place, as `residue 75`,
/// where it names it by its author number, as `author residue "75"`: the
/// PDB and mmCIF readers then name the residues of these entries alike.
fn label_named(message: &str) -> String {
    let mut text = String::new();
    let mut rest = message;
    while let Some((before, after)) = rest.split_once("author residue \"") {
        let (number, after) = after.split_once('"').unwrap();
        text.push_str(before);
        text.push_str("residue ");
        text.push_str(number);
        rest = after;
    }
    text.push_str(rest);
    text
}

/// Nonzero formal charges as `(chain, atom name, charge)`.
fn charges(result: &StructureInterpretation) -> Vec<(String, String, i8)> {
    let topology = result.structure().topology();
    result
        .provenance()
        .instances()
        .iter()
        .flat_map(|instance| instance.atoms())
        .filter_map(|atom| {
            let charge = topology
                .instance(atom.atom().instance())
                .unwrap()
                .molecule()
                .atom(atom.atom().atom())
                .unwrap()
                .formal_charge();
            (charge != 0).then(|| {
                (
                    atom.asym_id().to_owned(),
                    atom.atom_name().to_owned(),
                    charge,
                )
            })
        })
        .collect()
}

fn charged(rows: &[(&str, &str, i8)]) -> Vec<(String, String, i8)> {
    rows.iter()
        .map(|&(chain, name, charge)| (chain.to_owned(), name.to_owned(), charge))
        .collect()
}

/// The total hydrogens of each named atom of chain `asym` after perception.
fn hydrogens(result: &StructureInterpretation, asym: &str, name: &str) -> usize {
    let mut structure = result.structure().clone();
    structure.perceive().unwrap();
    let atom = result
        .provenance()
        .instances()
        .iter()
        .flat_map(|instance| instance.atoms())
        .find(|atom| atom.asym_id() == asym && atom.atom_name() == name)
        .unwrap()
        .atom();
    structure
        .topology()
        .instance(atom.instance())
        .unwrap()
        .molecule()
        .total_hydrogens(atom.atom())
        .unwrap()
}

/// The order and evidence of the bond between two atoms of chain `asym`.
fn bond(
    result: &StructureInterpretation,
    asym: &str,
    a: &str,
    b: &str,
) -> (BondOrder, BondEvidence) {
    let find = |name: &str| {
        result
            .provenance()
            .instances()
            .iter()
            .flat_map(|instance| instance.atoms())
            .find(|atom| atom.asym_id() == asym && atom.atom_name() == name)
            .unwrap()
            .atom()
    };
    let (left, right) = (find(a), find(b));
    let evidence = result
        .report()
        .bonds()
        .iter()
        .find(|bond| bond.atoms() == [left, right] || bond.atoms() == [right, left])
        .unwrap_or_else(|| panic!("{a} and {b} are bonded"))
        .evidence()
        .clone();
    let molecule = result
        .structure()
        .topology()
        .instance(left.instance())
        .unwrap()
        .molecule();
    let order = molecule
        .bond(molecule.bond_between(left.atom(), right.atom()).unwrap())
        .unwrap()
        .order();
    (order, evidence)
}

fn residue(asym: &str, sequence: i32) -> SourceResidueId {
    SourceResidueId::from_parts("1", asym, SourceResiduePosition::Label(sequence), None)
}

#[test]
fn a_five_prime_hydroxyl_hydrogen_fills_the_absent_phosphorus() {
    // A 5'-terminal nucleotide without its phosphate, as crystal structures
    // of DNA model it: HO5' takes the place of P on O5'.
    let mut rows = without(sites("DA"), &["OP3", "P", "OP1", "OP2", "HOP3", "HOP2"]);
    rows.push(hydrogen(&rows, "HO5'", "O5'", "C5'"));
    let result = read(&rows, "");
    assert_eq!(charges(&result), []);
    assert_eq!(
        bond(&result, "A", "HO5'", "O5'").1,
        BondEvidence::HydrogenName
    );
    assert_eq!(issues(&result), Vec::<String>::new());
}

#[test]
fn hydrogens_missing_from_nitrogen_and_alcohols_are_reported_not_charged() {
    // A residue whose amine hydrogens and hydroxyl hydrogen are not modelled.
    let rows = without(sites("THR"), &["H", "H2", "HG1"]);
    let result = read(&rows, "");
    assert_eq!(charges(&result), []);
    assert_eq!(hydrogens(&result, "A", "N"), 2);
    assert_eq!(hydrogens(&result, "A", "OG1"), 1);
    assert_eq!(
        issues(&result),
        [hydrogens_missing(&residue("A", 1), "THR", &["N", "OG1"])]
    );
    // An acid's missing hydrogen is its deprotonation.
    let acid = read(&without(sites("ASP"), &["HD2"]), "");
    assert_eq!(charges(&acid), charged(&[("A", "OD2", -1)]));
}

#[test]
fn terminal_hydrogens_bond_by_name() {
    for terminal in [["H1", "H2", "H3"], ["HT1", "HT2", "HT3"]] {
        let mut rows = without(sites("GLY"), &["H", "H2", "HXT"]);
        for name in terminal {
            rows.push(hydrogen(&rows, name, "N", "CA"));
        }
        let result = read(&rows, "");
        assert_eq!(
            charges(&result),
            charged(&[("A", "N", 1), ("A", "OXT", -1)]),
            "{terminal:?}"
        );
        assert!(
            !has_issue(&result, |message| message
                .contains(" has no stated bond. It is bonded to ")),
            "{terminal:?}"
        );
    }
}

#[test]
fn terminal_hydrogen_names_keep_the_fixed_counts_a_reader_gives() {
    // Glycine without OXT, with H1-H3 on N: no template names H1 or H3, yet
    // a reader fixes C at no hydrogen again, so the mmCIF writer writes it.
    let mut rows = without(sites("GLY"), &["H", "H2", "OXT", "HXT"]);
    for name in ["H1", "H2", "H3"] {
        rows.push(hydrogen(&rows, name, "N", "CA"));
    }
    let result = read(&rows, "");
    let carbon = |result: &StructureInterpretation| {
        let mut structure = result.structure().clone();
        structure.perceive().unwrap();
        let atom = result
            .provenance()
            .instances()
            .iter()
            .flat_map(|instance| instance.atoms())
            .find(|atom| atom.atom_name() == "C")
            .unwrap()
            .atom();
        structure
            .topology()
            .instance(atom.instance())
            .unwrap()
            .molecule()
            .total_hydrogens(atom.atom())
            .unwrap()
    };
    assert_eq!(carbon(&result), 0);
    let (text, report) = mmcif::write([&result], Default::default()).unwrap();
    assert!(report.omissions().is_empty(), "{report:?}");
    let reread = read_mmcif(&text);
    assert_eq!(carbon(&reread), 0);
    assert_eq!(charges(&reread), charges(&result));
}

#[test]
fn unknown_template_charges_are_reported() {
    for (component, atoms) in [
        ("HEM", vec!["FE"]),
        ("SF4", vec!["FE1", "FE2", "FE3", "FE4"]),
    ] {
        let result = read(&heavy(sites(component)), "");
        let (noun, pronoun) = if atoms.len() == 1 {
            ("atom", "It is")
        } else {
            ("atoms", "They are")
        };
        let expected = format!(
            "The template of {} (component {component:?}) states no charge for {noun} {}. \
             {pronoun} read as neutral.",
            residue("A", 1),
            quoted(&atoms)
        );
        assert!(
            has_issue(&result, |message| message == expected),
            "{component}: {:?}",
            issues(&result)
        );
    }
}

#[test]
fn block_component_charges_apply_without_a_template() {
    // Nitrate, which the bundle lacks, with the block's own component
    // tables: its charges come from `_chem_comp_atom`.
    let tables = "loop_\n_chem_comp_atom.comp_id\n_chem_comp_atom.atom_id\n\
                  _chem_comp_atom.type_symbol\n_chem_comp_atom.charge\n\
                  NO3 N N 1\nNO3 O1 O 0\nNO3 O2 O -1\nNO3 O3 O -1\n\
                  loop_\n_chem_comp_bond.comp_id\n_chem_comp_bond.atom_id_1\n\
                  _chem_comp_bond.atom_id_2\n_chem_comp_bond.value_order\n\
                  NO3 N O1 doub\nNO3 N O2 sing\nNO3 N O3 sing\n";
    let nitrate = [
        ("N", [0.0, 0.0, 0.0]),
        ("O1", [1.25, 0.0, 0.0]),
        ("O2", [-0.625, 1.083, 0.0]),
        ("O3", [-0.625, -1.083, 0.0]),
    ]
    .map(|(name, point)| Site {
        element: name[..1].to_owned(),
        name: name.to_owned(),
        component: "NO3".to_owned(),
        asym: "A".to_owned(),
        sequence: 1,
        point,
        occupancy: None,
        charge: None,
    });
    let result = read(&nitrate, tables);
    assert_eq!(
        charges(&result),
        charged(&[("A", "N", 1), ("A", "O2", -1), ("A", "O3", -1)])
    );
    assert_eq!(hydrogens(&result, "A", "O2"), 0);
    // With bond orders alone, as wwPDB entry files state them, the charges
    // come from the Chemical Component Dictionary, and are reported.
    let bonds_only = &tables[tables.find("loop_\n_chem_comp_bond").unwrap()..];
    let result = read(&nitrate, bonds_only);
    assert_eq!(
        charges(&result),
        charged(&[("A", "N", 1), ("A", "O2", -1), ("A", "O3", -1)])
    );
    assert_eq!(hydrogens(&result, "A", "O3"), 0);
    assert!(
        has_issue(&result, |message| message
            .contains(" (component \"NO3\") has no template.")),
        "{:?}",
        issues(&result)
    );

    // A single atom without template or stated charge is reported.
    let xenon = Site {
        element: "XE".to_owned(),
        name: "XE".to_owned(),
        component: "XE".to_owned(),
        asym: "B".to_owned(),
        sequence: 1,
        point: [0.0; 3],
        occupancy: None,
        charge: None,
    };
    let result = read(&[xenon], "");
    assert!(
        has_issue(&result, |message| message
            == format!(
                "{} (component \"XE\") has no template, and the source states no charges for \
                 it. Its atoms are read as neutral.",
                capitalized(&residue("B", 1))
            )),
        "{:?}",
        issues(&result)
    );
}

fn metalc(rows: &[(&str, &str, i32, &str, &str)]) -> String {
    let mut text = String::from(
        "loop_\n_struct_conn.id\n_struct_conn.conn_type_id\n\
         _struct_conn.ptnr1_label_asym_id\n_struct_conn.ptnr1_label_atom_id\n\
         _struct_conn.ptnr1_label_seq_id\n_struct_conn.ptnr2_label_asym_id\n\
         _struct_conn.ptnr2_label_atom_id\n_struct_conn.ptnr2_label_seq_id\n",
    );
    for (index, (asym, atom, sequence, metal_asym, metal)) in rows.iter().enumerate() {
        text.push_str(&format!(
            "metalc{} metalc {asym} {atom} {sequence} {metal_asym} {metal} 1\n",
            index + 1
        ));
    }
    text
}

pub(super) fn zinc(asym: &str, near: [f64; 3]) -> Site {
    Site {
        element: "ZN".to_owned(),
        name: "ZN".to_owned(),
        component: "ZN".to_owned(),
        asym: asym.to_owned(),
        sequence: 1,
        point: [near[0] + 2.3, near[1], near[2]],
        occupancy: None,
        charge: None,
    }
}

#[test]
fn metal_coordination_replaces_a_hydrogen() {
    // Zinc-bound cysteine is a thiolate, and histidine bound through NE2
    // carries its ring hydrogen on ND1.
    let mut rows = heavy(sites("CYS"));
    rows.push(zinc("Z", point(&rows, "SG")));
    let mut histidine = heavy(residue_sites("HIS", "B", 1, [20.0, 0.0, 0.0]));
    histidine.push(zinc("Y", point(&histidine, "NE2")));
    rows.extend(histidine);
    let result = read(
        &rows,
        &metalc(&[("A", "SG", 1, "Z", "ZN"), ("B", "NE2", 1, "Y", "ZN")]),
    );
    let found = charges(&result);
    assert!(
        found.contains(&("A".to_owned(), "SG".to_owned(), -1)),
        "{found:?}"
    );
    assert!(!found
        .iter()
        .any(|(asym, name, _)| asym == "B" && name.starts_with("ND1")));
    assert_eq!(hydrogens(&result, "B", "NE2"), 0);
    assert_eq!(hydrogens(&result, "B", "ND1"), 1);
    assert_eq!(bond(&result, "B", "ND1", "CE1").0, BondOrder::Single);
    assert_eq!(bond(&result, "B", "CE1", "NE2").0, BondOrder::Double);
    assert!(has_issue(&result, |message| message
        == format!(
            "Atom \"SG\" of {} (component \"CYS\") coordinates a metal in place of a hydrogen.",
            residue("A", 1)
        )));

    // PDB states the coordination as LINK records, from which readers give
    // the histidine the same tautomer. Without them it would read as the
    // NE2-protonated tautomer, so PDB cannot carry its bonds.
    let (text, _) = kekule::pdb::write(&result, Default::default()).unwrap();
    let reread = kekule::pdb::parse_str(&text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap();
    assert_eq!(bond(&reread, "B", "ND1", "CE1").0, BondOrder::Single);
    assert_eq!(bond(&reread, "B", "CE1", "NE2").0, BondOrder::Double);
    assert_eq!(charges(&reread), charges(&result));
    let error = kekule::pdb::write(result.structure(), Default::default()).unwrap_err();
    assert!(matches!(
        error.format_detail::<kekule::pdb::PdbWriteErrorKind>(),
        Some(kekule::pdb::PdbWriteErrorKind::DictionaryBondConflict { .. })
    ));
}

#[test]
fn zero_occupancy_hydrogens_are_not_protonation_evidence() {
    // Both ring hydrogens are placed but not observed: the histidine is
    // not read as the imidazolium cation.
    let rows = sites("HIS")
        .into_iter()
        .map(|site| {
            let ring = site.name == "HD1" || site.name == "HE2";
            site.occupancy(if ring { 0.0 } else { 1.0 })
        })
        .collect::<Vec<_>>();
    let result = read(&rows, "");
    assert!(
        !charges(&result)
            .iter()
            .any(|(_, name, _)| name == "ND1" || name == "NE2"),
        "{:?}",
        charges(&result)
    );
    assert!(has_issue(&result, |message| message
        == format!(
            "Hydrogens \"HD1\" and \"HE2\" of {} have zero occupancy. They are not read.",
            residue("A", 1)
        )));
}

#[test]
fn carboxylic_acids_protonated_on_either_oxygen_are_read() {
    for (component, removed, added, oxygen, other, carbon) in [
        ("ASP", "HD2", "HD1", "OD1", "OD2", "CG"),
        ("GLU", "HE2", "HE1", "OE1", "OE2", "CD"),
    ] {
        let mut rows = without(sites(component), &[removed]);
        rows.push(hydrogen(&rows, added, oxygen, carbon));
        let result = read(&rows, "");
        assert_eq!(charges(&result), [], "{component}");
        assert_eq!(bond(&result, "A", carbon, oxygen).0, BondOrder::Single);
        assert_eq!(bond(&result, "A", carbon, other).0, BondOrder::Double);
    }
}

#[test]
fn residues_without_hydrogens_take_their_ph_7_states() {
    let mut rows = heavy(sites("ASP"));
    rows.extend(heavy(residue_sites("HIS", "B", 1, [20.0, 0.0, 0.0])));
    rows.extend(heavy(residue_sites("LYS", "C", 1, [40.0, 0.0, 0.0])));
    rows.extend(heavy(residue_sites("CYS", "D", 1, [60.0, 0.0, 0.0])));
    let result = read(&rows, "");
    assert_eq!(
        charges(&result),
        charged(&[
            ("A", "N", 1),
            ("A", "OD2", -1),
            ("A", "OXT", -1),
            ("B", "N", 1),
            ("B", "OXT", -1),
            ("C", "N", 1),
            ("C", "NZ", 1),
            ("C", "OXT", -1),
            ("D", "N", 1),
            ("D", "OXT", -1),
        ])
    );
    assert_eq!(hydrogens(&result, "B", "NE2"), 1);
    assert_eq!(hydrogens(&result, "B", "ND1"), 0);
    assert_eq!(hydrogens(&result, "D", "SG"), 1);
    assert_eq!(
        bond(&result, "B", "CE1", "NE2").1,
        BondEvidence::Template {
            component_id: "HIS".to_owned(),
            variant: Some("NE2-protonated".to_owned()),
        }
    );
    let assumed = issues(&result)
        .into_iter()
        .filter(|message| is_protonation_assumed(message))
        .collect::<Vec<_>>();
    assert_eq!(
        assumed,
        [protonation_assumed(
            &["ASP", "CYS", "HIS", "LYS"].map(|component| (component, 1))
        )]
    );

    // A phosphodiester carries one negative charge.
    let first = without(heavy(sites("DA")), &["OP3", "P", "OP1", "OP2"]);
    let link = point(&first, "O3'");
    let second = heavy(residue_sites("DA", "A", 2, [0.0; 3]));
    let phosphorus = point(&second, "P");
    let shift = [0, 1, 2].map(|axis| link[axis] - phosphorus[axis] + [1.6, 0.0, 0.0][axis]);
    let second = without(residue_sites("DA", "A", 2, shift), &["OP3"]);
    let mut dna = first;
    dna.extend(heavy(second));
    let result = read(&dna, "");
    assert_eq!(charges(&result), charged(&[("A", "OP2", -1)]));
}

#[test]
fn heme_carboxylates_without_their_hydrogens_stay_single_anions() {
    // The dictionary charges heme's O2A and O2D -1 and still lists H2A and
    // H2D on them. Without those hydrogens they stay -1; with them they are
    // neutral acids, which the report names.
    let result = read(&residue_sites("HEM", "A", 0, [0.0; 3]), "");
    let oxygens = charges(&result)
        .into_iter()
        .filter(|(_, name, _)| name.starts_with('O'))
        .collect::<Vec<_>>();
    assert_eq!(oxygens, []);
    result.structure().clone().perceive().unwrap();
    assert!(has_issue(&result, |message| is_protonation_from_hydrogens(
        message
    ) && message
        .contains(" (component \"HEM\") differ from its template.")));
    for rows in [
        without(residue_sites("HEM", "A", 0, [0.0; 3]), &["H2A", "H2D"]),
        heavy(residue_sites("HEM", "A", 0, [0.0; 3])),
    ] {
        let result = read(&rows, "");
        let oxygens = charges(&result)
            .into_iter()
            .filter(|(_, name, _)| name.starts_with('O'))
            .collect::<Vec<_>>();
        assert_eq!(oxygens, charged(&[("A", "O2A", -1), ("A", "O2D", -1)]));
        result.structure().clone().perceive().unwrap();
    }
}

#[test]
fn a_terminal_carboxylate_leaves_histidine_neutral() {
    // Histidine 2 of a sequence of two, without hydrogens: residue 1 is not
    // modelled, so N is an open amide, and OXT ends the chain.
    let rows = heavy(residue_sites("HIS", "A", 2, [0.0; 3]));
    let result = read_sequenced(&rows, &["ALA", "HIS"]);
    assert_eq!(charges(&result), charged(&[("A", "OXT", -1)]));
    assert_eq!(state_at(&result, "A", 2, "NE2"), (0, 1));
    assert_eq!(state_at(&result, "A", 2, "ND1"), (0, 0));

    // So does an ammonium at the other end: alanine 1 bonded to histidine 2.
    let mut rows = without(heavy(residue_sites("ALA", "A", 1, [0.0; 3])), &["OXT"]);
    let carbon = point(&rows, "C");
    let nitrogen = point(&residue_sites("HIS", "A", 2, [0.0; 3]), "N");
    let shift = [0, 1, 2].map(|axis| carbon[axis] - nitrogen[axis] + [1.33, 0.0, 0.0][axis]);
    rows.extend(heavy(residue_sites("HIS", "A", 2, shift)));
    let result = read_sequenced(&rows, &["ALA", "HIS"]);
    assert_eq!(
        charges(&result),
        charged(&[("A", "N", 1), ("A", "OXT", -1)])
    );
    assert_eq!(state_at(&result, "A", 2, "NE2"), (0, 1));
    assert_eq!(state_at(&result, "A", 2, "ND1"), (0, 0));
}

#[test]
fn a_free_histidine_is_the_zwitterion_with_a_neutral_ring() {
    // A lone histidine without hydrogens, with OXT, in PDB without SEQRES:
    // nothing comes before it, so N is a true N terminus.
    let rows = heavy(residue_sites("HIS", "A", 1, [0.0; 3]));
    let result = read_pdb(&pdb_text(&rows, 'A', &[]));
    assert_eq!(pdb_state_at(&result, 1, "N"), (1, 3));
    assert_eq!(pdb_state_at(&result, 1, "OXT"), (-1, 0));
    assert_eq!(pdb_state_at(&result, 1, "NE2"), (0, 1));
    assert_eq!(pdb_state_at(&result, 1, "ND1"), (0, 0));
}

#[test]
fn a_stated_cation_after_a_gap_takes_three_hydrogens() {
    // Alanine 3 of three, without hydrogens, states N +1: the gap to
    // residue 2 is no bond, so N is an ammonium with three hydrogens.
    let mut rows = without(heavy(sites("ALA")), &["OXT"]);
    let mut third = heavy(residue_sites("ALA", "A", 3, [10.0, 0.0, 0.0]));
    state_charge(&mut third, "N", 1);
    rows.extend(third);
    let result = read_sequenced(&rows, &["ALA", "ALA", "ALA"]);
    assert_eq!(state_at(&result, "A", 3, "N"), (1, 3));
}

#[test]
fn a_stated_histidine_cation_without_hydrogens_is_the_imidazolium() {
    // Without hydrogens, NE2 +1 fits the doubly protonated histidine by
    // resonance: one hydrogen on each ring nitrogen.
    let mut rows = heavy(sites("HIS"));
    state_charge(&mut rows, "NE2", 1);
    let result = read(&rows, "");
    assert_eq!(state_at(&result, "A", 1, "NE2"), (1, 1));
    assert_eq!(state_at(&result, "A", 1, "ND1"), (0, 1));
}

#[test]
fn missing_template_atoms_are_reported_and_termini_stay_open() {
    // A carboxyl terminus without OXT is not an aldehyde.
    let result = read(&without(heavy(sites("GLY")), &["OXT"]), "");
    assert_eq!(hydrogens(&result, "A", "C"), 0);
    assert!(has_issue(&result, |message| message
        == format!(
            "{} (component \"GLY\") lacks terminal atom \"OXT\". Atom \"C\" takes no hydrogen \
             in its place.",
            capitalized(&residue("A", 1))
        )));
    // A truncated side chain is reported.
    let result = read(&without(heavy(sites("LYS")), &["CE", "NZ"]), "");
    assert!(has_issue(&result, |message| message
        == format!(
            "{} (component \"LYS\") lacks template atoms \"CE\" and \"NZ\". Hydrogens take \
             their place.",
            capitalized(&residue("A", 1))
        )));
    // A 5' phosphate without OP3 has no P-H bond.
    let result = read(&without(heavy(sites("DA")), &["OP3"]), "");
    assert_eq!(hydrogens(&result, "A", "P"), 0);
    assert!(has_issue(&result, |message| message
        == format!(
            "{} (component \"DA\") lacks terminal atom \"OP3\". Atom \"P\" takes no hydrogen \
             in its place.",
            capitalized(&residue("A", 1))
        )));
}

/// The formal charge and total hydrogens, after perception, of atom `name`
/// of residue `sequence` of chain `asym`.
pub(super) fn state_at(
    result: &StructureInterpretation,
    asym: &str,
    sequence: i32,
    name: &str,
) -> (i8, usize) {
    let mut structure = result.structure().clone();
    structure.perceive().unwrap();
    let atom = result
        .provenance()
        .instances()
        .iter()
        .flat_map(|instance| instance.atoms())
        .find(|atom| {
            atom.asym_id() == asym
                && atom.label_sequence_id() == Some(sequence)
                && atom.atom_name() == name
        })
        .unwrap_or_else(|| panic!("{asym} {sequence} {name}"))
        .atom();
    let molecule = structure
        .topology()
        .instance(atom.instance())
        .unwrap()
        .molecule();
    (
        molecule.atom(atom.atom()).unwrap().formal_charge(),
        molecule.total_hydrogens(atom.atom()).unwrap(),
    )
}

/// The block with every row in entity `1`.
fn with_entity(text: &str) -> String {
    text.lines()
        .map(|line| {
            if line == "_atom_site.label_asym_id" {
                return format!("{line}\n_atom_site.label_entity_id");
            }
            if !line.starts_with("ATOM ") {
                return line.to_owned();
            }
            let mut fields = line.split(' ').collect::<Vec<_>>();
            fields.insert(6, "1");
            fields.join(" ")
        })
        .collect::<Vec<_>>()
        .join("\n")
        + "\n"
}

/// The report of a linking atom whose neighbour the model lacks or places
/// too far away.
fn link_missing(asym: &str, sequence: i32, component: &str, atom: &str) -> String {
    format!(
        "Atom {atom:?} of {} (component {component:?}) has no bond to its neighbour in the \
         chain, which the model lacks or places too far away. It keeps the hydrogens it has \
         when bonded.",
        residue(asym, sequence)
    )
}

/// The report of a linking atom whose neighbour the sequence lists but the
/// model lacks.
fn unmodelled(asym: &str, sequence: i32, component: &str, atom: &str) -> String {
    format!(
        "Atom {atom:?} of {} (component {component:?}) has no bond to its neighbour in the \
         chain, which the sequence lists but the model lacks. It keeps the hydrogens it has \
         when bonded.",
        residue(asym, sequence)
    )
}

/// Whether a message reports a linking atom whose neighbour the sequence
/// lists but the model lacks.
fn is_unmodelled(message: &str) -> bool {
    message.contains(
        ") has no bond to its neighbour in the chain, which the sequence lists but the model \
         lacks.",
    )
}

/// Whether a message reports a linking atom whose neighbour the model
/// lacks or places too far away.
fn is_link_missing(message: &str) -> bool {
    message.contains(
        ") has no bond to its neighbour in the chain, which the model lacks or places too far \
         away.",
    )
}

/// Whether a message reports a linking atom without its link.
fn open_link(message: &str) -> bool {
    is_link_missing(message) || is_unmodelled(message)
}

/// Whether a message says a residue lacks a terminal atom.
fn is_terminal_atom_missing(message: &str) -> bool {
    message.contains(") lacks terminal atom ")
}

/// An `_entity_poly_seq` loop for entity `1`.
fn entity_sequence(monomers: &[&str]) -> String {
    let mut text =
        "loop_\n_entity_poly_seq.entity_id\n_entity_poly_seq.num\n_entity_poly_seq.mon_id\n"
            .to_owned();
    for (number, monomer) in (1..).zip(monomers) {
        text.push_str(&format!("1 {number} {monomer}\n"));
    }
    text
}

/// The rows as entity `1`, whose sequence is `monomers`.
pub(super) fn read_sequenced(rows: &[Site], monomers: &[&str]) -> StructureInterpretation {
    let text = with_entity(&block(rows, &entity_sequence(monomers)));
    mmcif::parse_str(&text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
}

#[test]
fn a_residue_after_a_gap_is_an_open_amide() {
    // Alanines 1 and 3 of a sequence of three, without hydrogens: only the
    // first is an N terminus.
    let mut rows = without(heavy(sites("ALA")), &["OXT"]);
    rows.extend(heavy(residue_sites("ALA", "A", 3, [10.0, 0.0, 0.0])));
    let unsequenced = read(&rows, "");
    let result = read_sequenced(&rows, &["ALA", "ALA", "ALA"]);
    assert_eq!(state_at(&result, "A", 1, "N"), (1, 3));
    assert_eq!(state_at(&result, "A", 3, "N"), (0, 1));
    assert_eq!(state_at(&result, "A", 1, "C"), (0, 0));
    assert_eq!(state_at(&result, "A", 3, "OXT"), (-1, 0));
    let found = issues(&result);
    assert!(found.contains(&unmodelled("A", 1, "ALA", "C")), "{found:?}");
    assert!(found.contains(&unmodelled("A", 3, "ALA", "N")), "{found:?}");
    assert!(
        !found
            .iter()
            .any(|message| is_terminal_atom_missing(message)),
        "{found:?}"
    );
    // Only a sequence says a polymer lacks residues: without one, residue
    // 3 starts a chain of its own.
    assert_eq!(state_at(&unsequenced, "A", 3, "N"), (1, 3));
    assert!(!has_issue(&unsequenced, open_link));
}

/// Alanines 2 and 3 of an entity of four residues, without hydrogens or
/// `OXT`.
fn inner_alanines() -> StructureInterpretation {
    let mut rows = without(heavy(residue_sites("ALA", "A", 2, [0.0; 3])), &["OXT"]);
    let carbon = point(&rows, "C");
    let next = heavy(residue_sites("ALA", "A", 3, [0.0; 3]));
    let nitrogen = point(&next, "N");
    let shift = [0, 1, 2].map(|axis| carbon[axis] - nitrogen[axis] + [1.33, 0.0, 0.0][axis]);
    rows.extend(without(
        heavy(residue_sites("ALA", "A", 3, shift)),
        &["OXT"],
    ));
    let sequence = "loop_\n_entity_poly_seq.entity_id\n_entity_poly_seq.num\n\
                    _entity_poly_seq.mon_id\n1 1 MET\n1 2 ALA\n1 3 ALA\n1 4 GLY\n";
    mmcif::parse_str(&with_entity(&block(&rows, sequence)), Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
}

#[test]
fn a_sequence_that_continues_past_the_model_opens_its_ends() {
    let result = inner_alanines();
    assert!(!has_issue(&result, |message| message.contains(
        " are not bonded. Their linking atoms are too far apart."
    )));
    assert_eq!(state_at(&result, "A", 2, "N"), (0, 1));
    assert_eq!(state_at(&result, "A", 3, "C"), (0, 0));
    let found = issues(&result);
    assert!(found.contains(&unmodelled("A", 2, "ALA", "N")), "{found:?}");
    assert!(found.contains(&unmodelled("A", 3, "ALA", "C")), "{found:?}");
    assert!(
        !found
            .iter()
            .any(|message| is_terminal_atom_missing(message)),
        "{found:?}"
    );

    // mmCIF states the sequence in `_entity_poly_seq`, PDB in `SEQRES`.
    let (text, _) = mmcif::write([&result], Default::default()).unwrap();
    assert!(
        text.contains("1 1 MET\n1 2 ALA\n1 3 ALA\n1 4 GLY\n"),
        "{text}"
    );
    let reread = mmcif::parse_str(&text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap();
    assert_eq!(state_at(&reread, "A", 2, "N"), (0, 1));
    assert_eq!(state_at(&reread, "A", 3, "C"), (0, 0));
    let links = reread
        .report()
        .issues()
        .iter()
        .filter(|issue| is_unmodelled(issue.message()))
        .count();
    assert_eq!(links, 2);
    let (text, _) = kekule::pdb::write(&result, Default::default()).unwrap();
    assert!(
        text.starts_with("SEQRES   1 A    4  MET ALA ALA GLY\n"),
        "{text}"
    );
    let reread = kekule::pdb::parse_str(&text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap();
    let links = reread
        .report()
        .issues()
        .iter()
        .filter(|issue| is_unmodelled(issue.message()))
        .count();
    assert_eq!(links, 2);
    assert_eq!(state_at(&reread, "A", 3, "C"), (0, 0));
    assert_eq!(
        kekule::pdb::write(&reread, Default::default()).unwrap().0,
        text
    );
    // mmCIF written from PDB numbers the chain from 2, after the gap.
    let (text, _) = mmcif::write([&reread], Default::default()).unwrap();
    let reread = mmcif::parse_str(&text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap();
    assert_eq!(state_at(&reread, "A", 2, "N"), (0, 1));
}

#[test]
fn ligands_take_the_ph_7_state_of_their_acids_only() {
    // Heavy-atom GTP and a free lysine as ligands: the phosphates lose their
    // acidic hydrogens, and the lysine, of a polymer template, is the
    // zwitterion.
    let mut rows = heavy(residue_sites("GTP", "L", 0, [0.0; 3]));
    rows.extend(heavy(residue_sites("LYS", "M", 0, [30.0, 0.0, 0.0])));
    let result = read(&rows, "");
    let found = charges(&result);
    let gtp = found
        .iter()
        .filter(|(asym, _, _)| asym == "L")
        .map(|(_, _, charge)| i32::from(*charge))
        .sum::<i32>();
    assert_eq!(gtp, -4, "{found:?}");
    assert!(found
        .iter()
        .filter(|(asym, _, _)| asym == "L")
        .all(|(_, name, charge)| *charge == -1 && name.starts_with('O')));
    assert_eq!(
        found
            .iter()
            .filter(|(asym, _, _)| asym == "M")
            .cloned()
            .collect::<Vec<_>>(),
        charged(&[("M", "N", 1), ("M", "NZ", 1), ("M", "OXT", -1)])
    );
    let expected = protonation_assumed(&[("GTP", 1), ("LYS", 1)]);
    assert!(has_issue(&result, |message| message == expected));
    assert!(issues(&result)
        .iter()
        .find(|message| is_protonation_assumed(message))
        .unwrap()
        .contains("Other ligands take nothing else."));
}

#[test]
fn a_cationic_nitrogen_with_its_neutral_hydrogens_is_the_neutral_base() {
    // Lysine with two hydrogens on NZ is neutral, not short of one.
    let lysine = read(&without(sites("LYS"), &["HZ3"]), "");
    assert_eq!(charges(&lysine), []);
    assert_eq!(hydrogens(&lysine, "A", "NZ"), 2);
    assert_eq!(
        issues(&lysine),
        [format!(
            "The hydrogens of {} (component \"LYS\") differ from its template.",
            residue("A", 1)
        )]
    );
    // Arginine without HH12 is the neutral base with NH1=CZ.
    let arginine = read(&without(sites("ARG"), &["HH12"]), "");
    assert_eq!(charges(&arginine), []);
    assert_eq!(hydrogens(&arginine, "A", "NH1"), 1);
    assert_eq!(bond(&arginine, "A", "CZ", "NH1").0, BondOrder::Double);
    assert_eq!(bond(&arginine, "A", "CZ", "NH2").0, BondOrder::Single);
    assert!(!has_issue(&arginine, is_hydrogens_missing));
    // Without any of its hydrogens, NZ keeps the template's charge.
    let bare = read(&without(sites("LYS"), &["HZ1", "HZ2", "HZ3"]), "");
    assert_eq!(charges(&bare), charged(&[("A", "NZ", 1)]));
    let expected = hydrogens_missing(&residue("A", 1), "LYS", &["NZ"]);
    assert!(has_issue(&bare, |message| message == expected));
}

#[test]
fn stated_charges_set_the_hydrogens_they_need() {
    // A stated charge of 0 in a residue without hydrogens is no evidence:
    // files without charges state 0 everywhere.
    let mut aspartate = heavy(sites("ASP"));
    state_charge(&mut aspartate, "OD2", 0);
    let result = read(&aspartate, "");
    assert!(charges(&result).contains(&("A".to_owned(), "OD2".to_owned(), -1)));
    assert_eq!(hydrogens(&result, "A", "OD2"), 0);
    assert!(!has_issue(&result, is_stated_charge));
    // A stated phenolate explains its absent hydrogen.
    let mut tyrosine = without(sites("TYR"), &["HH"]);
    state_charge(&mut tyrosine, "OH", -1);
    let result = read(&tyrosine, "");
    assert_eq!(charges(&result), charged(&[("A", "OH", -1)]));
    assert_eq!(
        issues(&result),
        [format!(
            "Atom \"OH\" of {} (component \"TYR\") states charge -1. Its template and hydrogens \
             give 0. The stated charge is kept.",
            residue("A", 1)
        )]
    );
    // A stated 0 on lysine NZ without hydrogens keeps the ammonium, while
    // a stated nonzero charge stays evidence.
    let mut lysine = heavy(sites("LYS"));
    state_charge(&mut lysine, "NZ", 0);
    let ammonium = read(&lysine, "");
    assert!(charges(&ammonium).contains(&("A".to_owned(), "NZ".to_owned(), 1)));
    assert_eq!(hydrogens(&ammonium, "A", "NZ"), 3);
    let mut glutamate = heavy(sites("GLU"));
    state_charge(&mut glutamate, "OE1", -1);
    let anion = read(&glutamate, "");
    assert!(charges(&anion).contains(&("A".to_owned(), "OE1".to_owned(), -1)));
    assert_eq!(hydrogens(&anion, "A", "OE1"), 0);
    // A stated +1 on a carboxylate oxygen is held as -OH2+ and reported.
    let mut cation = heavy(sites("ASP"));
    state_charge(&mut cation, "OD2", 1);
    let kept = read(&cation, "");
    assert!(charges(&kept).contains(&("A".to_owned(), "OD2".to_owned(), 1)));
    assert_eq!(hydrogens(&kept, "A", "OD2"), 2);
    assert!(has_issue(&kept, |message| message
        == format!(
            "Atom \"OD2\" of {} (component \"ASP\") states charge +1. Its template and \
             hydrogens give -1. The stated charge is kept.",
            residue("A", 1)
        )));
    // No hydrogen count holds -2 on a hydroxyl oxygen.
    let mut serine = heavy(sites("SER"));
    state_charge(&mut serine, "OG", -2);
    let rejected = read(&serine, "");
    assert!(has_issue(&rejected, |message| message
        == format!(
            "Atom \"OG\" of {} (component \"SER\") states charge -2, which no hydrogen count it \
             can have holds. It takes charge 0 from its template and hydrogens.",
            residue("A", 1)
        )));
    // A stated charge equal to the derived one is no issue of its own.
    let mut aspartate = without(sites("ASP"), &["HD2"]);
    state_charge(&mut aspartate, "OD2", -1);
    let stated = read(&aspartate, "");
    assert_eq!(charges(&stated), charged(&[("A", "OD2", -1)]));
    assert_eq!(
        issues(&stated),
        [format!(
            "The hydrogens of {} (component \"ASP\") differ from its template. Atom \"OD2\" (-1) \
             takes its charge from the hydrogens.",
            residue("A", 1)
        )]
    );
}

#[test]
fn stated_charges_of_another_resonance_form_move_its_double_bond() {
    let mut rows = heavy(sites("ASP"));
    state_charge(&mut rows, "OD1", -1);
    let mut arginine = heavy(residue_sites("ARG", "B", 1, [20.0, 0.0, 0.0]));
    state_charge(&mut arginine, "NH1", 1);
    rows.extend(arginine);
    let result = read(&rows, "");
    let found = charges(&result);
    for expected in [("A", "OD1", -1), ("B", "NH1", 1)] {
        assert!(found.contains(&charged(&[expected])[0]), "{found:?}");
    }
    for absent in ["OD2", "NH2"] {
        assert!(
            !found.iter().any(|(_, name, _)| name == absent),
            "{found:?}"
        );
    }
    assert_eq!(bond(&result, "A", "CG", "OD1").0, BondOrder::Single);
    assert_eq!(bond(&result, "A", "CG", "OD2").0, BondOrder::Double);
    assert_eq!(bond(&result, "B", "CZ", "NH1").0, BondOrder::Double);
    assert_eq!(bond(&result, "B", "CZ", "NH2").0, BondOrder::Single);
    assert_eq!(hydrogens(&result, "B", "NH1"), 2);
    let resonance = issues(&result)
        .into_iter()
        .filter(|message| {
            message.starts_with("The stated charge")
                && message.contains(" give another resonance form than the template.")
        })
        .count();
    assert_eq!(resonance, 2);
    assert!(!has_issue(&result, is_stated_charge_rejected));
    // Writers state the moved bonds' charges, from which readers move them
    // again.
    let (text, _) = mmcif::write([&result], Default::default()).unwrap();
    assert!(!text.contains("CG OD2"), "{text}");
    let reread = mmcif::parse_str(&text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap();
    assert_eq!(bond(&reread, "A", "CG", "OD2").0, BondOrder::Double);
}

#[test]
fn a_carboxylate_bound_through_either_oxygen_keeps_its_template() {
    let mut rows = heavy(sites("ASP"));
    rows.push(zinc("Z", point(&rows, "OD2")));
    let result = read(&rows, &metalc(&[("A", "OD2", 1, "Z", "ZN")]));
    assert!(charges(&result).contains(&("A".to_owned(), "OD2".to_owned(), -1)));
    assert_eq!(bond(&result, "A", "CG", "OD1").0, BondOrder::Double);
    assert_eq!(
        bond(&result, "A", "CG", "OD1").1,
        BondEvidence::Template {
            component_id: "ASP".to_owned(),
            variant: None,
        }
    );
    // Without the coordination, the template's bonds are still the ones
    // readers give it.
    kekule::pdb::write(result.structure(), Default::default()).unwrap();
}

#[test]
fn phenols_and_thiols_without_their_hydrogen_stay_neutral() {
    let mut rows = without(sites("TYR"), &["HH"]);
    rows.extend(without(
        residue_sites("CYS", "B", 1, [20.0, 0.0, 0.0]),
        &["HG"],
    ));
    let result = read(&rows, "");
    assert_eq!(charges(&result), []);
    assert_eq!(hydrogens(&result, "A", "OH"), 1);
    assert_eq!(hydrogens(&result, "B", "SG"), 1);
    let missing = issues(&result)
        .into_iter()
        .filter(|message| is_hydrogens_missing(message))
        .collect::<Vec<_>>();
    assert_eq!(
        missing,
        [
            hydrogens_missing(&residue("A", 1), "TYR", &["OH"]),
            hydrogens_missing(&residue("B", 1), "CYS", &["SG"]),
        ]
    );
}

#[test]
fn a_hydrogen_and_a_deuterium_sharing_a_site_are_alternates() {
    // A neutron structure's serine: HG and DG share OG, half each, 0.5 Å
    // apart. The deuterium stays on the tie, and the hydrogen is omitted.
    let mut rows = sites("SER");
    let hg = rows.iter().position(|site| site.name == "HG").unwrap();
    rows[hg].occupancy = Some(0.5);
    let mut deuterium = Site {
        element: "D".to_owned(),
        name: "DG".to_owned(),
        ..rows[hg].clone()
    };
    deuterium.point[0] += 0.5;
    rows.push(deuterium);
    let result = read(&rows, "");
    assert_eq!(charges(&result), []);
    assert_eq!(state_at(&result, "A", 1, "OG"), (0, 1));
    // The one row left out is the hydrogen's, at line 16 + hg.
    let omitted = issues(&result)
        .into_iter()
        .filter(|message| is_alternate_omitted(message))
        .collect::<Vec<_>>();
    assert_eq!(
        omitted,
        ["1 atom site of a hydrogen or deuterium that shares its exchangeable site is not read."]
    );
    assert_eq!(omitted_line(&result), Some(16 + hg));
    assert!(!has_issue(&result, is_protonation_from_hydrogens));

    // A larger occupancy stays.
    rows[hg].occupancy = Some(0.6);
    rows.last_mut().unwrap().occupancy = Some(0.4);
    let result = read(&rows, "");
    assert_eq!(state_at(&result, "A", 1, "OG"), (0, 1));
    // The deuterium's row, the last, is left out.
    assert!(has_issue(&result, |message| {
        message
        == "1 atom site of a hydrogen or deuterium that shares its exchangeable site is not read."
    }));
    assert_eq!(omitted_line(&result), Some(16 + rows.len() - 1));
}

/// Whether a message reports rows of other alternate locations, or of a
/// hydrogen or deuterium that shares its site, that are not read.
fn is_alternate_omitted(message: &str) -> bool {
    message.contains(" of other alternate locations in ")
        || message.contains(" of a hydrogen or deuterium that shares its exchangeable site ")
}

/// The line of the first row of the one issue of rows left out.
fn omitted_line(result: &StructureInterpretation) -> Option<usize> {
    let omitted = (result.report().issues().iter())
        .filter(|issue| is_alternate_omitted(issue.message()))
        .collect::<Vec<_>>();
    assert_eq!(omitted.len(), 1, "{omitted:?}");
    omitted[0].location().map(|location| location.line())
}

#[test]
fn a_hydrogen_and_a_deuterium_at_other_alternate_locations_are_one_site() {
    // A neutron structure's lysine: HZ1 at alternate location A and DZ1 at
    // B, half each, 0.3 Å apart. Either location holds the site, so the
    // residue reads with one of them, and NZ keeps three hydrogens.
    let mut rows = sites("LYS");
    let hz1 = rows.iter().position(|site| site.name == "HZ1").unwrap();
    rows[hz1].occupancy = Some(0.5);
    let mut deuterium = Site {
        element: "D".to_owned(),
        name: "DZ1".to_owned(),
        ..rows[hz1].clone()
    };
    deuterium.point[0] += 0.3;
    rows.push(deuterium);
    let last = rows.len();
    let text = block(&rows, "")
        .lines()
        .map(|line| {
            if line == "_atom_site.pdbx_formal_charge" {
                return format!("{line}\n_atom_site.label_alt_id");
            }
            let Some(serial) = line
                .strip_prefix("ATOM ")
                .and_then(|rest| rest.split_whitespace().next())
                .and_then(|serial| serial.parse::<usize>().ok())
            else {
                return line.to_owned();
            };
            let alt = match serial {
                serial if serial == hz1 + 1 => "A",
                serial if serial == last => "B",
                _ => ".",
            };
            format!("{line} {alt}")
        })
        .collect::<Vec<_>>()
        .join("\n");
    let result = mmcif::parse_str(&text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap();
    assert_eq!(charges(&result), charged(&[("A", "NZ", 1)]));
    assert_eq!(state_at(&result, "A", 1, "NZ"), (1, 3));
    // No alternative is incomplete, and the one row left out is the
    // deuterium's at B, the last, at line 17 + (last - 1) after the added tag.
    assert!(
        !has_issue(&result, |message| message
            .starts_with("Alternate location ")
            && message.contains(" lacks atom")),
        "{:?}",
        issues(&result)
    );
    let omitted = issues(&result)
        .into_iter()
        .filter(|message| is_alternate_omitted(message))
        .collect::<Vec<_>>();
    assert_eq!(
        omitted,
        ["1 atom site of other alternate locations in 1 residue are not read."]
    );
    assert_eq!(omitted_line(&result), Some(16 + last));
}

#[test]
fn writers_take_the_component_library_readers_use() {
    // A component that only the caller's library has, without OXT: its C
    // keeps no hydrogen, which only that library's readers fix again.
    let path = format!("{}/data/components/ALA.cif", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(path)
        .unwrap()
        .replace("data_ALA", "data_XAL")
        .replace("ALA ", "XAL ");
    let library = std::sync::Arc::new(
        kekule::components::ComponentLibrary::from_mmcif(
            &mmcif::parse_str(&text, Default::default()).unwrap(),
        )
        .unwrap(),
    );
    let mut rows = without(heavy(sites("ALA")), &["OXT"]);
    for row in &mut rows {
        row.component = "XAL".to_owned();
    }
    let options = kekule::macromolecular::StructureInterpretOptions::default().with_connectivity(
        kekule::macromolecular::ConnectivityOptions::default()
            .with_components(Some(library.clone())),
    );
    let result = mmcif::parse_str(&block(&rows, ""), Default::default())
        .unwrap()
        .interpret(options)
        .unwrap();
    assert_eq!(hydrogens(&result, "A", "C"), 0);
    assert!(mmcif::write([&result], Default::default()).is_err());
    assert!(kekule::pdb::write(&result, Default::default()).is_err());
    mmcif::write(
        [&result],
        mmcif::MmcifWriteOptions::default().with_components(Some(library.clone())),
    )
    .unwrap();
    kekule::pdb::write(
        &result,
        kekule::pdb::PdbWriteOptions::default().with_components(Some(library)),
    )
    .unwrap();
}

/// Glycines 2 and 3 of chain A, peptide-bonded, at the template's ideal
/// coordinates and with all their hydrogens, without the leaving atoms of
/// the bond between them.
pub(super) fn glycine_pair() -> Vec<Site> {
    let mut rows = without(residue_sites("GLY", "A", 2, [0.0; 3]), &["OXT", "HXT"]);
    let carbon = point(&rows, "C");
    let next = residue_sites("GLY", "A", 3, [0.0; 3]);
    let nitrogen = point(&next, "N");
    let shift = [0, 1, 2].map(|axis| carbon[axis] - nitrogen[axis] + [1.33, 0.0, 0.0][axis]);
    rows.extend(without(residue_sites("GLY", "A", 3, shift), &["H2"]));
    rows
}

#[test]
fn explicit_terminal_atoms_end_a_chain_whatever_the_sequence_says() {
    // Glycines 2 and 3 of a sequence of four: residue 2 has the three
    // hydrogens of an N terminus and residue 3 an OXT, so the chain ends
    // at both, though the sequence goes on.
    let mut rows = glycine_pair();
    rows.retain(|site| {
        !(site.sequence == 2 && ["H", "H2"].contains(&site.name.as_str()))
            && !(site.sequence == 3 && site.name == "HXT")
    });
    for name in ["H1", "H2", "H3"] {
        // The first N and CA are residue 2's.
        rows.push(hydrogen(&rows, name, "N", "CA"));
    }
    let result = read_sequenced(&rows, &["MET", "GLY", "GLY", "ALA"]);
    assert_eq!(state_at(&result, "A", 2, "N"), (1, 3));
    assert_eq!(state_at(&result, "A", 3, "OXT"), (-1, 0));
    assert_eq!(state_at(&result, "A", 3, "C"), (0, 0));
    assert!(!has_issue(&result, open_link), "{:?}", issues(&result));
    // Without the terminal hydrogens and OXT, only the sequence speaks.
    let rows = without(heavy(glycine_pair()), &["OXT"]);
    let open = read_sequenced(&rows, &["MET", "GLY", "GLY", "ALA"]);
    assert_eq!(state_at(&open, "A", 2, "N"), (0, 1));
    assert!(has_issue(&open, |message| message == unmodelled("A", 2, "GLY", "N")));
}

/// PDB `ATOM` records of the sites in chain `chain`, numbered by their
/// sequence, with a `TER` after each listed sequence number.
pub(super) fn pdb_text(sites: &[Site], chain: char, ter_after: &[i32]) -> String {
    let mut text = String::new();
    for (index, site) in sites.iter().enumerate() {
        let name = if site.name.len() < 4 {
            format!(" {:<3}", site.name)
        } else {
            site.name.clone()
        };
        text.push_str(&format!(
            "ATOM  {:>5} {name:<4} {:>3} {chain}{:>4}    {:>8.3}{:>8.3}{:>8.3}  1.00 20.00          {:>2}\n",
            index + 1,
            site.component,
            site.sequence,
            site.point[0],
            site.point[1],
            site.point[2],
            site.element,
        ));
        let last = sites
            .get(index + 1)
            .is_none_or(|next| next.sequence != site.sequence);
        if last && ter_after.contains(&site.sequence) {
            text.push_str("TER\n");
        }
    }
    text + "END\n"
}

#[test]
fn modelled_residues_elsewhere_make_no_gap() {
    // Two glycines of a chain without `SEQRES`, numbered 1 and 3: each is
    // a whole molecule, with and without hydrogens, in one TER segment or
    // two, in a chain with a letter or without.
    for (chain, with_hydrogens) in [(' ', true), (' ', false), ('A', true), ('A', false)] {
        for ter_after in [&[1, 3][..], &[3]] {
            let mut rows = residue_sites("GLY", "A", 1, [0.0; 3]);
            rows.extend(residue_sites("GLY", "A", 3, [12.0, 0.0, 0.0]));
            rows.retain(|site| with_hydrogens || site.element != "H");
            let text = pdb_text(&rows, chain, ter_after);
            let result = kekule::pdb::parse_str(&text, Default::default())
                .unwrap()
                .interpret(Default::default())
                .unwrap();
            let found = crate::support::issue_messages(result.report().issues());
            assert!(
                !found.iter().any(|message| open_link(message)),
                "{with_hydrogens} {ter_after:?}: {found:?}"
            );
            // Each N is a terminal amine or ammonium, not an open amide.
            let mut structure = result.structure().clone();
            structure.perceive().unwrap();
            let amines = result
                .provenance()
                .instances()
                .iter()
                .flat_map(|instance| instance.atoms())
                .filter(|atom| atom.atom_name() == "N")
                .map(|atom| {
                    let atom = atom.atom();
                    structure
                        .topology()
                        .instance(atom.instance())
                        .unwrap()
                        .molecule()
                        .total_hydrogens(atom.atom())
                        .unwrap()
                })
                .collect::<Vec<_>>();
            assert_eq!(amines.len(), 2);
            assert!(
                amines.iter().all(|&count| count >= 2),
                "{with_hydrogens} {ter_after:?}: {amines:?}"
            );
            // mmCIF gives each molecule a sequence of its own, and a blank
            // chain a label.
            let (written, _) = mmcif::write([&result], Default::default()).unwrap();
            let reread = mmcif::parse_str(&written, Default::default())
                .unwrap()
                .interpret(Default::default())
                .unwrap();
            assert!(
                !reread
                    .report()
                    .issues()
                    .iter()
                    .any(|issue| open_link(issue.message())),
                "{written}"
            );
        }
    }
}

/// The bond orders between `centre` and each of `partners` in chain `asym`.
fn orders(
    result: &StructureInterpretation,
    asym: &str,
    centre: &str,
    partners: &[&str],
) -> Vec<BondOrder> {
    partners
        .iter()
        .map(|partner| bond(result, asym, centre, partner).0)
        .collect()
}

#[test]
fn stated_charges_hold_where_valence_allows_them() {
    // Each input reads to a structure that perception accepts.
    let perceives = |result: &StructureInterpretation| {
        let mut structure = result.structure().clone();
        structure
            .perceive()
            .map(|_| ())
            .map_err(|error| error.to_string())
    };
    // Histidine with HD1 and HE2 and +1 stated on NE2: the ring's double
    // bond moves to CE1=NE2.
    let mut histidine = sites("HIS");
    state_charge(&mut histidine, "NE2", 1);
    let result = read(&histidine, "");
    assert_eq!(perceives(&result), Ok(()));
    let found = charges(&result);
    assert!(
        found.contains(&("A".to_owned(), "NE2".to_owned(), 1)),
        "{found:?}"
    );
    assert!(!found.iter().any(|(_, name, _)| name == "ND1"), "{found:?}");
    assert_eq!(bond(&result, "A", "CE1", "NE2").0, BondOrder::Double);
    assert_eq!(hydrogens(&result, "A", "NE2"), 1);
    // Arginine with all its hydrogens and +1 stated on NE: CZ=NE.
    let mut arginine = sites("ARG");
    state_charge(&mut arginine, "NE", 1);
    let result = read(&arginine, "");
    assert_eq!(perceives(&result), Ok(()));
    let found = charges(&result);
    assert!(
        found.contains(&("A".to_owned(), "NE".to_owned(), 1)),
        "{found:?}"
    );
    assert!(
        !found.iter().any(|(_, name, _)| name.starts_with("NH")),
        "{found:?}"
    );
    assert_eq!(
        orders(&result, "A", "CZ", &["NE", "NH1", "NH2"]),
        [BondOrder::Double, BondOrder::Single, BondOrder::Single]
    );
    assert!(!has_issue(&result, is_stated_charge_rejected));
    // Charge-separated DMSO, phosphate, and sulfate: the S=O and P=O
    // bonds become single between the stated charges.
    let mut dmso = sites("DMS");
    state_charge(&mut dmso, "S", 1);
    state_charge(&mut dmso, "O", -1);
    let result = read(&dmso, "");
    assert_eq!(perceives(&result), Ok(()));
    assert_eq!(charges(&result), charged(&[("A", "S", 1), ("A", "O", -1)]));
    assert_eq!(bond(&result, "A", "S", "O").0, BondOrder::Single);
    for (component, centre, charge) in [("PO4", "P", 1), ("SO4", "S", 2)] {
        let mut rows = heavy(sites(component));
        state_charge(&mut rows, centre, charge);
        for oxygen in ["O1", "O2", "O3", "O4"] {
            state_charge(&mut rows, oxygen, -1);
        }
        let result = read(&rows, "");
        assert_eq!(perceives(&result), Ok(()), "{component}");
        assert_eq!(
            orders(&result, "A", centre, &["O1", "O2", "O3", "O4"]),
            [BondOrder::Single; 4],
            "{component}"
        );
        let mut expected = charged(&[
            ("A", "O1", -1),
            ("A", "O2", -1),
            ("A", "O3", -1),
            ("A", "O4", -1),
            ("A", centre, charge),
        ]);
        expected.sort();
        let mut found = charges(&result);
        found.sort();
        assert_eq!(found, expected, "{component}");
        for oxygen in ["O1", "O2", "O3", "O4"] {
            assert_eq!(hydrogens(&result, "A", oxygen), 0, "{component} {oxygen}");
        }
    }
    // With explicit hydrogens, no implicit one is added for a stated
    // charge: +1 on a serine's OG with its one hydrogen is rejected.
    let mut serine = sites("SER");
    state_charge(&mut serine, "OG", 1);
    let result = read(&serine, "");
    assert_eq!(perceives(&result), Ok(()));
    assert_eq!(hydrogens(&result, "A", "OG"), 1);
    assert!(has_issue(&result, |message| message
        == format!(
            "Atom \"OG\" of {} (component \"SER\") states charge +1, which no hydrogen count it \
             can have holds. It takes charge 0 from its template and hydrogens.",
            residue("A", 1)
        )));
}

#[test]
fn a_hydrogen_and_a_deuterium_at_separate_sites_both_count() {
    // Lysine with DZ3 in place of HZ3: three sites on NZ, so it is the
    // ammonium, not a neutral amine with a shared site.
    let mut rows = sites("LYS");
    let hz3 = rows.iter().position(|site| site.name == "HZ3").unwrap();
    rows[hz3].element = "D".to_owned();
    rows[hz3].name = "DZ3".to_owned();
    let result = read(&rows, "");
    assert_eq!(charges(&result), charged(&[("A", "NZ", 1)]));
    assert_eq!(hydrogens(&result, "A", "NZ"), 3);
}

#[test]
fn a_base_whose_neutral_form_has_no_hydrogen_there_is_neutral_without_it() {
    // Histidine as a component of the caller's library, which has none of
    // the bundle's tautomers: the imidazolium with +1 on ND1. Without HD1,
    // ND1 is the neutral base, which has no hydrogen there.
    let path = format!("{}/data/components/HIS.cif", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(path)
        .unwrap()
        .replace("data_HIS", "data_XHS")
        .replace("HIS ", "XHS ");
    let library = std::sync::Arc::new(
        kekule::components::ComponentLibrary::from_mmcif(
            &mmcif::parse_str(&text, Default::default()).unwrap(),
        )
        .unwrap(),
    );
    let mut rows = without(sites("HIS"), &["HD1"]);
    for row in &mut rows {
        row.component = "XHS".to_owned();
    }
    let options = kekule::macromolecular::StructureInterpretOptions::default().with_connectivity(
        kekule::macromolecular::ConnectivityOptions::default().with_components(Some(library)),
    );
    let result = mmcif::parse_str(&block(&rows, ""), Default::default())
        .unwrap()
        .interpret(options)
        .unwrap();
    assert_eq!(charges(&result), []);
    assert_eq!(hydrogens(&result, "A", "ND1"), 0);
    assert_eq!(hydrogens(&result, "A", "NE2"), 1);
    assert!(!has_issue(&result, is_hydrogens_missing));
}

#[test]
fn a_lone_first_residue_takes_its_last_place_before_the_next_segment() {
    // A His-tagged sequence whose modelled residues are a lone histidine
    // numbered 1 and alanines numbered 20 to 21: no one numbering fits
    // both, so the histidine takes the last histidine before the
    // alanines, not the tag's first.
    let sequence = [
        "MET", "HIS", "HIS", "HIS", "HIS", "HIS", "HIS", "GLY", "HIS", "SER", "ALA", "ALA",
    ];
    let mut rows = heavy(residue_sites("HIS", "A", 1, [0.0; 3]));
    rows.extend(heavy(residue_sites("ALA", "A", 20, [15.0, 0.0, 0.0])));
    rows.extend(heavy(residue_sites("ALA", "A", 21, [30.0, 0.0, 0.0])));
    let mut text = String::new();
    for (index, chunk) in sequence.chunks(13).enumerate() {
        text.push_str(&format!(
            "SEQRES {:>3} A {:>4}  {}\n",
            index + 1,
            sequence.len(),
            chunk.join(" ")
        ));
    }
    text.push_str(&pdb_text(&rows, 'A', &[21]));
    let result = kekule::pdb::parse_str(&text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap();
    let places = result
        .provenance()
        .instances()
        .iter()
        .flat_map(|instance| instance.atoms())
        .filter(|atom| atom.atom_name() == "CA")
        .map(|atom| (atom.component_id().to_owned(), atom.label_sequence_id()))
        .collect::<Vec<_>>();
    assert_eq!(
        places,
        [
            ("HIS".to_owned(), Some(9)),
            ("ALA".to_owned(), Some(11)),
            ("ALA".to_owned(), Some(12)),
        ]
    );
}

/// `SEQRES` records of chain `chain` listing `sequence`.
pub(super) fn seqres(chain: char, sequence: &[&str]) -> String {
    sequence
        .chunks(13)
        .enumerate()
        .map(|(serial, names)| {
            let names = names
                .iter()
                .map(|name| format!("{name:>3}"))
                .collect::<Vec<_>>()
                .join(" ");
            format!(
                "SEQRES {:>3} {chain} {:>4}  {names}\n",
                serial + 1,
                sequence.len()
            )
        })
        .collect()
}

/// Residues of chain `A` without hydrogens or `OXT`, numbered from
/// `first`, apart from each other.
pub(super) fn separate_residues(components: &[&str], first: i32) -> Vec<Site> {
    let mut rows = Vec::new();
    for (step, &component) in (0..).zip(components) {
        let offset = [12.0 * f64::from(step), 0.0, 0.0];
        rows.extend(without(
            heavy(residue_sites(component, "A", first + step, offset)),
            &["OXT"],
        ));
    }
    rows
}

/// The formal charge and total hydrogens, after perception, of atom `name`
/// of the PDB residue numbered `number`.
fn pdb_state_at(result: &StructureInterpretation, number: i32, name: &str) -> (i8, usize) {
    let mut structure = result.structure().clone();
    structure.perceive().unwrap();
    let number = number.to_string();
    let atom = result
        .provenance()
        .instances()
        .iter()
        .flat_map(|instance| instance.atoms())
        .find(|atom| atom.author_sequence_id() == Some(number.as_str()) && atom.atom_name() == name)
        .unwrap_or_else(|| panic!("{number} {name}"))
        .atom();
    let molecule = structure
        .topology()
        .instance(atom.instance())
        .unwrap()
        .molecule();
    (
        molecule.atom(atom.atom()).unwrap().formal_charge(),
        molecule.total_hydrogens(atom.atom()).unwrap(),
    )
}

fn sequence_not_placed(result: &StructureInterpretation) -> bool {
    has_issue(result, |message| {
        message
            == "The SEQRES sequence of chain \"A\" does not fit its modelled residues. They keep \
                their record order."
    })
}

#[test]
fn a_sequence_with_a_substituted_residue_places_its_chain() {
    // Residues 2 to 4 of a mutant whose SEQRES lists TRP where the model
    // has PHE: the sequence still places them, so the N of residue 2 is an
    // amide after a gap.
    let rows = separate_residues(&["GLY", "PHE", "LYS"], 2);
    let text = seqres('A', &["SER", "GLY", "TRP", "LYS", "ALA"]) + &pdb_text(&rows, 'A', &[4]);
    let result = read_pdb(&text);
    assert!(!sequence_not_placed(&result));
    assert_eq!(pdb_state_at(&result, 2, "N"), (0, 1));
    assert_eq!(pdb_state_at(&result, 4, "NZ"), (1, 3));
    assert!(has_issue(&result, |message| is_unmodelled(message)
        && message.starts_with("Atom \"C\" of ")
        && message.contains(" (component \"LYS\") has no bond ")));

    // A sequence that fits none of them is reported, and the residues keep
    // their record order: the first is the chain's start.
    let text = seqres('A', &["ALA"; 5]) + &pdb_text(&rows, 'A', &[4]);
    let result = read_pdb(&text);
    assert!(sequence_not_placed(&result));
    assert_eq!(pdb_state_at(&result, 2, "N"), (1, 3));
}

#[test]
fn caps_a_sequence_does_not_list_take_the_places_next_to_their_residues() {
    // An acetyl cap before three glycines and an N-methyl cap after them,
    // which SEQRES leaves out.
    let mut rows = vec![
        cap_site("C", "C", "ACE", 0, [-14.0, 0.0, 0.0]),
        cap_site("O", "O", "ACE", 0, [-14.0, 1.2, 0.0]),
        cap_site("CH3", "C", "ACE", 0, [-15.3, -0.7, 0.0]),
    ];
    rows.extend(separate_residues(&["GLY", "GLY", "GLY"], 1));
    rows.push(cap_site("N", "N", "NME", 4, [40.0, 0.0, 0.0]));
    rows.push(cap_site("C", "C", "NME", 4, [41.4, 0.0, 0.0]));
    let text = seqres('A', &["GLY"; 3]) + &pdb_text(&rows, 'A', &[4]);
    let text = text
        .lines()
        .map(|line| {
            if line.contains(" ACE ") || line.contains(" NME ") {
                line.replacen("ATOM  ", "HETATM", 1)
            } else {
                line.to_owned()
            }
        })
        .collect::<Vec<_>>()
        .join("\n");
    let result = read_pdb(&text);
    assert!(!sequence_not_placed(&result), "{:?}", issues(&result));
    let places = result
        .structure()
        .topology()
        .chains()
        .flat_map(|chain| chain.residues())
        .map(|residue| (residue.name().to_owned(), residue.label_seq_id()))
        .collect::<Vec<_>>();
    assert_eq!(
        places,
        [("ACE", 1), ("GLY", 2), ("GLY", 3), ("GLY", 4), ("NME", 5)]
            .map(|(name, place)| (name.to_owned(), Some(place)))
    );
}

fn cap_site(name: &str, element: &str, component: &str, sequence: i32, point: [f64; 3]) -> Site {
    Site {
        element: element.to_owned(),
        name: name.to_owned(),
        component: component.to_owned(),
        asym: "A".to_owned(),
        sequence,
        point,
        occupancy: None,
        charge: None,
    }
}

#[test]
fn a_break_inside_a_chain_without_a_sequence_is_a_gap() {
    // Glycines 1 and 5 of chain A without hydrogens or SEQRES, the first
    // without OXT, in one run of records: the break between them is a gap,
    // so the N of the second is an amide.
    let rows = [
        separate_residues(&["GLY"], 1),
        heavy(residue_sites("GLY", "A", 5, [12.0, 0.0, 0.0])),
    ]
    .concat();
    let gap = read_pdb(&pdb_text(&rows, 'A', &[5]));
    assert_eq!(pdb_state_at(&gap, 5, "N"), (0, 1));
    assert!(has_issue(&gap, |message| is_link_missing(message)
        && message.starts_with("Atom \"C\" of ")));

    // A TER record between them ends the chain there: each glycine is a
    // molecule of its own, a free amino acid with its ammonium.
    let ended = read_pdb(&pdb_text(&rows, 'A', &[1, 5]));
    assert_eq!(pdb_state_at(&ended, 5, "N"), (1, 3));
    assert!(!has_issue(&ended, open_link));

    // So does OXT before the break, whatever the residue after it shows.
    let rows = [
        heavy(residue_sites("GLY", "A", 1, [0.0; 3])),
        heavy(residue_sites("GLY", "A", 5, [12.0, 0.0, 0.0])),
    ]
    .concat();
    let ended = read_pdb(&pdb_text(&rows, 'A', &[5]));
    assert_eq!(pdb_state_at(&ended, 5, "N"), (1, 3));
    assert!(!has_issue(&ended, open_link));
}

#[test]
fn lower_numbers_and_other_linkages_start_a_molecule() {
    // Two glycine dipeptides and a DNA dinucleotide in one blank chain,
    // without TER or SEQRES: residue numbers restart for the second
    // dipeptide, and the linkage changes for the DNA.
    let dipeptide = |shift: f64| {
        heavy(glycine_pair())
            .into_iter()
            .map(|mut site| {
                site.sequence -= 1;
                site.point[1] += shift;
                site
            })
            .collect::<Vec<_>>()
    };
    let mut rows = dipeptide(0.0);
    rows.extend(dipeptide(30.0));
    let first = without(
        heavy(residue_sites("DA", "A", 3, [0.0, 60.0, 0.0])),
        &["OP3"],
    );
    let oxygen = point(&first, "O3'");
    let phosphorus = point(&residue_sites("DA", "A", 4, [0.0; 3]), "P");
    let shift = [0, 1, 2].map(|axis| oxygen[axis] - phosphorus[axis] + [1.6, 0.0, 0.0][axis]);
    rows.extend(first);
    rows.extend(without(heavy(residue_sites("DA", "A", 4, shift)), &["OP3"]));
    let read = read_pdb(&pdb_text(&rows, ' ', &[]));
    // A writer finds the same molecules.
    let (text, _) = kekule::pdb::write(&read, Default::default()).unwrap();
    for result in [read, read_pdb(&text)] {
        assert_eq!(result.structure().topology().instance_count(), 3);
        let mut structure = result.structure().clone();
        structure.perceive().unwrap();
        let amines = result
            .provenance()
            .instances()
            .iter()
            .flat_map(|instance| instance.atoms())
            .filter(|atom| atom.author_sequence_id() == Some("1") && atom.atom_name() == "N")
            .map(|atom| {
                let atom = atom.atom();
                let molecule = structure
                    .topology()
                    .instance(atom.instance())
                    .unwrap()
                    .molecule();
                (
                    molecule.atom(atom.atom()).unwrap().formal_charge(),
                    molecule.total_hydrogens(atom.atom()).unwrap(),
                )
            })
            .collect::<Vec<_>>();
        assert_eq!(amines, [(1, 3), (1, 3)]);
        let open = issues(&result)
            .into_iter()
            .filter(|message| open_link(message))
            .collect::<Vec<_>>();
        assert_eq!(open, Vec::<String>::new());
    }
}

#[test]
fn a_link_joins_residues_whatever_their_numbers() {
    // Chain B's dipeptide is numbered 5, 1. Both chains are named A in PDB,
    // so no SEQRES places them, but the peptide bond keeps 5 and 1 one
    // molecule.
    let mut rows = heavy(glycine_pair());
    rows.extend(heavy(glycine_pair()).into_iter().map(|mut site| {
        site.asym = "B".to_owned();
        site.point[1] += 30.0;
        site
    }));
    let text = block(&rows, "")
        .lines()
        .map(|line| {
            if line == "_atom_site.pdbx_formal_charge" {
                format!(
                    "{line}
_atom_site.auth_seq_id
_atom_site.auth_asym_id"
                )
            } else if line.starts_with("ATOM") {
                let fields = line.split_whitespace().collect::<Vec<_>>();
                let number = match (fields[5], fields[6]) {
                    ("B", "2") => 5,
                    ("B", _) => 1,
                    (_, number) => number.parse().unwrap(),
                };
                format!("{line} {number} A")
            } else {
                line.to_owned()
            }
        })
        .collect::<Vec<_>>()
        .join(
            "
",
        );
    let result = mmcif::parse_str(&text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap();
    let (text, _) = kekule::pdb::write(&result, Default::default()).unwrap();
    assert!(
        text.contains("GLY A   5") && text.contains("GLY A   1"),
        "{text}"
    );
    let reread = read_pdb(&text);
    assert_eq!(reread.structure().topology().instance_count(), 2);
    assert_eq!(
        charges(&reread),
        charged(&[
            ("A", "N", 1),
            ("A", "OXT", -1),
            ("A", "N", 1),
            ("A", "OXT", -1)
        ])
    );
    assert_eq!(issues(&reread), [protonation_assumed(&[("GLY", 2)])]);
}

#[test]
fn chains_sharing_a_letter_get_no_merged_sequence() {
    // Two chains named A, each a dipeptide whose first N is an open amide:
    // one SEQRES sequence for the letter would join theirs, so none is
    // written. A reader would make the amides ammoniums: writing them
    // fails, or reports them under Omit.
    let sequenced = |asym: &str, offset: f64| {
        let mut rows = separate_residues(&["GLY", "ALA"], 2);
        for site in &mut rows {
            site.asym = asym.to_owned();
            site.point[1] += offset;
        }
        rows
    };
    let rows = [sequenced("A", 0.0), sequenced("B", 30.0)].concat();
    let mut text = with_entity(&block(&rows, &entity_sequence(&["SER", "GLY", "ALA"])));
    text = text.replace(
        "_atom_site.label_asym_id\n",
        "_atom_site.label_asym_id\n_atom_site.auth_asym_id\n",
    );
    text = text
        .lines()
        .map(|line| {
            if !line.starts_with("ATOM ") {
                return line.to_owned();
            }
            let mut fields = line.split(' ').collect::<Vec<_>>();
            fields.insert(6, "A");
            fields.join(" ")
        })
        .collect::<Vec<_>>()
        .join("\n");
    let result = read_mmcif(&text);
    assert_eq!(state_at(&result, "A", 2, "N"), (0, 1));
    assert!(kekule::pdb::write(&result, Default::default()).is_err());
    let omit = kekule::diagnostics::UnrepresentablePolicy::Omit;
    let options = kekule::pdb::PdbWriteOptions::default()
        .with_implicit_hydrogens(omit)
        .with_chemistry(omit);
    let (written, report) = kekule::pdb::write(&result, options).unwrap();
    assert!(!written.contains("SEQRES"), "{written}");
    assert!(
        report
            .omissions()
            .iter()
            .any(|omission| matches!(omission, kekule::diagnostics::WriteOmission::ImplicitHydrogens { atoms } if *atoms > 0)),
        "{:?}",
        report.omissions()
    );
}

const TRNA: &str = include_str!("../fixtures/mmcif/1EHZ.cif");
const CRAMBIN: &str = include_str!("../fixtures/pdb/1CRN.pdb");

pub(super) fn read_pdb(text: &str) -> StructureInterpretation {
    kekule::pdb::parse_str(text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
}

pub(super) fn read_mmcif(text: &str) -> StructureInterpretation {
    mmcif::parse_str(text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
}

/// The messages of linking atoms without their link, each residue named by
/// its place.
fn links_missing(result: &StructureInterpretation) -> Vec<String> {
    result
        .report()
        .issues()
        .iter()
        .map(|issue| issue.message())
        .filter(|message| open_link(message))
        .map(label_named)
        .collect()
}

#[test]
fn a_three_prime_gap_round_trips() {
    // 1EHZ without A76, the last of its 76 nucleotides: C75's O3' links to
    // the absent residue, so it keeps no hydrogen.
    let text = TRNA
        .lines()
        .filter(|line| !(line.starts_with("ATOM") && line.contains(" A   A 1 76 ")))
        .collect::<Vec<_>>()
        .join(
            "
",
        );
    let source = read_mmcif(&text);
    let open = [unmodelled("A", 75, "C", "O3'")];
    assert_eq!(links_missing(&source), open);
    assert_eq!(state_at(&source, "A", 75, "O3'"), (0, 0));
    // mmCIF states the sequence, from which readers find the gap again.
    let (text, _) = mmcif::write([&source], Default::default()).unwrap();
    assert!(text.contains("_entity_poly_seq.mon_id"), "{text}");
    let reread = read_mmcif(&text);
    assert_eq!(links_missing(&reread), open);
    assert_eq!(state_at(&reread, "A", 75, "O3'"), (0, 0));
    // So does PDB, with `SEQRES`.
    let (text, _) = kekule::pdb::write(&source, Default::default()).unwrap();
    assert!(
        text.starts_with("SEQRES   1 A   76    G   C   G   G"),
        "{text}"
    );
    let reread = read_pdb(&text);
    assert_eq!(links_missing(&reread), open);
    assert_eq!(state_at(&reread, "A", 75, "O3'"), (0, 0));
    assert_eq!(
        kekule::pdb::write(&reread, Default::default()).unwrap().0,
        text
    );
}

#[test]
fn a_chain_break_inside_a_sequenced_chain_round_trips_through_pdb() {
    // Alanines 1 and 2 of a sequence of two, both modelled but 10 Å apart:
    // the sequence opens the C of the first and the N of the second.
    let mut rows = without(heavy(sites("ALA")), &["OXT"]);
    rows.extend(heavy(residue_sites("ALA", "A", 2, [10.0, 0.0, 0.0])));
    let source = read_sequenced(&rows, &["ALA", "ALA"]);
    let open = [
        link_missing("A", 1, "ALA", "C"),
        link_missing("A", 2, "ALA", "N"),
    ];
    assert_eq!(links_missing(&source), open);
    assert_eq!(state_at(&source, "A", 2, "N"), (0, 1));
    // Only `SEQRES` tells a PDB reader that the chain continues.
    let (text, _) = kekule::pdb::write(&source, Default::default()).unwrap();
    assert!(
        text.starts_with(
            "SEQRES   1 A    2  ALA ALA
"
        ),
        "{text}"
    );
    let reread = read_pdb(&text);
    assert_eq!(links_missing(&reread), open);
    assert_eq!(state_at(&reread, "A", 1, "C"), (0, 0));
    assert_eq!(state_at(&reread, "A", 2, "N"), (0, 1));
    assert_eq!(
        kekule::pdb::write(&reread, Default::default()).unwrap().0,
        text
    );
}

#[test]
fn a_sequenced_heterogen_a_reader_cannot_place_follows_the_ter() {
    // Ethylene glycol takes place 3 of the sequence. Its `HETATM` records
    // have no linking atom and no polymer template, so a PDB reader takes
    // it as no polymer residue: the `TER` comes before it.
    let mut rows = without(heavy(sites("ALA")), &["OXT"]);
    let carbon = point(&rows, "C");
    let next = heavy(residue_sites("ALA", "A", 2, [0.0; 3]));
    let nitrogen = point(&next, "N");
    let shift = [0, 1, 2].map(|axis| carbon[axis] - nitrogen[axis] + [1.33, 0.0, 0.0][axis]);
    rows.extend(heavy(residue_sites("ALA", "A", 2, shift)));
    rows.extend(heavy(residue_sites("EDO", "A", 3, [0.0, 10.0, 0.0])));
    let source = read_sequenced(&rows, &["ALA", "ALA", "EDO"]);
    let (text, _) = kekule::pdb::write(&source, Default::default()).unwrap();
    let ter = text
        .lines()
        .position(|line| line.starts_with("TER"))
        .unwrap();
    let glycol = text
        .lines()
        .position(|line| line.contains(" EDO "))
        .unwrap();
    assert!(ter < glycol, "{text}");
    assert!(
        text.starts_with(
            "SEQRES   1 A    3  ALA ALA EDO
"
        ),
        "{text}"
    );
    let reread = read_pdb(&text);
    assert_eq!(
        kekule::pdb::write(&reread, Default::default()).unwrap().0,
        text
    );
}

/// Whether a write report lists charges readers do not give back.
fn omits_charges(report: &kekule::diagnostics::WriteReport) -> bool {
    report.omissions().iter().any(|omission| {
        matches!(
            omission,
            kekule::diagnostics::WriteOmission::FormalCharges { .. }
        )
    })
}

#[test]
fn written_charges_read_back_as_they_are() {
    // Entries as RCSB writes them, without hydrogens.
    for source in [read_pdb(CRAMBIN), read_mmcif(TRNA)] {
        let (text, report) = kekule::pdb::write(&source, Default::default()).unwrap();
        assert!(!omits_charges(&report), "{report:?}");
        let (_, report) = mmcif::write([&source], Default::default()).unwrap();
        assert!(!omits_charges(&report), "{report:?}");
        assert_eq!(sorted_charges(&read_pdb(&text)), sorted_charges(&source));
    }
    // A model with every hydrogen, as Maestro writes it: lysine 1 charged
    // with three hydrogens on NZ, lysine 2 neutral with two.
    let mut rows = residue_sites("LYS", "A", 1, [0.0; 3]);
    rows.extend(without(
        residue_sites("LYS", "B", 1, [10.0, 0.0, 0.0]),
        &["HZ3"],
    ));
    let source = read(&rows, "");
    assert_eq!(state_at(&source, "A", 1, "NZ").0, 1);
    assert_eq!(state_at(&source, "B", 1, "NZ").0, 0);
    let (text, report) = kekule::pdb::write(&source, Default::default()).unwrap();
    assert!(!omits_charges(&report), "{report:?}");
    assert_eq!(sorted_charges(&read_pdb(&text)), sorted_charges(&source));
    let (text, report) = mmcif::write([&source], Default::default()).unwrap();
    assert!(!omits_charges(&report), "{report:?}");
    assert_eq!(sorted_charges(&read_mmcif(&text)), sorted_charges(&source));
}

/// Nonzero formal charges as `(atom name, charge)`, sorted: PDB chains are
/// not mmCIF asyms.
fn sorted_charges(result: &StructureInterpretation) -> Vec<(String, i8)> {
    let mut charges = charges(result)
        .into_iter()
        .map(|(_, name, charge)| (name, charge))
        .collect::<Vec<_>>();
    charges.sort();
    charges
}

#[test]
fn a_metal_bound_amine_keeps_its_hydrogens() {
    // A38's N6 coordinates a magnesium in 1EHZ. An amine with a neutral
    // template does not give its hydrogen to the metal.
    let source = read_mmcif(TRNA);
    assert_eq!(state_at(&source, "A", 38, "N6"), (0, 2));
    let at = format!(" of {} (component ", residue("A", 38));
    assert!(!source.report().issues().iter().any(|issue| {
        let message = label_named(issue.message());
        message.contains("\"N6\"")
            && message.contains(&at)
            && (message.ends_with(" coordinates a metal in place of a hydrogen.")
                || message.ends_with(" coordinate metals in place of hydrogens."))
    }));
}

/// Crambin with a C-terminal cap of `cap`'s atoms in place of OXT, before
/// the chain's `TER`: each atom's name, element, and distance from the C.
fn capped_crambin(cap: &str, atoms: &[(&str, &str, f64)]) -> String {
    let carbon = [12.4, 5.982, 9.869];
    let oxt = [12.703, 4.973, 10.746];
    let direction = [0, 1, 2].map(|axis| oxt[axis] - carbon[axis]);
    let length = direction
        .iter()
        .map(|value| value * value)
        .sum::<f64>()
        .sqrt();
    let mut cap_records = String::new();
    for (index, &(name, element, distance)) in atoms.iter().enumerate() {
        let point = [0, 1, 2].map(|axis| carbon[axis] + distance * direction[axis] / length);
        cap_records.push_str(&format!(
            "HETATM{:>5}  {name:<3} {cap} A  47    {:>8.3}{:>8.3}{:>8.3}  1.00  7.86          {element:>2}\n",
            327 + index,
            point[0],
            point[1],
            point[2],
        ));
    }
    let mut text = String::new();
    for line in CRAMBIN.lines() {
        if line.starts_with("ATOM    327  OXT") {
            continue;
        }
        if line.starts_with("TER ") {
            text.push_str(&cap_records);
        }
        text.push_str(line);
        text.push('\n');
    }
    text
}

#[test]
fn a_capped_chain_ends_after_its_cap() {
    for (cap, atoms) in [
        ("NH2", &[("N", "N", 1.33)][..]),
        ("NME", &[("N", "N", 1.33), ("C", "C", 2.75)]),
    ] {
        let source = read_pdb(&capped_crambin(cap, atoms));
        let carbon = source
            .provenance()
            .instances()
            .iter()
            .flat_map(|instance| instance.atoms())
            .find(|atom| {
                atom.component_id() == "ASN"
                    && atom.atom_name() == "C"
                    && atom.author_sequence_id() == Some("46")
            })
            .unwrap()
            .atom();
        let molecule = source
            .structure()
            .topology()
            .instance(carbon.instance())
            .unwrap()
            .molecule();
        assert!(
            molecule.neighbors(carbon.atom()).unwrap().any(|other| {
                molecule.atom(other).unwrap().element() == kekule::molecule::Element::N
            }),
            "{cap}"
        );
        let (text, _) = kekule::pdb::write(&source, Default::default()).unwrap();
        // `TER` follows the cap, which stays part of the chain.
        let lines = text.lines().collect::<Vec<_>>();
        let ter = lines
            .iter()
            .position(|line| line.starts_with("TER"))
            .unwrap();
        assert!(lines[ter - 1].contains(cap), "{cap}: {}", lines[ter - 1]);
        let reread = read_pdb(&text);
        assert_eq!(
            kekule::pdb::write(&reread, Default::default()).unwrap().0,
            text,
            "{cap}"
        );
    }
}

#[test]
fn a_chain_without_its_first_residues_keeps_its_places() {
    // Crambin without residues 1 to 3: SEQRES places the rest at 4 to 46,
    // in PDB and mmCIF alike.
    let text = CRAMBIN
        .lines()
        .filter(|line| {
            let record = line.get(..6).unwrap_or("");
            let number = line
                .get(22..26)
                .and_then(|text| text.trim().parse::<i32>().ok());
            !(matches!(record, "ATOM  " | "HETATM") && number.is_some_and(|number| number <= 3))
                && !line.starts_with("SSBOND   1")
        })
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    let places = |result: &StructureInterpretation| {
        result
            .provenance()
            .instances()
            .iter()
            .flat_map(|instance| instance.atoms())
            .filter(|atom| atom.atom_name() == "CA")
            .map(|atom| atom.label_sequence_id())
            .collect::<Vec<_>>()
    };
    let expected = (4..=46).map(Some).collect::<Vec<_>>();
    let source = read_pdb(&text);
    assert_eq!(places(&source), expected);
    let (written, _) = kekule::pdb::write(&source, Default::default()).unwrap();
    assert!(
        written.starts_with("SEQRES   1 A   46  THR THR CYS CYS PRO SER"),
        "{written}"
    );
    let reread = read_pdb(&written);
    assert_eq!(places(&reread), expected);
    assert_eq!(
        kekule::pdb::write(&reread, Default::default()).unwrap().0,
        written
    );
    let (written, _) = mmcif::write([&source], Default::default()).unwrap();
    assert_eq!(places(&read_mmcif(&written)), expected);
}

/// Each heavy atom's formal charge and total hydrogens after perception, by
/// chain, residue number, and atom name. A residue's number is its place, or
/// its author number where it states no place, as a non-polymer residue
/// written to mmCIF does.
fn heavy_states(structure: &Structure) -> BTreeMap<(String, Option<i32>, String), (i8, usize)> {
    let mut structure = structure.clone();
    structure.perceive().unwrap();
    structure
        .topology()
        .atoms()
        .filter(|atom| atom.atom().element().atomic_number() != 1)
        .map(|atom| {
            let site = atom.atom_site().unwrap();
            let residue = site.residue();
            let key = (
                residue.chain().label_id().to_owned(),
                residue.label_seq_id().or_else(|| {
                    residue
                        .author_seq_id()
                        .and_then(|number| number.parse().ok())
                }),
                site.metadata().label_atom_id().unwrap().to_owned(),
            );
            let state = (atom.atom().formal_charge(), atom.total_hydrogens().unwrap());
            (key, state)
        })
        .collect()
}

/// The state of atom `name` of residue `sequence` of chain `asym`.
fn heavy_state(structure: &Structure, asym: &str, sequence: i32, name: &str) -> (i8, usize) {
    heavy_states(structure)[&(asym.to_owned(), Some(sequence), name.to_owned())]
}

/// `structure` without the atoms `doomed` picks.
fn deleting(structure: &Structure, doomed: impl Fn(AtomView<'_>) -> bool) -> Structure {
    let mut editor = structure.to_editor();
    let ids = editor.topology().atom_ids().collect::<Vec<_>>();
    let atoms = structure
        .topology()
        .atoms()
        .filter(|atom| doomed(*atom))
        .map(|atom| ids[atom.index().index()])
        .collect::<Vec<_>>();
    editor.delete_atoms(atoms).unwrap();
    editor.finish().unwrap()
}

fn in_residue(atom: AtomView<'_>, asym: &str, sequence: i32) -> bool {
    atom.residue().is_some_and(|residue| {
        residue.chain().label_id() == asym && residue.label_seq_id() == Some(sequence)
    })
}

#[test]
fn deleting_a_residue_beside_a_gap_caps_the_cut_and_keeps_the_open_end() {
    // Alanines 2 and 3 of four: each has an open end at a gap and a peptide
    // bond to the other.
    let source = inner_alanines();
    let source = source.structure();
    assert_eq!(heavy_state(source, "A", 2, "C"), (0, 0));
    assert_eq!(heavy_state(source, "A", 3, "N"), (0, 1));

    let first = deleting(source, |atom| in_residue(atom, "A", 3));
    assert_eq!(heavy_state(&first, "A", 2, "C"), (0, 1));
    assert_eq!(heavy_state(&first, "A", 2, "N"), (0, 1));

    let second = deleting(source, |atom| in_residue(atom, "A", 2));
    assert_eq!(heavy_state(&second, "A", 3, "N"), (0, 2));
    assert_eq!(heavy_state(&second, "A", 3, "C"), (0, 0));
}

#[test]
fn stripping_hydrogens_from_a_read_protein_keeps_its_ph_7_states() {
    let mut rows = Vec::new();
    for (index, component) in ["ASP", "GLU", "HIS", "LYS", "ARG", "CYS", "TYR"]
        .into_iter()
        .enumerate()
    {
        let asym = ["A", "B", "C", "D", "E", "F", "G"][index];
        let offset = [20.0 * index as f64, 0.0, 0.0];
        rows.extend(heavy(residue_sites(component, asym, 1, offset)));
    }
    let heavy_read = read(&rows, "");
    let expected = heavy_states(heavy_read.structure());
    assert_eq!(
        expected[&("D".to_owned(), Some(1), "NZ".to_owned())],
        (1, 3)
    );
    assert_eq!(
        expected[&("A".to_owned(), Some(1), "OD2".to_owned())],
        (-1, 0)
    );

    // The pH 7 states with their hydrogens as atoms, written and read back.
    let mut editor = heavy_read.structure().to_editor();
    let atoms = editor.topology().atom_ids().collect::<Vec<_>>();
    editor
        .add_hydrogens(atoms, AddHydrogensOptions::default())
        .unwrap();
    let protonated = editor.finish().unwrap();
    let (text, _) = mmcif::write([&protonated], Default::default()).unwrap();
    let protein = mmcif::parse_str(&text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap();
    let protein = protein.structure();
    assert_eq!(heavy_states(protein), expected);

    let hydrogen = |atom: AtomView<'_>| atom.atom().element().atomic_number() == 1;
    let explicit = protein.topology().atoms().filter(|atom| hydrogen(*atom));
    let total = expected.values().map(|&(_, count)| count).sum::<usize>();
    assert_eq!(explicit.count(), total);
    let stripped = deleting(protein, hydrogen);
    assert_eq!(
        stripped
            .topology()
            .atoms()
            .filter(|atom| hydrogen(*atom))
            .count(),
        0
    );
    assert_eq!(heavy_states(&stripped), expected);

    let heavy_atoms = protein
        .topology()
        .atoms()
        .filter(|atom| !hydrogen(*atom))
        .map(|atom| atom.id());
    let selection = AtomSelection::from_atoms(protein.shared_topology(), heavy_atoms).unwrap();
    assert_eq!(heavy_states(&protein.subset(&selection).unwrap()), expected);
}

/// Each atom of a read residue after perception as `(name, formal charge,
/// implicit hydrogens, bond valence)`; the valence is the same in every
/// Kekulé form of one molecule.
fn perceived_atoms(result: &StructureInterpretation) -> Vec<(String, i8, Option<usize>, usize)> {
    let mut structure = result.structure().clone();
    structure.perceive().unwrap();
    let topology = structure.topology();
    result
        .provenance()
        .instances()
        .iter()
        .flat_map(|instance| instance.atoms())
        .map(|provenance| {
            let atom = topology.atom(provenance.atom()).unwrap();
            let valence = atom
                .bonds()
                .map(|bond| match bond.bond().order() {
                    BondOrder::Double => 2,
                    BondOrder::Triple => 3,
                    _ => 1,
                })
                .sum();
            (
                provenance.atom_name().to_owned(),
                atom.atom().formal_charge(),
                atom.implicit_hydrogens(),
                valence,
            )
        })
        .collect()
}

#[test]
fn aromatic_bond_tables_read_every_protonation_state_as_explicit_orders_do() {
    // Writers such as Maestro state ring bonds in the block's own table as
    // `arom`. Each protonation state of a bundled residue with aromatic
    // bonds, its template and every variant, reads from such a table as
    // from a table of the template's orders: the hydrogens choose the
    // state, and localization orders the ring.
    let library = ComponentLibrary::bundled();
    let mut states = 0;
    for component in library.components() {
        if component.variant().is_some() || library.variants(component.id()).len() == 0 {
            continue;
        }
        let ideal = sites(component.id());
        for state in std::iter::once(component).chain(library.variants(component.id())) {
            if !state.bonds().iter().any(|bond| bond.aromatic()) {
                continue;
            }
            let label = format!("{} {:?}", state.id(), state.variant());
            let named = |name: &str| state.atoms().iter().any(|atom| atom.name() == name);
            let state_sites = ideal
                .iter()
                .filter(|site| named(&site.name))
                .cloned()
                .collect::<Vec<_>>();
            assert_eq!(state_sites.len(), state.atoms().len(), "{label}");
            let table = |aromatic: bool| {
                let mut table = String::from(
                    "loop_\n_chem_comp_bond.comp_id\n_chem_comp_bond.atom_id_1\n\
                     _chem_comp_bond.atom_id_2\n_chem_comp_bond.value_order\n",
                );
                for bond in state.bonds() {
                    let order = match bond.order() {
                        _ if aromatic && bond.aromatic() => "arom",
                        ComponentBondOrder::Double => "doub",
                        ComponentBondOrder::Triple => "trip",
                        _ => "sing",
                    };
                    let [a, b] = bond.atoms().map(|index| state.atoms()[index].name());
                    table.push_str(&format!("{} \"{a}\" \"{b}\" {order}\n", state.id()));
                }
                table
            };
            let explicit = perceived_atoms(&read(&state_sites, &table(false)));
            let aromatic = perceived_atoms(&read(&state_sites, &table(true)));
            assert!(
                explicit.iter().all(|atom| atom.2 == Some(0)),
                "{label}: {explicit:?}"
            );
            assert_eq!(aromatic, explicit, "{label}");
            states += 1;
        }
    }
    // HIS and its two neutral tautomers at least.
    assert!(states >= 3, "{states}");
}

#[test]
fn an_amidine_with_one_hydrogen_more_is_the_cation() {
    // Arginine as a component of the caller's library in its neutral form,
    // the imine `CZ=NH2` with one hydrogen, read from the guanidinium.
    let path = format!("{}/data/components/ARG.cif", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(path)
        .unwrap()
        .replace("ARG NH2  NH2  N 1 1", "ARG NH2  NH2  N 0 1")
        .lines()
        .filter(|line| !line.contains("HH22"))
        .map(|line| format!("{line}\n"))
        .collect::<String>()
        .replace("data_ARG", "data_XRG")
        .replace("ARG ", "XRG ");
    let library = kekule::components::ComponentLibrary::from_mmcif(
        &mmcif::parse_str(&text, Default::default()).unwrap(),
    )
    .unwrap();
    let mut rows = sites("ARG");
    for row in &mut rows {
        row.component = "XRG".to_owned();
    }
    let options = kekule::macromolecular::StructureInterpretOptions::default().with_connectivity(
        kekule::macromolecular::ConnectivityOptions::default()
            .with_components(Some(std::sync::Arc::new(library))),
    );
    let result = mmcif::parse_str(&block(&rows, ""), Default::default())
        .unwrap()
        .interpret(options)
        .unwrap();
    assert_eq!(charges(&result), charged(&[("A", "NH2", 1)]));
    assert_eq!(hydrogens(&result, "A", "NH2"), 2);
    assert!(result.into_structure().perceive().is_ok());
}
