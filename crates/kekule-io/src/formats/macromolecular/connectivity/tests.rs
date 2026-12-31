use super::*;

#[test]
fn singleton_component_bond_and_branch_site_are_read_as_scalars() {
    let source = "data_x\nloop_\n_chem_comp_bond.comp_id\n_chem_comp_bond.atom_id_1\n_chem_comp_bond.atom_id_2\n_chem_comp_bond.value_order\nGLY C O doub\nloop_\n_pdbx_branch_scheme.entity_id\n_pdbx_branch_scheme.asym_id\n_pdbx_branch_scheme.num\n_pdbx_branch_scheme.mon_id\n_pdbx_branch_scheme.auth_seq_num\n2 B 1 NAG 10\n";
    for input in [
        source.to_owned(),
        crate::test_fixtures::singleton_loops_as_scalars(source),
    ] {
        let doc = crate::mmcif::parse_str(&input, Default::default()).unwrap();
        let catalog = ConnectivityCatalog::from_block(
            &doc.blocks()[0],
            &raw::ConnectivityOptions::default(),
            LoadedTemplates::default(),
        )
        .unwrap();
        let bond = &catalog.component_bonds["GLY"][0];
        assert_eq!((&*bond.atom_1, &*bond.atom_2), ("C", "O"));
        assert!(matches!(
            bond.order,
            SourceBondOrder::Localized(BondOrder::Double)
        ));
        assert_eq!(catalog.branch_sites.len(), 1);
        let site = &catalog.branch_sites[0];
        assert_eq!(
            (
                &*site.entity_id,
                &*site.asym_id,
                site.number,
                &*site.component_id
            ),
            ("2", "B", 1, "NAG")
        );
        assert_eq!(site.author_sequence_id.as_deref(), Some("10"));
    }
}

use crate::components::ComponentLibrary;
use kekule_core::fixed_u32_id::FixedId;
use crate::formats::macromolecular::Finding;
use crate::formats::{
    BondEvidence, ConnectivityOptions, CoordinationReading, SourceResidueId, SourceResiduePosition,
    StructureInterpretOptions, StructureInterpretation,
};
use kekule_core::topology::AtomIndex;

/// A minimal block whose `rows` are `type name component asym seq x y z`.
/// Coordinates of standard residues are the dictionary's ideal ones.
fn block(rows: &str, extra: &str) -> String {
    records("HETATM", rows, extra)
}

/// Like [`block`]; `ATOM` records make the chain an inferred polymer.
fn records(group: &str, rows: &str, extra: &str) -> String {
    let mut text = format!(
            "data_test\n{extra}\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_seq_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
        );
    for (index, row) in rows
        .lines()
        .map(str::trim)
        .filter(|row| !row.is_empty())
        .enumerate()
    {
        text.push_str(&format!("{group} {} {row}\n", index + 1));
    }
    text
}

fn interpret(text: &str) -> StructureInterpretation {
    crate::mmcif::parse_str(text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
}

/// The messages of report issues other than the entity kinds these minimal
/// blocks omit.
fn issues(result: &StructureInterpretation) -> Vec<String> {
    result
        .report()
        .issues
        .iter()
        .map(|issue| issue.message().to_owned())
        .filter(|message| !message.contains("has no entity type"))
        .collect()
}

/// The messages of `findings`.
fn said(findings: impl IntoIterator<Item = Finding>) -> Vec<String> {
    findings
        .into_iter()
        .map(|finding| finding.to_string())
        .collect()
}

/// The report of residues that took their pH 7 state, as
/// `(component, residues)`.
fn assumed(components: &[(&str, usize)]) -> Finding {
    Finding::ProtonationAssumed {
        components: components
            .iter()
            .map(|&(component, residues)| (component.to_owned(), residues))
            .collect(),
    }
}

/// The report of a residue whose carboxyl terminus lacks `OXT`.
fn open_link(sequence: i32, atom: &str) -> Finding {
    Finding::PolymerLinkMissing {
        residue: residue("A", sequence),
        component_id: "GLY".to_owned(),
        atom_name: atom.to_owned(),
    }
}

fn open_carboxyl(sequence: i32, component: &str) -> Finding {
    Finding::TerminalAtomMissing {
        residue: residue("A", sequence),
        component_id: component.to_owned(),
        atom_name: "OXT".to_owned(),
        anchor: "C".to_owned(),
    }
}

fn line_of(text: &str, needle: &str) -> usize {
    text.lines().position(|line| line.contains(needle)).unwrap() + 1
}

/// Bonds by atom names, order, and evidence.
fn bonds(result: &StructureInterpretation) -> Vec<(String, String, BondOrder, BondEvidence)> {
    let name = |atom| {
        result
            .provenance()
            .atom(atom)
            .unwrap()
            .atom_name()
            .to_owned()
    };
    let topology = result.topology();
    result
        .report()
        .bonds
        .iter()
        .map(|bond| {
            let [a, b] = bond.atoms;
            let order = topology
                .bond_between(a, b)
                .map(|id| topology.bond(id).unwrap().order())
                .unwrap();
            (name(a), name(b), order, bond.evidence.clone())
        })
        .collect()
}

fn order_between(result: &StructureInterpretation, a: &str, b: &str) -> BondOrder {
    bonds(result)
        .into_iter()
        .find(|(left, right, _, _)| (left == a && right == b) || (left == b && right == a))
        .unwrap()
        .2
}

/// Nonzero formal charges by atom name.
fn charges(result: &StructureInterpretation) -> Vec<(String, i8)> {
    let topology = result.topology();
    result
        .provenance()
        .atoms()
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            let atom = atom.as_ref()?;
            let charge = topology
                .atom(AtomIndex::from_index(index))
                .unwrap()
                .formal_charge();
            (charge != 0).then(|| (atom.atom_name().to_owned(), charge))
        })
        .collect()
}

fn residue(asym: &str, sequence: i32) -> SourceResidueId {
    SourceResidueId::from_parts("1", asym, SourceResiduePosition::Label(sequence), None)
}

fn template(component: &str, variant: Option<&str>) -> BondEvidence {
    BondEvidence::Template {
        component_id: component.to_owned(),
        variant: variant.map(str::to_owned),
    }
}

const ASPARTATE: &str = "
        N N ASP A 1 -0.317 1.688 0.066
        C CA ASP A 1 -0.470 0.286 -0.344
        C C ASP A 1 -1.868 -0.180 -0.029
        O O ASP A 1 -2.534 0.415 0.786
        C CB ASP A 1 0.539 -0.580 0.413
        C CG ASP A 1 1.938 -0.195 0.004
        O OD1 ASP A 1 2.109 0.681 -0.810
        O OD2 ASP A 1 2.992 -0.826 0.543
        O OXT ASP A 1 -2.374 -1.256 -0.652
        H H ASP A 1 -0.928 2.289 -0.467
        H H2 ASP A 1 -0.478 1.795 1.056
        H HA ASP A 1 -0.292 0.199 -1.416
        H HB2 ASP A 1 0.419 -0.425 1.485
        H HB3 ASP A 1 0.367 -1.630 0.176
        H HD2 ASP A 1 3.869 -0.545 0.250
        H HXT ASP A 1 -3.275 -1.517 -0.416";

const HISTIDINE: &str = "
        N N HIS A 1 -0.040 -1.210 0.053
        C CA HIS A 1 1.172 -1.709 0.652
        C C HIS A 1 1.083 -3.207 0.905
        O O HIS A 1 0.040 -3.770 1.222
        C CB HIS A 1 1.484 -0.975 1.962
        C CG HIS A 1 2.940 -1.060 2.353
        N ND1 HIS A 1 3.380 -2.075 3.129
        C CD2 HIS A 1 3.960 -0.251 2.046
        C CE1 HIS A 1 4.693 -1.908 3.317
        N NE2 HIS A 1 5.058 -0.801 2.662
        O OXT HIS A 1 2.247 -3.882 0.744
        H H HIS A 1 -0.102 -1.155 -0.950
        H H2 HIS A 1 -0.715 -0.741 0.634
        H HA HIS A 1 1.965 -1.558 -0.089
        H HB2 HIS A 1 1.215 0.087 1.879
        H HB3 HIS A 1 0.859 -1.368 2.775
        H HD1 HIS A 1 2.828 -2.838 3.511
        H HD2 HIS A 1 4.108 0.647 1.479
        H HE1 HIS A 1 5.340 -2.550 3.892
        H HE2 HIS A 1 6.002 -0.428 2.627
        H HXT HIS A 1 2.188 -4.848 0.901";

fn without(rows: &str, atoms: &[&str]) -> String {
    rows.lines()
        .filter(|row| {
            !atoms
                .iter()
                .any(|atom| row.split_whitespace().nth(1) == Some(atom))
        })
        .collect::<Vec<_>>()
        .join("\n")
}

#[test]
fn templates_supply_bonds_and_metal_coordination_is_dative() {
    // The SF4 template flags every Fe-S bond as metal coordination;
    // its sulfides carry -2 and its iron charges are unknown.
    let cluster = interpret(&block(
        "FE FE1 SF4 A 1 40.988 0.074 22.637
             FE FE2 SF4 A 1 39.644 2.319 22.749
             FE FE3 SF4 A 1 42.036 2.170 23.811
             FE FE4 SF4 A 1 41.755 2.132 21.208
             S S1 SF4 A 1 41.267 3.911 22.551
             S S2 SF4 A 1 43.144 0.781 22.394
             S S3 SF4 A 1 39.806 0.980 20.921
             S S4 SF4 A 1 40.200 1.034 24.551",
        "",
    ));
    assert_eq!(cluster.topology().molecule_count(), 1);
    let cluster_bonds = bonds(&cluster);
    assert_eq!(cluster_bonds.len(), 12);
    assert!(cluster_bonds
        .iter()
        .all(|(_, _, order, evidence)| *order == BondOrder::Dative
            && *evidence == template("SF4", None)));
    assert_eq!(
        charges(&cluster),
        [("S1", -2), ("S2", -2), ("S3", -2), ("S4", -2)]
            .map(|(name, charge)| (name.to_owned(), charge))
    );

    // A metal-coordination link between residues is recorded, not
    // bonded: the zinc ion and the cysteine stay separate molecules, and
    // the ion's charge comes from its template. The cysteine, without
    // hydrogens, is a thiolate for the zinc and an ammonium at its N
    // terminus.
    let zinc = interpret(&block(
            "N N CYS A 1 1.585 0.483 -0.081
             C CA CYS A 1 0.141 0.450 0.186
             C C CYS A 1 -0.095 0.006 1.606
             O O CYS A 1 0.685 -0.742 2.143
             C CB CYS A 1 -0.533 -0.530 -0.774
             S SG CYS A 1 -0.247 0.004 -2.484
             ZN ZN ZN B . -0.247 0.004 -4.784",
            "loop_\n_struct_conn.id\n_struct_conn.conn_type_id\n_struct_conn.ptnr1_label_asym_id\n_struct_conn.ptnr1_label_atom_id\n_struct_conn.ptnr1_label_seq_id\n_struct_conn.ptnr2_label_asym_id\n_struct_conn.ptnr2_label_atom_id\n_struct_conn.ptnr2_label_seq_id\nmetalc1 metalc A SG 1 B ZN .\n",
        ));
    assert_eq!(zinc.topology().molecule_count(), 2);
    let cysteine = template("CYS", None);
    let as_strings = |rows: &[(&str, &str, BondOrder, BondEvidence)]| {
        rows.iter()
            .map(|(a, b, order, evidence)| {
                ((*a).to_owned(), (*b).to_owned(), *order, evidence.clone())
            })
            .collect::<Vec<_>>()
    };
    assert_eq!(
        bonds(&zinc),
        as_strings(&[
            ("N", "CA", BondOrder::Single, cysteine.clone()),
            ("CA", "C", BondOrder::Single, cysteine.clone()),
            ("CA", "CB", BondOrder::Single, cysteine.clone()),
            ("C", "O", BondOrder::Double, cysteine.clone()),
            ("CB", "SG", BondOrder::Single, cysteine),
        ])
    );
    assert_eq!(
        charges(&zinc),
        [("N", 1), ("SG", -1), ("ZN", 2)].map(|(name, charge)| (name.to_owned(), charge))
    );
    assert_eq!(
        issues(&zinc),
        said([
            Finding::HydrogenReplacedByCoordination {
                residue: residue("A", 1),
                component_id: "CYS".to_owned(),
                atoms: vec!["SG".to_owned()],
            },
            open_carboxyl(1, "CYS"),
            assumed(&[("CYS", 1)]),
        ])
    );
    let [record] = zinc.provenance().coordination() else {
        panic!("one coordination record");
    };
    let names = |result: &StructureInterpretation| {
        let [record] = result.provenance().coordination() else {
            panic!("one coordination record");
        };
        record.map(|atom| {
            result
                .provenance()
                .atom(atom)
                .unwrap()
                .atom_name()
                .to_owned()
        })
    };
    assert_eq!(names(&zinc), ["SG", "ZN"]);
    let molecule = |atom| zinc.topology().molecule_of(atom).unwrap().index();
    assert_ne!(molecule(record[0]), molecule(record[1]));
    assert_eq!(zinc.report().applied_connections, 1);

    // Written with its provenance, the coordination is a `metalc` row again;
    // a record naming an atom the structure lacks is left out and reported.
    let written = |provenance: &crate::provenance::StructureProvenance| {
        crate::mmcif::write(
            [{
                let mut block = crate::mmcif::MmcifBlockSource::structure(zinc.structure());
                block.entities =
                    crate::mmcif::MmcifEntities::Provenance(std::slice::from_ref(provenance));
                block
            }],
            Default::default(),
        )
        .unwrap()
    };
    let (text, write_report) = written(zinc.provenance());
    assert_eq!(text.matches(" metalc ").count(), 1);
    assert!(write_report.omissions.is_empty());
    let reread = interpret(&text);
    assert_eq!(reread.topology().molecule_count(), 2);
    assert_eq!(names(&reread), ["SG", "ZN"]);
    let mut dangling = zinc.provenance().clone();
    dangling.coordination[0][1] = AtomIndex::from_index(zinc.topology().atom_count());
    let (text, write_report) = written(&dangling);
    assert!(!text.contains("metalc"));
    assert_eq!(
        write_report.omissions,
        [kekule_core::diagnostics::WriteOmission::Coordination { records: 1 }]
    );

    // A structure's own dative bond between residues is written as
    // coordination, which reads back as a record, and is reported so.
    let mut editor = zinc.topology().edit();
    let [sulfur, ion] = zinc.provenance().coordination()[0];
    editor.add_bond(sulfur, ion, BondOrder::Dative).unwrap();
    let (topology, map) = editor.finish().unwrap();
    let bonded = zinc.structure().edited(topology, &map, &[]).unwrap();
    assert_eq!(bonded.topology().molecule_count(), 1);
    let (text, write_report) = crate::mmcif::write([&bonded], Default::default()).unwrap();
    assert_eq!(text.matches(" metalc ").count(), 1);
    assert_eq!(
        write_report.omissions,
        [kekule_core::diagnostics::WriteOmission::CoordinationBonds { bonds: 1 }]
    );
    let reread = interpret(&text);
    assert_eq!(reread.topology().molecule_count(), 2);
    assert_eq!(names(&reread), ["SG", "ZN"]);
}

#[test]
fn model_hydrogens_set_heteroatom_charges_and_select_tautomers() {
    // Without model hydrogens a histidine takes its pH 7 state: neutral,
    // protonated on NE2, with an ammonium and a carboxylate terminus.
    let heavy = interpret(&block(
        &without(
            HISTIDINE,
            &[
                "H", "H2", "HA", "HB2", "HB3", "HD1", "HD2", "HE1", "HE2", "HXT",
            ],
        ),
        "",
    ));
    assert_eq!(
        charges(&heavy),
        [("N".to_owned(), 1), ("OXT".to_owned(), -1)]
    );
    assert_eq!(issues(&heavy), said([assumed(&[("HIS", 1)])]));
    assert_eq!(order_between(&heavy, "ND1", "CE1"), BondOrder::Double);
    assert_eq!(order_between(&heavy, "CE1", "NE2"), BondOrder::Single);

    // An extra amine hydrogen named outside the template, or outside the
    // block's own bond table, bonds to N by its terminal name; with OXT
    // unprotonated the aspartate is a zwitterion.
    let table = "loop_\n_chem_comp_bond.comp_id\n_chem_comp_bond.atom_id_1\n\
            _chem_comp_bond.atom_id_2\n_chem_comp_bond.value_order\n\
            ASP N CA sing\nASP CA C sing\nASP C O doub\nASP C OXT sing\nASP CA CB sing\n\
            ASP CB CG sing\nASP CG OD1 doub\nASP CG OD2 sing\nASP N H sing\nASP N H2 sing\n\
            ASP CA HA sing\nASP CB HB2 sing\nASP CB HB3 sing\nASP OD2 HD2 sing\n";
    for extra in ["", table] {
        let zwitterion = interpret(&block(
            &format!(
                "{}\nH H3 ASP A 1 0.633 1.938 -0.134",
                without(ASPARTATE, &["HXT"])
            ),
            extra,
        ));
        assert_eq!(zwitterion.topology().molecule_count(), 1, "{extra}");
        assert_eq!(
            charges(&zwitterion),
            [("N".to_owned(), 1), ("OXT".to_owned(), -1)],
            "{extra}"
        );
        let named = bonds(&zwitterion)
            .into_iter()
            .filter(|bond| bond.3 == BondEvidence::HydrogenName)
            .collect::<Vec<_>>();
        assert_eq!(
            named,
            [(
                "H3".to_owned(),
                "N".to_owned(),
                BondOrder::Single,
                BondEvidence::HydrogenName
            )],
            "{extra}"
        );
        assert_eq!(
            issues(&zwitterion),
            said([Finding::ProtonationFromHydrogens {
                residue: residue("A", 1),
                component_id: "ASP".to_owned(),
                variant: None,
                charged_atoms: vec![("N".to_owned(), 1), ("OXT".to_owned(), -1)],
            }]),
            "{extra}"
        );
    }

    // A deprotonated side chain carries the charge on its acid oxygen.
    let aspartate = interpret(&block(&without(ASPARTATE, &["HD2"]), ""));
    assert_eq!(charges(&aspartate), [("OD2".to_owned(), -1)]);

    // A ring nitrogen takes one proton whatever its bond orders: the
    // cytosine base (ideal coordinates of the dictionary's DC, without its
    // sugar) protonated at N3, as in i-motif DNA.
    let cytosine = interpret(&block(
        "N N1 DC A 1 -0.267 -0.584 2.528
            C C2 DC A 1 0.270 0.648 2.563
            O O2 DC A 1 0.052 1.424 1.647
            N N3 DC A 1 1.037 1.035 3.581
            C C4 DC A 1 1.291 0.212 4.589
            N N4 DC A 1 2.085 0.622 5.635
            C C5 DC A 1 0.746 -1.088 4.580
            C C6 DC A 1 -0.035 -1.465 3.541
            H H41 DC A 1 2.461 1.516 5.636
            H H42 DC A 1 2.265 0.019 6.373
            H H5 DC A 1 0.943 -1.771 5.394
            H H6 DC A 1 -0.467 -2.454 3.514
            H H3 DC A 1 1.431 2.041 3.589",
        "",
    ));
    assert_eq!(charges(&cytosine), [("N3".to_owned(), 1)]);
    assert_eq!(
        issues(&cytosine),
        said([
            Finding::HydrogenAttachedByDistance {
                residue: residue("A", 1),
                atom_name: "H3".to_owned(),
                heavy_atom_name: "N3".to_owned(),
            },
            Finding::ProtonationFromHydrogens {
                residue: residue("A", 1),
                component_id: "DC".to_owned(),
                variant: None,
                charged_atoms: vec![("N3".to_owned(), 1)],
            },
            Finding::AtomsMissing {
                residue: residue("A", 1),
                component_id: "DC".to_owned(),
                atoms: ["O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "C1'"]
                    .map(str::to_owned)
                    .to_vec(),
            },
        ])
    );

    // A histidine without ring hydrogens lacks them: it is the neutral
    // tautomer with one hydrogen missing, not an imidazolate.
    let bare_ring = interpret(&block(&without(HISTIDINE, &["HD1", "HE2"]), ""));
    assert_eq!(charges(&bare_ring), []);
    assert_eq!(
        issues(&bare_ring),
        said([
            Finding::ProtonationFromHydrogens {
                residue: residue("A", 1),
                component_id: "HIS".to_owned(),
                variant: Some("NE2-protonated".to_owned()),
                charged_atoms: Vec::new(),
            },
            Finding::HydrogensMissing {
                residue: residue("A", 1),
                component_id: "HIS".to_owned(),
                atoms: vec!["NE2".to_owned()],
            },
        ])
    );

    // Missing ring hydrogens select a neutral tautomer, whose ring bonds
    // follow the hydrogen.
    for (removed, variant, nd1_ce1, ce1_ne2) in [
        (
            "HD1",
            "NE2-protonated",
            BondOrder::Double,
            BondOrder::Single,
        ),
        (
            "HE2",
            "ND1-protonated",
            BondOrder::Single,
            BondOrder::Double,
        ),
    ] {
        let tautomer = interpret(&block(&without(HISTIDINE, &[removed]), ""));
        assert_eq!(charges(&tautomer), [], "{variant}");
        assert_eq!(
            issues(&tautomer),
            said([Finding::ProtonationFromHydrogens {
                residue: residue("A", 1),
                component_id: "HIS".to_owned(),
                variant: Some(variant.to_owned()),
                charged_atoms: Vec::new(),
            }])
        );
        assert_eq!(order_between(&tautomer, "ND1", "CE1"), nd1_ce1, "{variant}");
        assert_eq!(order_between(&tautomer, "CE1", "NE2"), ce1_ne2, "{variant}");
    }
}

const UNKNOWN_LIGAND: &str = "
        C C1 XYZ A 1 0.0 0.0 0.0
        C C2 XYZ A 1 1.5 0.0 0.0
        O O1 XYZ A 1 2.0 1.2 0.0";

#[test]
fn residues_without_template_charges_take_the_charges_their_bonds_imply() {
    // wwPDB entry files state component bond orders but no charges. A
    // quaternary nitrogen takes +1 and a tetrahedral boron -1; a carbon
    // with five bonds fits neither and stays neutral.
    let mut table = String::from(
            "loop_\n_chem_comp_bond.comp_id\n_chem_comp_bond.atom_id_1\n_chem_comp_bond.atom_id_2\n_chem_comp_bond.value_order\n",
        );
    for (component, center, ligands) in [("XNM", "N", 4), ("XBM", "B", 4), ("XCM", "C", 5)] {
        for ligand in 1..=ligands {
            table.push_str(&format!("{component} {center} C{ligand} sing\n"));
        }
    }
    let result = interpret(&block(
        "N N XNM A 1 0.000 0.000 0.000
             C C1 XNM A 1 0.860 0.860 0.860
             C C2 XNM A 1 -0.860 -0.860 0.860
             C C3 XNM A 1 -0.860 0.860 -0.860
             C C4 XNM A 1 0.860 -0.860 -0.860
             B B XBM A 2 10.000 0.000 0.000
             C C1 XBM A 2 10.900 0.900 0.900
             C C2 XBM A 2 9.100 -0.900 0.900
             C C3 XBM A 2 9.100 0.900 -0.900
             C C4 XBM A 2 10.900 -0.900 -0.900
             C C XCM A 3 20.000 0.000 0.000
             C C1 XCM A 3 21.500 0.000 0.000
             C C2 XCM A 3 18.500 0.000 0.000
             C C3 XCM A 3 20.000 1.500 0.000
             C C4 XCM A 3 20.000 -1.500 0.000
             C C5 XCM A 3 20.000 0.000 1.500",
        &table,
    ));
    assert_eq!(
        charges(&result),
        [("N".to_owned(), 1), ("B".to_owned(), -1)]
    );
    let charged = issues(&result)
        .into_iter()
        .filter(|issue| issue.contains("has no template charges"))
        .collect::<Vec<_>>();
    assert_eq!(
        charged,
        said([
            Finding::ChargesFromBonds {
                residue: residue("A", 1),
                component_id: "XNM".to_owned(),
                charged_atoms: vec![("N".to_owned(), 1)],
            },
            Finding::ChargesFromBonds {
                residue: residue("A", 2),
                component_id: "XBM".to_owned(),
                charged_atoms: vec![("B".to_owned(), -1)],
            },
        ])
    );
}

#[test]
fn residues_without_templates_infer_bonds_unless_disabled() {
    let text = block(UNKNOWN_LIGAND, "");
    let inferred = interpret(&text);
    assert_eq!(
        bonds(&inferred),
        [
            ("C1", "C2", BondOrder::Single, BondEvidence::Distance),
            ("C2", "O1", BondOrder::Single, BondEvidence::Distance),
        ]
        .map(|(a, b, order, evidence)| (a.to_owned(), b.to_owned(), order, evidence))
    );
    assert_eq!(
        issues(&inferred),
        said([Finding::ResidueBondsInferred {
            residue: residue("A", 1),
            component_id: "XYZ".to_owned(),
            bonds: 2,
            neutral_centres: Vec::new(),
        }])
    );

    let strict = StructureInterpretOptions {
        connectivity: ConnectivityOptions {
            infer_bonds_from_distance: false,
            ..ConnectivityOptions::default()
        },
        ..StructureInterpretOptions::default()
    };
    let error = crate::mmcif::parse_str(&text, Default::default())
        .unwrap()
        .interpret(strict.clone())
        .unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Unsupported);
    assert_eq!(
        error.location().map(|location| location.line()),
        Some(line_of(&text, " C1 XYZ"))
    );

    // A caller template takes precedence and supplies the bond order.
    let library = ComponentLibrary::from_mmcif(
            &crate::mmcif::parse_str(
                "data_XYZ\n_chem_comp.id XYZ\n_chem_comp.type NON-POLYMER\nloop_\n_chem_comp_atom.comp_id\n_chem_comp_atom.atom_id\n_chem_comp_atom.type_symbol\n_chem_comp_atom.charge\nXYZ C1 C 0\nXYZ C2 C 0\nXYZ O1 O 0\nloop_\n_chem_comp_bond.comp_id\n_chem_comp_bond.atom_id_1\n_chem_comp_bond.atom_id_2\n_chem_comp_bond.value_order\nXYZ C1 C2 SING\nXYZ C2 O1 DOUB\n",
                Default::default(),
            )
            .unwrap(),
        )
        .unwrap();
    let mut with_library = strict.clone();
    with_library.connectivity.components = Some(std::sync::Arc::new(library));
    let templated = crate::mmcif::parse_str(&text, Default::default())
        .unwrap()
        .interpret(with_library)
        .unwrap();
    assert_eq!(
        bonds(&templated),
        [
            ("C1", "C2", BondOrder::Single, template("XYZ", None)),
            ("C2", "O1", BondOrder::Double, template("XYZ", None)),
        ]
        .map(|(a, b, order, evidence)| (a.to_owned(), b.to_owned(), order, evidence))
    );
    assert!(issues(&templated).is_empty());
}

const DIGLYCINE: &str = "
        N N GLY A 1 0.0 0.0 0.0
        C CA GLY A 1 1.45 0.0 0.0
        C C GLY A 1 2.0 1.4 0.0
        O O GLY A 1 1.3 2.4 0.0
        N N GLY A 2 3.33 1.4 0.0
        C CA GLY A 2 4.0 2.6 0.0
        C C GLY A 2 5.5 2.6 0.0
        O O GLY A 2 6.1 3.6 0.0";

#[test]
fn coordination_read_as_a_dative_bond_leaves_a_backbone_atom_free_to_link() {
    // A zinc that a `metalc` row binds to the N of glycine 2, the atom the
    // peptide link joins.
    let text = block(
        &format!("{DIGLYCINE}\nZN ZN ZN B . 3.33 -0.6 0.0"),
        "loop_\n_struct_conn.id\n_struct_conn.conn_type_id\n_struct_conn.ptnr1_label_asym_id\n_struct_conn.ptnr1_label_atom_id\n_struct_conn.ptnr1_label_seq_id\n_struct_conn.ptnr2_label_asym_id\n_struct_conn.ptnr2_label_atom_id\n_struct_conn.ptnr2_label_seq_id\nmetalc1 metalc A N 2 B ZN .\n",
    )
    .replace("HETATM", "ATOM");
    let options = StructureInterpretOptions {
        connectivity: ConnectivityOptions {
            coordination: CoordinationReading::DativeBonds,
            ..ConnectivityOptions::default()
        },
        ..StructureInterpretOptions::default()
    };
    let dative = crate::mmcif::parse_str(&text, Default::default())
        .unwrap()
        .interpret(options)
        .unwrap();
    assert!(dative.provenance().coordination().is_empty());
    assert_eq!(dative.topology().molecule_count(), 1);
    assert_eq!(order_between(&dative, "N", "ZN"), BondOrder::Dative);
    let links = |result: &StructureInterpretation| {
        bonds(result)
            .into_iter()
            .filter(|(_, _, _, evidence)| *evidence == BondEvidence::PolymerLink)
            .map(|(a, b, _, _)| (a, b))
            .collect::<Vec<_>>()
    };
    assert_eq!(links(&dative), [("C".to_owned(), "N".to_owned())]);

    // Read as a record, the zinc is a molecule of its own beside the same
    // dipeptide.
    let recorded = interpret(&text);
    assert_eq!(recorded.provenance().coordination().len(), 1);
    assert_eq!(recorded.topology().molecule_count(), 2);
    assert_eq!(links(&recorded), links(&dative));
}

#[test]
fn polymer_links_require_bonding_distance() {
    // Without _entity_poly, both residues' templates identify a peptide.
    let linked = interpret(&records("ATOM", DIGLYCINE, ""));
    assert_eq!(linked.topology().molecule_count(), 1);
    assert_eq!(
        bonds(&linked)
            .iter()
            .filter(|(_, _, _, evidence)| *evidence == BondEvidence::PolymerLink)
            .map(|(a, b, _, _)| (a.clone(), b.clone()))
            .collect::<Vec<_>>(),
        [("C".to_owned(), "N".to_owned())]
    );
    // Residue 2 ends the chain without OXT.
    assert_eq!(
        issues(&linked),
        said([open_carboxyl(2, "GLY"), assumed(&[("GLY", 2)])])
    );

    // Residue 2 moved 3 A away: adjacent in sequence, but not bonded.
    let shifted = DIGLYCINE
        .lines()
        .map(|row| {
            let fields = row.split_whitespace().collect::<Vec<_>>();
            if fields.get(4) == Some(&"2") {
                let x = fields[5].parse::<f64>().unwrap() + 3.0;
                format!(
                    "{} {} {} {} {} {x} {} {}",
                    fields[0], fields[1], fields[2], fields[3], fields[4], fields[6], fields[7]
                )
            } else {
                row.to_owned()
            }
        })
        .collect::<Vec<_>>()
        .join("\n");
    let broken = interpret(&records("ATOM", &shifted, ""));
    assert_eq!(broken.topology().molecule_count(), 2);
    assert_eq!(broken.topology().bond_count(), 6);
    assert_eq!(
        issues(&broken),
        said([
            Finding::ChainBreak {
                residue: residue("A", 1),
                next: residue("A", 2),
            },
            open_link(1, "C"),
            open_link(2, "N"),
            open_carboxyl(2, "GLY"),
            assumed(&[("GLY", 2)]),
        ])
    );
    // Neighbours in one asym without a sequence: the break is a gap, and
    // the N after it an amide.
    let nitrogen = broken
        .topology()
        .atoms()
        .filter(|(_, atom)| atom.element().atomic_number() == 7)
        .map(|(_, atom)| (atom.formal_charge(), atom.hydrogens()))
        .collect::<Vec<_>>();
    assert_eq!(
        nitrogen,
        [
            (1, ImplicitHydrogens::Inferred),
            (0, ImplicitHydrogens::Fixed(1))
        ]
    );
}

#[test]
fn untemplated_polymer_residues_link_by_their_neighbours_linkage_or_atom_names() {
    let inferred = |sequence, component: &str| Finding::ResidueBondsInferred {
        residue: residue("A", sequence),
        component_id: component.to_owned(),
        bonds: 3,
        neutral_centres: Vec::new(),
    };
    // Without _entity_poly, a residue without a template defers to its
    // templated neighbour, and two such residues link by atom names.
    for (first, second, expected) in [
        (
            "GLY",
            "XGL",
            vec![inferred(2, "XGL"), assumed(&[("GLY", 1)])],
        ),
        (
            "XGL",
            "GLY",
            vec![
                inferred(1, "XGL"),
                open_carboxyl(2, "GLY"),
                assumed(&[("GLY", 1)]),
            ],
        ),
        ("XGL", "YGL", vec![inferred(1, "XGL"), inferred(2, "YGL")]),
    ] {
        let rows = DIGLYCINE
            .replace("GLY A 1", &format!("{first} A 1"))
            .replace("GLY A 2", &format!("{second} A 2"));
        let linked = interpret(&records("ATOM", &rows, ""));
        let polymer_links = bonds(&linked)
            .iter()
            .filter(|(_, _, _, evidence)| *evidence == BondEvidence::PolymerLink)
            .map(|(a, b, _, _)| (a.clone(), b.clone()))
            .collect::<Vec<_>>();
        assert_eq!(polymer_links, [("C".to_owned(), "N".to_owned())]);
        assert_eq!(linked.topology().molecule_count(), 1);
        assert_eq!(issues(&linked), said(expected));
    }
}

#[test]
fn template_mismatches_fail_and_split_residues_are_reported() {
    let unknown_atom = block(
        "N N GLY A 1 0.0 0.0 0.0
             C CA GLY A 1 1.45 0.0 0.0
             C CX GLY A 1 2.0 1.4 0.0",
        "",
    );
    let error = crate::mmcif::parse_str(&unknown_atom, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Inconsistent);
    assert_eq!(
        error.location().map(|location| location.line()),
        Some(line_of(&unknown_atom, " CX GLY"))
    );
    assert_eq!(error.message(), "Atom \"CX\" is not in component \"GLY\".");

    // Without its CA, a glycine's amine is cut off from its carbonyl, and
    // the residue lacks both.
    let split = interpret(&block(
        "N N GLY A 1 0.0 0.0 0.0
             C C GLY A 1 2.0 1.4 0.0
             O O GLY A 1 1.3 2.4 0.0",
        "",
    ));
    assert_eq!(split.topology().molecule_count(), 2);
    assert_eq!(
        issues(&split),
        said([
            open_carboxyl(1, "GLY"),
            Finding::AtomsMissing {
                residue: residue("A", 1),
                component_id: "GLY".to_owned(),
                atoms: vec!["CA".to_owned()],
            },
            assumed(&[("GLY", 1)]),
            Finding::ResidueFragmented {
                residue: residue("A", 1),
                fragments: 2,
            },
        ])
    );
}
