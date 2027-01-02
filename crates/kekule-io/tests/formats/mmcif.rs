use kekule_core::diagnostics::{DiagnosticKind, SourceLocation};

use kekule_chem::perception::Perceived;
use kekule_chem::perception::Perception;
use kekule_core::molecule::BondOrder;
use kekule_core::units::Length;
use kekule_io::interpretation::{
    BondEvidence, ConnectivityOptions, CoordinationReading, StructureInterpretOptions,
    StructureInterpretation,
};
use kekule_io::mmcif;
use kekule_io::mmcif::MmcifParseOptions;

const MINIMAL_MMCIF: &str = r#"
data_demo
loop_
_entity.id
_entity.type
1 polymer
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
GLY C1 C2 sing
loop_
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
C C1 GLY A 1 1 0.0 0.0 0.0
C C2 GLY A 1 1 1.0 0.0 0.0
"#;

/// The cell of an interpreted structure as its diagonal in angstroms, when the
/// cell is orthorhombic, and the messages of the report's issues about the
/// unit cell.
fn orthorhombic_cell(text: &str) -> (Option<[f64; 3]>, Vec<String>) {
    let interpreted = mmcif::parse(text).unwrap().interpret().unwrap();
    let omissions = interpreted
        .report()
        .issues
        .iter()
        .map(|issue| issue.message().to_owned())
        .filter(|message| message.contains("unit cell"))
        .collect();
    let cell = interpreted.structure().cell().map(|cell| {
        assert!(cell.is_orthorhombic());
        assert_eq!(cell.periodic_axes(), [true; 3]);
        let [a, b, c] = cell
            .vectors()
            .map(|vector| vector.scaled(Length::from_nm(1.0).as_angstrom()));
        [a.x, b.y, c.z]
    });
    (cell, omissions)
}

#[test]
fn mmcif_cell_is_the_structure_cell_only_for_a_whole_unit_cell() {
    let cell = |lengths: &str| {
        let [a, b, c]: [&str; 3] = lengths.split(' ').collect::<Vec<_>>().try_into().unwrap();
        format!(
            "_cell.length_a {a}\n_cell.length_b {b}\n_cell.length_c {c}\n\
             _cell.angle_alpha 90\n_cell.angle_beta 90\n_cell.angle_gamma 90.0\n"
        )
    };
    // A cell left out is not reported: the structure has no cell, and the
    // provenance states the space group, other than P 1, that left it out.
    for (header, expected, stated) in [
        // No space group declared: the coordinates are taken as a unit cell.
        (cell("20 30 40.0(2)"), Some([20.0, 30.0, 40.0]), None),
        (
            cell("20 30 40") + "_symmetry.space_group_name_H-M 'P 1'\n",
            Some([20.0, 30.0, 40.0]),
            None,
        ),
        // An asymmetric unit's translates are not its crystal.
        (
            cell("20 30 40") + "_symmetry.space_group_name_H-M 'P 21 21 21'\n",
            None,
            Some("P 21 21 21"),
        ),
        (
            cell("20 30 40") + "_space_group.name_H-M_alt 'P 21 21 21'\n",
            None,
            Some("P 21 21 21"),
        ),
        // PDB's placeholder for structures without a crystal lattice.
        (
            cell("1.000 1.000 1.000") + "_symmetry.space_group_name_H-M 'P 1'\n",
            None,
            None,
        ),
        (cell("20 30 ?"), None, None),
        // A `_cell` stating no lengths or angles omits nothing.
        ("_cell.entry_id demo\n".to_owned(), None, None),
    ] {
        let text = MINIMAL_MMCIF.replacen("data_demo\n", &format!("data_demo\n{header}"), 1);
        let (actual, omissions) = orthorhombic_cell(&text);
        assert_eq!(omissions, Vec::<String>::new(), "{header}");
        let interpreted = mmcif::parse(&text).unwrap().interpret().unwrap();
        assert_eq!(interpreted.provenance().space_group(), stated, "{header}");
        match (actual, expected) {
            (Some(actual), Some(expected)) => {
                for (actual, expected) in actual.into_iter().zip(expected) {
                    assert!((actual - expected).abs() < 1e-9, "{header}");
                }
            }
            (actual, expected) => assert_eq!(actual, expected, "{header}"),
        }
    }
    let malformed = MINIMAL_MMCIF.replacen(
        "data_demo\n",
        &format!("data_demo\n{}", cell("20 abc 40")),
        1,
    );
    let error = mmcif::parse(&malformed).unwrap().interpret().unwrap_err();
    assert_eq!(
        error.message(),
        "The _cell.length_b value \"abc\" is not a number."
    );
}

fn with_struct_conn(order: &str) -> String {
    format!(
        r#"{MINIMAL_MMCIF}
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_atom_id
_struct_conn.pdbx_value_order
duplicate covale A C1 A C2 {order}
"#
    )
}

#[test]
fn mmcif_public_facade_requires_parse_then_interpret() -> Result<(), Box<dyn std::error::Error>> {
    use kekule_io::mmcif::{
        self, MmcifBlock, MmcifEntityClassifications, MmcifWriteErrorKind, MmcifWriteOptions,
    };
    use kekule_io::provenance::EntityKind;

    let document = mmcif::parse(MINIMAL_MMCIF)?;
    assert_eq!(document, mmcif::parse(MINIMAL_MMCIF)?);
    let interpreted = document.interpret()?;
    let block: &MmcifBlock = &document.blocks()[0];
    let block_interpreted = block.interpret()?;
    let method_default = block.interpret()?;
    let method_explicit = block.interpret()?;

    assert_eq!(document.blocks().len(), 1);
    assert_eq!(interpreted.provenance().block_name(), "demo");
    assert_eq!(block_interpreted.report(), interpreted.report());
    assert_eq!(method_default.report(), method_explicit.report());
    assert_eq!(document.interpret()?.report(), method_default.report());
    assert_eq!(block_interpreted.topology(), interpreted.topology());
    assert_eq!(
        block_interpreted.structure().positions(),
        interpreted.structure().positions()
    );
    assert_eq!(interpreted.structure().topology().molecule_count(), 1);
    assert_ne!(interpreted.structure().topology().atom_count(), 0);
    assert_eq!(interpreted.structure().positions().len(), 2);
    assert!(interpreted
        .topology()
        .shares_layout(interpreted.structure().topology()));
    let owned_topology = method_default.clone().into_topology();
    let owned_structure = method_default.into_structure();
    assert!(owned_topology.shares_layout(owned_structure.topology()));
    assert_eq!(
        *block.interpret()?.into_topology(),
        *block.interpret()?.into_structure().topology()
    );
    assert_eq!(block.interpret()?.into_topology().molecule_count(), 1);
    // Every format namespace pairs `interpret(document)` with
    // `interpret_with_options`, and a single-block document projects like
    // its block.
    let explicit = document.interpret()?;
    assert_eq!(explicit.report(), interpreted.report());
    for from_document in [
        document.interpret()?.into_structure(),
        document.interpret()?.into_structure(),
    ] {
        let from_block = block.interpret()?.into_structure();
        assert_eq!(from_document.topology(), from_block.topology());
        assert_eq!(from_document.positions(), from_block.positions());
    }
    assert_eq!(
        document.interpret()?.into_topology(),
        block.interpret()?.into_topology()
    );
    assert_eq!(
        *document.interpret()?.into_topology(),
        *block.interpret()?.into_structure().topology()
    );
    let set = document.interpret_structure_set()?;
    assert_eq!(set.reports(), document.interpret_structure_set()?.reports());
    // The one model is the set's one geometry: two carbons 1 A apart.
    assert_eq!(set.structure_set().len(), 1);
    assert!(set
        .structure_set()
        .iter()
        .all(|geometry| geometry.time().is_none() && geometry.step().is_none()));
    assert_eq!(set.topology().atom_count(), 2);
    assert_eq!(set.topology().bond_count(), 1);
    let geometry = set.structure_set().get(0).unwrap();
    let positions = geometry.positions();
    let x = |index| {
        positions
            .get(index)
            .unwrap()
            .scaled(Length::from_nm(1.0).as_angstrom())
    };
    assert_eq!(x(0).x, 0.0);
    assert!((x(1).x - 1.0).abs() <= 1e-12);
    assert_eq!((x(1).y, x(1).z), (0.0, 0.0));
    let two_blocks = mmcif::parse(&format!(
        "{MINIMAL_MMCIF}{}",
        MINIMAL_MMCIF.replace("demo", "other")
    ))?;
    // The same failure, whichever projection follows interpretation.
    assert_eq!(
        format!(
            "{:?}",
            two_blocks
                .interpret()
                .map(|interpretation| interpretation.into_structure())
                .unwrap_err()
        ),
        format!("{:?}", two_blocks.interpret().unwrap_err())
    );
    assert_eq!(interpreted.provenance().selected_model(), Some("1"));
    assert_eq!(interpreted.topology().molecule_count(), 1);
    let provenance = interpreted.provenance().atoms();
    assert_eq!(provenance.len(), 2);
    assert!(provenance.iter().all(Option::is_some));
    let first = provenance[0].as_ref().unwrap();
    assert_eq!(first.atom_name(), "C1");
    assert_eq!(first.label_seq_id(), None);
    assert_eq!(first.author_seq_id(), Some("1"));
    assert_eq!(first.insertion_code(), None);
    assert_eq!(first.occurrence(), None);
    assert_eq!(first.selected_alternate_location(), None);
    assert_eq!(first.source_order(), 0);
    let block2 = mmcif::MmcifBlockSource::structure(interpreted.structure()).with_entities(
        mmcif::MmcifEntities::Provenance(std::slice::from_ref(interpreted.provenance())),
    );
    let written = mmcif::write([block2]).map(|(text, _)| text)?;
    assert!(written.starts_with("data_model\n"));
    assert!(mmcif::parse(&written).is_ok());
    let block3 = mmcif::MmcifBlockSource::structure(interpreted.structure()).with_entities(
        mmcif::MmcifEntities::Provenance(std::slice::from_ref(interpreted.provenance())),
    );
    let custom_written = mmcif::write_with(
        [block3],
        &MmcifWriteOptions {
            block_name: "custom".to_owned(),
            ..MmcifWriteOptions::default()
        },
    )
    .map(|(text, _)| text)?;
    assert!(custom_written.starts_with("data_custom\n"));
    let unnamed = mmcif::write_with(
        [interpreted.structure()],
        &MmcifWriteOptions {
            block_name: String::new(),
            ..MmcifWriteOptions::default()
        },
    )
    .unwrap_err();
    assert_eq!(
        unnamed.format_detail::<kekule_io::mmcif::MmcifWriteErrorKind>(),
        Some(&MmcifWriteErrorKind::InvalidBlockName(String::new()))
    );
    let automatic = mmcif::write([interpreted.structure()]).map(|(text, _)| text)?;
    assert!(automatic.contains("1 non-polymer"));
    let mut classifications = MmcifEntityClassifications::new();
    let molecule = interpreted.topology().molecules().next().unwrap();
    classifications.insert(molecule.index(), EntityKind::Polymer)?;
    let block4 = mmcif::MmcifBlockSource::structure(interpreted.structure())
        .with_entities(mmcif::MmcifEntities::Classifications(&classifications));
    let written = mmcif::write([block4]).map(|(text, _)| text)?;
    assert!(written.contains("1 polymer"));
    let structure = interpreted.into_structure();
    assert_eq!(structure.topology().molecule_count(), 1);
    assert_eq!(structure.positions().len(), 2);

    Ok(())
}

#[test]
fn duplicate_agreeing_authoritative_bond_evidence_is_idempotent() {
    use kekule_io::mmcif;

    let document =
        mmcif::parse(&with_struct_conn("sing")).expect("duplicate agreeing connectivity parses");
    let interpreted = document
        .interpret()
        .expect("duplicate agreeing connectivity is accepted");
    let graph = interpreted
        .structure()
        .topology()
        .molecules()
        .next()
        .expect("one molecule");

    assert_eq!(graph.bond_count(), 1);
}

#[test]
fn duplicate_conflicting_authoritative_bond_evidence_is_rejected() {
    use kekule_core::diagnostics::FormatError;
    use kekule_io::mmcif;

    let document =
        mmcif::parse(&with_struct_conn("doub")).expect("duplicate conflicting connectivity parses");
    let error: FormatError = document
        .interpret()
        .expect_err("conflicting authoritative bond orders must be rejected");

    assert_eq!(error.location(), None);
    assert_eq!(
        error.message(),
        "The bond records give one atom pair two orders: double and single."
    );
}

#[test]
fn mmcif_loop_accessors_reject_out_of_range_indices_in_all_build_profiles() {
    for columns in [1, 2, 3, 5] {
        let mut input = String::from("data_bounds\nloop_\n");
        for column in 0..columns {
            input.push_str(&format!("_x.c{column}\n"));
        }
        for column in 0..columns {
            input.push_str(&format!("v{column} "));
        }
        let document = mmcif::parse(&input).unwrap();
        let table = document.blocks()[0].loop_with_tag("_x.c0").unwrap();
        assert_eq!(table.row_count(), 1);
        assert_eq!(table.row(0).unwrap().len(), columns);
        for column in 0..columns {
            let tag = format!("_x.c{column}");
            assert_eq!(table.value(0, &tag).unwrap().text(), format!("v{column}"));
            for row in [
                1,
                usize::MAX / columns,
                (usize::MAX / columns).saturating_add(1),
                usize::MAX,
            ] {
                assert!(
                    table.value(row, &tag).is_none(),
                    "row {row}, columns {columns}"
                );
                assert!(table.row(row).is_none(), "row {row}, columns {columns}");
            }
        }
        assert!(table.value(0, "_x.missing").is_none());
    }
    let document = mmcif::parse("data_empty\nloop_\n_x.a\n").unwrap();
    let table = document.blocks()[0].loop_with_tag("_x.a").unwrap();
    assert_eq!(table.row_count(), 0);
    assert!(table.row(0).is_none());
    assert!(table.value(usize::MAX, "_x.a").is_none());
}

const CRAMBIN: &str = include_str!("../../../kekule/tests/fixtures/mmcif/1CRN.cif");
const ADENYLATE_KINASE: &str = include_str!("../../../kekule/tests/fixtures/mmcif/1AKE.cif");

/// The block without its `_chem_comp_bond` loop, as wwPDB archive entries are
/// distributed, so that every residue bond comes from a template or distance.
fn without_component_bonds(text: &str) -> String {
    let lines = text.lines().collect::<Vec<_>>();
    let mut kept = Vec::with_capacity(lines.len());
    let mut index = 0;
    while index < lines.len() {
        if lines[index].trim() == "loop_"
            && lines
                .get(index + 1)
                .is_some_and(|line| line.starts_with("_chem_comp_bond."))
        {
            index += 1;
            while lines[index].starts_with("_chem_comp_bond.") {
                index += 1;
            }
            while index < lines.len() && !lines[index].starts_with(['#', '_']) {
                index += 1;
            }
            continue;
        }
        kept.push(lines[index]);
        index += 1;
    }
    kept.join("\n")
}

#[test]
fn mmcif_connectivity_matches_an_independent_reference() {
    // Atom, bond, and molecule counts from Biotite 1.2.0
    // (`pdbx.get_structure(include_bonds=True, altloc="occupancy")`), which
    // resolves residue bonds from `_chem_comp_bond` or its own copy of the
    // Chemical Component Dictionary; it gives the same counts with and without
    // the files' bond tables. The files have no hydrogens, so residues take
    // their pH 7 states: charged atoms count the LYS NZ, ARG NH2, and
    // N-terminal N sites (+1) and the ASP, GLU, and C-terminal carboxylates
    // (-1), counted from the files.
    for (name, text, atoms, bonds, largest, molecules, charged) in [
        ("1CRN", CRAMBIN, 327, 337, vec![327], 1, (3, 3)),
        (
            "1AKE",
            ADENYLATE_KINASE,
            3804,
            3484,
            vec![1656, 1656, 57, 57],
            382,
            (64, 72),
        ),
    ] {
        for stripped in [false, true] {
            let source = if stripped {
                without_component_bonds(text)
            } else {
                text.to_owned()
            };
            let interpreted = (mmcif::parse(&source).unwrap()).interpret().unwrap();
            let topology = interpreted.topology();
            let mut sizes = topology
                .molecules()
                .map(|molecule| molecule.atom_count())
                .collect::<Vec<_>>();
            sizes.sort_unstable_by(|a, b| b.cmp(a));
            let charges = topology
                .atoms()
                .filter(|(_, atom)| atom.formal_charge() != 0)
                .map(|(_, atom)| atom.formal_charge())
                .collect::<Vec<_>>();
            let case = format!("{name} stripped={stripped}");
            assert_eq!(topology.atom_count(), atoms, "{case}");
            assert_eq!(topology.bond_count(), bonds, "{case}");
            assert_eq!(sizes.len(), molecules, "{case}");
            assert_eq!(&sizes[..largest.len()], largest.as_slice(), "{case}");
            // Without bond tables, AP5's bonds come from atom distances, so
            // the five phosphorus atoms of each of its two copies, with four
            // single bonds, take +1 with a terminal oxygen's -1 instead of a
            // hydrogen.
            let separated = if stripped && name == "1AKE" { 10 } else { 0 };
            let signs = (
                charges.iter().filter(|&&charge| charge == 1).count(),
                charges.iter().filter(|&&charge| charge == -1).count(),
            );
            assert_eq!(
                signs,
                (charged.0 + separated, charged.1 + separated),
                "{case}"
            );
            assert_eq!(signs.0 + signs.1, charges.len(), "{case}");
            let mut bonds = std::collections::BTreeMap::<_, usize>::new();
            for bond in &interpreted.report().bonds {
                let molecule = topology.molecule_of(bond.atoms[0]).unwrap();
                *bonds.entry(molecule.index()).or_default() += 1;
            }
            assert!(topology.molecules().all(|molecule| {
                bonds.get(&molecule.index()).copied().unwrap_or(0) == molecule.bond_count()
            }));

            // The bundled templates do not cover AP5, so without the file's
            // table its bonds are inferred: as many as the dictionary has.
            // Each message up to its onium centres, which are not compared.
            let inferred = interpreted
                .report()
                .issues
                .iter()
                .map(|issue| issue.message())
                .filter(|message| message.contains(") has no template or bond table."))
                .map(|message| {
                    message
                        .split_once(" Its onium centres")
                        .map_or(message, |(head, _)| head)
                })
                .collect::<Vec<_>>();
            // The copies are label chains C and D, author chains A and B.
            let ap5 = |chain: &str| {
                format!(
                    "Author residue \"215\" of chain {chain:?} in model \"1\" (component \"AP5\") \
                     has no template or bond table. Its bonds come from atom distances: 62 single \
                     bonds."
                )
            };
            let expected = if stripped && name == "1AKE" {
                vec![ap5("A"), ap5("B")]
            } else {
                Vec::new()
            };
            assert_eq!(inferred, expected, "{case}");
        }
    }
}

/// The atom name and component of an interpreted atom.
fn atom_label(
    provenance: &kekule_io::provenance::StructureProvenance,
    atom: kekule_core::topology::AtomIndex,
) -> (String, String) {
    let source = provenance
        .atom(atom)
        .expect("every interpreted atom has provenance");
    (
        source.component_id().to_owned(),
        source.atom_name().to_owned(),
    )
}

/// The coordination records of a source as their partners' components and
/// atom names.
fn coordination_labels(
    provenance: &kekule_io::provenance::StructureProvenance,
) -> Vec<[(String, String); 2]> {
    provenance
        .coordination()
        .iter()
        .map(|record| record.map(|atom| atom_label(provenance, atom)))
        .collect()
}

#[test]
fn metal_coordination_between_residues_is_recorded_not_bonded() {
    use kekule_chem::descriptors::molecular_formula;
    use kekule_core::topology::MoleculeClass;

    // KRas G12C with GDP, Mg2+, and the non-covalent inhibitor ASP2453
    // (A1L9E): the file lists Ser17 OG-Mg and GDP O2B-Mg as `metalc`.
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../kekule/tests/fixtures/mmcif/9UOH.cif"
    );
    let text = std::fs::read_to_string(path).unwrap();
    let interpreted = mmcif::parse(&text).unwrap().interpret().unwrap();
    let provenance = interpreted.provenance();
    let expected = [
        [
            ("SER".to_owned(), "OG".to_owned()),
            ("MG".to_owned(), "MG".to_owned()),
        ],
        [
            ("GDP".to_owned(), "O2B".to_owned()),
            ("MG".to_owned(), "MG".to_owned()),
        ],
    ];
    assert_eq!(coordination_labels(provenance), expected);

    // The protein, GDP, the ion, and the inhibitor are separate molecules.
    let structure = interpreted.structure();
    Perception::perceive(structure.topology()).unwrap();
    let molecule_of = |component: &str| {
        let molecules = structure
            .topology()
            .molecules()
            .filter(|molecule| {
                molecule
                    .atom_indices()
                    .iter()
                    .any(|&atom| provenance.atom(atom).unwrap().component_id() == component)
            })
            .collect::<Vec<_>>();
        let [molecule] = molecules[..] else {
            panic!("{component} is in {} molecules", molecules.len());
        };
        molecule
    };
    let formula = |component: &str| {
        let (copy, _) = molecule_of(component).to_topology();
        let perception = Perception::perceive(&copy).unwrap();
        molecular_formula(&copy, &perception).unwrap().to_string()
    };
    let protein = molecule_of("SER");
    assert_eq!(protein.class(), MoleculeClass::Protein);
    assert_ne!(protein.index(), molecule_of("GDP").index());
    assert_ne!(protein.index(), molecule_of("MG").index());
    assert_eq!(molecule_of("GDP").class(), MoleculeClass::SmallMolecule);
    // GDP is a nucleotide without model hydrogens: its three phosphate
    // hydroxyls take their pH 7 state, and O2B binds the magnesium.
    assert_eq!(formula("GDP"), "C10H12N5O11P2-3");
    assert_eq!(molecule_of("MG").class(), MoleculeClass::Ion);
    assert_eq!(formula("MG"), "Mg+2");
    assert_eq!(molecule_of("A1L9E").class(), MoleculeClass::SmallMolecule);
    assert_eq!(formula("A1L9E"), "C40H48F3N7O4");
    assert!(protein
        .atom_indices()
        .iter()
        .all(|&atom| { structure.topology().atom(atom).unwrap().element().symbol() != "Mg" }));

    // Written with its report, the block states the coordination as
    // `metalc` again, and reading it back records the same partners.
    let (written, write_report) =
        mmcif::write([mmcif::MmcifBlockSource::from(&interpreted)]).unwrap();
    assert!(write_report.omissions.is_empty());
    assert_eq!(written.matches(" metalc ").count(), 2);
    let reread = mmcif::parse(&written).unwrap().interpret().unwrap();
    assert_eq!(coordination_labels(reread.provenance()), expected);
    assert_eq!(
        reread.topology().molecule_count(),
        interpreted.topology().molecule_count()
    );
    assert_eq!(
        reread.topology().bond_count(),
        interpreted.topology().bond_count()
    );

    // The structure alone carries no coordination.
    let (structure_only, _) =
        mmcif::write([mmcif::MmcifBlockSource::structure(interpreted.structure())]).unwrap();
    assert!(!structure_only.contains("metalc"));
}

/// Interpretation options that read stated coordination as dative bonds.
fn dative_coordination() -> kekule_io::interpretation::StructureInterpretOptions {
    kekule_io::interpretation::StructureInterpretOptions {
        connectivity: kekule_io::interpretation::ConnectivityOptions {
            coordination: kekule_io::interpretation::CoordinationReading::DativeBonds,
            ..kekule_io::interpretation::ConnectivityOptions::default()
        },
        ..kekule_io::interpretation::StructureInterpretOptions::default()
    }
}

/// The atom-site IDs of each pair of atoms of different residues that a
/// dative bond joins, each pair sorted, in sorted order.
fn dative_pairs(result: &kekule_io::interpretation::StructureInterpretation) -> Vec<[String; 2]> {
    let topology = result.topology();
    let id = |atom| {
        let atom = result.provenance().atom(atom).unwrap();
        atom.atom_site_id().unwrap().to_owned()
    };
    let mut pairs = topology
        .bonds()
        .filter(|(_, bond)| bond.order() == kekule_core::molecule::BondOrder::Dative)
        .map(|(_, bond)| [bond.a(), bond.b()])
        .filter(|&[a, b]| {
            topology.residue_of(a).unwrap().index() != topology.residue_of(b).unwrap().index()
        })
        .map(|atoms| {
            let mut pair = atoms.map(id);
            pair.sort();
            pair
        })
        .collect::<Vec<_>>();
    pairs.sort();
    pairs
}

/// The bonds the report says are polymer links, by atom-site IDs.
fn polymer_links(result: &kekule_io::interpretation::StructureInterpretation) -> Vec<[String; 2]> {
    let id = |atom| {
        let atom = result.provenance().atom(atom).unwrap();
        atom.atom_site_id().unwrap().to_owned()
    };
    let mut links = result
        .report()
        .bonds
        .iter()
        .filter(|bond| bond.evidence == kekule_io::interpretation::BondEvidence::PolymerLink)
        .map(|bond| bond.atoms.map(id))
        .collect::<Vec<_>>();
    links.sort();
    links
}

#[test]
fn stated_coordination_reads_as_records_or_as_dative_bonds() {
    use kekule_core::topology::MoleculeClass;
    use kekule_io::sequence::chain_sequences;

    // 1EHZ, yeast tRNA-Phe: `metalc` rows bind Mg2+ and Mn2+ ions to the
    // RNA, to its O2' and phosphate oxygens among other atoms, and to
    // waters.
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../kekule/tests/fixtures/mmcif/1EHZ.cif"
    );
    let document = mmcif::parse(&std::fs::read_to_string(path).unwrap()).unwrap();
    let recorded = document.interpret().unwrap();
    let dative = document.interpret_with(&dative_coordination()).unwrap();
    let metal_molecules = |result: &kekule_io::interpretation::StructureInterpretation| {
        let topology = result.topology();
        topology
            .molecules()
            .filter(|molecule| {
                molecule.atom_indices().iter().any(|&atom| {
                    matches!(topology.atom(atom).unwrap().element().symbol(), "Mg" | "Mn")
                })
            })
            .map(|molecule| (molecule.class(), molecule.atom_indices().len()))
            .collect::<Vec<_>>()
    };

    // By default the records stay records: each metal is an ion of its
    // own, and no bond joins residues dative.
    let records = recorded.provenance().coordination();
    assert_eq!(records.len(), 47);
    assert!(dative_pairs(&recorded).is_empty());
    let free = metal_molecules(&recorded);
    assert_eq!(free.len(), 9);
    assert!(free
        .iter()
        .all(|&molecule| molecule == (MoleculeClass::Ion, 1)));

    // Read as dative bonds, each record is a bond and none stays a record.
    assert!(dative.provenance().coordination().is_empty());
    let site_id = |atom| {
        let atom = recorded.provenance().atom(atom).unwrap();
        atom.atom_site_id().unwrap().to_owned()
    };
    let mut stated = records
        .iter()
        .map(|record| {
            let mut pair = record.map(site_id);
            pair.sort();
            pair
        })
        .collect::<Vec<_>>();
    stated.sort();
    assert_eq!(dative_pairs(&dative), stated);
    assert!(dative.topology().molecule_count() < recorded.topology().molecule_count());
    // A metal that holds only waters is still an ion; one the RNA holds is
    // part of the RNA.
    let joined = metal_molecules(&dative);
    assert!(joined
        .iter()
        .any(|&(class, atoms)| class == MoleculeClass::Ion && atoms > 1));
    assert!(joined
        .iter()
        .all(|&(class, _)| matches!(class, MoleculeClass::Ion | MoleculeClass::Rna)));
    // The RNA keeps its backbone links and its sequence.
    assert_eq!(polymer_links(&dative), polymer_links(&recorded));
    let sequences = |result: &kekule_io::interpretation::StructureInterpretation| {
        chain_sequences(result.topology())
            .into_iter()
            .map(|chain| chain.sequence().to_owned())
            .collect::<Vec<_>>()
    };
    assert_eq!(sequences(&dative), sequences(&recorded));

    // Written, the dative bonds are `metalc` rows again, and a reader that
    // takes them as dative bonds gives the same bonds back.
    let (written, write_report) = mmcif::write([mmcif::MmcifBlockSource::from(&dative)]).unwrap();
    assert_eq!(written.matches(" metalc ").count(), records.len());
    assert_eq!(
        write_report.omissions,
        [kekule_core::diagnostics::WriteOmission::CoordinationBonds {
            bonds: records.len()
        }]
    );
    let reread = mmcif::parse(&written)
        .unwrap()
        .interpret_with(&dative_coordination())
        .unwrap();
    assert_eq!(dative_pairs(&reread), dative_pairs(&dative));
    assert_eq!(
        reread.topology().bond_count(),
        dative.topology().bond_count()
    );
    assert_eq!(
        reread.topology().molecule_count(),
        dative.topology().molecule_count()
    );
}

#[test]
fn repeated_and_covalent_records_of_a_coordinated_pair_read_alike_both_ways() {
    // 1EHZ with its `metalc1` row (G1 N7 to Mn) stated twice more: again as
    // `metalc`, and as a `covale` bond.
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../kekule/tests/fixtures/mmcif/1EHZ.cif"
    );
    let text = std::fs::read_to_string(path).unwrap().replace("\r\n", "\n");
    let row = text
        .lines()
        .skip_while(|line| !line.starts_with("metalc1 "))
        .take(2)
        .collect::<Vec<_>>()
        .join("\n");
    let repeated = row.replacen("metalc1 ", "metalc99", 1);
    let document = |rows: &[&str]| {
        let added = std::iter::once(row.as_str()).chain(rows.iter().copied());
        let edited = text.replacen(&row, &added.collect::<Vec<_>>().join("\n"), 1);
        assert_ne!(edited, text);
        mmcif::parse(&edited).unwrap()
    };
    let source = mmcif::parse(&text).unwrap();
    let recorded = source.interpret().unwrap();
    let dative = source.interpret_with(&dative_coordination()).unwrap();

    // A repeated record is one coordination either way.
    let twice = document(&[&repeated]);
    assert_eq!(
        twice.interpret().unwrap().provenance().coordination(),
        recorded.provenance().coordination()
    );
    assert_eq!(
        dative_pairs(&twice.interpret_with(&dative_coordination()).unwrap()),
        dative_pairs(&dative)
    );

    // Read as dative bonds, a pair that another record bonds covalently keeps
    // the covalent bond, and the report says the coordination is not read.
    let covalent = row.replacen("metalc1  metalc", "covale99 covale", 1);
    let both = document(&[&covalent]);
    assert!(both.interpret().is_ok());
    let read = both.interpret_with(&dative_coordination()).unwrap();
    assert_eq!(dative_pairs(&read).len(), dative_pairs(&dative).len() - 1);
    assert_eq!(read.topology().bond_count(), dative.topology().bond_count());
    let messages = read
        .report()
        .issues
        .iter()
        .map(|issue| issue.message())
        .filter(|message| message.contains("not read as a dative bond"))
        .collect::<Vec<_>>();
    assert_eq!(
        messages,
        [
            "Connection \"metalc1\" of type \"metalc\" at line 607 is not read as a dative bond. \
          Another record bonds the same atoms covalently."
        ]
    );
}

#[test]
fn identical_molecules_share_one_unique_molecule_and_edit_alone() {
    use kekule_core::molecule::Atom;
    use kekule_core::topology::Topology;
    use std::collections::BTreeMap;

    // 9UOH: one protein, GDP, Mg2+, the inhibitor, a sulfate, and waters.
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../kekule/tests/fixtures/mmcif/9UOH.cif"
    );
    let text = std::fs::read_to_string(path).unwrap();
    let interpreted = mmcif::parse(&text).unwrap().interpret().unwrap();
    let provenance = interpreted.provenance();
    let topology = interpreted.topology();
    let component = |molecule: usize| {
        let first = topology.molecule(molecule).unwrap().atom_indices()[0];
        provenance.atom(first).unwrap().component_id().to_owned()
    };
    let unique = topology.unique_molecules();
    let mut counts = BTreeMap::<usize, (String, usize)>::new();
    for molecule in topology.molecules() {
        counts
            .entry(unique.class_of(molecule.index()).unwrap())
            .or_insert_with(|| (component(molecule.index()), 0))
            .1 += 1;
    }
    let waters = topology
        .molecules()
        .filter(|molecule| component(molecule.index()) == "HOH")
        .count();
    assert!(waters > 50);
    let mut listed = counts.into_values().collect::<Vec<_>>();
    listed.sort();
    assert_eq!(
        listed,
        [
            ("A1L9E", 1),
            ("GDP", 1),
            ("HOH", waters),
            ("MET", 1),
            ("MG", 1),
            ("SO4", 1),
        ]
        .map(|(component, count)| (component.to_owned(), count))
    );
    assert_eq!(unique.len(), 6);
    assert_eq!(topology.molecule_count(), waters + 5);

    // Members of one unique molecule map atom for atom: each water's
    // molecule atom 0 is its oxygen, named in its own source row.
    let water_molecules = topology
        .molecules()
        .filter(|molecule| component(molecule.index()) == "HOH")
        .map(|molecule| molecule.index())
        .collect::<Vec<_>>();
    let water_class = &unique.classes()[unique.class_of(water_molecules[0]).unwrap()];
    assert_eq!(water_class.members().len(), waters);
    for member in water_class.members() {
        assert!(water_molecules.contains(&member.molecule()));
        let [oxygen] = topology.molecule(member.molecule()).unwrap().atom_indices()[..] else {
            panic!("a crystallographic water lists its oxygen alone");
        };
        assert_eq!(member.atom_indices(), [oxygen]);
        assert_eq!(provenance.atom(oxygen).unwrap().atom_name(), "O");
    }

    // Default perception runs once per unique molecule and serves every
    // water.
    let structure = interpreted.structure();
    let perception = Perception::perceive(structure.topology()).unwrap();
    let perceived = Perceived::new(structure.topology(), &perception).unwrap();
    let oxygen = |topology: &Topology, molecule: usize| {
        topology.molecule(molecule).unwrap().atom_indices()[0]
    };
    assert!(water_molecules
        .iter()
        .all(|&water| { perceived.total_hydrogens(oxygen(&perceived, water)) == Some(2) }));

    // Editing one water leaves the others one unique molecule.
    let [edited, untouched, ..] = water_molecules[..] else {
        panic!("several waters");
    };
    let [edited_oxygen, untouched_oxygen] =
        [edited, untouched].map(|molecule| oxygen(structure.topology(), molecule));
    let mut editor = structure.topology().edit();
    let element = structure.topology().atom(edited_oxygen).unwrap().element();
    editor
        .replace_atom(edited_oxygen, Atom::new(element).with_formal_charge(-1))
        .unwrap();
    let (topology, map) = editor.finish().unwrap();
    let edited_structure = structure.edited(topology, &map, &[]).unwrap();
    let topology = edited_structure.topology();
    let unique = topology.unique_molecules();
    assert_eq!(unique.len(), 7);
    let published = |atom| map.atom(atom).unwrap();
    let charge = |atom| topology.atom(published(atom)).unwrap().formal_charge();
    assert_eq!(charge(edited_oxygen), -1);
    assert_eq!(charge(untouched_oxygen), 0);
    let untouched_molecule = topology.molecule_of(published(untouched_oxygen)).unwrap();
    let untouched_class = unique.class_of(untouched_molecule.index()).unwrap();
    assert_eq!(
        unique.classes()[untouched_class].members().len(),
        waters - 1
    );
}

/// Glycines 2 and 3 of a sequence of three, label chain `C` and author
/// chain `A` numbered from 113; with `shift`, glycine 3 lies that far
/// along x from its bonding place.
fn tagged_glycines(shift: f64) -> String {
    let mut text = "data_tagged\nloop_\n_entity.id\n_entity.type\n1 polymer\n\
                    loop_\n_entity_poly_seq.entity_id\n_entity_poly_seq.num\n\
                    _entity_poly_seq.mon_id\n1 1 MET\n1 2 GLY\n1 3 GLY\n\
                    loop_\n_atom_site.group_PDB\n_atom_site.type_symbol\n\
                    _atom_site.label_atom_id\n_atom_site.label_comp_id\n\
                    _atom_site.label_asym_id\n_atom_site.label_entity_id\n\
                    _atom_site.label_seq_id\n_atom_site.auth_seq_id\n\
                    _atom_site.auth_asym_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n\
                    _atom_site.Cartn_z\n"
        .to_owned();
    for (sequence, x, name, element, y) in [
        (2, 0.0, "N", "N", 0.0),
        (2, 1.458, "CA", "C", 0.0),
        (2, 2.009, "C", "C", 1.42),
        (2, 1.249, "O", "O", 2.39),
        (3, 3.332 + shift, "N", "N", 1.536),
        (3, 3.988 + shift, "CA", "C", 2.839),
        (3, 5.504 + shift, "C", "C", 2.693),
        (3, 6.067 + shift, "O", "O", 1.597),
        (3, 6.2 + shift, "OXT", "O", 3.7),
    ] {
        let author = 111 + sequence;
        text.push_str(&format!(
            "ATOM {element} {name} GLY C 1 {sequence} {author} A {x} {y} 0.0\n"
        ));
    }
    text
}

/// Whether a message says a polymer linking atom has no bond to a neighbour
/// the model lacks or places too far away.
fn is_polymer_link_missing(message: &str) -> bool {
    message.contains(
        ") has no bond to its neighbour in the chain, which the model lacks or places too far \
         away.",
    )
}

/// Whether a message says a polymer linking atom has no bond to a neighbour
/// the sequence lists but the model lacks.
fn is_neighbour_unmodelled(message: &str) -> bool {
    message.contains(
        ") has no bond to its neighbour in the chain, which the sequence lists but the model \
         lacks.",
    )
}

fn polymer_link_messages(text: &str) -> Vec<String> {
    mmcif::parse(text)
        .unwrap()
        .interpret()
        .unwrap()
        .report()
        .issues
        .iter()
        .map(ToString::to_string)
        .filter(|message| is_polymer_link_missing(message) || is_neighbour_unmodelled(message))
        .collect()
}

#[test]
fn an_unmodelled_neighbour_is_named_by_author_numbering() {
    assert_eq!(
        polymer_link_messages(&tagged_glycines(0.0)),
        [
            "Atom \"N\" of author residue \"113\" of chain \"A\" in model \"1\" (component \
          \"GLY\") has no bond to its neighbour in the chain, which the sequence lists but \
          the model lacks. It keeps the hydrogens it has when bonded."
        ]
    );
}

#[test]
fn a_pdb_residue_that_seqres_places_is_named_by_its_number() {
    let interpreted = mmcif::parse(&tagged_glycines(0.0))
        .unwrap()
        .interpret()
        .unwrap();
    let (text, _) = kekule_io::pdb::write(&interpreted).unwrap();
    assert!(text.starts_with("SEQRES"), "{text}");
    let reread = kekule_io::pdb::parse(&text).unwrap().interpret().unwrap();
    let messages = reread
        .report()
        .issues
        .iter()
        .map(ToString::to_string)
        .filter(|message| is_neighbour_unmodelled(message))
        .collect::<Vec<_>>();
    assert_eq!(messages.len(), 1, "{messages:?}");
    assert!(
        messages[0].starts_with("Atom \"N\" of author residue \"113\" of chain \"A\""),
        "{messages:?}"
    );
}

#[test]
fn a_neighbour_too_far_away_is_a_missing_link() {
    // Glycine 113 still follows an unmodelled residue; its C and the N of
    // 114 lack the link the distance breaks.
    let messages = polymer_link_messages(&tagged_glycines(5.0));
    let count = |text: &str| {
        messages
            .iter()
            .filter(|message| message.contains(text))
            .count()
    };
    assert_eq!(count("which the sequence lists but the model lacks."), 1);
    assert_eq!(count("which the model lacks or places too far away."), 2);
    assert_eq!(messages.len(), 3, "{messages:?}");
}

const ONE_WATER_SITE: &str = "data_x\nloop_\n_entity.id\n_entity.type\n1 water\nloop_\n_struct_asym.id\n_struct_asym.entity_id\nA 1\nloop_\n_atom_site.type_symbol\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_entity_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\nO O HOH A 1 1.0 2.0 3.0\n";

#[test]
fn mmcif_failures_carry_structured_kinds_and_original_lines() {
    for (input, kind, line) in [
        ("loop_\n", DiagnosticKind::Syntax, 1),
        ("data_x\n_a.b 'open\n", DiagnosticKind::Syntax, 2),
        ("data_x\r\n_a.b 'open\r\n", DiagnosticKind::Syntax, 2),
        ("data_x\r_a.b 1\r_a.b 2\r", DiagnosticKind::Inconsistent, 3),
        ("data_x\nloop_\n_a.b\n_a.c\n1\n", DiagnosticKind::Syntax, 5),
        ("data_x\n_a.b\n;text\n", DiagnosticKind::Syntax, 3),
    ] {
        let error = mmcif::parse(input).unwrap_err();
        assert_eq!(
            (error.kind(), error.location()),
            (kind, Some(SourceLocation::at_line(line))),
            "{input:?}: {error}"
        );
    }
    let limited = mmcif::MmcifParseOptions {
        max_tokens: 2,
        ..mmcif::MmcifParseOptions::default()
    };
    let error = mmcif::parse_with("data_x\n_a.b 1\n_a.c 2\n", &limited).unwrap_err();
    assert_eq!(
        (error.kind(), error.location()),
        (DiagnosticKind::Limit, Some(SourceLocation::at_line(2)))
    );

    let unknown_element = ONE_WATER_SITE.replace("O O HOH", "Xx O HOH");
    let error = mmcif::parse(&unknown_element)
        .unwrap()
        .interpret()
        .unwrap_err();
    assert_eq!(
        (error.kind(), error.location()),
        (
            DiagnosticKind::InvalidValue,
            Some(SourceLocation::at_line(19))
        )
    );
    let error = mmcif::parse("data_x\n_cell.length_a 1\n")
        .unwrap()
        .interpret()
        .unwrap_err();
    assert_eq!(
        (error.kind(), error.location()),
        (DiagnosticKind::Inconsistent, None)
    );
    let error = mmcif::parse(ONE_WATER_SITE)
        .unwrap()
        .interpret_structure_set_with(&kekule_io::interpretation::StructureSetInterpretOptions {
            model_ids: Some(vec!["9".into()]),
            ..kekule_io::interpretation::StructureSetInterpretOptions::default()
        })
        .unwrap_err();
    assert_eq!(
        (error.kind(), error.location()),
        (DiagnosticKind::Inconsistent, None)
    );
}

#[test]
fn mmcif_1ake_preserves_declared_sequence_and_polymer_connectivity() {
    const SOURCE: &str = include_str!("../../../kekule/tests/fixtures/mmcif/1AKE.cif");
    let doc = mmcif::parse(SOURCE).unwrap();
    let sequence = doc.blocks()[0]
        .item("_entity_poly.pdbx_seq_one_letter_code_can")
        .unwrap();
    assert!(sequence.text().starts_with("MRIILLGAPGAGKGT"));
    assert_eq!(
        sequence
            .text()
            .chars()
            .filter(|c| !c.is_whitespace())
            .count(),
        214
    );
    // Re-encode the complete scalar category in place, preserving raw values.
    let start = SOURCE.find("_entity_poly.entity_id").unwrap();
    let end = start + SOURCE[start..].find("\n#").unwrap();
    let category = &SOURCE[start..end];
    let tags = doc.blocks()[0]
        .entries()
        .filter_map(|entry| match entry {
            mmcif::MmcifEntry::Item(item) if item.tag().starts_with("_entity_poly.") => {
                Some(item.tag())
            }
            _ => None,
        })
        .collect::<Vec<_>>();
    let values = tags
        .iter()
        .enumerate()
        .map(|(i, tag)| {
            let a = category.find(tag).unwrap() + tag.len();
            let b = tags
                .get(i + 1)
                .map_or(category.len(), |next| category.find(next).unwrap());
            category[a..b].trim()
        })
        .collect::<Vec<_>>();
    let looped = format!(
        "{}loop_\n{}\n{}{}",
        &SOURCE[..start],
        tags.join("\n"),
        values.join("\n"),
        &SOURCE[end..]
    );
    let a = doc.interpret().unwrap();
    let b = mmcif::parse(&looped).unwrap().interpret().unwrap();
    assert_eq!(a.structure().atom_count(), 3804);
    assert_eq!(a.topology().bond_count(), 3484);
    assert_eq!(a.topology().molecule_count(), 382);
    assert_eq!(a.topology(), b.topology());
    assert_eq!(a.structure().positions(), b.structure().positions());
    assert_eq!(a.structure().properties(), b.structure().properties());
    let protein = a.structure().topology().select_molecules(|molecule| {
        molecule.class() == kekule_core::topology::MoleculeClass::Protein
    });
    assert_eq!(protein.indices().len(), 3312);
    assert_eq!(a.structure().occupancies(), b.structure().occupancies());
    assert_eq!(a.structure().b_factors(), b.structure().b_factors());
}

const SINGLE_SITE: &str = "data_x\nloop_\n_entity.id\n_entity.type\n1 water\nloop_\n_struct_asym.id\n_struct_asym.entity_id\nA 1\nloop_\n_atom_site.type_symbol\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_entity_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\nO O HOH A 1 1.0 2.0 3.0\n";

#[test]
fn mmcif_atom_site_row_limit_stops_at_the_first_excess_row() {
    use kekule_core::diagnostics::{DiagnosticKind, SourceLocation};
    let options = |max_atom_site_rows| MmcifParseOptions {
        max_atom_site_rows,
        ..MmcifParseOptions::default()
    };
    // Each unterminated quote follows the excess row and is never tokenized.
    for (input, max_rows, line) in [
        ("data_x\nloop_\n_atom_site.id\n1\n2\n'open\n", 1, 5),
        (
            "data_x\nloop_\n_atom_site.id\n_atom_site.type_symbol\n1 C\n2 'open\n",
            1,
            6,
        ),
        (
            "data_x\nloop_\n_atom_site.id\n_atom_site.type_symbol\n1 C\n2\n",
            1,
            6,
        ),
        (
            "data_x\nloop_\n_x.id\n_atom_site.id\n1 1\n2 2 'open\n",
            1,
            6,
        ),
        ("data_x\nloop_\n_atom_site.id\n1\n'open\n", 0, 4),
    ] {
        let error = mmcif::parse_with(input, &options(max_rows)).unwrap_err();
        assert_eq!(
            (error.kind(), error.location(), error.message()),
            (
                DiagnosticKind::Limit,
                Some(SourceLocation::at_line(line)),
                format!(
                    "The _atom_site table exceeds its row limit: {} {} of {max_rows}.",
                    max_rows + 1,
                    if max_rows == 0 { "row" } else { "rows" }
                )
                .as_str()
            ),
            "{input:?}"
        );
    }
    for (input, max_rows, tag, rows) in [
        (
            "data_x\nloop_\n_atom_site.id\n1\nloop_\n_x.id\n1\n",
            1,
            "_atom_site.id",
            1,
        ),
        ("data_x\nloop_\n_atom_site.id\n", 0, "_atom_site.id", 0),
        ("data_x\nloop_\n_x.id\n1\n2\n", 1, "_x.id", 2),
    ] {
        let document = mmcif::parse_with(input, &options(max_rows)).unwrap();
        let table = document.blocks()[0].loop_with_tag(tag).unwrap();
        assert_eq!(table.row_count(), rows, "{input:?}");
    }
}

#[test]
fn mmcif_readers_enforce_limits_while_reading_and_match_string_parsing() {
    use kekule_core::diagnostics::{DiagnosticKind, SourceLocation};
    assert_eq!(
        mmcif::parse_reader(SINGLE_SITE.as_bytes()).unwrap(),
        mmcif::parse(SINGLE_SITE).unwrap()
    );
    let limited = MmcifParseOptions {
        max_input_bytes: 8,
        ..MmcifParseOptions::default()
    };
    let error = mmcif::parse_reader_with(SINGLE_SITE.as_bytes(), &limited).unwrap_err();
    assert_eq!(
        (error.kind(), error.location()),
        (DiagnosticKind::Limit, Some(SourceLocation::at_line(1)))
    );
    let error = mmcif::parse_reader([b'd', b'a', 0xff].as_slice()).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Io);
}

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
    let dative = mmcif::parse(&text)
        .unwrap()
        .interpret_with(&options)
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
    mmcif::parse(text).unwrap().interpret().unwrap()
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

const DIGLYCINE: &str = "
        N N GLY A 1 0.0 0.0 0.0
        C CA GLY A 1 1.45 0.0 0.0
        C C GLY A 1 2.0 1.4 0.0
        O O GLY A 1 1.3 2.4 0.0
        N N GLY A 2 3.33 1.4 0.0
        C CA GLY A 2 4.0 2.6 0.0
        C C GLY A 2 5.5 2.6 0.0
        O O GLY A 2 6.1 3.6 0.0";
