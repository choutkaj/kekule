use kekule::diagnostics::SourceLocation;
use kekule::macromolecular::{
    CellOmissionReason, ConnectionResolutionReason, CrystalIssue, EntityKind,
    ResidueAlternativeReason, SourceResidueId, SourceResiduePosition, StructureInterpretIssue,
};
use kekule::molecule::BondOrder;
use kekule::units::{Quantity, ANGSTROM};

fn residue(sequence: i32) -> SourceResidueId {
    SourceResidueId::from_parts("1", "A", SourceResiduePosition::Label(sequence), None)
}

fn names(names: &[&str]) -> Vec<String> {
    names.iter().map(|name| (*name).to_owned()).collect()
}

#[test]
fn issues_read_as_sentences() {
    use StructureInterpretIssue as Issue;
    let cases = [
        (
            Issue::EntityTypeInferred {
                asym_id: "B".into(),
                kind: EntityKind::NonPolymer,
            },
            r#"Chain "B" has no entity type. Its residues give it type "non-polymer"."#,
        ),
        (
            Issue::ChainIdentifierMissing {
                source_lines: vec![30],
            },
            "The atom site at line 30 has no chain identifier. It reads in a blank chain.",
        ),
        (
            Issue::ChainIdentifierMissing {
                source_lines: vec![30, 31],
            },
            "2 atom sites from line 30 have no chain identifier. They read in a blank chain.",
        ),
        (
            Issue::AtomNamesRepeated {
                residue: SourceResidueId::from_parts(
                    "1",
                    "",
                    SourceResiduePosition::Author("0".into()),
                    None,
                ),
                atom_names: names(&["C"]),
                source_lines: vec![10743],
            },
            r#"Author residue "0" of chain "" in model "1" repeats atom name "C" at line 10743. Each record reads as an atom of its own."#,
        ),
        (
            Issue::AtomNamesRepeated {
                residue: residue(5),
                atom_names: names(&["C", "N"]),
                source_lines: vec![12, 13, 15],
            },
            r#"Residue 5 of chain "A" in model "1" repeats atom names "C" and "N" from line 12. Each record reads as an atom of its own."#,
        ),
        (
            Issue::ElementsInferredFromAtomNames {
                source_lines: vec![12],
            },
            "The atom record at line 12 has no element symbol. Its element comes from its \
                 atom name.",
        ),
        (
            Issue::ElementsInferredFromAtomNames {
                source_lines: vec![12, 13, 1500],
            },
            "3 atom records from line 12 have no element symbol. Their elements come from \
                 their atom names.",
        ),
        (
            Issue::ConnectionsIgnored {
                connection_type: "hydrog".into(),
                count: 1_204,
            },
            r#"1,204 connection records of type "hydrog" are not read as bonds."#,
        ),
        (
            Issue::ConnectionsIgnored {
                connection_type: "hydrog".into(),
                count: 1,
            },
            r#"1 connection record of type "hydrog" is not read as a bond."#,
        ),
        (
            Issue::ConnectionUnresolved {
                connection_id: Some("covale1".into()),
                connection_type: "covale".into(),
                partner: 2,
                source_line: Some(40),
                reason: ConnectionResolutionReason::NoMatchingAtom,
            },
            r#"Partner 2 of connection "covale1" of type "covale" at line 40 is not found. No atom matches the partner selector."#,
        ),
        (
            Issue::ConnectionAmbiguous {
                connection_id: None,
                connection_type: "LINK".into(),
                partner: 1,
                source_line: None,
                candidates: 2,
                reason: ConnectionResolutionReason::MultipleMatchingAtoms,
            },
            r#"Partner 1 of a connection of type "LINK" matches 2 atoms, not one."#,
        ),
        (
            Issue::CoordinateModelIgnored {
                model_id: "2".into(),
                atom_site_rows: 1_632,
            },
            r#"Coordinate model "2" with 1,632 atom sites is not read."#,
        ),
        (
            Issue::AlternateLocationOmitted {
                atom_name: "CG".into(),
                alt_id: Some("B".into()),
                residue: residue(12),
                source_line: 300,
            },
            r#"Alternate location "B" of atom "CG" at line 300 is not read. The atom is in residue 12 of chain "A" in model "1"."#,
        ),
        (
            Issue::AlternateLocationIncomplete {
                residue: residue(12),
                alternative: "B".into(),
                missing_atoms: names(&["CD", "NE"]),
            },
            r#"Alternate location "B" of residue 12 of chain "A" in model "1" lacks atoms "CD" and "NE". It is not read."#,
        ),
        (
            Issue::AlternateLocationAtomsMissing {
                residue: residue(12),
                alternative: "B".into(),
                missing_atoms: names(&["CD", "NE"]),
            },
            r#"Residue 12 of chain "A" in model "1" is read at alternate location "B" without atoms "CD" and "NE"."#,
        ),
        (
            Issue::ResidueAlternativeOmitted {
                residue: residue(1291),
                component_id: "SO4".into(),
                alternative: "B".into(),
                reason: ResidueAlternativeReason::PlaceTaken {
                    residue: residue(300),
                    component_id: "BZB".into(),
                    alternative: "A".into(),
                },
            },
            r#"Residue 1291 of chain "A" in model "1" (component "SO4") has only alternate location "B" and is not read. Alternate location "A" of residue 300 of chain "A" in model "1" (component "BZB") is kept at its place."#,
        ),
        (
            Issue::UnknownElementOmitted {
                atom_name: "UNK".into(),
                residue: residue(12),
                source_line: 300,
            },
            r#"Atom "UNK" at line 300 has an unknown element and is not read. The atom is in residue 12 of chain "A" in model "1"."#,
        ),
        (
            Issue::AlternateLocationOccupancyMissing {
                residue: residue(12),
                source_lines: vec![300],
            },
            r#"Residue 12 of chain "A" in model "1" has 1 alternate-location atom site without occupancy at line 300."#,
        ),
        (
            Issue::AlternateLocationCombinationRejected {
                residue: residue(12),
                alternative: "1".into(),
                reason: "The combination has no alternate location of this residue.".into(),
            },
            r#"The alternate-location combination "1" of residue 12 of chain "A" in model "1" is not read. The combination has no alternate location of this residue."#,
        ),
        (
            Issue::AlternateLocationOccupancyTie {
                residues: vec![residue(12), residue(13)],
                alternatives: names(&["A", "B"]),
            },
            r#"Alternate locations "A" and "B" of residue 12 of chain "A" in model "1" and residue 13 of chain "A" in model "1" have equal occupancy. The first by label is kept."#,
        ),
        (
            Issue::ConnectivityCandidatesInferred {
                atom_count: 2_410,
                candidate_count: 3,
            },
            "A molecule of 2,410 atoms has 3 unbonded atom pairs within bonding distance.",
        ),
        (
            Issue::ResidueBondsInferred {
                residue: residue(401),
                component_id: "LIG".into(),
                bonds: 24,
                neutral_centres: Vec::new(),
            },
            r#"Residue 401 of chain "A" in model "1" (component "LIG") has no template or bond table. Its bonds come from atom distances: 24 single bonds."#,
        ),
        (
            Issue::ResidueBondOrdersPerceived {
                residue: residue(401),
                component_id: "LIG".into(),
                multiple_bonds: 5,
                charged_atoms: Vec::new(),
                unresolved_atoms: Vec::new(),
                alternatives: 0,
            },
            r#"Residue 401 of chain "A" in model "1" (component "LIG") takes its bond orders from its coordinates: 5 multiple bonds."#,
        ),
        (
            Issue::ResidueBondOrdersPerceived {
                residue: residue(401),
                component_id: "LIG".into(),
                multiple_bonds: 1,
                charged_atoms: vec![("O2".into(), -1), ("N1".into(), 1)],
                unresolved_atoms: names(&["C7"]),
                alternatives: 2,
            },
            r#"Residue 401 of chain "A" in model "1" (component "LIG") takes its bond orders from its coordinates: 1 multiple bond, charged "O2" (-1) and "N1" (+1). "C7" has no valence. 2 other readings are nearly as plausible."#,
        ),
        (
            Issue::DictionaryHydrogensUnmatched {
                residue: residue(401),
                component_id: "GUN".into(),
                atoms: vec!["O6".into()],
            },
            r#"The Chemical Component Dictionary entry of component "GUN" has no room for the hydrogens of atom "O6" of residue 401 of chain "A" in model "1". The residue is read without it."#,
        ),
        (
            Issue::HydrogenAttachedByDistance {
                residue: residue(401),
                atom_name: "H12".into(),
                heavy_atom_name: "C5".into(),
            },
            r#"Hydrogen "H12" of residue 401 of chain "A" in model "1" has no stated bond. It is bonded to "C5", the nearest heavy atom."#,
        ),
        (
            Issue::ChainBreak {
                residue: residue(12),
                next: residue(13),
            },
            r#"Residue 12 of chain "A" in model "1" and residue 13 of chain "A" in model "1" are not bonded. Their linking atoms are too far apart."#,
        ),
        (
            Issue::ChargesFromBonds {
                residue: residue(5),
                component_id: "7MG".into(),
                charged_atoms: vec![("N7".into(), 1)],
            },
            r#"Residue 5 of chain "A" in model "1" (component "7MG") has no template charges. Atom "N7" (+1) takes charges from its bonds."#,
        ),
        (
            Issue::ChargesFromBonds {
                residue: residue(5),
                component_id: "XYZ".into(),
                charged_atoms: vec![("N1".into(), 1), ("B2".into(), -1)],
            },
            r#"Residue 5 of chain "A" in model "1" (component "XYZ") has no template charges. Atoms "N1" (+1) and "B2" (-1) take charges from their bonds."#,
        ),
        (
            Issue::LinksExceedTemplate {
                residue: residue(5),
                component_id: "BO2".into(),
                charged_atoms: vec![("B26".into(), -1)],
                opened_bonds: Vec::new(),
            },
            r#"Bonds to other residues give residue 5 of chain "A" in model "1" (component "BO2") more bonds than its template allows. Atom "B26" (-1) takes that charge."#,
        ),
        (
            Issue::LinksExceedTemplate {
                residue: residue(5),
                component_id: "FRW".into(),
                charged_atoms: Vec::new(),
                opened_bonds: vec![["C31".into(), "O32".into()]],
            },
            r#"Bonds to other residues give residue 5 of chain "A" in model "1" (component "FRW") more bonds than its template allows. The multiple bond from "C31" to "O32" loses one order."#,
        ),
        (
            Issue::ProtonationFromHydrogens {
                residue: residue(57),
                component_id: "HIS".into(),
                variant: Some("HIS_LSN".into()),
                charged_atoms: Vec::new(),
            },
            r#"The hydrogens of residue 57 of chain "A" in model "1" (component "HIS") differ from its template. It is read as variant "HIS_LSN"."#,
        ),
        (
            Issue::ProtonationFromHydrogens {
                residue: residue(15),
                component_id: "LYS".into(),
                variant: None,
                charged_atoms: vec![("NZ".into(), 0)],
            },
            r#"The hydrogens of residue 15 of chain "A" in model "1" (component "LYS") differ from its template. Atom "NZ" (0) takes its charge from the hydrogens."#,
        ),
        (
            Issue::ResidueFragmented {
                residue: residue(7),
                fragments: 2,
            },
            r#"The atoms of residue 7 of chain "A" in model "1" lie in 2 molecules."#,
        ),
        (
            Issue::ForceFieldTemplate {
                residue: residue(22),
                component_id: "CYX".into(),
                force_field: "AMBER".into(),
            },
            r#"Residue 22 of chain "A" in model "1" (component "CYX") fits no dictionary template. It is read with the AMBER template of that name."#,
        ),
        (
            Issue::ResidueBondOrdersUnstated {
                residue: residue(401),
                component_id: "LIG".into(),
                bonds: 1,
                neutral_centres: Vec::new(),
            },
            r#"Residue 401 of chain "A" in model "1" (component "LIG") is bonded by records that state no orders, and no template gives them. Its 1 bond between heavy atoms is read as single."#,
        ),
        (
            Issue::ResidueFitsNoTemplate {
                residue: residue(1),
                component_id: "GLY".into(),
            },
            r#"Residue 1 of chain "A" in model "1" (component "GLY") fits no template of its name. Its bonds are read from its connection records."#,
        ),
        (
            Issue::StatedOrdersDisagreeWithHydrogens {
                residue: residue(4),
                component_id: "HIS".into(),
            },
            r#"Residue 4 of chain "A" in model "1" (component "HIS") has stated bond orders that disagree with its hydrogens. Its charges are derived from the stated orders and the hydrogens."#,
        ),
        (
            Issue::BondNotInTemplate {
                residue: residue(301),
                component_id: "SO4".into(),
                atoms: ["O1".into(), "O2".into()],
            },
            r#"A connection record bonds atoms "O1" and "O2" of residue 301 of chain "A" in model "1" (component "SO4"). Its template does not bond them."#,
        ),
        (
            Issue::BondOrderDiffersFromTemplate {
                residue: residue(2),
                component_id: "PHX".into(),
                atoms: ["C1".into(), "C2".into()],
                order: BondOrder::Triple,
                template_order: None,
            },
            r#"A connection record states a triple bond between atoms "C1" and "C2" of residue 2 of chain "A" in model "1" (component "PHX"). Its template has an aromatic bond."#,
        ),
        (
            Issue::PolymerLinkSkipped {
                residue: residue(1),
                next: residue(2),
            },
            r#"Residue 1 of chain "A" in model "1" and residue 2 of chain "A" in model "1" have no standard polymer link. A connection record bonds one of their linking atoms to another atom."#,
        ),
        (
            Issue::LinkingAtomMissing {
                residue: residue(12),
                next: residue(13),
            },
            r#"Residue 12 of chain "A" in model "1" and residue 13 of chain "A" in model "1" are not bonded. One of their linking atoms is missing."#,
        ),
        (
            Issue::DisulfideInferred {
                residues: [residue(22), residue(157)],
            },
            r#"Residue 22 of chain "A" in model "1" and residue 157 of chain "A" in model "1" have no stated disulfide. Their SG atoms are within bonding distance, so they are bonded."#,
        ),
        (
            Issue::CellOmitted {
                reason: CellOmissionReason::SpaceGroup {
                    name: "P 21 21 21".into(),
                },
                location: SourceLocation::at_line(8),
            },
            r#"The unit cell at line 8 is not the structure's periodic cell. The coordinates are the asymmetric unit of space group "P 21 21 21"."#,
        ),
        (
            Issue::CellOmitted {
                reason: CellOmissionReason::SymmetryOperations { operations: 4 },
                location: SourceLocation::at_line(8),
            },
            "The unit cell at line 8 is not the structure's periodic cell. The coordinates are the asymmetric unit under the 4 listed symmetry operations.",
        ),
        (
            Issue::Crystal(CrystalIssue::SpaceGroupUnknown { name: "P 5".into() }),
            r#"Space group "P 5" is not known. The crystal's symmetry is not read."#,
        ),
        (
            Issue::Crystal(CrystalIssue::OperationsInvalid { operations: 3 }),
            "The 3 listed symmetry operations are not those of a space group. The space-group name is used.",
        ),
        (
            Issue::Crystal(CrystalIssue::OperationsDifferFromName {
                name: "P 1 21 1".into(),
            }),
            r#"The listed symmetry operations are not those of space group "P 1 21 1". The operations are used."#,
        ),
        (
            Issue::Crystal(CrystalIssue::HexagonalAxes { name: "R 3".into() }),
            r#"Space group "R 3" is read on hexagonal axes, which the cell has."#,
        ),
        (
            Issue::Crystal(CrystalIssue::CellInvalid),
            "The cell lengths and angles do not make a cell. The crystal's symmetry is not read.",
        ),
        (
            Issue::Crystal(CrystalIssue::CellContradictsSpaceGroup { operation: 2 }),
            "Symmetry operation 2 does not keep the lengths and angles of the cell. The crystal's symmetry is not read.",
        ),
        (
            Issue::Crystal(CrystalIssue::FractionalizationStated),
            "The stated fractionalization places the cell another way than the standard one. It is used.",
        ),
        (
            Issue::Crystal(CrystalIssue::FractionalizationIgnored),
            "The stated fractionalization is not one of the cell. The standard one is used.",
        ),
        (
            Issue::Crystal(CrystalIssue::NcsCopiesAbsent { operators: 2 }),
            "2 non-crystallographic operators make copies that are not given. Symmetry mates lack them.",
        ),
        (
            Issue::Crystal(CrystalIssue::SymmetryLink {
                connection_id: Some("disulf1".into()),
                connection_type: "disulf".into(),
                source_line: Some(40),
                copies: ["1_555".parse().unwrap(), "2_655".parse().unwrap()],
                distance: Quantity::new(2.04, ANGSTROM),
            }),
            r#"Symmetry copies 1_555 and 2_655 meet in connection "disulf1" of type "disulf" at line 40, 2.04 Å apart. It is not a bond."#,
        ),
        (
            Issue::ConnectionUnresolved {
                connection_id: None,
                connection_type: "LINK".into(),
                partner: 2,
                source_line: Some(8),
                reason: ConnectionResolutionReason::UnsupportedSymmetry {
                    symmetry: "2_555".into(),
                },
            },
            r#"Partner 2 of a connection of type "LINK" at line 8 is not found. The partner is symmetry mate "2_555", which cannot be placed."#,
        ),
    ];
    for (issue, text) in cases {
        assert_eq!(issue.to_string(), text, "{issue:?}");
    }
}
