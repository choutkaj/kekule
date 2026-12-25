use super::super::altloc::SourceResiduePosition;
use super::*;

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
                order: crate::molecule::BondOrder::Triple,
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
            r#"The unit cell at line 8 is not read. The coordinates are the asymmetric unit of space group "P 21 21 21"."#,
        ),
    ];
    for (issue, text) in cases {
        assert_eq!(issue.to_string(), text, "{issue:?}");
    }
}

fn at(position: SourceResiduePosition, insertion_code: Option<&str>) -> SourceResidueId {
    SourceResidueId::from_parts("1", "A", position, insertion_code.map(str::to_owned))
}

/// An issue of every kind, with every residue position and reason.
fn every_issue() -> Vec<StructureInterpretIssue> {
    use StructureInterpretIssue as Issue;
    let residues = [
        residue(-3),
        at(SourceResiduePosition::Author("12".into()), Some("A")),
        at(
            SourceResiduePosition::RepeatedAuthor {
                sequence: "12".into(),
                repeat: 2,
            },
            None,
        ),
        at(
            SourceResiduePosition::Occurrence {
                component_id: "HOH".into(),
                index: 4,
            },
            None,
        ),
    ];
    let reasons = [
        ConnectionResolutionReason::UnsupportedSymmetry {
            symmetry: "2_555".into(),
        },
        ConnectionResolutionReason::MissingSelector,
        ConnectionResolutionReason::ConflictingSelectorValues {
            selector: ConflictingSelector::LabelAlternateLocationAliases,
        },
        ConnectionResolutionReason::ConflictingSelectorValues {
            selector: ConflictingSelector::LabelAndAuthorAlternateLocations,
        },
        ConnectionResolutionReason::ConflictingLabelAndAuthorSelectors,
        ConnectionResolutionReason::AlternateLocationOmitted {
            alternate_location: "B".into(),
        },
        ConnectionResolutionReason::NoMatchingAtom,
        ConnectionResolutionReason::MultipleMatchingAtoms,
    ];
    let mut issues = vec![
        Issue::EntityTypeInferred {
            asym_id: "B".into(),
            kind: EntityKind::NonPolymer,
        },
        Issue::EntityTypeInferred {
            asym_id: "B".into(),
            kind: EntityKind::Other("odd".into()),
        },
        Issue::ElementsInferredFromAtomNames {
            source_lines: vec![12, 13, 70_000],
        },
        Issue::ConnectionsIgnored {
            connection_type: "hydrog".into(),
            count: 1_204,
        },
        Issue::CoordinateModelIgnored {
            model_id: "QQQQ".into(),
            atom_site_rows: 1_632,
        },
        Issue::AlternateLocationOmitted {
            atom_name: "CG".into(),
            alt_id: Some("B".into()),
            residue: residues[1].clone(),
            source_line: 300,
        },
        Issue::AlternateLocationOmitted {
            atom_name: "CG".into(),
            alt_id: None,
            residue: residues[2].clone(),
            source_line: 301,
        },
        Issue::AlternateLocationIncomplete {
            residue: residues[3].clone(),
            alternative: "B".into(),
            missing_atoms: names(&["CD", "NE"]),
        },
        Issue::AlternateLocationOccupancyMissing {
            residue: residue(12),
            source_lines: vec![300],
        },
        Issue::AlternateLocationCombinationRejected {
            residue: residue(12),
            alternative: "1".into(),
            reason: "The combination has no alternate location of this residue.".into(),
        },
        Issue::AlternateLocationOccupancyTie {
            residues: residues.to_vec(),
            alternatives: names(&["A", "B"]),
        },
        Issue::ConnectivityCandidatesInferred {
            atom_count: 2_410,
            candidate_count: 3,
        },
        Issue::ResidueBondsInferred {
            residue: residue(401),
            component_id: "LIG".into(),
            bonds: 24,
            neutral_centres: Vec::new(),
        },
        Issue::HydrogenAttachedByDistance {
            residue: residue(401),
            atom_name: "H12".into(),
            heavy_atom_name: "C5".into(),
        },
        Issue::HydrogenWithSeveralBonds {
            residue: residue(14),
            atom_name: "H2".into(),
            bonds: 2,
        },
        Issue::HydrogenBeyondTemplateBond {
            residue: residue(15),
            atom_name: "H2".into(),
            anchor_name: "N".into(),
        },
        Issue::ChainBreak {
            residue: residue(12),
            next: residue(13),
        },
        Issue::DisulfideInferred {
            residues: [residue(22), residue(157)],
        },
        Issue::ForceFieldTemplate {
            residue: residue(42),
            component_id: "CYX".into(),
            force_field: "AMBER".into(),
        },
        Issue::ResidueBondOrdersUnstated {
            residue: residue(401),
            component_id: "LIG".into(),
            bonds: 6,
            neutral_centres: Vec::new(),
        },
        Issue::BondNotInTemplate {
            residue: residue(301),
            component_id: "SO4".into(),
            atoms: ["O1".into(), "O2".into()],
        },
        Issue::BondOrderDiffersFromTemplate {
            residue: residue(1),
            component_id: "GLY".into(),
            atoms: ["C".into(), "O".into()],
            order: crate::molecule::BondOrder::Single,
            template_order: Some(crate::molecule::BondOrder::Double),
        },
        Issue::BondOrderDiffersFromTemplate {
            residue: residue(2),
            component_id: "PHX".into(),
            atoms: ["C1".into(), "C2".into()],
            order: crate::molecule::BondOrder::Triple,
            template_order: None,
        },
        Issue::PolymerLinkSkipped {
            residue: residue(1),
            next: residue(2),
        },
        Issue::LinkingAtomMissing {
            residue: residue(12),
            next: residue(13),
        },
        Issue::ResidueFitsNoTemplate {
            residue: residue(1),
            component_id: "GLY".into(),
        },
        Issue::StatedOrdersDisagreeWithHydrogens {
            residue: residue(4),
            component_id: "HIS".into(),
        },
        Issue::ElementsFromTemplates {
            source_lines: vec![3, 4],
        },
        Issue::UnsignedCharges {
            source_lines: vec![9],
        },
        Issue::ChainIdentifierMissing {
            source_lines: vec![41, 42],
        },
        Issue::AtomNamesRepeated {
            residue: residue(5),
            atom_names: names(&["C", "N"]),
            source_lines: vec![12, 13, 15],
        },
        Issue::HexadecimalNumbers {
            field: NumberField::AtomSerial,
            source_line: 100_002,
        },
        Issue::NumbersRestart {
            field: NumberField::ResidueNumber,
            source_line: 12,
        },
        Issue::MetalBondsUnstated {
            residue: residue(7),
            bonds: 4,
        },
        Issue::ChargesFromBonds {
            residue: residue(5),
            component_id: "XYZ".into(),
            charged_atoms: vec![("N1".into(), 1), ("B2".into(), -1)],
        },
        Issue::LinksExceedTemplate {
            residue: residue(5),
            component_id: "XYZ".into(),
            charged_atoms: vec![("N1".into(), 1), ("B2".into(), -1)],
            opened_bonds: vec![["C3".into(), "O4".into()]],
        },
        Issue::MetalValenceIncomplete {
            residue: residue(6),
            component_id: "XNA".into(),
            atom_name: "NA".into(),
            valence: 0,
        },
        Issue::MetalDonors {
            residue: residue(7),
            component_id: "XPD".into(),
            atom_names: vec!["P1".into(), "P2".into()],
        },
        Issue::ResidueBondsInferred {
            residue: residue(8),
            component_id: "XSM".into(),
            bonds: 3,
            neutral_centres: vec![("S".into(), 1), ("SE".into(), 2)],
        },
        Issue::ProtonationFromHydrogens {
            residue: residue(57),
            component_id: "HIS".into(),
            variant: Some("HIS_LSN".into()),
            charged_atoms: Vec::new(),
        },
        Issue::ProtonationFromHydrogens {
            residue: residue(15),
            component_id: "LYS".into(),
            variant: None,
            charged_atoms: vec![("NZ".into(), 0)],
        },
        Issue::ResidueFragmented {
            residue: residue(7),
            fragments: 2,
        },
        Issue::CellOmitted {
            reason: CellOmissionReason::Incomplete,
            location: SourceLocation::at_line(8),
        },
        Issue::CellOmitted {
            reason: CellOmissionReason::SpaceGroup {
                name: "P 21 21 21".into(),
            },
            location: SourceLocation::at_column(8, 3),
        },
        Issue::CellOmitted {
            reason: CellOmissionReason::Placeholder,
            location: SourceLocation::at_line(9),
        },
        Issue::AssemblyOmitted {
            assembly: None,
            reason: AssemblyOmissionReason::Unidentified,
            line: Some(30),
        },
        Issue::AssemblyOmitted {
            assembly: Some("1".into()),
            reason: AssemblyOmissionReason::NoGenerators,
            line: None,
        },
        Issue::AssemblyOmitted {
            assembly: Some("2".into()),
            reason: AssemblyOmissionReason::Expression {
                expression: "(1-".into(),
            },
            line: Some(31),
        },
        Issue::AssemblyOmitted {
            assembly: Some("3".into()),
            reason: AssemblyOmissionReason::UnknownOperator {
                operator: "61".into(),
            },
            line: Some(32),
        },
        Issue::AssemblyOmitted {
            assembly: Some("4".into()),
            reason: AssemblyOmissionReason::UnreadableOperator {
                operator: "P".into(),
            },
            line: Some(33),
        },
        Issue::AssemblyOmitted {
            assembly: Some("5".into()),
            reason: AssemblyOmissionReason::NotRotation {
                operator: "X0".into(),
            },
            line: Some(34),
        },
        Issue::AssemblyOmitted {
            assembly: Some("6".into()),
            reason: AssemblyOmissionReason::TooManyOperations,
            line: None,
        },
    ];
    for (index, reason) in reasons.into_iter().enumerate() {
        issues.push(if index % 2 == 0 {
            Issue::ConnectionUnresolved {
                connection_id: Some(format!("metalc{index}")),
                connection_type: "metalc".into(),
                partner: 2,
                source_line: Some(40 + index),
                reason,
            }
        } else {
            Issue::ConnectionAmbiguous {
                connection_id: None,
                connection_type: "LINK".into(),
                partner: 1,
                source_line: None,
                candidates: 2,
                reason,
            }
        });
    }
    let [first, second, third, fourth] = residues.clone();
    issues.extend([
        Issue::ProtonationAssumed {
            components: vec![("ALA".into(), 3), ("HIS".into(), 1)],
        },
        Issue::HydrogensMissing {
            residue: first.clone(),
            component_id: "LYS".into(),
            atoms: names(&["NZ"]),
        },
        Issue::ZeroOccupancyHydrogens {
            residue: second.clone(),
            atoms: names(&["H", "HA"]),
        },
        Issue::HydrogenReplacedByCoordination {
            residue: third.clone(),
            component_id: "CYS".into(),
            atoms: names(&["SG"]),
        },
        Issue::StatedChargeKept {
            residue: fourth.clone(),
            component_id: "ARG".into(),
            atom_name: "NH2".into(),
            stated: 1,
            derived: 0,
        },
        Issue::StatedChargeRejected {
            residue: first.clone(),
            component_id: "GLU".into(),
            atom_name: "OE1".into(),
            stated: -2,
            kept: -1,
        },
        Issue::StatedChargeResonance {
            residue: second.clone(),
            component_id: "ARG".into(),
            charged_atoms: vec![("NH1".into(), 1), ("OXT".into(), -1)],
        },
        Issue::PolymerLinkMissing {
            residue: third.clone(),
            component_id: "GLY".into(),
            atom_name: "N".into(),
        },
        Issue::PolymerNeighbourUnmodelled {
            residue: residue(21).with_author_name("B", "113"),
            component_id: "PRO".into(),
            atom_name: "N".into(),
        },
        Issue::SequenceNotPlaced {
            chain_id: "B".into(),
        },
        Issue::TemplateChargeUnknown {
            residue: fourth.clone(),
            component_id: "UNL".into(),
            atoms: names(&["N1", "O2"]),
        },
        Issue::TemplateMissing {
            residue: first.clone(),
            component_id: "XYZ".into(),
        },
        Issue::ChargesFromDictionary {
            residue: fourth.clone(),
            component_id: "TRS".into(),
            charged_atoms: vec![("N".into(), 1)],
            unheld: vec![("CL".into(), -1)],
        },
        Issue::DictionaryAtomsUnmatched {
            residue: first.clone(),
            component_id: "TRS".into(),
            atoms: names(&["N1", "O4"]),
        },
        Issue::DictionaryHydrogensUnmatched {
            residue: first,
            component_id: "GUN".into(),
            atoms: names(&["O6"]),
        },
        Issue::AtomsMissing {
            residue: second,
            component_id: "TRP".into(),
            atoms: names(&["CZ2", "CH2"]),
        },
        Issue::TerminalAtomMissing {
            residue: third,
            component_id: "SER".into(),
            atom_name: "OXT".into(),
            anchor: "C".into(),
        },
    ]);
    issues
}

/// Every issue kind, in declaration order.
const ISSUE_KINDS: [&str; 58] = [
    "EntityTypeInferred",
    "ChainIdentifierMissing",
    "AtomNamesRepeated",
    "ElementsInferredFromAtomNames",
    "ElementsFromTemplates",
    "UnsignedCharges",
    "HexadecimalNumbers",
    "NumbersRestart",
    "MetalBondsUnstated",
    "ConnectionsIgnored",
    "ConnectionUnresolved",
    "ConnectionAmbiguous",
    "CoordinateModelIgnored",
    "AlternateLocationOmitted",
    "AlternateLocationIncomplete",
    "AlternateLocationOccupancyMissing",
    "AlternateLocationCombinationRejected",
    "AlternateLocationOccupancyTie",
    "ConnectivityCandidatesInferred",
    "ForceFieldTemplate",
    "ResidueBondsInferred",
    "ResidueBondOrdersUnstated",
    "ResidueFitsNoTemplate",
    "StatedOrdersDisagreeWithHydrogens",
    "BondNotInTemplate",
    "BondOrderDiffersFromTemplate",
    "HydrogenAttachedByDistance",
    "HydrogenWithSeveralBonds",
    "HydrogenBeyondTemplateBond",
    "DisulfideInferred",
    "ChainBreak",
    "PolymerLinkSkipped",
    "LinkingAtomMissing",
    "ChargesFromBonds",
    "LinksExceedTemplate",
    "MetalValenceIncomplete",
    "MetalDonors",
    "ProtonationFromHydrogens",
    "ProtonationAssumed",
    "HydrogensMissing",
    "ZeroOccupancyHydrogens",
    "HydrogenReplacedByCoordination",
    "StatedChargeKept",
    "StatedChargeRejected",
    "StatedChargeResonance",
    "PolymerLinkMissing",
    "PolymerNeighbourUnmodelled",
    "SequenceNotPlaced",
    "TemplateChargeUnknown",
    "TemplateMissing",
    "ChargesFromDictionary",
    "DictionaryAtomsUnmatched",
    "DictionaryHydrogensUnmatched",
    "AtomsMissing",
    "TerminalAtomMissing",
    "ResidueFragmented",
    "CellOmitted",
    "AssemblyOmitted",
];

/// The kind of an issue. The match has no catch-all, so a new kind fails to
/// compile here until it is listed and added to [`every_issue`].
fn issue_kind(issue: &StructureInterpretIssue) -> &'static str {
    use StructureInterpretIssue as Issue;
    match issue {
        Issue::EntityTypeInferred { .. } => "EntityTypeInferred",
        Issue::ChainIdentifierMissing { .. } => "ChainIdentifierMissing",
        Issue::AtomNamesRepeated { .. } => "AtomNamesRepeated",
        Issue::ElementsInferredFromAtomNames { .. } => "ElementsInferredFromAtomNames",
        Issue::ElementsFromTemplates { .. } => "ElementsFromTemplates",
        Issue::UnsignedCharges { .. } => "UnsignedCharges",
        Issue::HexadecimalNumbers { .. } => "HexadecimalNumbers",
        Issue::NumbersRestart { .. } => "NumbersRestart",
        Issue::MetalBondsUnstated { .. } => "MetalBondsUnstated",
        Issue::ConnectionsIgnored { .. } => "ConnectionsIgnored",
        Issue::ConnectionUnresolved { .. } => "ConnectionUnresolved",
        Issue::ConnectionAmbiguous { .. } => "ConnectionAmbiguous",
        Issue::CoordinateModelIgnored { .. } => "CoordinateModelIgnored",
        Issue::AlternateLocationOmitted { .. } => "AlternateLocationOmitted",
        Issue::AlternateLocationIncomplete { .. } => "AlternateLocationIncomplete",
        Issue::AlternateLocationOccupancyMissing { .. } => "AlternateLocationOccupancyMissing",
        Issue::AlternateLocationCombinationRejected { .. } => {
            "AlternateLocationCombinationRejected"
        }
        Issue::AlternateLocationOccupancyTie { .. } => "AlternateLocationOccupancyTie",
        Issue::ConnectivityCandidatesInferred { .. } => "ConnectivityCandidatesInferred",
        Issue::ForceFieldTemplate { .. } => "ForceFieldTemplate",
        Issue::ResidueBondsInferred { .. } => "ResidueBondsInferred",
        Issue::ResidueBondOrdersUnstated { .. } => "ResidueBondOrdersUnstated",
        Issue::ResidueFitsNoTemplate { .. } => "ResidueFitsNoTemplate",
        Issue::StatedOrdersDisagreeWithHydrogens { .. } => "StatedOrdersDisagreeWithHydrogens",
        Issue::BondNotInTemplate { .. } => "BondNotInTemplate",
        Issue::BondOrderDiffersFromTemplate { .. } => "BondOrderDiffersFromTemplate",
        Issue::HydrogenAttachedByDistance { .. } => "HydrogenAttachedByDistance",
        Issue::HydrogenWithSeveralBonds { .. } => "HydrogenWithSeveralBonds",
        Issue::HydrogenBeyondTemplateBond { .. } => "HydrogenBeyondTemplateBond",
        Issue::DisulfideInferred { .. } => "DisulfideInferred",
        Issue::ChainBreak { .. } => "ChainBreak",
        Issue::PolymerLinkSkipped { .. } => "PolymerLinkSkipped",
        Issue::LinkingAtomMissing { .. } => "LinkingAtomMissing",
        Issue::ChargesFromBonds { .. } => "ChargesFromBonds",
        Issue::LinksExceedTemplate { .. } => "LinksExceedTemplate",
        Issue::MetalValenceIncomplete { .. } => "MetalValenceIncomplete",
        Issue::MetalDonors { .. } => "MetalDonors",
        Issue::ProtonationFromHydrogens { .. } => "ProtonationFromHydrogens",
        Issue::ProtonationAssumed { .. } => "ProtonationAssumed",
        Issue::HydrogensMissing { .. } => "HydrogensMissing",
        Issue::ZeroOccupancyHydrogens { .. } => "ZeroOccupancyHydrogens",
        Issue::HydrogenReplacedByCoordination { .. } => "HydrogenReplacedByCoordination",
        Issue::StatedChargeKept { .. } => "StatedChargeKept",
        Issue::StatedChargeRejected { .. } => "StatedChargeRejected",
        Issue::StatedChargeResonance { .. } => "StatedChargeResonance",
        Issue::PolymerLinkMissing { .. } => "PolymerLinkMissing",
        Issue::PolymerNeighbourUnmodelled { .. } => "PolymerNeighbourUnmodelled",
        Issue::SequenceNotPlaced { .. } => "SequenceNotPlaced",
        Issue::TemplateChargeUnknown { .. } => "TemplateChargeUnknown",
        Issue::TemplateMissing { .. } => "TemplateMissing",
        Issue::ChargesFromDictionary { .. } => "ChargesFromDictionary",
        Issue::DictionaryAtomsUnmatched { .. } => "DictionaryAtomsUnmatched",
        Issue::DictionaryHydrogensUnmatched { .. } => "DictionaryHydrogensUnmatched",
        Issue::AtomsMissing { .. } => "AtomsMissing",
        Issue::TerminalAtomMissing { .. } => "TerminalAtomMissing",
        Issue::ResidueFragmented { .. } => "ResidueFragmented",
        Issue::CellOmitted { .. } => "CellOmitted",
        Issue::AssemblyOmitted { .. } => "AssemblyOmitted",
    }
}

#[test]
fn every_issue_holds_every_kind() {
    let kinds = every_issue()
        .iter()
        .map(issue_kind)
        .collect::<std::collections::BTreeSet<_>>();
    let missing = ISSUE_KINDS
        .into_iter()
        .filter(|kind| !kinds.contains(kind))
        .collect::<Vec<_>>();
    assert!(missing.is_empty(), "{missing:?}");
}

#[test]
fn issue_messages_have_no_double_spaces() {
    // A line continuation lost from a message shows here.
    for issue in every_issue() {
        let message = issue.to_string();
        assert!(!message.contains("  "), "{message:?}");
    }
}
