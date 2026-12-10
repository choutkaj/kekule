//! Native round trips of interpretation reports that hold every variant of
//! every report field, and rejection of corrupt report sections.

use crate::diagnostics::{DiagnosticKind, Format, SourceLocation};
use crate::io::{
    AltLocDecision, AltLocSelectionReason, Assembly, AssemblyGenerator, AssemblyOmissionReason,
    AssemblyOperation, AtomProvenance, BondEvidence, BondProvenance, CellOmissionReason,
    ConflictingSelector, ConnectionResolutionReason, CoordinationProvenance, EntityKind,
    EntityMonomer, InstanceProvenance, NumberField, PolymerEntity, PolymerEntityInstance,
    PolymerType, SequencePosition, SequenceSource, SourceResidueId, SourceResiduePosition,
    StructureInterpretIssue, StructureInterpretationReport, StructureSetInterpretation,
};
use crate::math::{Matrix3, Vector3};
use crate::molecule::AtomId;
use crate::native::{
    self, NativeReadOptions, NativeSource, NativeWriteOptions, DEFAULT_NATIVE_MAX_STRING_BYTES,
};
use crate::sequence::{CodeOrigin, ResidueCode};
use crate::structure::{Structure, StructureSet};
use crate::topology::{ChainId, InstanceAtomId, MoleculeInstanceId, ResidueId};

const MODELS: &str = "data_demo
loop_
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.pdbx_PDB_model_num
O O HOH A 1 0.0 0.0 0.0 1
O O HOH B 2 3.0 0.0 0.0 1
O O HOH A 1 0.1 0.0 0.0 2
O O HOH B 2 3.1 0.0 0.0 2
";

fn atom(instance: u32, atom: u32) -> InstanceAtomId {
    InstanceAtomId::new(MoleculeInstanceId::new(instance), AtomId::new(atom))
}

fn residue(position: SourceResiduePosition, insertion_code: Option<&str>) -> SourceResidueId {
    SourceResidueId::from_parts("1", "A", position, insertion_code.map(str::to_owned))
}

fn label(sequence: i32) -> SourceResidueId {
    residue(SourceResiduePosition::Label(sequence), None)
}

fn strings(values: &[&str]) -> Vec<String> {
    values.iter().map(|value| (*value).to_owned()).collect()
}

fn atom_provenance(id: InstanceAtomId, order: usize, full: bool) -> AtomProvenance {
    let text = |value: &str| full.then(|| value.to_owned());
    AtomProvenance {
        atom: id,
        type_symbol: "O".into(),
        source_line: 1_000_000 + order,
        source_order: order,
        atom_site_id: text(&format!("{}", order + 1)),
        label_atom_name: text("O"),
        atom_name: "O".into(),
        auth_atom_name: text("OW"),
        label_component_id: text("HOH"),
        component_id: "HOH".into(),
        auth_component_id: text("WAT"),
        label_asym_id: text("A"),
        asym_id: "A".into(),
        auth_asym_id: text("Z"),
        entity_id: text("1"),
        entity_kind: if full {
            EntityKind::Water
        } else {
            EntityKind::Other("macrolide".into())
        },
        residue_key: format!("{order}"),
        label_sequence_id: full.then_some(-7),
        author_sequence_id: text("12"),
        insertion_code: text("B"),
        occurrence: (!full).then_some(u32::MAX as usize + 3),
        selected_alternate_location: text("A"),
    }
}

/// A report with every issue, bond evidence, selection reason, residue
/// position, polymer type, and code origin. Its atoms all refer to their own
/// instance unless `foreign`.
pub(super) fn report(foreign: bool) -> StructureInterpretationReport {
    use StructureInterpretIssue as Issue;
    let other = if foreign { atom(9, 4) } else { atom(1, 1) };
    let instances = vec![
        InstanceProvenance {
            molecule: MoleculeInstanceId::new(0),
            coordinate_model_id: "MODELX".into(),
            asym_ids: strings(&["A"]),
            entity_ids: strings(&["1", "2"]),
            entity_kinds: vec![EntityKind::Water, EntityKind::Other("odd".into())],
            atoms: vec![atom_provenance(atom(0, 0), 0, true)],
            bonds: Vec::new(),
        },
        InstanceProvenance {
            molecule: MoleculeInstanceId::new(1),
            coordinate_model_id: "MODELX".into(),
            asym_ids: strings(&["B", "C"]),
            entity_ids: Vec::new(),
            entity_kinds: vec![EntityKind::Polymer, EntityKind::Branched],
            atoms: vec![
                atom_provenance(atom(1, 0), 1, false),
                atom_provenance(other, 2, true),
            ],
            bonds: [
                BondEvidence::ComponentTable,
                BondEvidence::Template {
                    component_id: "HIS".into(),
                    variant: Some("HIS_LSN".into()),
                },
                BondEvidence::Template {
                    component_id: "ALA".into(),
                    variant: None,
                },
                BondEvidence::PolymerLink,
                BondEvidence::BranchLink,
                BondEvidence::Connection {
                    connection_id: Some("covale1".into()),
                    connection_type: "covale".into(),
                },
                BondEvidence::Connection {
                    connection_id: None,
                    connection_type: "LINK".into(),
                },
                BondEvidence::Distance,
                BondEvidence::HydrogenDistance,
                BondEvidence::Disulfide,
            ]
            .into_iter()
            .map(|evidence| BondProvenance {
                atoms: [atom(1, 0), other],
                evidence,
            })
            .collect(),
        },
    ];
    let residues = [
        label(-3),
        residue(SourceResiduePosition::Author("12".into()), Some("A")),
        residue(
            SourceResiduePosition::RepeatedAuthor {
                sequence: "12".into(),
                repeat: 2,
            },
            None,
        ),
        residue(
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
            missing_atoms: strings(&["CD", "NE"]),
        },
        Issue::AlternateLocationOccupancyMissing {
            residue: label(12),
            source_lines: vec![300],
        },
        Issue::AlternateLocationCombinationRejected {
            residue: label(12),
            alternative: "1".into(),
            reason: "The combination has no alternate location of this residue.".into(),
        },
        Issue::AlternateLocationOccupancyTie {
            residues: residues.to_vec(),
            alternatives: strings(&["A", "B"]),
        },
        Issue::ConnectivityCandidatesInferred {
            atom_count: 2_410,
            candidate_count: 3,
        },
        Issue::ResidueBondsInferred {
            residue: label(401),
            component_id: "LIG".into(),
            bonds: 24,
            neutral_centres: Vec::new(),
        },
        Issue::HydrogenAttachedByDistance {
            residue: label(401),
            atom_name: "H12".into(),
            heavy_atom_name: "C5".into(),
        },
        Issue::HydrogenWithSeveralBonds {
            residue: label(14),
            atom_name: "H2".into(),
            bonds: 2,
        },
        Issue::HydrogenBeyondTemplateBond {
            residue: label(15),
            atom_name: "H2".into(),
            anchor_name: "N".into(),
        },
        Issue::ChainBreak {
            residue: label(12),
            next: label(13),
        },
        Issue::DisulfideInferred {
            residues: [label(22), label(157)],
        },
        Issue::ForceFieldTemplate {
            residue: label(42),
            component_id: "CYX".into(),
            force_field: "AMBER".into(),
        },
        Issue::ResidueBondOrdersUnstated {
            residue: label(401),
            component_id: "LIG".into(),
            bonds: 6,
            neutral_centres: Vec::new(),
        },
        Issue::BondNotInTemplate {
            residue: label(301),
            component_id: "SO4".into(),
            atoms: ["O1".into(), "O2".into()],
        },
        Issue::BondOrderDiffersFromTemplate {
            residue: label(1),
            component_id: "GLY".into(),
            atoms: ["C".into(), "O".into()],
            order: crate::molecule::BondOrder::Single,
            template_order: Some(crate::molecule::BondOrder::Double),
        },
        Issue::BondOrderDiffersFromTemplate {
            residue: label(2),
            component_id: "PHX".into(),
            atoms: ["C1".into(), "C2".into()],
            order: crate::molecule::BondOrder::Triple,
            template_order: None,
        },
        Issue::PolymerLinkSkipped {
            residue: label(1),
            next: label(2),
        },
        Issue::LinkingAtomMissing {
            residue: label(12),
            next: label(13),
        },
        Issue::ResidueFitsNoTemplate {
            residue: label(1),
            component_id: "GLY".into(),
        },
        Issue::StatedOrdersDisagreeWithHydrogens {
            residue: label(4),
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
            residue: label(5),
            atom_names: strings(&["C", "N"]),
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
            residue: label(7),
            bonds: 4,
        },
        Issue::ChargesFromBonds {
            residue: label(5),
            component_id: "XYZ".into(),
            charged_atoms: vec![("N1".into(), 1), ("B2".into(), -1)],
        },
        Issue::MetalValenceIncomplete {
            residue: label(6),
            component_id: "XNA".into(),
            atom_name: "NA".into(),
            valence: 0,
        },
        Issue::MetalDonors {
            residue: label(7),
            component_id: "XPD".into(),
            atom_names: vec!["P1".into(), "P2".into()],
        },
        Issue::ResidueBondsInferred {
            residue: label(8),
            component_id: "XSM".into(),
            bonds: 3,
            neutral_centres: vec![("S".into(), 1), ("SE".into(), 2)],
        },
        Issue::ProtonationFromHydrogens {
            residue: label(57),
            component_id: "HIS".into(),
            variant: Some("HIS_LSN".into()),
            charged_atoms: Vec::new(),
        },
        Issue::ProtonationFromHydrogens {
            residue: label(15),
            component_id: "LYS".into(),
            variant: None,
            charged_atoms: vec![("NZ".into(), 0)],
        },
        Issue::ResidueFragmented {
            residue: label(7),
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
            atoms: strings(&["NZ"]),
        },
        Issue::ZeroOccupancyHydrogens {
            residue: second.clone(),
            atoms: strings(&["H", "HA"]),
        },
        Issue::HydrogenReplacedByCoordination {
            residue: third.clone(),
            component_id: "CYS".into(),
            atoms: strings(&["SG"]),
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
            residue: label(21).with_author_name("B", "113"),
            component_id: "PRO".into(),
            atom_name: "N".into(),
        },
        Issue::SequenceNotPlaced {
            chain_id: "B".into(),
        },
        Issue::TemplateChargeUnknown {
            residue: fourth.clone(),
            component_id: "UNL".into(),
            atoms: strings(&["N1", "O2"]),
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
            residue: first,
            component_id: "TRS".into(),
            atoms: strings(&["N1", "O4"]),
        },
        Issue::AtomsMissing {
            residue: second,
            component_id: "TRP".into(),
            atoms: strings(&["CZ2", "CH2"]),
        },
        Issue::TerminalAtomMissing {
            residue: third,
            component_id: "SER".into(),
            atom_name: "OXT".into(),
            anchor: "C".into(),
        },
    ]);
    let alternate_locations = [
        AltLocSelectionReason::HighestOccupancy,
        AltLocSelectionReason::ExactSelection,
        AltLocSelectionReason::PreferredLabel,
        AltLocSelectionReason::PreferredLabelUnavailable,
        AltLocSelectionReason::SourceConformation { id: "2".into() },
    ]
    .into_iter()
    .zip(residues.iter().cycle())
    .map(|(reason, residue)| AltLocDecision {
        residue: residue.clone(),
        available_labels: strings(&["A", "B"]),
        selected_labels: strings(&["A"]),
        reason,
        selected_source_lines: vec![10, 11],
        omitted_source_lines: vec![12, 1 << 40],
    })
    .collect();
    let code = |code: &str, origin, parents: &[&str]| ResidueCode {
        code: code.into(),
        origin,
        parents: parents.iter().map(|parent| (*parent).into()).collect(),
    };
    let monomers = vec![
        EntityMonomer {
            number: 1,
            component_id: "MSE".into(),
            alternatives: Vec::new(),
            code: code("M", CodeOrigin::Parent, &["MET"]),
        },
        EntityMonomer {
            number: 2,
            component_id: "GLY".into(),
            alternatives: strings(&["ALA"]),
            code: code("G", CodeOrigin::Component, &[]),
        },
        EntityMonomer {
            number: 3,
            component_id: "CRO".into(),
            alternatives: Vec::new(),
            code: code("TYG", CodeOrigin::Sequence, &["THR", "TYR", "GLY"]),
        },
        EntityMonomer {
            number: 4,
            component_id: "UNK".into(),
            alternatives: Vec::new(),
            code: code("X", CodeOrigin::Unknown, &[]),
        },
    ];
    let positions = vec![
        SequencePosition {
            residue: Some(ResidueId::new(0)),
            author_seq_id: Some("1".into()),
            insertion_code: None,
        },
        SequencePosition::default(),
        SequencePosition {
            residue: None,
            author_seq_id: Some("3".into()),
            insertion_code: Some("A".into()),
        },
        SequencePosition::default(),
    ];
    let polymer_types = [
        Some(PolymerType::PolypeptideL),
        Some(PolymerType::PolypeptideD),
        Some(PolymerType::Polydeoxyribonucleotide),
        Some(PolymerType::Polyribonucleotide),
        Some(PolymerType::NucleotideHybrid),
        Some(PolymerType::PeptideNucleicAcid),
        Some(PolymerType::CyclicPseudoPeptide),
        Some(PolymerType::PolysaccharideD),
        Some(PolymerType::PolysaccharideL),
        Some(PolymerType::Other("other".into())),
        None,
    ];
    let polymer_entities = polymer_types
        .into_iter()
        .enumerate()
        .map(|(index, polymer_type)| PolymerEntity {
            id: format!("{}", index + 1),
            polymer_type,
            monomers: monomers.clone(),
            monomers_source: SequenceSource::Stated,
            sequence: "MGTYGX".into(),
            sequence_source: if index % 2 == 0 {
                SequenceSource::Derived
            } else {
                SequenceSource::Stated
            },
            instances: vec![
                PolymerEntityInstance {
                    asym_id: "A".into(),
                    author_chain_id: Some("Z".into()),
                    chain: Some(ChainId::new(0)),
                    positions: positions.clone(),
                },
                PolymerEntityInstance {
                    asym_id: "B".into(),
                    author_chain_id: None,
                    chain: None,
                    positions: vec![SequencePosition::default(); monomers.len()],
                },
            ],
        })
        .collect();
    StructureInterpretationReport {
        block_name: "demo".into(),
        entity_definitions: 2,
        coordinate_models: 3,
        selected_model: Some("1".into()),
        ignored_coordinate_models: strings(&["2", "3"]),
        macromolecules: 4,
        small_molecules: 5,
        solvent_molecules: 6,
        applied_connections: 7,
        connectivity_candidates: 8,
        instances,
        coordination: vec![
            CoordinationProvenance {
                atoms: [atom(0, 0), atom(1, 0)],
                connection_id: Some("metalc1".into()),
                connection_type: "metalc".into(),
                source_line: Some(77),
            },
            CoordinationProvenance {
                atoms: [atom(1, 0), atom(0, 0)],
                connection_id: None,
                connection_type: "LINK".into(),
                source_line: None,
            },
        ],
        alternate_locations,
        issues,
        polymer_entities,
        assemblies: vec![
            Assembly {
                id: "1".into(),
                details: Some("complete icosahedral assembly".into()),
                oligomeric_details: Some("60-meric".into()),
                oligomeric_count: Some(60),
                generators: vec![
                    AssemblyGenerator {
                        chains: strings(&["A", "B"]),
                        operations: vec![
                            AssemblyOperation {
                                operators: strings(&["1"]),
                                rotation: Matrix3::identity(),
                                translation: Vector3::zero(),
                            },
                            AssemblyOperation {
                                operators: strings(&["2", "61"]),
                                rotation: Matrix3::from_columns(
                                    Vector3::new(0.0, 1.0, 0.0),
                                    Vector3::new(-1.0, 0.0, 0.0),
                                    Vector3::new(0.0, 0.0, 1.0),
                                ),
                                translation: Vector3::new(-0.1, 1.0 / 3.0, f64::MIN_POSITIVE),
                            },
                        ],
                    },
                    AssemblyGenerator {
                        chains: strings(&["C"]),
                        operations: Vec::new(),
                    },
                ],
            },
            Assembly {
                id: "2".into(),
                details: None,
                oligomeric_details: None,
                oligomeric_count: None,
                generators: Vec::new(),
            },
        ],
    }
}

/// The first coordinate model of [`MODELS`] and the set of both models.
pub(super) fn parts() -> (Structure, StructureSet) {
    let document = crate::mmcif::parse_str(MODELS, Default::default()).unwrap();
    let structure = document
        .interpret(
            crate::macromolecular::StructureInterpretOptions::default()
                .with_model_selection(crate::macromolecular::ModelSelection::First),
        )
        .unwrap()
        .into_structure();
    let set = document
        .interpret_structure_set(Default::default())
        .unwrap()
        .into_structure_set();
    (structure, set)
}

/// The x coordinate of each atom of each geometry of `set`, in Å.
fn x_angstroms(set: &StructureSet) -> Vec<Vec<f64>> {
    set.iter()
        .map(|geometry| {
            geometry
                .positions()
                .values()
                .value()
                .iter()
                .map(|position| position.x * 10.0)
                .collect()
        })
        .collect()
}

pub(super) fn read(
    bytes: &[u8],
) -> Result<crate::native::NativeObject, crate::diagnostics::FormatError> {
    native::read(bytes, NativeReadOptions::default())
}

#[test]
fn every_report_field_round_trips() {
    let (structure, set) = parts();
    // Model 1 has its two waters at x = 0 and 3 Å, model 2 at 0.1 and 3.1 Å,
    // all at y = z = 0.
    assert_eq!(set.len(), 2);
    assert_eq!(set.topology().atom_count(), 2);
    assert_eq!(set.order(), None);
    for (actual, expected) in x_angstroms(&set).iter().zip([[0.0, 3.0], [0.1, 3.1]]) {
        for (actual, expected) in actual.iter().zip(expected) {
            assert!((actual - expected).abs() <= 1e-12, "{actual} != {expected}");
        }
    }
    assert!(set.iter().all(|geometry| geometry
        .positions()
        .values()
        .value()
        .iter()
        .all(|position| position.y == 0.0 && position.z == 0.0)));
    let report = report(false);
    let bytes = native::write(
        NativeSource::interpreted_structure(&structure, &report),
        NativeWriteOptions::default(),
    )
    .unwrap();
    let decoded = read(&bytes).unwrap().into_interpretation().unwrap();
    assert_eq!(decoded.report(), &report);
    assert_eq!(decoded.structure().positions(), structure.positions());
    let again = native::write(&decoded, NativeWriteOptions::default()).unwrap();
    assert!(
        again == bytes,
        "re-encoding a decoded report changed its bytes"
    );
    // Equality ignores author names, so they are checked on their own.
    let named = decoded
        .report()
        .issues()
        .iter()
        .flat_map(StructureInterpretIssue::residues)
        .filter_map(SourceResidueId::author_name)
        .collect::<Vec<_>>();
    assert_eq!(named, [("B", "113")]);

    let reports = vec![report, self::report(true)];
    let bytes = native::write(
        NativeSource::interpreted_structure_set(&set, &reports),
        NativeWriteOptions::default(),
    )
    .unwrap();
    assert_eq!(bytes[12], 4, "a structure set");
    let decoded = read(&bytes)
        .unwrap()
        .into_structure_set_interpretation()
        .unwrap();
    assert_eq!(decoded.reports(), reports.as_slice());
    let decoded_set = decoded.structure_set();
    assert_eq!(decoded_set.len(), 2);
    assert!(decoded_set.topology().same_layout(set.topology()));
    assert_eq!(decoded_set.order(), set.order());
    assert_eq!(decoded_set.properties(), set.properties());
    for (decoded, original) in decoded_set.iter().zip(set.iter()) {
        assert_eq!(decoded.payload(), original.payload());
    }
    let again = native::write(&decoded, NativeWriteOptions::default()).unwrap();
    assert!(
        again == bytes,
        "re-encoding decoded reports changed their bytes"
    );
}

/// CRC-32 (IEEE), the native trailer's checksum.
fn crc32(bytes: &[u8]) -> u32 {
    let mut crc = u32::MAX;
    for &byte in bytes {
        crc ^= u32::from(byte);
        for _ in 0..8 {
            crc = if crc & 1 == 1 {
                (crc >> 1) ^ 0xEDB8_8320
            } else {
                crc >> 1
            };
        }
    }
    !crc
}

/// `bytes` with its checksum recomputed, so that only the decoder's
/// validation can reject a corruption.
pub(super) fn resealed(mut bytes: Vec<u8>) -> Vec<u8> {
    let end = bytes.len() - 4;
    let crc = crc32(&bytes[..end]);
    bytes[end..].copy_from_slice(&crc.to_le_bytes());
    bytes
}

pub(super) fn find(bytes: &[u8], needle: &[u8]) -> usize {
    bytes
        .windows(needle.len())
        .position(|window| window == needle)
        .expect("the needle is in the encoding")
}

#[test]
fn decoded_assembly_operations_are_rigid() {
    let (structure, _) = parts();
    let mut report = report(false);
    // A mirror, as no reader would have read it.
    report.assemblies[0].generators[0].operations[1].rotation = Matrix3::from_columns(
        Vector3::new(-1.0, 0.0, 0.0),
        Vector3::new(0.0, 1.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
    );
    let bytes = native::write(
        NativeSource::interpreted_structure(&structure, &report),
        NativeWriteOptions::default(),
    )
    .unwrap();
    let error = read(&bytes).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::InvalidValue, "{error}");
    assert!(
        error
            .to_string()
            .contains("Assembly operation \"2-61\" is not a rotation and a translation."),
        "{error}"
    );
}

#[test]
fn corrupt_report_sections_fail_cleanly() {
    let (structure, _) = parts();
    let report = report(true);
    let plain = native::write(&structure, NativeWriteOptions::default()).unwrap();
    let bytes = native::write(
        NativeSource::interpreted_structure(&structure, &report),
        NativeWriteOptions::default(),
    )
    .unwrap();
    // The report's chunk follows the structure's, before the end marker.
    let start = plain.len() - 8;
    assert_eq!((plain[12], bytes[12]), (3, 3));
    assert_eq!(bytes[..start], plain[..start]);
    assert_eq!(&bytes[start..start + 4], b"REPT");

    for len in start..bytes.len() {
        let error = read(&bytes[..len]).unwrap_err();
        assert_eq!(error.format(), Format::Native);
    }
    for index in start..bytes.len() - 8 {
        for flip in [0x01, 0xFF] {
            let mut corrupted = bytes.clone();
            corrupted[index] ^= flip;
            // Any outcome but a panic: a flipped byte inside a string still
            // decodes.
            let _ = read(&resealed(corrupted));
        }
    }

    let cases = [
        // The block name's length, after the tag and the block length,
        // marks an absent string.
        (
            start + 8,
            u32::MAX.to_le_bytes().to_vec(),
            "A required string is absent.",
        ),
        // The width of the coordinate models' indices.
        (
            find(&bytes, b"MODELX") + 6,
            vec![3],
            "The integer width 3 is not 1, 2, 4, or 8 bytes.",
        ),
        // The coordinate model index of the first instance.
        (
            find(&bytes, b"MODELX") + 7,
            vec![5],
            "The string index 5 is out of range.",
        ),
    ];
    for (offset, patch, message) in cases {
        let mut corrupted = bytes.clone();
        corrupted[offset..offset + patch.len()].copy_from_slice(&patch);
        let error = read(&resealed(corrupted)).unwrap_err();
        assert_eq!(error.kind(), DiagnosticKind::InvalidValue, "{error}");
        assert!(error.to_string().contains(message), "{error}");
    }
}

#[test]
fn issues_of_unknown_kinds_are_kept_as_stored() {
    let (structure, _) = parts();
    let report = report(true);
    let bytes = native::write(
        NativeSource::interpreted_structure(&structure, &report),
        NativeWriteOptions::default(),
    )
    .unwrap();
    // `CoordinateModelIgnored` stores its kind, its entry's length, and its
    // fields, which start with the model name.
    let name = find(&bytes, b"QQQQ") - 4;
    let kind = name - 6;
    let length = u32::from_le_bytes(bytes[kind + 2..name].try_into().unwrap()) as usize;
    let fields = bytes[name..name + length].to_vec();
    let mut newer = bytes.clone();
    newer[kind..kind + 2].copy_from_slice(&999u16.to_le_bytes());
    let newer = resealed(newer);
    let decoded = read(&newer).unwrap().into_interpretation().unwrap();
    let position = report
        .issues()
        .iter()
        .position(|issue| {
            matches!(
                issue,
                StructureInterpretIssue::CoordinateModelIgnored { .. }
            )
        })
        .unwrap();
    assert_eq!(
        decoded.report().issues()[position],
        StructureInterpretIssue::Unrecognized {
            kind: 999,
            bytes: fields
        }
    );
    assert_eq!(
        decoded.report().issues()[position].to_string(),
        "An issue recorded by a newer Kekule."
    );
    let again = native::write(&decoded, NativeWriteOptions::default()).unwrap();
    assert!(
        again == newer,
        "an unrecognized issue is written back unchanged"
    );
}

#[test]
fn issues_whose_fields_do_not_decode_are_kept_as_stored() {
    let (structure, _) = parts();
    let report = report(true);
    let bytes = native::write(
        NativeSource::interpreted_structure(&structure, &report),
        NativeWriteOptions::default(),
    )
    .unwrap();
    // `CoordinateModelIgnored` fields read as `EntityTypeInferred` give an
    // entity kind code past the known ones, the low byte of the row count.
    let name = find(&bytes, b"QQQQ") - 4;
    let kind = name - 6;
    let length = u32::from_le_bytes(bytes[kind + 2..name].try_into().unwrap()) as usize;
    let fields = bytes[name..name + length].to_vec();
    assert_eq!(fields[8], 1_632u16.to_le_bytes()[0]);
    let mut patched = bytes.clone();
    patched[kind..kind + 2].copy_from_slice(&0u16.to_le_bytes());
    let patched = resealed(patched);
    let decoded = read(&patched).unwrap().into_interpretation().unwrap();
    let unrecognized = StructureInterpretIssue::Unrecognized {
        kind: 0,
        bytes: fields.clone(),
    };
    assert!(decoded.report().issues().contains(&unrecognized));
    let again = native::write(&decoded, NativeWriteOptions::default()).unwrap();
    assert!(again == patched, "the issue is written back unchanged");

    // An unrecognized issue whose fields decode as its kind would read back
    // as that issue, so the writer refuses it.
    let mut known = report.clone();
    known.issues.push(StructureInterpretIssue::Unrecognized {
        kind: 5,
        bytes: fields,
    });
    let error = native::write(
        NativeSource::interpreted_structure(&structure, &known),
        NativeWriteOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Unsupported, "{error}");
    assert!(
        error
            .to_string()
            .contains("An unrecognized issue of kind 5 holds fields that decode as that kind."),
        "{error}"
    );
}

#[test]
fn known_issues_beyond_the_read_limits_keep_their_kind() {
    let (structure, _) = parts();
    let mut report = report(true);
    let long = "x".repeat(DEFAULT_NATIVE_MAX_STRING_BYTES + 1);
    report
        .issues
        .push(StructureInterpretIssue::ConnectionsIgnored {
            connection_type: long,
            count: 2,
        });
    let bytes = native::write(
        NativeSource::interpreted_structure(&structure, &report),
        NativeWriteOptions::default(),
    )
    .unwrap();
    let decoded = read(&bytes).unwrap().into_interpretation().unwrap();
    assert_eq!(decoded.report(), &report);
}

#[test]
fn unrecognized_issue_fields_are_bounded_by_the_input_only() {
    let (structure, _) = parts();
    let mut report = report(true);
    let fields = vec![7; 10_000];
    report.issues.push(StructureInterpretIssue::Unrecognized {
        kind: 60_000,
        bytes: fields.clone(),
    });
    let bytes = native::write(
        NativeSource::interpreted_structure(&structure, &report),
        NativeWriteOptions::default(),
    )
    .unwrap();
    let options = NativeReadOptions::default()
        .with_max_string_bytes(1_000)
        .unwrap();
    let decoded = native::read(bytes.as_slice(), options)
        .unwrap()
        .into_interpretation()
        .unwrap();
    assert_eq!(decoded.report(), &report);
    let short = NativeReadOptions::default()
        .with_max_input_bytes(bytes.len() - 1)
        .unwrap();
    let error = native::read(bytes.as_slice(), short).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Limit, "{error}");
}

#[test]
fn trailing_bytes_of_an_issue_are_skipped() {
    let (structure, _) = parts();
    let report = report(true);
    let bytes = native::write(
        NativeSource::interpreted_structure(&structure, &report),
        NativeWriteOptions::default(),
    )
    .unwrap();
    let name = find(&bytes, b"QQQQ") - 4;
    let kind = name - 6;
    let length = u32::from_le_bytes(bytes[kind + 2..name].try_into().unwrap()) as usize;
    // Three more bytes in the entry, the block, and the chunk.
    let mut longer = bytes[..name + length].to_vec();
    longer.extend_from_slice(b"new");
    longer.extend_from_slice(&bytes[name + length..]);
    longer[kind + 2..name].copy_from_slice(&(length as u32 + 3).to_le_bytes());
    let start = find(&bytes, b"REPT") + 4;
    let block = u32::from_le_bytes(bytes[start..start + 4].try_into().unwrap());
    longer[start..start + 4].copy_from_slice(&(block + 3).to_le_bytes());
    let decoded = read(&resealed(longer))
        .unwrap()
        .into_interpretation()
        .unwrap();
    assert_eq!(decoded.report(), &report);
}

#[test]
fn interpreted_structure_sets_need_one_report_per_geometry() {
    let (_, set) = parts();
    let reports = vec![report(false)];
    let error = native::write(
        NativeSource::interpreted_structure_set(&set, &reports),
        NativeWriteOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Inconsistent);
    assert_eq!(
        error.to_string(),
        "Cannot write the native output. The structure set has 2 geometries and 1 interpretation \
         report. Give one report per geometry."
    );
    let interpretation = StructureSetInterpretation {
        set,
        reports: Vec::new(),
    };
    assert!(native::write(&interpretation, NativeWriteOptions::default()).is_err());
}

/// Every issue kind, in declaration order.
const ISSUE_KINDS: [&str; 56] = [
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
    "AtomsMissing",
    "TerminalAtomMissing",
    "ResidueFragmented",
    "CellOmitted",
    "AssemblyOmitted",
];

/// The kind of an issue. The match has no catch-all, so a new kind fails to
/// compile here until it is listed and added to [`report`].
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
        Issue::AtomsMissing { .. } => "AtomsMissing",
        Issue::TerminalAtomMissing { .. } => "TerminalAtomMissing",
        Issue::ResidueFragmented { .. } => "ResidueFragmented",
        Issue::CellOmitted { .. } => "CellOmitted",
        Issue::AssemblyOmitted { .. } => "AssemblyOmitted",
        Issue::Unrecognized { .. } => "Unrecognized",
    }
}

#[test]
fn the_report_holds_every_issue_kind() {
    let kinds = report(false)
        .issues()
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
    // The report holds every issue kind, so a line continuation lost from a
    // message shows here.
    for foreign in [false, true] {
        for issue in report(foreign).issues() {
            let message = issue.to_string();
            assert!(!message.contains("  "), "{message:?}");
        }
    }
}

/// [`report`] with an issue of a kind this Kekule does not know: the report
/// of the fixture `interpreted_structure_every_issue`.
/// The report of `report(false)` with a source order past one byte, a bond
/// of hydrogen name evidence to another instance's atom, and an issue of an
/// unknown kind.
fn every_issue_report() -> StructureInterpretationReport {
    let mut report = report(false);
    report.instances[0].atoms[0].source_order = 300;
    report.instances[1].bonds.push(BondProvenance {
        atoms: [atom(1, 0), atom(0, 0)],
        evidence: BondEvidence::HydrogenName,
    });
    report.issues.push(StructureInterpretIssue::Unrecognized {
        kind: 60_000,
        bytes: b"fields of a newer issue".to_vec(),
    });
    report
}

/// The folder of the newest native fixture generation: `v1`, then `v1-2`,
/// and so on.
pub(super) fn newest_generation() -> std::path::PathBuf {
    let root = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/native");
    let generation = |name: &str| {
        let rest = name.strip_prefix('v')?;
        let (version, number) = rest.split_once('-').unwrap_or((rest, "1"));
        Some((version.parse::<u32>().ok()?, number.parse::<u32>().ok()?))
    };
    let newest = std::fs::read_dir(&root)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().into_string().unwrap())
        .max_by_key(|name| generation(name))
        .expect("a fixture generation exists");
    root.join(newest)
}

const EVERY_ISSUE: &str = "interpreted_structure_every_issue";

#[test]
fn every_issue_kind_reads_from_its_file() {
    let path = newest_generation().join(format!("{EVERY_ISSUE}.kekule"));
    let bytes = std::fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()));
    let decoded = read(&bytes).unwrap().into_interpretation().unwrap();
    assert_eq!(decoded.report(), &every_issue_report());
    assert_eq!(decoded.structure().positions(), parts().0.positions());
}

/// Writes the fixture `interpreted_structure_every_issue` into the newest
/// generation, and the same file as a seed of the `native` fuzz target.
#[test]
#[ignore = "records a file of the newest fixture generation"]
fn record_every_issue() {
    let directory = newest_generation();
    assert!(
        !directory.join("RELEASED").is_file(),
        "a released generation is frozen; record native_versions first"
    );
    let (structure, _) = parts();
    let report = every_issue_report();
    let bytes = native::write(
        NativeSource::interpreted_structure(&structure, &report),
        NativeWriteOptions::default(),
    )
    .unwrap();
    let generation = directory.file_name().unwrap().to_str().unwrap().to_owned();
    let seeds =
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../fuzz/corpus/native");
    for path in [
        directory.join(format!("{EVERY_ISSUE}.kekule")),
        seeds.join(format!("{generation}_{EVERY_ISSUE}.kekule")),
    ] {
        std::fs::write(path, &bytes).unwrap();
    }
}
