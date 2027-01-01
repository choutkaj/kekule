//! The provenance fixtures of the native format's tests: provenance that
//! holds every variant of every field, the two-model structure it describes,
//! and the folder of the newest native fixture generation.
//!
//! The crate's unit tests read this file as `crate::test_fixtures::provenance`,
//! and the formats integration binary includes the same file as
//! `support::provenance`, so the fixtures have one home. It uses only
//! `kekule-core`, `kekule-io` and `std`, which both see.

use kekule_core::crystal::{Crystal, SpaceGroup, SymmetryCopy, SymmetryOperation};
use kekule_core::math::{Matrix3, PeriodicCell, Point3, Vector3};
use kekule_core::structure::{Structure, StructureSet};
use kekule_core::topology::{AtomIndex, ChainIndex, ResidueIndex};
use kekule_io::assembly::{Assembly, AssemblyGenerator, AssemblyOperation};
use kekule_io::provenance::{
    AtomProvenance, EntityKind, EntityMonomer, EntityPolymerType, PolymerEntity,
    PolymerEntityInstance, SequencePosition, SequenceSource, StructureProvenance, SymmetryLink,
};
use kekule_io::sequence::{CodeOrigin, ResidueCode};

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

pub(crate) fn atom(index: u32) -> AtomIndex {
    AtomIndex::new(index)
}

fn strings(values: &[&str]) -> Vec<String> {
    values.iter().map(|value| (*value).to_owned()).collect()
}

fn atom_provenance(order: usize, full: bool) -> AtomProvenance {
    let text = |value: &str| full.then(|| value.to_owned());
    AtomProvenance {
        type_symbol: "O".into(),
        source_line: 1_000_000 + order,
        source_order: order,
        atom_site_id: text(&format!("{}", order + 1)),
        atom_name: "O".into(),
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

/// A crystal whose cell is off the coordinate origin and whose operations
/// are in another order than the table's.
fn crystal() -> Crystal {
    let cell = PeriodicCell::new(
        [
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(0.0, 2.0, 0.0),
            Vector3::new(0.0, 0.0, 3.0),
        ],
        [true; 3],
    )
    .unwrap()
    .with_origin(Point3::new(-0.25, 0.0, 0.5))
    .unwrap();
    let operations = [
        "x,y,z",
        "x+1/2,-y+1/2,-z",
        "-x,y+1/2,-z+1/2",
        "-x+1/2,-y,z+1/2",
    ]
    .map(|operation| operation.parse::<SymmetryOperation>().unwrap());
    Crystal::new(cell, SpaceGroup::from_operations(operations).unwrap()).unwrap()
}

/// Provenance with every field, polymer type, and code origin, of both
/// atoms of the structure, or with `foreign` of its second atom alone.
pub(crate) fn provenance(foreign: bool) -> StructureProvenance {
    let atoms = if foreign {
        vec![None, Some(atom_provenance(2, true))]
    } else {
        vec![
            Some(atom_provenance(0, true)),
            Some(atom_provenance(1, false)),
        ]
    };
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
            residue: Some(ResidueIndex::new(0)),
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
        Some(EntityPolymerType::PolypeptideL),
        Some(EntityPolymerType::PolypeptideD),
        Some(EntityPolymerType::Polydeoxyribonucleotide),
        Some(EntityPolymerType::Polyribonucleotide),
        Some(EntityPolymerType::NucleotideHybrid),
        Some(EntityPolymerType::PeptideNucleicAcid),
        Some(EntityPolymerType::CyclicPseudoPeptide),
        Some(EntityPolymerType::PolysaccharideD),
        Some(EntityPolymerType::PolysaccharideL),
        Some(EntityPolymerType::Other("other".into())),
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
                    chain: Some(ChainIndex::new(0)),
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
    StructureProvenance {
        block_name: "demo".into(),
        entity_definitions: 2,
        coordinate_models: 3,
        selected_model: Some("1".into()),
        ignored_coordinate_models: strings(&["2", "3"]),
        space_group: Some("P 21 21 21".into()),
        crystal: Some(crystal()),
        symmetry_links: vec![
            SymmetryLink {
                atoms: [atom(0), atom(1)],
                copies: [
                    SymmetryCopy::new(0, [0; 3]),
                    SymmetryCopy::new(3, [1, 0, -1]),
                ],
                connection_id: Some("disulf1".into()),
                connection_type: "disulf".into(),
                source_line: Some(78),
            },
            SymmetryLink {
                atoms: [atom(1), atom(0)],
                copies: [
                    SymmetryCopy::new(1, [-12, 0, 3]),
                    SymmetryCopy::new(0, [0; 3]),
                ],
                connection_id: None,
                connection_type: "LINK".into(),
                source_line: None,
            },
        ],
        atoms,
        coordination: vec![[atom(0), atom(1)], [atom(1), atom(0)]],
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
pub(crate) fn parts() -> (Structure, StructureSet) {
    let document = kekule_io::mmcif::parse(MODELS).unwrap();
    let structure = document
        .interpret_with(&kekule_io::formats::StructureInterpretOptions {
            model_selection: kekule_io::formats::ModelSelection::First,
            ..Default::default()
        })
        .unwrap()
        .into_structure();
    let set = document
        .interpret_structure_set()
        .unwrap()
        .into_structure_set();
    (structure, set)
}

/// The folder of the newest native fixture generation: `v3`, then `v3-2`,
/// and so on.
pub(crate) fn newest_generation() -> std::path::PathBuf {
    let root = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../kekule/tests/fixtures/native");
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
