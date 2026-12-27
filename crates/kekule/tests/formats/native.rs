//! Native serialization: exact round trips, canonical bytes, and rejection of
//! malformed input without panics.

use std::num::NonZeroU32;
use std::sync::Arc;

use kekule::clustering::Clustering;
use kekule::diagnostics::{DiagnosticKind, Format, Resource};
use kekule::macromolecular::{AltLocPolicy, StructureSetInterpretOptions};
use kekule::math::{PeriodicCell, Point3, Vector3};
use kekule::mmcif::MmcifWriteOptions;
use kekule::molecule::{AtomId, Molecule};
use kekule::native::{
    self, NativeKind, NativeObject, NativeReadOptions, NativeSource, NativeWriteOptions,
    NATIVE_FORMAT_OLDEST, NATIVE_FORMAT_VERSION,
};
use kekule::pdb::PdbWriteOptions;
use kekule::properties::{Period, PropertyColumn, PropertyKey, PropertyValue};
use kekule::statistics::{WeightSource, Weights};
use kekule::structure::{
    Forces, Geometry, Order, OrderPlace, Positions, Sampling, Structure, StructureSet,
    StructureSetDescription, ThermodynamicState, TimeAxis, Velocities,
};
use kekule::topology::{
    AtomSiteMetadata, InstanceAtomId, MoleculeClass, ResidueClass, Topology, TopologyBuilder,
};
use kekule::units::{
    Quantity, Unit, ANGSTROM, BAR, DALTON, DEGREE, ELEMENTARY_CHARGE, KELVIN, KILOJOULE_PER_MOLE,
    NANOMETER, PICOSECOND,
};
use kekule::{mmcif, pdb, smiles};

use super::support::{fixture, hierarchy_record};

fn key(name: &str) -> PropertyKey {
    PropertyKey::new(name).unwrap()
}

/// Encodes `source`, decodes it, and checks that the decoded object encodes
/// to the same bytes: the encoding is canonical and loses nothing it stores.
fn round_trip<'a>(source: impl Into<NativeSource<'a>>) -> NativeObject {
    let bytes = native::write(source, NativeWriteOptions::default()).unwrap();
    let decoded = native::read(bytes.as_slice(), NativeReadOptions::default()).unwrap();
    let again = match &decoded {
        NativeObject::Molecule(value) => {
            native::write(value.as_ref(), NativeWriteOptions::default())
        }
        NativeObject::Topology(value) => native::write(value, NativeWriteOptions::default()),
        NativeObject::Structure(value) => native::write(value, NativeWriteOptions::default()),
        NativeObject::StructureSet(value) => native::write(value, NativeWriteOptions::default()),
        NativeObject::StructureSetDescription(value) => {
            native::write(value.as_ref(), NativeWriteOptions::default())
        }
        NativeObject::SourcedStructure(value) => {
            native::write(value.as_ref(), NativeWriteOptions::default())
        }
        NativeObject::SourcedStructureSet(value) => {
            native::write(value.as_ref(), NativeWriteOptions::default())
        }
        NativeObject::Weights(value) => {
            native::write(value.as_ref(), NativeWriteOptions::default())
        }
        NativeObject::Clustering(value) => {
            native::write(value.as_ref(), NativeWriteOptions::default())
        }
        _ => unreachable!("every kind is listed"),
    }
    .unwrap();
    assert!(
        again == bytes,
        "re-encoding a decoded object changed its bytes"
    );
    decoded
}

fn assert_same_molecule(decoded: &Molecule, source: &Molecule) {
    assert_eq!(decoded, source);
    assert_eq!(decoded.perception(), source.perception());
    assert_eq!(decoded.properties(), source.properties());
    for atom in source.atom_ids() {
        let order = |molecule: &Molecule| {
            molecule
                .incident_bonds(atom)
                .unwrap()
                .map(|(id, _)| id)
                .collect::<Vec<_>>()
        };
        assert_eq!(order(decoded), order(source), "adjacency of {atom}");
    }
}

fn assert_same_topology(decoded: &Topology, source: &Topology) {
    assert!(decoded.same_layout(source));
    assert!(
        !decoded.shares_layout(source),
        "decoding publishes a new layout"
    );
    assert_eq!(decoded.atom_ids(), source.atom_ids());
    assert_eq!(decoded.bond_ids(), source.bond_ids());
    assert_eq!(hierarchy_record(decoded), hierarchy_record(source));
    assert_eq!(decoded.properties(), source.properties());
    for (left, right) in decoded.definitions().zip(source.definitions()) {
        assert_same_molecule(left.molecule(), right.molecule());
    }
    for (left, right) in decoded.instances().zip(source.instances()) {
        assert_eq!(left.class_assignment(), right.class_assignment());
    }
    for (left, right) in decoded.residues().zip(source.residues()) {
        assert_eq!(left.class_assignment(), right.class_assignment());
        assert_eq!(left.label_comp_id(), right.label_comp_id());
        assert_eq!(left.author_comp_id(), right.author_comp_id());
    }
}

fn bits(points: &[Point3]) -> Vec<[u64; 3]> {
    points
        .iter()
        .map(|point| [point.x.to_bits(), point.y.to_bits(), point.z.to_bits()])
        .collect()
}

fn vector_bits(vectors: Option<&[Vector3]>) -> Option<Vec<[u64; 3]>> {
    vectors.map(|vectors| {
        vectors
            .iter()
            .map(|vector| [vector.x.to_bits(), vector.y.to_bits(), vector.z.to_bits()])
            .collect()
    })
}

fn scalar_bits(values: Option<&[Option<f64>]>) -> Option<Vec<Option<u64>>> {
    values.map(|values| values.iter().map(|value| value.map(f64::to_bits)).collect())
}

fn assert_same_structure(decoded: &Structure, source: &Structure) {
    assert_same_topology(decoded.topology(), source.topology());
    assert_eq!(
        bits(decoded.positions().values().value()),
        bits(source.positions().values().value())
    );
    assert_eq!(decoded.cell(), source.cell());
    assert_eq!(
        scalar_bits(decoded.occupancies()),
        scalar_bits(source.occupancies())
    );
    assert_eq!(
        scalar_bits(decoded.b_factors().map(|values| *values.value())),
        scalar_bits(source.b_factors().map(|values| *values.value()))
    );
    assert_eq!(decoded.properties(), source.properties());
    assert_eq!(
        vector_bits(decoded.velocities().map(|values| *values.values().value())),
        vector_bits(source.velocities().map(|values| *values.values().value()))
    );
    assert_eq!(
        vector_bits(decoded.forces().map(|values| *values.values().value())),
        vector_bits(source.forces().map(|values| *values.values().value()))
    );
}

fn perceived(input: &str) -> Molecule {
    let mut molecule = smiles::to_molecules(input).unwrap().remove(0);
    molecule.perceive().unwrap();
    molecule
}

#[test]
fn molecules_round_trip_represented_chemistry_perception_and_properties() {
    let inputs = [
        "C[C@H](N)C(=O)O",
        "F/C=C\\Cl",
        "[13CH3][N+](C)(C)C",
        "[CH3:7]O[NH3+]",
        "C[C@H](F)[C@@H](Cl)Br |o1:1,&2:3|",
        "c1ccc2ccccc2c1",
        "c1ccc2[nH]ccc2c1",
        "[O-][N+](=O)c1ccccc1",
        "[Fe+2]",
    ];
    for input in inputs {
        let mut molecule = perceived(input);
        let mut properties = molecule.properties_mut();
        properties
            .owner_mut()
            .insert(key("name"), PropertyValue::String(input.into()))
            .unwrap();
        properties
            .owner_mut()
            .insert(key("mass"), PropertyValue::real(-0.0, DALTON).unwrap())
            .unwrap();
        properties
            .atoms_mut()
            .set_value(
                key("charge"),
                AtomId::new(0),
                Some(PropertyValue::real(0.25, ELEMENTARY_CHARGE).unwrap()),
            )
            .unwrap();
        let decoded = round_trip(&molecule).into_molecule().unwrap();
        assert_same_molecule(&decoded, &molecule);
    }
}

/// Methane with an int owner value `alpha`, a real owner value `mass`, and
/// an atom column `omega`, and its native bytes.
fn annotated_methane() -> (Molecule, Vec<u8>) {
    let mut molecule = smiles::to_molecules("C").unwrap().remove(0);
    let mut properties = molecule.properties_mut();
    properties
        .owner_mut()
        .insert(key("alpha"), PropertyValue::Int(3))
        .unwrap();
    properties
        .owner_mut()
        .insert(key("mass"), PropertyValue::real(16.04, DALTON).unwrap())
        .unwrap();
    properties
        .atoms_mut()
        .set_value(
            key("omega"),
            AtomId::new(0),
            Some(PropertyValue::Bool(true)),
        )
        .unwrap();
    let bytes = native::write(&molecule, NativeWriteOptions::default()).unwrap();
    (molecule, bytes)
}

fn offset(bytes: &[u8], needle: &[u8]) -> usize {
    bytes
        .windows(needle.len())
        .position(|window| window == needle)
        .unwrap()
}

fn u32_at(bytes: &[u8], at: usize) -> u32 {
    u32::from_le_bytes(bytes[at..at + 4].try_into().unwrap())
}

fn resealed(mut bytes: Vec<u8>) -> Vec<u8> {
    let end = bytes.len() - 4;
    let mut crc = u32::MAX;
    for &byte in &bytes[..end] {
        crc ^= u32::from(byte);
        for _ in 0..8 {
            crc = if crc & 1 == 1 {
                (crc >> 1) ^ 0xEDB8_8320
            } else {
                crc >> 1
            };
        }
    }
    bytes[end..].copy_from_slice(&(!crc).to_le_bytes());
    bytes
}

fn read_molecule(bytes: &[u8]) -> Molecule {
    native::read(bytes, NativeReadOptions::default())
        .unwrap()
        .into_molecule()
        .unwrap()
}

#[test]
fn values_and_columns_of_unknown_types_are_skipped() {
    let (molecule, bytes) = annotated_methane();
    // A key's length and bytes, then its type code and its entry.
    for name in ["alpha", "omega"] {
        let code = offset(&bytes, name.as_bytes()) + name.len();
        let mut newer = bytes.clone();
        newer[code] = 200;
        let decoded = read_molecule(&resealed(newer));
        let mut expected = molecule.clone();
        let mut properties = expected.properties_mut();
        if name == "alpha" {
            properties.owner_mut().remove(&key(name));
        } else {
            properties.atoms_mut().remove(&key(name));
        }
        assert_eq!(decoded.properties(), expected.properties(), "{name}");
    }
}

#[test]
fn equal_units_encode_to_equal_bytes() {
    let write = |unit| {
        let mut molecule = smiles::to_molecules("C").unwrap().remove(0);
        molecule
            .properties_mut()
            .owner_mut()
            .insert(key("reach"), PropertyValue::real(1.5, unit).unwrap())
            .unwrap();
        native::write(&molecule, NativeWriteOptions::default()).unwrap()
    };
    let named = write(NANOMETER);
    for symbol in [None, Some("nanometre")] {
        let unit = Unit::new(NANOMETER.dimension(), NANOMETER.scale(), symbol).unwrap();
        assert!(write(unit) == named, "{symbol:?}");
    }
    let decoded = read_molecule(&named);
    let Some(PropertyValue::Real { unit, .. }) = decoded.properties().owner().get(&key("reach"))
    else {
        panic!("the value reads back");
    };
    assert_eq!(unit.symbol(), Some("nm"));
}

/// A topology of `copies` instances of one carbon chain of `atoms` atoms.
fn chain_copies(atoms: usize, copies: u32) -> Vec<u8> {
    let chain = smiles::to_molecules(&"C".repeat(atoms)).unwrap().remove(0);
    let mut builder = TopologyBuilder::new();
    let definition = builder.add_molecule_definition(chain).unwrap();
    builder.add_instance(definition).unwrap();
    builder.add_instance(definition).unwrap();
    let topology = builder.build().unwrap();
    let bytes = native::write(
        &topology,
        NativeWriteOptions::default().with_perception(false),
    )
    .unwrap();
    // The topology chunk's block length, then its definition count, classes,
    // and explicit flags, then the instance count and the instances.
    let tag = offset(&bytes, b"TOPO");
    let count = tag + 8 + 4 + 1 + 1;
    assert_eq!(u32_at(&bytes, count - 6), 1, "one definition");
    assert_eq!(u32_at(&bytes, count), 2);
    let extra = copies as usize - 2;
    let mut file = bytes[..count + 12].to_vec();
    file.extend(std::iter::repeat_n(0, 4 * extra));
    file.extend_from_slice(&bytes[count + 12..]);
    file[count..count + 4].copy_from_slice(&copies.to_le_bytes());
    let block = u32_at(&file, tag + 4) + 4 * extra as u32;
    file[tag + 4..tag + 8].copy_from_slice(&block.to_le_bytes());
    resealed(file)
}

#[test]
fn topologies_past_their_capacity_fail_with_a_limit() {
    // 100,000 atoms in 42,950 instances are more than 2³² - 1.
    let bytes = chain_copies(100_000, 42_950);
    let unbounded = NativeReadOptions::default()
        .with_max_atoms(usize::MAX)
        .unwrap()
        .with_max_bonds(usize::MAX)
        .unwrap();
    let error = native::read(bytes.as_slice(), unbounded).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Limit, "{error}");
    assert_eq!(
        error
            .limit_exceeded()
            .map(|limit| (limit.resource(), limit.limit())),
        Some((Resource::Atoms, u32::MAX as usize)),
        "{error}"
    );
}

#[test]
fn units_take_trailing_fields() {
    let (molecule, bytes) = annotated_methane();
    // `mass`: its type, its entry's length, the value, then the unit's
    // length, exponents, scale, and symbol.
    let entry = offset(&bytes, b"mass") + 5;
    let unit = entry + 4 + 8;
    let unit_length = u32_at(&bytes, unit) as usize;
    let end = unit + 4 + unit_length;
    let mut newer = bytes[..end].to_vec();
    newer.extend_from_slice(b"new");
    newer.extend_from_slice(&bytes[end..]);
    for at in [unit, entry, 17] {
        let length = u32_at(&newer, at) + 3;
        newer[at..at + 4].copy_from_slice(&length.to_le_bytes());
    }
    let decoded = read_molecule(&resealed(newer));
    assert_eq!(decoded.properties(), molecule.properties());
}

#[test]
fn cip_resonance_and_fixed_hydrogens_survive() {
    let mut molecule = perceived("N[C@@H](C)C(=O)[O-]");
    kekule::stereo::cip::assign_cip_descriptors(&mut molecule, Default::default()).unwrap();
    assert!(molecule.perception().cip().is_some());
    let resonance = molecule.perception().resonance().unwrap();
    assert_eq!(resonance.bonds().len(), 2);
    let decoded = round_trip(&molecule).into_molecule().unwrap();
    assert_same_molecule(&decoded, &molecule);
}

#[test]
fn adjacency_order_is_part_of_the_round_trip() {
    let molecule = smiles::to_molecules("CCC").unwrap().pop().unwrap();
    let atoms = molecule.atom_ids().collect::<Vec<_>>();
    let bond = molecule.bond_ids().next().unwrap();
    let mut editor = molecule.to_editor();
    editor.set_bond_endpoints(bond, atoms[0], atoms[2]).unwrap();
    editor.set_bond_endpoints(bond, atoms[0], atoms[1]).unwrap();
    let rewired = editor.finish().unwrap();
    let decoded = round_trip(&rewired).into_molecule().unwrap();
    assert_same_molecule(&decoded, &rewired);
}

/// A topology with reused definitions, an interleaved dense order, a
/// hierarchy with author and label identifiers, explicit and inferred classes,
/// and annotations at every topology scope.
fn rich_topology() -> Topology {
    let water = smiles::to_molecules("O").unwrap().remove(0);
    let ligand = perceived("OCC(=O)[O-]");
    let mut builder = TopologyBuilder::new();
    let water_definition = builder.add_molecule_definition(water).unwrap();
    let first = builder.add_instance(water_definition).unwrap();
    let ligand_instance = builder.add_molecule(ligand).unwrap();
    let second = builder.add_instance(water_definition).unwrap();
    builder
        .set_molecule_class(
            kekule::topology::MoleculeDefinitionId::new(1),
            MoleculeClass::Other,
        )
        .unwrap();
    let atom = |instance, atom| InstanceAtomId::new(instance, AtomId::new(atom));
    let mut order = vec![atom(ligand_instance, 0), atom(second, 0), atom(first, 0)];
    order.extend((1..5).map(|index| atom(ligand_instance, index)));
    builder.set_atom_order(order).unwrap();
    let hierarchy = builder.hierarchy_mut();
    let chain = hierarchy.add_chain("B", Some("A".into())).unwrap();
    let solvent = hierarchy.add_chain("C", None).unwrap();
    let residue = hierarchy
        .add_residue(chain, "GLC", Some(1), Some("101".into()), Some("A".into()))
        .unwrap();
    hierarchy
        .set_residue_component_ids(residue, Some("GLC".into()), Some("LIG".into()))
        .unwrap();
    hierarchy
        .set_residue_class(residue, ResidueClass::Carbohydrate)
        .unwrap();
    for index in 0..5 {
        hierarchy
            .add_atom_site(
                residue,
                atom(ligand_instance, index),
                AtomSiteMetadata::default()
                    .with_label_atom_id(Some(format!("C{index}")))
                    .with_auth_atom_id(Some(format!("X{index}")))
                    .with_type_symbol(Some("C".into())),
            )
            .unwrap();
    }
    for (number, instance) in [(201, second), (200, first)] {
        let residue = hierarchy
            .add_residue(solvent, "HOH", None, Some(number.to_string()), None)
            .unwrap();
        hierarchy
            .add_atom_site(
                residue,
                atom(instance, 0),
                AtomSiteMetadata::default().with_label_atom_id(Some("O".into())),
            )
            .unwrap();
    }
    let mut topology = builder.build().unwrap();
    let mut properties = topology.properties_mut();
    properties
        .owner_mut()
        .insert(key("title"), PropertyValue::String("rich".into()))
        .unwrap();
    properties
        .molecule_instances_mut()
        .set_value(key("tag"), first, Some(PropertyValue::Int(-3)))
        .unwrap();
    properties
        .atoms_mut()
        .insert(
            key("partial_charge"),
            PropertyColumn::Real {
                unit: ELEMENTARY_CHARGE,
                values: vec![
                    Some(0.1),
                    None,
                    Some(-0.8),
                    None,
                    Some(0.0),
                    None,
                    Some(1.5),
                ],
            },
        )
        .unwrap();
    properties
        .bonds_mut()
        .set_value(
            key("rotatable"),
            kekule::topology::TopologyBondIndex::new(1),
            Some(PropertyValue::Bool(true)),
        )
        .unwrap();
    properties
        .chains_mut()
        .set_value(
            key("note"),
            chain,
            Some(PropertyValue::String("ligand".into())),
        )
        .unwrap();
    properties
        .residues_mut()
        .set_value(
            key("score"),
            residue,
            Some(PropertyValue::real(2.0, ANGSTROM).unwrap()),
        )
        .unwrap();
    properties
        .atom_sites_mut()
        .set_value(
            key("seen"),
            kekule::topology::AtomSiteId::new(2),
            Some(PropertyValue::Bool(false)),
        )
        .unwrap();
    topology
}

#[test]
fn topologies_keep_ids_order_hierarchy_classes_and_properties() {
    let topology = rich_topology();
    let decoded = round_trip(&topology).into_topology().unwrap();
    assert_same_topology(&decoded, &topology);
    let explicit = |topology: &Topology| {
        topology
            .instances()
            .map(|instance| instance.class_assignment().is_explicit())
            .collect::<Vec<_>>()
    };
    assert_eq!(explicit(&decoded), [false, true, false]);
    let unit = decoded
        .properties()
        .residues()
        .get(&key("score"))
        .map(|column| match column {
            PropertyColumn::Real { unit, .. } => unit.symbol(),
            _ => None,
        });
    assert_eq!(unit, Some(Some("A")), "named unit symbols are restored");
}

#[test]
fn macromolecular_structures_round_trip_bitwise() {
    for name in ["mmcif/1AKE.cif", "mmcif/1CRN.cif"] {
        let text = std::fs::read_to_string(fixture(name)).unwrap();
        let mut structure = mmcif::parse_str(&text, Default::default())
            .unwrap()
            .interpret(Default::default())
            .unwrap()
            .into_structure();
        structure.perceive().unwrap();
        structure
            .geometry_mut()
            .properties_mut()
            .owner_mut()
            .insert(key("source"), PropertyValue::String(name.into()))
            .unwrap();
        let decoded = round_trip(&structure).into_structure().unwrap();
        assert_same_structure(&decoded, &structure);
    }
}

#[test]
fn interpreted_structures_keep_their_provenance() {
    let mut unobserved = 0;
    for name in ["mmcif/9UOH.cif", "mmcif/1IRO.cif", "mmcif/1AKE.cif"] {
        let text = std::fs::read_to_string(fixture(name)).unwrap();
        let interpretation = mmcif::parse_str(&text, Default::default())
            .unwrap()
            .interpret(Default::default())
            .unwrap();
        let provenance = interpretation.provenance();
        assert!(!provenance.instances().is_empty(), "{name}");
        assert!(!provenance.polymer_entities().is_empty(), "{name}");
        let coordinated = !name.contains("1AKE");
        assert_eq!(!provenance.coordination().is_empty(), coordinated, "{name}");
        unobserved += provenance
            .polymer_entities()
            .iter()
            .flat_map(|entity| entity.instances())
            .flat_map(|instance| instance.positions())
            .filter(|position| position.residue().is_none())
            .count();

        let decoded = round_trip(&interpretation)
            .into_sourced_structure()
            .unwrap();
        assert_eq!(decoded.provenance(), provenance, "{name}");
        assert_same_structure(decoded.structure(), interpretation.structure());
        // The mmCIF and PDB writers state the same records, metal
        // coordination and entities included, from the decoded provenance.
        let written = |source: mmcif::MmcifBlockSource<'_>| {
            mmcif::write([source], MmcifWriteOptions::default())
                .unwrap()
                .0
        };
        assert_eq!(
            written((&decoded).into()),
            written((&interpretation).into()),
            "{name}"
        );
        // 9UOH has a five-character component, which PDB cannot hold.
        if !name.contains("9UOH") {
            let written = |source: pdb::PdbSource<'_>| {
                pdb::write(source, PdbWriteOptions::default()).unwrap().0
            };
            assert_eq!(
                written((&decoded).into()),
                written((&interpretation).into()),
                "{name}"
            );
            assert_eq!(
                written((&decoded).into()).contains("\nLINK  "),
                coordinated,
                "{name}"
            );
        }

        // A structure and its provenance held apart write the same bytes, and
        // so does the interpretation without its report.
        let (structure, provenance) = interpretation.clone().into_sourced().into_parts();
        let apart = native::write(
            NativeSource::sourced_structure(&structure, &provenance),
            NativeWriteOptions::default(),
        )
        .unwrap();
        assert!(apart == native::write(&interpretation, NativeWriteOptions::default()).unwrap());
        // A reader that wants the structure alone drops the provenance.
        let structure = native::read(apart.as_slice(), NativeReadOptions::default())
            .unwrap()
            .into_structure()
            .unwrap();
        assert_same_structure(&structure, interpretation.structure());
    }
    // The canonical sequences show residues the structures lack.
    assert!(unobserved > 0);
}

#[test]
fn interpreted_conformations_keep_one_provenance_per_geometry() {
    let text = std::fs::read_to_string(fixture("mmcif/1AKE.cif")).unwrap();
    let document = mmcif::parse_str(&text, Default::default()).unwrap();
    let selections = StructureSetInterpretOptions::default()
        .with_conformations(Some(
            ["A", "B"]
                .map(|label| AltLocPolicy::SelectLabel(label.into()))
                .to_vec(),
        ))
        .unwrap();
    let interpretation = document.interpret_structure_set(selections).unwrap();
    assert_eq!(interpretation.reports().len(), 2);
    assert!(interpretation
        .reports()
        .iter()
        .all(|report| !report.alternate_locations().is_empty()));
    assert_ne!(interpretation.reports()[0], interpretation.reports()[1]);
    assert_eq!(interpretation.provenance().len(), 2);
    assert_ne!(
        interpretation.provenance()[0],
        interpretation.provenance()[1]
    );
    // The conformations are two unordered geometries of one topology.
    assert_eq!(interpretation.structure_set().len(), 2);
    assert_eq!(interpretation.structure_set().order(), None);

    let decoded = round_trip(&interpretation)
        .into_sourced_structure_set()
        .unwrap();
    assert_eq!(decoded.provenance(), interpretation.provenance());
    assert_same_structure_set(decoded.structure_set(), interpretation.structure_set());
    let written = |source: mmcif::MmcifBlockSource<'_>| {
        mmcif::write([source], MmcifWriteOptions::default())
            .unwrap()
            .0
    };
    assert_eq!(
        written((&decoded).into()),
        written((&interpretation).into())
    );
    // One block, a coordinate model per conformation, each with every atom
    // once and no alternate location left to state.
    let text = written((&interpretation).into());
    assert_eq!(
        text.matches("\ndata_").count() + usize::from(text.starts_with("data_")),
        1
    );
    let atoms = interpretation.structure_set().topology().atom_count();
    let rows = text
        .lines()
        .filter(|line| line.starts_with("ATOM ") || line.starts_with("HETATM "))
        .map(|line| line.split_whitespace().collect::<Vec<_>>())
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), 2 * atoms);
    for model in ["1", "2"] {
        assert_eq!(
            rows.iter().filter(|row| row.last() == Some(&model)).count(),
            atoms,
            "model {model}"
        );
    }
    assert!(rows.iter().all(|row| row[4] == "."));

    let bytes = native::write(&interpretation, NativeWriteOptions::default()).unwrap();
    let set = native::read(bytes.as_slice(), NativeReadOptions::default())
        .unwrap()
        .into_structure_set()
        .unwrap();
    assert_same_structure_set(&set, interpretation.structure_set());
}

#[test]
fn provenance_is_stored_only_when_given() {
    let text = std::fs::read_to_string(fixture("mmcif/1CRN.cif")).unwrap();
    let interpretation = mmcif::parse_str(&text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap();
    let plain = native::write(interpretation.structure(), NativeWriteOptions::default()).unwrap();
    let interpreted = native::write(&interpretation, NativeWriteOptions::default()).unwrap();
    // Both are structures of format version 1: the provenance is a chunk after
    // the structure's.
    assert_eq!(NATIVE_FORMAT_VERSION, 1);
    for bytes in [&plain, &interpreted] {
        assert_eq!(bytes[8..12], NATIVE_FORMAT_VERSION.to_le_bytes());
    }
    assert_eq!((plain[12], interpreted[12]), (3, 3));
    let end = plain.len() - 8;
    assert_eq!(interpreted[..end], plain[..end]);
    assert_eq!(&interpreted[end..end + 4], b"PROV");

    let error = native::read(plain.as_slice(), NativeReadOptions::default())
        .unwrap()
        .into_sourced_structure()
        .unwrap_err();
    assert_eq!(
        error.format_detail::<kekule::native::NativeReadErrorKind>(),
        Some(&kekule::native::NativeReadErrorKind::Kind {
            expected: NativeKind::SourcedStructure,
            found: NativeKind::Structure,
        })
    );
    assert_eq!(
        error.to_string(),
        "Cannot interpret the native input. The input holds a structure, not a structure with provenance."
    );

    // Kind 0 is no kind; kinds above 6 are a newer Kekule's.
    let mut unknown = interpreted.clone();
    unknown[12] = 0;
    let error = native::read(unknown.as_slice(), NativeReadOptions::default()).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::InvalidValue);
    assert!(
        error.to_string().contains("The object kind 0 is no kind."),
        "{error}"
    );
    for code in [7, 15, u8::MAX] {
        unknown[12] = code;
        let error = native::read(unknown.as_slice(), NativeReadOptions::default()).unwrap_err();
        assert_eq!(error.kind(), DiagnosticKind::Unsupported);
        assert!(
            error.to_string().contains(&format!(
                "The input holds an object of kind {code}, written by a newer Kekule."
            )),
            "{error}"
        );
    }
}

fn assert_same_structure_set(decoded: &StructureSet, source: &StructureSet) {
    assert_same_topology(decoded.topology(), source.topology());
    assert_eq!(decoded.properties(), source.properties());
    assert_eq!(decoded.len(), source.len());
    for (left, right) in decoded.iter().zip(source.iter()) {
        assert_eq!(left.payload(), right.payload());
        assert_eq!(
            bits(left.payload().positions().values().value()),
            bits(right.payload().positions().values().value())
        );
    }
    assert_eq!(decoded.order(), source.order());
    assert_eq!(decoded.columns(), source.columns());
    assert_eq!(decoded.sampling(), source.sampling());
}

/// Asserts that the native header of `bytes` is the current version of
/// `kind`.
fn assert_header(bytes: &[u8], kind: u8) {
    assert_eq!(bytes[..8], [0x8B, b'K', b'E', b'K', 0x0D, 0x0A, 0x1A, 0x0A]);
    assert_eq!(bytes[8..12], NATIVE_FORMAT_VERSION.to_le_bytes());
    assert_eq!(bytes[12], kind);
}

/// Three water geometries with every per-geometry field: a cell, occupancies, B
/// factors, properties, velocities, and forces on the first, none on the
/// second, and velocities alone on the third.
fn rich_geometries() -> Vec<Geometry> {
    let mut first = Geometry::new(positions(0.5)).with_cell(cell());
    first.set_occupancies(Some(vec![Some(0.5), None])).unwrap();
    first
        .set_b_factors(Some(Quantity::new(
            vec![None, Some(-0.0)],
            kekule::units::SQUARE_ANGSTROM,
        )))
        .unwrap();
    first
        .properties_mut()
        .owner_mut()
        .insert(key("replica"), PropertyValue::Int(4))
        .unwrap();
    let velocities = || {
        Velocities::from_vec(Quantity::new(
            vec![Vector3::new(1.0, -2.0, 3.0); 2],
            kekule::units::NANOMETER_PER_PICOSECOND,
        ))
        .unwrap()
    };
    first.set_velocities(Some(velocities())).unwrap();
    first
        .set_forces(Some(
            Forces::from_vec(Quantity::new(
                vec![Vector3::new(-1.0, 0.5, 1e-300); 2],
                kekule::units::KILOJOULE_PER_MOLE_PER_NANOMETER,
            ))
            .unwrap(),
        ))
        .unwrap();
    let mut third = Geometry::new(positions(f64::MIN_POSITIVE));
    third.set_velocities(Some(velocities())).unwrap();
    vec![first, Geometry::new(positions(1.0)), third]
}

fn rich_set() -> StructureSet {
    let mut set = StructureSet::from_geometries(water_topology(), rich_geometries()).unwrap();
    set.properties_mut()
        .insert(key("method"), PropertyValue::String("REMD".into()))
        .unwrap();
    let mut columns = set.columns_mut();
    columns
        .insert(
            key("bias"),
            PropertyColumn::Real {
                unit: KILOJOULE_PER_MOLE,
                values: vec![Some(1.5), None, Some(-0.0)],
            },
        )
        .unwrap();
    columns
        .insert(
            key("stage"),
            PropertyColumn::String(vec![None, Some("npt".into()), None]),
        )
        .unwrap();
    set
}

#[test]
fn structure_sets_keep_every_order_kind_and_geometry_field() {
    let times = |values: Vec<f64>| Some(Quantity::new(values, PICOSECOND));
    let orders = [
        None,
        Some(Order::Time(
            TimeAxis::new(times(vec![0.0, 0.002, -0.0]), Some(vec![0, 1, u64::MAX])).unwrap(),
        )),
        Some(Order::Time(
            TimeAxis::new(times(vec![1.0, 2.0, 3.0]), None).unwrap(),
        )),
        Some(Order::Time(
            TimeAxis::new(None, Some(vec![5, 10, 15])).unwrap(),
        )),
        Some(Order::Time(TimeAxis::new(None, None).unwrap())),
        Some(Order::Step(vec![u64::MAX, 0, 7])),
        Some(Order::Coordinate {
            unit: DEGREE,
            values: vec![-0.0, 1e-300, -90.5],
        }),
    ];
    for order in orders {
        let mut set = rich_set();
        set.set_order(order.clone()).unwrap();
        let decoded = round_trip(&set).into_structure_set().unwrap();
        assert_same_structure_set(&decoded, &set);
        assert_eq!(decoded.order(), order.as_ref());
    }
    // A coordinate keeps its sign bit and unit.
    let mut scan = rich_set();
    scan.set_order(Some(Order::Coordinate {
        unit: DEGREE,
        values: vec![-0.0, 1.0, 2.0],
    }))
    .unwrap();
    let decoded = round_trip(&scan).into_structure_set().unwrap();
    let Some(Order::Coordinate { unit, values }) = decoded.order() else {
        panic!("a coordinate order");
    };
    assert_eq!((*unit, values[0].to_bits()), (DEGREE, (-0.0_f64).to_bits()));

    // An empty set keeps its order.
    let mut empty = StructureSet::new(water_topology());
    empty
        .set_order(Some(Order::Coordinate {
            unit: ANGSTROM,
            values: Vec::new(),
        }))
        .unwrap();
    let decoded = round_trip(&empty).into_structure_set().unwrap();
    assert_same_structure_set(&decoded, &empty);
}

/// Log weights bit for bit: of either sign, a negative zero, and the most
/// negative finite value.
fn log_weight_bits(weights: &Weights) -> Vec<Option<u64>> {
    (0..weights.len())
        .map(|geometry| weights.log_weight(geometry).map(f64::to_bits))
        .collect()
}

/// Asserts that `error` is of a record of `found` read as `expected`, with
/// `message`.
fn assert_kind_error(
    error: kekule::diagnostics::FormatError,
    expected: NativeKind,
    found: NativeKind,
    message: &str,
) {
    assert_eq!(error.kind(), DiagnosticKind::Inconsistent);
    assert_eq!(
        error.format_detail::<kekule::native::NativeReadErrorKind>(),
        Some(&kekule::native::NativeReadErrorKind::Kind { expected, found })
    );
    assert_eq!(error.to_string(), message);
}

#[test]
fn weights_keep_their_log_weights_and_source_bit_for_bit() {
    let log_weights = vec![Some(-1.5), None, Some(-0.0), Some(f64::MIN), Some(2.5)];
    let isobaric = ThermodynamicState::isothermal_isobaric(
        Quantity::new(300.0 + f64::EPSILON * 256.0, KELVIN),
        Quantity::new(1e-300, BAR),
    )
    .unwrap();
    let every = [
        Weights::equal(4),
        Weights::equal(0),
        Weights::given(log_weights.clone(), None).unwrap(),
        Weights::given(log_weights.clone(), Some(Quantity::new(298.15, KELVIN))).unwrap(),
        boltzmann(),
        bias(isobaric),
    ];
    for weights in every {
        let bytes = native::write(&weights, NativeWriteOptions::default()).unwrap();
        assert_header(&bytes, 5);
        // Weights store no perception, so either option writes them alike.
        assert!(
            native::write(
                &weights,
                NativeWriteOptions::default().with_perception(false)
            )
            .unwrap()
                == bytes
        );
        let decoded = round_trip(&weights);
        assert_eq!(decoded.kind(), NativeKind::Weights);
        let decoded = decoded.into_weights().unwrap();
        assert_eq!(decoded, weights);
        assert_eq!(log_weight_bits(&decoded), log_weight_bits(&weights));
        let temperature_bits =
            |weights: &Weights| weights.temperature().map(|value| value.value().to_bits());
        assert_eq!(temperature_bits(&decoded), temperature_bits(&weights));
        for len in 0..bytes.len() {
            assert!(native::read(&bytes[..len], NativeReadOptions::default()).is_err());
        }
    }

    let weights = Weights::given(log_weights, None).unwrap();
    let bytes = native::write(&weights, NativeWriteOptions::default()).unwrap();

    // Weights are no other kind, and no other kind is weights.
    let read = |bytes: &[u8]| native::read(bytes, NativeReadOptions::default()).unwrap();
    assert_kind_error(
        read(&bytes).into_structure_set().unwrap_err(),
        NativeKind::StructureSet,
        NativeKind::Weights,
        "Cannot interpret the native input. The input holds weights, not a structure set.",
    );
    assert_kind_error(
        read(&bytes).into_clustering().unwrap_err(),
        NativeKind::Clustering,
        NativeKind::Weights,
        "Cannot interpret the native input. The input holds weights, not a clustering.",
    );
    let set = native::write(&rich_set(), NativeWriteOptions::default()).unwrap();
    assert_kind_error(
        read(&set).into_weights().unwrap_err(),
        NativeKind::Weights,
        NativeKind::StructureSet,
        "Cannot interpret the native input. The input holds a structure set, not weights.",
    );

    // The geometry count, after the header, the chunk tag, and the block
    // length, is bounded before anything is read for it.
    let limited = NativeReadOptions::default().with_max_items(4).unwrap();
    let mut huge = bytes.clone();
    huge[21..25].copy_from_slice(&u32::MAX.to_le_bytes());
    for (input, options) in [(&bytes, limited), (&huge, NativeReadOptions::default())] {
        let error = native::read(input.as_slice(), options).unwrap_err();
        assert_eq!(error.kind(), DiagnosticKind::Limit);
        assert_eq!(
            error.limit_exceeded().map(|limit| limit.resource()),
            Some(Resource::Records)
        );
    }
}

/// Boltzmann weights of three geometries of the rich set.
fn boltzmann() -> Weights {
    let mut set = rich_set();
    let energy = key("energy");
    set.columns_mut()
        .insert(
            energy.clone(),
            PropertyColumn::Real {
                unit: KILOJOULE_PER_MOLE,
                values: vec![Some(-12.5), None, Some(-0.0)],
            },
        )
        .unwrap();
    let weights = Weights::boltzmann(&set, &energy, Quantity::new(310.0, KELVIN)).unwrap();
    assert!(matches!(
        weights.source(),
        WeightSource::Boltzmann { energy: stored, .. } if *stored == energy
    ));
    weights
}

/// Bias weights of the rich set from its bias column, sampled in `state`.
fn bias(state: ThermodynamicState) -> Weights {
    let mut set = rich_set();
    set.set_order(Some(Order::Step(vec![0, 500, 1000])))
        .unwrap();
    let sampling = Sampling::new(state).with_bias([key("bias")]).unwrap();
    set.set_sampling(Some(sampling)).unwrap();
    let weights = Weights::from_bias(&set).unwrap().into_weights();
    assert_eq!(weights.source(), &WeightSource::Bias { state });
    weights
}

#[test]
fn clusterings_keep_their_clusters_and_representatives() {
    let clusterings = [
        // Two clusters of four geometries, one in none.
        Clustering::new(vec![Some(1), None, Some(1), Some(0)], vec![3, 2]).unwrap(),
        // No clusters, and no geometries.
        Clustering::new(vec![None, None], Vec::new()).unwrap(),
        Clustering::new(Vec::new(), Vec::new()).unwrap(),
    ];
    for clustering in clusterings {
        let bytes = native::write(&clustering, NativeWriteOptions::default()).unwrap();
        assert_header(&bytes, 6);
        let decoded = round_trip(&clustering);
        assert_eq!(decoded.kind(), NativeKind::Clustering);
        assert_eq!(decoded.into_clustering().unwrap(), clustering);
        for len in 0..bytes.len() {
            assert!(native::read(&bytes[..len], NativeReadOptions::default()).is_err());
        }
    }

    let clustering = Clustering::new(vec![Some(1), None, Some(1), Some(0)], vec![3, 2]).unwrap();
    let decoded = round_trip(&clustering).into_clustering().unwrap();
    assert_eq!(decoded.cluster_of(0), Some(1));
    assert_eq!(decoded.cluster_of(1), None);
    assert_eq!(decoded.members(1).collect::<Vec<_>>(), [0, 2]);
    assert_eq!(decoded.representatives(), [3, 2]);

    let bytes = native::write(&clustering, NativeWriteOptions::default()).unwrap();
    let read = |bytes: &[u8]| native::read(bytes, NativeReadOptions::default()).unwrap();
    assert_kind_error(
        read(&bytes).into_weights().unwrap_err(),
        NativeKind::Weights,
        NativeKind::Clustering,
        "Cannot interpret the native input. The input holds a clustering, not weights.",
    );

    // Both counts are bounded before anything is read for them.
    let limited = NativeReadOptions::default().with_max_items(3).unwrap();
    let mut huge = bytes.clone();
    huge[25..29].copy_from_slice(&u32::MAX.to_le_bytes());
    for (input, options) in [(&bytes, limited), (&huge, NativeReadOptions::default())] {
        let error = native::read(input.as_slice(), options).unwrap_err();
        assert_eq!(error.kind(), DiagnosticKind::Limit);
        assert_eq!(
            error.limit_exceeded().map(|limit| limit.resource()),
            Some(Resource::Records)
        );
    }
}

#[test]
fn sourced_structure_sets_keep_one_provenance_per_geometry() {
    let text = std::fs::read_to_string(fixture("mmcif/1AKE.cif")).unwrap();
    let document = mmcif::parse_str(&text, Default::default()).unwrap();
    let selections = StructureSetInterpretOptions::default()
        .with_conformations(Some(
            ["A", "B"]
                .map(|label| AltLocPolicy::SelectLabel(label.into()))
                .to_vec(),
        ))
        .unwrap();
    let conformations = document.interpret_structure_set(selections).unwrap();
    let bytes = native::write(&conformations, NativeWriteOptions::default()).unwrap();
    assert_eq!(bytes[12], 4);
    let interpretation = native::read(bytes.as_slice(), NativeReadOptions::default())
        .unwrap()
        .into_sourced_structure_set()
        .unwrap();
    assert_eq!(interpretation.provenance(), conformations.provenance());
    assert_same_structure_set(
        interpretation.structure_set(),
        conformations.structure_set(),
    );
    let decoded = round_trip(&interpretation)
        .into_sourced_structure_set()
        .unwrap();
    assert_eq!(decoded.provenance(), interpretation.provenance());
    assert_same_structure_set(decoded.structure_set(), interpretation.structure_set());

    // A set and its provenance held apart write the same bytes; a set needs
    // one provenance per geometry.
    let (set, provenance) = interpretation.clone().into_parts();
    let apart = native::write(
        NativeSource::sourced_structure_set(&set, &provenance),
        NativeWriteOptions::default(),
    )
    .unwrap();
    assert!(apart == bytes);
    let error = native::write(
        NativeSource::sourced_structure_set(&set, &provenance[..1]),
        NativeWriteOptions::default(),
    )
    .unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Inconsistent);
    assert_eq!(
        error.to_string(),
        "Cannot write the native output. The structure set has 2 geometries and 1 provenance record. Give one record per geometry."
    );
    // A reader that wants the set alone drops the provenance.
    let alone = native::read(bytes.as_slice(), NativeReadOptions::default())
        .unwrap()
        .into_structure_set()
        .unwrap();
    assert_same_structure_set(&alone, &set);
    let error = native::read(
        native::write(&set, NativeWriteOptions::default())
            .unwrap()
            .as_slice(),
        NativeReadOptions::default(),
    )
    .unwrap()
    .into_sourced_structure_set()
    .unwrap_err();
    assert_eq!(
        error.format_detail::<kekule::native::NativeReadErrorKind>(),
        Some(&kekule::native::NativeReadErrorKind::Kind {
            expected: NativeKind::SourcedStructureSet,
            found: NativeKind::StructureSet,
        })
    );
}

#[test]
fn structure_set_descriptions_store_the_number_of_geometries() {
    let mut set = rich_set();
    set.set_order(Some(Order::Step(vec![1, 2, 3]))).unwrap();
    let description = StructureSetDescription::of(&set);
    assert_eq!(description.geometry_count(), 3);
    let decoded = round_trip(&description);
    assert_eq!(decoded.kind(), NativeKind::StructureSet);
    let error = decoded.clone().into_structure_set().unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Inconsistent);
    assert_eq!(
        error.format_detail::<kekule::native::NativeReadErrorKind>(),
        Some(&kekule::native::NativeReadErrorKind::ExternalGeometries { geometries: 3 })
    );
    assert_eq!(
        error.to_string(),
        "Cannot interpret the native input. The input's structure set stores its 3 geometries elsewhere."
    );
    let decoded = decoded.into_structure_set_description().unwrap();
    assert_same_topology(decoded.topology(), set.topology());
    assert_eq!(decoded.properties(), set.properties());
    assert_eq!(decoded.geometry_count(), 3);
    assert_eq!(decoded.order(), set.order());
    assert_eq!(decoded.columns(), set.columns());

    // A full record describes itself too.
    let full = native::read(
        native::write(&set, NativeWriteOptions::default())
            .unwrap()
            .as_slice(),
        NativeReadOptions::default(),
    )
    .unwrap()
    .into_structure_set_description()
    .unwrap();
    assert_eq!(full.geometry_count(), 3);
    assert_eq!(full.order(), set.order());
    assert_eq!(full.columns(), set.columns());

    // The count is bounded like stored geometries, and the order is checked
    // against it.
    let bytes = native::write(&description, NativeWriteOptions::default()).unwrap();
    let limited = NativeReadOptions::default().with_max_items(2).unwrap();
    let error = native::read(bytes.as_slice(), limited).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Limit);
    assert!(StructureSetDescription::new(water_topology(), 2)
        .with_order(Some(Order::Step(vec![1, 2, 3])))
        .is_err());
    for len in 0..bytes.len() {
        assert!(native::read(&bytes[..len], NativeReadOptions::default()).is_err());
    }
}

#[test]
fn stored_column_periods_are_checked() {
    let read = |bytes: &[u8]| native::read(bytes, NativeReadOptions::default());
    let period =
        |min, max| Period::new(Quantity::new(min, DEGREE), Quantity::new(max, DEGREE)).unwrap();
    // Periods of the absent columns "p" and "q", beside an integer column
    // "n".
    let mut set = StructureSet::from_geometries(water_topology(), rich_geometries()).unwrap();
    set.columns_mut()
        .insert(key("n"), PropertyColumn::Int(vec![Some(1), None, Some(3)]))
        .unwrap();
    set.set_period(key("p"), Some(period(-180.0, 180.0)))
        .unwrap();
    set.set_period(key("q"), Some(period(0.0, 360.0))).unwrap();
    let bytes = native::write(&set, NativeWriteOptions::default()).unwrap();
    assert_eq!(
        read(&bytes)
            .unwrap()
            .into_structure_set()
            .unwrap()
            .periods(),
        set.periods()
    );
    // The periods end the set record, so each needle's last occurrence.
    let last = |needle: &[u8]| {
        bytes
            .windows(needle.len())
            .rposition(|window| window == needle)
            .unwrap()
    };
    let invalid = |damaged: Vec<u8>, message: &str| {
        let error = read(&resealed(damaged)).unwrap_err();
        assert_eq!(error.kind(), DiagnosticKind::InvalidValue, "{error}");
        assert!(error.to_string().contains(message), "{error}");
    };

    // Bounds of no circle: reversed, or not finite.
    let bound = |value: f64| value.to_le_bytes();
    let min = last(&bound(-180.0));
    assert_eq!(&bytes[min + 8..min + 16], bound(180.0));
    let mut reversed = bytes.clone();
    reversed[min..min + 8].copy_from_slice(&bound(180.0));
    reversed[min + 8..min + 16].copy_from_slice(&bound(-180.0));
    invalid(reversed, "A stored column period is not valid.");
    let mut endless = bytes.clone();
    endless[min + 8..min + 16].copy_from_slice(&bound(f64::INFINITY));
    invalid(endless, "A stored column period is not valid.");

    // Keys out of order.
    let q = last(b"\x01\x00\x00\x00q");
    let mut unordered = bytes.clone();
    unordered[q + 4] = b'p';
    invalid(unordered, "not in ascending order");

    // A period of a column that holds integers.
    let p = last(b"\x01\x00\x00\x00p");
    let mut integers = bytes.clone();
    integers[p + 4] = b'n';
    let error = read(&resealed(integers)).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::InvalidValue, "{error}");
    let source = std::error::Error::source(&error).map(ToString::to_string);
    assert_eq!(
        source.as_deref(),
        Some("The column \"n\" holds no real numbers of the period's dimension.")
    );
}

#[test]
fn sets_and_descriptions_keep_their_sampling_record() {
    let mut set = rich_set();
    set.set_order(Some(Order::Step(vec![0, 500, 1000])))
        .unwrap();
    let state = ThermodynamicState::isothermal_isobaric(
        Quantity::new(300.0 + f64::EPSILON * 256.0, KELVIN),
        Quantity::new(1e-300, BAR),
    )
    .unwrap();
    let sampling = Sampling::new(state)
        .with_from_step(u64::MAX)
        .with_method("GaMD dual boost")
        .with_potential_energy(key("potential_energy"))
        .unwrap()
        .with_bias([key("bias"), key("bias.dihedral")])
        .unwrap();
    set.set_sampling(Some(sampling.clone())).unwrap();
    let decoded = round_trip_set(&set);
    let state = decoded.sampling().unwrap().state();
    assert_eq!(
        state.temperature().value().to_bits(),
        sampling.state().temperature().value().to_bits()
    );
    assert_eq!(
        state.pressure().map(|pressure| pressure.value().to_bits()),
        Some(1e-300_f64.to_bits())
    );

    let description = round_trip(&StructureSetDescription::of(&set))
        .into_structure_set_description()
        .unwrap();
    assert_eq!(description.sampling(), Some(&sampling));

    // A canonical record without optional fields.
    let canonical = ThermodynamicState::canonical(Quantity::new(310.0, KELVIN)).unwrap();
    set.set_sampling(Some(Sampling::new(canonical))).unwrap();
    round_trip_set(&set);
}

#[test]
fn structure_sets_of_every_order_are_one_kind() {
    let mut site = StructureSet::from_geometries(water_topology(), water_geometries()).unwrap();
    site.properties_mut()
        .insert(key("method"), PropertyValue::String("REMD".into()))
        .unwrap();
    let mut timed = StructureSet::from_geometries(
        water_topology(),
        (0..2u32).map(|index| Geometry::new(positions(f64::from(index)))),
    )
    .unwrap();
    timed
        .set_order(Some(Order::Time(
            TimeAxis::new(Some(Quantity::new(vec![0.0, 1.0], PICOSECOND)), None).unwrap(),
        )))
        .unwrap();
    let mut scan =
        StructureSet::from_geometries(water_topology(), [Geometry::new(positions(0.0))]).unwrap();
    scan.set_order(Some(Order::Coordinate {
        unit: DEGREE,
        values: vec![-0.0],
    }))
    .unwrap();
    for set in [&site, &timed, &scan] {
        let bytes = native::write(set, NativeWriteOptions::default()).unwrap();
        assert_header(&bytes, 4);
        assert_same_structure_set(&round_trip(set).into_structure_set().unwrap(), set);
    }
}

fn water_topology() -> Arc<Topology> {
    Arc::new(Topology::from_molecules(smiles::to_molecules("O.O").unwrap()).unwrap())
}

fn positions(seed: f64) -> Positions {
    Positions::new(Quantity::new(
        vec![
            Point3::new(seed, -0.0, 1e-300),
            Point3::new(1.0 / 3.0, seed, -2.5),
        ],
        NANOMETER,
    ))
    .unwrap()
}

fn cell() -> PeriodicCell {
    PeriodicCell::new(
        Quantity::new(
            [
                Vector3::new(3.0, 0.0, 0.0),
                Vector3::new(0.1, 3.0, 0.0),
                Vector3::new(0.0, 0.0, 3.0),
            ],
            NANOMETER,
        ),
        [true, true, false],
    )
    .unwrap()
}

/// Four geometries of water: the first with a cell, an occupancy, and an
/// owner property, the last with the smallest positive coordinate.
fn water_geometries() -> Vec<Geometry> {
    let mut first = Geometry::new(positions(0.5)).with_cell(cell());
    first.set_occupancies(Some(vec![Some(0.5), None])).unwrap();
    first
        .properties_mut()
        .owner_mut()
        .insert(key("replica"), PropertyValue::Int(4))
        .unwrap();
    vec![
        first,
        Geometry::new(positions(1.0)),
        Geometry::new(positions(2.0)),
        Geometry::new(positions(f64::MIN_POSITIVE)),
    ]
}

/// Asserts that a set round trips as a structure set record, returning the
/// decoded set.
fn round_trip_set(set: &StructureSet) -> StructureSet {
    assert_header(
        &native::write(set, NativeWriteOptions::default()).unwrap(),
        4,
    );
    let decoded = round_trip(set).into_structure_set().unwrap();
    assert_same_structure_set(&decoded, set);
    decoded
}

#[test]
fn time_orders_keep_time_step_velocities_and_forces() {
    let geometries = (0..3u32).map(|index| {
        let mut geometry = Geometry::new(positions(f64::from(index)));
        if index != 1 {
            geometry.set_cell(Some(cell()));
            geometry
                .set_velocities(Some(
                    Velocities::from_vec(Quantity::new(
                        vec![Vector3::new(1.0, 2.0, 3.0); 2],
                        kekule::units::NANOMETER_PER_PICOSECOND,
                    ))
                    .unwrap(),
                ))
                .unwrap();
            geometry
                .set_forces(Some(
                    Forces::from_vec(Quantity::new(
                        vec![Vector3::new(-1.0, 0.5, 0.0); 2],
                        kekule::units::KILOJOULE_PER_MOLE_PER_NANOMETER,
                    ))
                    .unwrap(),
                ))
                .unwrap();
        }
        geometry
    });
    let mut set = StructureSet::from_geometries(water_topology(), geometries).unwrap();
    let times = (0..3u32).map(|index| f64::from(index) * 0.002).collect();
    let steps = (0..3u64).map(|index| u64::MAX - index).collect();
    set.set_order(Some(Order::Time(
        TimeAxis::new(Some(Quantity::new(times, PICOSECOND)), Some(steps)).unwrap(),
    )))
    .unwrap();
    set.get_mut(2)
        .unwrap()
        .atom_properties_mut()
        .set_value(
            key("flag"),
            kekule::topology::TopologyAtomIndex::new(1),
            Some(PropertyValue::Bool(true)),
        )
        .unwrap();
    round_trip_set(&set);

    // A time order without times or steps keeps having none.
    let mut untimed = StructureSet::from_geometries(
        water_topology(),
        [Geometry::new(positions(0.0)), Geometry::new(positions(1.0))],
    )
    .unwrap();
    untimed
        .set_order(Some(Order::Time(TimeAxis::new(None, None).unwrap())))
        .unwrap();
    let decoded = round_trip_set(&untimed);
    assert!(decoded.iter().all(|geometry| geometry.place()
        == Some(OrderPlace::Time {
            time: None,
            step: None
        })));
}

#[test]
fn step_and_coordinate_orders_keep_places_cells_and_values() {
    // An optimization history: steps, energies, a cell, and atom values.
    let geometries = (0..3).map(|index| {
        let mut geometry = Geometry::new(positions(f64::from(index)));
        if index == 1 {
            geometry = geometry.with_cell(cell());
        }
        geometry
            .properties_mut()
            .owner_mut()
            .insert(
                key("energy"),
                PropertyValue::real(-1.5 - f64::from(index), KILOJOULE_PER_MOLE).unwrap(),
            )
            .unwrap();
        geometry
    });
    let mut history = StructureSet::from_geometries(water_topology(), geometries).unwrap();
    history
        .set_order(Some(Order::Step(vec![0, 7, u64::MAX])))
        .unwrap();
    history
        .properties_mut()
        .insert(key("converged"), PropertyValue::Bool(true))
        .unwrap();
    history
        .get_mut(2)
        .unwrap()
        .atom_properties_mut()
        .set_value(
            key("flag"),
            kekule::topology::TopologyAtomIndex::new(1),
            Some(PropertyValue::Bool(true)),
        )
        .unwrap();
    let decoded = round_trip_set(&history);
    assert_eq!(
        decoded.get(2).unwrap().place(),
        Some(OrderPlace::Step(u64::MAX))
    );

    // A relaxed scan in degrees, swept back, with a negative zero.
    let mut scan = StructureSet::from_geometries(
        water_topology(),
        (0..4).map(|index| Geometry::new(positions(f64::from(index)))),
    )
    .unwrap();
    scan.set_order(Some(Order::Coordinate {
        unit: DEGREE,
        values: vec![-0.0, 1e-300, 180.0, -90.5],
    }))
    .unwrap();
    let decoded = round_trip_set(&scan);
    let Some(OrderPlace::Coordinate(first)) = decoded.get(0).unwrap().place() else {
        panic!("a coordinate order places its geometries by coordinate");
    };
    assert_eq!(first.value().to_bits(), (-0.0_f64).to_bits());
    assert_eq!(first.unit(), DEGREE);

    // An empty set keeps its order's unit.
    let mut empty = StructureSet::new(water_topology());
    empty
        .set_order(Some(Order::Coordinate {
            unit: ANGSTROM,
            values: Vec::new(),
        }))
        .unwrap();
    let decoded = round_trip_set(&empty);
    assert!(decoded.is_empty());

    // The geometry count is bounded; every truncation fails cleanly.
    let bytes = native::write(&scan, NativeWriteOptions::default()).unwrap();
    let decoded = native::read(bytes.as_slice(), NativeReadOptions::default()).unwrap();
    assert_eq!(decoded.kind(), NativeKind::StructureSet);
    let limited = NativeReadOptions::default().with_max_items(3).unwrap();
    let error = native::read(bytes.as_slice(), limited).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Limit);
    for len in 0..bytes.len() {
        assert!(native::read(&bytes[..len], NativeReadOptions::default()).is_err());
    }
}

#[test]
fn structures_keep_cells_occupancies_b_factors_and_geometry_properties() {
    let topology = rich_topology();
    let points = (0..7)
        .map(|index| Point3::new(f64::from(index), -f64::from(index), 0.125))
        .collect::<Vec<_>>();
    let mut structure = Structure::new(
        topology,
        Positions::new(Quantity::new(points, ANGSTROM)).unwrap(),
    )
    .unwrap();
    structure.geometry_mut().set_cell(Some(cell()));
    structure
        .geometry_mut()
        .set_occupancies(Some(vec![
            Some(1.0),
            None,
            Some(0.5),
            None,
            None,
            None,
            Some(0.0),
        ]))
        .unwrap();
    structure
        .geometry_mut()
        .set_b_factors(Some(Quantity::new(
            vec![Some(20.0); 7],
            kekule::units::SQUARE_ANGSTROM,
        )))
        .unwrap();
    structure
        .geometry_mut()
        .properties_mut()
        .bonds_mut()
        .set_value(
            key("order_hint"),
            kekule::topology::TopologyBondIndex::new(0),
            Some(PropertyValue::Int(1)),
        )
        .unwrap();
    let decoded = round_trip(&structure).into_structure().unwrap();
    assert_same_structure(&decoded, &structure);
}

#[test]
fn cells_keep_their_origin_and_cells_at_the_coordinate_origin_their_bytes() {
    let at_origin = Structure::new(water_topology(), positions(0.25))
        .unwrap()
        .with_cell(cell());
    let bytes = native::write(&at_origin, NativeWriteOptions::default()).unwrap();
    for origin in [Point3::new(-1.5, 0.25, 3.0), Point3::new(0.0, 0.0, -1e-300)] {
        let placed = cell()
            .with_origin(Quantity::new(origin, NANOMETER))
            .unwrap();
        let moved = at_origin.clone().with_cell(placed);
        let decoded = round_trip(&moved).into_structure().unwrap();
        assert_same_structure(&decoded, &moved);
        assert_eq!(decoded.cell().unwrap().origin().into_value(), origin);
        let written = native::write(&moved, NativeWriteOptions::default()).unwrap();
        assert_eq!(written.len(), bytes.len() + 24, "{origin:?}");
    }
    // A cell placed at the coordinate origin writes no origin.
    let zero = cell()
        .with_origin(Quantity::new(Point3::origin(), NANOMETER))
        .unwrap();
    let written = native::write(
        &at_origin.clone().with_cell(zero),
        NativeWriteOptions::default(),
    )
    .unwrap();
    assert!(written == bytes);
}

#[test]
fn structures_keep_velocities_and_forces_only_when_they_have_them() {
    let bare = Structure::new(water_topology(), positions(0.25)).unwrap();
    let decoded = round_trip(&bare).into_structure().unwrap();
    assert_same_structure(&decoded, &bare);
    assert!(decoded.velocities().is_none() && decoded.forces().is_none());

    let mut moving = bare.clone();
    let mut geometry = moving.geometry_mut();
    geometry
        .set_velocities(Some(
            Velocities::from_vec(Quantity::new(
                vec![
                    Vector3::new(1.0, -0.0, 1e-300),
                    Vector3::new(-2.5, 0.5, 3.0),
                ],
                kekule::units::NANOMETER_PER_PICOSECOND,
            ))
            .unwrap(),
        ))
        .unwrap();
    geometry
        .set_forces(Some(
            Forces::from_vec(Quantity::new(
                vec![
                    Vector3::new(-1.0, 0.5, 0.0),
                    Vector3::new(f64::MIN_POSITIVE, 0.0, 7.0),
                ],
                kekule::units::KILOJOULE_PER_MOLE_PER_NANOMETER,
            ))
            .unwrap(),
        ))
        .unwrap();
    let decoded = round_trip(&moving).into_structure().unwrap();
    assert_same_structure(&decoded, &moving);
    // A decoded topology is a new layout, so compare the geometries alone.
    assert_eq!(*decoded, *moving);

    // Velocities without forces keep having no forces.
    moving.geometry_mut().take_forces();
    let decoded = round_trip(&moving).into_structure().unwrap();
    assert_same_structure(&decoded, &moving);
    assert!(decoded.velocities().is_some() && decoded.forces().is_none());
}

#[test]
fn perception_is_optional_on_both_sides() {
    let molecule = perceived("c1ccccc1");
    let without = native::write(
        &molecule,
        NativeWriteOptions::default().with_perception(false),
    )
    .unwrap();
    let decoded = native::read(without.as_slice(), NativeReadOptions::default())
        .unwrap()
        .into_molecule()
        .unwrap();
    assert_eq!(decoded, molecule);
    // Valence is stored either way; the other sections are not.
    let perception = decoded.perception();
    assert_eq!(perception.valence(), molecule.perception().valence());
    assert!(perception.rings().is_none() && perception.aromaticity().is_none());

    let with = native::write(&molecule, NativeWriteOptions::default()).unwrap();
    assert!(with.len() > without.len());
    let discarded = native::read(
        with.as_slice(),
        NativeReadOptions::default().with_perception(false),
    )
    .unwrap()
    .into_molecule()
    .unwrap();
    assert_eq!(discarded.perception(), &Default::default());
}

#[test]
fn objects_follow_each_other_in_one_stream() {
    let molecule = perceived("CCO");
    let topology = water_topology();
    let mut stream = Vec::new();
    native::write_to(&mut stream, &molecule, NativeWriteOptions::default()).unwrap();
    native::write_to(
        &mut stream,
        topology.as_ref(),
        NativeWriteOptions::default(),
    )
    .unwrap();
    let mut reader = stream.as_slice();
    let first = native::read(&mut reader, NativeReadOptions::default()).unwrap();
    let second = native::read(&mut reader, NativeReadOptions::default()).unwrap();
    assert!(reader.is_empty());
    assert_eq!(first.kind(), NativeKind::Molecule);
    let error = second.into_structure().unwrap_err();
    assert_eq!(
        error.format_detail::<kekule::native::NativeReadErrorKind>(),
        Some(&kekule::native::NativeReadErrorKind::Kind {
            expected: NativeKind::Structure,
            found: NativeKind::Topology,
        })
    );
}

#[test]
fn readers_reject_foreign_magic_and_newer_versions() {
    let bytes = native::write(&perceived("C"), NativeWriteOptions::default()).unwrap();
    let error = native::read(&b"not a native file"[..], NativeReadOptions::default()).unwrap_err();
    assert_eq!(error.format(), Format::Native);
    assert_eq!(error.kind(), DiagnosticKind::Syntax);
    assert_eq!(
        error.format_detail::<kekule::native::NativeReadErrorKind>(),
        Some(&kekule::native::NativeReadErrorKind::Magic)
    );

    let mut early = bytes.clone();
    early[0] = 0x89;
    let error = native::read(early.as_slice(), NativeReadOptions::default()).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Unsupported);
    assert_eq!(
        error.format_detail::<kekule::native::NativeReadErrorKind>(),
        Some(&kekule::native::NativeReadErrorKind::PreRelease)
    );

    assert_eq!((NATIVE_FORMAT_OLDEST, NATIVE_FORMAT_VERSION), (1, 1));
    let mut newer = bytes.clone();
    newer[8..12].copy_from_slice(&2u32.to_le_bytes());
    let error = native::read(newer.as_slice(), NativeReadOptions::default()).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Unsupported);
    assert_eq!(
        error.format_detail::<kekule::native::NativeReadErrorKind>(),
        Some(&kekule::native::NativeReadErrorKind::Version {
            found: 2,
            oldest: 1,
            newest: 1,
        })
    );
    assert_eq!(error.byte_offset(), Some(12));
    assert_eq!(
        error.to_string(),
        "Cannot parse the native input at byte 12. The input is in native format version 2, written by a newer Kekule. Update Kekule to read it."
    );

    let mut none = bytes;
    none[8..12].copy_from_slice(&0u32.to_le_bytes());
    let error = native::read(none.as_slice(), NativeReadOptions::default()).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::InvalidValue);
    assert_eq!(
        error.to_string(),
        "Cannot parse the native input at byte 12. The input states native format version 0, which is no version."
    );
}

#[test]
fn every_truncation_and_byte_corruption_fails_cleanly() {
    let mut molecule = perceived("C[C@H](N)c1ccccc1");
    molecule
        .properties_mut()
        .atoms_mut()
        .set_value(
            key("label"),
            AtomId::new(1),
            Some(PropertyValue::String("x".into())),
        )
        .unwrap();
    let topology = Topology::from_molecule(molecule).unwrap();
    let bytes = native::write(&topology, NativeWriteOptions::default()).unwrap();
    for len in 0..bytes.len() {
        let error = native::read(&bytes[..len], NativeReadOptions::default()).unwrap_err();
        assert_eq!(error.format(), Format::Native);
    }
    for index in 0..bytes.len() {
        for flip in [0x01, 0x80, 0xFF] {
            let mut corrupted = bytes.clone();
            corrupted[index] ^= flip;
            assert!(
                native::read(corrupted.as_slice(), NativeReadOptions::default()).is_err(),
                "corrupting byte {index} with {flip:#04x} went unnoticed"
            );
        }
    }
}

#[test]
fn limits_bound_declared_counts_before_allocation() {
    let topology = Topology::from_molecules(smiles::to_molecules("CCO.O.O").unwrap()).unwrap();
    let bytes = native::write(&topology, NativeWriteOptions::default()).unwrap();
    let cases = [
        (
            NativeReadOptions::default().with_max_atoms(4).unwrap(),
            Resource::Atoms,
        ),
        (
            NativeReadOptions::default().with_max_bonds(1).unwrap(),
            Resource::Bonds,
        ),
        (
            NativeReadOptions::default()
                .with_max_input_bytes(64)
                .unwrap(),
            Resource::InputBytes,
        ),
    ];
    for (options, resource) in cases {
        let error = native::read(bytes.as_slice(), options).unwrap_err();
        assert_eq!(error.kind(), DiagnosticKind::Limit);
        assert_eq!(
            error.limit_exceeded().map(|limit| limit.resource()),
            Some(resource)
        );
    }

    // A count far beyond the input, here the first molecule's atom count
    // after the header, the chunk tag, and the block length, is rejected
    // without reserving its storage.
    let mut huge = bytes;
    huge[21..25].copy_from_slice(&u32::MAX.to_le_bytes());
    let error = native::read(huge.as_slice(), NativeReadOptions::default()).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Limit);
    assert!(NativeReadOptions::default().with_max_items(0).is_err());
}

#[test]
fn stored_ids_resolve_against_the_decoded_owner() {
    let topology = rich_topology();
    let stored = topology
        .atom_ids()
        .iter()
        .map(|id| id.to_bits())
        .collect::<Vec<_>>();
    let decoded = round_trip(&topology).into_topology().unwrap();
    for (index, bits) in stored.into_iter().enumerate() {
        let id = InstanceAtomId::from_bits(bits);
        assert_eq!(
            decoded.atom_index(id).map(|index| index.index()),
            Some(index)
        );
    }
    let map = NonZeroU32::new(7);
    let molecule = round_trip(&perceived("[CH3:7]C")).into_molecule().unwrap();
    assert_eq!(molecule.atom(AtomId::new(0)).unwrap().atom_map(), map);
}

/// A solvated system of about one million atoms: one protein-sized molecule
/// and water, every atom placed in the hierarchy.
fn million_atom_structure() -> Structure {
    let water = smiles::to_molecules("[H]O[H]").unwrap().remove(0);
    let chain_smiles = "NCC(=O)".repeat(2000) + "O";
    let peptide = smiles::to_molecules(&chain_smiles).unwrap().remove(0);
    let mut builder = TopologyBuilder::new();
    let peptide_instance = builder.add_molecule(peptide).unwrap();
    let water_definition = builder.add_molecule_definition(water).unwrap();
    let peptide_atoms = builder.atom_count();
    let waters = (1_000_000 - peptide_atoms) / 3;
    builder.reserve_instances(waters).unwrap();
    let instances = (0..waters)
        .map(|_| builder.add_instance(water_definition).unwrap())
        .collect::<Vec<_>>();
    let hierarchy = builder.hierarchy_mut();
    let protein = hierarchy.add_chain("A", Some("A".into())).unwrap();
    let residue = hierarchy
        .add_residue(protein, "GLY", Some(1), Some("1".into()), None)
        .unwrap();
    for atom in 0..peptide_atoms {
        let id = InstanceAtomId::new(peptide_instance, AtomId::new(atom as u32));
        hierarchy
            .add_atom_site(residue, id, AtomSiteMetadata::default())
            .unwrap();
    }
    let solvent = hierarchy.add_chain("W", Some("W".into())).unwrap();
    for (number, instance) in instances.into_iter().enumerate() {
        let residue = hierarchy
            .add_residue(solvent, "HOH", None, Some(number.to_string()), None)
            .unwrap();
        for (atom, name) in ["H1", "O", "H2"].into_iter().enumerate() {
            hierarchy
                .add_atom_site(
                    residue,
                    InstanceAtomId::new(instance, AtomId::new(atom as u32)),
                    AtomSiteMetadata::default().with_label_atom_id(Some(name.into())),
                )
                .unwrap();
        }
    }
    let topology = builder.build().unwrap();
    let points = (0..topology.atom_count())
        .map(|index| {
            let index = index as f64;
            Point3::new(index * 0.001, (index * 0.37).sin(), (index * 0.11).cos())
        })
        .collect::<Vec<_>>();
    Structure::new(
        topology,
        Positions::new(Quantity::new(points, NANOMETER)).unwrap(),
    )
    .unwrap()
}

#[test]
#[ignore = "timing of a one-million-atom round trip; run in release with --ignored"]
fn million_atom_structure_round_trips_within_a_second() {
    let structure = million_atom_structure();
    assert!(structure.atom_count() >= 999_000);
    let start = std::time::Instant::now();
    let bytes = native::write(&structure, NativeWriteOptions::default()).unwrap();
    let encoded = start.elapsed();
    let decoded = native::read(bytes.as_slice(), NativeReadOptions::default())
        .unwrap()
        .into_structure()
        .unwrap();
    let total = start.elapsed();
    eprintln!(
        "{} atoms, {} bytes: encode {:?}, decode {:?}, round trip {:?}",
        structure.atom_count(),
        bytes.len(),
        encoded,
        total - encoded,
        total
    );
    assert_same_structure(&decoded, &structure);
    if !cfg!(debug_assertions) {
        assert!(
            total < std::time::Duration::from_secs(1),
            "round trip took {total:?}"
        );
    }
}

#[test]
fn empty_hierarchy_nodes_count_against_items_not_atoms() {
    let mut builder = TopologyBuilder::new();
    builder
        .add_molecule(smiles::to_molecules("[Na+]").unwrap().remove(0))
        .unwrap();
    let hierarchy = builder.hierarchy_mut();
    for label in ["A", "B", "C"] {
        let chain = hierarchy.add_chain(label, None).unwrap();
        hierarchy
            .add_residue(chain, "UNK", None, None, None)
            .unwrap();
    }
    let topology = builder.build().unwrap();
    let bytes = native::write(&topology, NativeWriteOptions::default()).unwrap();
    // One atom, three empty chains and residues: the atom limit does not
    // bound hierarchy nodes.
    let options = NativeReadOptions::default().with_max_atoms(1).unwrap();
    let decoded = native::read(bytes.as_slice(), options)
        .unwrap()
        .into_topology()
        .unwrap();
    assert_same_topology(&decoded, &topology);
    let options = NativeReadOptions::default().with_max_items(2).unwrap();
    let error = native::read(bytes.as_slice(), options).unwrap_err();
    assert_eq!(
        error.limit_exceeded().map(|limit| limit.resource()),
        Some(Resource::Residues)
    );
}

#[test]
fn an_empty_sourced_structure_set_reads_back_sourced() {
    let topology = kekule::smiles::to_topology("O").unwrap();
    let set = StructureSet::from_geometries(topology, Vec::new()).unwrap();
    let bytes = native::write(
        NativeSource::sourced_structure_set(&set, &[]),
        NativeWriteOptions::default(),
    )
    .unwrap();
    let decoded = native::read(bytes.as_slice(), NativeReadOptions::default()).unwrap();
    assert!(
        matches!(&decoded, NativeObject::SourcedStructureSet(sourced)
            if sourced.provenance().is_empty() && sourced.structure_set().is_empty()),
        "{decoded:?}"
    );
    let plain = native::write(&set, NativeWriteOptions::default()).unwrap();
    assert!(matches!(
        native::read(plain.as_slice(), NativeReadOptions::default()).unwrap(),
        NativeObject::StructureSet(_)
    ));
}
