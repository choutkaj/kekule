//! CIP descriptors of stereo read from Molfiles, checked against RDKit.

use kekule_chem::perception::Perception;
use kekule_chem::stereo::cip::{CipAssignment, CipAssignmentReport};
use kekule_core::stereo::{StereoDescriptor, StereoElementId};
use kekule_core::topology::Topology;
use kekule_io::molfile;
use std::sync::Arc;

fn perceive(molecule: &Topology) -> Result<Perception, Box<dyn std::error::Error>> {
    Ok(Perception::of(molecule)?)
}

fn read_molfile(input: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    let topology = molfile::read(input, &Default::default())?
        .structure
        .shared_topology();
    exactly_one(Arc::unwrap_or_clone(topology), "molfile")
}

/// `topology`, which must hold exactly one molecule.
fn exactly_one(topology: Topology, source: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    let count = topology.molecule_count();
    if count != 1 {
        return Err(format!("expected one molecule from {source}, found {count}").into());
    }
    Ok(topology)
}

fn implicit_h_wedge_geometry_molblock() -> &'static str {
    "\
implicit H geometry wedge
kekule

  4  3  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  4  0  0  0  0  0  0
    1.0000    0.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0000   -1.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
    0.0000   -1.0000    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  6  0  0  0
  1  3  1  0  0  0  0
  1  4  1  0  0  0  0
M  END
"
}

fn rdkit_rp6306_atrop_molblock() -> &'static str {
    include_str!(
        "../../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/RP-6306_atrop1.mol"
    )
}

fn rdkit_rp6306_atrop3_molblock() -> &'static str {
    include_str!(
        "../../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/RP-6306_atrop3.mol"
    )
}

fn rdkit_rp6306_atrop4_molblock() -> &'static str {
    include_str!(
        "../../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/RP-6306_atrop4.mol"
    )
}

fn rdkit_bms986142_atrop4_molblock() -> &'static str {
    include_str!(
        "../../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/BMS-986142_atrop4.mol"
    )
}

fn rdkit_bms986142_atrop5_molblock() -> &'static str {
    include_str!(
        "../../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/BMS-986142_atrop5.mol"
    )
}

fn rdkit_jdq443_atrop1_molblock() -> &'static str {
    include_str!(
        "../../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/JDQ443_atrop1.mol"
    )
}

fn rdkit_zm374979_atrop1_molblock() -> &'static str {
    include_str!(
        "../../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/ZM374979_atrop1.mol"
    )
}

fn rdkit_zm374979_atrop2_molblock() -> &'static str {
    include_str!(
        "../../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/ZM374979_atrop2.mol"
    )
}

fn rdkit_macrocycle8_ortho_wedge_molblock() -> &'static str {
    include_str!(
        "../../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/macrocycle-8-ortho-wedge.mol"
    )
}

fn rdkit_macrocycle8_ortho_hash_molblock() -> &'static str {
    include_str!(
        "../../../kekule/tests/fixtures/corpus/smoke/data/rdkit_atropisomers/macrocycle-8-ortho-hash.mol"
    )
}

fn assign_cip(mol: &Topology, perception: &mut Perception) -> CipAssignmentReport {
    kekule_chem::stereo::cip::assign_cip_descriptors(mol, perception, Default::default())
        .expect("CIP assignment should succeed")
}

fn assigned_descriptors(report: &CipAssignmentReport) -> Vec<StereoDescriptor> {
    report
        .assigned
        .iter()
        .map(|assignment| assignment.descriptor)
        .collect()
}

#[test]
fn cip_matches_rdkit_for_molfile_wedge_up_and_down() {
    for (stereo_code, expected) in [(1, StereoDescriptor::S), (6, StereoDescriptor::R)] {
        let input = format!(
            "wedge {stereo_code}
kekule

  5  4  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0000    0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    1.0000    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0
    0.0000   -1.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  {stereo_code}  0  0  0
  1  3  1  0  0  0  0
  1  4  1  0  0  0  0
  1  5  1  0  0  0  0
M  END
"
        );
        let molecule = read_molfile(&input).expect("wedge molfile parses");
        let mut perception = perceive(&molecule).expect("wedge molfile perceives");

        let report = assign_cip(&molecule, &mut perception);

        assert_eq!(
            report.assigned,
            vec![CipAssignment {
                element: StereoElementId::new(0),
                descriptor: expected,
            }]
        );
    }
}

#[test]
fn cip_matches_rdkit_for_molfile_implicit_h_wedge_geometry() {
    let molecule = read_molfile(implicit_h_wedge_geometry_molblock())
        .expect("implicit-H wedge molfile parses");
    let mut perception = perceive(&molecule).expect("implicit-H wedge molfile perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(
        report.assigned,
        vec![CipAssignment {
            element: StereoElementId::new(0),
            descriptor: StereoDescriptor::S,
        }]
    );
}

#[test]
fn cip_matches_rdkit_for_molfile_atropisomeric_axis() {
    let molecule =
        read_molfile(rdkit_rp6306_atrop_molblock()).expect("RDKit atropisomer fixture parses");
    let mut perception = perceive(&molecule).expect("atropisomer fixture perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(
        report.assigned,
        vec![CipAssignment {
            element: StereoElementId::new(0),
            descriptor: StereoDescriptor::P,
        }]
    );
    assert_eq!(
        perception
            .cip()
            .and_then(|cip| cip.cip_descriptor(StereoElementId::new(0))),
        Some(StereoDescriptor::P)
    );
}

#[test]
fn cip_matches_rdkit_for_alternate_molfile_atropisomeric_wedge() {
    let molecule = read_molfile(rdkit_rp6306_atrop3_molblock())
        .expect("RDKit alternate atropisomer fixture parses");
    let mut perception = perceive(&molecule).expect("atropisomer fixture perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(
        report.assigned,
        vec![CipAssignment {
            element: StereoElementId::new(0),
            descriptor: StereoDescriptor::P,
        }]
    );
}

#[test]
fn cip_axis_ranking_is_stable_across_all_carbon_aromatic_source_kekule_variants() {
    let molecule = read_molfile(rdkit_rp6306_atrop4_molblock())
        .expect("fully declared RDKit atropisomer fixture interprets");
    let mut perception = perceive(&molecule).expect("atropisomer fixture perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(assigned_descriptors(&report), vec![StereoDescriptor::P]);

    let molecule = read_molfile(rdkit_bms986142_atrop4_molblock())
        .expect("omitted tetrahedral hydrogen interprets");
    let mut perception = perceive(&molecule).expect("BMS atropisomer perceives");
    assert_eq!(
        assigned_descriptors(&assign_cip(&molecule, &mut perception)),
        vec![StereoDescriptor::S, StereoDescriptor::P]
    );
}

#[test]
fn cip_axis_ranking_preserves_heteromancude_source_kekule_guardrail() {
    let molecule = read_molfile(rdkit_jdq443_atrop1_molblock())
        .expect("RDKit JDQ443 atropisomer fixture parses");
    let mut perception = perceive(&molecule).expect("JDQ443 atropisomer fixture perceives");

    let report = assign_cip(&molecule, &mut perception);

    assert_eq!(
        report.assigned,
        vec![CipAssignment {
            element: StereoElementId::new(0),
            descriptor: StereoDescriptor::M,
        }]
    );
}

#[test]
fn molfile_interpretation_preserves_atrop_fixtures_with_omitted_hydrogens() {
    for (fixture, expected) in [
        (
            rdkit_bms986142_atrop5_molblock(),
            [StereoDescriptor::S, StereoDescriptor::P],
        ),
        (
            rdkit_zm374979_atrop1_molblock(),
            [StereoDescriptor::R, StereoDescriptor::M],
        ),
        (
            rdkit_zm374979_atrop2_molblock(),
            [StereoDescriptor::R, StereoDescriptor::M],
        ),
    ] {
        let molecule = read_molfile(fixture).expect("source hydrogen interprets");
        let mut perception = perceive(&molecule).expect("atropisomer perceives");
        assert_eq!(
            assigned_descriptors(&assign_cip(&molecule, &mut perception)),
            expected
        );
    }
}

#[test]
fn cip_matches_rdkit_for_ring_internal_molfile_atropisomeric_axis() {
    for (fixture, expected) in [
        (
            rdkit_macrocycle8_ortho_wedge_molblock(),
            StereoDescriptor::M,
        ),
        (rdkit_macrocycle8_ortho_hash_molblock(), StereoDescriptor::P),
    ] {
        let molecule = read_molfile(fixture).expect("RDKit macrocycle atropisomer fixture parses");
        let mut perception = perceive(&molecule).expect("macrocycle atropisomer fixture perceives");

        let report = assign_cip(&molecule, &mut perception);

        assert_eq!(report.assigned.len(), 1);
        assert_eq!(report.assigned[0].descriptor, expected);
    }
}
