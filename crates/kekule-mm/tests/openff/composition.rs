//! Composition, library-only charging, parameter sharing and nonbonded settings of
//! parameterized multi-molecule topologies.

use kekule::{
    smiles,
    topology::{Topology, TopologyBuilder},
    units::{ELEMENTARY_CHARGE, NANOMETER},
};
use kekule_mm::openff::{
    ChargeMethod, ElectrostaticsMethod, ForceField, LibraryCharges, OpenffErrorKind, VdwMethod,
};
use std::sync::Arc;

// Deliberately simple numerical parameters isolate assignment contracts.
const WATER: &str = r#"<SMIRNOFF version="0.3" aromaticity_model="OEAroModel_MDL">
<Bonds version="0.4"><Bond smirks="[#8:1]-[#1:2]" id="water-bond" length="0.1*nanometer" k="100*kilojoule_per_mole/nanometer**2"/></Bonds>
<Angles version="0.3"><Angle smirks="[#1:1]-[#8:2]-[#1:3]" id="water-angle" angle="90*degree" k="100*kilojoule_per_mole/radian**2"/></Angles>
<ProperTorsions version="0.4"/>
<Constraints version="0.3"><Constraint smirks="[#1:1]-[#8]-[#1:2]" id="water-hh" distance="0.15*nanometer"/></Constraints>
<vdW version="0.4"><Atom smirks="[*:1]" id="water-vdw" sigma="0.3*nanometer" epsilon="0.1*kilojoule_per_mole"/></vdW>
<Electrostatics version="0.4" scale14="0.8333333333"/>
<LibraryCharges version="0.3"><LibraryCharge smirks="[#8:1](-[#1:2])-[#1:3]" id="water-charge" charge1="-0.8*elementary_charge" charge2="0.4*elementary_charge" charge3="0.4*elementary_charge"/></LibraryCharges>
</SMIRNOFF>"#;

fn molecule(text: &str) -> kekule::molecule::Molecule {
    let mut m = smiles::to_molecules(text).unwrap().remove(0);
    m.perceive().unwrap();
    m.add_hydrogens(Default::default()).unwrap();
    m
}

#[test]
fn library_only_repeated_definitions_retain_exact_binding_and_nonbonded_constraint() {
    let ff = ForceField::from_offxml(WATER).unwrap();
    let m = molecule("O");
    let mut builder = TopologyBuilder::new();
    let definition = builder.add_molecule_definition(m.clone()).unwrap();
    builder.add_instance(definition).unwrap();
    builder.add_instance(definition).unwrap();
    let topology = Arc::new(builder.build().unwrap());
    let p = ff
        .parameterize(
            Arc::clone(&topology),
            kekule_mm::openff::ChargeMethod::LibraryOnly,
        )
        .unwrap();
    assert!(Arc::ptr_eq(&p.shared_topology(), &topology));
    assert_eq!(
        p.charges().value_in(ELEMENTARY_CHARGE).unwrap(),
        [-0.8, 0.4, 0.4, -0.8, 0.4, 0.4]
    );
    assert_eq!(p.constraints().len(), 2);
    assert_ne!(p.constraints()[0].atoms(), p.constraints()[1].atoms());
    for c in p.constraints() {
        assert_eq!(c.parameter().distance().value_in(NANOMETER).unwrap(), 0.15);
    }
    assert!(p.charge_origins().iter().all(|origin| origin
        .detail::<LibraryCharges>()
        .is_some_and(|library| library.parameter_ids() == ["water-charge"])));
}

#[test]
fn composition_is_ordered_and_keeps_rosemary_model_and_unrelated_parameters() {
    let mut ff = ForceField::rosemary().unwrap();
    let model = ff.charge_model().cloned();
    let organic = molecule("CC");
    let original = ff.label_molecule(&organic).unwrap();
    // Restrict the synthetic vdW rule to water so unrelated atoms are untouched.
    let xml = WATER.replace("[*:1]", "[$([#8X2H2]),$([#1]-[#8X2H2]):1]");
    let water = ForceField::from_offxml(&xml).unwrap();
    ff.append(&water).unwrap();
    assert_eq!(ff.charge_model(), model.as_ref());
    assert_eq!(
        ff.label_molecule(&organic).unwrap().bonds(),
        original.bonds()
    );
    assert_eq!(ff.label_molecule(&organic).unwrap().vdw(), original.vdw());
    let topology = Arc::new(Topology::from_molecule((molecule("O")).clone()).unwrap());
    let p = ff
        .parameterize(
            Arc::clone(&topology),
            kekule_mm::openff::ChargeMethod::LibraryOnly,
        )
        .unwrap();
    assert!(p
        .bonds()
        .iter()
        .all(|t| t.parameter().source().id() == "water-bond"));
    assert_eq!(p.charges().value()[0], -0.8);
    let newer = ForceField::from_offxml(
        &xml.replace("water-charge", "new-charge")
            .replace("-0.8*", "-0.6*")
            .replace("0.4*", "0.3*"),
    )
    .unwrap();
    ff.append(&newer).unwrap();
    assert_eq!(
        ff.parameterize(topology, kekule_mm::openff::ChargeMethod::LibraryOnly)
            .unwrap()
            .charges()
            .value()[0],
        -0.6
    );
    let mut reversed = water;
    reversed.append(&ForceField::rosemary().unwrap()).unwrap();
    assert_eq!(reversed.charge_model(), model.as_ref());
    assert!(reversed
        .label_molecule(&molecule("O"))
        .unwrap()
        .bonds()
        .values()
        .all(|p| p.id() != "water-bond"));
}

/// Rules for every bond to hydrogen, but few others.
const PARTIAL: &str = r##"<SMIRNOFF version="0.3" aromaticity_model="OEAroModel_MDL">
<Bonds version="0.4"><Bond smirks="[*:1]-[#1:2]" id="any-h" length="0.1*nanometer" k="100*kilojoule_per_mole/nanometer**2"/></Bonds>
<Angles version="0.3"><Angle smirks="[#1:1]-[*:2]-[#1:3]" id="h-h" angle="90*degree" k="100*kilojoule_per_mole/radian**2"/></Angles>
<ProperTorsions version="0.4"><Proper smirks="[#1:1]-[#6:2]-[#8:3]-[#1:4]" id="hcoh" periodicity1="3" phase1="0*degree" k1="6*kilojoule_per_mole"/></ProperTorsions>
<Constraints version="0.3"><Constraint smirks="[*:1]-[*:2]" id="every-bond"/></Constraints>
<vdW version="0.4"><Atom smirks="[*:1]" id="v" sigma="0.3*nanometer" epsilon="0.1*kilojoule_per_mole"/></vdW>
<Electrostatics version="0.4"/>
<LibraryCharges version="0.3"><LibraryCharge smirks="[*:1]" id="q" charge1="0*elementary_charge"/></LibraryCharges>
</SMIRNOFF>"##;

#[test]
fn partial_parameterization_leaves_out_and_lists_what_has_no_rule() {
    let ff = ForceField::from_offxml(PARTIAL).unwrap();
    // H0 C1 H2 F3 O4 H5 has torsions H-C-O-H with a rule and F-C-O-H without.
    let alcohol = "[H]C([H])(F)O[H]";
    let topology = smiles::to_topology(&format!("[H]O[H].{alcohol}.{alcohol}")).unwrap();
    let complete = ff.parameterize(topology.clone(), ChargeMethod::LibraryOnly);
    assert_eq!(
        complete.unwrap_err().kind(),
        OpenffErrorKind::Unparameterized
    );
    let (p, unassigned) = ff
        .parameterize_partially(topology, ChargeMethod::LibraryOnly)
        .unwrap();
    let dense = |atoms: &[_]| -> Vec<usize> {
        let index = |&atom| p.topology().atom_index(atom).unwrap().index();
        atoms.iter().map(index).collect()
    };
    let bonds: Vec<_> = unassigned.bonds().iter().map(|a| dense(a)).collect();
    // Both alcohols lack C-F and C-O, after the three atoms of water.
    assert_eq!(bonds, [[4, 6], [4, 7], [10, 12], [10, 13]]);
    assert_eq!((p.bonds().len(), p.angles().len()), (2 + 2 * 3, 1 + 2));
    assert_eq!(unassigned.angles().len(), 2 * 6);
    let torsions = unassigned.proper_torsions().iter();
    let torsions: Vec<_> = torsions.map(|a| dense(a)).collect();
    assert_eq!(torsions, [[6, 4, 7, 8], [12, 10, 13, 14]]);
    // The missing torsion still counts towards the automatic divisor.
    assert_eq!(p.proper_torsions().len(), 4);
    for torsion in p.proper_torsions() {
        assert_eq!(torsion.parameter().terms()[0].idivf(), 3.0);
    }
    // A constraint without a distance needs its bond's length.
    assert_eq!(p.constraints().len(), p.bonds().len());
    assert_eq!((p.vdw().len(), p.charges().value().len()), (15, 15));

    // Water alone has every rule, and the same result either way.
    let water = smiles::to_topology("[H]O[H]").unwrap();
    let (partial, unassigned) = ff
        .parameterize_partially(water.clone(), ChargeMethod::LibraryOnly)
        .unwrap();
    assert!(unassigned.is_empty());
    let whole = ff.parameterize(water, ChargeMethod::LibraryOnly).unwrap();
    assert_eq!(partial.bonds().len(), whole.bonds().len());

    // Every atom needs a vdW parameter.
    let no_fluorine = PARTIAL.replace("Atom smirks=\"[*:1]\"", "Atom smirks=\"[!#9:1]\"");
    let error = ForceField::from_offxml(&no_fluorine)
        .unwrap()
        .parameterize_partially(p.shared_topology(), ChargeMethod::LibraryOnly)
        .unwrap_err();
    assert_eq!(error.kind(), OpenffErrorKind::Unparameterized);
    assert_eq!(error.detail(), "The atom of atom 3 has no vdW parameter.");
}

#[test]
fn failed_composition_is_atomic_for_settings_and_model_conflicts() {
    let mut ff = ForceField::rosemary().unwrap();
    let original = ff.label_molecule(&molecule("O")).unwrap();
    let incompatible = ForceField::from_offxml(
        &WATER.replace("<vdW version", "<vdW cutoff=\"1.2*nanometer\" version"),
    )
    .unwrap();
    let error = ff.append(&incompatible).unwrap_err();
    assert_eq!(
        error.kind(),
        kekule_mm::openff::OpenffErrorKind::Composition
    );
    assert!(error.to_string().contains("nonbonded settings"));
    let rosemary = include_str!("../../data/rosemary.offxml");
    let incompatible =
        ForceField::from_offxml(&rosemary.replace("openff-gnn-am1bcc-1.0.0.pt", "different.pt"))
            .unwrap();
    let error = ff.append(&incompatible).unwrap_err();
    assert_eq!(
        error.kind(),
        kekule_mm::openff::OpenffErrorKind::Composition
    );
    assert!(error.to_string().contains("NAGL models"));
    assert_eq!(
        ff.label_molecule(&molecule("O")).unwrap().bonds(),
        original.bonds()
    );
    assert_eq!(
        ff.charge_model().unwrap().model_file(),
        "openff-gnn-am1bcc-1.0.0.pt"
    );
}

#[test]
fn composition_accepts_length_unit_roundoff_but_rejects_changed_scales() {
    let mut ff = ForceField::rosemary().unwrap();
    let xml = WATER
        .replace(
            "<vdW version",
            "<vdW cutoff=\"0.9*nanometer\" switch_width=\"0.1*nanometer\" version",
        )
        .replace(
            "<Electrostatics version",
            "<Electrostatics cutoff=\"0.9*nanometer\" version",
        );
    let settings = ff.nonbonded_settings().clone();
    ff.append(&ForceField::from_offxml(&xml).unwrap()).unwrap();
    assert_eq!(ff.nonbonded_settings(), &settings);
    assert!(ff
        .append(
            &ForceField::from_offxml(&xml.replace("0.8333333333", "0.8333333333333334")).unwrap()
        )
        .is_err());
}

#[test]
fn incomplete_or_nonconserving_charges_and_implicit_nonbonded_distances_fail() {
    let topology = Arc::new(Topology::from_molecule((molecule("O")).clone()).unwrap());
    for xml in [
        WATER.replace(
            "charge1=\"-0.8*elementary_charge\"",
            "charge1=\"-0.7*elementary_charge\"",
        ),
        WATER.replace("[#8:1](-[#1:2])-[#1:3]", "[#6:1](-[#1:2])-[#1:3]"),
        WATER.replace(" distance=\"0.15*nanometer\"", ""),
    ] {
        let ff = ForceField::from_offxml(&xml).unwrap();
        assert!(ff
            .parameterize(
                Arc::clone(&topology),
                kekule_mm::openff::ChargeMethod::LibraryOnly
            )
            .is_err());
    }
    let ff = ForceField::rosemary().unwrap();
    let organic = Arc::new(Topology::from_molecule(molecule("CC")).unwrap());
    let error = ff
        .parameterize(organic, kekule_mm::openff::ChargeMethod::LibraryOnly)
        .unwrap_err();
    assert_eq!(error.kind(), kekule_mm::openff::OpenffErrorKind::Charges);
    // System failures name the molecule definition that failed.
    assert_eq!(error.definition().map(|d| d.index()), Some(0));
    assert_eq!(
        error.to_string(),
        "Cannot parameterize molecule definition 0. \
         The library charges do not cover every atom of the molecule."
    );
}

fn two_waters() -> Arc<Topology> {
    let m = molecule("O");
    let mut builder = TopologyBuilder::new();
    let definition = builder.add_molecule_definition(m.clone()).unwrap();
    builder.add_instance(definition).unwrap();
    builder.add_instance(definition).unwrap();
    Arc::new(builder.build().unwrap())
}

#[test]
fn interactions_from_one_rule_share_one_parameter_allocation() {
    let p = ForceField::from_offxml(WATER)
        .unwrap()
        .parameterize(two_waters(), kekule_mm::openff::ChargeMethod::LibraryOnly)
        .unwrap();
    let first = &p.bonds()[0];
    assert!(p
        .bonds()
        .iter()
        .all(|b| Arc::ptr_eq(b.parameter(), first.parameter())));
    assert!(p
        .bonds()
        .iter()
        .any(|b| b.atoms()[0].instance() != first.atoms()[0].instance()));
    assert!(p
        .angles()
        .iter()
        .all(|a| Arc::ptr_eq(a.parameter(), p.angles()[0].parameter())));
    assert!(p
        .constraints()
        .iter()
        .all(|c| Arc::ptr_eq(c.parameter(), p.constraints()[0].parameter())));
    assert!(p.vdw().iter().all(|v| Arc::ptr_eq(v, &p.vdw()[0])));
}

#[test]
fn nonbonded_methods_are_typed_and_keep_smirnoff_spelling() {
    let settings = |xml: &str| {
        ForceField::from_offxml(xml)
            .unwrap()
            .parameterize(two_waters(), kekule_mm::openff::ChargeMethod::LibraryOnly)
            .unwrap()
            .nonbonded_settings()
            .clone()
    };
    let defaults = settings(WATER);
    assert_eq!(defaults.vdw_periodic_method(), VdwMethod::Cutoff);
    assert_eq!(defaults.vdw_nonperiodic_method(), VdwMethod::NoCutoff);
    assert_eq!(
        defaults.electrostatics_periodic_method(),
        ElectrostaticsMethod::Ewald3DConductingBoundary
    );
    assert_eq!(
        defaults.electrostatics_nonperiodic_method(),
        ElectrostaticsMethod::Coulomb
    );
    assert_eq!(VdwMethod::NoCutoff.smirnoff_name(), "no-cutoff");
    assert_eq!(
        ElectrostaticsMethod::Ewald3DConductingBoundary.smirnoff_name(),
        "Ewald3D-ConductingBoundary"
    );
    let changed = settings(
        &WATER
            .replace(
                r#"<vdW version="0.4">"#,
                r#"<vdW version="0.4" periodic_method="no-cutoff" nonperiodic_method="cutoff">"#,
            )
            .replace(
                r#"<Electrostatics version="0.4""#,
                r#"<Electrostatics version="0.4" periodic_potential="Coulomb""#,
            ),
    );
    assert_eq!(changed.vdw_periodic_method(), VdwMethod::NoCutoff);
    assert_eq!(changed.vdw_nonperiodic_method(), VdwMethod::Cutoff);
    assert_eq!(
        changed.electrostatics_periodic_method(),
        ElectrostaticsMethod::Coulomb
    );
    let pme = settings(&WATER.replace(
        r#"<Electrostatics version="0.4""#,
        r#"<Electrostatics version="0.4" periodic_potential="PME""#,
    ));
    assert_eq!(
        pme.electrostatics_periodic_method(),
        ElectrostaticsMethod::Ewald3DConductingBoundary
    );
}

/// Zero charges for every atom, counting the definitions it charges.
#[derive(Default)]
struct Zeros(std::sync::atomic::AtomicUsize);

impl kekule::charges::ChargeModel for Zeros {
    fn name(&self) -> kekule::charges::ChargeModelName {
        kekule::charges::ChargeModelName::from_static("test.zeros")
    }

    fn compute(
        &self,
        system: kekule::charges::ChargeSystem<'_>,
    ) -> Result<kekule::charges::ComputedCharges, kekule::charges::ChargeError> {
        use kekule::charges::{ChargeOrigin, ComputedCharges, DefinitionCharges};
        ComputedCharges::per_definition(system.topology(), |definition| {
            self.0.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            let atoms = definition.molecule().atom_count();
            Ok::<_, std::convert::Infallible>(DefinitionCharges::new(
                kekule::units::Quantity::new(vec![0.0; atoms], ELEMENTARY_CHARGE),
                ChargeOrigin::new(self.name()),
            ))
        })
    }
}

#[test]
fn fourteen_scaling_uses_shortest_bond_distance() {
    let molecule = molecule("CCCC");
    let carbons = molecule
        .atoms()
        .filter(|(_, a)| a.element().atomic_number() == 6)
        .map(|(a, _)| a)
        .collect::<Vec<_>>();
    let ff = ForceField::rosemary().unwrap();
    let p = ff
        .parameterize_molecule(molecule, &Zeros::default())
        .unwrap();
    let pair = p
        .pair_exceptions()
        .iter()
        .find(|p| p.atoms().map(|a| a.atom()) == [carbons[0], carbons[3]])
        .unwrap();
    assert_eq!(pair.vdw_scale(), 0.5);
    assert_eq!(pair.electrostatics_scale(), 0.8333333333);
}

#[test]
fn reused_definitions_snapshot_trefoils_constraints_and_exceptions() {
    let molecule = smiles::to_molecules("[H]C([H])=O").unwrap().remove(0);
    let mut builder = TopologyBuilder::new();
    let definition = builder.add_molecule_definition(molecule).unwrap();
    builder.add_instance(definition).unwrap();
    builder.add_instance(definition).unwrap();
    let topology = Arc::new(builder.build().unwrap());
    let ff = ForceField::rosemary().unwrap();
    let zeros = Zeros::default();
    let p = ff.parameterize(Arc::clone(&topology), &zeros).unwrap();
    assert_eq!(zeros.0.into_inner(), 1);
    assert!(Arc::ptr_eq(&p.shared_topology(), &topology));
    assert_eq!(p.charges().value(), &[0.0; 8]);
    assert_eq!(p.charge_origins().len(), 2);
    assert!(p
        .charge_origins()
        .iter()
        .all(|origin| origin.model().as_str() == "test.zeros"));
    assert_eq!(p.bonds().len(), 6);
    assert_eq!(p.angles().len(), 6);
    assert_eq!(p.improper_torsions().len(), 6);
    for t in p.improper_torsions() {
        let center = topology.atom(t.atoms()[0]).unwrap();
        assert_eq!(center.element().atomic_number(), 6);
        assert!(t.parameter().terms().iter().all(|term| term.idivf() == 3.0));
    }
    assert_eq!(p.constraints().len(), 4);
    for c in p.constraints() {
        let b = p.bonds().iter().find(|b| b.atoms() == c.atoms()).unwrap();
        assert_eq!(c.parameter().distance(), b.parameter().length());
    }
    // All six pairs within each four-atom star are at distance one or two;
    // instance boundaries must never introduce exceptions.
    assert_eq!(p.pair_exceptions().len(), 12);
    assert!(p
        .pair_exceptions()
        .iter()
        .all(|e| e.vdw_scale() == 0.0 && e.electrostatics_scale() == 0.0));
}

#[test]
fn supplied_charges_replace_library_charges_for_every_atom() {
    use kekule::charges::{ChargeModelName, ChargeOrigin, PartialCharges};

    let ff = ForceField::from_offxml(WATER).unwrap();
    let topology = smiles::to_topology("[H]O[H].[H]O[H]").unwrap();
    let origin = ChargeOrigin::new(ChargeModelName::from_static("test.supplied"));
    let values = vec![0.3, -0.6, 0.3, 0.35, -0.7, 0.35];
    let charges = PartialCharges::from_values(
        Arc::clone(&topology),
        kekule::units::Quantity::new(values.clone(), ELEMENTARY_CHARGE),
        origin,
    )
    .unwrap();
    let p = ff
        .parameterize(Arc::clone(&topology), ChargeMethod::Supplied(&charges))
        .unwrap();
    assert_eq!(p.charges().value(), &values);
    assert!(p
        .charge_origins()
        .iter()
        .all(|origin| origin.model().as_str() == "test.supplied"));
    // Charges of another topology are refused.
    let other = smiles::to_topology("[H]O[H]").unwrap();
    let error = ff
        .parameterize(other, ChargeMethod::Supplied(&charges))
        .unwrap_err();
    assert_eq!(error.kind(), OpenffErrorKind::Charges);
    assert_eq!(
        error.to_string(),
        "The supplied charges are for another topology."
    );
}
