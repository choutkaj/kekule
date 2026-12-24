//! The partial-charge contract: what every model's charges must satisfy,
//! checked with models that break one rule each.

use std::error::Error;
use std::fmt;
use std::sync::Arc;

use kekule::charges::{
    self, ChargeDetail, ChargeError, ChargeModel, ChargeModelName, ChargeOrigin, ChargeSystem,
    ComputedCharges, DefinitionCharges, FormalCharges, Gasteiger, GasteigerOptions, PartialCharges,
    CHARGE_SUM_TOLERANCE,
};
use kekule::diagnostics::{Countable, LengthMismatch};
use kekule::molecule::AtomId;
use kekule::smiles;
use kekule::structure::{Positions, Structure};
use kekule::topology::{
    InstanceAtomId, MoleculeInstanceId, Topology, TopologyAtomIndex, TopologyBuilder,
};
use kekule::units::{Quantity, ELEMENTARY_CHARGE, NANOMETER};

const TEST: ChargeModelName = ChargeModelName::from_static("test.model");

/// Returns fixed charges and one detail-free origin per instance.
struct Fixed {
    charges: Quantity<Vec<f64>>,
    origins: Option<usize>,
}

impl Fixed {
    fn new(values: Vec<f64>) -> Self {
        Self {
            charges: Quantity::new(values, ELEMENTARY_CHARGE),
            origins: None,
        }
    }
}

impl ChargeModel for Fixed {
    fn name(&self) -> ChargeModelName {
        TEST
    }

    fn compute(&self, system: ChargeSystem<'_>) -> Result<ComputedCharges, ChargeError> {
        let origins = self
            .origins
            .unwrap_or_else(|| system.topology().instance_count());
        Ok(ComputedCharges::new(
            self.charges.clone(),
            vec![ChargeOrigin::new(TEST); origins],
        ))
    }
}

fn water_and_ammonium() -> Arc<Topology> {
    // Dense order H O H, then H N H H H.
    smiles::to_topology("[H]O[H].[H][N+]([H])([H])[H]").unwrap()
}

#[test]
fn checked_charges_keep_the_topology_and_dense_order() {
    let topology = water_and_ammonium();
    let values = vec![0.4, -0.8, 0.4, 0.3, -0.2, 0.3, 0.3, 0.3];
    let charges = charges::assign(&Fixed::new(values.clone()), Arc::clone(&topology)).unwrap();
    assert!(Arc::ptr_eq(&charges.shared_topology(), &topology));
    assert!(charges.topology().same_layout(&topology));
    assert_eq!(*charges.charges().value(), values.as_slice());
    assert_eq!(charges.to_quantity().into_value(), values);
    let nitrogen = InstanceAtomId::new(MoleculeInstanceId::new(1), AtomId::new(1));
    assert_eq!(charges.atom(nitrogen).unwrap().into_value(), -0.2);
    assert_eq!(
        charges
            .atom_at(TopologyAtomIndex::new(0))
            .unwrap()
            .into_value(),
        0.4
    );
    assert!(charges.atom_at(TopologyAtomIndex::new(8)).is_none());
    assert_eq!(charges.origins().len(), 2);
    assert_eq!(charges.origins()[1].model(), &TEST);
}

#[test]
fn charges_need_one_finite_value_per_atom_in_a_unit_of_charge() {
    let topology = water_and_ammonium();
    let error = charges::assign(&Fixed::new(vec![0.0; 7]), Arc::clone(&topology)).unwrap_err();
    assert!(matches!(
        error,
        ChargeError::Count(mismatch) if mismatch == LengthMismatch::new(Countable::PartialCharge, 8, 7)
    ));
    assert_eq!(
        error.to_string(),
        "There are 7 partial charges instead of 8."
    );

    let mut values = vec![0.0; 8];
    values[4] = f64::NAN;
    let error = charges::assign(&Fixed::new(values), Arc::clone(&topology)).unwrap_err();
    assert!(matches!(error, ChargeError::NonFinite(index) if index.index() == 4));
    assert_eq!(
        error.to_string(),
        "The charge of atom index 4 is not finite."
    );

    let mut model = Fixed::new(vec![0.0; 8]);
    model.charges = Quantity::new(vec![0.0; 8], NANOMETER);
    let error = charges::assign(&model, Arc::clone(&topology)).unwrap_err();
    assert!(matches!(error, ChargeError::Unit(_)), "{error}");

    let mut model = Fixed::new(vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0]);
    model.origins = Some(1);
    let error = charges::assign(&model, topology).unwrap_err();
    assert_eq!(error.to_string(), "There is 1 charge origin instead of 2.");
}

#[test]
fn each_instance_sums_to_its_formal_charge_and_is_never_rescaled() {
    let topology = water_and_ammonium();
    // Water sums to zero; ammonium to 1 + 5e-7, within the tolerance.
    let close = vec![0.4, -0.8, 0.4, 0.3, -0.2, 0.3, 0.3, 0.3 + 5e-7];
    let charges = charges::assign(&Fixed::new(close.clone()), Arc::clone(&topology)).unwrap();
    assert_eq!(*charges.charges().value(), close.as_slice());
    assert_eq!(CHARGE_SUM_TOLERANCE.into_value(), 1e-6);

    // Charges whose total is right but whose instances are not.
    let shifted = vec![0.5, -0.8, 0.4, 0.3, -0.3, 0.3, 0.3, 0.3];
    let error = charges::assign(&Fixed::new(shifted), topology).unwrap_err();
    let ChargeError::Sum {
        instance,
        sum,
        formal,
    } = &error
    else {
        panic!("{error}");
    };
    assert_eq!(instance.index(), 0);
    assert!((sum.into_value() - 0.1).abs() < 1e-12);
    assert_eq!(*formal, 0);
    assert_eq!(
        error.to_string(),
        "The charges of instance 0 sum to 0.100000 e, not to its formal charge 0 e."
    );
}

#[test]
fn from_values_gives_every_instance_one_origin() {
    let topology = water_and_ammonium();
    let values = Quantity::new(
        vec![0.4, -0.8, 0.4, 0.3, -0.2, 0.3, 0.3, 0.3],
        ELEMENTARY_CHARGE,
    );
    let charges = PartialCharges::from_values(topology, values, ChargeOrigin::new(TEST)).unwrap();
    assert_eq!(charges.origins().len(), 2);
    assert!(charges
        .origins()
        .iter()
        .all(|origin| origin.model() == &TEST));

    let error = PartialCharges::from_values(
        water_and_ammonium(),
        Quantity::new(vec![0.0; 8], ELEMENTARY_CHARGE),
        ChargeOrigin::new(TEST),
    )
    .unwrap_err();
    assert!(matches!(error, ChargeError::Sum { instance, .. } if instance.index() == 1));
}

#[test]
fn an_origin_tells_apart_models_that_share_a_name() {
    let origin = ChargeOrigin::new(TEST);
    assert_eq!(origin.model_id(), None);
    let origin = origin.with_model_id("model-1").with_detail(Lookup("table"));
    assert_eq!(origin.model(), &TEST);
    assert_eq!(origin.model_id(), Some("model-1"));
    assert_eq!(origin.detail::<Lookup>(), Some(&Lookup("table")));
    let other = origin.clone().with_model_id("model-2".to_owned());
    assert_eq!(other.model_id(), Some("model-2"));
    assert_eq!(origin.model_id(), Some("model-1"));
}

#[test]
fn from_instances_keeps_each_instance_origin_and_checks_as_assign_does() {
    let other = ChargeModelName::from_static("test.other");
    let origins = || vec![ChargeOrigin::new(TEST), ChargeOrigin::new(other.clone())];
    let values = vec![0.4, -0.8, 0.4, 0.3, -0.2, 0.3, 0.3, 0.3];
    let charges = PartialCharges::from_instances(
        water_and_ammonium(),
        Quantity::new(values.clone(), ELEMENTARY_CHARGE),
        origins(),
    )
    .unwrap();
    assert_eq!(*charges.charges().value(), values.as_slice());
    assert_eq!(charges.origins()[0].model(), &TEST);
    assert_eq!(charges.origins()[1].model(), &other);

    // Every rejection is the one `assign` gives for the same values.
    let cases = [
        (values[..7].to_vec(), origins()),
        (
            {
                let mut v = values.clone();
                v[4] = f64::INFINITY;
                v
            },
            origins(),
        ),
        (vec![0.0; 8], origins()),
        (values.clone(), vec![ChargeOrigin::new(TEST)]),
    ];
    for (values, origins) in cases {
        let model = Fixed {
            charges: Quantity::new(values.clone(), ELEMENTARY_CHARGE),
            origins: Some(origins.len()),
        };
        let direct = PartialCharges::from_instances(
            water_and_ammonium(),
            Quantity::new(values, ELEMENTARY_CHARGE),
            origins,
        )
        .unwrap_err();
        let assigned = charges::assign(&model, water_and_ammonium()).unwrap_err();
        assert_eq!(direct.to_string(), assigned.to_string());
    }
}

/// Fails for the whole system, naming no definition.
struct Diverges;

impl ChargeModel for Diverges {
    fn name(&self) -> ChargeModelName {
        TEST
    }

    fn compute(&self, _system: ChargeSystem<'_>) -> Result<ComputedCharges, ChargeError> {
        Err(ChargeError::model(Refused))
    }
}

#[test]
fn a_model_failure_without_a_definition_keeps_its_source() {
    let error = charges::assign(&Diverges, water_and_ammonium()).unwrap_err();
    assert!(matches!(
        error,
        ChargeError::Model {
            definition: None,
            ..
        }
    ));
    assert_eq!(error.to_string(), "Cannot assign the charges.");
    assert!(error.source().unwrap().downcast_ref::<Refused>().is_some());
}

/// Reads coordinates: each atom's charge is its x coordinate in nm.
struct FromPositions;

impl ChargeModel for FromPositions {
    fn name(&self) -> ChargeModelName {
        ChargeModelName::from_static("test.positions")
    }

    fn requires_geometry(&self) -> bool {
        true
    }

    fn compute(&self, system: ChargeSystem<'_>) -> Result<ComputedCharges, ChargeError> {
        let structure = system.structure().expect("assigned for a structure");
        assert!(structure.topology().same_layout(system.topology()));
        let charges = (0..structure.atom_count())
            .map(|index| {
                let point = structure.positions().get(index).unwrap();
                point.value_in(NANOMETER).unwrap().x
            })
            .collect();
        Ok(ComputedCharges::new(
            Quantity::new(charges, ELEMENTARY_CHARGE),
            vec![ChargeOrigin::new(self.name()); system.topology().instance_count()],
        ))
    }
}

#[test]
fn a_model_that_reads_coordinates_needs_a_structure() {
    let topology = smiles::to_topology("[H][H]").unwrap();
    let error = charges::assign(&FromPositions, topology.clone()).unwrap_err();
    assert!(
        matches!(&error, ChargeError::GeometryRequired(name) if name.as_str() == "test.positions")
    );
    assert_eq!(
        error.to_string(),
        "The charge model \"test.positions\" needs coordinates."
    );

    let points = vec![
        kekule::math::Point3::new(0.25, 0.0, 0.0),
        kekule::math::Point3::new(-0.25, 0.0, 0.0),
    ];
    let structure = Structure::new(
        topology,
        Positions::new(Quantity::new(points, NANOMETER)).unwrap(),
    )
    .unwrap();
    let charges =
        charges::assign_for_structure(&FromPositions, structure.as_structure_view()).unwrap();
    assert_eq!(charges.charges().value(), &[0.25, -0.25]);
    assert!(charges.topology().same_layout(structure.topology()));
}

/// A detail a model records with each origin.
#[derive(Debug, PartialEq)]
struct Lookup(&'static str);

impl ChargeDetail for Lookup {}

#[derive(Debug)]
struct Refused;

impl fmt::Display for Refused {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("The test model refuses oxygen.")
    }
}

impl Error for Refused {}

/// Charges each definition on its own, counting its calls.
struct PerDefinition {
    calls: std::cell::Cell<usize>,
}

impl ChargeModel for PerDefinition {
    fn name(&self) -> ChargeModelName {
        TEST
    }

    fn compute(&self, system: ChargeSystem<'_>) -> Result<ComputedCharges, ChargeError> {
        ComputedCharges::per_definition(system.topology(), |definition| {
            self.calls.set(self.calls.get() + 1);
            let molecule = definition.molecule();
            if molecule
                .atoms()
                .any(|(_, atom)| atom.element().symbol() == "O")
            {
                return Err(Refused);
            }
            // Each atom's charge is its formal charge plus its ID / 1000,
            // corrected so the definition is neutral.
            let n = molecule.atom_count() as f64;
            let mean = (0..molecule.atom_count()).map(|i| i as f64).sum::<f64>() / n / 1000.0;
            let charges = molecule
                .atoms()
                .map(|(id, atom)| {
                    f64::from(atom.formal_charge()) + id.index() as f64 / 1000.0 - mean
                })
                .collect();
            Ok(DefinitionCharges::new(
                Quantity::new(charges, ELEMENTARY_CHARGE),
                ChargeOrigin::new(TEST).with_detail(Lookup("table")),
            ))
        })
    }
}

#[test]
fn per_definition_charges_expand_to_interleaved_instances() {
    // Two instances of methane and one of ammonia, with the instances'
    // atoms interleaved in dense order.
    let mut builder = TopologyBuilder::new();
    let methane = smiles::to_molecules("[H]C([H])([H])[H]").unwrap().remove(0);
    let ammonia = smiles::to_molecules("[H]N([H])[H]").unwrap().remove(0);
    let methane = builder.add_molecule_definition(methane).unwrap();
    let ammonia = builder.add_molecule_definition(ammonia).unwrap();
    let first = builder.add_instance(methane).unwrap();
    let nitrogen = builder.add_instance(ammonia).unwrap();
    let second = builder.add_instance(methane).unwrap();
    let mut order = Vec::new();
    for atom in 0..5 {
        for instance in [first, second] {
            order.push(InstanceAtomId::new(instance, AtomId::new(atom)));
        }
        if atom < 4 {
            order.push(InstanceAtomId::new(nitrogen, AtomId::new(atom)));
        }
    }
    builder.set_atom_order(order.clone()).unwrap();
    let topology = Arc::new(builder.build().unwrap());
    assert_eq!(topology.atom_ids(), order.as_slice());

    let model = PerDefinition {
        calls: std::cell::Cell::new(0),
    };
    let charges = charges::assign(&model, Arc::clone(&topology)).unwrap();
    assert_eq!(model.calls.get(), 2);
    for (index, atom) in topology.atom_ids().iter().enumerate() {
        let size = topology
            .instance(atom.instance())
            .unwrap()
            .molecule()
            .atom_count();
        let mean = (0..size).map(|i| i as f64).sum::<f64>() / size as f64 / 1000.0;
        let expected = atom.atom().index() as f64 / 1000.0 - mean;
        assert_eq!(charges.charges().value()[index], expected, "{atom}");
        assert_eq!(charges.atom(*atom).unwrap().into_value(), expected);
    }
    assert_eq!(charges.origins().len(), 3);
    for origin in charges.origins() {
        assert_eq!(origin.detail::<Lookup>(), Some(&Lookup("table")));
        assert_eq!(origin.detail::<GasteigerOptions>(), None);
    }
}

#[test]
fn a_definition_the_model_refuses_is_named() {
    let model = PerDefinition {
        calls: std::cell::Cell::new(0),
    };
    let topology = smiles::to_topology("[H]C([H])([H])[H].[H]O[H]").unwrap();
    let error = charges::assign(&model, topology).unwrap_err();
    assert!(matches!(
        &error,
        ChargeError::Model { definition: Some(definition), .. } if definition.index() == 1
    ));
    assert!(error.source().unwrap().downcast_ref::<Refused>().is_some());
    assert_eq!(
        kekule::diagnostics::ErrorChain::new(&error).to_string(),
        "Cannot assign charges to definition 1. The test model refuses oxygen."
    );
}

/// Returns three charges for every definition.
struct Short;

impl ChargeModel for Short {
    fn name(&self) -> ChargeModelName {
        TEST
    }

    fn compute(&self, system: ChargeSystem<'_>) -> Result<ComputedCharges, ChargeError> {
        ComputedCharges::per_definition(system.topology(), |_| {
            Ok::<_, std::convert::Infallible>(DefinitionCharges::new(
                Quantity::new(vec![0.0; 3], ELEMENTARY_CHARGE),
                ChargeOrigin::new(TEST),
            ))
        })
    }
}

#[test]
fn per_definition_charges_need_one_per_definition_atom() {
    let topology = smiles::to_topology("[H]C([H])([H])[H]").unwrap();
    let error = charges::assign(&Short, topology).unwrap_err();
    assert_eq!(
        kekule::diagnostics::ErrorChain::new(&error).to_string(),
        "Cannot assign charges to definition 0. There are 3 partial charges instead of 5."
    );
}

#[test]
fn kekule_models_record_their_names_and_options() {
    let topology = smiles::to_topology("[H]O[H].[Na+]").unwrap();
    let formal = charges::assign(&FormalCharges, Arc::clone(&topology)).unwrap();
    assert_eq!(formal.charges().value(), &[0.0, 0.0, 0.0, 1.0]);
    assert!(formal
        .origins()
        .iter()
        .all(|origin| origin.model().as_str() == "kekule.formal"));
    assert_eq!(FormalCharges.name().as_str(), "kekule.formal");

    let options = GasteigerOptions::default().with_iterations(3);
    let model = Gasteiger::new(options);
    assert_eq!(model.options(), options);
    let gasteiger = charges::assign(&model, topology).unwrap();
    assert_eq!(gasteiger.origins().len(), 2);
    for origin in gasteiger.origins() {
        assert_eq!(origin.model().as_str(), "kekule.gasteiger");
        assert_eq!(origin.detail::<GasteigerOptions>(), Some(&options));
    }
    assert_eq!(gasteiger.charges().value()[3], 1.0);
}

#[test]
fn model_names_are_namespaced() {
    for valid in ["kekule.gasteiger", "openff.nagl", "a.b_2.c3"] {
        let name = ChargeModelName::new(valid).unwrap();
        assert_eq!(name.as_str(), valid);
        assert_eq!(valid.parse::<ChargeModelName>().unwrap(), name);
        assert_eq!(name.to_string(), format!("\"{valid}\""));
    }
    for invalid in [
        "gasteiger",
        "Kekule.gasteiger",
        "kekule.",
        ".gasteiger",
        "a.1b",
        "",
    ] {
        let error = ChargeModelName::new(invalid).unwrap_err();
        assert_eq!(error.text(), invalid);
        assert_eq!(
            error.to_string(),
            format!("\"{invalid}\" is not a valid charge model name.")
        );
    }
    let long = format!("a.{}", "b".repeat(127));
    assert!(ChargeModelName::new(long.clone()).is_err());
    assert!(ChargeModelName::new(long[..128].to_owned()).is_ok());
}
