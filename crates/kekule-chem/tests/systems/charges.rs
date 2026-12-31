//! The partial-charge contract: what every model's charges must satisfy,
//! checked with models that break one rule each.

use std::error::Error;
use std::fmt;
use std::sync::Arc;

use kekule_chem::charges::{
    self, ChargeDetail, ChargeModel, ChargeModelName, ChargeOrigin, FormalCharges, Gasteiger,
    GasteigerOptions, MoleculeCharges, PartialCharges, CHARGE_SUM_TOLERANCE,
};
use kekule_chem::diagnostics::{ChemistryError, ChemistryErrorKind};
use kekule_chem::smiles;
use kekule_core::diagnostics::{Countable, EditErrorKind, LengthMismatch};
use kekule_core::topology::{AtomIndex, Molecule, Topology};

use crate::support::ordered_topology;

const TEST: ChargeModelName = ChargeModelName::from_static("test.model");

/// Returns, for each atom of a molecule, the value at its topology index,
/// with a detail-free origin.
struct Fixed {
    charges: Vec<f64>,
}

impl Fixed {
    fn new(values: Vec<f64>) -> Self {
        Self { charges: values }
    }
}

impl ChargeModel for Fixed {
    fn name(&self) -> ChargeModelName {
        TEST
    }

    fn charge(&self, molecule: Molecule<'_>) -> Result<MoleculeCharges, ChemistryError> {
        let charges = molecule
            .atoms()
            .iter()
            .filter_map(|atom| self.charges.get(atom.index()).copied())
            .collect();
        Ok(MoleculeCharges::new(charges, ChargeOrigin::new(TEST)))
    }
}

fn water_and_ammonium() -> Arc<Topology> {
    // Atom order H O H, then H N H H H.
    Arc::new(
        smiles::read("[H]O[H].[H][N+]([H])([H])[H]", &Default::default())
            .unwrap()
            .topology,
    )
}

#[test]
fn checked_charges_keep_the_topology_and_atom_order() {
    let topology = water_and_ammonium();
    let values = vec![0.4, -0.8, 0.4, 0.3, -0.2, 0.3, 0.3, 0.3];
    let charges = charges::assign(&Fixed::new(values.clone()), Arc::clone(&topology)).unwrap();
    assert!(Arc::ptr_eq(&charges.shared_topology(), &topology));
    assert!(charges.topology().shares_layout(&topology));
    assert_eq!(charges.charges(), values.as_slice());
    assert_eq!(charges.charges().to_vec(), values);
    let nitrogen = AtomIndex::new(4);
    assert_eq!(charges.atom(nitrogen).unwrap().as_e(), -0.2);
    assert_eq!(charges.atom(AtomIndex::new(0)).unwrap().as_e(), 0.4);
    assert!(charges.atom(AtomIndex::new(8)).is_none());
    assert_eq!(charges.origins().len(), 2);
    assert_eq!(charges.origins()[1].model(), &TEST);
    assert_eq!(charges.origin(nitrogen).unwrap().model(), &TEST);
}

#[test]
fn charges_need_one_finite_value_per_atom() {
    let topology = water_and_ammonium();
    let error =
        PartialCharges::from_values(Arc::clone(&topology), vec![0.0; 7], ChargeOrigin::new(TEST))
            .unwrap_err();
    assert!(matches!(
        error.kind(),
        ChemistryErrorKind::LengthMismatch(mismatch)
            if *mismatch == LengthMismatch::new(Countable::PartialCharge, 8, 7)
    ));
    assert_eq!(
        error.to_string(),
        "There are 7 partial charges instead of 8."
    );
    // A model that misses an atom of a molecule fails on that molecule.
    let error = charges::assign(&Fixed::new(vec![0.0; 7]), Arc::clone(&topology)).unwrap_err();
    assert_eq!(
        error.kind(),
        &ChemistryErrorKind::ChargeModel { molecule: Some(1) }
    );
    assert_eq!(
        error.source().unwrap().downcast_ref::<LengthMismatch>(),
        Some(&LengthMismatch::new(Countable::PartialCharge, 5, 4))
    );
    assert_eq!(
        crate::support::error_chain(&error),
        "Cannot assign charges to molecule 1. There are 4 partial charges instead of 5."
    );

    let mut values = vec![0.0; 8];
    values[4] = f64::NAN;
    let error = charges::assign(&Fixed::new(values), Arc::clone(&topology)).unwrap_err();
    assert!(
        matches!(error.kind(), ChemistryErrorKind::NonFiniteCharge(index) if index.index() == 4)
    );
    assert_eq!(error.to_string(), "The charge of atom 4 is not finite.");

    let values = vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0];
    let error = PartialCharges::from_molecules(topology, values, vec![ChargeOrigin::new(TEST)])
        .unwrap_err();
    assert_eq!(error.to_string(), "There is 1 charge origin instead of 2.");
}

#[test]
fn each_molecule_sums_to_its_formal_charge_and_is_never_rescaled() {
    let topology = water_and_ammonium();
    // Water sums to zero; ammonium to 1 + 5e-7, within the tolerance.
    let close = vec![0.4, -0.8, 0.4, 0.3, -0.2, 0.3, 0.3, 0.3 + 5e-7];
    let charges = charges::assign(&Fixed::new(close.clone()), Arc::clone(&topology)).unwrap();
    assert_eq!(charges.charges(), close.as_slice());
    assert_eq!(CHARGE_SUM_TOLERANCE.as_e(), 1e-6);

    // Charges whose total is right but whose molecules are not.
    let shifted = vec![0.5, -0.8, 0.4, 0.3, -0.3, 0.3, 0.3, 0.3];
    let error = charges::assign(&Fixed::new(shifted), topology).unwrap_err();
    let ChemistryErrorKind::ChargeSum {
        molecule,
        sum,
        formal,
    } = error.kind()
    else {
        panic!("{error}");
    };
    assert_eq!(*molecule, 0);
    assert!((sum.as_e() - 0.1).abs() < 1e-12);
    assert_eq!(*formal, 0);
    assert_eq!(
        error.to_string(),
        "The charges of molecule 0 sum to 0.100000 e, not to its formal charge 0 e."
    );
}

#[test]
fn from_values_gives_every_molecule_one_origin() {
    let topology = water_and_ammonium();
    let values = vec![0.4, -0.8, 0.4, 0.3, -0.2, 0.3, 0.3, 0.3];
    let charges = PartialCharges::from_values(topology, values, ChargeOrigin::new(TEST)).unwrap();
    assert_eq!(charges.origins().len(), 2);
    assert!(charges
        .origins()
        .iter()
        .all(|origin| origin.model() == &TEST));

    let error =
        PartialCharges::from_values(water_and_ammonium(), vec![0.0; 8], ChargeOrigin::new(TEST))
            .unwrap_err();
    assert!(matches!(
        error.kind(),
        ChemistryErrorKind::ChargeSum { molecule: 1, .. }
    ));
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
fn from_molecules_keeps_each_molecule_origin_and_checks_as_assign_does() {
    let other = ChargeModelName::from_static("test.other");
    let origins = || vec![ChargeOrigin::new(TEST), ChargeOrigin::new(other.clone())];
    let values = vec![0.4, -0.8, 0.4, 0.3, -0.2, 0.3, 0.3, 0.3];
    let charges =
        PartialCharges::from_molecules(water_and_ammonium(), values.clone(), origins()).unwrap();
    assert_eq!(charges.charges(), values.as_slice());
    assert_eq!(charges.origins()[0].model(), &TEST);
    assert_eq!(charges.origins()[1].model(), &other);

    // A rejection of the values is the one `assign` gives for them.
    let cases = [
        {
            let mut v = values.clone();
            v[4] = f64::INFINITY;
            v
        },
        vec![0.0; 8],
    ];
    for values in cases {
        let model = Fixed::new(values.clone());
        let direct =
            PartialCharges::from_molecules(water_and_ammonium(), values, origins()).unwrap_err();
        let assigned = charges::assign(&model, water_and_ammonium()).unwrap_err();
        assert_eq!(direct.to_string(), assigned.to_string());
    }
    // Counts are checked against the topology: one charge per atom and one
    // origin per molecule. A model charges one molecule, so `assign` cannot
    // return the wrong number of origins.
    let short =
        PartialCharges::from_molecules(water_and_ammonium(), values[..7].to_vec(), origins())
            .unwrap_err();
    assert_eq!(
        short.to_string(),
        "There are 7 partial charges instead of 8."
    );
    let one = PartialCharges::from_molecules(
        water_and_ammonium(),
        values.clone(),
        vec![ChargeOrigin::new(TEST)],
    )
    .unwrap_err();
    assert_eq!(one.to_string(), "There is 1 charge origin instead of 2.");
}

/// Fails without naming a molecule.
struct Diverges;

impl ChargeModel for Diverges {
    fn name(&self) -> ChargeModelName {
        TEST
    }

    fn charge(&self, _molecule: Molecule<'_>) -> Result<MoleculeCharges, ChemistryError> {
        Err(ChemistryError::charge_model(Refused))
    }
}

#[test]
fn a_model_failure_is_named_by_its_molecule_and_keeps_its_source() {
    let unnamed = ChemistryError::charge_model(Refused);
    assert_eq!(
        unnamed.kind(),
        &ChemistryErrorKind::ChargeModel { molecule: None }
    );
    assert_eq!(unnamed.to_string(), "Cannot assign the charges.");
    assert!(unnamed
        .source()
        .unwrap()
        .downcast_ref::<Refused>()
        .is_some());

    // `assign` adds the molecule the model failed on.
    let error = charges::assign(&Diverges, water_and_ammonium()).unwrap_err();
    assert_eq!(
        error.kind(),
        &ChemistryErrorKind::ChargeModel { molecule: Some(0) }
    );
    assert_eq!(error.to_string(), "Cannot assign charges to molecule 0.");
    assert!(error.source().unwrap().downcast_ref::<Refused>().is_some());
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

/// Charges each molecule on its own, counting its calls.
struct PerMolecule {
    calls: std::cell::Cell<usize>,
}

impl ChargeModel for PerMolecule {
    fn name(&self) -> ChargeModelName {
        TEST
    }

    fn charge(&self, molecule: Molecule<'_>) -> Result<MoleculeCharges, ChemistryError> {
        self.calls.set(self.calls.get() + 1);
        let topology = molecule.topology();
        let atoms = molecule
            .atoms()
            .iter()
            .map(|&atom| topology.atom(atom).unwrap())
            .collect::<Vec<_>>();
        if atoms.iter().any(|atom| atom.element().symbol() == "O") {
            return Err(ChemistryError::charge_model(Refused));
        }
        // Each atom's charge is its formal charge plus its position in the
        // molecule / 1000, corrected so the molecule is neutral.
        let n = atoms.len() as f64;
        let mean = (0..atoms.len()).map(|i| i as f64).sum::<f64>() / n / 1000.0;
        let charges = atoms
            .iter()
            .enumerate()
            .map(|(local, atom)| f64::from(atom.formal_charge()) + local as f64 / 1000.0 - mean)
            .collect();
        Ok(MoleculeCharges::new(
            charges,
            ChargeOrigin::new(TEST).with_detail(Lookup("table")),
        ))
    }
}

#[test]
fn unique_molecule_charges_expand_to_interleaved_molecules() {
    // Two methanes and one ammonia, with the molecules' atoms interleaved
    // in atom order.
    let methane = Arc::new(
        smiles::read("[H]C([H])([H])[H]", &Default::default())
            .unwrap()
            .topology,
    );
    let ammonia = Arc::new(
        smiles::read("[H]N([H])[H]", &Default::default())
            .unwrap()
            .topology,
    );
    let mut order = Vec::new();
    for atom in 0..5 {
        order.extend([(0, atom), (2, atom)]);
        if atom < 4 {
            order.push((1, atom));
        }
    }
    let molecules = [Arc::clone(&methane), ammonia, methane];
    let topology = Arc::new(ordered_topology(&molecules, &order));
    assert_eq!(topology.molecule_count(), 3);
    assert_eq!(topology.unique_molecules().len(), 2);
    // Each source atom keeps its source position within its molecule.
    for (index, &(_, atom)) in order.iter().enumerate() {
        let atom_index = AtomIndex::new(index as u32);
        let molecule = topology.molecule_of(atom_index).unwrap();
        assert_eq!(molecule.local_index(atom_index), Some(atom as usize));
    }

    let model = PerMolecule {
        calls: std::cell::Cell::new(0),
    };
    let charges = charges::assign(&model, Arc::clone(&topology)).unwrap();
    assert_eq!(model.calls.get(), 2);
    for atom in topology.atom_ids() {
        let molecule = topology.molecule_of(atom).unwrap();
        let size = molecule.atom_count();
        let mean = (0..size).map(|i| i as f64).sum::<f64>() / size as f64 / 1000.0;
        let expected = molecule.local_index(atom).unwrap() as f64 / 1000.0 - mean;
        assert_eq!(charges.charges()[atom.index()], expected, "{atom}");
        assert_eq!(charges.atom(atom).unwrap().as_e(), expected);
    }
    assert_eq!(charges.origins().len(), 3);
    for origin in charges.origins() {
        assert_eq!(origin.detail::<Lookup>(), Some(&Lookup("table")));
        assert_eq!(origin.detail::<GasteigerOptions>(), None);
    }
}

#[test]
fn a_molecule_the_model_refuses_is_named() {
    let model = PerMolecule {
        calls: std::cell::Cell::new(0),
    };
    let topology = smiles::read("[H]C([H])([H])[H].[H]O[H]", &Default::default())
        .unwrap()
        .topology;
    let error = charges::assign(&model, topology).unwrap_err();
    assert_eq!(
        error.kind(),
        &ChemistryErrorKind::ChargeModel { molecule: Some(1) }
    );
    assert!(error.source().unwrap().downcast_ref::<Refused>().is_some());
    assert_eq!(
        crate::support::error_chain(&error),
        "Cannot assign charges to molecule 1. The test model refuses oxygen."
    );
}

/// Returns three charges for every molecule.
struct Short;

impl ChargeModel for Short {
    fn name(&self) -> ChargeModelName {
        TEST
    }

    fn charge(&self, _molecule: Molecule<'_>) -> Result<MoleculeCharges, ChemistryError> {
        Ok(MoleculeCharges::new(vec![0.0; 3], ChargeOrigin::new(TEST)))
    }
}

#[test]
fn molecule_charges_need_one_per_molecule_atom() {
    let topology = smiles::read("[H]C([H])([H])[H]", &Default::default())
        .unwrap()
        .topology;
    let error = charges::assign(&Short, topology).unwrap_err();
    assert_eq!(
        crate::support::error_chain(&error),
        "Cannot assign charges to molecule 0. There are 3 partial charges instead of 5."
    );
}

#[test]
fn kekule_models_record_their_names_and_options() {
    let topology = Arc::new(
        smiles::read("[H]O[H].[Na+]", &Default::default())
            .unwrap()
            .topology,
    );
    let formal = charges::assign(&FormalCharges, Arc::clone(&topology)).unwrap();
    assert_eq!(formal.charges(), &[0.0, 0.0, 0.0, 1.0]);
    assert!(formal
        .origins()
        .iter()
        .all(|origin| origin.model().as_str() == "kekule.formal"));
    assert_eq!(FormalCharges.name().as_str(), "kekule.formal");

    let options = GasteigerOptions { iterations: 3 };
    let model = Gasteiger::new(options);
    assert_eq!(model.options, options);
    let gasteiger = charges::assign(&model, topology).unwrap();
    assert_eq!(gasteiger.origins().len(), 2);
    for origin in gasteiger.origins() {
        assert_eq!(origin.model().as_str(), "kekule.gasteiger");
        assert_eq!(origin.detail::<GasteigerOptions>(), Some(&options));
    }
    assert_eq!(gasteiger.charges()[3], 1.0);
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
        assert_eq!(error.kind(), &EditErrorKind::InvalidNamespacedName);
        assert_eq!(
            error.to_string(),
            format!("\"{invalid}\" is not a namespaced name.")
        );
    }
    let long = format!("a.{}", "b".repeat(127));
    assert!(ChargeModelName::new(long.clone()).is_err());
    assert!(ChargeModelName::new(long[..128].to_owned()).is_ok());
}
