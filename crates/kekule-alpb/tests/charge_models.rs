//! Matching parameter sets to the charge models of a topology, and the other
//! failures of preparation.

mod common;

use std::sync::Arc;

use common::{charges, golden, structure};
use kekule::charges::{assign, Gasteiger, PartialCharges};
use kekule::molecule::{AtomId, Molecule};
use kekule::topology::{InstanceAtomId, MoleculeDefinitionId, MoleculeInstanceId, Topology};
use kekule_alpb::{AlpbError, AlpbOptions, AlpbParameters, AlpbPotential};
use kekule_nagl::NaglModel;
use kekule_potentials::Potential;

/// The molecules of a SMILES string, one instance each.
fn topology(smiles: &str, hydrogens: bool) -> Arc<Topology> {
    let molecules = kekule::smiles::to_molecules(smiles).unwrap();
    let molecules: Vec<Molecule> = molecules
        .into_iter()
        .map(|mut molecule| {
            molecule.perceive().unwrap();
            if hydrogens {
                molecule.add_hydrogens(Default::default()).unwrap();
            }
            molecule
        })
        .collect();
    Arc::new(Topology::from_molecules(molecules).unwrap())
}

fn prepare(
    charges: &PartialCharges,
    parameters: &AlpbParameters,
) -> Result<AlpbPotential, AlpbError> {
    AlpbPotential::new(charges, parameters, AlpbOptions::default())
}

#[test]
fn shipped_sets_are_chosen_by_and_checked_against_the_charge_model() {
    // Chloride comes first, but its charge is the same in every model.
    let topology = topology("[Cl-].CC(=O)[O-]", true);
    let acetate = MoleculeInstanceId::new(1);
    let nagl = assign(&NaglModel::ash().unwrap(), Arc::clone(&topology)).unwrap();
    let gasteiger = assign(&Gasteiger::default(), Arc::clone(&topology)).unwrap();
    for (charges, fitted, other) in [
        (&nagl, AlpbParameters::ash(), AlpbParameters::gasteiger()),
        (
            &gasteiger,
            AlpbParameters::gasteiger(),
            AlpbParameters::ash(),
        ),
    ] {
        let chosen = AlpbParameters::for_charges(charges).unwrap();
        assert_eq!(chosen.name(), fitted.name());
        let error = prepare(charges, &other).unwrap_err();
        assert_eq!(
            error,
            AlpbError::ChargeModel {
                instance: acetate,
                charges: fitted.charge_model().into(),
                parameters: other.charge_model().into(),
            }
        );
        let options = AlpbOptions::default().with_any_charge_model(true);
        assert!(!matches!(
            AlpbPotential::new(charges, &other, options),
            Err(AlpbError::ChargeModel { .. })
        ));
    }
}

#[test]
fn charges_of_an_unknown_model_have_no_shipped_set() {
    let topology = topology("O", true);
    let charges = charges(&topology, vec![-0.8, 0.4, 0.4], "example.charges");
    assert_eq!(
        AlpbParameters::for_charges(&charges).unwrap_err(),
        AlpbError::NoParameters {
            instance: MoleculeInstanceId::new(0),
            charge_model: "example.charges".into(),
        }
    );
    // A set that names the model is accepted.
    let ash = include_str!("../data/parameters/ash.json");
    let own = ash.replace("\"openff-gnn-am1bcc-1.0.0\"", "\"example.charges\"");
    let own = AlpbParameters::from_json(&own).unwrap();
    assert_eq!(own.charge_model(), "example.charges");
    assert!(prepare(&charges, &own).is_ok());
}

/// The whole path from a molecule: charges from the model itself give the
/// energies of the stored ones.
#[test]
fn charges_from_the_model_reproduce_the_reference() {
    let ash = NaglModel::ash().unwrap();
    for golden in &golden()[..12] {
        let topology = golden.topology();
        let charges = assign(&ash, Arc::clone(&topology)).unwrap();
        let parameters = AlpbParameters::for_charges(&charges).unwrap();
        let potential = prepare(&charges, &parameters).unwrap();
        let structure = structure(&topology, golden.points.clone());
        let energy = potential.energy(structure.as_structure_view()).unwrap();
        let expected: f64 = golden.ash.energies.iter().sum();
        let found = energy.total().into_value();
        // Inference is single precision.
        assert!(
            (found - expected).abs() < 1e-2,
            "{}: {found} {expected}",
            golden.id
        );
    }
}

#[test]
fn molecules_the_model_cannot_take_are_named() {
    let options = AlpbOptions::default().with_any_charge_model(true);
    let ash = AlpbParameters::ash();

    let implicit = topology("CO", false);
    let values = charges(&implicit, vec![0.0, 0.0], "test.zero");
    assert_eq!(
        AlpbPotential::new(&values, &ash, options).unwrap_err(),
        AlpbError::ImplicitHydrogens {
            definition: MoleculeDefinitionId::new(0),
            atoms: [AtomId::new(0), AtomId::new(1)].into(),
        }
    );

    let silane = topology("[Cl-].[SiH4]", true);
    let values = charges(&silane, vec![-1.0, 0.0, 0.0, 0.0, 0.0, 0.0], "test.zero");
    assert_eq!(
        AlpbPotential::new(&values, &ash, options).unwrap_err(),
        AlpbError::MissingParameter {
            atom: InstanceAtomId::new(MoleculeInstanceId::new(1), AtomId::new(0)),
            atom_type: "Si".into(),
            key: "born_radius_nm",
        }
    );
}
