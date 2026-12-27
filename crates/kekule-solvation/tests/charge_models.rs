//! Matching parameter sets to the charge models of a topology, and the other
//! failures of preparation.

mod common;

use std::sync::Arc;

use common::{assert_close, charges, golden, golden_eeq_graph, structure};
use kekule::charges::{assign, ChargeModelName, ChargeOrigin, EeqGraph, Gasteiger, PartialCharges};
use kekule::molecule::{AtomId, Molecule};
use kekule::perception::PreparationError;
use kekule::topology::{
    InstanceAtomId, MoleculeDefinitionId, MoleculeInstanceId, Topology, TopologyAtomIndex,
};
use kekule::units::{Quantity, ELEMENTARY_CHARGE};
use kekule_nagl::{ModelIdentity, NaglModel, NaglOrigin, NaglSource};
use kekule_potentials::Potential;
use kekule_solvation::{AlpbOptions, AlpbParameters, AlpbPotential, SolvationErrorKind};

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

/// The potential, or what kind of failure refused it.
fn prepare(
    charges: &PartialCharges,
    parameters: &AlpbParameters,
) -> Result<AlpbPotential, SolvationErrorKind> {
    AlpbPotential::new(charges, parameters, AlpbOptions::default())
        .map_err(|error| error.kind().clone())
}

#[test]
fn charges_must_come_from_the_model_of_the_parameters() {
    // Chloride comes first, but its charge is the same in every model.
    let topology = topology("[Cl-].CC(=O)[O-]", true);
    let ash = AlpbParameters::ash();
    let nagl = assign(&NaglModel::ash().unwrap(), Arc::clone(&topology)).unwrap();
    assert!(prepare(&nagl, &ash).is_ok());
    let gasteiger = assign(&Gasteiger::default(), topology).unwrap();
    assert_eq!(
        prepare(&gasteiger, &ash).unwrap_err(),
        SolvationErrorKind::ChargeModel {
            instance: MoleculeInstanceId::new(1),
            charges: "kekule.gasteiger".into(),
            parameters: "openff-gnn-am1bcc-1.0.0".into(),
        }
    );
    let options = AlpbOptions::default().with_any_charge_model(true);
    assert!(AlpbPotential::new(&gasteiger, &ash, options).is_ok());
}

/// Each shipped set refuses the charges of the other's model.
#[test]
fn the_shipped_sets_do_not_take_each_others_charges() {
    let topology = topology("CO", true);
    let ash = assign(&NaglModel::ash().unwrap(), Arc::clone(&topology)).unwrap();
    let eeq_graph = assign(&EeqGraph, topology).unwrap();
    let refused = |charges: &str, parameters: &str| SolvationErrorKind::ChargeModel {
        instance: MoleculeInstanceId::new(0),
        charges: charges.into(),
        parameters: parameters.into(),
    };
    let nagl = "openff-gnn-am1bcc-1.0.0";
    assert_eq!(
        prepare(&eeq_graph, &AlpbParameters::ash()).unwrap_err(),
        refused("kekule.eeq_graph", nagl)
    );
    assert_eq!(
        prepare(&ash, &AlpbParameters::eeq_graph()).unwrap_err(),
        refused(nagl, "kekule.eeq_graph")
    );
}

/// The charge model covers silicon, the parameters do not.
#[test]
fn the_eeq_graph_set_names_an_element_it_lacks() {
    let charges = assign(&EeqGraph, topology("C[SiH3]", true)).unwrap();
    assert_eq!(
        prepare(&charges, &AlpbParameters::eeq_graph()).unwrap_err(),
        SolvationErrorKind::MissingParameter {
            atom: InstanceAtomId::new(MoleculeInstanceId::new(0), AtomId::new(1)),
            atom_type: "Si".into(),
        }
    );
}

/// The same water charges, said to come from `origin`.
fn water_from(origin: ChargeOrigin) -> PartialCharges {
    let values = Quantity::new(vec![-0.8, 0.4, 0.4], ELEMENTARY_CHARGE);
    PartialCharges::from_values(topology("O", true), values, origin).unwrap()
}

/// Asserts that the Ash set takes charges from `origin`, or refuses them as
/// charges of the model `refused`, and that the override accepts them.
#[track_caller]
fn assert_ash_takes(origin: ChargeOrigin, refused: Option<&str>) {
    let ash = AlpbParameters::ash();
    let charges = water_from(origin);
    let expected = refused.map(|model| SolvationErrorKind::ChargeModel {
        instance: MoleculeInstanceId::new(0),
        charges: model.into(),
        parameters: "openff-gnn-am1bcc-1.0.0".into(),
    });
    assert_eq!(prepare(&charges, &ash).err(), expected);
    let options = AlpbOptions::default().with_any_charge_model(true);
    assert!(AlpbPotential::new(&charges, &ash, options).is_ok());
}

#[test]
fn models_of_one_provider_are_told_apart() {
    let nagl = |file: &str, digit: &str| {
        let model = ModelIdentity::new(file.into(), digit.repeat(64)).unwrap();
        ChargeOrigin::from(NaglOrigin::new(model, NaglSource::Inference))
    };
    assert_ash_takes(nagl("openff-gnn-am1bcc-0.1.0-rc.3.pt", "a"), {
        Some("openff-gnn-am1bcc-0.1.0-rc.3")
    });
    // The ID is the release name; the checkpoint's digest is not compared.
    assert_ash_takes(nagl("openff-gnn-am1bcc-1.0.0.pt", "a"), None);
}

#[test]
fn the_check_needs_only_the_model_id() {
    let name = ChargeModelName::from_static;
    let ash = "openff-gnn-am1bcc-1.0.0";
    assert_ash_takes(ChargeOrigin::new(name("test.own")).with_model_id(ash), None);
    // Without an ID, the name is all there is to compare.
    for unidentified in ["openff.library", "openff.nagl", "test.unknown"] {
        assert_ash_takes(ChargeOrigin::new(name(unidentified)), Some(unidentified));
    }
}

#[test]
fn a_set_read_from_a_file_takes_the_charges_it_names() {
    let topology = topology("O", true);
    let charges = charges(&topology, vec![-0.8, 0.4, 0.4], "example.charges");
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
        let potential = prepare(&charges, &AlpbParameters::ash()).unwrap();
        let structure = structure(&topology, golden.points.clone());
        let energy = potential.energy(structure.as_structure_view()).unwrap();
        let expected: f64 = golden.energies.iter().sum();
        let found = energy.total().into_value();
        // Inference is single precision.
        assert!(
            (found - expected).abs() < 1e-2,
            "{}: {found} {expected}",
            golden.id
        );
    }
}

/// As above for EEQ-graph charges, which are double precision.
#[test]
fn eeq_graph_charges_reproduce_the_reference() {
    for golden in golden_eeq_graph() {
        let topology = golden.topology();
        let charges = assign(&EeqGraph, Arc::clone(&topology)).unwrap();
        let potential = prepare(&charges, &AlpbParameters::eeq_graph()).unwrap();
        let structure = structure(&topology, golden.points.clone());
        let energy = potential.energy(structure.as_structure_view()).unwrap();
        let expected: f64 = golden.energies.iter().sum();
        assert_close(energy.total().into_value(), expected, 1e-10, &golden.id);
    }
}

#[test]
fn molecules_the_model_cannot_take_are_named() {
    let options = AlpbOptions::default().with_any_charge_model(true);
    let ash = AlpbParameters::ash();

    let implicit = topology("CO", false);
    let values = charges(&implicit, vec![0.0, 0.0], "test.zero");
    let error = AlpbPotential::new(&values, &ash, options).unwrap_err();
    assert_eq!(
        error.kind(),
        &SolvationErrorKind::Preparation {
            definition: MoleculeDefinitionId::new(0),
        }
    );
    assert_eq!(
        error.preparation_error(),
        Some(&PreparationError::ImplicitHydrogens(
            [AtomId::new(0), AtomId::new(1)].into()
        ))
    );

    let silane = topology("[Cl-].[SiH4]", true);
    let values = charges(&silane, vec![-1.0, 0.0, 0.0, 0.0, 0.0, 0.0], "test.zero");
    assert_eq!(
        AlpbPotential::new(&values, &ash, options)
            .unwrap_err()
            .kind(),
        &SolvationErrorKind::MissingParameter {
            atom: InstanceAtomId::new(MoleculeInstanceId::new(1), AtomId::new(0)),
            atom_type: "Si".into(),
        }
    );
}

#[test]
fn pentavalent_nitrogen_takes_the_types_of_its_charge_separated_form() {
    // Drawn with five bonds to nitrogen, which strict valence perception
    // rejects; preparation separates its charges on a private copy.
    let options = AlpbOptions::default().with_any_charge_model(true);
    let ash = AlpbParameters::ash();
    let types = |smiles: &str| {
        let molecule = kekule::smiles::to_molecules(smiles).unwrap().remove(0);
        let topology = Arc::new(Topology::from_molecule(molecule).unwrap());
        let values = charges(&topology, vec![0.0; 7], "test.zero");
        let potential = AlpbPotential::new(&values, &ash, options).unwrap();
        (0..7)
            .map(|i| {
                potential
                    .atom_type_at(TopologyAtomIndex::new(i))
                    .unwrap()
                    .to_owned()
            })
            .collect::<Vec<_>>()
    };
    assert_eq!(
        types("[H]C([H])([H])N(=O)=O"),
        types("[H]C([H])([H])[N+](=O)[O-]")
    );
}
