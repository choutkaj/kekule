use std::error::Error;

use kekule::molecule::AtomId;
use kekule::perception::{aromaticity::AromaticityError, PerceptionError};
use kekule::topology::{InstanceAtomId, MoleculeDefinitionId, MoleculeInstanceId};

use super::{AlpbError, AlpbParametersError};
use crate::AlpbParameters;

#[test]
fn preparation_messages_name_what_failed() {
    let instance = MoleculeInstanceId::new(1);
    let definition = MoleculeDefinitionId::new(0);
    let implicit = |atoms: &[u32]| AlpbError::ImplicitHydrogens {
        definition,
        atoms: atoms.iter().map(|&a| AtomId::new(a)).collect(),
    };
    for (error, expected) in [
        (
            AlpbError::ChargeModel {
                instance,
                charges: "kekule.gasteiger".into(),
                parameters: "openff-gnn-am1bcc-1.0.0".into(),
            },
            "The charges of instance 1 come from \"kekule.gasteiger\", but the ALPB parameters \
             are for \"openff-gnn-am1bcc-1.0.0\".",
        ),
        (
            AlpbError::NoParameters {
                instance,
                charge_model: "example.charges".into(),
            },
            "There are no ALPB parameters for \"example.charges\", the charge model of \
             instance 1.",
        ),
        (
            implicit(&[3]),
            "Atom 3 of definition 0 has implicit hydrogens. Add them as explicit atoms.",
        ),
        (
            implicit(&[3, 4]),
            "2 atoms of definition 0 have implicit hydrogens. Add them as explicit atoms.",
        ),
        (
            AlpbError::MissingParameter {
                atom: InstanceAtomId::new(instance, AtomId::new(4)),
                atom_type: "Si".into(),
                key: "born_radius_nm",
            },
            "The ALPB parameters have no \"born_radius_nm\" for atom 4 of instance 1, which \
             has the type \"Si\".",
        ),
    ] {
        assert_eq!(error.to_string(), expected);
        assert!(error.source().is_none());
    }
    let cause = PerceptionError::Aromaticity(AromaticityError::IncompatibleRingBasis);
    let error = AlpbError::Perception {
        definition,
        source: Box::new(cause.clone()),
    };
    assert_eq!(error.to_string(), "Cannot perceive definition 0.");
    assert_eq!(error.source().unwrap().to_string(), cause.to_string());
}

#[test]
fn parameter_messages_name_the_place_or_key() {
    let error = AlpbParameters::from_json("{\n\"version\": true}").unwrap_err();
    assert_eq!(
        error.to_string(),
        "Cannot read the ALPB parameters at line 2, column 15."
    );
    assert!(error.source().is_some());
    for (error, expected) in [
        (
            AlpbParametersError::UnsupportedFormat { found: "x".into() },
            "The file has the format \"x\", not \"alpb-ff/parameters\".",
        ),
        (
            AlpbParametersError::UnsupportedVersion {
                found: 4,
                supported: 3,
            },
            "The ALPB parameters have version 4. Only version 3 is supported.",
        ),
        (
            AlpbParametersError::EmptyText { key: "name".into() },
            "\"name\" is empty in the ALPB parameters.",
        ),
        (
            AlpbParametersError::InvalidAtomType { key: "CL".into() },
            "\"CL\" is not an ALPB atom type.",
        ),
        (
            AlpbParametersError::OutOfRange {
                key: "types.N.born_radius_nm".into(),
                value: 2.5,
                minimum: 0.01,
                maximum: 1.0,
            },
            "\"types.N.born_radius_nm\" is 2.5. It must be between 0.01 and 1.",
        ),
        (
            AlpbParametersError::UnsupportedGrid { points: 200 },
            "No surface grid has 200 points. Use 110, 194, 230, 302 or 590.",
        ),
    ] {
        assert_eq!(error.to_string(), expected);
        assert!(error.source().is_none());
    }
}
