//! Error messages name the object that failed.

use std::error::Error;

use kekule::diagnostics::ErrorChain;
use kekule::molecule::{AtomId, Element};
use kekule::perception::conjugation::{perceive_conjugation, ConjugationModel};
use kekule::perception::PreparationError;
use kekule::topology::{InstanceAtomId, MoleculeDefinitionId, MoleculeInstanceId};
use kekule_solvation::{AlpbError, AlpbParameters, AlpbParametersError, GbsaError};

#[test]
fn preparation_messages_name_what_failed() {
    let instance = MoleculeInstanceId::new(1);
    let definition = MoleculeDefinitionId::new(0);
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
            AlpbError::MissingParameter {
                atom: InstanceAtomId::new(instance, AtomId::new(4)),
                atom_type: "Si".into(),
            },
            "The ALPB parameters have no values for atom 4 of instance 1, which has the type \
             \"Si\".",
        ),
    ] {
        assert_eq!(error.to_string(), expected);
        assert!(error.source().is_none());
    }
    let mut benzene = kekule::smiles::to_molecules("c1ccccc1").unwrap().remove(0);
    let unperceived = perceive_conjugation(&mut benzene, ConjugationModel::RdkitLike).unwrap_err();
    let cause = PreparationError::Perception(unperceived);
    let error = AlpbError::Preparation {
        definition,
        source: Box::new(cause.clone()),
    };
    assert_eq!(error.to_string(), "Cannot prepare definition 0.");
    assert_eq!(error.source().unwrap().to_string(), cause.to_string());
    let error = AlpbError::Preparation {
        definition,
        source: Box::new(PreparationError::ImplicitHydrogens(
            [AtomId::new(3), AtomId::new(4)].into(),
        )),
    };
    assert_eq!(
        ErrorChain::new(&error).to_string(),
        "Cannot prepare definition 0. Atoms 3 and 4 have implicit hydrogens. Add them as \
         explicit atoms."
    );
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
                supported: 5,
            },
            "The ALPB parameters have version 4. Only version 5 is supported.",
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
    ] {
        assert_eq!(error.to_string(), expected);
        assert!(error.source().is_none());
    }
}

#[test]
fn gbsa_messages_name_the_atom() {
    let definition = MoleculeDefinitionId::new(0);
    let error = GbsaError::Preparation {
        definition,
        source: Box::new(PreparationError::ImplicitHydrogens([AtomId::new(3)].into())),
    };
    assert_eq!(
        ErrorChain::new(&error).to_string(),
        "Cannot prepare definition 0. Atom 3 has implicit hydrogens. Add them as explicit atoms."
    );
    let error = GbsaError::MissingRadius {
        atom: InstanceAtomId::new(MoleculeInstanceId::new(1), AtomId::new(4)),
        element: Element::from_symbol("Pm").unwrap(),
    };
    assert_eq!(
        error.to_string(),
        "The GBSA model has no radius for atom 4 of instance 1, which has the element \"Pm\"."
    );
}
