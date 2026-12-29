//! Error messages name the object that failed.

use std::error::Error;

use kekule::charges::{assign, FormalCharges};
use kekule::diagnostics::ErrorChain;
use kekule::molecule::Element;
use kekule::topology::AtomIndex;
use kekule::perception::PreparationError;
use kekule::topology::{AtomIndex, MoleculeDefinitionId, MoleculeInstanceId};
use kekule_solvation::{AlpbParameters, GbsaPotential, SolvationError, SolvationErrorKind};

/// The failure of a GBSA potential of a SMILES string's molecules.
fn gbsa_failure(smiles: &str) -> SolvationError {
    let topology = kekule::smiles::to_topology(smiles).unwrap();
    GbsaPotential::new(&assign(&FormalCharges, topology).unwrap()).unwrap_err()
}

#[test]
fn preparation_messages_name_what_failed() {
    let instance = MoleculeInstanceId::new(1);
    for (kind, expected) in [
        (
            SolvationErrorKind::ChargeModel {
                instance,
                charges: "kekule.gasteiger".into(),
                parameters: "openff-gnn-am1bcc-1.0.0".into(),
            },
            "The charges of instance 1 come from \"kekule.gasteiger\", but the ALPB parameters \
             are for \"openff-gnn-am1bcc-1.0.0\".",
        ),
        (
            SolvationErrorKind::MissingParameter {
                atom: AtomIndex::new(instance, AtomIndex::new(4)),
                atom_type: "Si".into(),
            },
            "The ALPB parameters have no values for atom 4 of instance 1, which has the type \
             \"Si\".",
        ),
    ] {
        let error = SolvationError::from(kind);
        assert_eq!(error.to_string(), expected);
        assert!(error.source().is_none());
    }
    // C0 and C1 of definition 1 have implicit hydrogens.
    let error = gbsa_failure("[Cl-].CC");
    assert_eq!(
        error.kind(),
        &SolvationErrorKind::Preparation {
            definition: MoleculeDefinitionId::new(1)
        }
    );
    let cause = error.preparation_error().unwrap();
    assert_eq!(
        cause,
        &PreparationError::ImplicitHydrogens([AtomIndex::new(0), AtomIndex::new(1)].into())
    );
    assert_eq!(error.to_string(), "Cannot prepare definition 1.");
    assert_eq!(error.source().unwrap().to_string(), cause.to_string());
    assert_eq!(
        ErrorChain::new(&error).to_string(),
        "Cannot prepare definition 1. Atoms 0 and 1 have implicit hydrogens. Add them as \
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
    for (kind, expected) in [
        (
            SolvationErrorKind::UnsupportedFormat { found: "x".into() },
            "The file has the format \"x\", not \"alpb-ff/parameters\".",
        ),
        (
            SolvationErrorKind::UnsupportedVersion {
                found: 4,
                supported: 5,
            },
            "The ALPB parameters have version 4. Only version 5 is supported.",
        ),
        (
            SolvationErrorKind::EmptyText { key: "name".into() },
            "\"name\" is empty in the ALPB parameters.",
        ),
        (
            SolvationErrorKind::InvalidAtomType { key: "CL".into() },
            "\"CL\" is not an ALPB atom type.",
        ),
        (
            SolvationErrorKind::OutOfRange {
                key: "types.N.born_radius_nm".into(),
                value: 2.5,
                minimum: 0.01,
                maximum: 1.0,
            },
            "\"types.N.born_radius_nm\" is 2.5. It must be between 0.01 and 1.",
        ),
    ] {
        let error = SolvationError::from(kind);
        assert_eq!(error.to_string(), expected);
        assert!(error.source().is_none());
    }
}

#[test]
fn gbsa_messages_name_the_atom() {
    // C0 of definition 0 has implicit hydrogens.
    let error = gbsa_failure("C");
    assert_eq!(
        ErrorChain::new(&error).to_string(),
        "Cannot prepare definition 0. Atom 0 has implicit hydrogens. Add them as explicit atoms."
    );
    let error = SolvationError::from(SolvationErrorKind::MissingRadius {
        atom: AtomIndex::new(MoleculeInstanceId::new(1), AtomIndex::new(4)),
        element: Element::from_symbol("Pm").unwrap(),
    });
    assert_eq!(
        error.to_string(),
        "The GBSA model has no radius for atom 4 of instance 1, which has the element \"Pm\"."
    );
}
