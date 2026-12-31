use super::*;
use kekule_chem::smiles;
use kekule_core::diagnostics::{LimitExceeded, Resource};

#[test]
fn exceeded_match_limits_are_resource_limits_with_the_wrapped_cause() {
    let molecule = smiles::read("CCCC", &Default::default()).unwrap().topology;
    let query = kekule_chem::smarts::parse_str("[#6:1]~[#6:2]", Default::default()).unwrap();
    let cause = TaggedQuery::new(&query)
        .unwrap()
        .find_matches(
            &PreparedTarget::new(Perceived::new(&molecule, &Perception::empty(&molecule)).unwrap()),
            SubstructureMatchOptions {
                max_search_states: 1,
                ..SubstructureMatchOptions::default()
            },
            TupleMode::All,
        )
        .unwrap_err();
    let limit = LimitExceeded::new(Resource::SearchStates, 1, 2);
    let error = matching("parameter \"b1\"", cause);
    assert_eq!(*error.kind(), ForceFieldErrorKind::Limit(limit));
    assert_eq!(
        error.to_string(),
        "Cannot match the SMIRKS pattern of parameter \"b1\"."
    );
    assert!(matches!(
        std::error::Error::source(&error)
            .unwrap()
            .downcast_ref::<ChemistryError>()
            .map(ChemistryError::kind),
        Some(ChemistryErrorKind::SubstructureLimit { .. })
    ));

    let zero = kekule_chem::smarts::parse_str("[C:0]", Default::default()).unwrap();
    let cause = TaggedQuery::new(&zero).unwrap_err();
    let error = matching("parameter \"b1\"", cause);
    assert_eq!(*error.kind(), ForceFieldErrorKind::ForceField);
    assert!(matches!(
        std::error::Error::source(&error)
            .unwrap()
            .downcast_ref::<ChemistryError>()
            .map(ChemistryError::kind),
        Some(ChemistryErrorKind::ZeroTag)
    ));
}

/// A model that must never be asked: library charges cover the molecule.
struct Unreachable;

impl ChargeModel for Unreachable {
    fn name(&self) -> kekule_chem::charges::ChargeModelName {
        kekule_chem::charges::ChargeModelName::from_static("test.unreachable")
    }

    fn charge(
        &self,
        _: Molecule<'_>,
    ) -> std::result::Result<
        kekule_chem::charges::MoleculeCharges,
        kekule_chem::diagnostics::ChemistryError,
    > {
        panic!("library charges must not invoke the model")
    }
}

#[test]
fn complete_library_charges_precede_the_model_partial_coverage_falls_back() {
    let ff = ForceField::rosemary().unwrap();
    let ion = smiles::read("[Na+]", &Default::default()).unwrap().topology;
    let ion = ion.molecule(0).unwrap();
    let assigned = ff.assign(ion).unwrap();
    let charges = ff
        .molecule_charges(ChargeMethod::Model(&Unreachable), ion, &assigned)
        .unwrap()
        .unwrap();
    assert_eq!(charges.charges, [1.0]);
    assert_eq!(charges.origin.model().as_str(), "openff.library");
    let methanol = smiles::read("[H]C([H])([H])O[H]", &Default::default())
        .unwrap()
        .topology;
    let methanol = methanol.molecule(0).unwrap();
    let mut modified = ff;
    let h = crate::openff::offxml::LibraryCharge {
        source: ParameterIdentity {
            id: "partial".into(),
            smirks: "[#1:1]".into(),
        },
        charges: vec![0.0],
    };
    modified.library.push(Rule {
        query: kekule_chem::smarts::parse_str(&h.source.smirks, Default::default()).unwrap(),
        parameter: h,
    });
    let assigned = modified.assign(methanol).unwrap();
    assert!(modified
        .library_charges(Perceived::new(&assigned.molecule, &assigned.perception).unwrap())
        .unwrap()
        .is_none());
    let error = modified
        .molecule_charges(ChargeMethod::LibraryOnly, methanol, &assigned)
        .unwrap_err();
    assert_eq!(*error.kind(), ForceFieldErrorKind::Charges);
}
