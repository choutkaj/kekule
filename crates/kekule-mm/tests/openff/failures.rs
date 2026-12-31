//! Failures name every atom they concern, and the charge model's failures
//! keep its error as their source.

use kekule::smiles;
use kekule::topology::{AtomIndex, Topology};
use kekule_mm::openff::{ChargeMethod, ForceField};
use kekule_mm::ForceFieldErrorKind;

// Only water's bond and angle have parameters, so other molecules are left
// unassigned.
const WATER: &str = r#"<SMIRNOFF version="0.3" aromaticity_model="OEAroModel_MDL">
<Bonds version="0.4"><Bond smirks="[#8:1]-[#1:2]" id="water-bond" length="0.1*nanometer" k="100*kilojoule_per_mole/nanometer**2"/></Bonds>
<Angles version="0.3"><Angle smirks="[*:1]~[*:2]~[*:3]" id="any-angle" angle="90*degree" k="100*kilojoule_per_mole/radian**2"/></Angles>
<ProperTorsions version="0.4"/>
<vdW version="0.4"><Atom smirks="[*:1]" id="any-vdw" sigma="0.3*nanometer" epsilon="0.1*kilojoule_per_mole"/></vdW>
<Electrostatics version="0.4" scale14="0.8333333333"/>
</SMIRNOFF>"#;

fn molecule(text: &str) -> Topology {
    smiles::read(text, &Default::default()).unwrap().topology
}

fn ids(indices: &[u32]) -> Vec<AtomIndex> {
    indices.iter().map(|&i| AtomIndex::new(i)).collect()
}

#[test]
fn charge_model_failures_keep_the_models_error_as_their_source() {
    use kekule::diagnostics::ChemistryError;

    let ash = kekule_nagl::NaglModel::ash().unwrap();
    let ff = ForceField::from_offxml(WATER).unwrap();
    // H0 Mg1 O2 Mg3 H4
    let magnesium = molecule("[H][Mg]O[Mg][H]");
    let error = ff.parameterize_partially(magnesium, &ash).unwrap_err();
    assert_eq!(*error.kind(), ForceFieldErrorKind::Charges);
    assert!(error.atoms().is_empty());
    assert_eq!(
        error.to_string(),
        "Cannot parameterize molecule 0. The charge model \"openff.nagl\" cannot \
         charge the molecule."
    );
    let charges = std::error::Error::source(&error).unwrap();
    assert!(charges.downcast_ref::<ChemistryError>().is_some());
    let nagl = std::error::Error::source(charges)
        .unwrap()
        .downcast_ref::<kekule_nagl::NaglError>()
        .unwrap();
    assert_eq!(nagl.atoms(), ids(&[1, 3]));
    assert_eq!(
        nagl.to_string(),
        "The NAGL model does not support element Mg of atoms 1 and 3."
    );
}

#[test]
fn system_failures_name_atoms_of_the_failing_molecule() {
    // H0 O1 H2, then H3 Mg4 H5.
    let topology = crate::combined(&[&molecule("[H]O[H]"), &molecule("[H][Mg][H]")]);
    let ash = kekule_nagl::NaglModel::ash().unwrap();
    let error = ForceField::rosemary()
        .unwrap()
        .parameterize(topology, &ash)
        .unwrap_err();
    assert_eq!(error.molecule(), Some(1));
    assert!(error.atoms().contains(&AtomIndex::new(4)), "{error}");
}

#[test]
fn unassigned_interactions_name_all_their_atoms() {
    let ff = ForceField::from_offxml(WATER).unwrap();
    // H0 C1 H2 H3 O4 H5: three C-H bonds and C-O lack parameters; O-H has one.
    let methanol = molecule("[H]C([H])([H])O[H]");
    let error = ff
        .parameterize(methanol.clone(), ChargeMethod::LibraryOnly)
        .unwrap_err();
    assert_eq!(*error.kind(), ForceFieldErrorKind::Unparameterized);
    assert_eq!(error.atoms(), ids(&[0, 1, 2, 3, 4]));
    assert_eq!(error.molecule(), Some(0));
    assert_eq!(
        error.to_string(),
        "Cannot parameterize molecule 0. 4 bonds have no bond parameter. The first involves \
         atoms 0 and 1."
    );
    // Labels list the same interactions beside those with a rule.
    let labels = ff.label_molecule(methanol.molecule(0).unwrap()).unwrap();
    let unassigned = labels.unassigned;
    let pairs = [[0, 1], [1, 2], [1, 3], [1, 4]].map(|pair| pair.map(AtomIndex::new));
    assert_eq!(unassigned.bonds, pairs);
    assert_eq!(
        labels.bonds.keys().collect::<Vec<_>>(),
        [&[4, 5].map(AtomIndex::new)]
    );
    assert_eq!((labels.angles.len(), unassigned.angles.len()), (7, 0));
    let torsions = [[0, 1, 4, 5], [2, 1, 4, 5], [3, 1, 4, 5]];
    let torsions = torsions.map(|atoms| atoms.map(AtomIndex::new));
    assert_eq!(unassigned.proper_torsions, torsions);
    assert!(unassigned.vdw.is_empty() && !unassigned.is_empty());
}

/// The texts of `error`'s `source()` chain, outermost first.
fn causes(error: &(dyn std::error::Error + 'static)) -> Vec<String> {
    std::iter::successors(error.source(), |cause| cause.source())
        .map(ToString::to_string)
        .collect()
}

#[test]
fn an_unsupported_molecule_keeps_the_preparation_failures_causes() {
    use kekule::perception::{prepare, PreparationPolicy};
    use kekule::topology::RepeatedSeparation;

    let ff = ForceField::rosemary().unwrap();
    for text in ["COC", "[H]C([H])([H])[C]([H])[H]"] {
        let topology = molecule(text);
        let error = ff
            .label_molecule(topology.molecule(0).unwrap())
            .unwrap_err();
        assert_eq!(*error.kind(), ForceFieldErrorKind::UnsupportedMolecule);
        // The failure displays the preparation failure transparently, so its
        // `source()` chain is that failure's own: no cause, as before.
        let policy = PreparationPolicy {
            pnictogen_separation: Some(RepeatedSeparation::LikeRdkit),
            radicals_rejected: true,
            ..PreparationPolicy::default()
        };
        let preparation = prepare(topology.molecule(0).unwrap(), policy).unwrap_err();
        assert_eq!(error.to_string(), preparation.to_string());
        assert_eq!(causes(&error), causes(&preparation), "{text}");
        assert!(causes(&error).is_empty(), "{text}");
    }
}

#[test]
fn implicit_hydrogens_and_radicals_name_their_atoms() {
    let ff = ForceField::rosemary().unwrap();
    // C0 O1 C2: both carbons have implicit hydrogens.
    let error = ff
        .label_molecule(molecule("COC").molecule(0).unwrap())
        .unwrap_err();
    assert_eq!(*error.kind(), ForceFieldErrorKind::UnsupportedMolecule);
    assert_eq!(error.atoms(), ids(&[0, 2]));
    assert_eq!(error.molecule(), None);
    assert_eq!(
        error.to_string(),
        "Atoms 0 and 2 have implicit hydrogens. Add them as explicit atoms."
    );
    // The preparation failure displays transparently and has no cause.
    assert!(std::error::Error::source(&error).is_none());
    // H0 C1 H2 H3 C4 H5 H6: C4 is a radical.
    let error = ff
        .label_molecule(molecule("[H]C([H])([H])[C]([H])[H]").molecule(0).unwrap())
        .unwrap_err();
    assert_eq!(*error.kind(), ForceFieldErrorKind::UnsupportedMolecule);
    assert_eq!(error.atoms(), ids(&[4]), "{error}");
}

#[test]
fn failures_without_particular_atoms_name_none() {
    let error = ForceField::from_offxml("<SMIRNOFF").unwrap_err();
    assert!(error.atoms().is_empty());
    let mut water = molecule("O");
    let perception = kekule::perception::Perception::of(&water).unwrap();
    kekule::hydrogens::add_hydrogens(&mut water, &perception, Default::default()).unwrap();
    let error = ForceField::from_offxml(WATER)
        .unwrap()
        .parameterize(water, ChargeMethod::LibraryOnly)
        .unwrap_err();
    assert_eq!(*error.kind(), ForceFieldErrorKind::Charges);
    assert!(error.atoms().is_empty());
}
