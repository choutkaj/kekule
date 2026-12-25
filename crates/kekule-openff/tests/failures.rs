//! Failures name every atom they concern, including the charge model's
//! failures, which keep their kind and detail.

use kekule::molecule::{AtomId, Molecule};
use kekule::smiles;
use kekule_openff::{ChargeMethod, ErrorKind, ForceField};

// Only water's bond and angle have parameters, so other molecules are left
// unassigned.
const WATER: &str = r#"<SMIRNOFF version="0.3" aromaticity_model="OEAroModel_MDL">
<Bonds version="0.4"><Bond smirks="[#8:1]-[#1:2]" id="water-bond" length="0.1*nanometer" k="100*kilojoule_per_mole/nanometer**2"/></Bonds>
<Angles version="0.3"><Angle smirks="[*:1]~[*:2]~[*:3]" id="any-angle" angle="90*degree" k="100*kilojoule_per_mole/radian**2"/></Angles>
<ProperTorsions version="0.4"/>
<vdW version="0.4"><Atom smirks="[*:1]" id="any-vdw" sigma="0.3*nanometer" epsilon="0.1*kilojoule_per_mole"/></vdW>
<Electrostatics version="0.4" scale14="0.8333333333"/>
</SMIRNOFF>"#;

fn molecule(text: &str) -> Molecule {
    smiles::to_molecules(text).unwrap().remove(0)
}

fn ids(indices: &[u32]) -> Vec<AtomId> {
    indices.iter().map(|&i| AtomId::new(i)).collect()
}

#[test]
#[cfg(feature = "ash")]
fn charge_model_failures_keep_their_kind_detail_and_atoms() {
    let ash = kekule_nagl::NaglModel::ash().unwrap();
    // H0 Mg1 O2 Mg3 H4
    let magnesium = molecule("[H][Mg]O[Mg][H]");
    let nagl = ash.assign_charges(&magnesium).unwrap_err();
    let error = kekule_openff::Error::from(nagl.clone());
    assert_eq!(error.kind(), ErrorKind::UnsupportedMolecule);
    assert_eq!(error.atoms(), ids(&[1, 3]));
    assert_eq!(error.to_string(), nagl.to_string());
    assert_eq!(
        error.to_string(),
        "The NAGL model does not support element Mg of atoms 1 and 3."
    );
    assert!(error.path().is_none() && error.get_ref().is_none());
    // A file failure keeps its path and its I/O source.
    let directory = std::env::temp_dir().join("kekule-openff-no-such-bundle");
    let nagl = kekule_nagl::NaglModel::load(&directory).unwrap_err();
    let error = kekule_openff::Error::from(nagl.clone());
    assert_eq!(error.kind(), ErrorKind::Io);
    assert_eq!(error.path(), nagl.path());
    assert_eq!(error.to_string(), nagl.to_string());
    assert!(error
        .get_ref()
        .unwrap()
        .downcast_ref::<std::io::Error>()
        .is_some());
    assert_eq!(
        kekule::diagnostics::ErrorChain::new(&error).to_string(),
        kekule::diagnostics::ErrorChain::new(&nagl).to_string()
    );
}

#[test]
#[cfg(feature = "ash")]
fn system_failures_name_atoms_of_the_failing_definition() {
    use kekule::topology::TopologyBuilder;
    use std::sync::Arc;

    let mut builder = TopologyBuilder::new();
    let water = builder
        .add_molecule_definition(molecule("[H]O[H]"))
        .unwrap();
    let magnesium = builder
        .add_molecule_definition(molecule("[H][Mg][H]"))
        .unwrap();
    builder.add_instance(water).unwrap();
    builder.add_instance(magnesium).unwrap();
    let topology = Arc::new(builder.build().unwrap());
    let ash = kekule_nagl::NaglModel::ash().unwrap();
    let error = ForceField::rosemary()
        .unwrap()
        .parameterize(topology, &ash)
        .unwrap_err();
    assert_eq!(error.definition(), Some(magnesium));
    assert!(error.atoms().contains(&AtomId::new(1)), "{error}");
}

#[test]
fn unassigned_interactions_name_all_their_atoms() {
    let ff = ForceField::from_offxml(WATER).unwrap();
    // H0 C1 H2 H3 O4 H5: three C-H bonds and C-O lack parameters; O-H has one.
    let methanol = molecule("[H]C([H])([H])O[H]");
    let error = ff
        .parameterize_molecule(methanol.clone(), ChargeMethod::LibraryOnly)
        .unwrap_err();
    assert_eq!(error.kind(), ErrorKind::Unparameterized);
    assert_eq!(error.atoms(), ids(&[0, 1, 2, 3, 4]));
    assert_eq!(
        error.detail(),
        "4 bonds have no bond parameter. The first involves atoms 0 and 1."
    );
    // Labels list the same interactions beside those with a rule.
    let labels = ff.label_molecule(&methanol).unwrap();
    let unassigned = labels.unassigned();
    let pairs = [[0, 1], [1, 2], [1, 3], [1, 4]].map(|pair| pair.map(AtomId::new));
    assert_eq!(unassigned.bonds(), pairs);
    assert_eq!(
        labels.bonds().keys().collect::<Vec<_>>(),
        [&[4, 5].map(AtomId::new)]
    );
    assert_eq!((labels.angles().len(), unassigned.angles().len()), (7, 0));
    let torsions = [[0, 1, 4, 5], [2, 1, 4, 5], [3, 1, 4, 5]];
    let torsions = torsions.map(|atoms| atoms.map(AtomId::new));
    assert_eq!(unassigned.proper_torsions(), torsions);
    assert!(unassigned.vdw().is_empty() && !unassigned.is_empty());
}

#[test]
fn implicit_hydrogens_and_radicals_name_their_atoms() {
    let ff = ForceField::rosemary().unwrap();
    // C0 O1 C2: both carbons have implicit hydrogens.
    let error = ff.label_molecule(&molecule("COC")).unwrap_err();
    assert_eq!(error.kind(), ErrorKind::UnsupportedMolecule);
    assert_eq!(error.atoms(), ids(&[0, 2]));
    assert_eq!(
        error.detail(),
        "Atoms 0 and 2 have implicit hydrogens. Add them as explicit atoms."
    );
    // H0 C1 H2 H3 C4 H5 H6: C4 is a radical.
    let error = ff
        .label_molecule(&molecule("[H]C([H])([H])[C]([H])[H]"))
        .unwrap_err();
    assert_eq!(error.kind(), ErrorKind::UnsupportedMolecule);
    assert_eq!(error.atoms(), ids(&[4]), "{error}");
}

#[test]
fn failures_without_particular_atoms_name_none() {
    let error = ForceField::from_offxml("<SMIRNOFF").unwrap_err();
    assert!(error.atoms().is_empty());
    let mut water = molecule("O");
    water.perceive().unwrap();
    water.add_hydrogens(Default::default()).unwrap();
    let error = ForceField::from_offxml(WATER)
        .unwrap()
        .parameterize_molecule(water, ChargeMethod::LibraryOnly)
        .unwrap_err();
    assert_eq!(error.kind(), ErrorKind::Charges);
    assert!(error.atoms().is_empty());
}
