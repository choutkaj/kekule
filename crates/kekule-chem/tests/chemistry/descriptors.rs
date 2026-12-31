//! Molecular formulas, masses, and rotatable bonds.
use kekule_chem::descriptors;
use kekule_chem::descriptors::{
    atomic_mass, average_mass, molecular_formula, monoisotopic_mass, RotatableBondOptions,
};
use kekule_chem::diagnostics::ChemistryErrorKind;
use kekule_chem::perception::{Perceived, Perception};
use kekule_chem::smiles;
use kekule_core::diagnostics::UnknownHydrogenCount;
use kekule_core::molecule::{Atom, BondOrder, Element, ImplicitHydrogens};
use kekule_core::topology::AtomIndex;
use kekule_core::topology::Topology;
use kekule_core::topology::TopologyEditor;

fn element(symbol: &str) -> Element {
    Element::from_symbol(symbol).expect("test element")
}

/// `molecule` with nothing perceived.
fn unperceived<'a>(molecule: &'a Topology, empty: &'a Perception) -> Perceived<'a> {
    Perceived::new(molecule, empty).unwrap()
}

fn read_smiles(source: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    let topology = smiles::read(source, &Default::default())?.topology;
    assert_eq!(topology.molecule_count(), 1, "{source}");
    Ok(topology)
}

#[test]
fn inferred_hydrogens_are_counted_or_the_formula_fails() {
    // An inferred count is never omitted: before perception the formula and
    // masses fail rather than describe methane as "C".
    let molecule = read_smiles("C").expect("methane parses");
    let empty = Perception::empty(&molecule);
    let unknown = Err(ChemistryErrorKind::UnknownHydrogenCount(
        UnknownHydrogenCount::new(AtomIndex::new(0)),
    ));
    assert_eq!(
        molecular_formula(unperceived(&molecule, &empty)).map_err(|error| error.kind().clone()),
        unknown
    );
    assert!(matches!(
        average_mass(unperceived(&molecule, &empty)).map_err(|error| error.kind().clone()),
        Err(ChemistryErrorKind::UnknownHydrogenCount(_))
    ));
    assert!(matches!(
        monoisotopic_mass(unperceived(&molecule, &empty)).map_err(|error| error.kind().clone()),
        Err(ChemistryErrorKind::UnknownHydrogenCount(_))
    ));

    let perception = Perception::of(&molecule).expect("methane perceives");
    assert_eq!(
        molecular_formula(Perceived::new(&molecule, &perception).unwrap())
            .expect("perceived formula")
            .to_string(),
        "CH4"
    );
}

#[test]
fn fixed_counts_need_no_perception_and_inferred_ones_do() {
    let fixed = Atom::new(element("C")).with_hydrogens(ImplicitHydrogens::Fixed(3));
    let mut graph = TopologyEditor::new();
    let fixed = graph.add_atom(fixed).expect("fixed carbon");
    let inferred = graph.add_atom(Atom::new(element("C"))).expect("carbon");
    graph
        .add_bond(fixed, inferred, BondOrder::Single)
        .expect("bond");
    let (molecule, _) = graph.finish().expect("ethane");

    let empty = Perception::empty(&molecule);
    assert_eq!(
        molecular_formula(unperceived(&molecule, &empty)).map_err(|error| error.kind().clone()),
        Err(ChemistryErrorKind::UnknownHydrogenCount(
            UnknownHydrogenCount::new(inferred)
        ))
    );
    let perception = Perception::of(&molecule).expect("ethane perceives");
    assert_eq!(
        molecular_formula(Perceived::new(&molecule, &perception).unwrap())
            .expect("complete formula")
            .to_string(),
        "C2H6"
    );
}

#[test]
fn no_carbon_formula_and_charge_are_reported_per_connected_entity() {
    let salt = smiles::read("[NH4+].[Cl-]", &Default::default())
        .expect("salt reads")
        .topology;
    let formulas = salt
        .molecules()
        .map(|component| {
            let component = component.to_topology().0;
            let empty = Perception::empty(&component);
            molecular_formula(unperceived(&component, &empty))
                .expect("component formula")
                .to_string()
        })
        .collect::<Vec<_>>();
    assert_eq!(formulas, vec!["H4N+", "Cl-"]);

    let ammonium = read_smiles("[NH4+]").expect("ammonium parses");
    assert_eq!(
        molecular_formula(unperceived(&ammonium, &Perception::empty(&ammonium)))
            .expect("formula")
            .to_string(),
        "H4N+"
    );

    let chloride = read_smiles("[Cl-]").expect("chloride parses");
    assert_eq!(
        molecular_formula(unperceived(&chloride, &Perception::empty(&chloride)))
            .expect("formula")
            .to_string(),
        "Cl-"
    );

    let iron = read_smiles("[Fe+2]").expect("iron ion parses");
    assert_eq!(
        molecular_formula(unperceived(&iron, &Perception::empty(&iron)))
            .expect("formula")
            .to_string(),
        "Fe+2"
    );
}

#[test]
fn average_and_monoisotopic_mass_use_pinned_tables() {
    let water = read_smiles("O").expect("water parses");
    let perception = Perception::of(&water).expect("water perceives");
    let water = Perceived::new(&water, &perception).unwrap();
    let average = average_mass(water).expect("average mass");
    let monoisotopic = monoisotopic_mass(water).expect("monoisotopic mass");
    assert!((average - 18.015).abs() < 1.0e-12);
    assert!((monoisotopic - 18.010_564_683_056).abs() < 1.0e-12);

    let carbon_13 = read_smiles("[13C]").expect("isotope parses");
    let empty = Perception::empty(&carbon_13);
    assert!(
        (monoisotopic_mass(unperceived(&carbon_13, &empty)).expect("isotope mass")
            - 13.003_354_835_34)
            .abs()
            < 1.0e-12
    );
}

#[test]
fn strict_detection_reports_valence_failures() {
    let molecule = read_smiles("C(C)(C)(C)(C)C").unwrap();
    let error = descriptors::rotatable_bonds(&molecule, RotatableBondOptions::STRICT).unwrap_err();
    assert!(matches!(
        error.kind(),
        ChemistryErrorKind::InvalidValence(_)
    ));
    // When resonance exclusions are disabled no chemical perception is needed.
    assert!(descriptors::rotatable_bonds(&molecule, RotatableBondOptions::GENERAL).is_ok());
}

#[test]
fn atomic_masses_are_neutral_and_do_not_require_a_molecule() {
    let carbon = element("C");
    assert_eq!(atomic_mass(carbon, Some(12)).unwrap(), 12.0);
    assert!((atomic_mass(carbon, Some(13)).unwrap() - 13.003_354_835).abs() < 1e-7);
    assert!(atomic_mass(carbon, Some(999)).is_none());
}

fn carbon() -> Atom {
    Atom::new(Element::from_symbol("C").expect("carbon should be available"))
}

fn perceive(molecule: &Topology) -> Result<Perception, Box<dyn std::error::Error>> {
    Ok(Perception::of(molecule)?)
}

#[test]
fn canonical_ranking_uses_current_hydrogen_counts_without_changing_declarations() {
    let mut builder = kekule_core::topology::TopologyEditor::new();
    let mut fixed = carbon();
    fixed = fixed.with_hydrogens(ImplicitHydrogens::Fixed(3));
    let fixed = builder.add_atom(fixed).expect("fixed carbon");
    let inferred = builder.add_atom(carbon()).expect("inferred carbon");
    builder
        .add_bond(fixed, inferred, BondOrder::Single)
        .expect("bond");
    let molecule = builder.finish().expect("connected graph").0;
    let unperceived = descriptors::canonical_atom_ranking(
        Perceived::new(&molecule, &Perception::empty(&molecule)).unwrap(),
    );
    assert_ne!(unperceived.rank_of(fixed), unperceived.rank_of(inferred));
    let perception = perceive(&molecule).expect("ethane-like graph perceives");

    assert_eq!(
        perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(fixed)),
        Some(0)
    );
    assert_eq!(
        perception
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(inferred)),
        Some(3)
    );
    let before = molecule.clone();
    let ranking =
        descriptors::canonical_atom_ranking(Perceived::new(&molecule, &perception).unwrap());
    assert_eq!(ranking.rank_of(fixed), ranking.rank_of(inferred));
    assert_eq!(molecule, before);
    assert_eq!(
        molecule.atom(fixed).unwrap().hydrogens(),
        ImplicitHydrogens::Fixed(3)
    );
    assert!(molecule.atom(inferred).unwrap().hydrogens().is_inferred());
}
