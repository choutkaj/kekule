//! Molecular formulas, masses, and rotatable bonds.
use kekule_chem::descriptors;
use kekule_chem::descriptors::{
    atomic_mass, average_mass, molecular_formula, monoisotopic_mass, RotatableBondOptions,
};
use kekule_chem::diagnostics::ChemistryErrorKind;
use kekule_chem::perception::{Perceived, Perception};
use kekule_chem::smiles;
use kekule_core::diagnostics::UnknownHydrogenCount;
use kekule_core::molecule::AtomRadical;
use kekule_core::molecule::{Atom, BondOrder, Element, ImplicitHydrogens};
use kekule_core::topology::AtomIndex;
use kekule_core::topology::Topology;
use kekule_core::topology::TopologyEditor;

fn element(symbol: &str) -> Element {
    Element::from_symbol(symbol).expect("test element")
}

fn read_smiles(source: &str) -> Result<Topology, Box<dyn std::error::Error>> {
    let topology = smiles::read(source)?;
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
        molecular_formula(&molecule, &empty).map_err(|error| error.kind().clone()),
        unknown
    );
    assert!(matches!(
        average_mass(&molecule, &empty).map_err(|error| error.kind().clone()),
        Err(ChemistryErrorKind::UnknownHydrogenCount(_))
    ));
    assert!(matches!(
        monoisotopic_mass(&molecule, &empty).map_err(|error| error.kind().clone()),
        Err(ChemistryErrorKind::UnknownHydrogenCount(_))
    ));

    let perception = Perception::perceive(&molecule).expect("methane perceives");
    assert_eq!(
        molecular_formula(&molecule, &perception)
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
        molecular_formula(&molecule, &empty).map_err(|error| error.kind().clone()),
        Err(ChemistryErrorKind::UnknownHydrogenCount(
            UnknownHydrogenCount::new(inferred)
        ))
    );
    let perception = Perception::perceive(&molecule).expect("ethane perceives");
    assert_eq!(
        molecular_formula(&molecule, &perception)
            .expect("complete formula")
            .to_string(),
        "C2H6"
    );
}

#[test]
fn no_carbon_formula_and_charge_are_reported_per_connected_entity() {
    let salt = smiles::read("[NH4+].[Cl-]").expect("salt reads");
    let formulas = salt
        .molecules()
        .map(|component| {
            let component = component.to_topology().0;
            let empty = Perception::empty(&component);
            molecular_formula(&component, &empty)
                .expect("component formula")
                .to_string()
        })
        .collect::<Vec<_>>();
    assert_eq!(formulas, vec!["H4N+", "Cl-"]);

    let ammonium = read_smiles("[NH4+]").expect("ammonium parses");
    assert_eq!(
        molecular_formula(&ammonium, &Perception::empty(&ammonium))
            .expect("formula")
            .to_string(),
        "H4N+"
    );

    let chloride = read_smiles("[Cl-]").expect("chloride parses");
    assert_eq!(
        molecular_formula(&chloride, &Perception::empty(&chloride))
            .expect("formula")
            .to_string(),
        "Cl-"
    );

    let iron = read_smiles("[Fe+2]").expect("iron ion parses");
    assert_eq!(
        molecular_formula(&iron, &Perception::empty(&iron))
            .expect("formula")
            .to_string(),
        "Fe+2"
    );
}

#[test]
fn average_and_monoisotopic_mass_use_pinned_tables() {
    let water = read_smiles("O").expect("water parses");
    let perception = Perception::perceive(&water).expect("water perceives");
    let water = Perceived::new(&water, &perception).unwrap();
    let average = average_mass(water.topology(), water.perception()).expect("average mass");
    let monoisotopic =
        monoisotopic_mass(water.topology(), water.perception()).expect("monoisotopic mass");
    assert!((average - 18.015).abs() < 1.0e-12);
    assert!((monoisotopic - 18.010_564_683_056).abs() < 1.0e-12);

    let carbon_13 = read_smiles("[13C]").expect("isotope parses");
    let empty = Perception::empty(&carbon_13);
    assert!(
        (monoisotopic_mass(&carbon_13, &empty).expect("isotope mass") - 13.003_354_835_34).abs()
            < 1.0e-12
    );
}

#[test]
fn strict_detection_reports_valence_failures() {
    let molecule = read_smiles("C(C)(C)(C)(C)C").unwrap();
    let error =
        descriptors::rotatable_bonds_with(&molecule, &RotatableBondOptions::STRICT).unwrap_err();
    assert!(matches!(
        error.kind(),
        ChemistryErrorKind::InvalidValence(_)
    ));
    // When resonance exclusions are disabled no chemical perception is needed.
    assert!(descriptors::rotatable_bonds_with(&molecule, &RotatableBondOptions::GENERAL).is_ok());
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
    Ok(Perception::perceive(molecule)?)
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
    let unperceived =
        descriptors::canonical_atom_ranking(&molecule, &Perception::empty(&molecule)).unwrap();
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
    let ranking = descriptors::canonical_atom_ranking(&molecule, &perception).unwrap();
    assert_eq!(ranking.rank_of(fixed), ranking.rank_of(inferred));
    assert_eq!(molecule, before);
    assert_eq!(
        molecule.atom(fixed).unwrap().hydrogens(),
        ImplicitHydrogens::Fixed(3)
    );
    assert!(molecule.atom(inferred).unwrap().hydrogens().is_inferred());
}

#[test]
fn hill_order_isotope_order_and_accessors_are_stable() {
    let mut graph = kekule_core::topology::TopologyEditor::new();
    let mut carbon_13_atom = Atom::new(element("C"));
    carbon_13_atom = carbon_13_atom.with_isotope(std::num::NonZeroU16::new(13));
    carbon_13_atom = carbon_13_atom.with_hydrogens(ImplicitHydrogens::Fixed(0));
    let mut carbon_12_atom = carbon_13_atom.clone();
    carbon_12_atom = carbon_12_atom.with_isotope(std::num::NonZeroU16::new(12));
    let carbon_13 = graph
        .add_atom(carbon_13_atom)
        .expect("atom identifier capacity");
    let oxygen = graph
        .add_atom(Atom::new(element("O")).with_hydrogens(ImplicitHydrogens::Fixed(0)))
        .expect("atom identifier capacity");
    let carbon = graph
        .add_atom(Atom::new(element("C")).with_hydrogens(ImplicitHydrogens::Fixed(0)))
        .expect("atom identifier capacity");
    let carbon_12 = graph
        .add_atom(carbon_12_atom)
        .expect("atom identifier capacity");
    graph
        .add_bond(carbon_13, oxygen, BondOrder::Single)
        .expect("first connecting bond");
    graph
        .add_bond(oxygen, carbon, BondOrder::Single)
        .expect("second connecting bond");
    graph
        .add_bond(carbon, carbon_12, BondOrder::Single)
        .expect("third connecting bond");
    let graph = graph.into_unchecked();
    let formula = molecular_formula(&graph, &Perception::empty(&graph)).expect("formula");

    assert_eq!(formula.to_string(), "C[12C][13C]O");
    assert_eq!(formula.count(element("C")), 3);
    assert_eq!(formula.unlabeled_count(element("C")), 1);
    assert_eq!(formula.isotope_count(element("C"), 13), 1);
    assert_eq!(
        formula.terms().collect::<Vec<_>>(),
        vec![
            (element("C"), None, 1),
            (element("C"), Some(12), 1),
            (element("C"), Some(13), 1),
            (element("O"), None, 1),
        ]
    );
}

#[test]
fn radicals_need_no_mass_correction_beyond_charge() {
    let mut graph = kekule_core::topology::TopologyEditor::new();
    let mut carbon = Atom::new(element("C"));
    carbon = carbon.with_radical(AtomRadical::new(1, Some(2)));
    carbon = carbon.with_hydrogens(ImplicitHydrogens::Fixed(0));
    graph.add_atom(carbon).expect("atom identifier capacity");
    let molecule = graph;
    let molecule = molecule.into_unchecked();
    assert_eq!(
        molecular_formula(&molecule, &Perception::empty(&molecule))
            .expect("formula")
            .to_string(),
        "C"
    );
    assert_eq!(
        monoisotopic_mass(&molecule, &Perception::empty(&molecule)).expect("radical mass"),
        12.0
    );
}

#[test]
fn unavailable_weights_and_isotopes_are_structured_errors() {
    let technetium = crate::support::read_smiles("[Tc]").expect("technetium parses");
    let error = average_mass(&technetium, &Perception::empty(&technetium))
        .expect_err("technetium has no standard atomic weight");
    assert!(matches!(
        error.kind(),
        ChemistryErrorKind::MissingStandardAtomicWeight {
            element: actual_element,
            ..
        } if *actual_element == element("Tc")
    ));
    let error = monoisotopic_mass(&technetium, &Perception::empty(&technetium))
        .expect_err("technetium has no natural isotope");
    assert!(matches!(
        error.kind(),
        ChemistryErrorKind::MissingNaturalIsotope {
            element: actual_element,
            ..
        } if *actual_element == element("Tc")
    ));

    let technetium_99 = crate::support::read_smiles("[99Tc]").expect("technetium isotope parses");
    let average = average_mass(&technetium_99, &Perception::empty(&technetium_99))
        .expect("labeled isotope has an AME mass");
    let monoisotopic = monoisotopic_mass(&technetium_99, &Perception::empty(&technetium_99))
        .expect("labeled isotope has an AME mass");
    assert_eq!(average, monoisotopic);
    assert!((average - 98.906_249_681).abs() < 1.0e-12);

    let mut graph = kekule_core::topology::TopologyEditor::new();
    let mut impossible = Atom::new(element("C"));
    impossible = impossible.with_isotope(std::num::NonZeroU16::new(999));
    graph
        .add_atom(impossible)
        .expect("atom identifier capacity");
    let graph = graph.into_unchecked();
    let error = monoisotopic_mass(&graph, &Perception::empty(&graph))
        .expect_err("carbon 999 has no AME mass");
    assert!(matches!(
        error.kind(),
        ChemistryErrorKind::UnknownIsotope {
            mass_number: 999,
            ..
        }
    ));
}

#[test]
fn empty_molecule_has_empty_formula_and_zero_masses() {
    let molecule = kekule_core::topology::TopologyEditor::new();
    let molecule = molecule.into_unchecked();
    let formula = molecular_formula(&molecule, &Perception::empty(&molecule)).expect("formula");
    assert!(formula.is_empty());
    assert_eq!(formula.to_string(), "");
    assert_eq!(
        average_mass(&molecule, &Perception::empty(&molecule)).expect("mass"),
        0.0
    );
    assert_eq!(
        monoisotopic_mass(&molecule, &Perception::empty(&molecule)).expect("mass"),
        0.0
    );
}

#[test]
fn descriptors_describe_one_molecule_of_a_topology() {
    // Aspirin, a sodium ion, and water, perceived together.
    let mixture = smiles::read("CC(=O)Oc1ccccc1C(=O)[O-].[Na+].O").unwrap();
    let perception = Perception::perceive(&mixture).unwrap();
    let molecules = mixture.molecules().collect::<Vec<_>>();
    // Each molecule matches the same molecule read alone.
    for (molecule, alone) in molecules
        .iter()
        .zip(["CC(=O)Oc1ccccc1C(=O)[O-]", "[Na+]", "O"])
    {
        let alone = smiles::read(alone).unwrap();
        let own = Perception::perceive(&alone).unwrap();
        assert_eq!(
            descriptors::molecular_formula(*molecule, &perception).unwrap(),
            descriptors::molecular_formula(&alone, &own).unwrap()
        );
        for (part, whole) in [
            (
                descriptors::average_mass(*molecule, &perception).unwrap(),
                descriptors::average_mass(&alone, &own).unwrap(),
            ),
            (
                descriptors::monoisotopic_mass(*molecule, &perception).unwrap(),
                descriptors::monoisotopic_mass(&alone, &own).unwrap(),
            ),
        ] {
            assert!((part - whole).abs() < 1e-9, "{part} != {whole}");
        }
    }
    assert_eq!(
        descriptors::molecular_formula(molecules[0], &perception)
            .unwrap()
            .to_string(),
        "C9H7O4-"
    );
    // The whole topology is still described by passing it.
    assert_eq!(
        descriptors::molecular_formula(&mixture, &perception)
            .unwrap()
            .to_string(),
        "C9H9NaO5"
    );
    // A molecule's perception must be its topology's.
    let other = smiles::read("CC(=O)Oc1ccccc1C(=O)[O-]").unwrap();
    let error = descriptors::average_mass(molecules[0], &Perception::perceive(&other).unwrap())
        .unwrap_err();
    assert!(matches!(
        error.kind(),
        ChemistryErrorKind::TopologyMismatch(_)
    ));
}
