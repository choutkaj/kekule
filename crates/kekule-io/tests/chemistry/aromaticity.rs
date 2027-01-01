use kekule_chem::diagnostics::ChemistryErrorKind;
use kekule_chem::perception::aromaticity::{
    localize_aromatic_bonds, perceive_aromaticity, AromaticityModel, AromaticityOptions,
};
use kekule_chem::perception::rings::{perceive_rings, RingPerceptionOptions};
use kekule_chem::perception::valence::perceive_valence;
use kekule_chem::perception::Perception;
use kekule_chem::smiles;
use kekule_chem::stereo::cip::assign_cip_descriptors;
use kekule_core::diagnostics::Resource;
use kekule_core::molecule::{Atom, BondOrder, Element};
use kekule_core::topology::{Topology, TopologyEditor};

use crate::support::aromaticity_cases;

fn molecule(source: &str) -> Topology {
    smiles::read(source).unwrap()
}

#[test]
fn default_perception_matches_reference_aromaticity_regressions() {
    let mut failures = Vec::new();
    for case in aromaticity_cases() {
        let molecule = case.molecule();
        let perception = Perception::perceive(&molecule)
            .unwrap_or_else(|error| panic!("{}: {error}", case.label));
        let aromatic = |atom| {
            perception
                .aromaticity()
                .map(|aromaticity| aromaticity.atom_is_aromatic(atom))
                == Some(true)
        };
        let atoms = molecule
            .atom_indices()
            .filter(|&atom| aromatic(atom))
            .map(|atom| atom.index())
            .collect::<Vec<_>>();
        let mut nonaromatic_bonds = Vec::new();
        for (id, bond) in molecule.bonds() {
            let endpoints = (bond.a().index(), bond.b().index());
            let endpoints = (endpoints.0.min(endpoints.1), endpoints.0.max(endpoints.1));
            let both_aromatic = aromatic(bond.a()) && aromatic(bond.b());
            match perception
                .aromaticity()
                .map(|aromaticity| aromaticity.bond_is_aromatic(id))
                == Some(true)
            {
                true if !both_aromatic => failures.push(format!(
                    "{}: aromatic bond {endpoints:?} has a non-aromatic endpoint",
                    case.label
                )),
                false if both_aromatic => nonaromatic_bonds.push(endpoints),
                _ => {}
            }
        }
        nonaromatic_bonds.sort_unstable();
        if atoms != case.aromatic_atoms || nonaromatic_bonds != case.nonaromatic_bonds {
            failures.push(format!(
                "{}: aromatic atoms {atoms:?}, non-aromatic bonds {nonaromatic_bonds:?}; \
                 expected {:?} and {:?}",
                case.label, case.aromatic_atoms, case.nonaromatic_bonds
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

fn protonated_thiophene_with_inferred_hydrogen() -> Topology {
    let mut editor = TopologyEditor::new();
    let atoms = ["S", "C", "C", "C", "C"]
        .into_iter()
        .enumerate()
        .map(|(index, symbol)| {
            let mut atom = Atom::new(Element::from_symbol(symbol).unwrap());
            if index == 0 {
                atom = atom.with_formal_charge(1);
            }
            editor.add_atom(atom).unwrap()
        })
        .collect::<Vec<_>>();
    for (index, order) in [
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Single,
    ]
    .into_iter()
    .enumerate()
    {
        editor
            .add_bond(atoms[index], atoms[(index + 1) % atoms.len()], order)
            .unwrap();
    }
    editor.finish().unwrap().0
}

#[test]
fn standalone_aromaticity_uses_the_same_charged_hydrogen_rules_as_default_perception() {
    // RDKit 2026.03.3 perceives [SH+]1C=CC=C1 as five aromatic atoms and bonds.
    // This equivalent represented graph permits the sulfur hydrogen to be inferred.
    let standalone = protonated_thiophene_with_inferred_hydrogen();
    let represented = standalone.clone();
    let sulfur = standalone.atom_indices().next().unwrap();
    let complete = Perception::perceive(&standalone).unwrap();
    assert_eq!(
        complete
            .valence()
            .and_then(|valence| valence.inferred_hydrogen_count(sulfur)),
        Some(1)
    );
    assert!(standalone.atoms().all(|(atom, _)| complete
        .aromaticity()
        .map(|aromaticity| aromaticity.atom_is_aromatic(atom))
        == Some(true)));
    assert!(standalone.bonds().all(|(bond, _)| complete
        .aromaticity()
        .map(|aromaticity| aromaticity.bond_is_aromatic(bond))
        == Some(true)));

    let mut perception = Perception::empty(&standalone);
    perceive_aromaticity(&standalone, &mut perception, &AromaticityOptions::default()).unwrap();

    assert_eq!(perception.aromaticity(), complete.aromaticity());
    assert!(perception.valence().is_none());
    assert_eq!(standalone, represented);
}

#[test]
fn aromaticity_work_failures_restore_both_missing_and_installed_perception() {
    let unperceived = molecule("F[C@H](Cl)c1ccccc1-c1ccccc1");
    let missing = Perception::empty(&unperceived);
    let perceived = molecule("F[C@H](Cl)c1ccccc1-c1ccccc1");
    let mut installed = Perception::perceive(&perceived).unwrap();
    assign_cip_descriptors(&perceived, &mut installed).unwrap();
    for (original, original_perception) in [(unperceived, missing), (perceived, installed)] {
        let mut failures = 0;
        let mut successes = 0;
        // Exercise failures at successive stages, including after rings have
        // been installed and after aromaticity has replaced the old section.
        for max_total_work in (0..1_000).step_by(7) {
            let actual = original.clone();
            let mut perception = original_perception.clone();
            let options = AromaticityOptions {
                max_total_work,
                ..AromaticityOptions::default()
            };
            match perceive_aromaticity(&actual, &mut perception, &options) {
                Err(error) => {
                    assert!(
                        error
                            .to_string()
                            .starts_with("Aromaticity perception exceeded"),
                        "{error}"
                    );
                    assert!(matches!(
                        error.kind(),
                        ChemistryErrorKind::Limit(limit)
                            if limit.resource() == Resource::Work
                                && limit.limit() == max_total_work
                                && limit.observed() > max_total_work
                    ));
                    assert_eq!(perception, original_perception);
                    failures += 1;
                }
                Ok(()) => {
                    assert_eq!(
                        actual
                            .atoms()
                            .filter(|(id, _)| perception
                                .aromaticity()
                                .map(|aromaticity| aromaticity.atom_is_aromatic(*id))
                                == Some(true))
                            .count(),
                        12
                    );
                    assert_eq!(
                        actual
                            .bonds()
                            .filter(|(id, _)| perception
                                .aromaticity()
                                .map(|aromaticity| aromaticity.bond_is_aromatic(*id))
                                == Some(true))
                            .count(),
                        12
                    );
                    successes += 1;
                }
            }
            assert_eq!(actual, original, "represented chemistry changed");
        }
        assert!(failures > 0 && successes > 0);
    }
}

#[test]
fn installed_rings_skip_enumeration_limits_but_not_aromaticity_limits() {
    let actual = molecule("c1ccccc1");
    let mut perception = Perception::perceive(&actual).unwrap();
    let options = AromaticityOptions {
        ring_options: RingPerceptionOptions {
            max_atoms: 0,
            ..RingPerceptionOptions::default()
        },
        ..AromaticityOptions::default()
    };
    perceive_aromaticity(&actual, &mut perception, &options).unwrap();
    let before = perception.clone();
    assert!(matches!(
        perceive_aromaticity(
            &actual,
            &mut perception,
            &AromaticityOptions {
                max_total_work: 0,
                ..options
            },
        ).map_err(|error| (error.to_string(), error.kind().clone())),
        Err((message, ChemistryErrorKind::Limit(limit)))
            if message.starts_with("Aromaticity perception exceeded")
                && limit.resource() == Resource::Work && limit.limit() == 0
    ));
    assert_eq!(perception, before);
}

/// Aromatic atoms and aromatic bonds as sorted source indices.
fn aromatic_masks(
    molecule: &Topology,
    perception: &Perception,
) -> (Vec<usize>, Vec<(usize, usize)>) {
    let aromaticity = perception.aromaticity().unwrap();
    let atoms = molecule
        .atom_indices()
        .filter(|&atom| aromaticity.atom_is_aromatic(atom))
        .map(|atom| atom.index())
        .collect();
    let mut bonds = molecule
        .bonds()
        .filter(|&(id, _)| aromaticity.bond_is_aromatic(id))
        .map(|(_, bond)| {
            let (a, b) = (bond.a().index(), bond.b().index());
            (a.min(b), a.max(b))
        })
        .collect::<Vec<_>>();
    bonds.sort_unstable();
    (atoms, bonds)
}

/// The ring bonds of `molecule` between two of `atoms`, minus `except`.
fn ring_bonds_among(
    molecule: &Topology,
    perception: &Perception,
    atoms: &[usize],
    except: &[(usize, usize)],
) -> Vec<(usize, usize)> {
    let membership = perception.rings().unwrap().membership();
    let mut bonds = molecule
        .bonds()
        .filter(|&(id, _)| membership.bond_in_ring(id))
        .map(|(_, bond)| {
            let (a, b) = (bond.a().index(), bond.b().index());
            (a.min(b), a.max(b))
        })
        .filter(|(a, b)| atoms.contains(a) && atoms.contains(b) && !except.contains(&(*a, *b)))
        .collect::<Vec<_>>();
    bonds.sort_unstable();
    bonds
}

/// Label, SMILES, aromatic atoms, and non-aromatic ring bonds between them.
type FusedCase = (
    &'static str,
    &'static str,
    &'static [usize],
    &'static [(usize, usize)],
);

#[test]
fn fused_aromatic_systems_are_aromatic_whole() {
    // Each case lists its aromatic atoms and the ring bonds between two of
    // them that stay non-aromatic; every other ring bond between aromatic
    // atoms is aromatic, and no other bond is.
    let cases: &[FusedCase] = &[
        // Ten-electron perimeters whose rings are not aromatic alone: the
        // fusion bond is aromatic with the system (RDKit leaves it out).
        (
            "azulene",
            "C1=CC=C2C=CC=C2C=C1",
            &[0, 1, 2, 3, 4, 5, 6, 7, 8, 9],
            &[],
        ),
        (
            "cyclopenta[c]pyran",
            "C1=COC=C2C1=CC=C2",
            &[0, 1, 2, 3, 4, 5, 6, 7, 8],
            &[],
        ),
        (
            "pyrrolopyrimidine tautomer",
            "C1=C2C=CN=C2NC=N1",
            &[0, 1, 2, 3, 4, 5, 6, 7, 8],
            &[],
        ),
        // Isoalloxazine: the pyrazine and pyrimidinedione rings are aromatic
        // only together, or with the benzene ring.
        (
            "lumiflavin",
            "CC1=CC2=C(C=C1C)N(C3=NC(=O)NC(=O)C3=N2)C",
            &[1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 13, 14, 16, 17],
            &[],
        ),
        // Rings aromatic alone, as RDKit marks them.
        (
            "naphthalene",
            "C1=CC=C2C=CC=CC2=C1",
            &[0, 1, 2, 3, 4, 5, 6, 7, 8, 9],
            &[],
        ),
        (
            "indole",
            "C1=CC=C2C(=C1)C=CN2",
            &[0, 1, 2, 3, 4, 5, 6, 7, 8],
            &[],
        ),
        (
            "purine",
            "C1=C2C(=NC=N1)N=CN2",
            &[0, 1, 2, 3, 4, 5, 6, 7, 8],
            &[],
        ),
        (
            "guanine",
            "C1=NC2=C(N1)C(=O)NC(=N2)N",
            &[0, 1, 2, 3, 4, 5, 7, 8, 9],
            &[],
        ),
        (
            "caffeine",
            "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
            &[1, 2, 3, 4, 5, 6, 8, 9, 11],
            &[],
        ),
        // A bond outside every aromatic ring stays non-aromatic, between
        // aromatic atoms too.
        (
            "biphenylene",
            "C1=CC=C2C(=C1)C3=CC=CC=C32",
            &[0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11],
            &[(3, 11), (4, 6)],
        ),
        (
            "fluorene",
            "C1=CC=C2C(=C1)CC3=CC=CC=C32",
            &[0, 1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12],
            &[(3, 12)],
        ),
        // A fusion bond of an aromatic and a non-aromatic ring is aromatic
        // with the aromatic ring alone; the other ring's bonds are not.
        ("indane", "C1=CC=C2CCCC2=C1", &[0, 1, 2, 3, 7, 8], &[]),
        (
            "1,4-naphthoquinone",
            "C1=CC=C2C(=C1)C(=O)C=CC2=O",
            &[0, 1, 2, 3, 4, 5],
            &[],
        ),
        // An eight-electron perimeter is not aromatic.
        ("pentalene", "C1=CC2=CC=CC2=C1", &[], &[]),
    ];
    for &(label, source, atoms, except) in cases {
        let molecule = molecule(source);
        let perception = Perception::perceive(&molecule).unwrap();
        let expected = (
            atoms.to_vec(),
            ring_bonds_among(&molecule, &perception, atoms, except),
        );
        assert_eq!(aromatic_masks(&molecule, &perception), expected, "{label}");
    }

    // The MDL model marks only perimeters, as RDKit's does.
    let azulene = molecule("C1=CC=C2C=CC=C2C=C1");
    let mut perception = Perception::perceive(&azulene).unwrap();
    perceive_aromaticity(
        &azulene,
        &mut perception,
        &AromaticityOptions {
            model: AromaticityModel::Mdl,
            ..AromaticityOptions::default()
        },
    )
    .unwrap();
    let (atoms, bonds) = aromatic_masks(&azulene, &perception);
    assert_eq!(atoms, (0..10).collect::<Vec<_>>());
    assert_eq!(
        bonds,
        ring_bonds_among(&azulene, &perception, &atoms, &[(3, 7)])
    );
}

#[test]
fn a_depth_first_ring_basis_is_a_perception_warning() {
    // In a cage where every atom has four ring bonds, as in this K5 of
    // carbons, the smallest-ring search stops and depth-first cycles stand
    // in. Perception succeeds and says so.
    let carbon = Element::from_symbol("C").unwrap();
    let mut editor = TopologyEditor::new();
    let atoms = (0..5)
        .map(|_| editor.add_atom(Atom::new(carbon)).unwrap())
        .collect::<Vec<_>>();
    for (i, left) in atoms.iter().enumerate() {
        for right in &atoms[i + 1..] {
            editor.add_bond(*left, *right, BondOrder::Single).unwrap();
        }
    }
    let (cage, _) = editor.finish().unwrap();
    assert_eq!(
        Perception::perceive(&cage).unwrap().warnings(),
        [kekule_chem::perception::PerceptionWarning::RingBasisFallback]
    );

    let benzene = smiles::read("c1ccccc1").unwrap();
    assert!(Perception::perceive(&benzene)
        .unwrap()
        .warnings()
        .is_empty());

    // A topology holding both molecules reports the cage's warning once.
    let mut editor = TopologyEditor::new();
    editor.append(&cage).unwrap();
    editor.append(&benzene).unwrap();
    let (topology, _) = editor.finish().unwrap();
    assert_eq!(
        Perception::perceive(&topology).unwrap().warnings(),
        [kekule_chem::perception::PerceptionWarning::RingBasisFallback]
    );
}

#[test]
fn source_aromatic_bonds_count_once_whatever_order_they_hold() {
    // Localization alone orders source-aromatic bonds: a double bond another
    // step left on one, here two adjacent in benzene, counts as one unit and
    // gives way to a Kekule structure.
    let mut molecule = TopologyEditor::new();
    let atoms = (0..6)
        .map(|_| {
            let atom = Atom::new(Element::from_symbol("C").unwrap())
                .with_hydrogens(kekule_core::molecule::ImplicitHydrogens::Fixed(1));
            molecule.add_atom(atom).unwrap()
        })
        .collect::<Vec<_>>();
    let aromatic_bonds = (0..6)
        .map(|index| {
            let order = if index < 2 {
                BondOrder::Double
            } else {
                BondOrder::Single
            };
            molecule
                .add_bond(atoms[index], atoms[(index + 1) % 6], order)
                .unwrap()
        })
        .collect::<std::collections::BTreeSet<_>>();

    let orders = localize_aromatic_bonds(molecule.as_topology().unwrap(), &aromatic_bonds).unwrap();
    for (bond, order) in orders {
        molecule.set_bond_order(bond, order).unwrap();
    }

    for atom in atoms {
        let doubles = molecule
            .incident_bonds(atom)
            .into_iter()
            .flatten()
            .filter(|(_, bond)| bond.order() == BondOrder::Double)
            .count();
        assert_eq!(doubles, 1);
    }
}

#[test]
fn fused_ten_electron_system_marks_its_explicit_single_fusion_bond_aromatic() {
    let source = "On2c1-c(ccc2)ccn1";
    let read = smiles::read_record(source).expect("reads");
    let explicit_single_offset = source.find('-').expect("explicit single marker") + 1;
    let fusion_single = read
        .bond_offsets
        .iter()
        .position(|&offset| offset == explicit_single_offset)
        .map(|bond| kekule_core::topology::BondIndex::new(bond as u32))
        .expect("explicit fusion single mapping");
    let molecule = read.topology;
    assert_eq!(
        molecule.bond(fusion_single).unwrap().order(),
        BondOrder::Single
    );
    let mut perception = Perception::empty(&molecule);
    let valence = perceive_valence(&molecule, &mut perception, &Default::default());
    assert!(valence.is_ok(), "{valence:#?}");
    perceive_rings(
        &molecule,
        &mut perception,
        &RingPerceptionOptions::default(),
    )
    .expect("rings");

    perceive_aromaticity(&molecule, &mut perception, &AromaticityOptions::default())
        .expect("fused aromaticity");

    let fusion = molecule.bond(fusion_single).expect("fusion bond");
    // Represented chemistry keeps the single bond; the rings are aromatic
    // only together, and the fusion bond is aromatic with them.
    assert_eq!(fusion.order(), BondOrder::Single);
    assert_eq!(
        perception
            .aromaticity()
            .map(|aromaticity| aromaticity.bond_is_aromatic(fusion_single)),
        Some(true)
    );
    assert_eq!(
        molecule
            .atoms()
            .filter(|(atom_id, atom)| {
                atom.element().symbol() != "O"
                    && perception
                        .aromaticity()
                        .map(|aromaticity| aromaticity.atom_is_aromatic(*atom_id))
                        == Some(true)
            })
            .count(),
        9
    );
}
