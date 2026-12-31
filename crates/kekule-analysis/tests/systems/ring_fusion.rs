//! Fusing ring fragments onto bonds of placement drafts.
use crate::settling::Draft;
use kekule_analysis::build::fragment;
use kekule_analysis::build::fragments;
use kekule_analysis::build::placement::{
    ideal_bond_length, AttachmentSite, FragmentKind, Placement,
};
use kekule_analysis::diagnostics::AnalysisErrorKind;
use kekule_chem::perception::{Perceived, Perception};
use kekule_chem::smiles::{self, SmilesWriteOptions};
use kekule_core::math::{Point3, Vector3};
use kekule_core::molecule::{BondOrder, ImplicitHydrogens};
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::{AtomIndex, BondIndex, PrunedStereo, Topology, TopologyEditor};
use kekule_core::units::Length;
use std::collections::{BTreeMap, BTreeSet};

/// A draft holding the library fragment `name` alone, with its hydrogens.
fn placed(name: &str) -> Draft {
    let mut editor = Draft::new();
    editor
        .placement()
        .place_fragment(fragment(name).unwrap(), Point3::origin())
        .unwrap();
    editor
}

fn is_heavy(editor: &Draft, atom: AtomIndex) -> bool {
    editor
        .topology()
        .atom(atom)
        .unwrap()
        .element()
        .atomic_number()
        != 1
}

/// The draft's bonds between two heavy atoms, in handle order.
fn heavy_bonds(editor: &Draft) -> Vec<BondIndex> {
    editor
        .topology()
        .bonds()
        .filter(|(_, bond)| is_heavy(editor, bond.a()) && is_heavy(editor, bond.b()))
        .map(|(id, _)| id)
        .collect()
}

/// The first bond between two heavy atoms.
fn heavy_bond(editor: &Draft) -> BondIndex {
    heavy_bonds(editor)[0]
}

fn point(editor: &Draft, atom: AtomIndex) -> Point3 {
    editor
        .position(atom)
        .unwrap()
        .scaled(Length::from_nm(1.0).as_angstrom())
}

/// The torsion of four points, in degrees.
fn torsion([a, b, c, d]: [Point3; 4]) -> f64 {
    let (b1, b2, b3) = (b - a, c - b, d - c);
    let (n1, n2) = (b1.cross(b2), b2.cross(b3));
    n1.cross(b2 / b2.norm())
        .dot(n2)
        .atan2(n1.dot(n2))
        .to_degrees()
}

/// The position of the atom at dense `index`, in Ă….
fn angstroms(structure: &Structure, index: usize) -> Point3 {
    structure
        .positions()
        .get(index)
        .unwrap()
        .scaled(Length::from_nm(1.0).as_angstrom())
}

/// The canonical SMILES of the one molecule of `structure`, with its
/// hydrogens implicit.
fn canonical(structure: &Structure) -> String {
    assert_eq!(structure.topology().molecule_count(), 1);
    let (mut molecule, perception) = perceived_molecule(structure);
    kekule_chem::hydrogens::remove_hydrogens(&mut molecule, &perception).unwrap();
    let perception = Perception::of(&molecule).unwrap();
    let perceived = Perceived::new(&molecule, &perception).unwrap();
    smiles::write(perceived, SmilesWriteOptions::canonical())
        .map(|(text, _)| text)
        .unwrap()
}

fn canonical_of(text: &str) -> String {
    let molecule = smiles::read(text, &Default::default()).unwrap().topology;
    let perception = Perception::of(&molecule).unwrap();
    let perceived = Perceived::new(&molecule, &perception).unwrap();
    smiles::write(perceived, SmilesWriteOptions::canonical())
        .map(|(text, _)| text)
        .unwrap()
}

/// The topology of `structure`, whose one molecule it is, and its
/// perception.
fn perceived_molecule(structure: &Structure) -> (Topology, Perception) {
    assert_eq!(structure.topology().molecule_count(), 1);
    let molecule = structure.topology().clone();
    let perception = Perception::of(&molecule).unwrap();
    (molecule, perception)
}

/// The sizes of the perceived rings and the number of aromatic atoms.
fn rings_and_aromatic_atoms(structure: &Structure) -> (Vec<usize>, usize) {
    let (molecule, perception) = perceived_molecule(structure);
    let mut sizes = perception
        .rings()
        .unwrap()
        .ring_set()
        .unwrap()
        .rings()
        .iter()
        .map(|ring| ring.atoms().len())
        .collect::<Vec<_>>();
    sizes.sort_unstable();
    let aromaticity = perception.aromaticity().unwrap();
    let aromatic = molecule
        .atom_ids()
        .filter(|atom| aromaticity.atom_is_aromatic(*atom))
        .count();
    (sizes, aromatic)
}

/// Bond lengths lie within 85 % to 112 % of an ideal single bond's, and atoms
/// three or more bonds apart keep 2.3 Ă… from each other between heavy atoms and
/// 1.6 Ă… otherwise; unrelaxed bay hydrogens, as in phenanthrene, come to 1.75 Ă….
fn assert_sensible_geometry(structure: &Structure, label: &str) {
    let topology = structure.topology();
    let points = (0..structure.atom_count())
        .map(|index| angstroms(structure, index))
        .collect::<Vec<_>>();
    let mut neighbors = BTreeMap::<usize, BTreeSet<usize>>::new();
    for (_, bond) in topology.bonds() {
        let [a, b] = [bond.a(), bond.b()].map(|atom| atom.index());
        let length = (points[a] - points[b]).norm();
        let [first, second] =
            [bond.a(), bond.b()].map(|atom| topology.atom(atom).unwrap().element());
        let single = ideal_bond_length(first, second, BondOrder::Single)
            .unwrap()
            .as_angstrom();
        let ratio = length / single;
        assert!(
            (0.85..1.12).contains(&ratio),
            "{label}: bond {a}-{b} is {length:.3} A"
        );
        neighbors.entry(a).or_default().insert(b);
        neighbors.entry(b).or_default().insert(a);
    }
    let heavy = topology
        .atoms()
        .map(|(_, atom)| atom.element().atomic_number() != 1)
        .collect::<Vec<_>>();
    let near = |atom: usize| {
        let mut seen = BTreeSet::from([atom]);
        for _ in 0..2 {
            let next = seen
                .iter()
                .flat_map(|atom| neighbors.get(atom).into_iter().flatten().copied())
                .collect::<Vec<_>>();
            seen.extend(next);
        }
        seen
    };
    for a in 0..points.len() {
        let close = near(a);
        for b in a + 1..points.len() {
            if !close.contains(&b) {
                let found = (points[a] - points[b]).norm();
                let limit = if heavy[a] && heavy[b] { 2.3 } else { 1.6 };
                assert!(
                    found > limit,
                    "{label}: atoms {a} and {b} are {found:.2} A apart"
                );
            }
        }
    }
}

/// The largest distance of a heavy atom from the plane through the first
/// three heavy atoms, in Ă….
fn heavy_atoms_off_plane(structure: &Structure) -> f64 {
    let points = structure
        .topology()
        .atoms()
        .filter(|(_, atom)| atom.element().atomic_number() != 1)
        .map(|(id, _)| angstroms(structure, id.index()))
        .collect::<Vec<_>>();
    let normal = (points[1] - points[0]).cross(points[2] - points[0]);
    let normal = normal / normal.norm();
    points
        .iter()
        .map(|point| (*point - points[0]).dot(normal).abs())
        .fold(0.0, f64::max)
}

/// A draft's atoms (element, hydrogen declaration, position, name), bonds
/// (dense atoms and order), and represented stereo once published, with the
/// stereo the draft pruned.
type Snapshot = (
    Vec<(u8, String, Point3, Option<String>)>,
    Vec<(usize, usize, String)>,
    Vec<String>,
    Vec<PrunedStereo>,
);

fn snapshot(editor: Draft) -> Snapshot {
    let pruned = editor.topology().pruned_stereo();
    let structure = editor.finish();
    let topology = structure.topology();
    let atoms = topology
        .atoms()
        .map(|(id, atom)| {
            (
                atom.element().atomic_number(),
                format!("{:?}", atom.hydrogens()),
                angstroms(&structure, id.index()),
                topology.label_atom_name(id).map(str::to_owned),
            )
        })
        .collect();
    let bonds = topology
        .bonds()
        .map(|(_, bond)| {
            (
                bond.a().index(),
                bond.b().index(),
                format!("{:?}", bond.order()),
            )
        })
        .collect();
    let stereo = topology
        .stereo_elements()
        .map(|(_, element)| format!("{element:?}"))
        .collect();
    (atoms, bonds, stereo, pruned)
}

/// A draft of the molecule `text` with its atoms at `points`, in nm, in
/// SMILES order.
fn drafted(text: &str, points: &[Point3]) -> Draft {
    let topology = smiles::read(text, &Default::default()).unwrap().topology;
    assert_eq!(topology.atom_count(), points.len());
    Draft::of(&Structure::new(topology, Positions::from_nm(points.to_vec()).unwrap()).unwrap())
}

/// The point bonded to `c` at `length` with the angle `b`â€“`c`â€“new and the
/// torsion `a`â€“`b`â€“`c`â€“new, in degrees.
fn bonded_point(a: Point3, b: Point3, c: Point3, length: f64, angle: f64, torsion: f64) -> Point3 {
    let bc = (c - b) / (c - b).norm();
    let normal = (b - a).cross(bc);
    let normal = normal / normal.norm();
    let across = normal.cross(bc);
    let (angle, torsion) = (angle.to_radians(), torsion.to_radians());
    c + bc * (-length * angle.cos())
        + across * (length * angle.sin() * torsion.cos())
        + normal * (length * angle.sin() * torsion.sin())
}

/// The ethylene of 2-butene in the xy plane, its methyls on one side
/// (`cis`) or opposite, in SMILES atom order.
fn butene(cis: bool) -> Draft {
    let (text, y) = if cis {
        (r"C/C=C\C", 0.13)
    } else {
        ("C/C=C/C", -0.13)
    };
    drafted(
        text,
        &[
            Point3::new(-0.075, 0.13, 0.0),
            Point3::origin(),
            Point3::new(0.134, 0.0, 0.0),
            Point3::new(0.209, y, 0.0),
        ],
    )
}

/// The draft's double bond.
fn double_bond(editor: &Draft) -> BondIndex {
    editor
        .topology()
        .bonds()
        .find(|(_, bond)| bond.order() == BondOrder::Double)
        .unwrap()
        .0
}

/// The bond between the atoms named `first` and `second`.
fn named_bond(editor: &Draft, first: &str, second: &str) -> BondIndex {
    let topology = editor.topology();
    let name = |atom: AtomIndex| topology.label_atom_name(atom).unwrap().to_owned();
    topology
        .bonds()
        .find(|(_, bond)| {
            let names = [name(bond.a()), name(bond.b())];
            names == [first, second] || names == [second, first]
        })
        .unwrap()
        .0
}

#[test]
fn benzene_fused_on_any_benzene_bond_gives_naphthalene() {
    let benzene = fragment("benzene").unwrap();
    let source = placed("benzene");
    let bonds = heavy_bonds(&source);
    assert_eq!(bonds.len(), 6);
    let orders = bonds
        .iter()
        .map(|bond| format!("{:?}", source.topology().bond(*bond).unwrap().order()))
        .collect::<BTreeSet<_>>();
    // Both KekulĂ© orders of the target bond are covered.
    assert_eq!(orders.len(), 2);
    for bond in bonds {
        let mut editor = source.clone();
        let fused = editor.placement().fuse_fragment(bond, benzene).unwrap();
        // Four carbons and their four hydrogens are new; each target carbon
        // gives up its hydrogen.
        assert_eq!(fused.atoms.len(), 8);
        assert_eq!(fused.removed_hydrogens.len(), 2);
        assert_eq!(fused.bond, bond);
        let target = editor.topology().bond(bond).unwrap();
        let merged = fused.fused_atoms.map(|(_, atom)| atom);
        assert_eq!(
            BTreeSet::from(merged),
            BTreeSet::from([target.a(), target.b()])
        );
        for hydrogen in &fused.removed_hydrogens {
            assert!(editor.topology().atom(*hydrogen).is_none());
        }
        let structure = editor.finish();
        assert_eq!(structure.atom_count(), 18);
        assert_eq!(canonical(&structure), canonical_of("c1ccc2ccccc2c1"));
        assert_eq!(rings_and_aromatic_atoms(&structure), (vec![6, 6], 10));
        assert_sensible_geometry(&structure, "naphthalene");
        // In the plane of the first ring, on the side away from it.
        assert!(heavy_atoms_off_plane(&structure) < 0.05);
    }
}

#[test]
fn cyclopentadiene_fused_on_any_benzene_bond_gives_indene() {
    let cyclopentadiene = fragment("cyclopentadiene").unwrap();
    // The fusion bond is the C1=C2 double bond, next to the CH2.
    let fusion = cyclopentadiene
        .topology()
        .bond(cyclopentadiene.fusion_bond().unwrap())
        .unwrap();
    assert_eq!(fusion.order(), BondOrder::Double);
    let source = placed("benzene");
    for bond in heavy_bonds(&source) {
        let mut editor = source.clone();
        let fused = editor
            .placement()
            .fuse_fragment(bond, cyclopentadiene)
            .unwrap();
        // Three carbons and their four hydrogens are new; each target carbon
        // gives up its hydrogen.
        assert_eq!(fused.atoms.len(), 7);
        assert_eq!(fused.removed_hydrogens.len(), 2);
        let structure = editor.finish();
        assert_eq!(structure.atom_count(), 17);
        assert_eq!(canonical(&structure), canonical_of("C1C=Cc2ccccc21"));
        assert_eq!(rings_and_aromatic_atoms(&structure), (vec![5, 6], 6));
        // C9H8: one saturated CH2, six CH, and the two fused carbons bare.
        let (molecule, _) = perceived_molecule(&structure);
        let hydrogens = |atom| {
            molecule
                .neighbors(atom)
                .unwrap()
                .filter(|n| molecule.atom(*n).unwrap().element().atomic_number() == 1)
                .count()
        };
        let carbons = molecule
            .atoms()
            .filter(|(_, atom)| atom.element().atomic_number() == 6)
            .map(|(id, _)| id)
            .collect::<Vec<_>>();
        let mut counts = carbons.iter().map(|c| hydrogens(*c)).collect::<Vec<_>>();
        counts.sort_unstable();
        assert_eq!(counts, [0, 0, 1, 1, 1, 1, 1, 1, 2]);
        let methylene = carbons.iter().find(|c| hydrogens(**c) == 2).unwrap();
        assert!(molecule
            .incident_bonds(*methylene)
            .unwrap()
            .all(|(_, bond)| bond.order() == BondOrder::Single));
        assert_sensible_geometry(&structure, "indene");
        assert!(heavy_atoms_off_plane(&structure) < 0.05);
    }
}

#[test]
fn cyclohexane_fused_on_cyclohexane_gives_trans_decalin() {
    let mut editor = placed("cyclohexane");
    let bond = heavy_bond(&editor);
    let fused = editor
        .placement()
        .fuse_fragment(bond, fragment("cyclohexane").unwrap())
        .unwrap();
    // Four carbons with eight hydrogens; each target carbon keeps one.
    assert_eq!(fused.atoms.len(), 12);
    assert_eq!(fused.removed_hydrogens.len(), 2);
    // Both rings take equatorial bonds of each other, so the bridgehead
    // hydrogens are anti.
    let [first, second] = fused.fused_atoms.map(|(_, atom)| atom);
    let hydrogen_on = |atom: AtomIndex| {
        editor
            .topology()
            .neighbors(atom)
            .unwrap()
            .find(|n| !is_heavy(&editor, *n))
            .unwrap()
    };
    let torsion = torsion(
        [hydrogen_on(first), first, second, hydrogen_on(second)].map(|atom| point(&editor, atom)),
    );
    assert!(torsion.abs() > 150.0, "{torsion:.1}");
    let structure = editor.finish();
    assert_eq!(structure.atom_count(), 28);
    assert_eq!(canonical(&structure), canonical_of("C1CCC2CCCCC2C1"));
    assert_eq!(rings_and_aromatic_atoms(&structure), (vec![6, 6], 0));
    assert_sensible_geometry(&structure, "decalin");
}

#[test]
fn five_membered_rings_fuse_on_benzene() {
    let cases = [
        ("cyclopentane", "C1Cc2ccccc2C1", vec![5, 6], 6),
        ("cyclopentadiene", "C1C=Cc2ccccc21", vec![5, 6], 6),
        ("pyrrole", "c1ccc2[nH]ccc2c1", vec![5, 6], 9),
        ("thiophene", "c1ccc2sccc2c1", vec![5, 6], 9),
    ];
    for (name, expected, rings, aromatic) in cases {
        let mut editor = placed("benzene");
        let bond = heavy_bond(&editor);
        editor
            .placement()
            .fuse_fragment(bond, fragment(name).unwrap())
            .unwrap();
        let structure = editor.finish();
        assert_eq!(canonical(&structure), canonical_of(expected), "{name}");
        assert_eq!(
            rings_and_aromatic_atoms(&structure),
            (rings, aromatic),
            "{name}"
        );
        assert_sensible_geometry(&structure, name);
    }
}

#[test]
fn every_ring_fragment_fuses_on_benzene() {
    let expected = [
        ("benzene", "c1ccc2ccccc2c1"),
        ("pyridine", "c1ccc2ncccc2c1"),
        ("pyrimidine", "c1ccc2ncncc2c1"),
        ("pyrazine", "c1ccc2nccnc2c1"),
        ("pyrrole", "c1ccc2[nH]ccc2c1"),
        ("furan", "c1ccc2occc2c1"),
        ("thiophene", "c1ccc2sccc2c1"),
        ("imidazole", "c1ccc2[nH]cnc2c1"),
        ("pyrazole", "c1ccc2[nH]ncc2c1"),
        ("oxazole", "c1ccc2ocnc2c1"),
        ("thiazole", "c1ccc2scnc2c1"),
        ("cyclopropane", "C1c2ccccc21"),
        ("cyclobutane", "C1Cc2ccccc21"),
        ("cyclopentane", "C1Cc2ccccc2C1"),
        ("cyclohexane", "C1CCc2ccccc2C1"),
        ("cyclopentadiene", "C1C=Cc2ccccc21"),
        ("piperidine", "C1CNc2ccccc2C1"),
        ("piperazine", "C1CNc2ccccc2N1"),
        ("morpholine", "C1COc2ccccc2N1"),
        ("tetrahydrofuran", "C1COc2ccccc21"),
        ("naphthalene", "c1ccc2c(c1)ccc1ccccc12"),
        ("indole", "c1ccc2c(c1)[nH]c1ccccc12"),
        ("quinoline", "c1ccc2cc3ccccc3nc2c1"),
        ("benzimidazole", "c1ccc2c(c1)ccc1[nH]cnc12"),
    ];
    let expected = expected.into_iter().collect::<BTreeMap<_, _>>();
    let rings = fragments()
        .iter()
        .filter(|fragment| fragment.kind() == FragmentKind::Ring)
        .collect::<Vec<_>>();
    assert_eq!(rings.len(), expected.len());
    for ring in rings {
        let source = placed("benzene");
        for bond in heavy_bonds(&source) {
            let mut editor = source.clone();
            let label = ring.name();
            editor
                .placement()
                .fuse_fragment(bond, ring)
                .unwrap_or_else(|error| panic!("{label}: {error}"));
            let structure = editor.finish();
            assert_eq!(
                canonical(&structure),
                canonical_of(expected[label]),
                "{label}"
            );
            assert_sensible_geometry(&structure, label);
        }
    }
}

#[test]
fn benzene_fused_on_cyclohexane_gives_tetralin() {
    let mut editor = placed("cyclohexane");
    let bond = heavy_bond(&editor);
    let fused = editor
        .placement()
        .fuse_fragment(bond, fragment("benzene").unwrap())
        .unwrap();
    // Each target carbon gives up both its hydrogens to the aromatic ring.
    assert_eq!(fused.removed_hydrogens.len(), 4);
    let structure = editor.finish();
    assert_eq!(canonical(&structure), canonical_of("c1ccc2c(c1)CCCC2"));
    assert_eq!(rings_and_aromatic_atoms(&structure), (vec![6, 6], 6));
    assert_sensible_geometry(&structure, "tetralin");
}

#[test]
fn implicit_hydrogens_follow_the_fusion() {
    for (fixed, republished) in [(false, true), (true, true), (false, false), (true, false)] {
        // Benzene with implicit hydrogens only, inferred or fixed.
        let mut editor = placed("benzene");
        let heavy = editor
            .topology()
            .atom_ids()
            .filter(|atom| is_heavy(&editor, *atom))
            .collect::<Vec<_>>();
        editor.placement().remove_hydrogens(heavy.clone()).unwrap();
        assert_eq!(editor.topology().atom_count(), 6);
        if fixed {
            for atom in &heavy {
                let carbon = editor
                    .topology()
                    .atom(*atom)
                    .unwrap()
                    .clone()
                    .with_hydrogens(ImplicitHydrogens::Fixed(1));
                editor.topology.replace_atom(*atom, carbon).unwrap();
            }
        }
        let mut editor = if republished {
            Draft::of(&editor.finish())
        } else {
            // The fusion takes the hydrogens of atoms this draft added too.
            editor
        };
        let bond = heavy_bond(&editor);
        let fused = editor
            .placement()
            .fuse_fragment(bond, fragment("benzene").unwrap())
            .unwrap();
        assert!(fused.removed_hydrogens.is_empty());
        if fixed {
            for (_, atom) in fused.fused_atoms {
                assert_eq!(
                    editor.topology().atom(atom).unwrap().hydrogens(),
                    ImplicitHydrogens::Fixed(0)
                );
            }
        }
        let structure = editor.finish();
        // Fixed counts write as bracket atoms, so compare inferred ones.
        if !fixed {
            assert_eq!(canonical(&structure), canonical_of("c1ccc2ccccc2c1"));
        }
        assert_eq!(rings_and_aromatic_atoms(&structure), (vec![6, 6], 10));
        let (molecule, perception) = perceived_molecule(&structure);
        let hydrogens = molecule
            .atoms()
            .map(|(id, atom)| {
                usize::from(atom.element().atomic_number() == 1)
                    + perception.implicit_hydrogens(&molecule, id).unwrap()
            })
            .sum::<usize>();
        assert_eq!(hydrogens, 8, "fixed: {fixed}, republished: {republished}");
    }
}

#[test]
fn fused_atoms_join_the_target_residue_under_free_names() {
    let mut editor = placed("benzene");
    let bond = heavy_bond(&editor);
    let fused = editor
        .placement()
        .fuse_fragment(bond, fragment("pyridine").unwrap())
        .unwrap();
    let topology = editor.topology();
    let residue_of = |atom: AtomIndex| topology.atom_residue(atom).unwrap();
    let residue = residue_of(editor.topology().bond(bond).unwrap().a());
    for (_, atom) in &fused.atoms {
        assert_eq!(residue_of(*atom), residue);
    }
    let structure = editor.finish();
    let topology = structure.topology();
    let residue = topology.residues().next().unwrap();
    let names = residue
        .atoms()
        .iter()
        .map(|atom| topology.label_atom_name(*atom).unwrap().to_owned())
        .collect::<Vec<_>>();
    assert_eq!(names.len(), structure.atom_count());
    let unique = names.iter().collect::<BTreeSet<_>>();
    assert_eq!(unique.len(), names.len(), "{names:?}");
    for name in ["N1", "C7", "C8", "C9"] {
        assert!(names.iter().any(|found| found == name), "{names:?}");
    }
}

#[test]
fn fusion_refusals_change_nothing() {
    let refused = |editor: &Draft, bond: BondIndex, name: &str| {
        let mut trial = editor.clone();
        let error = trial
            .placement()
            .fuse_fragment(bond, fragment(name).unwrap())
            .unwrap_err();
        assert_eq!(snapshot(trial), snapshot(editor.clone()));
        error
    };

    let benzene = placed("benzene");
    let error = refused(&benzene, heavy_bond(&benzene), "methyl");
    assert_eq!(error.kind(), &AnalysisErrorKind::NotRingFragment);
    assert_eq!(
        error.to_string(),
        "Fragment \"methyl\" is a group, not a ring."
    );

    let to_hydrogen = benzene
        .topology()
        .bonds()
        .find(|(_, bond)| !is_heavy(&benzene, bond.b()) || !is_heavy(&benzene, bond.a()))
        .unwrap()
        .0;
    let error = refused(&benzene, to_hydrogen, "benzene");
    assert_eq!(
        error.kind(),
        &AnalysisErrorKind::FusionAtHydrogen { bond: to_hydrogen }
    );
    assert_eq!(
        error.to_string(),
        format!("Cannot fuse a ring onto {to_hydrogen}. It ends at a hydrogen.")
    );

    let acetylene = placed("ethynyl");
    let triple = heavy_bond(&acetylene);
    assert_eq!(
        acetylene.topology().bond(triple).unwrap().order(),
        BondOrder::Triple
    );
    let error = refused(&acetylene, triple, "benzene");
    assert_eq!(
        error.to_string(),
        format!("Cannot fuse a ring onto {triple}. It is a triple bond.")
    );

    // The bond naphthalene's rings share.
    let naphthalene = placed("naphthalene");
    let shared = heavy_bonds(&naphthalene)
        .into_iter()
        .find(|bond| {
            let bond = naphthalene.topology().bond(*bond).unwrap();
            [bond.a(), bond.b()].iter().all(|atom| {
                naphthalene
                    .topology()
                    .neighbors(*atom)
                    .unwrap()
                    .filter(|n| is_heavy(&naphthalene, *n))
                    .count()
                    == 3
            })
        })
        .unwrap();
    let error = refused(&naphthalene, shared, "benzene");
    assert_eq!(
        error.kind(),
        &AnalysisErrorKind::SharedFusionBond { bond: shared }
    );
    assert_eq!(
        error.to_string(),
        format!("Cannot fuse a ring onto {shared}. It is already shared by two rings.")
    );

    // (E)-2-butene: the ring would close across a trans double bond.
    let trans = butene(false);
    let double = double_bond(&trans);
    let error = refused(&trans, double, "benzene");
    assert_eq!(
        error.kind(),
        &AnalysisErrorKind::TransFusionBond { bond: double }
    );
    assert_eq!(
        error.to_string(),
        format!("Cannot fuse a ring onto {double}. Its stereo puts the ring bonds trans.")
    );

    // Toluene's ring bond at the methyl carbon: the ring carbon there carries
    // no hydrogen.
    let mut toluene = placed("benzene");
    let ring_bond = heavy_bond(&toluene);
    let ipso = toluene.topology().bond(ring_bond).unwrap().a();
    let hydrogen = toluene
        .topology()
        .neighbors(ipso)
        .unwrap()
        .find(|n| !is_heavy(&toluene, *n))
        .unwrap();
    toluene
        .placement()
        .attach_fragment(
            ipso,
            fragment("methyl").unwrap(),
            AttachmentSite::Hydrogen(hydrogen),
        )
        .unwrap();
    let error = refused(&toluene, ring_bond, "benzene");
    assert_eq!(
        error.kind(),
        &AnalysisErrorKind::FusionAtomWithoutHydrogen {
            bond: ring_bond,
            atom: ipso
        }
    );
    assert_eq!(
        error.to_string(),
        format!(
            "Cannot fuse a ring onto {ring_bond}. A{} carries no hydrogen.",
            &ipso.to_string()[1..]
        )
    );
}

#[test]
fn a_cis_double_bond_fuses_and_its_stereo_is_dropped() {
    // (Z)-2-butene with benzene gives o-xylene; the ring fixes the
    // configuration, so the double bond's stereo goes.
    let mut editor = butene(true);
    let bond = double_bond(&editor);
    assert!(editor.topology().pruned_stereo().is_empty());
    editor
        .placement()
        .fuse_fragment(bond, fragment("benzene").unwrap())
        .unwrap();
    assert!(matches!(
        editor.topology().pruned_stereo().as_slice(),
        [PrunedStereo::DoubleBond { .. }]
    ));
    let structure = editor.finish();
    assert_eq!(structure.topology().stereo_elements().count(), 0);
    assert_eq!(canonical(&structure), canonical_of("Cc1ccccc1C"));
    assert_sensible_geometry(&structure, "o-xylene");
    assert!(heavy_atoms_off_plane(&structure) < 0.05);
}

#[test]
fn cyclopropane_on_cyclohexane_aligns_with_the_hydrogens_it_replaces() {
    let mut editor = placed("cyclohexane");
    let bond = heavy_bond(&editor);
    let target = editor.topology().bond(bond).unwrap();
    let ends = [target.a(), target.b()];
    let [a, b] = ends.map(|atom| point(&editor, atom));
    let axis = (b - a) / (b - a).norm();
    let perpendicular = |v: Vector3| v - axis * v.dot(axis);
    let hydrogens = ends.map(|end| {
        editor
            .topology()
            .neighbors(end)
            .unwrap()
            .filter(|n| !is_heavy(&editor, *n))
            .map(|hydrogen| point(&editor, hydrogen))
            .collect::<Vec<_>>()
    });
    let reference = perpendicular(hydrogens[0][0] - a);
    let azimuth = |v: Vector3| {
        let v = perpendicular(v);
        axis.dot(reference.cross(v)).atan2(reference.dot(v))
    };
    let fused = editor
        .placement()
        .fuse_fragment(bond, fragment("cyclopropane").unwrap())
        .unwrap();
    // The aligned turns lay the ring bond along a hydrogen's place or halfway
    // between one of each bond atom; a 15Â° step would miss them.
    let sites = [a, b].map(|from| {
        hydrogens[usize::from(from != a)]
            .iter()
            .map(|hydrogen| azimuth(*hydrogen - from))
            .collect::<Vec<_>>()
    });
    let mut aligned = sites.iter().flatten().copied().collect::<Vec<_>>();
    for first in &sites[0] {
        for second in &sites[1] {
            aligned.push((first.sin() + second.sin()).atan2(first.cos() + second.cos()));
        }
    }
    let apex = fused
        .atoms
        .iter()
        .map(|(_, atom)| *atom)
        .find(|atom| is_heavy(&editor, *atom))
        .unwrap();
    let found = azimuth(point(&editor, apex) - a);
    let miss = aligned
        .iter()
        .map(|angle| {
            let difference = found - angle;
            difference.sin().atan2(difference.cos()).abs().to_degrees()
        })
        .fold(f64::INFINITY, f64::min);
    assert!(miss < 0.5, "{miss:.1} degrees from an aligned turn");
    let structure = editor.finish();
    assert_eq!(canonical(&structure), canonical_of("C1CCC2CC2C1"));
    assert_eq!(rings_and_aromatic_atoms(&structure), (vec![3, 6], 0));
    assert_sensible_geometry(&structure, "norcarane");
}

#[test]
fn pyrrole_on_cyclohexane_turns_the_bond_double() {
    for fixed in [false, true] {
        let mut editor = placed("cyclohexane");
        if fixed {
            let heavy = editor
                .topology()
                .atom_ids()
                .filter(|atom| is_heavy(&editor, *atom))
                .collect::<Vec<_>>();
            editor.placement().remove_hydrogens(heavy.clone()).unwrap();
            for atom in &heavy {
                let carbon = editor
                    .topology()
                    .atom(*atom)
                    .unwrap()
                    .clone()
                    .with_hydrogens(ImplicitHydrogens::Fixed(2));
                editor.topology.replace_atom(*atom, carbon).unwrap();
            }
            // Counts follow edits of atoms the draft starts with; those it
            // adds keep the counts they were declared with.
            editor = Draft::of(&editor.finish());
        }
        let bond = heavy_bond(&editor);
        let fused = editor
            .placement()
            .fuse_fragment(bond, fragment("pyrrole").unwrap())
            .unwrap();
        // Each bond atom gives up both hydrogens to the aromatic ring.
        let removed = if fixed { 0 } else { 4 };
        assert_eq!(fused.removed_hydrogens.len(), removed);
        assert_eq!(
            editor.topology().bond(bond).unwrap().order(),
            BondOrder::Double
        );
        if fixed {
            for (_, atom) in fused.fused_atoms {
                assert_eq!(
                    editor.topology().atom(atom).unwrap().hydrogens(),
                    ImplicitHydrogens::Fixed(0)
                );
            }
        }
        let structure = editor.finish();
        // Fixed counts write as bracket atoms, so compare inferred ones.
        if !fixed {
            assert_eq!(canonical(&structure), canonical_of("c1cc2c([nH]1)CCCC2"));
        }
        assert_eq!(rings_and_aromatic_atoms(&structure), (vec![5, 6], 5));
        let (molecule, perception) = perceived_molecule(&structure);
        let hydrogens = molecule
            .atoms()
            .map(|(id, atom)| {
                usize::from(atom.element().atomic_number() == 1)
                    + perception.implicit_hydrogens(&molecule, id).unwrap()
            })
            .sum::<usize>();
        assert_eq!(hydrogens, 11, "fixed: {fixed}");
        assert_sensible_geometry(&structure, "tetrahydroindole");
    }
}

#[test]
fn a_ring_atom_takes_the_hydrogen_place_of_a_stereocenter() {
    // F[C@H](Cl)C(C)C, tetrahedral at both carbons, with the hydrogens of
    // the bond's atoms gauche.
    let reference = Point3::new(0.0, 0.1, 0.0);
    let center = Point3::origin();
    let next = Point3::new(0.153, 0.0, 0.0);
    let tetrahedral = 109.471_220_634;
    let hydrogen = bonded_point(reference, next, center, 0.109, tetrahedral, 120.0);
    let points = [
        bonded_point(reference, next, center, 0.135, tetrahedral, 0.0),
        center,
        bonded_point(reference, next, center, 0.177, tetrahedral, 240.0),
        next,
        bonded_point(hydrogen, center, next, 0.153, tetrahedral, 180.0),
        bonded_point(hydrogen, center, next, 0.153, tetrahedral, 300.0),
    ];
    let expected = canonical_of("F[C@]1(Cl)C(C)(C)CCCC1");
    assert_ne!(expected, canonical_of("F[C@@]1(Cl)C(C)(C)CCCC1"));
    for explicit in [false, true] {
        let mut editor = drafted("F[C@H](Cl)C(C)C", &points);
        let ids = editor.topology().atom_ids().collect::<Vec<_>>();
        if explicit {
            editor
                .placement()
                .add_hydrogens(ids.clone(), Default::default())
                .unwrap();
        }
        let bond = editor
            .topology()
            .bonds()
            .find(|(_, bond)| [bond.a(), bond.b()] == [ids[1], ids[3]])
            .unwrap()
            .0;
        let fused = editor
            .placement()
            .fuse_fragment(bond, fragment("cyclohexane").unwrap())
            .unwrap();
        let removed = if explicit { 2 } else { 0 };
        assert_eq!(fused.removed_hydrogens.len(), removed);
        // The ring bond lies along the hydrogen it replaces.
        let ring = editor
            .topology()
            .neighbors(ids[1])
            .unwrap()
            .find(|atom| fused.atoms.iter().any(|(_, new)| new == atom))
            .unwrap();
        let along = point(&editor, ring) - point(&editor, ids[1]);
        let toward = hydrogen - center;
        let angle = (along.dot(toward) / along.norm() / toward.norm())
            .acos()
            .to_degrees();
        assert!(angle < 15.0, "explicit: {explicit}, {angle:.1} degrees");
        let structure = editor.finish();
        assert_eq!(canonical(&structure), expected, "explicit: {explicit}");
    }
}

#[test]
fn benzene_on_the_nh_bond_of_imidazole_gives_imidazopyridine() {
    let mut editor = placed("imidazole");
    let bond = named_bond(&editor, "N1", "C2");
    let fused = editor
        .placement()
        .fuse_fragment(bond, fragment("benzene").unwrap())
        .unwrap();
    // The nitrogen and the carbon each give up their hydrogen.
    assert_eq!(fused.removed_hydrogens.len(), 2);
    let structure = editor.finish();
    assert_eq!(canonical(&structure), canonical_of("c1ccn2ccnc2c1"));
    assert_eq!(rings_and_aromatic_atoms(&structure), (vec![5, 6], 9));
    assert_sensible_geometry(&structure, "imidazo[1,2-a]pyridine");
    assert!(heavy_atoms_off_plane(&structure) < 0.05);
}

#[test]
fn a_ring_fused_at_a_flat_center_takes_the_side_its_stereo_requires() {
    // F[C@H](Cl)C(C)C drawn flat: the ring bond that takes the center's
    // hydrogen stands where that hydrogen stands.
    let points = [
        Point3::new(-0.0675, 0.117, 0.0),
        Point3::origin(),
        Point3::new(-0.0885, -0.153, 0.0),
        Point3::new(0.153, 0.0, 0.0),
        Point3::new(0.2295, 0.1325, 0.0),
        Point3::new(0.2295, -0.1325, 0.0),
    ];
    let mut heights = Vec::new();
    for (text, expected) in [
        ("F[C@H](Cl)C(C)C", "F[C@]1(Cl)C(C)(C)CCCC1"),
        ("F[C@@H](Cl)C(C)C", "F[C@@]1(Cl)C(C)(C)CCCC1"),
    ] {
        let mut editor = drafted(text, &points);
        let ids = editor.topology().atom_ids().collect::<Vec<_>>();
        let bond = editor
            .topology()
            .bonds()
            .find(|(_, bond)| [bond.a(), bond.b()] == [ids[1], ids[3]])
            .unwrap()
            .0;
        let fused = editor
            .placement()
            .fuse_fragment(bond, fragment("cyclohexane").unwrap())
            .unwrap();
        let ring = editor
            .topology()
            .neighbors(ids[1])
            .unwrap()
            .find(|atom| fused.atoms.iter().any(|(_, new)| new == atom))
            .unwrap();
        let height = point(&editor, ring).z - point(&editor, ids[1]).z;
        assert!(height.abs() > 0.5, "{text}: {height:.2} Å");
        heights.push(height.signum());
        let structure = editor.finish();
        assert_eq!(canonical(&structure), canonical_of(expected), "{text}");
        assert_eq!(
            crate::placement::coordinate_disagreements(&structure),
            0,
            "{text}"
        );
    }
    assert_ne!(heights[0], heights[1]);
}

/// The sorted locants of the fusion bond's atoms of the fragment `name`.
fn fusion_locants(name: &str) -> Option<[String; 2]> {
    let fragment = fragment(name).unwrap();
    let bond = fragment.topology().bond(fragment.fusion_bond()?).unwrap();
    let mut locants = [bond.a(), bond.b()].map(|atom| fragment.locant(atom).unwrap().to_owned());
    locants.sort();
    Some(locants)
}

#[test]
fn the_fusion_bond_joins_two_ring_carbons_away_from_heteroatoms() {
    for (name, locants) in [
        ("benzene", ["1", "2"]),
        ("cyclohexane", ["1", "2"]),
        ("cyclopentadiene", ["1", "2"]),
        ("pyridine", ["2", "3"]),
        ("pyrimidine", ["4", "5"]),
        ("pyrrole", ["2", "3"]),
        ("thiophene", ["2", "3"]),
        ("indole", ["2", "3"]),
    ] {
        assert_eq!(
            fusion_locants(name),
            Some(locants.map(str::to_owned)),
            "{name}"
        );
    }
    assert_eq!(fusion_locants("methyl"), None);
    assert_eq!(fusion_locants("phenyl"), None);
}

/// (E)-2-butene in the xy plane, its methyls opposite: its draft and
/// positions.
fn trans_butene() -> (TopologyEditor, Vec<Point3>) {
    let topology = kekule_chem::smiles::read("C/C=C/C", &Default::default())
        .unwrap()
        .topology;
    let positions = vec![
        Point3::new(-0.075, 0.13, 0.0),
        Point3::origin(),
        Point3::new(0.134, 0.0, 0.0),
        Point3::new(0.209, -0.13, 0.0),
    ];
    (topology.edit(), positions)
}

#[test]
fn a_refused_fusion_leaves_the_draft_and_stereo_alone() {
    let (mut editor, mut positions) = trans_butene();
    let bond = editor
        .bonds()
        .find(|(_, bond)| bond.order() == BondOrder::Double)
        .unwrap()
        .0;
    let published = |editor: &TopologyEditor| editor.clone().finish().unwrap().0;
    let before = published(&editor);
    assert_eq!(before.stereo_elements().count(), 1);
    let points = positions.clone();
    for name in ["benzene", "methyl"] {
        let mut placement = Placement::new(&mut editor, &mut positions).unwrap();
        assert!(placement
            .fuse_fragment(bond, fragment(name).unwrap())
            .is_err());
        assert!(editor.pruned_stereo().is_empty(), "{name}");
        assert_eq!(published(&editor), before, "{name}");
        assert_eq!(positions, points, "{name}");
    }
}
