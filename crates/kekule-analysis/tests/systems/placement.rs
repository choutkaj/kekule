//! Builder placement on structure drafts: hydrogens with coordinates, ideal
//! geometry, attaching atoms, and names.
use crate::settling::Draft;
use kekule_analysis::build::placement::{
    atom_domains, ideal_bond_length, AtomShape, AttachmentSite, FragmentKind, Placement,
};
use kekule_analysis::build::{fragment, fragments};
use kekule_analysis::diagnostics::AnalysisErrorKind;
use kekule_chem::hydrogens::{AddHydrogensOptions, AddHydrogensScope};
use kekule_chem::perception::Perception;
use kekule_chem::smiles;
use kekule_chem::stereo::coordinates::{infer_coordinate_stereo, CoordinateStereoOptions};
use kekule_core::hydrogens::RetainedHydrogenReason;
use kekule_core::math::{Point3, Vector3};
use kekule_core::molecule::{Atom, AtomRadical, BondOrder, Element, ImplicitHydrogens};
use kekule_core::properties::PropertyValue;
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::{AtomIndex, ResidueIndex, TopologyEditor};
use kekule_core::units::Length;
use kekule_io::components::{numbered, ComponentLibrary};
use std::collections::{BTreeMap, BTreeSet};

const TETRAHEDRAL: f64 = 109.471_220_634_490_7;

fn element(symbol: &str) -> Element {
    Element::from_symbol(symbol).unwrap()
}

fn point(editor: &Draft, atom: AtomIndex) -> Point3 {
    editor
        .position(atom)
        .unwrap()
        .scaled(Length::from_nm(1.0).as_angstrom())
}

fn distance(editor: &Draft, a: AtomIndex, b: AtomIndex) -> f64 {
    (point(editor, a) - point(editor, b)).norm()
}

/// The angle at `center`, in degrees. `atan2` keeps it exact near 0° and
/// 180°, where `acos` of the cosine loses half its digits.
fn angle(editor: &Draft, a: AtomIndex, center: AtomIndex, b: AtomIndex) -> f64 {
    let u = point(editor, a) - point(editor, center);
    let v = point(editor, b) - point(editor, center);
    u.cross(v).norm().atan2(u.dot(v)).to_degrees()
}

fn ideal(a: Element, b: Element, order: BondOrder) -> f64 {
    ideal_bond_length(a, b, order).unwrap().as_angstrom()
}

fn element_of(editor: &Draft, atom: AtomIndex) -> Element {
    editor.topology().atom(atom).unwrap().element()
}

fn neighbors(editor: &Draft, atom: AtomIndex) -> Vec<AtomIndex> {
    editor.topology().neighbors(atom).unwrap().collect()
}

fn hydrogen_count(editor: &Draft, atom: AtomIndex) -> usize {
    neighbors(editor, atom)
        .into_iter()
        .filter(|n| element_of(editor, *n).atomic_number() == 1)
        .count()
}

fn heavy_atoms(editor: &Draft) -> Vec<AtomIndex> {
    editor
        .topology()
        .atoms()
        .filter(|(_, atom)| atom.element().atomic_number() != 1)
        .map(|(id, _)| id)
        .collect()
}

/// Heavy atoms in dense order with their element, charge, and total
/// hydrogens; bonds between them; and the represented stereo count.
type Signature = (
    Vec<(u8, i8, usize)>,
    BTreeSet<(usize, usize, String)>,
    usize,
);

fn signature(structure: &Structure) -> Signature {
    let topology = structure.topology();
    let perception = Perception::of(topology).unwrap();
    let mut rank = BTreeMap::new();
    let mut atoms = Vec::new();
    for (index, atom) in topology.atoms() {
        if atom.element().atomic_number() != 1 {
            rank.insert(index, rank.len());
            atoms.push((
                atom.element().atomic_number(),
                atom.formal_charge(),
                perception.total_hydrogens(index).unwrap(),
            ));
        }
    }
    let bonds = topology
        .bonds()
        .filter_map(|(_, bond)| {
            let (a, b) = (rank.get(&bond.a())?, rank.get(&bond.b())?);
            Some((*a.min(b), *a.max(b), format!("{:?}", bond.order())))
        })
        .collect();
    let stereo = topology.stereo_elements().count();
    (atoms, bonds, stereo)
}

fn shape_angles(shape: AtomShape) -> &'static [f64] {
    match shape {
        AtomShape::Linear => &[180.0],
        AtomShape::TrigonalPlanar => &[120.0],
        AtomShape::Tetrahedral => &[TETRAHEDRAL],
        AtomShape::TrigonalBipyramidal => &[90.0, 120.0, 180.0],
        AtomShape::Octahedral => &[90.0, 180.0],
        _ => &[],
    }
}

/// PDB chemical components' ideal coordinates, with their hydrogens.
fn components() -> Vec<(String, Structure)> {
    kekule_io::sdf::records(
        include_str!("../../../kekule/tests/fixtures/placement/ccd-ideal.sdf").as_bytes(),
    )
    .map(|record| {
        let record = record.unwrap();
        (record.molfile.title, record.molfile.structure)
    })
    .collect()
}

#[test]
fn completed_hydrogens_agree_with_valence_and_collapse_back() {
    for (name, structure) in components() {
        let original = signature(&structure);
        let mut editor = Draft::of(&structure);
        let heavy = heavy_atoms(&editor);
        let expected = heavy
            .iter()
            .map(|atom| (*atom, hydrogen_count(&editor, *atom)))
            .collect::<BTreeMap<_, _>>();
        let total = expected.values().sum::<usize>();

        let removed = editor.placement().remove_hydrogens(heavy.clone()).unwrap();
        assert_eq!(removed.removed.len(), total, "{name}");
        assert!(removed.retained.is_empty());
        let stripped = signature(&editor.clone().finish());

        let placed = editor.placement().add_hydrogens(heavy.clone()).unwrap();
        assert_eq!(placed.added.len(), total, "{name}");
        for (&atom, &count) in &expected {
            let hydrogens = placed.hydrogens_of(atom).collect::<Vec<_>>();
            assert_eq!(hydrogens.len(), count, "{name}");
            let shape = editor
                .placement()
                .atom_domains(atom)
                .unwrap()
                .shape
                .unwrap();
            for &hydrogen in &hydrogens {
                let length = ideal(element_of(&editor, atom), element("H"), BondOrder::Single);
                assert!((distance(&editor, atom, hydrogen) - length).abs() < 1e-9);
                // Every angle at the atom involving a new hydrogen is near an
                // ideal angle of its shape; between two new hydrogens or
                // around a single neighbor it is exact.
                let exact = neighbors(&editor, atom).len() - hydrogens.len() <= 1;
                for other in neighbors(&editor, atom) {
                    if other == hydrogen {
                        continue;
                    }
                    let found = angle(&editor, hydrogen, atom, other);
                    let tolerance = if exact { 1e-6 } else { 8.0 };
                    assert!(
                        shape_angles(shape)
                            .iter()
                            .any(|ideal| (found - ideal).abs() < tolerance),
                        "{name}: {found} on {shape:?}"
                    );
                }
            }
        }
        // No new hydrogen clashes with an atom beyond its parent.
        let new = placed
            .added
            .iter()
            .map(|added| (added.hydrogen, added.parent))
            .collect::<Vec<_>>();
        for (hydrogen, parent) in &new {
            for (other, _) in editor.topology().atoms() {
                if other != *hydrogen && other != *parent {
                    assert!(
                        distance(&editor, *hydrogen, other) > 1.5,
                        "{name}: clash at {:.2} Å",
                        distance(&editor, *hydrogen, other)
                    );
                }
            }
        }
        let completed = editor.clone().finish();
        assert_eq!(signature(&completed), original, "{name}");
        Perception::of(completed.topology()).unwrap();

        editor.placement().remove_hydrogens(heavy).unwrap();
        assert_eq!(signature(&editor.finish()), stripped, "{name}");
    }
}

/// An isolated atom of `symbol` at the origin, completed with hydrogens.
fn completed(symbol: &str, charge: i8) -> (Draft, AtomIndex, Vec<AtomIndex>) {
    let mut editor = Draft::new();
    let atom = editor
        .placement()
        .place_atom(
            Atom::new(element(symbol)).with_formal_charge(charge),
            Point3::origin(),
        )
        .unwrap();
    let report = editor.placement().add_hydrogens([atom]).unwrap();
    let hydrogens = report.hydrogens_of(atom).collect();
    (editor, atom, hydrogens)
}

#[test]
fn selections_with_hydrogens_and_no_changes_are_safe() {
    let (methane, carbon, hydrogens) = completed("C", 0);
    let mut methane = methane.finish();
    let energy = String::from("energy");
    methane
        .geometry_mut()
        .properties_mut()
        .owner_mut()
        .insert(energy.clone(), PropertyValue::Int(7))
        .unwrap();
    let mut editor = Draft::of(&methane);
    // Completing a complete atom, or removing nothing, keeps annotations.
    let none = editor.placement().add_hydrogens([carbon]).unwrap();
    assert!(none.added.is_empty());
    assert!(editor
        .placement()
        .remove_hydrogens([])
        .unwrap()
        .removed
        .is_empty());
    let unchanged = editor.clone().finish();
    assert!(unchanged.properties().owner().get(&energy).is_some());
    // Selecting every atom reports the hydrogens under their parent only.
    let all = editor.topology().atom_indices().collect::<Vec<_>>();
    let report = editor.placement().remove_hydrogens(all).unwrap();
    assert_eq!(report.adjustments.len(), 1);
    assert_eq!(report.adjustments[0].parent, carbon);
    assert_eq!(
        report
            .removed
            .iter()
            .map(|removed| (removed.hydrogen, removed.parent))
            .collect::<Vec<_>>(),
        hydrogens.iter().map(|&h| (h, carbon)).collect::<Vec<_>>()
    );
    // The geometry carried through the edit keeps its owner properties.
    let collapsed = editor.finish();
    assert_eq!(collapsed.atom_count(), 1);
    assert!(collapsed.properties().owner().get(&energy).is_some());
}

#[test]
fn hydrides_take_ideal_lengths_and_angles() {
    for (symbol, charge, count, shape) in [
        ("C", 0, 4, AtomShape::Tetrahedral),
        ("N", 0, 3, AtomShape::Tetrahedral),
        ("O", 0, 2, AtomShape::Tetrahedral),
        ("N", 1, 4, AtomShape::Tetrahedral),
        ("B", 0, 3, AtomShape::TrigonalPlanar),
        ("C", 1, 3, AtomShape::TrigonalPlanar),
        ("S", 0, 2, AtomShape::Tetrahedral),
        ("P", 0, 3, AtomShape::Tetrahedral),
        ("F", 0, 1, AtomShape::Tetrahedral),
    ] {
        let (mut editor, atom, hydrogens) = completed(symbol, charge);
        assert_eq!(hydrogens.len(), count, "{symbol}{charge}");
        assert_eq!(
            editor.placement().atom_domains(atom).unwrap().shape,
            Some(shape)
        );
        let length = ideal(element(symbol), element("H"), BondOrder::Single);
        for (i, a) in hydrogens.iter().enumerate() {
            assert!((distance(&editor, atom, *a) - length).abs() < 1e-9);
            for b in &hydrogens[i + 1..] {
                let found = angle(&editor, *a, atom, *b);
                assert!(
                    shape_angles(shape).iter().any(|i| (found - i).abs() < 1e-6),
                    "{symbol}: {found}"
                );
            }
        }
        // C gives methane, in a residue of its own.
        let structure = editor.finish();
        assert_eq!(structure.atom_count(), count + 1);
        let residue = structure.topology().residues().next().unwrap();
        assert_eq!(residue.name(), "UNL");
    }
}

#[test]
fn main_group_metals_take_no_hydrides() {
    for symbol in [
        "Li", "Na", "K", "Be", "Mg", "Ca", "Al", "Ga", "Sn", "Pb", "Bi",
    ] {
        let (editor, _, hydrogens) = completed(symbol, 0);
        assert!(hydrogens.is_empty(), "{symbol}");
        assert_eq!(editor.finish().atom_count(), 1, "{symbol}");
    }
}

#[test]
fn carbenes_and_nitrenes_are_bent() {
    // A singlet carbene's lone pair takes a site (H-C-H about 102°), and so
    // does the in-plane electron of a triplet (about 134°): both place at
    // the trigonal 120°, never linear. A methyl radical stays planar.
    for (symbol, electrons, multiplicity, count, shape) in [
        ("C", 2, Some(1), 2, AtomShape::TrigonalPlanar),
        ("C", 2, Some(3), 2, AtomShape::TrigonalPlanar),
        ("C", 2, None, 2, AtomShape::TrigonalPlanar),
        ("C", 1, Some(2), 3, AtomShape::TrigonalPlanar),
        ("N", 2, Some(1), 1, AtomShape::TrigonalPlanar),
        ("Si", 2, Some(1), 2, AtomShape::TrigonalPlanar),
    ] {
        let radical = AtomRadical::new(electrons, multiplicity);
        let mut editor = Draft::new();
        let atom = editor
            .placement()
            .place_atom(
                Atom::new(element(symbol)).with_radical(radical),
                Point3::origin(),
            )
            .unwrap();
        let report = editor.placement().add_hydrogens([atom]).unwrap();
        let hydrogens = report.hydrogens_of(atom).collect::<Vec<_>>();
        assert_eq!(hydrogens.len(), count, "{symbol} {radical:?}");
        assert_eq!(
            editor.placement().atom_domains(atom).unwrap().shape,
            Some(shape),
            "{symbol} {radical:?}"
        );
        for (i, a) in hydrogens.iter().enumerate() {
            for b in &hydrogens[i + 1..] {
                let found = angle(&editor, *a, atom, *b);
                assert!(
                    (found - 120.0).abs() < 1e-6,
                    "{symbol} {radical:?}: {found}"
                );
            }
        }
    }
}

/// A chain grown by attaching carbons toward a direction, then completed.
#[test]
fn chains_grow_anti_and_multiple_bonds_set_the_shape() {
    let mut editor = Draft::new();
    let c1 = editor
        .placement()
        .place_atom(Atom::new(element("C")), Point3::origin())
        .unwrap();
    let toward = Vector3::new(1.0, 0.0, 0.0);
    let c2 = editor
        .placement()
        .attach_atom(
            c1,
            Atom::new(element("C")),
            BondOrder::Single,
            AttachmentSite::Toward(toward),
        )
        .unwrap()
        .atom;
    let c3 = editor
        .placement()
        .attach_atom(
            c2,
            Atom::new(element("C")),
            BondOrder::Single,
            AttachmentSite::Toward(toward),
        )
        .unwrap()
        .atom;
    let c4 = editor
        .placement()
        .attach_atom(
            c3,
            Atom::new(element("C")),
            BondOrder::Single,
            AttachmentSite::Toward(toward),
        )
        .unwrap()
        .atom;
    let cc = ideal(element("C"), element("C"), BondOrder::Single);
    for (a, b) in [(c1, c2), (c2, c3), (c3, c4)] {
        assert!((distance(&editor, a, b) - cc).abs() < 1e-9);
    }
    assert!((angle(&editor, c1, c2, c3) - TETRAHEDRAL).abs() < 1e-6);
    // The toward direction is nearest one site; the butane backbone is anti.
    let dihedral = {
        let [p1, p2, p3, p4] = [c1, c2, c3, c4].map(|a| point(&editor, a));
        let (b1, b2, b3) = (p2 - p1, p3 - p2, p4 - p3);
        let (n1, n2) = (b1.cross(b2), b2.cross(b3));
        let m = n1.cross(b2 / b2.norm());
        m.dot(n2).atan2(n1.dot(n2)).to_degrees()
    };
    assert!((dihedral.abs() - 180.0).abs() < 1e-6, "{dihedral}");
    editor.placement().add_hydrogens([c1, c2, c3, c4]).unwrap();
    assert_eq!(editor.topology().atom_count(), 14);

    // Ethylene: a double bond leaves three trigonal sites in one plane.
    let mut editor = Draft::new();
    let a = editor
        .placement()
        .place_atom(Atom::new(element("C")), Point3::origin())
        .unwrap();
    let b = editor
        .placement()
        .attach_atom(
            a,
            Atom::new(element("C")),
            BondOrder::Double,
            AttachmentSite::Toward(toward),
        )
        .unwrap()
        .atom;
    let report = editor.placement().add_hydrogens([a, b]).unwrap();
    assert_eq!(report.added.len(), 4);
    assert!(
        (distance(&editor, a, b) - ideal(element("C"), element("C"), BondOrder::Double)).abs()
            < 1e-9
    );
    for atom in [a, b] {
        assert_eq!(
            editor.placement().atom_domains(atom).unwrap().shape,
            Some(AtomShape::TrigonalPlanar)
        );
        for hydrogen in report.hydrogens_of(atom) {
            let other = if atom == a { b } else { a };
            assert!((angle(&editor, hydrogen, atom, other) - 120.0).abs() < 1e-6);
        }
    }
    let hydrogens = report
        .added
        .iter()
        .map(|added| added.hydrogen)
        .collect::<Vec<_>>();
    let normal = (point(&editor, b) - point(&editor, a))
        .cross(point(&editor, hydrogens[0]) - point(&editor, a));
    for h in &hydrogens {
        assert!((point(&editor, *h) - point(&editor, a)).dot(normal).abs() < 1e-9);
    }

    // Acetylene: linear.
    let mut editor = Draft::new();
    let a = editor
        .placement()
        .place_atom(Atom::new(element("C")), Point3::origin())
        .unwrap();
    let b = editor
        .placement()
        .attach_atom(
            a,
            Atom::new(element("C")),
            BondOrder::Triple,
            AttachmentSite::Toward(toward),
        )
        .unwrap()
        .atom;
    let report = editor.placement().add_hydrogens([a, b]).unwrap();
    for atom in [a, b] {
        let other = if atom == a { b } else { a };
        let hydrogen = report.hydrogens_of(atom).next().unwrap();
        assert!((angle(&editor, hydrogen, atom, other) - 180.0).abs() < 1e-6);
    }
}

/// Positions of a molecule from SMILES with the center at the origin and the
/// given neighbor directions, in atom order after the center.
fn star(smiles_text: &str, directions: &[Vector3]) -> Draft {
    let topology = smiles::read(smiles_text).unwrap();
    let mut points = vec![Point3::origin()];
    for direction in directions {
        points.push(Point3::origin() + *direction * 0.16);
    }
    Draft::of(&Structure::new(topology, Positions::from_nm(points).unwrap()).unwrap())
}

#[test]
fn hypervalent_atoms_take_bipyramidal_and_octahedral_sites() {
    let x = Vector3::new(1.0, 0.0, 0.0);
    let y = Vector3::new(0.0, 1.0, 0.0);
    let z = Vector3::new(0.0, 0.0, 1.0);
    // Five-coordinate sulfur with one implicit hydrogen: octahedral.
    let mut editor = star("S(F)(F)(F)(F)F", &[x, -x, y, -y, z]);
    let sulfur = editor.topology().atom_indices().next().unwrap();
    assert_eq!(
        editor.placement().atom_domains(sulfur).unwrap().shape,
        Some(AtomShape::Octahedral)
    );
    let report = editor.placement().add_hydrogens([sulfur]).unwrap();
    let hydrogen = report.hydrogens_of(sulfur).next().unwrap();
    let direction = point(&editor, hydrogen) - point(&editor, sulfur);
    assert!((direction / direction.norm() - (-z)).norm() < 1e-9);

    // Four-coordinate phosphorus with one implicit hydrogen: the hydrogen
    // takes the free equatorial site of a trigonal bipyramid.
    let (sin, cos) = (2.0 * std::f64::consts::FRAC_PI_3).sin_cos();
    let equatorial = [x, Vector3::new(cos, sin, 0.0)];
    let mut editor = star("P(F)(F)(F)F", &[z, -z, equatorial[0], equatorial[1]]);
    let phosphorus = editor.topology().atom_indices().next().unwrap();
    assert_eq!(
        editor.placement().atom_domains(phosphorus).unwrap().shape,
        Some(AtomShape::TrigonalBipyramidal)
    );
    let report = editor.placement().add_hydrogens([phosphorus]).unwrap();
    let hydrogen = report.hydrogens_of(phosphorus).next().unwrap();
    let direction = point(&editor, hydrogen) - point(&editor, phosphorus);
    let expected = Vector3::new(cos, -sin, 0.0);
    assert!((direction / direction.norm() - expected).norm() < 1e-9);
}

#[test]
fn atoms_over_their_valence_are_named() {
    let mut editor = star(
        "C(C)(C)(C)(C)C",
        &[
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(-1.0, 0.0, 0.0),
            Vector3::new(0.0, 1.0, 0.0),
            Vector3::new(0.0, -1.0, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
        ],
    );
    let atoms = editor.topology().atom_indices().collect::<Vec<_>>();
    let before = editor.topology().atom_count();
    assert_eq!(
        editor
            .placement()
            .add_hydrogens(atoms.clone())
            .map_err(|error| error.kind().clone()),
        Err(AnalysisErrorKind::InvalidValence { atom: atoms[0] })
    );
    assert_eq!(editor.topology().atom_count(), before);
}

#[test]
fn attaching_replaces_hydrogens_and_keeps_stereo() {
    // L-alanine with explicit hydrogens, completed in a draft.
    let topology = smiles::read("C[C@@H](C(=O)O)N").unwrap();
    let atoms = topology.atom_count();
    let ideal_positions = [
        Point3::new(-0.1, 0.13, 0.0),
        Point3::origin(),
        Point3::new(0.145, -0.05, 0.0),
        Point3::new(0.17, -0.17, 0.0),
        Point3::new(0.25, 0.04, 0.0),
        Point3::new(-0.05, -0.08, 0.12),
    ];
    assert_eq!(atoms, ideal_positions.len());
    let mut editor = Draft::of(
        &Structure::new(
            topology,
            Positions::from_nm(ideal_positions.to_vec()).unwrap(),
        )
        .unwrap(),
    );
    let ids = editor.topology().atom_indices().collect::<Vec<_>>();
    let center = ids[1];
    let report = editor.placement().add_hydrogens(ids.clone()).unwrap();
    let alpha_hydrogen = report.hydrogens_of(ids[1]).next().unwrap();
    let stereo_before = editor.clone().finish();
    // Replace the alpha hydrogen by fluorine; stereo follows it.
    let attached = editor
        .placement()
        .attach_atom(
            center,
            Atom::new(element("F")),
            BondOrder::Single,
            AttachmentSite::Hydrogen(alpha_hydrogen),
        )
        .unwrap();
    assert_eq!(attached.replaced_hydrogens, [alpha_hydrogen]);
    assert!(editor.topology().atom(alpha_hydrogen).is_none());
    let direction = point(&editor, attached.atom) - point(&editor, center);
    assert!((direction.norm() - ideal(element("C"), element("F"), BondOrder::Single)).abs() < 1e-9);
    let structure = editor.finish();
    let count = |structure: &Structure| structure.topology().stereo_elements().count();
    assert_eq!(count(&stereo_before), 1);
    assert_eq!(count(&structure), 1);

    // A heavy atom is not a replaceable hydrogen.
    let mut editor = Draft::of(&structure);
    let ids = editor.topology().atom_indices().collect::<Vec<_>>();
    assert!(matches!(
        editor
            .placement()
            .attach_atom(
                ids[1],
                Atom::new(element("C")),
                BondOrder::Single,
                AttachmentSite::Hydrogen(ids[0])
            )
            .map_err(|error| error.kind().clone()),
        Err(AnalysisErrorKind::NotReplaceableHydrogen { .. })
    ));
    // A saturated carbon has no free position.
    assert!(matches!(
        editor
            .placement()
            .attach_atom(
                ids[1],
                Atom::new(element("C")),
                BondOrder::Single,
                AttachmentSite::Toward(Vector3::new(1.0, 0.0, 0.0))
            )
            .map_err(|error| error.kind().clone()),
        Err(AnalysisErrorKind::NoFreePosition { .. })
    ));
    assert_eq!(
        editor
            .placement()
            .attach_atom(
                ids[0],
                Atom::new(element("C")),
                BondOrder::Single,
                AttachmentSite::Toward(Vector3::zero())
            )
            .map_err(|error| error.kind().clone()),
        Err(AnalysisErrorKind::InvalidDirection)
    );
}

#[test]
fn fixed_counts_are_materialized_and_restored() {
    let topology = smiles::read("[CH3][NH2]").unwrap();
    let mut editor = Draft::of(
        &Structure::new(
            topology,
            Positions::from_nm(vec![Point3::origin(), Point3::new(0.147, 0.0, 0.0)]).unwrap(),
        )
        .unwrap(),
    );
    let ids = editor.topology().atom_indices().collect::<Vec<_>>();
    let none = editor
        .placement()
        .add_hydrogens_with(
            ids.clone(),
            &AddHydrogensOptions {
                scope: AddHydrogensScope::FixedOnly,
                ..AddHydrogensOptions::default()
            },
        )
        .unwrap();
    assert_eq!(none.added.len(), 5);
    for id in &ids {
        assert_eq!(
            editor.topology().atom(*id).unwrap().hydrogens(),
            ImplicitHydrogens::Fixed(0)
        );
    }
    // A hydrogen carrying a structure annotation is kept. No atom was
    // deleted, so the completed structure keeps the draft's indices.
    let annotated = none.hydrogens_of(ids[0]).next().unwrap();
    let mut completed = editor.finish();
    completed
        .geometry_mut()
        .properties_mut()
        .atoms_mut()
        .set_value(
            String::from("charge"),
            annotated,
            Some(PropertyValue::Int(1)),
        )
        .unwrap();
    let mut editor = Draft::of(&completed);
    let removed = Placement::new(&mut editor.topology, &mut editor.positions)
        .unwrap()
        .with_geometry_properties(completed.properties())
        .remove_hydrogens(ids.clone())
        .unwrap();
    assert_eq!(removed.removed.len(), 4);
    assert_eq!(removed.retained.len(), 1);
    assert_eq!(removed.retained[0].hydrogen, annotated);
    assert_eq!(
        removed.retained[0].reason,
        RetainedHydrogenReason::AtomProperties
    );
    let adjustments = removed.adjustments;
    assert_eq!(
        adjustments.iter().map(|a| a.parent).collect::<Vec<_>>(),
        ids
    );
    assert_eq!(adjustments[0].implicit_hydrogens, 2);
    assert_eq!(adjustments[0].explicit_hydrogens, 1);
    assert_eq!(adjustments[1].implicit_hydrogens, 2);
    assert_eq!(adjustments[1].hydrogens, ImplicitHydrogens::Fixed(2));
}

/// Every atom name is unique within its residue.
fn assert_unique_names(structure: &Structure) {
    for residue in structure.topology().residues() {
        let mut seen = BTreeSet::new();
        for &atom in residue.atoms() {
            let name = structure.topology().label_atom_name(atom).unwrap();
            assert!(seen.insert(name), "duplicate {name} in {}", residue.name());
        }
    }
}

fn adenylate_kinase() -> Structure {
    kekule_io::mmcif::parse(include_str!(
        "../../../kekule/tests/fixtures/mmcif/1AKE.cif"
    ))
    .unwrap()
    .interpret()
    .unwrap()
    .into_structure()
}

/// Copies of `single` side by side, 10 nm apart, until 100,000 atoms.
fn large_structure(single: &Structure) -> Structure {
    let mut large = TopologyEditor::new();
    let mut points = Vec::new();
    let mut offset = 0.0;
    while large.atom_count() < 100_000 {
        large.append(single.topology()).unwrap();
        let shift = Vector3::new(offset, 0.0, 0.0);
        points.extend(single.positions().values().iter().map(|&p| p + shift));
        offset += 10.0;
    }
    let (topology, _) = large.finish().unwrap();
    Structure::new(topology, Positions::from_nm(points).unwrap()).unwrap()
}

/// The atoms of the first residue named `name`.
fn residue_atoms(editor: &Draft, name: &str) -> (ResidueIndex, Vec<AtomIndex>) {
    let topology = editor.topology();
    let residue = topology
        .residue_indices()
        .find(|&residue| topology.residue_name(residue) == Some(name))
        .unwrap();
    (residue, topology.residue_atoms(residue))
}

#[test]
fn new_atoms_are_named_uniquely_in_their_residues() {
    let mut editor = Draft::of(&adenylate_kinase());
    let (residue, ligand) = residue_atoms(&editor, "AP5");
    let report = editor.placement().add_hydrogens(ligand.clone()).unwrap();
    assert!(!report.added.is_empty());
    let names = report
        .added
        .iter()
        .map(|added| added.hydrogen)
        .map(|hydrogen| {
            assert_eq!(editor.topology().atom_residue(hydrogen), Some(residue));
            editor
                .topology()
                .label_atom_name(hydrogen)
                .unwrap()
                .to_owned()
        })
        .collect::<Vec<_>>();
    assert_eq!(names[0], "H1");
    assert_eq!(
        editor
            .placement()
            .next_atom_name(residue, element("H"))
            .unwrap(),
        format!("H{}", names.len() + 1)
    );

    // Attach, remove, re-add and rename in one draft.
    let carbon = ligand
        .iter()
        .copied()
        .find(|atom| {
            element_of(&editor, *atom).atomic_number() == 6 && hydrogen_count(&editor, *atom) > 0
        })
        .unwrap();
    let hydrogen = neighbors(&editor, carbon)
        .into_iter()
        .find(|n| element_of(&editor, *n).atomic_number() == 1)
        .unwrap();
    let methyl = editor
        .placement()
        .attach_atom(
            carbon,
            Atom::new(element("C")),
            BondOrder::Single,
            AttachmentSite::Hydrogen(hydrogen),
        )
        .unwrap()
        .atom;
    editor.placement().add_hydrogens([methyl]).unwrap();
    editor.placement().remove_hydrogens(ligand.clone()).unwrap();
    editor.placement().add_hydrogens(ligand.clone()).unwrap();
    let nitrogen = ligand
        .iter()
        .copied()
        .find(|atom| element_of(&editor, *atom).atomic_number() == 6)
        .unwrap();
    let renamed = editor.placement().rename_atom(nitrogen).unwrap().unwrap();
    assert!(renamed.starts_with('C'));
    let (_, protein) = residue_atoms(&editor, "LYS");
    editor.placement().add_hydrogens(protein).unwrap();
    let structure = editor.finish();
    assert_unique_names(&structure);
}

#[test]
fn placing_on_a_ligand_scales_with_the_ligand() {
    let single = adenylate_kinase();
    let large = large_structure(&single);
    assert!(large.atom_count() >= 100_000);
    let time = |structure: &Structure| {
        let mut editor = Draft::of(structure);
        let (_, ligand) = residue_atoms(&editor, "AP5");
        let start = std::time::Instant::now();
        let report = editor.placement().add_hydrogens(ligand.clone()).unwrap();
        editor.placement().remove_hydrogens(ligand).unwrap();
        (start.elapsed(), report.added.len())
    };
    // Work on the ligand does not grow with the structure it sits in.
    // The best of several runs, so load from other processes does not count.
    let best = |structure: &Structure| (0..5).map(|_| time(structure)).min().unwrap();
    let (small, added_small) = best(&single);
    let (big, added_big) = best(&large);
    assert_eq!(added_small, added_big);
    assert!(
        big < small * 10 + std::time::Duration::from_millis(20),
        "{small:?} in one copy, {big:?} in 100k atoms"
    );
}

/// Graph distances, in bonds, from `start` within a draft, up to `limit`.
fn bond_distances(editor: &Draft, start: AtomIndex, limit: usize) -> BTreeMap<AtomIndex, usize> {
    let mut distances = BTreeMap::from([(start, 0)]);
    let mut frontier = vec![start];
    for depth in 1..=limit {
        let mut next = Vec::new();
        for atom in frontier {
            for neighbor in neighbors(editor, atom) {
                if let std::collections::btree_map::Entry::Vacant(entry) = distances.entry(neighbor)
                {
                    entry.insert(depth);
                    next.push(neighbor);
                }
            }
        }
        frontier = next;
    }
    distances
}

#[test]
fn every_fragment_places_alone_with_its_ideal_geometry() {
    assert_eq!(fragments().len(), 49);
    for fragment in fragments() {
        let mut editor = Draft::new();
        let target = Point3::new(1.0, 2.0, 3.0);
        let placed = editor.placement().place_fragment(fragment, target).unwrap();
        let molecule = fragment.topology();
        assert_eq!(
            placed.atoms.len(),
            molecule.atom_count(),
            "{}",
            fragment.name()
        );
        let handles = placed.atoms.iter().copied().collect::<BTreeMap<_, _>>();
        // Bonds keep the library lengths; the atoms are centered on the point.
        for (_, bond) in molecule.bonds() {
            let library = (fragment.position(bond.a()).unwrap()
                - fragment.position(bond.b()).unwrap())
            .norm()
                * 10.0;
            let found = distance(&editor, handles[&bond.a()], handles[&bond.b()]);
            assert!((found - library).abs() < 1e-9, "{}", fragment.name());
        }
        let centroid = placed.atoms.iter().fold(Vector3::zero(), |sum, (_, atom)| {
            sum + (point(&editor, *atom) - Point3::origin())
        }) / placed.atoms.len() as f64;
        assert!((centroid - Vector3::new(10.0, 20.0, 30.0)).norm() < 1e-9);
        let structure = editor.finish();
        Perception::of(structure.topology()).unwrap();
        assert_unique_names(&structure);
        assert_eq!(
            structure.topology().residues().next().unwrap().name(),
            "UNL"
        );
    }
    // Cyclohexane is a chair: ring torsions alternate near 55 degrees.
    let ring = fragment("cyclohexane").unwrap();
    let carbons = ring
        .topology()
        .atoms()
        .filter(|(_, atom)| atom.element().atomic_number() == 6)
        .map(|(id, _)| id)
        .collect::<Vec<_>>();
    let mut cycle = vec![carbons[0]];
    while cycle.len() < 6 {
        let last = *cycle.last().unwrap();
        let next = ring
            .topology()
            .neighbors(last)
            .unwrap()
            .find(|n| carbons.contains(n) && !cycle.contains(n))
            .unwrap();
        cycle.push(next);
    }
    let p = |atom| ring.position(atom).unwrap();
    let mut signs = Vec::new();
    for i in 0..6 {
        let [a, b, c, d] = [0, 1, 2, 3].map(|k| p(cycle[(i + k) % 6]));
        let (b1, b2, b3) = (b - a, c - b, d - c);
        let (n1, n2) = (b1.cross(b2), b2.cross(b3));
        let torsion = n1
            .cross(b2 / b2.norm())
            .dot(n2)
            .atan2(n1.dot(n2))
            .to_degrees();
        assert!((torsion.abs() - 55.0).abs() < 8.0, "{torsion}");
        signs.push(torsion > 0.0);
    }
    assert!(signs.windows(2).all(|pair| pair[0] != pair[1]));
}

#[test]
fn every_fragment_attaches_to_every_other_without_clashes() {
    for host in fragments() {
        for guest in fragments() {
            let mut editor = Draft::new();
            let placed = editor
                .placement()
                .place_fragment(host, Point3::origin())
                .unwrap();
            let handles = placed.atoms.iter().copied().collect::<BTreeMap<_, _>>();
            // The guest takes the place of the host's leaving atom: in place
            // of a leaving hydrogen, or toward where a leaving branch was.
            let parent = handles[&host.attachment_atom()];
            let leaving = handles[&host.leaving_atom()];
            let site = if element_of(&editor, leaving).atomic_number() == 1 {
                AttachmentSite::Hydrogen(leaving)
            } else {
                let toward = point(&editor, leaving) - point(&editor, parent);
                let branch = bond_distances(&editor, leaving, 1)
                    .into_keys()
                    .filter(|atom| *atom != parent)
                    .collect::<Vec<_>>();
                editor.topology.remove_atoms(branch).unwrap();
                AttachmentSite::Toward(toward)
            };
            let host_atoms = editor
                .topology()
                .atom_indices()
                .filter(|atom| *atom != leaving)
                .collect::<Vec<_>>();
            let attached = editor
                .placement()
                .attach_fragment(parent, guest, site)
                .unwrap_or_else(|e| panic!("{} on {}: {e:?}", guest.name(), host.name()));
            let label = format!("{} on {}", guest.name(), host.name());
            let length = ideal(
                element_of(&editor, parent),
                element_of(&editor, attached.attachment),
                guest.attachment_order(),
            );
            assert!((distance(&editor, parent, attached.attachment) - length).abs() < 1e-9);
            // Atoms more than two bonds apart across the new bond keep clear;
            // the closest such contacts (hydrogens of rigid rotors, as
            // tert-butyl peri to quinoline) are about 1.6 A.
            for (_, guest_atom) in &attached.atoms {
                let from_guest = bond_distances(&editor, *guest_atom, 2);
                for host_atom in &host_atoms {
                    if from_guest.contains_key(host_atom) {
                        continue;
                    }
                    let found = distance(&editor, *guest_atom, *host_atom);
                    assert!(found > 1.5, "{label}: {found:.2} A");
                }
            }
            let structure = editor.finish();
            assert_eq!(structure.topology().molecule_count(), 1, "{label}");
            Perception::of(structure.topology()).unwrap_or_else(|e| panic!("{label}: {e:?}"));
            assert_unique_names(&structure);
        }
    }
}

#[test]
fn fragments_attach_toward_directions_and_through_other_atoms() {
    let mut editor = Draft::new();
    let carbon = editor
        .placement()
        .place_atom(Atom::new(element("C")), Point3::origin())
        .unwrap();
    let phenyl = fragment("Phenyl").unwrap();
    assert_eq!(phenyl.kind(), FragmentKind::Group);
    let attached = editor
        .placement()
        .attach_fragment(
            carbon,
            phenyl,
            AttachmentSite::Toward(Vector3::new(0.0, 1.0, 0.0)),
        )
        .unwrap();
    assert_eq!(attached.atoms.len(), 11);
    assert!(attached.replaced_hydrogens.is_empty());
    let direction = point(&editor, attached.attachment) - point(&editor, carbon);
    assert!((direction.norm() - ideal(element("C"), element("C"), BondOrder::Single)).abs() < 1e-9);
    editor.placement().add_hydrogens([carbon]).unwrap();
    let structure = editor.finish();
    Perception::of(structure.topology()).unwrap();
    assert_eq!(structure.atom_count(), 15);

    // Pyridine through a carbon next to the nitrogen.
    let pyridine = fragment("pyridine").unwrap();
    let nitrogen = pyridine
        .topology()
        .atoms()
        .find(|(_, atom)| atom.element().atomic_number() == 7)
        .unwrap()
        .0;
    let ortho = pyridine
        .topology()
        .neighbors(nitrogen)
        .unwrap()
        .next()
        .unwrap();
    let ortho_pyridine = pyridine.with_attachment(ortho).unwrap();
    assert_eq!(ortho_pyridine.attachment_atom(), ortho);
    assert!(matches!(
        pyridine
            .with_attachment(nitrogen)
            .map_err(|error| error.kind().clone()),
        Err(AnalysisErrorKind::FragmentAtomWithoutHydrogen { .. })
    ));
    assert!(matches!(
        fragment("adamantane").map_err(|error| error.kind().clone()),
        Err(AnalysisErrorKind::UnknownFragment)
    ));
}

#[test]
fn cyclopentadiene_attaches_through_its_sp3_carbon() {
    let cyclopentadiene = fragment("cyclopentadiene").unwrap();
    assert_eq!(cyclopentadiene.kind(), FragmentKind::Ring);
    assert_eq!(cyclopentadiene.pubchem_cid(), 7612);
    assert_eq!(
        cyclopentadiene.locant(cyclopentadiene.attachment_atom()),
        Some("5")
    );
    assert_eq!(cyclopentadiene.attachment_order(), BondOrder::Single);
    let benzene = fragment("benzene").unwrap();
    let mut editor = Draft::new();
    let placed = editor
        .placement()
        .place_fragment(benzene, Point3::origin())
        .unwrap();
    let handles = placed.atoms.iter().copied().collect::<BTreeMap<_, _>>();
    let parent = handles[&benzene.attachment_atom()];
    let hydrogen = handles[&benzene.leaving_atom()];
    let attached = editor
        .placement()
        .attach_fragment(parent, cyclopentadiene, AttachmentSite::Hydrogen(hydrogen))
        .unwrap();
    // Five carbons and five hydrogens: the CH2 gives up one hydrogen.
    assert_eq!(attached.atoms.len(), 10);
    let carbon = attached.attachment;
    assert_eq!(element_of(&editor, carbon).atomic_number(), 6);
    assert_eq!(hydrogen_count(&editor, carbon), 1);
    assert_eq!(neighbors(&editor, carbon).len(), 4);
    let length = ideal(element("C"), element("C"), BondOrder::Single);
    assert!((distance(&editor, parent, carbon) - length).abs() < 1e-9);
    // The attachment carbon stays saturated; the ring keeps its two double
    // bonds.
    let new = attached
        .atoms
        .iter()
        .map(|(_, atom)| *atom)
        .collect::<BTreeSet<_>>();
    let doubles = editor
        .topology()
        .bonds()
        .filter(|(_, bond)| new.contains(&bond.a()) && new.contains(&bond.b()))
        .filter(|(_, bond)| bond.order() == BondOrder::Double)
        .map(|(_, bond)| [bond.a(), bond.b()])
        .collect::<Vec<_>>();
    assert_eq!(doubles.len(), 2);
    assert!(doubles.iter().all(|pair| !pair.contains(&carbon)));
    let structure = editor.finish();
    Perception::of(structure.topology()).unwrap();
    // 5-Phenylcyclopenta-1,3-diene, C11H10.
    assert_eq!(structure.atom_count(), 21);
}

#[test]
fn attaching_a_fragment_to_a_ligand_scales_with_the_ligand() {
    let single = adenylate_kinase();
    let large = large_structure(&single);
    let phenyl = fragment("phenyl").unwrap();
    let time = |structure: &Structure| {
        let mut editor = Draft::of(structure);
        let (_, ligand) = residue_atoms(&editor, "AP5");
        editor.placement().add_hydrogens(ligand.clone()).unwrap();
        let carbon = ligand
            .iter()
            .copied()
            .find(|atom| {
                element_of(&editor, *atom).atomic_number() == 6
                    && hydrogen_count(&editor, *atom) > 0
            })
            .unwrap();
        let hydrogens = neighbors(&editor, carbon)
            .into_iter()
            .filter(|n| element_of(&editor, *n).atomic_number() == 1)
            .collect::<Vec<_>>();
        // A first attachment deletes a hydrogen; the second, timed one then
        // runs in a draft with a deleted atom.
        let other = ligand
            .iter()
            .copied()
            .rev()
            .find(|atom| {
                *atom != carbon
                    && element_of(&editor, *atom).atomic_number() == 6
                    && hydrogen_count(&editor, *atom) > 0
            })
            .unwrap();
        let other_hydrogen = neighbors(&editor, other)
            .into_iter()
            .find(|n| element_of(&editor, *n).atomic_number() == 1)
            .unwrap();
        editor
            .placement()
            .attach_fragment(other, phenyl, AttachmentSite::Hydrogen(other_hydrogen))
            .unwrap();
        let start = std::time::Instant::now();
        editor
            .placement()
            .attach_fragment(carbon, phenyl, AttachmentSite::Hydrogen(hydrogens[0]))
            .unwrap();
        start.elapsed()
    };
    // The best of several runs, so load from other processes does not count.
    let best = |structure: &Structure| (0..5).map(|_| time(structure)).min().unwrap();
    let (small, big) = (best(&single), best(&large));
    assert!(
        big < small * 10 + std::time::Duration::from_millis(20),
        "{small:?} in one copy, {big:?} in 100k atoms"
    );
}

#[test]
fn fragments_on_linear_parents_turn_clear_of_their_surroundings() {
    // Phenyl on an acetylene carbon, with an atom an angstrom beside where
    // the ring's first torsion would put one of its carbons.
    let mut editor = Draft::new();
    let placed = editor
        .placement()
        .place_fragment(fragment("ethynyl").unwrap(), Point3::origin())
        .unwrap();
    let ethynyl = fragment("ethynyl").unwrap();
    let handles = placed.atoms.iter().copied().collect::<BTreeMap<_, _>>();
    let parent = handles[&ethynyl.attachment_atom()];
    let hydrogen = handles[&ethynyl.leaving_atom()];
    assert_eq!(
        editor.placement().atom_domains(parent).unwrap().shape,
        Some(AtomShape::Linear)
    );
    let phenyl = fragment("phenyl").unwrap();
    let mut trial = editor.clone();
    let first = trial
        .placement()
        .attach_fragment(parent, phenyl, AttachmentSite::Hydrogen(hydrogen))
        .unwrap();
    let ring_carbon = first
        .atoms
        .iter()
        .map(|(_, atom)| *atom)
        .find(|atom| *atom != first.attachment && element_of(&trial, *atom).atomic_number() == 6)
        .unwrap();
    // One angstrom outward from the ring carbon, away from the bond axis.
    let (start, end, carbon) = (
        point(&trial, parent),
        point(&trial, first.attachment),
        point(&trial, ring_carbon),
    );
    let axis = (end - start) / (end - start).norm();
    let foot = start + axis * (carbon - start).dot(axis);
    let outward = (carbon - foot) / (carbon - foot).norm();
    let obstacle_point = (carbon + outward).scaled(Length::from_angstrom(1.0).as_nm());
    let obstacle = editor
        .placement()
        .place_atom(Atom::new(element("Ar")), obstacle_point)
        .unwrap();
    let attached = editor
        .placement()
        .attach_fragment(parent, phenyl, AttachmentSite::Hydrogen(hydrogen))
        .unwrap();
    let closest = attached
        .atoms
        .iter()
        .map(|(_, atom)| distance(&editor, *atom, obstacle))
        .fold(f64::INFINITY, f64::min);
    assert!(closest > 2.0, "{closest:.2} A");
}

#[test]
fn ring_fragments_follow_their_numbering() {
    // Heteroatoms at their locants, as 0-based ring positions.
    let heteroatoms: &[(&str, &[(usize, &str)])] = &[
        ("pyridine", &[(0, "N")]),
        ("pyrimidine", &[(0, "N"), (2, "N")]),
        ("pyrazine", &[(0, "N"), (3, "N")]),
        ("pyrrole", &[(0, "N")]),
        ("furan", &[(0, "O")]),
        ("thiophene", &[(0, "S")]),
        ("imidazole", &[(0, "N"), (2, "N")]),
        ("pyrazole", &[(0, "N"), (1, "N")]),
        ("oxazole", &[(0, "O"), (2, "N")]),
        ("thiazole", &[(0, "S"), (2, "N")]),
        ("piperidine", &[(0, "N")]),
        ("piperazine", &[(0, "N"), (3, "N")]),
        ("morpholine", &[(0, "O"), (3, "N")]),
        ("tetrahydrofuran", &[(0, "O")]),
        ("indole", &[(0, "N")]),
        ("quinoline", &[(0, "N")]),
        ("benzimidazole", &[(0, "N"), (2, "N")]),
    ];
    // Attachments at their documented locants, as 0-based ring positions.
    let attachments: &[(&str, usize)] = &[
        ("pyridine", 3),
        ("pyrimidine", 1),
        ("pyrazine", 1),
        ("pyrrole", 0),
        ("furan", 1),
        ("thiophene", 1),
        ("imidazole", 0),
        ("pyrazole", 0),
        ("oxazole", 1),
        ("thiazole", 1),
        ("cyclopentadiene", 4),
        ("piperidine", 0),
        ("piperazine", 0),
        ("morpholine", 3),
        ("tetrahydrofuran", 1),
        ("naphthalene", 1),
        ("indole", 2),
        ("quinoline", 3),
        ("benzimidazole", 1),
    ];
    for fragment in fragments() {
        let molecule = fragment.topology();
        let order = molecule.atom_indices().collect::<Vec<_>>();
        let heavy = |atom| molecule.atom(atom).unwrap().element().atomic_number() != 1;
        let ring = order.iter().take_while(|atom| heavy(**atom)).count();
        // Hydrogens follow the heavy atoms, in their parents' order.
        assert!(
            order[ring..].iter().all(|atom| !heavy(*atom)),
            "{}",
            fragment.name()
        );
        let parents = order[ring..]
            .iter()
            .map(|h| {
                let parent = molecule.neighbors(*h).unwrap().next().unwrap();
                order.iter().position(|atom| *atom == parent).unwrap()
            })
            .collect::<Vec<_>>();
        assert!(
            parents.windows(2).all(|pair| pair[0] <= pair[1]),
            "{}",
            fragment.name()
        );
        if fragment.kind() == FragmentKind::Group {
            if fragment.name() != "phenyl" {
                assert_eq!(order[0], fragment.attachment_atom(), "{}", fragment.name());
            }
            continue;
        }
        // The ring atoms come first, each bonded to the next and the last to
        // the first: around the ring, or along the fused-ring numbering.
        for i in 0..ring {
            let (a, b) = (order[i], order[(i + 1) % ring]);
            assert!(
                molecule.bond_between(a, b).is_some(),
                "{}: ring positions {} and {} are not bonded",
                fragment.name(),
                i + 1,
                (i + 1) % ring + 1
            );
        }
        let symbol = |index: usize| molecule.atom(order[index]).unwrap().element().symbol();
        let expected = heteroatoms
            .iter()
            .find(|(name, _)| *name == fragment.name())
            .map_or(&[][..], |(_, atoms)| *atoms);
        for index in 0..ring {
            let element = expected
                .iter()
                .find(|(position, _)| *position == index)
                .map_or("C", |(_, symbol)| *symbol);
            assert_eq!(
                symbol(index),
                element,
                "{} position {}",
                fragment.name(),
                index + 1
            );
        }
        let attachment = attachments
            .iter()
            .find(|(name, _)| *name == fragment.name())
            .map_or(0, |(_, position)| *position);
        assert_eq!(
            order[attachment],
            fragment.attachment_atom(),
            "{}",
            fragment.name()
        );
    }

    // Placed benzene is named around its ring: C1 and C4 are para.
    let mut editor = Draft::new();
    let placed = editor
        .placement()
        .place_fragment(fragment("benzene").unwrap(), Point3::origin())
        .unwrap();
    let name = |atom: AtomIndex| editor.topology().label_atom_name(atom).unwrap().to_owned();
    let carbons = placed
        .atoms
        .iter()
        .map(|(_, atom)| *atom)
        .filter(|atom| element_of(&editor, *atom).atomic_number() == 6)
        .collect::<Vec<_>>();
    let names = carbons.iter().map(|atom| name(*atom)).collect::<Vec<_>>();
    assert_eq!(names, ["C1", "C2", "C3", "C4", "C5", "C6"]);
    for i in 0..6 {
        assert!(neighbors(&editor, carbons[i]).contains(&carbons[(i + 1) % 6]));
    }
    assert_eq!(bond_distances(&editor, carbons[0], 3)[&carbons[3]], 3);
}

/// The label atom names of `residue`'s atoms in `editor`, in handle order.
fn residue_names(editor: &Draft, atoms: impl IntoIterator<Item = AtomIndex>) -> Vec<String> {
    atoms
        .into_iter()
        .map(|atom| editor.topology().label_atom_name(atom).unwrap().to_owned())
        .collect()
}

#[test]
fn fragments_placed_alone_are_named_by_locant() {
    // Every ring atom is named by its locant, so a host reading "C4" finds
    // ring position 4; hydrogens are named after the atom carrying them.
    for fragment in fragments()
        .iter()
        .filter(|f| f.kind() == FragmentKind::Ring)
    {
        let mut editor = Draft::new();
        let placed = editor
            .placement()
            .place_fragment(fragment, Point3::origin())
            .unwrap();
        let names = residue_names(&editor, placed.atoms.iter().map(|(_, atom)| *atom));
        for ((local, atom), name) in placed.atoms.iter().zip(&names) {
            let element = element_of(&editor, *atom);
            if element.atomic_number() == 1 {
                let carrier = neighbors(&editor, *atom)[0];
                let carrier = residue_names(&editor, [carrier]).remove(0);
                let locant = &carrier[element_of(&editor, neighbors(&editor, *atom)[0])
                    .symbol()
                    .len()..];
                assert!(
                    name.starts_with(&format!("H{locant}")),
                    "{name} on {carrier}"
                );
            } else {
                let locant = fragment.locant(*local).unwrap();
                assert_eq!(
                    *name,
                    format!("{}{locant}", element.symbol()).to_ascii_uppercase()
                );
            }
        }
        let distinct = names.iter().collect::<BTreeSet<_>>();
        assert_eq!(distinct.len(), names.len(), "{}", fragment.name());
    }
    let mut editor = Draft::new();
    let placed = editor
        .placement()
        .place_fragment(fragment("pyridine").unwrap(), Point3::origin())
        .unwrap();
    assert_eq!(
        residue_names(&editor, placed.atoms.iter().map(|(_, atom)| *atom)),
        ["N1", "C2", "C3", "C4", "C5", "C6", "H2", "H3", "H4", "H5", "H6"]
    );
}

#[test]
fn fragments_attached_into_a_residue_take_free_names() {
    // A fragment attached into a residue keeps the residue's next free
    // numbers, since its own locants could collide with names already there.
    for host in ["pyridine", "naphthalene", "indole", "piperidine"] {
        let mut editor = Draft::new();
        let placed = editor
            .placement()
            .place_fragment(fragment(host).unwrap(), Point3::origin())
            .unwrap();
        let (parent, hydrogen) = placed
            .atoms
            .iter()
            .map(|(_, atom)| *atom)
            .filter(|atom| element_of(&editor, *atom).atomic_number() == 6)
            .find_map(|atom| {
                let hydrogen = neighbors(&editor, atom)
                    .into_iter()
                    .find(|n| element_of(&editor, *n).atomic_number() == 1)?;
                Some((atom, hydrogen))
            })
            .unwrap();
        let attached = editor
            .placement()
            .attach_fragment(
                parent,
                fragment("pyridine").unwrap(),
                AttachmentSite::Hydrogen(hydrogen),
            )
            .unwrap();
        let mut atoms = placed
            .atoms
            .iter()
            .map(|(_, atom)| *atom)
            .collect::<Vec<_>>();
        atoms.retain(|atom| editor.topology().atom(*atom).is_some());
        atoms.extend(attached.atoms.iter().map(|(_, atom)| *atom));
        let names = residue_names(&editor, atoms);
        let distinct = names.iter().collect::<BTreeSet<_>>();
        assert_eq!(distinct.len(), names.len(), "{host}: {names:?}");
    }
}

/// A topology atom's domains, perceived without a draft, are the domains a
/// draft perceives, for proteins, ligands, metal sites, hypervalent atoms,
/// charges, and radicals alike.
#[test]
fn topology_atoms_have_the_domains_of_draft_atoms() {
    let mut structures = [
        "CC(=O)Nc1ccccc1",
        "[NH4+].[O-]C(=O)C",
        "C[S+](C)C.CS(=O)C.OS(=O)(=O)O",
        "FS(F)(F)(F)(F)F.FP(F)(F)(F)F",
        "[CH2].[CH3].[NH]",
        "F[Xe](F)(F)(F)(F)(F)(F)F",
        "[Zn+2].N",
    ]
    .map(|smiles| {
        let topology = smiles::read(smiles).unwrap();
        let positions = Positions::zeros(topology.atom_count());
        Structure::new(topology, positions).unwrap()
    })
    .to_vec();
    for entry in ["9UOH", "1IRO"] {
        let path = format!(
            "{}/../kekule/tests/fixtures/mmcif/{entry}.cif",
            env!("CARGO_MANIFEST_DIR")
        );
        structures.push(
            kekule_io::mmcif::parse(&std::fs::read_to_string(path).unwrap())
                .unwrap()
                .interpret()
                .unwrap()
                .into_structure(),
        );
    }
    let mut unsupported = 0;
    for structure in structures {
        let mut editor = Draft::of(&structure);
        for (index, atom) in structure.topology().atoms() {
            let domains = atom_domains(structure.topology(), index).unwrap();
            match editor.placement().atom_domains(index) {
                Ok(draft) => assert_eq!(domains, draft, "{atom:?}"),
                Err(error) => {
                    let AnalysisErrorKind::UnsupportedGeometry { domains: count, .. } =
                        *error.kind()
                    else {
                        panic!("{atom:?}: {error}");
                    };
                    assert_eq!(domains.shape, None);
                    assert_eq!(domains.domain_count, count);
                    unsupported += 1;
                }
            }
        }
    }
    assert_eq!(unsupported, 1, "xenon's eight fluorides");
}

/// CHFClBr drawn flat in a Molfile, with a wedge (1) or a hash (6) on the
/// bond to F: F stands in front of the page or behind it, so the hydrogen
/// stands behind or in front. With `hydrogen`, the hydrogen is an explicit
/// atom drawn in the plane too.
pub(crate) fn flat_chfclbr(wedge: u8, hydrogen: bool) -> Structure {
    let (counts, hydrogen_atom, hydrogen_bond) = if hydrogen {
        (
            "  5  4",
            "    0.9000    0.6000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n",
            "  1  5  1  0\n",
        )
    } else {
        ("  4  3", "", "")
    };
    let text = format!(
        "CHFClBr
  kekule  01012600002D

{counts}  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    1.5000    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0
   -1.3000   -0.7500    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
    1.3000   -0.7500    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0
{hydrogen_atom}  1  2  1  {wedge}
  1  3  1  0
  1  4  1  0
{hydrogen_bond}M  END
$$$$
"
    );
    kekule_io::sdf::read(&text).unwrap()
}

/// How many stored stereo elements of `structure`'s one molecule its
/// coordinates contradict.
pub(crate) fn coordinate_disagreements(structure: &Structure) -> usize {
    Perception::of(structure.topology()).unwrap();
    let molecule = structure.topology();
    assert_eq!(molecule.molecule_count(), 1);
    assert_eq!(molecule.stereo_elements().count(), 1);
    infer_coordinate_stereo(
        molecule,
        structure.positions(),
        &CoordinateStereoOptions::default(),
    )
    .unwrap()
    .disagreements
    .len()
}

#[test]
fn a_hydrogen_added_to_a_flat_center_stands_where_its_stereo_puts_it() {
    for (wedge, side) in [(1, -1.0), (6, 1.0)] {
        let mut editor = Draft::of(&flat_chfclbr(wedge, false));
        let center = editor.topology().atom_indices().next().unwrap();
        let report = editor.placement().add_hydrogens([center]).unwrap();
        let hydrogen = report.hydrogens_of(center).next().unwrap();
        let height = point(&editor, hydrogen).z - point(&editor, center).z;
        assert!(height * side > 1.0, "wedge {wedge}: {height:.2} Å");
        let structure = editor.finish();
        assert_eq!(coordinate_disagreements(&structure), 0, "wedge {wedge}");
    }
}

#[test]
fn an_atom_attached_to_a_flat_center_takes_the_side_its_stereo_requires() {
    // The stored configuration outranks the requested direction.
    for (wedge, side) in [(1, -1.0), (6, 1.0)] {
        let mut editor = Draft::of(&flat_chfclbr(wedge, false));
        let center = editor.topology().atom_indices().next().unwrap();
        let attached = editor
            .placement()
            .attach_atom(
                center,
                Atom::new(element("C")),
                BondOrder::Single,
                AttachmentSite::Toward(Vector3::new(0.2, 0.0, 1.0)),
            )
            .unwrap();
        let height = point(&editor, attached.atom).z - point(&editor, center).z;
        assert!(height * side > 1.0, "wedge {wedge}: {height:.2} Å");
        let structure = editor.finish();
        assert_eq!(coordinate_disagreements(&structure), 0, "wedge {wedge}");
    }
}

#[test]
fn added_hydrogens_take_the_names_of_a_supplied_template() {
    // TRS is not among the bundled templates.
    let document = kekule_io::mmcif::parse(include_str!(
        "../../../kekule/tests/fixtures/components/components.cif"
    ))
    .unwrap();
    let library = ComponentLibrary::from_mmcif(&document).unwrap();
    let protonate = |components: Option<&ComponentLibrary>| {
        let mut editor = Draft::new();
        let position = |x| Point3::new(x, 0.0, 0.0).scaled(Length::from_angstrom(1.0).as_nm());
        let nitrogen = Atom::new(element("N")).with_formal_charge(1);
        let topology = &mut editor.topology;
        let carbon = topology.add_atom(Atom::new(element("C"))).unwrap();
        let nitrogen = topology.add_atom(nitrogen).unwrap();
        editor.positions.extend([position(0.0), position(1.5)]);
        let topology = &mut editor.topology;
        topology
            .add_bond(carbon, nitrogen, BondOrder::Single)
            .unwrap();
        let chain = topology.add_chain("A", None).unwrap();
        let residue = topology.add_residue(chain, "TRS").unwrap();
        for (atom, name) in [(carbon, "C1"), (nitrogen, "N")] {
            topology.set_atom_residue(atom, Some(residue)).unwrap();
            topology.set_label_atom_name(atom, Some(name)).unwrap();
        }
        let mut placement = editor.placement();
        if let Some(components) = components {
            placement = placement.with_components(components);
        }
        placement.add_hydrogens([carbon, nitrogen]).unwrap();
        let edited = editor.finish();
        let topology = edited.topology();
        topology
            .atom_indices()
            .map(|atom| topology.label_atom_name(atom).unwrap().to_owned())
            .collect::<Vec<_>>()
    };
    assert_eq!(
        protonate(Some(&library))[..],
        ["C1", "N", "H11", "H12", "H13", "HN1", "HN2", "HN3"]
    );
    assert_eq!(
        protonate(None)[..],
        ["C1", "N", "H1", "H2", "H3", "H4", "H5", "H6"]
    );
}

#[test]
fn only_symbol_and_digits_are_numbered() {
    assert_eq!(numbered("C21", "C"), Some(21));
    assert_eq!(numbered("c7", "C"), Some(7));
    assert_eq!(numbered("CL1", "C"), None);
    assert_eq!(numbered("CA", "C"), None);
    assert_eq!(numbered("C", "C"), None);
    assert_eq!(numbered("CL12", "CL"), Some(12));
    assert_eq!(numbered("H", "HE"), None);
}

#[test]
fn new_atoms_never_take_a_name_the_template_places_elsewhere() {
    use kekule_core::molecule::Element;
    use kekule_io::components::ComponentLibrary;
    use kekule_io::components::ResidueNames;
    let library = ComponentLibrary::bundled();
    let templates = Some((
        library.get("LEU").unwrap(),
        library.variants("LEU").collect(),
    ));
    let mut names = ResidueNames::new(templates, ["N", "CA", "C", "O", "CB"].map(str::to_owned));
    let hydrogen = Element::from_atomic_number(1).unwrap();
    let mut allocate = |parent| names.allocate(hydrogen, Some(parent));
    // The template's own names, then the N terminus's conventional one.
    assert_eq!(
        ["N", "N", "N", "CA", "CB", "CB"].map(&mut allocate),
        ["H", "H2", "H1", "HA", "HB2", "HB3"]
    );
    // Elsewhere, numbers that no template name or terminal convention uses.
    assert_eq!(allocate("CB"), "H4");
    assert_eq!(allocate("N"), "H3");
}

#[test]
fn a_template_atom_taken_by_its_alternate_name_is_taken() {
    use kekule_core::molecule::Element;
    use kekule_io::components::ComponentLibrary;
    use kekule_io::components::ResidueNames;
    let library = ComponentLibrary::bundled();
    let templates = Some((
        library.get("LEU").unwrap(),
        library.variants("LEU").collect(),
    ));
    // `1HB` is the older name of `HB2`.
    let mut names = ResidueNames::new(templates, ["CA", "CB", "1HB"].map(str::to_owned));
    let hydrogen = Element::from_atomic_number(1).unwrap();
    assert_eq!(names.allocate(hydrogen, Some("CB")), "HB3");
}
