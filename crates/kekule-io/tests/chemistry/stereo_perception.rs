//! Which centers, double bonds and axes are stereogenic, and the stereo that
//! coordinates give them.

use kekule_core::topology::Rewrite;
use std::collections::BTreeMap;

use kekule_chem::perception::Perception;
use kekule_chem::stereo::cip::assign_cip_descriptors;
use kekule_chem::stereo::cleanup::{
    cleanup_stereo, detect_stereo_candidates, detect_stereo_candidates_with, StereoCandidate,
};
use kekule_chem::stereo::coordinates::{
    infer_coordinate_stereo, materialize_coordinate_stereo, CoordinateStereoOptions,
};
use kekule_core::math::Point3;
use kekule_core::molecule::BondOrder;
use kekule_core::stereo::{
    StereoCarrier, StereoElement, StereoElementKind, TetrahedralOrientation, TetrahedralStereo,
};
use kekule_core::structure::Positions;
use kekule_core::topology::{AtomIndex, Topology};
use kekule_io::components::ComponentLibrary;

use crate::support::read_smiles_with_report;

type V = [f64; 3];

fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn add(a: V, b: V) -> V {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn scale(a: V, s: f64) -> V {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit(a: V) -> V {
    scale(a, 1.0 / dot(a, a).sqrt())
}

fn smiles(text: &str) -> Topology {
    let molecule =
        kekule_chem::smiles::read(text).unwrap_or_else(|error| panic!("{text}: {error}"));
    Perception::perceive(&molecule).unwrap();
    molecule
}

/// Canonical SMILES of `molecule` under its default perception.
fn canonical_smiles(molecule: &Topology) -> String {
    let perception = Perception::perceive(molecule).unwrap();
    kekule_chem::smiles::write_with(
        (molecule, &perception),
        &kekule_chem::smiles::SmilesWriteOptions::canonical(),
    )
    .unwrap()
}

fn positions(points: &[V]) -> Positions {
    Positions::from_angstrom(
        points
            .iter()
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect::<Vec<_>>(),
    )
    .unwrap()
}

/// The molecule with the stereo its coordinates give it.
fn from_coordinates(molecule: &Topology, points: &[V]) -> Topology {
    from_coordinates_with(molecule, points, CoordinateStereoOptions::default())
}

fn from_coordinates_with(
    molecule: &Topology,
    points: &[V],
    options: CoordinateStereoOptions,
) -> Topology {
    let out = materialize_coordinate_stereo(molecule, &positions(points), &options)
        .unwrap()
        .topology;
    Perception::perceive(&out).unwrap();
    out
}

fn focus(molecule: &Topology, kind: &StereoElementKind) -> String {
    match kind {
        StereoElementKind::Tetrahedral(stereo) => stereo.center.index().to_string(),
        StereoElementKind::DoubleBond(stereo) => {
            let (a, b) = (stereo.left.index(), stereo.right.index());
            format!("{}={}", a.min(b), a.max(b))
        }
        StereoElementKind::Axis(stereo) => {
            let (a, b) = molecule.bond(stereo.axis).unwrap().endpoints();
            format!("{}-{}", a.index().min(b.index()), a.index().max(b.index()))
        }
        other => unimplemented!("{other:?}"),
    }
}

/// CIP labels by focus; `-` for an element CIP leaves unlabelled.
fn labels(molecule: &Topology) -> BTreeMap<String, String> {
    let ranked = molecule.clone();
    let mut perception = Perception::perceive(&ranked).unwrap();
    let report = assign_cip_descriptors(&ranked, &mut perception).unwrap();
    ranked
        .stereo_elements()
        .map(|(id, element)| {
            let label = report
                .assigned
                .iter()
                .find(|assignment| assignment.element == id)
                .map_or_else(|| "-".to_owned(), |a| a.descriptor.to_string());
            (focus(&ranked, &element.kind), label)
        })
        .collect()
}

/// Candidates by element symbol and atom index (`P2`, `C1=C2`).
fn candidates(molecule: &Topology) -> Vec<String> {
    let name = |atom: AtomIndex| {
        format!(
            "{}{}",
            molecule.atom(atom).unwrap().element().symbol(),
            atom.index()
        )
    };
    detect_stereo_candidates(molecule)
        .unwrap()
        .into_iter()
        .map(|candidate| match candidate {
            StereoCandidate::Tetrahedral { center, .. } => name(center),
            StereoCandidate::DoubleBond { left, right, .. } => {
                format!("{}={}", name(left.min(right)), name(left.max(right)))
            }
            other => unimplemented!("{other:?}"),
        })
        .collect()
}

/// A deterministic 3D embedding of an acyclic molecule: tetrahedral or, at
/// atoms with a double bond, trigonal directions from each atom, children in
/// atom order. Atoms in `swap` trade their first two children.
fn embed(molecule: &Topology, swap: &[usize]) -> Vec<V> {
    let n = molecule.atom_count();
    let ids: Vec<AtomIndex> = molecule.atom_indices().collect();
    let mut placed: Vec<Option<V>> = vec![None; n];
    let mut parent: Vec<Option<usize>> = vec![None; n];
    placed[0] = Some([0.0; 3]);
    let mut queue = std::collections::VecDeque::from([0usize]);
    while let Some(i) = queue.pop_front() {
        let p = placed[i].unwrap();
        let mut children: Vec<usize> = molecule
            .neighbors(ids[i])
            .unwrap()
            .map(AtomIndex::index)
            .filter(|&j| placed[j].is_none())
            .collect();
        children.sort_unstable();
        if swap.contains(&i) && children.len() >= 2 {
            children.swap(0, 1);
        }
        let trigonal = molecule
            .incident_bonds(ids[i])
            .unwrap()
            .any(|(_, bond)| bond.order() == BondOrder::Double)
            && matches!(
                molecule.atom(ids[i]).unwrap().element().symbol(),
                "C" | "N" | "O"
            );
        let directions: Vec<V> = match parent[i] {
            None if trigonal => vec![[1.0, 0.0, 0.0], [-0.5, 0.866, 0.0], [-0.5, -0.866, 0.0]],
            None => {
                let s = 1.0 / 3f64.sqrt();
                vec![[s, s, s], [s, -s, -s], [-s, s, -s], [-s, -s, s]]
            }
            Some(q) => {
                let u = unit(sub(placed[q].unwrap(), p));
                let r = match parent[q] {
                    Some(g) => sub(placed[g].unwrap(), placed[q].unwrap()),
                    None if u[0].abs() < 0.9 => [1.0, 0.0, 0.0],
                    None => [0.0, 1.0, 0.0],
                };
                let v = unit(sub(r, scale(u, dot(r, u))));
                let w = cross(u, v);
                let (along, across, turns): (f64, f64, &[f64]) = if trigonal {
                    (-0.5, 0.866, &[180.0, 0.0])
                } else {
                    (-1.0 / 3.0, 0.9428, &[180.0, 300.0, 60.0])
                };
                turns
                    .iter()
                    .map(|t| {
                        let t = t.to_radians();
                        add(
                            scale(u, along),
                            scale(add(scale(v, t.cos()), scale(w, t.sin())), across),
                        )
                    })
                    .collect()
            }
        };
        for (k, j) in children.into_iter().enumerate() {
            placed[j] = Some(add(p, scale(directions[k], 1.5)));
            parent[j] = Some(i);
            queue.push_back(j);
        }
    }
    placed.into_iter().map(Option::unwrap).collect()
}

fn mirror(points: &[V]) -> Vec<V> {
    points.iter().map(|p| [p[0], p[1], -p[2]]).collect()
}

/// A bundled dictionary component with its ideal coordinates.
fn component(id: &str) -> (Topology, Vec<V>) {
    let interpretation = ComponentLibrary::bundled()
        .get(id)
        .unwrap()
        .interpret()
        .unwrap();
    let structure = interpretation.structure();
    first_molecule(structure)
}

/// The first molecule of `structure`, perceived, with its positions.
fn first_molecule(structure: &kekule_core::structure::Structure) -> (Topology, Vec<V>) {
    let first = structure.topology().molecule(0).unwrap();
    let points = first
        .atom_indices()
        .iter()
        .map(|&atom| {
            let p = structure.positions().values()[atom.index()];
            [p.x, p.y, p.z]
        })
        .collect();
    let (molecule, _) = first.to_topology();
    Perception::perceive(&molecule).unwrap();
    (molecule, points)
}

fn without_stereo(molecule: &Topology) -> Topology {
    let mut editor = molecule.edit();
    let ids: Vec<_> = molecule.stereo_element_ids().collect();
    for id in ids {
        editor.remove_stereo_element(id).unwrap();
    }
    let (out, _) = editor.finish().unwrap();
    Perception::perceive(&out).unwrap();
    out
}

fn sdf(text: &str) -> (Topology, Vec<V>) {
    let structure = kekule_io::sdf::records(text.as_bytes())
        .next()
        .expect("one record")
        .unwrap()
        .molfile
        .structure;
    first_molecule(&structure)
}

#[test]
fn heteroatom_centers_are_stereogenic_only_where_their_ligands_stay_distinct() {
    for (source, atom, expected) in [
        // Terminal O, OH and O- interchange by proton transfer and resonance.
        ("COP(=O)(OCC)OC(C)C", "P2", true),
        ("COP(=O)(O)OCC", "P2", false),
        ("COP(=O)([O-])OCC", "P2", false),
        ("COP(=O)([O-])O", "P2", false),
        ("CP(=O)(O)CC", "P1", false),
        ("CP(=O)(O)OC", "P1", false),
        ("CCS(=O)O", "S2", false),
        ("CCS(=O)[O-]", "S2", false),
        ("CC[Se](=O)O", "Se2", false),
        ("CCS(=O)OC", "S2", true),
        // Different chalcogens or isotopes keep a phosphorus stereogenic.
        ("COP(=S)(O)OCC", "P2", true),
        ("COP(=S)([O-])OCC", "P2", true),
        ("COP(=O)([18OH])OCC", "P2", true),
        ("CS(=O)CC", "S1", true),
        ("C[S+]([O-])CC", "S1", true),
        ("CS(C)=O", "S1", false),
        ("CS(=O)(=O)CC", "S1", false),
        ("CS(=O)(=N)CC", "S1", true),
        ("CC(C)(C)S(N)=O", "S4", true),
        ("C[S+](CC)CCC", "S1", true),
        ("CP(CC)c1ccccc1", "P1", true),
        ("CP(=O)(CC)c1ccccc1", "P1", true),
        // Nitrogen: inversion and hydrogen exchange.
        ("CN(CC)CCC", "N1", false),
        ("C[NH+](CC)CCC", "N1", false),
        ("C[N+]([H])(CC)CCC", "N1", false),
        ("C[N+]([2H])(CC)CCC", "N1", false),
        ("C[N+](CC)(CCC)Cc1ccccc1", "N1", true),
        ("C[N+]([O-])(CC)CCC", "N1", true),
        ("CC1CN1C", "N3", true),
        ("CC1C[NH+]1C", "N3", true),
        ("CC(=O)N(C)CC", "N3", false),
        // Bridgehead nitrogens cannot invert, even next to an aryl ring or a
        // carbonyl: Tröger's base, a 2-quinuclidone and protonated quinine.
        ("CC1=CC2=C(C=C1)N1CC3=C(C=CC(C)=C3)N(C2)C1", "N7", true),
        ("CC1=CC2=C(C=C1)N1CC3=C(C=CC(C)=C3)N(C2)C1", "N16", true),
        ("CC1CC2CCN1C(=O)C2", "N6", true),
        ("COc1ccc2nccc(C(O)C3CC4CC[NH+]3CC4C=C)c2c1", "N17", true),
        // A bridgehead whose rings are large enough to flatten it inverts
        // next to a carbonyl, as the lactam nitrogen of a piperidinone fused
        // into a macrocycle; without the carbonyl it stays a bridgehead.
        ("O=C1C2CCCN1CCCCCCCCC2", "N6", false),
        ("C1C2CCCN1CCCCCCCCC2", "N5", true),
        ("C[Si](CC)(O)c1ccccc1", "Si1", true),
        ("[2H]C(C)O", "C1", true),
        ("OC(C[2H])(C[2H])C", "C1", false),
        ("[2H]C([2H])(C)O", "C1", false),
        ("[13CH3]C(O)C", "C1", true),
    ] {
        let found = candidates(&smiles(source));
        assert_eq!(
            found.iter().any(|name| name == atom),
            expected,
            "{source}: {found:?}"
        );
    }
}

#[test]
fn hydrogen_storage_does_not_change_heteroatom_stereogenicity() {
    for (source, element, expected) in [
        ("COP(=O)(O)OCC", "P", 0),
        ("CCS(=O)O", "S", 0),
        ("COP(=S)(O)OCC", "P", 1),
        ("C[NH+](CC)CCC", "N", 0),
        ("CC1C[NH+]1C", "N", 1),
    ] {
        let mut molecule = smiles(source);
        let perception = Perception::perceive(&molecule).unwrap();
        molecule = kekule_chem::hydrogens::add_hydrogens(&molecule, &perception)
            .unwrap()
            .topology;
        Perception::perceive(&molecule).unwrap();
        let count = candidates(&molecule)
            .iter()
            .filter(|name| name.starts_with(element) && !name.contains('='))
            .filter(|name| name[element.len()..].chars().all(|c| c.is_ascii_digit()))
            .count();
        assert_eq!(count, expected, "{source}");
    }
}

#[test]
fn phosphates_get_no_configuration_from_coordinates() {
    let molecule = smiles("COP(=O)(O)OCC");
    assert_eq!(
        labels(&from_coordinates(&molecule, &embed(&molecule, &[]))),
        BTreeMap::new()
    );
    for id in ["ATP", "ADP", "NAD", "FAD", "COA", "GTP", "GDP"] {
        let (molecule, points) = component(id);
        let read = from_coordinates(&without_stereo(&molecule), &points);
        for (focus, _) in labels(&read) {
            let Ok(index) = focus.parse::<usize>() else {
                continue;
            };
            let atom = molecule.atom_indices().nth(index).unwrap();
            let symbol = molecule.atom(atom).unwrap().element().symbol();
            assert_ne!(symbol, "P", "{id}: stereo at {focus}");
        }
    }
    // A phosphorothioate keeps its configuration, and the mirror image
    // inverts it.
    let molecule = smiles("COP(=S)(O)OCC");
    let points = embed(&molecule, &[]);
    let label = labels(&from_coordinates(&molecule, &points))["2"].clone();
    let mirrored = labels(&from_coordinates(&molecule, &mirror(&points)))["2"].clone();
    assert!(
        matches!((label.as_str(), mirrored.as_str()), ("R", "S") | ("S", "R")),
        "{label} {mirrored}"
    );
}

#[test]
fn trogers_base_nitrogens_keep_their_configurations_from_3d() {
    let (read, points) = sdf(include_str!("../../../kekule/tests/fixtures/cip/VS132.sdf"));
    let nitrogens: Vec<String> = read
        .atom_indices()
        .filter(|&atom| read.atom(atom).unwrap().element().symbol() == "N")
        .map(|atom| atom.index().to_string())
        .collect();
    let expected: BTreeMap<_, _> = nitrogens
        .iter()
        .map(|n| (n.clone(), "S".to_owned()))
        .collect();
    assert_eq!(nitrogens.len(), 2);
    assert_eq!(labels(&read), expected);
    assert_eq!(
        labels(&from_coordinates(&without_stereo(&read), &points)),
        expected
    );
}

#[test]
fn a_protonated_amine_gets_no_configuration_from_coordinates() {
    let protonated = smiles("C[NH+](CC)CCC");
    let points = embed(&protonated, &[]);
    assert_eq!(
        labels(&from_coordinates(&protonated, &points)),
        BTreeMap::new()
    );
    let aziridinium = smiles("C[NH+]1CC1(C)C");
    let read = from_coordinates(&aziridinium, &aziridinium_points());
    assert!(labels(&read).contains_key("1"), "{:?}", labels(&read));
}

/// 1,2,2-trimethylaziridinium: N1, ring C2 and C3, methyls; the N-H implicit.
fn aziridinium_points() -> Vec<V> {
    vec![
        [-1.2, 0.9, 0.6],  // C0 methyl on N
        [0.0, 0.0, 0.0],   // N1
        [1.4, 0.4, 0.0],   // C2 ring CH2
        [0.8, -0.9, 0.0],  // C3 ring C(Me)2
        [1.2, -1.6, 1.2],  // C4 methyl
        [1.2, -1.6, -1.2], // C5 methyl
    ]
}

#[test]
fn square_planar_and_flattened_metal_centers_get_no_configuration() {
    let molecule = smiles("N[Pt](Cl)(Br)I");
    for twist in [0.05, 0.2, 0.4] {
        // Atoms N0, Pt1, Cl2, Br3, I4; trans pairs N/Br and Cl/I.
        let points = [
            [2.0, 0.0, twist],
            [0.0, 0.0, 0.0],
            [0.0, 2.3, -twist],
            [-2.4, 0.0, twist],
            [0.0, -2.6, -twist],
        ];
        let read = from_coordinates(&molecule, &points);
        assert_eq!(read.stereo_elements().count(), 0, "twist {twist}");
    }
    // A tetrahedral arrangement of the same ligands keeps one.
    let s = 1.0 / 3f64.sqrt();
    let points = [
        [2.0 * s, 2.0 * s, 2.0 * s],
        [0.0, 0.0, 0.0],
        [2.3 * s, -2.3 * s, -2.3 * s],
        [-2.4 * s, 2.4 * s, -2.4 * s],
        [-2.6 * s, -2.6 * s, 2.6 * s],
    ];
    assert_eq!(
        from_coordinates(&molecule, &points)
            .stereo_elements()
            .count(),
        1
    );
}

/// Alanine with its alpha carbon `offset` Å out of the plane of its three
/// heavy neighbors.
fn alanine_at(offset: f64) -> (Topology, Vec<V>) {
    let molecule = smiles("CC(N)C(=O)O");
    let mut points = embed(&molecule, &[]);
    let centroid = scale(add(add(points[0], points[2]), points[3]), 1.0 / 3.0);
    let normal = unit(cross(sub(points[2], points[0]), sub(points[3], points[0])));
    points[1] = add(centroid, scale(normal, offset));
    (molecule, points)
}

#[test]
fn a_nearly_flat_center_gets_no_configuration() {
    let label = |offset: f64| {
        let (molecule, points) = alanine_at(offset);
        labels(&from_coordinates(&molecule, &points))
            .get("1")
            .cloned()
    };
    let up = label(0.3).unwrap();
    let down = label(-0.3).unwrap();
    assert_ne!(up, down);
    // Bonds of 1.5 Å: 0.1 Å out of plane is about 4°, 0.15 Å about 6°.
    assert_eq!(label(0.15).as_deref(), Some(up.as_str()));
    for offset in [0.1, 0.01, 1e-6, -1e-6, -0.01, -0.1] {
        assert_eq!(label(offset), None, "offset {offset}");
    }
}

#[test]
fn a_nearly_flat_center_leaves_an_asserted_configuration_standing() {
    for source in ["C[C@H](N)C(=O)O", "C[C@@H](N)C(=O)O"] {
        let molecule = smiles(source);
        let (_, flat) = alanine_at(1e-4);
        let inferred =
            infer_coordinate_stereo(&molecule, &positions(&flat), &Default::default()).unwrap();
        assert!(inferred.disagreements.is_empty(), "{source}");
        assert!(inferred.elements.is_empty(), "{source}");
    }
}

#[test]
fn coordinate_labels_survive_rounding_and_atom_order() {
    for offset in [0.3, -0.3, 0.2] {
        let (molecule, points) = alanine_at(offset);
        let rounded: Vec<V> = points
            .iter()
            .map(|p| p.map(|x| (x * 1e4).round() / 1e4))
            .collect();
        let label = labels(&from_coordinates(&molecule, &points));
        assert_eq!(labels(&from_coordinates(&molecule, &rounded)), label);
        // The same atoms in reverse order.
        let reversed = smiles("OC(=O)C(N)C");
        let map = [5usize, 3, 4, 1, 2, 0];
        let mut moved = vec![[0.0; 3]; 6];
        for (old, &new) in map.iter().enumerate() {
            moved[new] = points[old];
        }
        assert_eq!(
            labels(&from_coordinates(&reversed, &moved)).get("3"),
            label.get("1"),
            "offset {offset}"
        );
    }
}

/// But-2-ene twisted by `degrees` about its double bond: C0, C1=C2, C3.
fn butene(degrees: f64) -> [V; 4] {
    let t = degrees.to_radians();
    [
        [-0.7, 1.2, 0.0],
        [0.0, 0.0, 0.0],
        [1.34, 0.0, 0.0],
        [2.04, 1.2 * t.cos(), 1.2 * t.sin()],
    ]
}

#[test]
fn a_double_bond_twisted_near_90_degrees_gets_no_configuration() {
    let molecule = smiles("CC=CC");
    let label = |degrees: f64| {
        labels(&from_coordinates(&molecule, &butene(degrees)))
            .get("1=2")
            .cloned()
    };
    assert_eq!(label(10.0).as_deref(), Some("Z"));
    assert_eq!(label(80.0).as_deref(), Some("Z"));
    assert_eq!(label(100.0).as_deref(), Some("E"));
    assert_eq!(label(170.0).as_deref(), Some("E"));
    for degrees in [86.0, 89.99, 90.0, 90.01, 94.0] {
        assert_eq!(label(degrees), None, "{degrees}°");
    }
}

#[test]
fn every_double_bond_substituent_must_agree() {
    // F0 C1(Cl2) = C3(Br4) I5, twisted 90°: the carrier first in atom order
    // must not decide E or Z.
    let twisted = |left: [usize; 2]| {
        let mut points = vec![[0.0; 3]; 6];
        points[1] = [0.0, 0.0, 0.0];
        points[3] = [1.34, 0.0, 0.0];
        points[left[0]] = [-0.7, 1.2, 0.0];
        points[left[1]] = [-0.7, -1.2, 0.0];
        points[4] = [2.04, 0.0, 1.2];
        points[5] = [2.04, 0.0, -1.2];
        points
    };
    for (source, left) in [("FC(Cl)=C(Br)I", [0, 2]), ("ClC(F)=C(Br)I", [2, 0])] {
        let molecule = smiles(source);
        let read = from_coordinates(&molecule, &twisted(left));
        assert_eq!(read.stereo_elements().count(), 0, "{source}");
    }
    // Both substituents on one side of the bond describe no configuration.
    let molecule = smiles("FC(Cl)=C(Br)I");
    let points = vec![
        [-0.7, 1.2, 0.0],
        [0.0, 0.0, 0.0],
        [-0.7, 1.0, 0.3],
        [1.34, 0.0, 0.0],
        [2.04, 1.2, 0.0],
        [2.04, -1.2, 0.0],
    ];
    assert_eq!(
        from_coordinates(&molecule, &points)
            .stereo_elements()
            .count(),
        0
    );
    // A planar drawing gives the same E/Z from either atom order.
    let planar = |left: [usize; 2]| {
        let mut points = vec![[0.0; 3]; 6];
        points[1] = [0.0, 0.0, 0.0];
        points[3] = [1.34, 0.0, 0.0];
        points[left[0]] = [-0.7, 1.2, 0.0];
        points[left[1]] = [-0.7, -1.2, 0.0];
        points[4] = [2.04, 1.2, 0.0];
        points[5] = [2.04, -1.2, 0.0];
        points
    };
    let first = labels(&from_coordinates(&smiles("FC(Cl)=C(Br)I"), &planar([0, 2])));
    let second = labels(&from_coordinates(&smiles("ClC(F)=C(Br)I"), &planar([2, 0])));
    assert_eq!(first.values().collect::<Vec<_>>(), ["Z"]);
    assert_eq!(second.values().collect::<Vec<_>>(), ["Z"]);
}

/// Biphenyl-like rings: ring A around (-2.15, 0, 0) and ring B around
/// (2.15, 0, 0), twisted by `degrees` about the x axis.
fn biaryl(ring_a: [usize; 6], ring_b: [usize; 6], degrees: f64, n: usize) -> Vec<V> {
    let mut points = vec![[0.0; 3]; n];
    let twist = degrees.to_radians();
    for (k, &atom) in ring_a.iter().enumerate() {
        let t = (60.0 * k as f64).to_radians();
        points[atom] = [-2.15 + 1.4 * t.cos(), 1.4 * t.sin(), 0.0];
    }
    for (k, &atom) in ring_b.iter().enumerate() {
        let t = (180.0 - 60.0 * k as f64).to_radians();
        let y = 1.4 * t.sin();
        points[atom] = [2.15 + 1.4 * t.cos(), y * twist.cos(), y * twist.sin()];
    }
    points
}

#[test]
fn an_axis_needs_distinct_substituents_at_each_end() {
    let axes = |molecule: &Topology, points: &[V]| {
        infer_coordinate_stereo(
            molecule,
            &positions(points),
            &CoordinateStereoOptions { infer_axes: true },
        )
        .unwrap()
        .elements
        .iter()
        .filter(|element| matches!(element.kind, StereoElementKind::Axis(_)))
        .count()
    };
    let biphenyl = smiles("c1ccccc1-c1ccccc1");
    let points = biaryl([5, 0, 1, 2, 3, 4], [6, 7, 8, 9, 10, 11], 40.0, 12);
    assert_eq!(axes(&biphenyl, &points), 0);
    // 2,2'-dimethylbiphenyl: M at +60°, P at -60°; nearly planar, none.
    let molecule = smiles("Cc1ccccc1-c1ccccc1C");
    let out = |points: &mut Vec<V>, ring_center: V, from: usize, to: usize| {
        points[to] = add(
            points[from],
            scale(unit(sub(points[from], ring_center)), 1.5),
        );
    };
    for (degrees, expected) in [(60.0, Some("M")), (-60.0, Some("P")), (2.0, None)] {
        let mut points = biaryl([6, 1, 2, 3, 4, 5], [7, 8, 9, 10, 11, 12], degrees, 14);
        out(&mut points, [-2.15, 0.0, 0.0], 1, 0);
        out(&mut points, [2.15, 0.0, 0.0], 12, 13);
        let read = from_coordinates_with(
            &molecule,
            &points,
            CoordinateStereoOptions { infer_axes: true },
        );
        let found: Vec<String> = labels(&read).into_values().collect();
        assert_eq!(
            found,
            expected.map(str::to_owned).into_iter().collect::<Vec<_>>(),
            "{degrees}°"
        );
    }
}

#[test]
fn bridgeheads_of_achiral_cages_are_not_stereogenic() {
    for source in [
        "C1CN2CCC1CC2",          // quinuclidine
        "C1CN2CCN1CC2",          // DABCO
        "C1CC2CCC1C2",           // norbornane
        "C1CC2CCC1CC2",          // bicyclo[2.2.2]octane
        "C1CC2CCCC(C1)C2",       // bicyclo[3.3.1]nonane
        "C1C2CC3CC1CC(C2)C3",    // adamantane
        "NC12CC3CC(CC(C3)C1)C2", // amantadine
        "C12C3C4C1C5C2C3C45",    // cubane
        "OC1CN2CCC1CC2",         // 3-quinuclidinol: only C3
        "C[N+]12CC[N+](C)(CC1)CC2",
    ] {
        let molecule = smiles(source);
        let found = candidates(&molecule);
        let expected: Vec<String> = if source.starts_with("OC1") {
            vec!["C1".to_owned()]
        } else {
            Vec::new()
        };
        assert_eq!(found, expected, "{source}");
    }
    // Bridgeheads that a substituent makes stereogenic keep their
    // configurations: camphor, 2-norbornanol, a 2,5-disubstituted quinuclidine,
    // and both nitrogens of Tröger's base. So do bridgeheads that only a
    // mirror exchanges, as tropane's (1R,5S).
    for (source, expected) in [
        ("CN1C2CCC1CCC2", vec!["C2", "C5"]),
        ("CC1(C)C2CCC1(C)C(=O)C2", vec!["C3", "C6"]),
        ("OC1CC2CCC1C2", vec!["C1", "C3", "C6"]),
        ("CC1CN2CC(C)C1CC2", vec!["C1", "N3", "C5", "C7"]),
        (
            "CC1=CC2=C(C=C1)N1CC3=C(C=CC(C)=C3)N(C2)C1",
            vec!["N7", "N16"],
        ),
    ] {
        assert_eq!(candidates(&smiles(source)), expected, "{source}");
    }
    // Rings that can also fuse trans keep both junctions: decalin and
    // bicyclo[3.3.0]octane; 1,4-dimethylcyclohexane keeps its r/s pair and
    // trihydroxyglutaric acid its pseudoasymmetric center.
    for (source, count) in [
        ("C1CCC2CCCCC2C1", 2),
        ("C1CC2CCCC2C1", 2),
        ("CC1CCC(C)CC1", 2),
        ("OC(=O)C(O)C(O)C(O)C(=O)O", 3),
    ] {
        assert_eq!(candidates(&smiles(source)).len(), count, "{source}");
    }
}

/// Quinuclidine and DABCO: N2 at the top, atom 5 at the bottom, bridges
/// 2-1-0-5, 2-3-4-5 and 2-7-6-5.
fn cage_points() -> Vec<V> {
    let mut points = vec![[0.0; 3]; 8];
    points[2] = [0.0, 0.0, 1.25];
    points[5] = [0.0, 0.0, -1.25];
    for (k, (up, down)) in [(1, 0), (3, 4), (7, 6)].into_iter().enumerate() {
        let t = (120.0 * k as f64).to_radians();
        points[up] = [1.45 * t.cos(), 1.45 * t.sin(), 0.75];
        points[down] = [1.45 * t.cos(), 1.45 * t.sin(), -0.75];
    }
    points
}

#[test]
fn achiral_cages_read_from_3d_write_the_smiles_of_the_plain_molecule() {
    for source in ["C1CN2CCC1CC2", "C1CN2CCN1CC2"] {
        let molecule = smiles(source);
        let read = from_coordinates(&molecule, &cage_points());
        assert_eq!(read.stereo_elements().count(), 0, "{source}");
        assert_eq!(canonical_smiles(&read), canonical_smiles(&molecule));
    }
}

/// RDKit MMFF geometries, and the same with 0.03 Å of noise, of centers in
/// three- and four-membered rings and strained cages, each with explicit
/// hydrogens and without: name, variant, `H` or `heavy`, SMILES in
/// coordinate order, coordinates.
const STRAINED_CENTERS: &str =
    include_str!("../../../kekule/tests/fixtures/stereo/strained_centers.tsv");

#[test]
fn strained_centers_read_from_3d_with_and_without_hydrogens() {
    let mut forms: BTreeMap<(&str, &str), Vec<String>> = BTreeMap::new();
    for line in STRAINED_CENTERS.lines() {
        let [name, variant, hydrogens, source, coordinates] =
            line.split('\t').collect::<Vec<_>>()[..]
        else {
            panic!("{line}");
        };
        let molecule = smiles(source);
        let points: Vec<V> = coordinates
            .split(';')
            .map(|point| {
                let xyz: Vec<f64> = point.split(',').map(|x| x.parse().unwrap()).collect();
                [xyz[0], xyz[1], xyz[2]]
            })
            .collect();
        let read = from_coordinates(&without_stereo(&molecule), &points);
        let expected = labels(&molecule);
        assert!(!expected.is_empty(), "{name} {variant} {hydrogens}");
        assert_eq!(labels(&read), expected, "{name} {variant} {hydrogens}");
        let mut heavy = read.clone();
        heavy =
            kekule_chem::hydrogens::remove_hydrogens(&heavy, &Perception::perceive(&read).unwrap())
                .unwrap()
                .topology;
        forms
            .entry((name, variant))
            .or_default()
            .push(canonical_smiles(&heavy));
    }
    assert_eq!(forms.len(), 60);
    for ((name, variant), forms) in forms {
        assert_eq!(forms.len(), 2, "{name} {variant}");
        assert_eq!(forms[0], forms[1], "{name} {variant}");
    }
}

/// A bicyclo[1.1.0]butane bridgehead lies outside the tetrahedron of its
/// four ligands, so each three of them, read with the fourth opposite, need
/// not agree; their arrangement still has one configuration.
#[test]
fn an_inverted_bridgehead_keeps_its_configuration() {
    let line = STRAINED_CENTERS
        .lines()
        .find(|line| line.starts_with("bicyclobutane\tmmff\theavy"))
        .unwrap();
    let fields: Vec<&str> = line.split('\t').collect();
    let molecule = smiles(fields[3]);
    let points: Vec<V> = fields[4]
        .split(';')
        .map(|point| {
            let xyz: Vec<f64> = point.split(',').map(|x| x.parse().unwrap()).collect();
            [xyz[0], xyz[1], xyz[2]]
        })
        .collect();
    let expected = labels(&molecule);
    assert_eq!(expected.len(), 3);
    assert_eq!(
        labels(&from_coordinates(&without_stereo(&molecule), &points)),
        expected
    );
    let mirrored = labels(&from_coordinates(
        &without_stereo(&molecule),
        &mirror(&points),
    ));
    for (focus, label) in &expected {
        assert_ne!(&mirrored[focus], label, "{focus}");
    }
}

#[test]
fn quinine_keeps_its_five_configurations_from_3d() {
    let (read, points) = sdf(include_str!(
        "../../../kekule/tests/fixtures/corpus/smoke/data/pubchem/cid_3034034.sdf"
    ));
    let expected: BTreeMap<String, String> =
        [("2", "S"), ("4", "S"), ("5", "S"), ("7", "R"), ("11", "R")]
            .into_iter()
            .map(|(a, b)| (a.to_owned(), b.to_owned()))
            .collect();
    assert_eq!(labels(&read), expected);
    assert_eq!(
        labels(&from_coordinates(&without_stereo(&read), &points)),
        expected
    );
}

fn read(source: &str) -> Topology {
    kekule_chem::smiles::read(source).unwrap_or_else(|error| panic!("{source}: {error}"))
}

/// Tetrahedral, nitrogen and double-bond candidate counts, with hydrogens
/// implicit and explicit; the analysis leaves the molecule unchanged.
fn candidate_counts(source: &str) -> [(usize, usize, usize); 2] {
    let mut molecule = read(source);
    [false, true].map(|expanded| {
        if expanded {
            let perception = Perception::perceive(&molecule).unwrap();
            molecule = kekule_chem::hydrogens::add_hydrogens(&molecule, &perception)
                .unwrap()
                .topology;
        }
        let before = molecule.clone();
        let found = detect_stereo_candidates(&molecule).unwrap();
        assert_eq!(molecule, before, "read-only analysis: {source}");
        let nitrogen =
            |center: &AtomIndex| molecule.atom(*center).unwrap().element().symbol() == "N";
        let tetrahedral = found
            .iter()
            .filter(|c| matches!(c, StereoCandidate::Tetrahedral { .. }))
            .count();
        let nitrogens = found
            .iter()
            .filter(
                |c| matches!(c, StereoCandidate::Tetrahedral { center, .. } if nitrogen(center)),
            )
            .count();
        let double_bonds = found
            .iter()
            .filter(|c| matches!(c, StereoCandidate::DoubleBond { .. }))
            .count();
        (tetrahedral, nitrogens, double_bonds)
    })
}

#[test]
fn nitrogen_stereo_requires_a_constrained_pyramidal_geometry() {
    for (source, expected) in [
        ("CN(C)CC", 0),
        ("CN1CC1C", 1),
        ("N1CC1C", 1),
        ("CN1CCC1C", 0),
        ("CN1C(=O)C1C", 0),
        ("O=CN1CC1C", 0),
        ("C=CN1CC1C", 0),
        ("N#CN1CC1C", 0),
        ("c1ccccc1N2CC2C", 0),
        ("O=PN1CC1C", 1),
        ("O=SN1CC1C", 1),
        // A bridgehead of a cage that a substituent makes chiral.
        ("CC12CCN(C(C)C1)C2", 1),
        ("CC1CN2CC(C)C1CC2", 1),
        // Achiral cages: the bridgeheads invert only together.
        ("CC12CCN(CC1)C2", 0),
        ("C1CN2CCC1CC2", 0),
        ("C1C2CC3CC1N2C3", 0),
        ("C1CC2CCCN2C1", 0),
        ("C[N+](CC)(CCC)CCCC", 1),
        ("C[NH+](CC)CCC", 0),
        ("CC1C[NH+]1C", 1),
    ] {
        for (expanded, (_, count, _)) in candidate_counts(source).into_iter().enumerate() {
            assert_eq!(count, expected, "{source}, expanded={expanded}");
        }
    }
}

#[test]
fn nitrogen_cleanup_removes_inverting_centers_and_keeps_unclassified_radicals() {
    // An inverting nitrogen asserted through the editor API, which SMILES
    // input would already have omitted.
    for (source, removed) in [("CN(CC)CCC", 1), ("O=CN1CC1C", 1), ("CC1C[NH+]1C", 0)] {
        let molecule = read(source);
        let center = molecule
            .atom_indices()
            .find(|&atom| molecule.atom(atom).unwrap().element().symbol() == "N")
            .unwrap();
        let mut carriers: Vec<StereoCarrier> = molecule
            .neighbors(center)
            .unwrap()
            .map(StereoCarrier::Atom)
            .collect();
        carriers.push(if source.contains("NH+") {
            StereoCarrier::ImplicitHydrogen
        } else {
            StereoCarrier::ImplicitLonePair
        });
        let mut editor = molecule.edit();
        editor
            .add_stereo_element(StereoElement::new(StereoElementKind::Tetrahedral(
                TetrahedralStereo::new(
                    center,
                    carriers.try_into().unwrap(),
                    Some(TetrahedralOrientation::Clockwise),
                ),
            )))
            .unwrap();
        let (asserted, _) = editor.finish().unwrap();
        let Rewrite {
            topology: cleaned,
            report,
            ..
        } = cleanup_stereo(&asserted).unwrap();
        assert_eq!(report.removed_elements.len(), removed, "{source}");
        assert!(report.unclassified_elements.is_empty(), "{source}");
        assert_eq!(cleaned.stereo_elements().count(), 1 - removed);
    }
    let molecule = read("C[N@+]1CC1C");
    let report = cleanup_stereo(&molecule).unwrap().report;
    assert!(report.removed_elements.is_empty());
    assert_eq!(report.unclassified_elements.len(), 1);
}

#[test]
fn stereo_symmetry_resolves_branches_rings_and_configuration_dependencies() {
    for (source, tetrahedra, double_bonds) in [
        ("C(CC)(CC)(F)Cl", 0, 0),
        ("C([CH2:1][CH3:2])([CH2:3][CH3:4])(F)Cl", 0, 0),
        ("C(CC)(CO)(F)Cl", 1, 0),
        ("P(=O)(OCC)(OCC)N", 0, 0),
        ("O=P1(C)CCNCC1", 0, 0),
        ("CC1CCC(C)CC1", 2, 0),
        ("C1CN2CCC1CC2", 0, 0),
        ("CC1CCCCC1", 0, 0),
        ("C([C@H](F)Cl)([C@H](F)Cl)(Br)I", 2, 0),
        ("C([C@H](F)Cl)([C@@H](F)Cl)(Br)I", 3, 0),
        ("C(C(F)Cl)(C(F)Cl)(Br)I", 3, 0),
        ("C(C(CC)(CC)F)(C(CC)(CC)F)(Br)I", 0, 0),
        ("FC=C([C@H](F)Cl)[C@H](F)Cl", 2, 0),
        ("FC=C([C@H](F)Cl)[C@@H](F)Cl", 2, 1),
        ("CC/C(CC)=C(/F)Cl", 0, 0),
        ("CC1CCC(=C(F)F)CC1", 0, 0),
    ] {
        for (expanded, (counted, _, doubles)) in candidate_counts(source).into_iter().enumerate() {
            assert_eq!(
                (counted, doubles),
                (tetrahedra, double_bonds),
                "{source}, expanded={expanded}"
            );
        }
    }
}

#[test]
fn stereo_symmetry_does_not_enumerate_unconstrained_hydrogen_permutations() {
    // Dialkyl-DABCO dications: an achiral cage whose proof must not try
    // every permutation of the tails' hydrogens.
    for tail in ["CCC", "CCCCCC", "CCCCCCCCC"] {
        let source = format!("{tail}[N+]12CC[N+](CC1)(CC2){tail}");
        let found = detect_stereo_candidates_with(
            &read(&source),
            &kekule_chem::stereo::cleanup::StereoDetectionOptions {
                search: kekule_chem::stereo::StereoSearchOptions {
                    max_search_states: 20_000,
                    ..kekule_chem::stereo::StereoSearchOptions::default()
                },
                perception: None,
            },
        )
        .unwrap();
        assert_eq!(found.len(), 0, "{source}");
    }
}

/// Bromochlorofluoromethane drawn flat, with its hydrogen added out of the
/// drawing's plane.
fn flat_halomethane(lift: f64, hydrogen: V) -> (Topology, Vec<V>) {
    let molecule = smiles("[H]C(F)(Cl)Br");
    let points = vec![
        hydrogen,
        [0.0, 0.0, lift],
        [1.35, 0.0, 0.0],
        [-0.88, 1.53, 0.0],
        [-0.97, -1.68, 0.0],
    ];
    (molecule, points)
}

#[test]
fn a_hydrogen_added_to_a_flat_drawing_decides_no_configuration() {
    for lift in [0.0, 0.03, 0.1, -0.1] {
        for hydrogen in [[0.0, 0.0, 1.09], [0.0, 0.0, -1.09], [0.4, 0.3, 1.0]] {
            let (molecule, points) = flat_halomethane(lift, hydrogen);
            let read = from_coordinates(&molecule, &points);
            assert_eq!(read.stereo_elements().count(), 0, "{lift} {hydrogen:?}");
        }
    }
    // A real tetrahedron reads, its hydrogen opposite the three halogens.
    let (molecule, points) = flat_halomethane(0.35, [0.0, 0.0, 1.44]);
    assert_eq!(
        from_coordinates(&molecule, &points)
            .stereo_elements()
            .count(),
        1
    );
}

#[test]
fn a_secondary_phosphine_reads_its_hydrogen() {
    // P with methyl, phenyl, H and a lone pair: the two other ligands alone
    // do not place it.
    let molecule = smiles("CP([H])c1ccccc1");
    let mut points = embed(&molecule, &[]);
    let neighbors = [points[0], points[2], points[3]];
    let centroid = scale(
        add(add(neighbors[0], neighbors[1]), neighbors[2]),
        1.0 / 3.0,
    );
    // Push P out of its ligands' plane.
    let normal = unit(cross(
        sub(neighbors[1], neighbors[0]),
        sub(neighbors[2], neighbors[0]),
    ));
    points[1] = add(centroid, scale(normal, 0.5));
    let up = labels(&from_coordinates(&molecule, &points));
    points[1] = add(centroid, scale(normal, -0.5));
    let down = labels(&from_coordinates(&molecule, &points));
    assert_eq!(up.len(), 1);
    assert_ne!(up, down);
}

const CAGE_FAMILIES: &str = include_str!("../../../kekule/tests/fixtures/stereo/cage_families.tsv");

/// Every stereoisomer of each cage family, read from its SMILES or from its
/// coordinates, with or without hydrogens, and read back from the written
/// SMILES, has one canonical SMILES, and no two isomers share one.
#[test]
fn cage_stereoisomers_have_one_canonical_smiles_by_every_route() {
    let canonical = |molecule: &Topology| {
        let mut heavy = molecule.clone();
        heavy = kekule_chem::hydrogens::remove_hydrogens(
            &heavy,
            &Perception::perceive(molecule).unwrap(),
        )
        .unwrap()
        .topology;
        canonical_smiles(&heavy)
    };
    let mut forms: BTreeMap<(&str, &str), Vec<String>> = BTreeMap::new();
    for line in CAGE_FAMILIES.lines() {
        let [name, isomer, _hydrogens, source, coordinates] =
            line.split('\t').collect::<Vec<_>>()[..]
        else {
            panic!("{line}");
        };
        let molecule = smiles(source);
        let points: Vec<V> = coordinates
            .split(';')
            .map(|point| {
                let xyz: Vec<f64> = point.split(',').map(|x| x.parse().unwrap()).collect();
                [xyz[0], xyz[1], xyz[2]]
            })
            .collect();
        let from_3d = canonical(&from_coordinates(&without_stereo(&molecule), &points));
        let routes = forms.entry((name, isomer)).or_default();
        routes.push(canonical(&molecule));
        routes.push(canonical(&smiles(&from_3d)));
        routes.push(from_3d);
    }
    let mut distinct = std::collections::BTreeSet::new();
    for ((name, isomer), routes) in &forms {
        assert_eq!(routes.len(), 6, "{name} {isomer}");
        assert!(
            routes.iter().all(|form| form == &routes[0]),
            "{name} {isomer}: {routes:?}"
        );
        distinct.insert(routes[0].clone());
    }
    assert_eq!(forms.len(), 14);
    assert_eq!(distinct.len(), forms.len());
}

#[test]
fn interpretation_owns_source_stereo_before_default_perception() {
    let report = read_smiles_with_report("C/C=C\\F").expect("directional smiles should interpret");
    let molecule = &report.topology;

    assert_eq!(report.created_stereo_elements.len(), 1);
    assert_eq!(molecule.stereo_elements().count(), 1);

    let perception = Perception::perceive(molecule).expect("directional perception");

    assert_eq!(molecule.stereo_elements().count(), 1);
    assert!(perception.cip().is_none());
}

#[test]
fn interpretation_canonicalizes_source_stereo_before_perception() {
    let read = kekule_chem::smiles::read_record("F/C=C/c1ccccc1").expect("SMILES reads");

    assert_eq!(read.created_stereo_elements.len(), 1);
    let molecule = read.topology;
    assert!(molecule
        .bonds()
        .all(|(_, bond)| matches!(bond.order(), BondOrder::Single | BondOrder::Double)));

    let represented_before = molecule.clone();
    let perception = Perception::perceive(&molecule).expect("default perception succeeds");
    assert_eq!(
        molecule.atoms().collect::<Vec<_>>(),
        represented_before.atoms().collect::<Vec<_>>()
    );
    assert_eq!(
        molecule.bonds().collect::<Vec<_>>(),
        represented_before.bonds().collect::<Vec<_>>()
    );
    assert_eq!(
        molecule.stereo_elements().collect::<Vec<_>>(),
        represented_before.stereo_elements().collect::<Vec<_>>()
    );
    assert!(perception.valence().is_some());
    assert!(perception.rings().is_some());
    assert!(perception.aromaticity().is_some());
    assert!(perception.cip().is_none());
}
