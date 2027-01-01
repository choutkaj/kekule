//! Builder chemistry on placement drafts: builder valences, settling an
//! atom's hydrogens and angle after an edit, ideal bond lengths, and
//! multiple bonds attached in place of hydrogens.
use kekule_analysis::build::fragment;
use kekule_analysis::build::placement::{
    self, builder_charges, builder_hydrogen_count, builder_valences, ideal_bond_length, AtomShape,
    AttachmentSite, Placement, SettledAtomsReport,
};
use kekule_analysis::diagnostics::AnalysisErrorKind;
use kekule_core::math::{Point3, Vector3};
use kekule_core::molecule::{Atom, BondOrder, Element, ImplicitHydrogens};
use kekule_core::structure::{Positions, Structure};
use kekule_core::topology::{AtomIndex, BondIndex, Topology, TopologyEditor};
use kekule_core::units::Length;

/// A placement draft: a draft of the topology of `source`, the positions of
/// its atom slots in nm, and the structure it started from.
#[derive(Debug, Clone)]
pub(crate) struct Draft {
    source: Structure,
    pub(crate) topology: TopologyEditor,
    pub(crate) positions: Vec<Point3>,
}

impl Draft {
    /// A draft of nothing.
    pub(crate) fn new() -> Self {
        Self::of(&Structure::new(Topology::default(), Positions::zeros(0)).unwrap())
    }

    /// A draft of `structure`.
    pub(crate) fn of(structure: &Structure) -> Self {
        let (topology, positions) = placement::start(structure);
        Self {
            source: structure.clone(),
            topology,
            positions,
        }
    }

    pub(crate) fn placement(&mut self) -> Placement<'_> {
        Placement::new(&mut self.topology, &mut self.positions).unwrap()
    }

    pub(crate) fn topology(&self) -> &TopologyEditor {
        &self.topology
    }

    /// The position of a live atom, in nm.
    pub(crate) fn position(&self, atom: AtomIndex) -> Option<Point3> {
        self.topology.atom(atom)?;
        self.positions.get(atom.index()).copied()
    }

    /// The structure the draft publishes.
    pub(crate) fn finish(self) -> Structure {
        placement::finish(&self.source, self.topology, &self.positions)
            .unwrap()
            .0
    }
}

const TETRAHEDRAL: f64 = 109.471_220_634_490_7;
/// Lengths agree with the ideal ones within this, in Å.
const LENGTH: f64 = 0.02;
/// Angles agree with the ideal ones within this, in degrees.
const ANGLE: f64 = 3.0;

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

fn angle(editor: &Draft, a: AtomIndex, center: AtomIndex, b: AtomIndex) -> f64 {
    let u = point(editor, a) - point(editor, center);
    let v = point(editor, b) - point(editor, center);
    u.cross(v).norm().atan2(u.dot(v)).to_degrees()
}

fn ideal(a: Element, b: Element, order: BondOrder) -> f64 {
    ideal_bond_length(a, b, order).unwrap().as_angstrom()
}

fn atom_of(editor: &Draft, atom: AtomIndex) -> Atom {
    editor.topology().atom(atom).unwrap().clone()
}

fn is_hydrogen(editor: &Draft, atom: AtomIndex) -> bool {
    atom_of(editor, atom).element() == Element::H
}

fn hydrogens(editor: &Draft, atom: AtomIndex) -> Vec<AtomIndex> {
    editor
        .topology()
        .neighbors(atom)
        .unwrap()
        .filter(|neighbor| is_hydrogen(editor, *neighbor))
        .collect()
}

fn heavy_neighbors(editor: &Draft, atom: AtomIndex) -> Vec<AtomIndex> {
    editor
        .topology()
        .neighbors(atom)
        .unwrap()
        .filter(|neighbor| !is_hydrogen(editor, *neighbor))
        .collect()
}

fn bond(editor: &Draft, a: AtomIndex, b: AtomIndex) -> BondIndex {
    editor.topology().bond_between(a, b).unwrap()
}

/// A lone atom of `symbol` at the origin, settled with its hydrogens.
fn built(symbol: &str) -> (Draft, AtomIndex) {
    let mut editor = Draft::new();
    let atom = editor
        .placement()
        .place_atom(
            Atom::new(element(symbol)),
            Point3::origin().scaled(Length::from_angstrom(1.0).as_nm()),
        )
        .unwrap();
    editor.placement().settle_atoms([atom]).unwrap();
    (editor, atom)
}

/// Attaches a single-bonded `symbol` in place of the first hydrogen of
/// `parent` and settles both, as a builder does.
fn grow(editor: &mut Draft, parent: AtomIndex, symbol: &str) -> AtomIndex {
    let hydrogen = hydrogens(editor, parent)[0];
    let atom = editor
        .placement()
        .attach_atom(
            parent,
            Atom::new(element(symbol)),
            BondOrder::Single,
            AttachmentSite::Hydrogen(hydrogen),
        )
        .unwrap()
        .atom;
    editor.placement().settle_atoms([parent, atom]).unwrap();
    atom
}

/// Changes the bond between `a` and `b` to `order` and settles it and both
/// atoms, as a builder does.
fn reorder(editor: &mut Draft, a: AtomIndex, b: AtomIndex, order: BondOrder) {
    let id = bond(editor, a, b);
    editor.topology.set_bond_order(id, order).unwrap();
    editor.placement().settle_bonds([id]).unwrap();
    editor.placement().settle_atoms([a, b]).unwrap();
}

fn charge(editor: &mut Draft, atom: AtomIndex, formal_charge: i8) -> SettledAtomsReport {
    let value = atom_of(editor, atom).with_formal_charge(formal_charge);
    editor.topology.replace_atom(atom, value).unwrap();
    editor.placement().settle_atoms([atom]).unwrap()
}

fn change_element(editor: &mut Draft, atom: AtomIndex, symbol: &str) {
    let value = atom_of(editor, atom).with_element(element(symbol));
    editor.topology.replace_atom(atom, value).unwrap();
    editor.placement().settle_atoms([atom]).unwrap();
}

/// Asserts that `atom` has `count` hydrogens at the ideal length and that
/// every angle between its neighbors is near one of `angles`.
fn assert_settled(editor: &Draft, atom: AtomIndex, count: usize, angles: &[f64]) {
    let own = hydrogens(editor, atom);
    let symbol = atom_of(editor, atom).element().symbol();
    assert_eq!(own.len(), count, "{symbol} hydrogens");
    let length = ideal(
        atom_of(editor, atom).element(),
        Element::H,
        BondOrder::Single,
    );
    for hydrogen in &own {
        assert!(
            (distance(editor, atom, *hydrogen) - length).abs() < LENGTH,
            "{symbol}–H {}",
            distance(editor, atom, *hydrogen)
        );
    }
    let neighbors = editor
        .topology()
        .neighbors(atom)
        .unwrap()
        .collect::<Vec<_>>();
    for (index, a) in neighbors.iter().enumerate() {
        for b in &neighbors[index + 1..] {
            let found = angle(editor, *a, atom, *b);
            assert!(
                angles.iter().any(|ideal| (found - ideal).abs() < ANGLE),
                "{symbol}: {found:.1}° is none of {angles:?}"
            );
        }
    }
    assert_eq!(
        editor.topology().atom(atom).unwrap().hydrogens(),
        ImplicitHydrogens::Inferred
    );
}

fn assert_planar(editor: &Draft, atom: AtomIndex) {
    let neighbors = editor
        .topology()
        .neighbors(atom)
        .unwrap()
        .collect::<Vec<_>>();
    let sum = neighbors
        .iter()
        .enumerate()
        .flat_map(|(index, a)| {
            neighbors[index + 1..]
                .iter()
                .map(move |b| angle(editor, *a, atom, *b))
        })
        .sum::<f64>();
    assert!((sum - 360.0).abs() < ANGLE, "angles sum to {sum}");
}

fn assert_length(editor: &Draft, a: AtomIndex, b: AtomIndex, order: BondOrder) {
    let expected = ideal(
        atom_of(editor, a).element(),
        atom_of(editor, b).element(),
        order,
    );
    let found = distance(editor, a, b);
    assert!(
        (found - expected).abs() < LENGTH,
        "{found} instead of {expected}"
    );
}

#[test]
fn builder_valences_list_charges_and_hydrogen_counts() {
    assert_eq!(builder_charges(Element::C), Some(&[-1, 0, 1][..]));
    assert_eq!(builder_charges(Element::H), Some(&[0][..]));
    assert_eq!(builder_charges(element("Si")), Some(&[0][..]));
    assert_eq!(builder_charges(element("Se")), Some(&[-1, 0, 1, 2][..]));
    assert_eq!(builder_charges(element("Cl")), Some(&[-1, 0][..]));
    assert_eq!(builder_charges(element("Na")), None);
    assert_eq!(builder_valences(Element::P, 0), Some(&[3, 5][..]));
    assert_eq!(builder_valences(Element::B, -1), Some(&[4][..]));
    assert_eq!(builder_valences(Element::F, -1), Some(&[0][..]));
    assert_eq!(builder_valences(Element::C, 2), None);
    let counts = [
        (Element::C, 0, 0, 4),
        (Element::C, 1, 0, 3),
        (Element::C, -1, 0, 3),
        (Element::N, 1, 1, 3),
        (Element::N, -1, 0, 2),
        (Element::O, 1, 0, 3),
        (Element::O, -1, 1, 0),
        (Element::B, 0, 0, 3),
        (Element::B, -1, 0, 4),
        (Element::S, 0, 2, 0),
        (Element::S, 0, 3, 1),
        (Element::S, 0, 5, 1),
        (Element::S, 1, 2, 1),
        (Element::S, 2, 4, 0),
        (Element::S, 2, 2, 2),
        (Element::P, 0, 4, 1),
        (Element::P, 1, 0, 4),
        (Element::F, -1, 0, 0),
        (Element::H, 0, 0, 1),
    ];
    for (element, charge, valence, hydrogens) in counts {
        assert_eq!(
            builder_hydrogen_count(element, charge, valence),
            Ok(hydrogens),
            "{} {charge} {valence}",
            element.symbol()
        );
    }
    assert_eq!(
        builder_hydrogen_count(Element::O, 2, 0).map_err(|error| error.kind().clone()),
        Err(AnalysisErrorKind::UnsupportedBuilderCharge {
            atom: None,
            element: Element::O,
            formal_charge: 2,
            charges: &[-1, 0, 1],
        })
    );
    assert!(matches!(
        builder_hydrogen_count(Element::N, 0, 4).map_err(|error| error.kind().clone()),
        Err(AnalysisErrorKind::ExcessBuilderValence {
            atom: None,
            valence: 4,
            ..
        })
    ));
}

#[test]
fn errors_name_the_state_and_what_it_takes() {
    let oxygen = builder_hydrogen_count(Element::O, 2, 0).unwrap_err();
    assert_eq!(
        oxygen.to_string(),
        "The atom is O with charge +2. O takes charge -1, 0 or +1."
    );
    let carbon = builder_hydrogen_count(Element::C, 0, 5).unwrap_err();
    assert_eq!(
        carbon.to_string(),
        "The atom has valence 5. C takes valence 4."
    );
    let sulfur = builder_hydrogen_count(Element::S, 1, 4).unwrap_err();
    assert_eq!(
        sulfur.to_string(),
        "The atom has valence 4. S with charge +1 takes valence 3."
    );
    let sulfur = builder_hydrogen_count(Element::S, 0, 7).unwrap_err();
    assert_eq!(
        sulfur.to_string(),
        "The atom has valence 7. S takes valence 2, 4 or 6."
    );
    let iron = builder_hydrogen_count(Element::from_symbol("Fe").unwrap(), 0, 0).unwrap_err();
    assert_eq!(
        iron.to_string(),
        "The atom is Fe. Fe has no builder valences."
    );
}

#[test]
fn methane_charged_and_back_keeps_its_shape() {
    let (mut editor, carbon) = built("C");
    assert_settled(&editor, carbon, 4, &[TETRAHEDRAL]);
    let first = hydrogens(&editor, carbon);

    let report = charge(&mut editor, carbon, 1);
    assert_eq!(report.removed_count(), 1);
    assert_settled(&editor, carbon, 3, &[120.0]);
    assert_planar(&editor, carbon);
    // The hydrogens that stay keep their identity.
    assert!(hydrogens(&editor, carbon).iter().all(|h| first.contains(h)));

    let report = charge(&mut editor, carbon, -1);
    assert_eq!((report.added_count(), report.removed_count()), (0, 0));
    assert!(!report.atoms[0].moved_hydrogens.is_empty());
    assert_settled(&editor, carbon, 3, &[TETRAHEDRAL]);

    let report = charge(&mut editor, carbon, 0);
    assert_eq!(report.added_count(), 1);
    assert_settled(&editor, carbon, 4, &[TETRAHEDRAL]);

    // Settling again changes nothing.
    let report = editor.placement().settle_atoms([carbon]).unwrap();
    let entry = &report.atoms[0];
    assert!(entry.added_hydrogens.is_empty() && entry.removed_hydrogens.is_empty());
    assert!(entry.moved_hydrogens.is_empty());
    // A carbon with four explicit hydrogens has no free position, and one
    // that lost a hydrogen gains it back.
    assert!(editor
        .placement()
        .free_directions(carbon, BondOrder::Single)
        .unwrap()
        .is_empty());
    editor
        .topology
        .remove_atom(hydrogens(&editor, carbon)[0])
        .unwrap();
    let report = editor.placement().settle_atoms([carbon]).unwrap();
    assert_eq!(report.added_count(), 1);
    assert_settled(&editor, carbon, 4, &[TETRAHEDRAL]);
    let structure = editor.finish();
    assert_eq!(structure.atom_count(), 5);
}

#[test]
fn ring_atoms_report_angles_they_cannot_take() {
    let mut editor = Draft::new();
    let placed = editor
        .placement()
        .place_fragment(
            fragment("benzene").unwrap(),
            Point3::origin().scaled(Length::from_angstrom(1.0).as_nm()),
        )
        .unwrap();
    let carbon = placed
        .atoms
        .iter()
        .map(|(_, atom)| *atom)
        .find(|atom| !is_hydrogen(&editor, *atom))
        .unwrap();
    // A phenyl cation's carbon is linear by its domains, which the ring
    // does not allow.
    let report = charge(&mut editor, carbon, 1);
    assert!(report.atoms[0].angle_in_ring);
    assert!(report.atoms[0].turned_atoms.is_empty());
    assert_eq!(report.removed_count(), 1);
    let report = charge(&mut editor, carbon, 0);
    assert!(!report.atoms[0].angle_in_ring);
    assert_settled(&editor, carbon, 1, &[120.0]);
    assert_planar(&editor, carbon);
    // Pyridine's nitrogen takes no hydrogen.
    change_element(&mut editor, carbon, "N");
    assert_settled(&editor, carbon, 0, &[120.0]);
    editor.finish();
}

#[test]
fn ions_take_the_shapes_of_their_lone_pairs() {
    let cases = [
        ("B", 0, 3, 120.0),
        ("B", -1, 4, TETRAHEDRAL),
        ("N", 1, 4, TETRAHEDRAL),
        ("N", -1, 2, TETRAHEDRAL),
        ("O", 1, 3, TETRAHEDRAL),
        ("O", -1, 1, 0.0),
        ("F", -1, 0, 0.0),
        ("S", 1, 3, TETRAHEDRAL),
        ("P", 1, 4, TETRAHEDRAL),
    ];
    for (symbol, formal_charge, count, angle) in cases {
        let (mut editor, atom) = built(symbol);
        charge(&mut editor, atom, formal_charge);
        assert_settled(&editor, atom, count, &[angle]);
        editor.finish();
    }
    let (editor, boron) = built("B");
    assert_planar(&editor, boron);
}

#[test]
fn oxygen_takes_only_builder_charges() {
    let (mut editor, oxygen) = built("O");
    assert_settled(&editor, oxygen, 2, &[TETRAHEDRAL]);
    charge(&mut editor, oxygen, 1);
    assert_settled(&editor, oxygen, 3, &[TETRAHEDRAL]);
    charge(&mut editor, oxygen, -1);
    assert_settled(&editor, oxygen, 1, &[]);
    charge(&mut editor, oxygen, 0);
    assert_settled(&editor, oxygen, 2, &[TETRAHEDRAL]);

    let before = editor.positions.clone();
    let value = atom_of(&editor, oxygen).with_formal_charge(2);
    editor.topology.replace_atom(oxygen, value).unwrap();
    let error = editor.placement().settle_atoms([oxygen]).unwrap_err();
    assert!(matches!(
        error.kind(),
        AnalysisErrorKind::UnsupportedBuilderCharge {
            atom: Some(atom),
            ..
        } if *atom == oxygen
    ));
    assert!(error
        .to_string()
        .ends_with("is O with charge +2. O takes charge -1, 0 or +1."));
    // Nothing changed.
    assert_eq!(editor.positions.clone(), before);
    assert_eq!(hydrogens(&editor, oxygen).len(), 2);
}

/// Dimethyl sulfide, built from hydrogen sulfide.
fn dimethyl_sulfide() -> (Draft, AtomIndex, [AtomIndex; 2]) {
    let (mut editor, sulfur) = built("S");
    assert_settled(&editor, sulfur, 2, &[TETRAHEDRAL]);
    let first = grow(&mut editor, sulfur, "C");
    let second = grow(&mut editor, sulfur, "C");
    assert_settled(&editor, sulfur, 0, &[TETRAHEDRAL]);
    (editor, sulfur, [first, second])
}

#[test]
fn sulfide_charged_and_back_is_a_sulfide() {
    let (mut editor, sulfur, carbons) = dimethyl_sulfide();
    for carbon in carbons {
        assert_settled(&editor, carbon, 3, &[TETRAHEDRAL]);
        assert_length(&editor, sulfur, carbon, BondOrder::Single);
    }
    charge(&mut editor, sulfur, 1);
    assert_settled(&editor, sulfur, 1, &[TETRAHEDRAL]);
    charge(&mut editor, sulfur, 2);
    assert_settled(&editor, sulfur, 2, &[TETRAHEDRAL]);
    let value = atom_of(&editor, sulfur).with_formal_charge(3);
    editor.topology.replace_atom(sulfur, value).unwrap();
    assert!(editor.placement().settle_atoms([sulfur]).is_err());
    charge(&mut editor, sulfur, 0);
    assert_settled(&editor, sulfur, 0, &[TETRAHEDRAL]);
    let value = atom_of(&editor, sulfur).with_formal_charge(-1);
    editor.topology.replace_atom(sulfur, value).unwrap();
    assert!(matches!(
        editor
            .placement()
            .settle_atoms([sulfur])
            .map_err(|error| error.kind().clone()),
        Err(AnalysisErrorKind::ExcessBuilderValence {
            atom: Some(_),
            valence: 2,
            ..
        })
    ));
}

#[test]
fn sulfoxide_and_sulfone_grow_from_a_sulfide() {
    let (mut editor, sulfur, carbons) = dimethyl_sulfide();
    for oxygens in 1..=2 {
        let directions = editor
            .placement()
            .free_directions(sulfur, BondOrder::Double)
            .unwrap();
        assert_eq!(directions.len(), 1);
        assert!(
            editor
                .placement()
                .free_directions(sulfur, BondOrder::Single)
                .unwrap()
                .len()
                == 1
        );
        let attached = editor
            .placement()
            .attach_atom(
                sulfur,
                Atom::new(Element::O),
                BondOrder::Double,
                AttachmentSite::Toward(directions[0]),
            )
            .unwrap();
        assert!(attached.replaced_hydrogens.is_empty());
        let oxygen = attached.atom;
        editor.placement().settle_atoms([sulfur, oxygen]).unwrap();
        assert_settled(&editor, sulfur, 0, &[TETRAHEDRAL]);
        assert_settled(&editor, oxygen, 0, &[]);
        assert_length(&editor, sulfur, oxygen, BondOrder::Double);
        assert_eq!(heavy_neighbors(&editor, sulfur).len(), 2 + oxygens);
        for carbon in carbons {
            assert_settled(&editor, carbon, 3, &[TETRAHEDRAL]);
        }
    }
    // A sulfone has no room for another oxygen.
    assert!(editor
        .placement()
        .free_directions(sulfur, BondOrder::Double)
        .unwrap()
        .is_empty());
    assert!(matches!(
        editor.placement().attach_atom(
            sulfur,
            Atom::new(Element::O),
            BondOrder::Double,
            AttachmentSite::Toward(Vector3::new(1.0, 0.0, 0.0)),
        )
        .map_err(|error| error.kind().clone()),
        Err(AnalysisErrorKind::NoFreePosition { atom }) if atom == sulfur
    ));
    editor.finish();
}

#[test]
fn a_charge_separated_sulfone_has_a_sulfur_dication() {
    let (mut editor, sulfur, carbons) = dimethyl_sulfide();
    let oxygens = [0, 1].map(|_| {
        let oxygen = grow_free(&mut editor, sulfur, "O");
        charge(&mut editor, oxygen, -1);
        assert_settled(&editor, oxygen, 0, &[]);
        oxygen
    });
    // Four single bonds: a neutral sulfur's 4, a seesaw with a lone pair,
    // and a dication's only valence, a tetrahedron.
    assert!(hydrogens(&editor, sulfur).is_empty());
    charge(&mut editor, sulfur, 2);
    assert_settled(&editor, sulfur, 0, &[TETRAHEDRAL]);
    for oxygen in oxygens {
        assert_length(&editor, sulfur, oxygen, BondOrder::Single);
    }
    for carbon in carbons {
        assert_settled(&editor, carbon, 3, &[TETRAHEDRAL]);
    }
    // A cation's valence is 3, short of the four bonds.
    let value = atom_of(&editor, sulfur).with_formal_charge(1);
    editor.topology.replace_atom(sulfur, value).unwrap();
    assert!(matches!(
        editor
            .placement()
            .settle_atoms([sulfur])
            .map_err(|error| error.kind().clone()),
        Err(AnalysisErrorKind::ExcessBuilderValence {
            atom: Some(_),
            valence: 4,
            ..
        })
    ));
    charge(&mut editor, sulfur, 2);
    editor.finish();
}

#[test]
fn a_double_bond_in_place_of_a_hydrogen_takes_two() {
    let (mut editor, carbon) = built("C");
    let hydrogen = hydrogens(&editor, carbon)[0];
    let attached = editor
        .placement()
        .attach_atom(
            carbon,
            Atom::new(Element::O),
            BondOrder::Double,
            AttachmentSite::Hydrogen(hydrogen),
        )
        .unwrap();
    assert_eq!(attached.replaced_hydrogens.len(), 2);
    assert_eq!(attached.replaced_hydrogens[0], hydrogen);
    let oxygen = attached.atom;
    editor.placement().settle_atoms([carbon, oxygen]).unwrap();
    assert_settled(&editor, carbon, 2, &[120.0]);
    assert_planar(&editor, carbon);
    assert_settled(&editor, oxygen, 0, &[]);
    assert_length(&editor, carbon, oxygen, BondOrder::Double);

    // A nitrile from methane: three hydrogens go.
    let (mut editor, carbon) = built("C");
    let hydrogen = hydrogens(&editor, carbon)[0];
    let attached = editor
        .placement()
        .attach_atom(
            carbon,
            Atom::new(Element::N),
            BondOrder::Triple,
            AttachmentSite::Hydrogen(hydrogen),
        )
        .unwrap();
    assert_eq!(attached.replaced_hydrogens.len(), 3);
    let nitrogen = attached.atom;
    editor.placement().settle_atoms([carbon, nitrogen]).unwrap();
    assert_settled(&editor, carbon, 1, &[180.0]);
    assert_settled(&editor, nitrogen, 0, &[]);
    editor.finish();
}

#[test]
fn a_multiple_bond_past_the_valence_has_no_position() {
    let (mut editor, carbon) = built("C");
    let oxygen = grow(&mut editor, carbon, "O");
    let hydrogen = hydrogens(&editor, oxygen)[0];
    let before = editor.positions.clone();
    let error = editor
        .placement()
        .attach_atom(
            oxygen,
            Atom::new(Element::C),
            BondOrder::Double,
            AttachmentSite::Hydrogen(hydrogen),
        )
        .unwrap_err();
    assert!(matches!(
        error.kind(),
        AnalysisErrorKind::NoFreePosition { atom } if *atom == oxygen
    ));
    assert_eq!(editor.positions.clone(), before);
}

#[test]
fn pyramids_keep_their_face_and_lone_atoms_their_frame() {
    let (mut editor, nitrogen) = built("N");
    let first = grow(&mut editor, nitrogen, "C");
    let second = grow(&mut editor, nitrogen, "C");
    let hydrogen = hydrogens(&editor, nitrogen)[0];
    // Mirror the hydrogen through the plane of the nitrogen and carbons.
    let center = point(&editor, nitrogen);
    let normal = (point(&editor, first) - center).cross(point(&editor, second) - center);
    let normal = normal / normal.norm();
    let offset = point(&editor, hydrogen) - center;
    let mirrored = center + (offset - normal * (2.0 * offset.dot(normal)));
    editor.positions[hydrogen.index()] = mirrored.scaled(Length::from_angstrom(1.0).as_nm());
    let report = editor.placement().settle_atoms([nitrogen]).unwrap();
    assert!(report.atoms[0].moved_hydrogens.is_empty());
    assert!((point(&editor, hydrogen) - mirrored).norm() < 1e-6);

    let (mut editor, oxygen) = built("O");
    let hydrogen = hydrogens(&editor, oxygen)[0];
    let direction = point(&editor, hydrogen) - point(&editor, oxygen);
    let direction = direction / direction.norm();
    charge(&mut editor, oxygen, 1);
    let after = point(&editor, hydrogen) - point(&editor, oxygen);
    let after = after / after.norm();
    assert!((after - direction).norm() < 1e-9);
}

#[test]
fn ethane_to_ethyne_and_back() {
    let (mut editor, first) = built("C");
    let second = grow(&mut editor, first, "C");
    let steps = [
        (BondOrder::Single, 3, TETRAHEDRAL),
        (BondOrder::Double, 2, 120.0),
        (BondOrder::Triple, 1, 180.0),
        (BondOrder::Double, 2, 120.0),
        (BondOrder::Single, 3, TETRAHEDRAL),
    ];
    for (order, count, angle) in steps {
        reorder(&mut editor, first, second, order);
        assert_length(&editor, first, second, order);
        for carbon in [first, second] {
            assert_settled(&editor, carbon, count, &[angle]);
        }
        if order == BondOrder::Double {
            assert_planar(&editor, first);
            assert_planar(&editor, second);
            // The four hydrogens lie in one plane with the carbons.
            let axis = point(&editor, second) - point(&editor, first);
            let on_first = point(&editor, hydrogens(&editor, first)[0]) - point(&editor, first);
            let normal = axis.cross(on_first);
            for hydrogen in hydrogens(&editor, second) {
                let offset = point(&editor, hydrogen) - point(&editor, first);
                assert!(normal.dot(offset).abs() / normal.norm() < 0.01);
            }
        }
    }
    let structure = editor.finish();
    assert_eq!(structure.atom_count(), 8);
}

#[test]
fn propyne_bends_and_straightens_at_its_middle_carbon() {
    let (mut editor, methyl) = built("C");
    let middle = grow(&mut editor, methyl, "C");
    let end = grow(&mut editor, middle, "C");
    let steps = [
        (BondOrder::Triple, 0, 1, 180.0),
        (BondOrder::Double, 1, 2, 120.0),
        (BondOrder::Single, 2, 3, TETRAHEDRAL),
        (BondOrder::Triple, 0, 1, 180.0),
        (BondOrder::Single, 2, 3, TETRAHEDRAL),
    ];
    for (order, middle_count, end_count, middle_angle) in steps {
        reorder(&mut editor, middle, end, order);
        assert_length(&editor, middle, end, order);
        assert_length(&editor, methyl, middle, BondOrder::Single);
        assert_settled(&editor, middle, middle_count, &[middle_angle]);
        assert!((angle(&editor, methyl, middle, end) - middle_angle).abs() < ANGLE);
        let end_angle = match order {
            BondOrder::Triple => 180.0,
            BondOrder::Double => 120.0,
            _ => TETRAHEDRAL,
        };
        assert_settled(&editor, end, end_count, &[end_angle]);
        assert_settled(&editor, methyl, 3, &[TETRAHEDRAL]);
    }
    // An internal triple bond straightens both of its atoms.
    let further = grow(&mut editor, end, "C");
    reorder(&mut editor, middle, end, BondOrder::Triple);
    assert!((angle(&editor, methyl, middle, end) - 180.0).abs() < ANGLE);
    assert!((angle(&editor, middle, end, further) - 180.0).abs() < ANGLE);
    assert_settled(&editor, further, 3, &[TETRAHEDRAL]);
    editor.finish();
}

#[test]
fn element_changes_give_each_element_its_hydrogens() {
    let (mut editor, atom) = built("C");
    let steps = [
        ("N", 3, TETRAHEDRAL),
        ("O", 2, TETRAHEDRAL),
        ("F", 1, 0.0),
        ("S", 2, TETRAHEDRAL),
        ("P", 3, TETRAHEDRAL),
        ("B", 3, 120.0),
        ("Si", 4, TETRAHEDRAL),
        ("C", 4, TETRAHEDRAL),
    ];
    for (symbol, count, angle) in steps {
        change_element(&mut editor, atom, symbol);
        assert_settled(&editor, atom, count, &[angle]);
    }
    let structure = editor.finish();
    assert_eq!(structure.atom_count(), 5);
}

#[test]
fn element_changes_in_a_carbonyl_settle_its_bond() {
    let (mut editor, carbon) = built("C");
    let oxygen = grow(&mut editor, carbon, "O");
    reorder(&mut editor, carbon, oxygen, BondOrder::Double);
    assert_settled(&editor, carbon, 2, &[120.0]);
    assert_settled(&editor, oxygen, 0, &[]);
    for symbol in ["S", "N"] {
        let value = atom_of(&editor, oxygen).with_element(element(symbol));
        editor.topology.replace_atom(oxygen, value).unwrap();
        let id = bond(&editor, carbon, oxygen);
        editor.placement().settle_bonds([id]).unwrap();
        editor.placement().settle_atoms([carbon, oxygen]).unwrap();
        assert_length(&editor, carbon, oxygen, BondOrder::Double);
    }
    // An imine: the nitrogen takes one hydrogen, bent.
    assert_settled(&editor, oxygen, 1, &[120.0]);
    editor.finish();
}

#[test]
fn a_cap_hydrogen_takes_the_angle_of_its_atom() {
    let (mut editor, sulfur, [first, second]) = dimethyl_sulfide();
    let mut methyl = hydrogens(&editor, second);
    methyl.push(second);
    editor.topology.remove_atoms(methyl).unwrap();
    let report = editor.placement().settle_atoms([sulfur]).unwrap();
    assert_eq!(report.added_count(), 1);
    assert_settled(&editor, sulfur, 1, &[TETRAHEDRAL]);
    assert_settled(&editor, first, 3, &[TETRAHEDRAL]);
    editor.finish();
}

#[test]
fn opening_a_ring_settles_both_atoms() {
    let mut editor = Draft::new();
    let placed = editor
        .placement()
        .place_fragment(
            fragment("benzene").unwrap(),
            Point3::origin().scaled(Length::from_angstrom(1.0).as_nm()),
        )
        .unwrap();
    let carbons = placed
        .atoms
        .iter()
        .map(|(_, atom)| *atom)
        .filter(|atom| !is_hydrogen(&editor, *atom))
        .collect::<Vec<_>>();
    let (a, b) = carbons
        .iter()
        .flat_map(|a| carbons.iter().map(move |b| (*a, *b)))
        .find(|(a, b)| {
            editor
                .topology()
                .bond_between(*a, *b)
                .and_then(|id| editor.topology().bond(id))
                .is_some_and(|bond| bond.order() == BondOrder::Single)
        })
        .unwrap();

    // A ring bond keeps its length and says so.
    let ring_bond = bond(&editor, a, b);
    editor
        .topology
        .set_bond_order(ring_bond, BondOrder::Double)
        .unwrap();
    let report = editor.placement().settle_bonds([ring_bond]).unwrap();
    assert!(report.bonds[0].in_ring);
    assert!(report.bonds[0].moved_atoms.is_empty());
    editor
        .topology
        .set_bond_order(ring_bond, BondOrder::Single)
        .unwrap();

    editor.topology.remove_bond(ring_bond).unwrap();
    editor.placement().settle_atoms([a, b]).unwrap();
    for atom in [a, b] {
        assert_settled(&editor, atom, 2, &[120.0]);
        assert_planar(&editor, atom);
    }
    editor.finish();
}

#[test]
fn bonds_settle_by_moving_their_smaller_side() {
    let (mut editor, first) = built("C");
    let second = grow(&mut editor, first, "C");
    let third = grow(&mut editor, second, "C");
    let before = point(&editor, first);
    let id = bond(&editor, first, second);
    editor
        .topology
        .set_bond_order(id, BondOrder::Double)
        .unwrap();
    let report = editor.placement().settle_bonds([id]).unwrap();
    let settled = &report.bonds[0];
    assert_eq!(settled.bond, id);
    assert!(!settled.in_ring);
    // The methyl end and its hydrogens move; the ethyl side stays.
    assert_eq!(settled.moved_atoms.len(), 4);
    assert!(settled.moved_atoms.contains(&first));
    assert!(!settled.moved_atoms.contains(&third));
    assert!((point(&editor, first) - before).norm() > 0.1);
    assert_length(&editor, first, second, BondOrder::Double);
    // An ideal bond does not move.
    let report = editor.placement().settle_bonds([id]).unwrap();
    assert!(report.bonds[0].moved_atoms.is_empty());
}

#[test]
fn settling_in_place_bonds_two_molecules_where_they_stand() {
    // Propane joins ethane at its middle carbon, which takes a third heavy
    // neighbor (its whole shape); ethane's carbon takes a second (an angle).
    let (mut editor, first) = built("C");
    let middle = grow(&mut editor, first, "C");
    grow(&mut editor, middle, "C");
    let at = (point(&editor, middle) + Vector3::new(0.4, 0.3, 2.6))
        .scaled(Length::from_angstrom(1.0).as_nm());
    let other = editor
        .placement()
        .place_atom(Atom::new(Element::C), at)
        .unwrap();
    editor.placement().settle_atoms([other]).unwrap();
    grow(&mut editor, other, "C");
    let id = editor
        .topology
        .add_bond(middle, other, BondOrder::Single)
        .unwrap();
    let heavy = |editor: &Draft| {
        editor
            .topology()
            .atom_indices()
            .filter(|atom| !is_hydrogen(editor, *atom))
            .map(|atom| (atom, point(editor, atom)))
            .collect::<Vec<_>>()
    };
    let before = heavy(&editor);
    let length = distance(&editor, middle, other);

    // Settling as a builder would turn a side to the shape's angles.
    let mut turning = editor.clone();
    let report = turning.placement().settle_atoms([middle, other]).unwrap();
    assert!(report
        .atoms
        .iter()
        .any(|atom| !atom.turned_atoms.is_empty()));

    let report = editor
        .placement()
        .settle_atoms_in_place([middle, other])
        .unwrap();
    assert!(report
        .atoms
        .iter()
        .all(|atom| atom.turned_atoms.is_empty() && !atom.angle_in_ring));
    for (atom, was) in before {
        assert!(
            (point(&editor, atom) - was).norm() < 1.0e-9,
            "a heavy atom moved"
        );
    }
    assert!((distance(&editor, middle, other) - length).abs() < 1.0e-9);
    assert_eq!(hydrogens(&editor, middle).len(), 1);
    assert_eq!(hydrogens(&editor, other).len(), 2);
    for atom in [middle, other] {
        for hydrogen in hydrogens(&editor, atom) {
            let found = distance(&editor, atom, hydrogen);
            assert!((found - ideal(Element::C, Element::H, BondOrder::Single)).abs() < LENGTH);
            // No hydrogen sits on a heavy neighbor.
            for neighbor in heavy_neighbors(&editor, atom) {
                assert!(angle(&editor, hydrogen, atom, neighbor) > 60.0);
            }
        }
    }
    assert_eq!(
        editor.topology().bond(id).unwrap().order(),
        BondOrder::Single
    );
    editor.finish();
}

#[test]
fn settling_in_place_blames_no_ring_for_the_angle_a_join_makes() {
    // A ring carbon joins a chain larger than its ring at 60° to a ring
    // bond: the ring's own angle is fine, so no ring holds an angle off.
    let mut editor = Draft::new();
    let placed = editor
        .placement()
        .place_fragment(
            fragment("cyclohexane").unwrap(),
            Point3::origin().scaled(Length::from_angstrom(1.0).as_nm()),
        )
        .unwrap();
    let carbon = placed
        .atoms
        .iter()
        .map(|(_, atom)| *atom)
        .find(|atom| !is_hydrogen(&editor, *atom))
        .unwrap();
    let neighbor = heavy_neighbors(&editor, carbon)[0];
    let along = point(&editor, neighbor) - point(&editor, carbon);
    let along = along / along.norm();
    let across = along.cross(Vector3::new(0.0, 0.0, 1.0));
    let across = across / across.norm();
    let at = (point(&editor, carbon) + (along * 0.5 + across * 0.75_f64.sqrt()) * 1.6)
        .scaled(Length::from_angstrom(1.0).as_nm());
    let start = editor
        .placement()
        .place_atom(Atom::new(Element::C), at)
        .unwrap();
    editor.placement().settle_atoms([start]).unwrap();
    let mut end = start;
    for _ in 0..11 {
        end = grow(&mut editor, end, "C");
    }
    editor
        .topology
        .add_bond(carbon, start, BondOrder::Single)
        .unwrap();
    let report = editor
        .placement()
        .settle_atoms_in_place([carbon, start])
        .unwrap();
    assert!(report.atoms.iter().all(|atom| !atom.angle_in_ring));
    assert_eq!(hydrogens(&editor, carbon).len(), 1);
    editor.finish();
}

#[test]
fn settling_rejects_states_outside_the_builder_and_changes_nothing() {
    let (mut editor, carbon) = built("C");
    let other = grow(&mut editor, carbon, "C");
    // Five units of bond valence on a carbon.
    let extra = editor.topology.add_atom(Atom::new(Element::C)).unwrap();
    editor
        .positions
        .push(Point3::new(0.0, 0.0, 3.0).scaled(Length::from_angstrom(1.0).as_nm()));
    editor
        .topology
        .add_bond(carbon, extra, BondOrder::Quadruple)
        .unwrap();
    let before = editor.positions.clone();
    let count = editor.topology().atom_count();
    let error = editor
        .placement()
        .settle_atoms([other, carbon])
        .unwrap_err();
    assert!(matches!(
        error.kind(),
        AnalysisErrorKind::ExcessBuilderValence {
            atom: Some(atom),
            valence: 5,
            ..
        } if *atom == carbon
    ));
    assert!(error
        .to_string()
        .ends_with("has valence 5. C takes valence 4."));
    assert_eq!(editor.positions.clone(), before);
    assert_eq!(editor.topology().atom_count(), count);
}

#[test]
fn elements_outside_the_builder_follow_the_valence_model() {
    let (editor, germanium) = built("Ge");
    assert_eq!(hydrogens(&editor, germanium).len(), 4);
    let (editor, sodium) = built("Na");
    assert!(hydrogens(&editor, sodium).is_empty());
}

/// Attaches a single-bonded `symbol` to `parent` at its first free
/// position and settles both, as a builder does.
fn grow_free(editor: &mut Draft, parent: AtomIndex, symbol: &str) -> AtomIndex {
    let direction = editor
        .placement()
        .free_directions(parent, BondOrder::Single)
        .unwrap()[0];
    let atom = editor
        .placement()
        .attach_atom(
            parent,
            Atom::new(element(symbol)),
            BondOrder::Single,
            AttachmentSite::Toward(direction),
        )
        .unwrap()
        .atom;
    editor.placement().settle_atoms([parent, atom]).unwrap();
    atom
}

/// The angles between the neighbors of `atom`, in degrees, ascending.
fn neighbor_angles(editor: &Draft, atom: AtomIndex) -> Vec<f64> {
    let neighbors = editor
        .topology()
        .neighbors(atom)
        .unwrap()
        .collect::<Vec<_>>();
    let mut angles = neighbors
        .iter()
        .enumerate()
        .flat_map(|(index, a)| {
            neighbors[index + 1..]
                .iter()
                .map(move |b| angle(editor, *a, atom, *b))
        })
        .collect::<Vec<_>>();
    angles.sort_by(f64::total_cmp);
    angles
}

/// Asserts that the angles at `atom` are, within [`ANGLE`], `count` each of
/// 90°, 120°, and 180°.
fn assert_hypervalent(editor: &Draft, atom: AtomIndex, counts: [usize; 3]) {
    let angles = neighbor_angles(editor, atom);
    let found = [90.0, 120.0, 180.0].map(|ideal| {
        angles
            .iter()
            .filter(|angle| (**angle - ideal).abs() < ANGLE)
            .count()
    });
    assert_eq!(found, counts, "{angles:?}");
}

/// Methanesulfenic acid, CH3–S–OH, built from hydrogen sulfide.
fn methanesulfenic_acid() -> (Draft, AtomIndex) {
    let (mut editor, sulfur) = built("S");
    grow(&mut editor, sulfur, "C");
    grow(&mut editor, sulfur, "O");
    assert_settled(&editor, sulfur, 0, &[TETRAHEDRAL]);
    (editor, sulfur)
}

#[test]
fn a_third_neighbor_makes_a_seesaw_with_its_lone_pair_equatorial() {
    let (mut editor, sulfur) = methanesulfenic_acid();
    let chlorine = grow_free(&mut editor, sulfur, "Cl");
    // Sulfur(IV) takes a hydrogen: three heavy neighbors, a hydrogen, and an
    // equatorial lone pair, so one axial pair, one equatorial pair, and four
    // right angles.
    assert_settled(&editor, sulfur, 1, &[90.0, 120.0, 180.0]);
    assert_hypervalent(&editor, sulfur, [4, 1, 1]);
    assert!(neighbor_angles(&editor, sulfur)[0] > 85.0);
    assert_length(&editor, sulfur, chlorine, BondOrder::Single);
    editor.finish();
}

#[test]
fn a_fourth_neighbor_makes_phosphorus_a_trigonal_bipyramid() {
    let (mut editor, phosphorus) = built("P");
    let carbons = [(); 3].map(|()| grow(&mut editor, phosphorus, "C"));
    assert_settled(&editor, phosphorus, 0, &[TETRAHEDRAL]);
    grow_free(&mut editor, phosphorus, "Cl");
    assert_settled(&editor, phosphorus, 1, &[90.0, 120.0, 180.0]);
    assert_hypervalent(&editor, phosphorus, [6, 3, 1]);
    for carbon in carbons {
        assert_settled(&editor, carbon, 3, &[TETRAHEDRAL]);
    }
    editor.finish();
}

#[test]
fn sulfur_four_to_six_settles_octahedral() {
    let (mut editor, sulfur) = methanesulfenic_acid();
    grow_free(&mut editor, sulfur, "Cl");
    // In place of the hydrogen, a fourth heavy neighbor: sulfur(IV) without
    // hydrogens.
    grow(&mut editor, sulfur, "F");
    assert_settled(&editor, sulfur, 0, &[90.0, 120.0, 180.0]);
    assert_hypervalent(&editor, sulfur, [4, 1, 1]);
    // A fifth makes sulfur(VI), which takes a hydrogen.
    let report = {
        let direction = editor
            .placement()
            .free_directions(sulfur, BondOrder::Single)
            .unwrap()[0];
        let fluorine = editor
            .placement()
            .attach_atom(
                sulfur,
                Atom::new(Element::F),
                BondOrder::Single,
                AttachmentSite::Toward(direction),
            )
            .unwrap()
            .atom;
        editor.placement().settle_atoms([sulfur, fluorine]).unwrap()
    };
    assert_eq!(report.added_count(), 1);
    assert!(!report.atoms[0].turned_atoms.is_empty());
    assert_settled(&editor, sulfur, 1, &[90.0, 180.0]);
    assert_hypervalent(&editor, sulfur, [12, 0, 3]);
    editor.finish();
}

#[test]
fn a_ring_holds_a_hypervalent_angle_and_says_so() {
    let mut editor = Draft::new();
    let placed = editor
        .placement()
        .place_fragment(
            fragment("cyclopentane").unwrap(),
            Point3::origin().scaled(Length::from_angstrom(1.0).as_nm()),
        )
        .unwrap();
    let atom = placed
        .atoms
        .iter()
        .map(|(_, atom)| *atom)
        .find(|atom| !is_hydrogen(&editor, *atom))
        .unwrap();
    change_element(&mut editor, atom, "S");
    let ring = heavy_neighbors(&editor, atom);
    let positions = ring
        .iter()
        .map(|neighbor| point(&editor, *neighbor))
        .collect::<Vec<_>>();
    let direction = editor
        .placement()
        .free_directions(atom, BondOrder::Single)
        .unwrap()[0];
    let chlorine = editor
        .placement()
        .attach_atom(
            atom,
            Atom::new(element("Cl")),
            BondOrder::Single,
            AttachmentSite::Toward(direction),
        )
        .unwrap()
        .atom;
    let report = editor.placement().settle_atoms([atom, chlorine]).unwrap();
    // The ring's angle at sulfur, near the pentagon's 108°, is far from the
    // seesaw's equatorial 120° and axial 90°; the ring stays, and the
    // chlorine turns.
    let settled = &report.atoms[0];
    assert!(settled.angle_in_ring);
    assert_eq!(settled.turned_atoms, [chlorine]);
    assert_eq!(settled.added_hydrogens.len(), 1);
    for (neighbor, before) in ring.iter().zip(&positions) {
        assert!((point(&editor, *neighbor) - *before).norm() < 1e-9);
    }
    editor.finish();
}

/// Seeded xorshift.
struct Random(u64);

impl Random {
    fn below(&mut self, bound: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 % bound as u64) as usize
    }
}

/// One random builder edit of `editor` and its settling; `false` when the
/// edit was refused or leaves a state outside the builder, which the caller
/// undoes.
fn random_edit(editor: &mut Draft, random: &mut Random) -> bool {
    const ELEMENTS: [&str; 8] = ["C", "N", "O", "S", "P", "Se", "Cl", "F"];
    let heavy = editor
        .topology()
        .atom_indices()
        .filter(|atom| !is_hydrogen(editor, *atom))
        .collect::<Vec<_>>();
    // Half the edits are of the first atom, so that it grows hypervalent,
    // and half of all edits attach an atom.
    let atom = heavy[random.below(2 * heavy.len()).saturating_sub(heavy.len())];
    let settled = match random.below(6) {
        0..=2 => {
            let order = [BondOrder::Single, BondOrder::Single, BondOrder::Double][random.below(3)];
            let own = hydrogens(editor, atom);
            let site = if !own.is_empty() && random.below(2) == 0 {
                AttachmentSite::Hydrogen(own[random.below(own.len())])
            } else {
                match editor.placement().free_directions(atom, order) {
                    Ok(directions) if !directions.is_empty() => {
                        AttachmentSite::Toward(directions[random.below(directions.len())])
                    }
                    _ => return false,
                }
            };
            let symbol = ELEMENTS[random.below(ELEMENTS.len())];
            let Ok(attached) =
                editor
                    .placement()
                    .attach_atom(atom, Atom::new(element(symbol)), order, site)
            else {
                return false;
            };
            editor.placement().settle_atoms([atom, attached.atom])
        }
        3 => {
            let symbol = ELEMENTS[random.below(ELEMENTS.len())];
            let value = atom_of(editor, atom).with_element(element(symbol));
            editor.topology.replace_atom(atom, value).unwrap();
            let bonds = heavy_neighbors(editor, atom)
                .into_iter()
                .map(|neighbor| bond(editor, atom, neighbor))
                .collect::<Vec<_>>();
            editor.placement().settle_bonds(bonds).unwrap();
            editor.placement().settle_atoms([atom])
        }
        4 => {
            let value = atom_of(editor, atom);
            let charges = builder_charges(value.element()).unwrap();
            let charge = charges[random.below(charges.len())];
            editor
                .topology
                .replace_atom(atom, value.with_formal_charge(charge))
                .unwrap();
            editor.placement().settle_atoms([atom])
        }
        _ => {
            let neighbors = heavy_neighbors(editor, atom);
            if neighbors.is_empty() {
                return false;
            }
            let other = neighbors[random.below(neighbors.len())];
            let order = [BondOrder::Single, BondOrder::Double, BondOrder::Triple][random.below(3)];
            let id = bond(editor, atom, other);
            editor.topology.set_bond_order(id, order).unwrap();
            editor.placement().settle_bonds([id]).unwrap();
            editor.placement().settle_atoms([atom, other])
        }
    };
    match settled {
        Ok(_) => true,
        Err(error) => match error.kind() {
            AnalysisErrorKind::UnknownBuilderElement { atom: Some(_), .. }
            | AnalysisErrorKind::UnsupportedBuilderCharge { atom: Some(_), .. }
            | AnalysisErrorKind::ExcessBuilderValence { atom: Some(_), .. }
            | AnalysisErrorKind::InvalidValence { .. }
            | AnalysisErrorKind::UnsupportedGeometry { .. } => false,
            _ => panic!("settling failed: {error}"),
        },
    }
}

#[test]
fn random_edits_keep_every_angle_of_a_tree_open() {
    let mut random = Random(0x2545_f491_4f6c_dd1d);
    for sequence in 0..300 {
        let symbol = ["S", "P", "Se", "N", "C"][sequence % 5];
        let (mut editor, _) = built(symbol);
        for step in 0..12 {
            let before = editor.clone();
            if !random_edit(&mut editor, &mut random) {
                editor = before;
                continue;
            }
            for atom in editor.topology().atom_indices() {
                let angles = neighbor_angles(&editor, atom);
                assert!(
                    angles.first().is_none_or(|smallest| *smallest >= 85.0),
                    "sequence {sequence}, step {step}: {} has {angles:?}",
                    atom_of(&editor, atom).element().symbol()
                );
            }
        }
        editor.finish();
    }
}

/// The smallest angle at `atom` between one of its hydrogens and another
/// neighbor, in degrees; 180° without hydrogens.
fn hydrogen_clearance(editor: &Draft, atom: AtomIndex) -> f64 {
    let neighbors = editor
        .topology()
        .neighbors(atom)
        .unwrap()
        .collect::<Vec<_>>();
    let mut least = 180.0_f64;
    for hydrogen in hydrogens(editor, atom) {
        for other in &neighbors {
            if *other != hydrogen {
                least = least.min(angle(editor, hydrogen, atom, *other));
            }
        }
    }
    least
}

/// A benzene ring placed alone, and its carbons.
fn benzene() -> (Draft, Vec<AtomIndex>) {
    let mut editor = Draft::new();
    let placed = editor
        .placement()
        .place_fragment(
            fragment("benzene").unwrap(),
            Point3::origin().scaled(Length::from_angstrom(1.0).as_nm()),
        )
        .unwrap();
    let carbons = placed
        .atoms
        .iter()
        .map(|(_, atom)| *atom)
        .filter(|atom| !is_hydrogen(&editor, *atom))
        .collect();
    (editor, carbons)
}

#[test]
fn a_hydrogen_on_held_planar_neighbors_stands_normal_to_them() {
    // Diphenylamine, then one ring bond at the carbon carrying the nitrogen
    // made single: that carbon takes a hydrogen beside three neighbors that
    // the ring holds in a plane.
    let (mut editor, carbons) = benzene();
    let carbon = carbons[0];
    let nitrogen = grow(&mut editor, carbon, "N");
    let hydrogen = hydrogens(&editor, nitrogen)[0];
    editor
        .placement()
        .attach_fragment(
            nitrogen,
            fragment("phenyl").unwrap(),
            AttachmentSite::Hydrogen(hydrogen),
        )
        .unwrap();
    editor.placement().settle_atoms([nitrogen]).unwrap();
    let neighbor = heavy_neighbors(&editor, carbon)
        .into_iter()
        .find(|other| {
            *other != nitrogen
                && editor
                    .topology()
                    .bond(bond(&editor, carbon, *other))
                    .unwrap()
                    .order()
                    != BondOrder::Single
        })
        .unwrap();
    let id = bond(&editor, carbon, neighbor);
    editor
        .topology
        .set_bond_order(id, BondOrder::Single)
        .unwrap();
    editor.placement().settle_bonds([id]).unwrap();
    let report = editor.placement().settle_atoms([carbon, neighbor]).unwrap();
    assert!(report.atoms[0].angle_in_ring);
    assert_eq!(hydrogens(&editor, carbon).len(), 1);
    // The clearest site, 90° from each of the three.
    assert!((hydrogen_clearance(&editor, carbon) - 90.0).abs() < ANGLE);
    editor.finish();
}

#[test]
fn two_hydrogens_on_a_held_planar_carbon_straddle_its_plane() {
    // Benzene with both ring bonds of one carbon single: its ring neighbors
    // stay at 120°, and its two hydrogens take mirror sites about the ring.
    let (mut editor, carbons) = benzene();
    let carbon = carbons[0];
    let ring = heavy_neighbors(&editor, carbon);
    for other in &ring {
        let id = bond(&editor, carbon, *other);
        editor
            .topology
            .set_bond_order(id, BondOrder::Single)
            .unwrap();
    }
    editor
        .placement()
        .settle_atoms([carbon, ring[0], ring[1]])
        .unwrap();
    let own = hydrogens(&editor, carbon);
    assert_eq!(own.len(), 2);
    let center = point(&editor, carbon);
    let normal = (point(&editor, ring[0]) - center).cross(point(&editor, ring[1]) - center);
    let normal = normal / normal.norm();
    let [first, second] = [own[0], own[1]].map(|hydrogen| {
        let offset = point(&editor, hydrogen) - center;
        offset.dot(normal) / offset.norm()
    });
    assert!((first + second).abs() < 1e-6, "{first} {second}");
    assert!(first.abs() > 0.5);
    assert!(hydrogen_clearance(&editor, carbon) > 100.0);
    editor.finish();
}

#[test]
fn random_edits_of_rings_keep_hydrogens_clear() {
    let mut random = Random(0x9e37_79b9_7f4a_7c15);
    for sequence in 0..300 {
        let name = ["benzene", "cyclohexane"][sequence % 2];
        let mut editor = Draft::new();
        editor
            .placement()
            .place_fragment(
                fragment(name).unwrap(),
                Point3::origin().scaled(Length::from_angstrom(1.0).as_nm()),
            )
            .unwrap();
        for step in 0..12 {
            let before = editor.clone();
            if !random_edit(&mut editor, &mut random) {
                editor = before;
                continue;
            }
            let atoms = editor.topology().atom_indices().collect::<Vec<_>>();
            for atom in atoms {
                // Two ring neighbors at 120° leave four more domains of an
                // octahedron at most about 83° apart.
                let floor = match editor.placement().atom_domains(atom).unwrap().shape {
                    Some(AtomShape::Octahedral) => 79.5,
                    _ => 85.0,
                };
                let least = hydrogen_clearance(&editor, atom);
                assert!(
                    least >= floor,
                    "{name} sequence {sequence}, step {step}: {} has a hydrogen {least:.1}° from a neighbor",
                    atom_of(&editor, atom).element().symbol()
                );
            }
        }
        editor.finish();
    }
}

/// The signed volume, in Å³, of the first three neighbors of `center` about
/// it, in handle order: its sign is the handedness they settle to.
fn handedness(editor: &Draft, center: AtomIndex) -> f64 {
    let neighbors = editor
        .topology()
        .neighbors(center)
        .unwrap()
        .map(|atom| point(editor, atom) - point(editor, center))
        .collect::<Vec<_>>();
    neighbors[0].dot(neighbors[1].cross(neighbors[2]))
}

#[test]
fn settling_a_flat_center_realizes_its_stored_stereo() {
    // CHFClBr drawn flat: settling turns its neighbors and places its
    // hydrogen, implicit or drawn in the plane, as the wedge says.
    for hydrogen in [false, true] {
        let mut sides = Vec::new();
        for wedge in [1, 6] {
            let mut editor = Draft::of(&crate::placement::flat_chfclbr(wedge, hydrogen));
            let center = editor.topology().atom_indices().next().unwrap();
            editor.placement().settle_atoms([center]).unwrap();
            let volume = handedness(&editor, center);
            assert!(volume.abs() > 0.5, "wedge {wedge}: {volume:.2} Å³");
            sides.push(volume.signum());
            let structure = editor.finish();
            assert_eq!(
                crate::placement::coordinate_disagreements(&structure),
                0,
                "wedge {wedge}, explicit hydrogen {hydrogen}"
            );
        }
        assert_ne!(sides[0], sides[1], "explicit hydrogen {hydrogen}");
    }
}
