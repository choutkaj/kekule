//! The restore checks: one rejected case for each check of
//! [`Violation`], and accepted cases at each boundary.
//!
//! The checks are frozen. Removing a check is allowed, and adding one is a
//! format break: files that loaded before would fail to load. A check of a
//! new element kind is the exception, since no earlier file holds one.

use std::collections::BTreeSet;

use super::provenance::{find, read, resealed};
use crate::diagnostics::DiagnosticKind;
use crate::io::native::restore::{self, DefinitionParts, MoleculeParts, TopologyParts, Violation};
use crate::molecule::{
    AlleneStereo, Atom, AtomId, AxisOrientation, AxisStereo, Bond, BondId, BondOrder,
    DoubleBondOrientation, DoubleBondStereo, Element, ImplicitHydrogens, MoleculeEditor,
    MoleculeProperties, StereoCarrier, StereoElementId, StereoElementKind, StereoGroup,
    StereoGroupKind, TetrahedralOrientation, TetrahedralStereo,
};
use crate::native::{self, NativeWriteOptions};
use crate::perception::Perception;
use crate::test_fixtures::{chain_text, perceive, read_smiles};
use crate::topology::{
    AtomSiteId, AtomSiteMetadata, InstanceAtomId, MoleculeClass, MoleculeDefinitionId,
    MoleculeInstanceId, RawAtomSites, RawChain, RawHierarchyError, RawResidues, ResidueClass,
    ResidueId, ResidueLabels, Topology, TopologyProperties,
};

/// The name of each check. The match is exhaustive, so a new check needs a
/// name here and a case below.
fn check(violation: &Violation) -> &'static str {
    match violation {
        Violation::NoAtoms => "no atoms",
        Violation::BondAtomMissing { .. } => "bond atom missing",
        Violation::SelfBond { .. } => "self bond",
        Violation::DuplicateBond { .. } => "duplicate bond",
        Violation::AdjacencyOrder { .. } => "adjacency order",
        Violation::Disconnected { .. } => "disconnected",
        Violation::StereoAtomMissing { .. } => "stereo atom missing",
        Violation::StereoBondMissing { .. } => "stereo bond missing",
        Violation::DuplicateFocus { .. } => "duplicate focus",
        Violation::DuplicateCarrier { .. } => "duplicate carrier",
        Violation::CarrierNotBonded { .. } => "carrier not bonded",
        Violation::NeighborNotCarrier { .. } => "neighbor not carrier",
        Violation::HydrogenCarriers { .. } => "hydrogen carriers",
        Violation::NotDouble { .. } => "not double",
        Violation::FocusNotBondEnds { .. } => "focus not bond ends",
        Violation::NotAlleneCenter { .. } => "not allene center",
        Violation::LonePairCarrier { .. } => "lone pair carrier",
        Violation::CarrierIsFocus { .. } => "carrier is focus",
        Violation::CarrierNotOnEndpoint { .. } => "carrier not on endpoint",
        Violation::NoHydrogenToCarry { .. } => "no hydrogen to carry",
        Violation::Overcoordinated { .. } => "overcoordinated",
        Violation::AxisCarrierNotAtom { .. } => "axis carrier not atom",
        Violation::AxisCarrierNotOnOneEnd { .. } => "axis carrier not on one end",
        Violation::AxisCarriersOnOneEnd { .. } => "axis carriers on one end",
        Violation::EmptyGroup { .. } => "empty group",
        Violation::GroupMemberMissing { .. } => "group member missing",
        Violation::DuplicateGroupMember { .. } => "duplicate group member",
        Violation::ElementInTwoGroups { .. } => "element in two groups",
        Violation::NoInstances => "no instances",
        Violation::InstanceDefinitionMissing { .. } => "instance definition missing",
        Violation::DefinitionUnused { .. } => "definition unused",
        Violation::AtomOrderLength { .. } => "atom order length",
        Violation::AtomOrderAtomMissing { .. } => "atom order atom missing",
        Violation::AtomOrderDuplicate { .. } => "atom order duplicate",
        Violation::Hierarchy(error) => match error {
            RawHierarchyError::ResidueColumns => "residue columns",
            RawHierarchyError::AtomSiteColumns => "site columns",
            RawHierarchyError::CapacityExceeded(_) => "hierarchy capacity",
            RawHierarchyError::InvalidResidue(_) => "chain lists a missing residue",
            RawHierarchyError::ResidueListedTwice(_) => "residue listed twice",
            RawHierarchyError::InvalidAtomSite(_) => "residue lists a missing site",
            RawHierarchyError::AtomSiteListedTwice(_) => "site listed twice",
            RawHierarchyError::ResidueUnlisted(_) => "residue unlisted",
            RawHierarchyError::AtomSiteUnlisted(_) => "site unlisted",
            RawHierarchyError::DuplicateAtomPlacement(_) => "atom placed twice",
        },
        Violation::SiteAtomMissing { .. } => "site atom missing",
    }
}

/// The number of checks, one per arm of [`check`]. Hierarchy capacity is a
/// resource limit, not a check: no test input of 2³² nodes is built.
const CHECKS: usize = 44;

fn atom(symbol: &str) -> Atom {
    Atom::new(Element::from_symbol(symbol).unwrap())
}

fn bond(a: u32, b: u32, order: BondOrder) -> Bond {
    Bond::new(AtomId::new(a), AtomId::new(b), order)
}

fn on(raw: u32) -> StereoCarrier {
    StereoCarrier::Atom(AtomId::new(raw))
}

const H: StereoCarrier = StereoCarrier::ImplicitHydrogen;
const LONE_PAIR: StereoCarrier = StereoCarrier::ImplicitLonePair;

fn molecule(atoms: Vec<Atom>, bonds: Vec<Bond>) -> MoleculeParts {
    let properties = MoleculeProperties::new(atoms.len(), bonds.len());
    MoleculeParts {
        atoms,
        bonds,
        adjacency: None,
        stereo: Vec::new(),
        groups: Vec::new(),
        properties,
    }
}

/// Atom 0 bonded to atoms 1, 2, and 3, with `hydrogens` on atom 0.
fn center(hydrogens: ImplicitHydrogens) -> MoleculeParts {
    let single = BondOrder::Single;
    molecule(
        vec![
            atom("C").with_hydrogens(hydrogens),
            atom("F"),
            atom("Cl"),
            atom("Br"),
        ],
        vec![bond(0, 1, single), bond(0, 2, single), bond(0, 3, single)],
    )
}

fn tetrahedral(carriers: [StereoCarrier; 4]) -> StereoElementKind {
    StereoElementKind::Tetrahedral(TetrahedralStereo {
        center: AtomId::new(0),
        carriers,
        orientation: Some(TetrahedralOrientation::Clockwise),
    })
}

/// `F/C=C/F`: atoms 0 and 3 are fluorines, and bond 1 is the double bond.
fn alkene() -> MoleculeParts {
    molecule(
        vec![atom("F"), atom("C"), atom("C"), atom("F")],
        vec![
            bond(0, 1, BondOrder::Single),
            bond(1, 2, BondOrder::Double),
            bond(2, 3, BondOrder::Single),
        ],
    )
}

fn double_bond(left: StereoCarrier, right: StereoCarrier) -> DoubleBondStereo {
    DoubleBondStereo {
        bond: BondId::new(1),
        left: AtomId::new(1),
        right: AtomId::new(2),
        left_carrier: left,
        right_carrier: right,
        orientation: Some(DoubleBondOrientation::Opposite),
    }
}

fn double(left: StereoCarrier, right: StereoCarrier) -> StereoElementKind {
    StereoElementKind::DoubleBond(double_bond(left, right))
}

/// Bond 2 joins atoms 1 and 2 as an axis, with atom 0 on atom 1 and atoms 3
/// and 4 on atom 2.
fn axial() -> MoleculeParts {
    let single = BondOrder::Single;
    molecule(
        vec![atom("C"), atom("C"), atom("C"), atom("C"), atom("C")],
        vec![
            bond(0, 1, single),
            bond(2, 3, single),
            bond(1, 2, single),
            bond(2, 4, single),
        ],
    )
}

fn axis(carriers: [StereoCarrier; 2]) -> StereoElementKind {
    StereoElementKind::Axis(AxisStereo {
        axis: BondId::new(2),
        carriers,
        orientation: None,
    })
}

fn with_stereo(mut parts: MoleculeParts, stereo: Vec<StereoElementKind>) -> MoleculeParts {
    parts.stereo = stereo;
    parts
}

fn group(members: &[u32]) -> StereoGroup {
    StereoGroup {
        kind: StereoGroupKind::Relative,
        members: members
            .iter()
            .map(|&raw| StereoElementId::new(raw))
            .collect(),
    }
}

/// [`axial`] with one valid axis element and `groups`.
fn grouped(groups: Vec<StereoGroup>) -> MoleculeParts {
    let mut parts = with_stereo(axial(), vec![axis([on(0), on(3)])]);
    parts.groups = groups;
    parts
}

/// The molecules restore rejects, one per molecule check, in check order.
fn rejected_molecules() -> Vec<MoleculeParts> {
    let single = BondOrder::Single;
    let fixed = ImplicitHydrogens::Fixed;
    let mut misordered = alkene();
    misordered.adjacency = Some(vec![
        vec![BondId::new(0)],
        vec![BondId::new(1), BondId::new(1)],
        vec![BondId::new(1), BondId::new(2)],
        vec![BondId::new(2)],
    ]);
    let mut not_double = alkene();
    not_double.bonds[1].order = single;
    let mut hydrogen_ended = alkene();
    hydrogen_ended.atoms[2] = atom("C").with_hydrogens(fixed(0));
    let mut crowded = alkene();
    crowded.atoms.extend([atom("Cl"), atom("Br")]);
    crowded
        .bonds
        .extend([bond(1, 4, single), bond(1, 5, single)]);
    let mut extra_neighbor = center(fixed(1));
    extra_neighbor.atoms.push(atom("I"));
    extra_neighbor.bonds.push(bond(3, 4, single));
    vec![
        molecule(Vec::new(), Vec::new()),
        molecule(vec![atom("C")], vec![bond(0, 1, single)]),
        molecule(vec![atom("C")], vec![bond(0, 0, single)]),
        molecule(
            vec![atom("C"), atom("O")],
            vec![bond(0, 1, single), bond(1, 0, BondOrder::Double)],
        ),
        misordered,
        molecule(vec![atom("C"), atom("O")], Vec::new()),
        with_stereo(
            center(fixed(0)),
            vec![tetrahedral([on(1), on(2), on(3), on(7)])],
        ),
        with_stereo(
            alkene(),
            vec![StereoElementKind::DoubleBond(DoubleBondStereo {
                bond: BondId::new(9),
                ..double_bond(on(0), on(3))
            })],
        ),
        with_stereo(
            center(fixed(1)),
            vec![
                tetrahedral([on(1), on(2), on(3), H]),
                tetrahedral([H, on(1), on(2), on(3)]),
            ],
        ),
        with_stereo(
            center(fixed(1)),
            vec![tetrahedral([on(1), on(1), on(3), H])],
        ),
        with_stereo(extra_neighbor, vec![tetrahedral([on(1), on(2), on(4), H])]),
        with_stereo(
            center(fixed(2)),
            vec![tetrahedral([on(1), on(2), H, LONE_PAIR])],
        ),
        with_stereo(
            center(fixed(0)),
            vec![tetrahedral([on(1), on(2), on(3), H])],
        ),
        with_stereo(not_double, vec![double(on(0), on(3))]),
        with_stereo(
            alkene(),
            vec![StereoElementKind::DoubleBond(DoubleBondStereo {
                left: AtomId::new(0),
                ..double_bond(on(1), on(3))
            })],
        ),
        // The middle atom of an alkene is no allene center.
        with_stereo(
            alkene(),
            vec![StereoElementKind::Allene(AlleneStereo {
                center: AtomId::new(1),
                left: AtomId::new(0),
                right: AtomId::new(2),
                left_carrier: on(1),
                right_carrier: on(3),
                orientation: Some(AxisOrientation::Clockwise),
            })],
        ),
        with_stereo(alkene(), vec![double(LONE_PAIR, on(3))]),
        with_stereo(alkene(), vec![double(on(2), on(3))]),
        with_stereo(alkene(), vec![double(on(3), on(3))]),
        with_stereo(hydrogen_ended, vec![double(on(0), H)]),
        with_stereo(crowded, vec![double(on(0), on(3))]),
        with_stereo(axial(), vec![axis([H, on(3)])]),
        with_stereo(axial(), vec![axis([on(2), on(3)])]),
        with_stereo(axial(), vec![axis([on(3), on(4)])]),
        grouped(vec![group(&[])]),
        grouped(vec![group(&[1])]),
        grouped(vec![group(&[0, 0])]),
        grouped(vec![group(&[0]), group(&[0])]),
    ]
}

/// Molecules at the boundaries of the checks, which restore accepts.
fn accepted_molecules() -> Vec<MoleculeParts> {
    let fixed = ImplicitHydrogens::Fixed;
    let mut ordered = alkene();
    ordered.adjacency = Some(vec![
        vec![BondId::new(0)],
        vec![BondId::new(1), BondId::new(0)],
        vec![BondId::new(2), BondId::new(1)],
        vec![BondId::new(2)],
    ]);
    let orders = [
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Double,
        BondOrder::Double,
    ];
    let unnormalized = molecule(
        std::iter::once(atom("Cl"))
            .chain((0..4).map(|_| atom("O")))
            .collect(),
        (1..=4)
            .zip(orders)
            .map(|(oxygen, order)| bond(0, oxygen, order))
            .collect(),
    );
    let mut substituted = alkene();
    substituted.atoms.push(atom("Cl"));
    substituted.bonds.push(bond(1, 4, BondOrder::Single));
    vec![
        // One atom and no bonds.
        molecule(vec![atom("C")], Vec::new()),
        ordered,
        // Perchlorate with oxo double bonds, which publication normalizes.
        unnormalized,
        // A fixed count equal to the implicit-hydrogen carriers.
        with_stereo(
            center(fixed(1)),
            vec![tetrahedral([on(1), on(2), on(3), H])],
        ),
        // An inferred count, with an implicit-hydrogen carrier.
        with_stereo(
            center(ImplicitHydrogens::Inferred),
            vec![tetrahedral([on(1), on(2), on(3), H])],
        ),
        // A lone pair stands for no hydrogen.
        with_stereo(
            center(fixed(0)),
            vec![tetrahedral([on(1), on(2), on(3), LONE_PAIR])],
        ),
        // Two substituents on an endpoint, and an implicit-hydrogen carrier
        // on an endpoint whose count is inferred.
        with_stereo(substituted, vec![double(on(0), H)]),
        // Two substituents on an axis end, and a group of one.
        grouped(vec![group(&[0])]),
    ]
}

fn atom_of(instance: u32, atom: u32) -> InstanceAtomId {
    InstanceAtomId::new(MoleculeInstanceId::new(instance), AtomId::new(atom))
}

/// Methanol and water, one instance each, with one chain of one residue
/// placing the oxygen of methanol; `change` edits the parts.
fn topology_parts(change: impl FnOnce(&mut TopologyParts)) -> TopologyParts {
    let definition = |smiles: &str| DefinitionParts {
        molecule: read_smiles(smiles).unwrap(),
        class: MoleculeClass::SmallMolecule,
        explicit: false,
    };
    let mut parts = TopologyParts {
        definitions: vec![definition("CO"), definition("O")],
        instances: vec![MoleculeDefinitionId::new(0), MoleculeDefinitionId::new(1)],
        atom_order: None,
        chains: vec![RawChain {
            label_id: "A".to_owned(),
            author_id: None,
            residues: vec![ResidueId::new(0)],
        }],
        residues: RawResidues {
            label_keys: vec![0],
            labels: vec![ResidueLabels::new("HOH".to_owned(), None, None, None)],
            classes: vec![ResidueClass::Water],
            explicit: vec![false],
            site_starts: vec![0, 1],
            sites: vec![AtomSiteId::new(0)],
        },
        sites: RawAtomSites {
            atoms: vec![atom_of(0, 1)],
            metadata_keys: vec![0],
            metadata: vec![AtomSiteMetadata::default()],
        },
        properties: TopologyProperties::default(),
    };
    change(&mut parts);
    parts
}

/// The topologies restore rejects, one per topology check, in check order.
fn rejected_topologies() -> Vec<TopologyParts> {
    vec![
        topology_parts(|parts| {
            parts.instances.clear();
            parts.definitions.clear();
        }),
        topology_parts(|parts| parts.instances[1] = MoleculeDefinitionId::new(2)),
        topology_parts(|parts| parts.instances.truncate(1)),
        topology_parts(|parts| parts.atom_order = Some(vec![atom_of(0, 0)])),
        topology_parts(|parts| {
            parts.atom_order = Some(vec![atom_of(0, 0), atom_of(0, 1), atom_of(1, 1)]);
        }),
        topology_parts(|parts| {
            parts.atom_order = Some(vec![atom_of(0, 0), atom_of(0, 0), atom_of(1, 0)]);
        }),
        topology_parts(|parts| parts.residues.explicit.push(false)),
        topology_parts(|parts| parts.sites.metadata_keys[0] = 1),
        topology_parts(|parts| parts.chains[0].residues[0] = ResidueId::new(1)),
        topology_parts(|parts| parts.chains[0].residues.push(ResidueId::new(0))),
        topology_parts(|parts| parts.residues.sites[0] = AtomSiteId::new(1)),
        topology_parts(|parts| {
            parts.residues.sites.push(AtomSiteId::new(0));
            parts.residues.site_starts[1] = 2;
        }),
        topology_parts(|parts| {
            let residues = &mut parts.residues;
            residues.label_keys.push(0);
            residues.classes.push(ResidueClass::Water);
            residues.explicit.push(false);
            residues.site_starts.push(1);
        }),
        topology_parts(|parts| {
            parts.sites.atoms.push(atom_of(0, 0));
            parts.sites.metadata_keys.push(0);
        }),
        topology_parts(|parts| two_sites(parts, atom_of(0, 1))),
        topology_parts(|parts| parts.sites.atoms[0] = atom_of(1, 4)),
    ]
}

/// The residue places a second site, of `atom`.
fn two_sites(parts: &mut TopologyParts, atom: InstanceAtomId) {
    parts.sites.atoms.push(atom);
    parts.sites.metadata_keys.push(0);
    parts.residues.sites.push(AtomSiteId::new(1));
    parts.residues.site_starts[1] = 2;
}

#[test]
fn every_restore_check_rejects_its_case() {
    // Removing a check is allowed, and adding one is a format break.
    let mut seen = BTreeSet::new();
    for (index, parts) in rejected_molecules().into_iter().enumerate() {
        let Err(violation) = restore::molecule(parts) else {
            panic!("molecule case {index} restores");
        };
        assert!(seen.insert(check(&violation)), "{index}: {violation}");
    }
    for (index, parts) in rejected_topologies().into_iter().enumerate() {
        let Err(violation) = restore::topology(parts) else {
            panic!("topology case {index} restores");
        };
        assert!(seen.insert(check(&violation)), "{index}: {violation}");
    }
    assert_eq!(seen.len(), CHECKS, "{seen:?}");
}

#[test]
fn restore_accepts_each_boundary() {
    for (index, parts) in accepted_molecules().into_iter().enumerate() {
        if let Err(violation) = restore::molecule(parts) {
            panic!("molecule case {index}: {violation}");
        }
    }
    let topology = restore::topology(topology_parts(|_| {})).unwrap();
    assert_eq!(topology.atom_ids().len(), 3);
    // No hierarchy; a chain without residues; a residue without sites; two
    // sites of different atoms in one residue.
    let changes: [fn(&mut TopologyParts); 4] = [
        |parts: &mut TopologyParts| {
            parts.chains.clear();
            parts.residues = RawResidues {
                label_keys: Vec::new(),
                labels: Vec::new(),
                classes: Vec::new(),
                explicit: Vec::new(),
                site_starts: vec![0],
                sites: Vec::new(),
            };
            parts.sites = RawAtomSites {
                atoms: Vec::new(),
                metadata_keys: Vec::new(),
                metadata: Vec::new(),
            };
        },
        |parts: &mut TopologyParts| {
            parts.chains.push(RawChain {
                label_id: "B".to_owned(),
                author_id: None,
                residues: Vec::new(),
            });
        },
        |parts: &mut TopologyParts| {
            let residues = &mut parts.residues;
            residues.label_keys.push(0);
            residues.classes.push(ResidueClass::Water);
            residues.explicit.push(true);
            residues.site_starts.push(1);
            parts.chains[0].residues.push(ResidueId::new(1));
        },
        |parts: &mut TopologyParts| two_sites(parts, atom_of(0, 0)),
    ];
    for change in changes {
        if let Err(violation) = restore::topology(topology_parts(change)) {
            panic!("{violation}");
        }
    }
    let reordered = restore::topology(topology_parts(|parts| {
        parts.atom_order = Some(vec![atom_of(1, 0), atom_of(0, 0), atom_of(0, 1)]);
    }))
    .unwrap();
    assert_eq!(reordered.atom_ids()[0], atom_of(1, 0));
}

#[test]
fn reads_report_restore_violations_with_their_kind() {
    let disconnected = {
        let mut editor = MoleculeEditor::new();
        editor.add_atom(atom("C")).unwrap();
        editor.add_atom(atom("O")).unwrap();
        editor.into_unchecked()
    };
    let bytes = native::write(&disconnected, NativeWriteOptions::default())
        .unwrap()
        .0;
    let error = read(&bytes).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Chemistry, "{error}");
    let text = chain_text(&error);
    assert!(
        text.contains("The stored chemistry does not form a molecule.")
            && text.contains("The molecule is not connected. It has 2 components."),
        "{text}"
    );

    let topology =
        Topology::from_molecules(vec![read_smiles("C").unwrap(), read_smiles("O").unwrap()])
            .unwrap();
    let bytes = native::write(&topology, NativeWriteOptions::default())
        .unwrap()
        .0;
    // The definition count, two classes, the explicit flags, the instance
    // count, then the instances' definitions.
    let instances = find(&bytes, b"TOPO") + 8 + 4 + 2 + 1 + 4;
    assert_eq!(bytes[instances..instances + 8], [0, 0, 0, 0, 1, 0, 0, 0]);
    let mut missing = bytes.clone();
    missing[instances + 4] = 2;
    let error = read(&resealed(missing)).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::InvalidReference, "{error}");
    assert!(
        chain_text(&error).contains("The stored topology is not valid."),
        "{error}"
    );
}

#[test]
fn stored_stereo_is_canonicalized_and_drops_stored_cip() {
    let mut molecule = read_smiles("F[C@](Cl)(Br)I").unwrap();
    perceive(&mut molecule).unwrap();
    crate::stereo::cip::assign_cip_descriptors(&mut molecule, Default::default()).unwrap();
    assert!(molecule.perception().cip().is_some());
    let bytes = native::write(&molecule, NativeWriteOptions::default())
        .unwrap()
        .0;
    // The tetrahedral entry: its kind, its length, the center, then four
    // carriers of a tag and an atom each. Swapping the first two carriers
    // keeps the chirality only together with the opposite orientation, which
    // the restored element has.
    let entry = find(&bytes, &[0, 25, 0, 0, 0, 1, 0, 0, 0]);
    let carriers = entry + 9;
    let mut swapped = bytes.clone();
    let (first, second) = (carriers + 1..carriers + 5, carriers + 6..carriers + 10);
    let first_atom = bytes[first.clone()].to_vec();
    swapped[first.clone()].copy_from_slice(&bytes[second.clone()]);
    swapped[second].copy_from_slice(&first_atom);
    let orientation = carriers + 20;
    swapped[orientation] = 3 - swapped[orientation];
    let decoded = read(&resealed(swapped)).unwrap().into_molecule().unwrap();
    assert_eq!(
        decoded.stereo_elements().collect::<Vec<_>>(),
        molecule.stereo_elements().collect::<Vec<_>>()
    );
    // Only CIP goes; the other sections stay.
    assert!(decoded.perception().cip().is_none());
    assert_ne!(decoded.perception(), &Perception::default());
    assert_eq!(
        decoded.perception().aromaticity(),
        molecule.perception().aromaticity()
    );
    // As stored, the same file keeps its perception.
    let decoded = read(&bytes).unwrap().into_molecule().unwrap();
    assert_eq!(decoded.perception(), molecule.perception());
}
