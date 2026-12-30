//! Small-molecule tasks. Each returns facts keyed by source atom indices.
//!
//! Every task starts from the same preparation: default perception, removal of
//! non-stereogenic assertions, and stereo materialized from coordinates when
//! the source has them, so downstream tasks see the chemistry `parse` reports.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use kekule::descriptors::molecular_formula;
use kekule::perception::aromaticity::{self, AromaticityModel, AromaticityOptions};
use kekule::perception::resonance;
use kekule::perception::rings::{self, RingPerceptionOptions};
use kekule::perception::{Perceived, Perception};

use kekule::descriptors::RotatableBondOptions;
use kekule::stereo::{self, cleanup::StereoCandidate};
use kekule::substructure::{PreparedTopologyTarget, SubstructureMatchOptions};
use kekule::{descriptors, molfile, sdf, smiles};
use kekule::{
    molecule::BondOrder,
    stereo::{
        AxisOrientation, DoubleBondOrientation, StereoCarrier, StereoDescriptor, StereoElementId,
        StereoElementKind, StereoGroupKind, TetrahedralOrientation,
    },
};
use serde_json::{json, Value};

use crate::input::{self, Component};
use crate::{Facts, Failure};
use kekule::units::Length;

mod uff;

/// Matches per query and target, the same bound the reference observer uses.
const MAX_MATCHES: usize = 100_000;

pub(crate) fn observe(
    task: &str,
    format: &str,
    text: &str,
    options: &Value,
) -> Result<Facts, Failure> {
    if task == "write" {
        return write(format, text, options);
    }
    let mut components = input::read(format, text)?;
    for component in &mut components {
        prepare(component)?;
    }
    let mut facts = Facts::new();
    match task {
        "parse" => {
            parse(&components, &mut facts)?;
            if options["coordinates"].as_bool() == Some(true) {
                coordinates(&components, &mut facts)?;
            }
        }
        "rings" => ring_facts(&mut components, &mut facts)?,
        "aromaticity" => aromaticity_facts(&mut components, options, &mut facts)?,
        "conjugation" => conjugation(&components, &mut facts)?,
        "resonance" => resonance_facts(&components, &mut facts)?,
        "stereo.candidates" => candidates(&components, &mut facts)?,
        "stereo.cip" => cip(&mut components, &mut facts)?,
        "symmetry" => symmetry(&components, &mut facts),
        "formula" => formula(&components, &mut facts)?,
        "rotatable" => rotatable(&components, &mut facts)?,
        "smarts" => smarts(&components, options, &mut facts)?,
        "uff" => uff::facts(&components, &mut facts)?,
        other => {
            return Err(Failure::new(
                "request",
                format!("unknown task small.{other}"),
            ))
        }
    }
    Ok(facts)
}

fn prepare(component: &mut Component) -> Result<(), Failure> {
    let topology = &mut component.topology;
    // Default perception of the source fails as "perception" before any
    // stereo work; the stereo edits below no longer read it.
    Perception::of(topology).map_err(|e| Failure::new("perception", e))?;
    let mut editor = topology.edit();
    stereo::cleanup::cleanup_stereo(&mut editor, Default::default())
        .map_err(|e| Failure::new("stereo", e))?;
    if let Some(positions) = &component.positions {
        stereo::coordinates::materialize_coordinate_stereo(
            &mut editor,
            positions,
            Default::default(),
        )
        .map_err(|e| Failure::new("stereo", e))?;
        stereo::cleanup::cleanup_stereo(&mut editor, Default::default())
            .map_err(|e| Failure::new("stereo", e))?;
    }
    // Stereo edits keep every atom, so atom indices still key `source`.
    (*topology, _) = editor.finish().map_err(|e| Failure::new("stereo", e))?;
    component.perception = Perception::of(topology).map_err(|e| Failure::new("perception", e))?;
    Ok(())
}

/// The component's topology with the perception `prepare` computed.
fn perceived(component: &Component) -> Perceived<'_> {
    Perceived::new(&component.topology, &component.perception)
        .expect("prepare perceives the component's own topology")
}

/// Bond endpoints as source indices; dative bonds keep their direction.
fn ends(component: &Component, bond: &kekule::molecule::Bond) -> [usize; 2] {
    let mut ends = [component.atom(bond.a()), component.atom(bond.b())];
    if bond.order() != BondOrder::Dative {
        ends.sort_unstable();
    }
    ends
}

fn order(order: BondOrder) -> Value {
    match order {
        BondOrder::Zero => json!(0),
        BondOrder::Single => json!(1),
        BondOrder::Double => json!(2),
        BondOrder::Triple => json!(3),
        BondOrder::Quadruple => json!(4),
        BondOrder::Dative => json!("dative"),
        other => unimplemented!("the observer does not report {other:?}"),
    }
}

fn min_atom(component: &Component) -> usize {
    component.source.iter().copied().min().unwrap_or(0)
}

fn parse(components: &[Component], facts: &mut Facts) -> Result<(), Failure> {
    for component in components {
        let topology = &component.topology;
        for (id, atom) in topology.atoms() {
            let i = component.atom(id);
            let hydrogens = component.perception.total_hydrogens(topology, id);
            let radicals = atom.radical().map(|r| r.electron_count()).unwrap_or(0);
            facts.push(json!(["atom", i, "element", atom.element().symbol()]));
            facts.push(json!(["atom", i, "isotope", atom.isotope()]));
            facts.push(json!(["atom", i, "charge", atom.formal_charge()]));
            facts.push(json!(["atom", i, "radicals", radicals]));
            facts.push(json!(["atom", i, "hydrogens", hydrogens]));
            facts.push(json!(["atom", i, "map", atom.atom_map()]));
        }
        for (_, bond) in topology.bonds() {
            let [a, b] = ends(component, bond);
            facts.push(json!(["bond", a, b, "order", order(bond.order())]));
        }
        let mut atoms = component.source.clone();
        atoms.sort_unstable();
        facts.push(json!(["component", min_atom(component), "atoms", atoms]));
        stereo_facts(component, facts)?;
    }
    Ok(())
}

/// Source coordinates in Å, for comparing written files with their source.
fn coordinates(components: &[Component], facts: &mut Facts) -> Result<(), Failure> {
    for component in components {
        let Some(positions) = &component.positions else {
            continue;
        };
        for id in component.topology.atom_ids() {
            let point = positions
                .get(id.index())
                .expect("indices are within the positions")
                .scaled(Length::from_nm(1.0).as_angstrom());
            facts.push(json!([
                "atom",
                component.atom(id),
                "xyz",
                [point.x, point.y, point.z]
            ]));
        }
    }
    Ok(())
}

fn permutation_parity(values: &[i64]) -> u8 {
    let mut parity = 0;
    for i in 0..values.len() {
        for j in i + 1..values.len() {
            parity ^= u8::from(values[i] > values[j]);
        }
    }
    parity
}

/// Lowest-numbered neighbour of `center` other than `other`, as in RDKit's
/// double-bond and atropisomer reference carriers.
fn reference_carrier(
    component: &Component,
    center: kekule::topology::AtomIndex,
    other: kekule::topology::AtomIndex,
) -> Result<i64, Failure> {
    Ok(component
        .topology
        .neighbors(center)
        .ok_or_else(|| Failure::new("stereo", "missing atom"))?
        .filter(|id| *id != other)
        .map(|id| component.atom(id) as i64)
        .min()
        .unwrap_or(-1))
}

/// Stereo as canonical parity over source indices. Carriers -1 and -2 are an
/// implicit hydrogen and an implicit lone pair.
fn stereo_facts(component: &Component, facts: &mut Facts) -> Result<(), Failure> {
    let topology = &component.topology;
    let carrier = |c: &StereoCarrier| match c {
        StereoCarrier::Atom(id) => component.atom(*id) as i64,
        StereoCarrier::ImplicitHydrogen => -1,
        StereoCarrier::ImplicitLonePair => -2,
        other => unimplemented!("the observer does not report {other:?}"),
    };
    let mut members: BTreeMap<StereoElementId, Value> = BTreeMap::new();
    for (id, element) in topology.stereo_elements() {
        let (kind, focus, carriers, parity) = match &element.kind {
            StereoElementKind::Tetrahedral(s) => {
                let mut carriers = s.carriers.iter().map(carrier).collect::<Vec<_>>();
                let parity = s.orientation.map(|o| {
                    u8::from(o == TetrahedralOrientation::CounterClockwise)
                        ^ permutation_parity(&carriers)
                });
                carriers.sort_unstable();
                (
                    "tetrahedral",
                    vec![component.atom(s.center)],
                    carriers,
                    parity,
                )
            }
            StereoElementKind::DoubleBond(s) => {
                let selected = [carrier(&s.left_carrier), carrier(&s.right_carrier)];
                let mut reference = [
                    reference_carrier(component, s.left, s.right)?,
                    reference_carrier(component, s.right, s.left)?,
                ];
                let parity = s.orientation.map(|o| {
                    u8::from(o == DoubleBondOrientation::Opposite)
                        ^ u8::from(selected[0] != reference[0])
                        ^ u8::from(selected[1] != reference[1])
                });
                let mut focus = [component.atom(s.left), component.atom(s.right)];
                if focus[0] > focus[1] {
                    focus.swap(0, 1);
                    reference.swap(0, 1);
                }
                ("double_bond", focus.to_vec(), reference.to_vec(), parity)
            }
            StereoElementKind::Axis(s) => {
                let bond = topology
                    .bond(s.axis)
                    .ok_or_else(|| Failure::new("stereo", "missing bond"))?;
                let selected = s.carriers.iter().map(carrier).collect::<Vec<_>>();
                let mut reference = [
                    reference_carrier(component, bond.a(), bond.b())?,
                    reference_carrier(component, bond.b(), bond.a())?,
                ];
                if selected.len() != 2 {
                    return Err(Failure::new("stereo", "axis without two endpoint carriers"));
                }
                let parity = s.orientation.map(|o| {
                    u8::from(o == AxisOrientation::CounterClockwise)
                        ^ u8::from(selected[0] != reference[0])
                        ^ u8::from(selected[1] != reference[1])
                });
                let mut focus = [component.atom(bond.a()), component.atom(bond.b())];
                if focus[0] > focus[1] {
                    focus.swap(0, 1);
                    reference.swap(0, 1);
                }
                ("axis", focus.to_vec(), reference.to_vec(), parity)
            }
            StereoElementKind::Allene(s) => {
                // Each end's reference is its lowest-numbered neighbor
                // outside the chain, as at an axis.
                let chain_neighbor = |end| {
                    topology
                        .neighbors(end)
                        .into_iter()
                        .flatten()
                        .find(|&n| {
                            topology
                                .bond_between(end, n)
                                .and_then(|b| topology.bond(b))
                                .is_some_and(|b| b.order() == BondOrder::Double)
                        })
                        .ok_or_else(|| Failure::new("stereo", "allene end without a double bond"))
                };
                let selected = [carrier(&s.left_carrier), carrier(&s.right_carrier)];
                let mut reference = [
                    reference_carrier(component, s.left, chain_neighbor(s.left)?)?,
                    reference_carrier(component, s.right, chain_neighbor(s.right)?)?,
                ];
                let parity = s.orientation.map(|o| {
                    u8::from(o == AxisOrientation::CounterClockwise)
                        ^ u8::from(selected[0] != reference[0])
                        ^ u8::from(selected[1] != reference[1])
                });
                if component.atom(s.left) > component.atom(s.right) {
                    reference.swap(0, 1);
                }
                (
                    "allene",
                    vec![component.atom(s.center)],
                    reference.to_vec(),
                    parity,
                )
            }
            other => unimplemented!("the observer does not report {other:?}"),
        };
        facts.push(json!(["stereo", kind, focus, "carriers", carriers]));
        facts.push(json!(["stereo", kind, focus, "parity", parity]));
        members.insert(id, json!([kind, focus]));
    }
    for (_, group) in topology.stereo_groups() {
        let mut group_members = group
            .members
            .iter()
            .map(|id| members[id].clone())
            .collect::<Vec<_>>();
        group_members.sort_by_key(Value::to_string);
        facts.push(json!([
            "group",
            group_members,
            "kind",
            group_kind(group.kind)
        ]));
    }
    Ok(())
}

fn group_kind(kind: StereoGroupKind) -> &'static str {
    match kind {
        StereoGroupKind::Absolute => "absolute",
        StereoGroupKind::Relative => "relative",
        StereoGroupKind::Racemic => "racemic",
        StereoGroupKind::And => "and",
        StereoGroupKind::Or => "or",
        other => unimplemented!("the observer does not report {other:?}"),
    }
}

fn ring_facts(components: &mut [Component], facts: &mut Facts) -> Result<(), Failure> {
    let mut sizes = BTreeMap::<usize, usize>::new();
    for component in components.iter_mut() {
        rings::perceive_rings(
            &component.topology,
            &mut component.perception,
            RingPerceptionOptions::membership_only(),
        )
        .expect("membership perception cannot fail");
        let membership = component
            .perception
            .rings()
            .map(|rings| rings.membership())
            .expect("rings installed")
            .clone();
        let ring_options = RingPerceptionOptions::for_molecule(&component.topology);
        rings::perceive_rings(&component.topology, &mut component.perception, ring_options)
            .map_err(|e| Failure::new("rings", e))?;
        let ring_set = component
            .perception
            .rings()
            .and_then(|rings| rings.ring_set())
            .expect("rings installed")
            .clone();
        for ring in ring_set.rings() {
            *sizes.entry(ring.atoms().len()).or_default() += 1;
        }
        let topology = &component.topology;
        for id in topology.atom_ids() {
            facts.push(json!([
                "atom",
                component.atom(id),
                "in_ring",
                membership.atom_in_ring(id)
            ]));
        }
        for (id, bond) in topology.bonds() {
            let [a, b] = ends(component, bond);
            facts.push(json!([
                "bond",
                a,
                b,
                "in_ring",
                membership.bond_in_ring(id)
            ]));
        }
    }
    for (size, count) in sizes {
        facts.push(json!(["rings", size, "count", count]));
    }
    Ok(())
}

fn aromaticity_facts(
    components: &mut [Component],
    options: &Value,
    facts: &mut Facts,
) -> Result<(), Failure> {
    // The protocol key is the aromaticity model, which tasks.py and the RDKit
    // reference both read as "model".
    let model = match options["model"].as_str() {
        Some("rdkit") | None => AromaticityModel::RdkitLike,
        Some("mdl") => AromaticityModel::Mdl,
        Some(other) => return Err(Failure::new("request", format!("unknown model {other:?}"))),
    };
    for component in components.iter_mut() {
        if model != AromaticityModel::RdkitLike {
            aromaticity::perceive_aromaticity(
                &component.topology,
                &mut component.perception,
                AromaticityOptions {
                    model,
                    ..AromaticityOptions::default()
                },
            )
            .map_err(|e| Failure::new("aromaticity", e))?;
        }
        let topology = &component.topology;
        let perception = &component.perception;
        for id in topology.atom_ids() {
            let aromatic = perception
                .aromaticity()
                .map(|aromaticity| aromaticity.atom_is_aromatic(id));
            facts.push(json!(["atom", component.atom(id), "aromatic", aromatic]));
        }
        for (id, bond) in topology.bonds() {
            let [a, b] = ends(component, bond);
            let aromatic = perception
                .aromaticity()
                .map(|aromaticity| aromaticity.bond_is_aromatic(id));
            facts.push(json!(["bond", a, b, "aromatic", aromatic]));
        }
    }
    Ok(())
}

fn conjugation(components: &[Component], facts: &mut Facts) -> Result<(), Failure> {
    for component in components {
        let topology = &component.topology;
        for (id, bond) in topology.bonds() {
            let [a, b] = ends(component, bond);
            let conjugated = component
                .perception
                .conjugation()
                .map(|conjugation| conjugation.bond_is_conjugated(id));
            facts.push(json!(["bond", a, b, "conjugated", conjugated]));
        }
    }
    Ok(())
}

/// Conjugated groups and default-option contributors, per component. A
/// contributor is identified by its nonzero charges and non-single bonds.
fn resonance_facts(components: &[Component], facts: &mut Facts) -> Result<(), Failure> {
    for component in components.iter() {
        let topology = &component.topology;
        let structures = resonance::enumerate_resonance(perceived(component), Default::default())
            .map_err(|e| Failure::new("resonance", e))?;
        for group in structures.groups() {
            let mut atoms = group
                .atoms()
                .iter()
                .map(|&a| component.atom(a))
                .collect::<Vec<_>>();
            atoms.sort_unstable();
            let mut bonds = group
                .bonds()
                .iter()
                .map(|&id| topology.bond(id).map(|bond| ends(component, bond)))
                .collect::<Option<Vec<_>>>()
                .ok_or_else(|| Failure::new("resonance", "missing bond"))?;
            bonds.sort_unstable();
            facts.push(json!(["resonance", "group", atoms[0], "atoms", atoms]));
            facts.push(json!(["resonance", "group", atoms[0], "bonds", bonds]));
        }
        let mut contributors = BTreeSet::new();
        for contributor in structures.contributors() {
            let mut charges = contributor
                .formal_charges()
                .filter(|&(_, q)| q != 0)
                .map(|(id, q)| (component.atom(id), q))
                .collect::<Vec<_>>();
            charges.sort_unstable();
            let mut bonds = Vec::new();
            for (id, bond_order) in contributor.bond_orders() {
                if bond_order != BondOrder::Single {
                    let bond = topology
                        .bond(id)
                        .ok_or_else(|| Failure::new("resonance", "missing bond"))?;
                    bonds.push((ends(component, bond), order(bond_order).to_string()));
                }
            }
            bonds.sort_unstable();
            let charges = charges
                .iter()
                .map(|(i, q)| format!("{i}:{q}"))
                .collect::<Vec<_>>();
            let bonds = bonds
                .iter()
                .map(|([a, b], o)| format!("{a}-{b}:{o}"))
                .collect::<Vec<_>>();
            contributors.insert(format!("{}|{}", charges.join(","), bonds.join(",")));
        }
        let first = min_atom(component);
        facts.push(json!([
            "resonance",
            "contributors",
            first,
            "count",
            structures.contributors().len()
        ]));
        facts.push(json!([
            "resonance",
            "contributors",
            first,
            "set",
            contributors
        ]));
    }
    Ok(())
}

fn candidates(components: &[Component], facts: &mut Facts) -> Result<(), Failure> {
    for component in components {
        let topology = &component.topology;
        for candidate in stereo::cleanup::detect_stereo_candidates(topology, Default::default())
            .map_err(|e| Failure::new("stereo", e))?
        {
            match candidate {
                StereoCandidate::Tetrahedral { center, .. } => {
                    facts.push(json!([
                        "candidate",
                        "tetrahedral",
                        [component.atom(center)],
                        "present",
                        true
                    ]));
                }
                StereoCandidate::DoubleBond { bond, .. } => {
                    let bond = topology
                        .bond(bond)
                        .ok_or_else(|| Failure::new("stereo", "missing bond"))?;
                    facts.push(json!([
                        "candidate",
                        "double_bond",
                        ends(component, bond),
                        "present",
                        true
                    ]));
                }
                StereoCandidate::Allene { center, .. } => {
                    facts.push(json!([
                        "candidate",
                        "allene",
                        [component.atom(center)],
                        "present",
                        true
                    ]));
                }
                other => unimplemented!("the observer does not report {other:?}"),
            }
        }
    }
    Ok(())
}

fn descriptor(descriptor: StereoDescriptor) -> &'static str {
    match descriptor {
        StereoDescriptor::R => "R",
        StereoDescriptor::S => "S",
        StereoDescriptor::LowerR => "r",
        StereoDescriptor::LowerS => "s",
        // RDKit's CIPLabeler writes the pseudoasymmetric double-bond
        // descriptors seqTrans and seqCis as lowercase e and z.
        StereoDescriptor::SeqTrans => "e",
        StereoDescriptor::SeqCis => "z",
        StereoDescriptor::E => "E",
        StereoDescriptor::Z => "Z",
        StereoDescriptor::M => "M",
        StereoDescriptor::P => "P",
        StereoDescriptor::LowerM => "m",
        StereoDescriptor::LowerP => "p",
        other => unimplemented!("the observer does not report {other:?}"),
    }
}

/// CIP labels by focus: atoms for centres and allenes (their middle atom),
/// sorted endpoints for double bonds and atropisomeric axes alike, as RDKit
/// labels both on the bond.
fn cip(components: &mut [Component], facts: &mut Facts) -> Result<(), Failure> {
    for component in components.iter_mut() {
        stereo::cip::assign_cip_descriptors(
            &component.topology,
            &mut component.perception,
            Default::default(),
        )
        .map_err(|e| Failure::new("cip", e))?;
        let component = &*component;
        let topology = &component.topology;
        for (id, element) in topology.stereo_elements() {
            let Some(label) = component
                .perception
                .cip()
                .and_then(|cip| cip.cip_descriptor(id))
            else {
                continue;
            };
            let (kind, focus) = match &element.kind {
                StereoElementKind::Tetrahedral(s) => ("atom", vec![component.atom(s.center)]),
                StereoElementKind::DoubleBond(s) => {
                    let mut focus = vec![component.atom(s.left), component.atom(s.right)];
                    focus.sort_unstable();
                    ("bond", focus)
                }
                StereoElementKind::Axis(s) => {
                    let bond = topology
                        .bond(s.axis)
                        .ok_or_else(|| Failure::new("cip", "missing bond"))?;
                    ("bond", ends(component, bond).to_vec())
                }
                StereoElementKind::Allene(s) => ("atom", vec![component.atom(s.center)]),
                other => unimplemented!("the observer does not report {other:?}"),
            };
            facts.push(json!(["cip", kind, focus, "label", descriptor(label)]));
        }
    }
    Ok(())
}

/// Atom equivalence classes within each component.
fn symmetry(components: &[Component], facts: &mut Facts) {
    for component in components {
        let ranking = descriptors::canonical_atom_ranking(perceived(component));
        let mut classes = BTreeMap::<u32, Vec<usize>>::new();
        for (atom, rank) in ranking.iter() {
            classes.entry(rank).or_default().push(component.atom(atom));
        }
        for mut atoms in classes.into_values() {
            atoms.sort_unstable();
            facts.push(json!(["class", atoms[0], "atoms", atoms]));
        }
    }
}

fn formula(components: &[Component], facts: &mut Facts) -> Result<(), Failure> {
    for component in components {
        let formula =
            molecular_formula(perceived(component)).map_err(|e| Failure::new("formula", e))?;
        let first = min_atom(component);
        for (element, isotope, count) in formula.terms() {
            facts.push(json!([
                "formula",
                first,
                "count",
                element.symbol(),
                isotope,
                count
            ]));
        }
        facts.push(json!(["formula", first, "charge", formula.formal_charge()]));
    }
    Ok(())
}

fn rotatable(components: &[Component], facts: &mut Facts) -> Result<(), Failure> {
    for component in components {
        let topology = &component.topology;
        let detected = descriptors::rotatable_bonds(topology, RotatableBondOptions::STRICT)
            .map_err(|e| Failure::new("rotatable", e))?;
        for &id in detected.bond_ids() {
            let bond = topology
                .bond(id)
                .ok_or_else(|| Failure::new("rotatable", "missing bond"))?;
            let [a, b] = ends(component, bond);
            facts.push(json!(["bond", a, b, "rotatable", true]));
        }
    }
    Ok(())
}

/// Every query in `options.queries` against this record as one target. Each
/// match lists source atom indices in query atom order.
fn smarts(components: &[Component], options: &Value, facts: &mut Facts) -> Result<(), Failure> {
    let queries = options["queries"]
        .as_array()
        .ok_or_else(|| Failure::new("request", "smarts needs options.queries"))?;
    let combined = input::combine(components, "smarts")?;
    let sources = combined
        .topology
        .atom_ids()
        .map(|atom| combined.source(components, atom))
        .collect::<Vec<_>>();
    let topology = Arc::new(combined.topology);
    let target = PreparedTopologyTarget::new(&topology, &combined.perception)
        .expect("the perception is the topology's");
    let match_options = SubstructureMatchOptions::default()
        .with_max_matches(MAX_MATCHES)
        .expect("MAX_MATCHES is positive")
        .with_uniquify(false);
    for (index, smarts) in queries.iter().enumerate() {
        let smarts = smarts.as_str().unwrap_or_default();
        let graph = match kekule::smarts::parse_str(smarts, Default::default()) {
            Ok(graph) => graph,
            Err(_) => {
                facts.push(json!(["query", index, "error", "parse"]));
                continue;
            }
        };
        let matches = match target.all(&graph, match_options) {
            Ok(matches) => matches,
            Err(_) => {
                facts.push(json!(["query", index, "error", "match"]));
                continue;
            }
        };
        let mut mappings = matches
            .iter()
            .map(|found| {
                found
                    .atoms()
                    .iter()
                    .map(|atom| sources[atom.index()])
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        mappings.sort_unstable();
        facts.push(json!(["query", index, "count", mappings.len()]));
        facts.push(json!(["query", index, "matches", mappings]));
    }
    Ok(())
}

/// Kekule's serialization of the input; the reference reads it back.
fn write(format: &str, text: &str, options: &Value) -> Result<Facts, Failure> {
    let target = options["format"].as_str().unwrap_or_default();
    let written = match target {
        "smiles-isomeric" | "smiles-canonical" => {
            let mut components = input::read(format, text)?;
            for component in &mut components {
                prepare(component)?;
            }
            let combined = input::combine(&components, "write")?;
            let source = Perceived::new(&combined.topology, &combined.perception)
                .expect("combine perceives its own topology");
            let mode = if target == "smiles-canonical" {
                smiles::SmilesWriteMode::Canonical
            } else {
                smiles::SmilesWriteMode::Isomeric
            };
            smiles::write(
                source,
                smiles::SmilesWriteOptions::default().with_mode(mode),
            )
            .map(|(text, _)| text)
            .map_err(|e| Failure::new("write", e))?
        }
        "molfile-v2000" | "molfile-v3000" | "sdf" => {
            let structure = match format {
                "mol" => molfile::parse_str(text, Default::default())
                    .map_err(|e| Failure::new("parse", e))?
                    .interpret(Default::default())
                    .map_err(|e| Failure::new("parse", e))?
                    .into_structure(),
                "sdf" => {
                    let document = sdf::parse_str(text, Default::default())
                        .map_err(|e| Failure::new("parse", e))?;
                    let [record] = document.records() else {
                        return Err(Failure::new("request", "expected one SDF record"));
                    };
                    record
                        .interpret(Default::default())
                        .map_err(|e| Failure::new("parse", e))?
                        .into_structure()
                }
                other => {
                    return Err(Failure::new(
                        "request",
                        format!("{target} cannot read {other}"),
                    ))
                }
            };
            if target == "sdf" {
                let record = sdf::SdfRecordInterpretation::new("", structure, vec![]);
                sdf::write(
                    &[record],
                    sdf::SdfWriteOptions::from(
                        molfile::MolfileWriteOptions::default()
                            .with_version(molfile::MolfileWriteVersion::V2000),
                    ),
                )
                .map_err(|e| Failure::new("write", e))?
                .0
            } else {
                let version = if target == "molfile-v3000" {
                    molfile::MolfileWriteVersion::V3000
                } else {
                    molfile::MolfileWriteVersion::V2000
                };
                molfile::write(
                    &structure,
                    molfile::MolfileWriteOptions::default().with_version(version),
                )
                .map_err(|e| Failure::new("write", e))?
                .0
            }
        }
        other => {
            return Err(Failure::new(
                "request",
                format!("unknown write format {other:?}"),
            ))
        }
    };
    Ok(vec![json!(["written", target, written])])
}

#[cfg(test)]
mod tests {
    use super::*;

    fn facts(task: &str, text: &str, options: Value) -> Vec<String> {
        observe(task, "smiles", text, &options)
            .unwrap()
            .iter()
            .map(Value::to_string)
            .collect()
    }

    #[test]
    fn parse_keys_atoms_by_source_position_across_components() {
        let observed = facts("parse", "[Na+].C[C@H](N)C(=O)[O-]", Value::Null);
        let expected = [
            r#"["atom",0,"element","Na"]"#,
            r#"["atom",0,"isotope",null]"#,
            r#"["atom",0,"charge",1]"#,
            r#"["atom",0,"radicals",0]"#,
            r#"["atom",0,"hydrogens",0]"#,
            r#"["atom",0,"map",null]"#,
            r#"["component",0,"atoms",[0]]"#,
        ];
        assert_eq!(&observed[..7], expected);
        assert!(observed.contains(&r#"["component",1,"atoms",[1,2,3,4,5,6]]"#.to_owned()));
        assert!(observed.contains(&r#"["atom",2,"hydrogens",1]"#.to_owned()));
        assert!(observed.contains(&r#"["bond",4,5,"order",2]"#.to_owned()));
        assert!(
            observed.contains(&r#"["stereo","tetrahedral",[2],"carriers",[-1,1,3,4]]"#.to_owned())
        );
        assert!(observed.contains(&r#"["stereo","tetrahedral",[2],"parity",1]"#.to_owned()));
    }

    #[test]
    fn rings_report_membership_and_ring_sizes() {
        let observed = facts("rings", "C1CC1C", Value::Null);
        assert_eq!(
            observed,
            [
                r#"["atom",0,"in_ring",true]"#,
                r#"["atom",1,"in_ring",true]"#,
                r#"["atom",2,"in_ring",true]"#,
                r#"["atom",3,"in_ring",false]"#,
                r#"["bond",0,1,"in_ring",true]"#,
                r#"["bond",1,2,"in_ring",true]"#,
                r#"["bond",0,2,"in_ring",true]"#,
                r#"["bond",2,3,"in_ring",false]"#,
                r#"["rings",3,"count",1]"#,
            ]
        );
    }

    #[test]
    fn cip_labels_centres_by_source_atom() {
        assert_eq!(
            facts("stereo.cip", "C[C@H](N)C(=O)O", Value::Null),
            [r#"["cip","atom",[1],"label","S"]"#]
        );
    }

    #[test]
    fn smarts_reports_matches_and_unparsable_queries() {
        let observed = facts(
            "smarts",
            "CCO",
            json!({"queries": ["[OX2H]", "C~C", "[bad"]}),
        );
        assert_eq!(
            observed,
            [
                r#"["query",0,"count",1]"#,
                r#"["query",0,"matches",[[2]]]"#,
                r#"["query",1,"count",2]"#,
                r#"["query",1,"matches",[[0,1],[1,0]]]"#,
                r#"["query",2,"error","parse"]"#,
            ]
        );
    }

    #[test]
    fn write_returns_the_serialized_text() {
        assert_eq!(
            facts("write", "F/C=C/Cl", json!({"format": "smiles-canonical"})),
            [r#"["written","smiles-canonical","F/C=C/Cl"]"#]
        );
    }
}
