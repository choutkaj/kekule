//! Building an assembly's structure: its copies, the bonds between them, and
//! what the copies lose.
use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use crate::algorithms::{
    covalent_bonding_radius, is_metal, within_bonding_distance, COVALENT_BOND_TOLERANCE_ANGSTROM,
};
use crate::ccd::is_cysteine;
use crate::diagnostics::Cancellation;
use crate::fixed_u32_id::FixedId;
use crate::math::{Point3, Vector3};
use crate::molecule::valence_model::is_s_block_metal;
use crate::molecule::{BondOrder, Element, StereoCarrier, StereoElement, StereoElementKind};
use crate::parallel::Run;
use crate::structure::{Geometry, Structure};
use crate::topology::{
    AtomIndex, AtomSelection, BondIndex, ChainIndex, EditMap, Topology, TopologyEditError,
    TopologyEditor,
};
use crate::units::ANGSTROM_PER_NM;

use super::{
    Assembly, AssemblyBond, AssemblyCopy, AssemblyCorrespondence, AssemblyCut, AssemblyError,
    AssemblyReport, AssemblyStereoLoss, AssemblyStructure,
};

impl Assembly {
    /// Builds the assembly from `structure`, the one the report was
    /// interpreted with or one with the same chains and coordinates: for each
    /// generator, a copy of the structure's chains whose label identifiers it
    /// lists, moved by each operation. Listed chains the structure lacks are
    /// skipped.
    ///
    /// A copy keeps the chemistry, hierarchy, occupancies, B factors and atom
    /// properties of its atoms; the result is not perceived. A copy under the
    /// identity keeps its chains' identifiers. Any other copy appends its
    /// operation's name to them, label and author alike, as wwPDB assembly files
    /// name copies: chain `A` under operator `2` becomes `A-2`, under the
    /// product of `12` and `60` `A-12-60`.
    /// Atoms come in generator, operation and source atom order;
    /// [`AssemblyStructure::correspondence`] gives the source atom and the
    /// copy of each.
    ///
    /// A bond between chains of two generators joins their copies under each
    /// operation both generators apply. A copy whose chain is bonded to a
    /// chain no copy under its operation holds loses the bond, and its atom
    /// with a fixed hydrogen count takes a hydrogen in its place, as a
    /// subset does; [`AssemblyReport::cut_bonds`] lists these. A copy of
    /// only some chains of a molecule loses the stereo elements that name
    /// atoms of its other chains, even when the copies are bonded again;
    /// [`AssemblyReport::lost_stereo`] lists these. Cysteine `SG` atoms of
    /// different copies within bonding distance form disulfides, as reading
    /// forms them within the asymmetric unit: when neither carries a hydrogen
    /// atom or a bond to another residue, nor lies within bonding distance of
    /// a transition or post-transition metal it may coordinate, nearest pairs
    /// first;
    /// [`AssemblyReport::created_bonds`] lists them. Other links a source
    /// states to a symmetry mate stay import issues. The structure has no
    /// cell, since copies are not a lattice's content.
    ///
    /// # Errors
    ///
    /// [`AssemblyError::NoAtoms`] when no listed chain has atoms in `structure`,
    /// [`AssemblyError::RepeatedCopy`] when two copies of one chain would take
    /// the same identifiers, and the structure errors of taking the chains
    /// and publishing the copies.
    pub fn to_structure(&self, structure: &Structure) -> Result<AssemblyStructure, AssemblyError> {
        self.to_structure_with(structure, Run::default())
    }

    /// [`Self::to_structure`] under a [`Run`], on the calling thread.
    ///
    /// # Errors
    ///
    /// As [`Self::to_structure`], and [`AssemblyError::Cancelled`] once
    /// `run`'s cancellation is requested.
    pub fn to_structure_with(
        &self,
        structure: &Structure,
        run: Run<'_>,
    ) -> Result<AssemblyStructure, AssemblyError> {
        let cancellation = run.cancellation();
        let cancelled = |source| AssemblyError::Cancelled {
            assembly: self.id.clone(),
            source,
        };
        let edit = |source| AssemblyError::Edit {
            assembly: self.id.clone(),
            source,
        };
        let edit_topology = |source: TopologyEditError| edit(source.into());
        let topology = structure.shared_topology();
        let links = ChainLinks::of(&topology);
        let mut editor = TopologyEditor::new();
        let mut parts = Vec::<(Structure, Vec<Point3>)>::new();
        let mut copies = HashSet::<(ChainIndex, String)>::new();
        let mut placed = Vec::<PlacedCopy>::new();
        let mut lost_stereo = Vec::new();
        for (generator_index, generator) in self.generators.iter().enumerate() {
            Cancellation::poll(cancellation).map_err(cancelled)?;
            let listed = generator
                .chains
                .iter()
                .map(String::as_str)
                .collect::<HashSet<_>>();
            let chains = topology
                .chains()
                .filter(|chain| listed.contains(chain.label_id()))
                .map(|chain| (chain.index(), chain.label_id()))
                .collect::<Vec<_>>();
            if chains.is_empty() || generator.operations.is_empty() {
                continue;
            }
            let selection =
                AtomSelection::for_chains(Arc::clone(&topology), chains.iter().map(|(id, _)| *id))
                    .map_err(|source| AssemblyError::Selection {
                        assembly: self.id.clone(),
                        source,
                    })?;
            if selection.is_empty() {
                continue;
            }
            let whole = selection.len() == structure.atom_count();
            let part = if whole {
                structure.clone()
            } else {
                structure
                    .subset(&selection)
                    .map_err(|source| AssemblyError::Structure {
                        assembly: self.id.clone(),
                        source,
                    })?
            };
            let lost = if whole {
                Vec::new()
            } else {
                stereo_outside(&topology, &selection, part.topology())
            };
            // Part atom `k` is the selection's atom `k`.
            let sources: Arc<[AtomIndex]> = selection.indices().into();
            // The atoms joining copies tracks each copy by: the ends of bonds that leave
            // the generator's chains, and sulfurs that can form disulfides.
            let listed_ids = chains.iter().map(|(id, _)| *id).collect::<HashSet<_>>();
            let tracked = links.tracked(&listed_ids);
            let in_part = tracked
                .iter()
                .filter_map(|&atom| {
                    sources
                        .binary_search(&atom)
                        .ok()
                        .map(|part_atom| (atom, AtomIndex::from_index(part_atom)))
                })
                .collect::<Vec<_>>();
            for (operation_index, operation) in generator.operations.iter().enumerate() {
                Cancellation::poll(cancellation).map_err(cancelled)?;
                let suffix = (!operation.is_identity()).then(|| operation.name());
                for (chain, label) in &chains {
                    let named = copy_name(label, suffix.as_deref());
                    if !copies.insert((*chain, named.clone())) {
                        return Err(AssemblyError::RepeatedCopy {
                            assembly: self.id.clone(),
                            chain: named,
                        });
                    }
                }
                let map = editor.append(part.topology()).map_err(edit_topology)?;
                for chain in part.topology().chains() {
                    editor
                        .set_chain_identifiers(
                            map.chain(chain.index()).expect("an appended chain"),
                            copy_name(chain.label_id(), suffix.as_deref()),
                            chain
                                .author_id()
                                .map(|author| copy_name(author, suffix.as_deref())),
                        )
                        .map_err(edit_topology)?;
                }
                let moved = part
                    .positions()
                    .values()
                    .iter()
                    .map(|point| {
                        let turned = operation
                            .rotation
                            .transform_vector(Vector3::new(point.x, point.y, point.z));
                        Point3::new(
                            turned.x + operation.translation.x,
                            turned.y + operation.translation.y,
                            turned.z + operation.translation.z,
                        )
                    })
                    .collect::<Vec<_>>();
                parts.push((part.clone(), moved));
                lost_stereo.extend(lost.iter().map(|atoms| AssemblyStereoLoss {
                    atoms: atoms.clone(),
                    operation: operation.name(),
                }));
                placed.push(PlacedCopy {
                    generator: generator_index,
                    operation: operation_index,
                    chains: listed_ids.clone(),
                    handles: map.atoms().iter().flatten().copied().collect(),
                    sources: Arc::clone(&sources),
                    atoms: in_part
                        .iter()
                        .map(|&(atom, part_atom)| {
                            (atom, map.atom(part_atom).expect("an appended atom"))
                        })
                        .collect(),
                });
            }
        }
        if placed.is_empty() {
            return Err(AssemblyError::NoAtoms {
                assembly: self.id.clone(),
            });
        }
        // Appending onto an empty draft numbers the copies' atoms densely and
        // deletes none, so the published copies keep the draft's indices.
        let (copied, appended) = editor.publish().map_err(edit_topology)?;
        debug_assert!(appended
            .atoms()
            .iter()
            .enumerate()
            .all(|(slot, atom)| atom.map(AtomIndex::index) == Some(slot)));
        let geometry =
            Geometry::concatenated(parts.iter().map(|(part, moved)| (&**part, moved.clone())))
                .map_err(edit)?;
        let copied = Structure::from_parts(copied, geometry).map_err(edit)?;
        Cancellation::poll(cancellation).map_err(cancelled)?;
        let mut editor = copied.topology().edit();
        let cut_bonds = self
            .join_copies(&links, &placed, &mut editor)
            .map_err(edit_topology)?;
        Cancellation::poll(cancellation).map_err(cancelled)?;
        let disulfides =
            bond_disulfides(&links, &placed, &copied, &mut editor).map_err(edit_topology)?;
        let (joined, map) = editor.publish().map_err(edit_topology)?;
        let structure = copied.edited(joined, &map, &[]).map_err(edit)?;
        let correspondence =
            self.correspondence(topology, structure.shared_topology(), &placed, &map);
        let created_bonds = disulfides
            .into_iter()
            .map(|atoms| AssemblyBond {
                atoms: atoms.map(|atom| map.atom(atom).expect("bonded atoms are published")),
            })
            .collect();
        Ok(AssemblyStructure {
            structure,
            report: AssemblyReport {
                cut_bonds,
                lost_stereo,
                created_bonds,
            },
            correspondence,
        })
    }

    /// Where each published atom of the placed copies came from.
    fn correspondence(
        &self,
        source: Arc<Topology>,
        target: Arc<Topology>,
        placed: &[PlacedCopy],
        published: &EditMap,
    ) -> AssemblyCorrespondence {
        // Every published atom is an atom of one copy, so each entry is set.
        let mut source_atom_indices = vec![AtomIndex::new(0); target.atom_count()];
        let mut atom_copies = vec![0; target.atom_count()];
        for (index, copy) in placed.iter().enumerate() {
            for (&handle, &atom) in copy.handles.iter().zip(copy.sources.iter()) {
                let target = published.atom(handle).expect("copied atoms are published");
                source_atom_indices[target.index()] = atom;
                atom_copies[target.index()] = index;
            }
        }
        let copies = placed
            .iter()
            .map(|copy| AssemblyCopy {
                generator: copy.generator,
                operation: self.generators[copy.generator].operations[copy.operation].clone(),
            })
            .collect();
        AssemblyCorrespondence {
            source,
            target,
            copies,
            source_atom_indices,
            atom_copies,
        }
    }

    /// Bonds each copy to the copy under the same operation that holds the
    /// partner of a bond leaving its chains, and returns the bonds no copy
    /// holds a partner for.
    fn join_copies(
        &self,
        links: &ChainLinks,
        placed: &[PlacedCopy],
        editor: &mut TopologyEditor,
    ) -> Result<Vec<AssemblyCut>, TopologyEditError> {
        let mut cut = Vec::new();
        for copy in placed {
            let operation = &self.generators[copy.generator].operations[copy.operation];
            for link in &links.bonds {
                let (near, far) = match link.chains.map(|chain| copy.chains.contains(&chain)) {
                    [true, false] => (0, 1),
                    [false, true] => (1, 0),
                    _ => continue,
                };
                let partner = placed.iter().find(|other| {
                    other.chains.contains(&link.chains[far])
                        && self.generators[other.generator].operations[other.operation]
                            == *operation
                });
                match partner {
                    // Each bond is made once, from the copy of its first atom.
                    Some(other) if near == 0 => {
                        editor.add_bond(
                            copy.atoms[&link.atoms[0]],
                            other.atoms[&link.atoms[1]],
                            link.order,
                        )?;
                    }
                    Some(_) => {}
                    None => cut.push(AssemblyCut {
                        bond: link.bond,
                        operation: operation.name(),
                    }),
                }
            }
        }
        Ok(cut)
    }
}

/// The focus atoms of the stereo elements of `topology` with a focus atom
/// `selection` holds that name an atom outside it, so that `part`, its
/// subset, lost them.
fn stereo_outside(
    topology: &Topology,
    selection: &AtomSelection,
    part: &Topology,
) -> Vec<Vec<AtomIndex>> {
    let mut lost = Vec::new();
    for (_, element) in topology.stereo_elements() {
        let focus = stereo_focus(topology, element);
        let carriers = stereo_carriers(element);
        let selected = |atoms: &[AtomIndex]| atoms.iter().all(|&atom| selection.contains(atom));
        if !focus.iter().any(|&atom| selection.contains(atom))
            || (selected(&focus) && selected(&carriers))
        {
            continue;
        }
        // A subset keeps an element whose cut carrier its capping hands
        // to an implicit hydrogen.
        if selected(&focus) {
            // Part atom `k` is the selection's atom `k`.
            let mut mapped = focus
                .iter()
                .map(|atom| {
                    AtomIndex::from_index(
                        selection
                            .indices()
                            .binary_search(atom)
                            .expect("a selected focus atom"),
                    )
                })
                .collect::<Vec<_>>();
            mapped.sort_unstable();
            let kept = part.stereo_elements().any(|(_, kept)| {
                let mut atoms = stereo_focus(part, kept);
                atoms.sort_unstable();
                atoms == mapped
            });
            if kept {
                continue;
            }
        }
        lost.push(focus);
    }
    lost
}

/// A tetrahedral center, the two atoms of a double bond or axis, or the
/// ends and the center of a cumulene.
fn stereo_focus(topology: &Topology, element: &StereoElement) -> Vec<AtomIndex> {
    match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => vec![stereo.center],
        StereoElementKind::DoubleBond(stereo) => vec![stereo.left, stereo.right],
        StereoElementKind::Allene(stereo) => vec![stereo.left, stereo.center, stereo.right],
        StereoElementKind::Axis(stereo) => topology
            .bond(stereo.axis)
            .map(|bond| vec![bond.a(), bond.b()])
            .unwrap_or_default(),
    }
}

/// The atoms an element's carriers name.
fn stereo_carriers(element: &StereoElement) -> Vec<AtomIndex> {
    let carriers: &[StereoCarrier] = match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => &stereo.carriers,
        StereoElementKind::DoubleBond(stereo) => &[stereo.left_carrier, stereo.right_carrier],
        StereoElementKind::Allene(stereo) => &[stereo.left_carrier, stereo.right_carrier],
        StereoElementKind::Axis(stereo) => &stereo.carriers,
    };
    carriers
        .iter()
        .filter_map(|carrier| match carrier {
            StereoCarrier::Atom(atom) => Some(*atom),
            _ => None,
        })
        .collect()
}

/// One copy an assembly placed.
struct PlacedCopy {
    generator: usize,
    operation: usize,
    chains: HashSet<ChainIndex>,
    /// The copies of its tracked atoms, by source atom.
    atoms: HashMap<AtomIndex, AtomIndex>,
    /// The copies of all its atoms, in the order of `sources`.
    handles: Vec<AtomIndex>,
    /// The source atom of each atom of the part a generator copies, in the
    /// part's atom order; the generator's copies share it.
    sources: Arc<[AtomIndex]>,
}

/// A bond of the source between two chains.
struct ChainLink {
    bond: BondIndex,
    atoms: [AtomIndex; 2],
    chains: [ChainIndex; 2],
    order: BondOrder,
}

/// What building copies needs of the source's bonds: those between chains,
/// and the cysteine sulfurs free to form a disulfide.
struct ChainLinks {
    bonds: Vec<ChainLink>,
    sulfurs: Vec<(AtomIndex, ChainIndex)>,
}

impl ChainLinks {
    fn of(topology: &Topology) -> Self {
        let chain = |atom| topology.chain_of(atom).map(|chain| chain.index());
        let bonds = topology
            .bonds()
            .filter_map(|(id, bond)| {
                let atoms = [bond.a(), bond.b()];
                let [Some(left), Some(right)] = atoms.map(chain) else {
                    return None;
                };
                (left != right).then(|| ChainLink {
                    bond: id,
                    atoms,
                    chains: [left, right],
                    order: bond.order(),
                })
            })
            .collect();
        let sulfur = Element::from_symbol("S").expect("sulfur");
        let sulfurs = topology
            .atoms()
            .filter(|(_, atom)| atom.element == sulfur)
            .filter_map(|(atom, _)| {
                let residue = topology.residue_of(atom)?;
                let cysteine = is_cysteine(residue.name());
                let named = topology
                    .label_atom_name(atom)
                    .or(topology.author_atom_name(atom));
                // Coordination leaves a sulfur free: a metal it may
                // coordinate is judged by distance below.
                let free = topology
                    .incident_bonds(atom)?
                    .filter(|(_, bond)| bond.order() != BondOrder::Dative)
                    .all(|(_, bond)| {
                        let neighbor = bond.other_atom(atom);
                        topology
                            .atom(neighbor)
                            .is_some_and(|value| value.element.atomic_number() != 1)
                            && topology.residue_of(neighbor).map(|other| other.index())
                                == Some(residue.index())
                    });
                (cysteine && named == Some("SG") && free).then(|| (atom, residue.chain().index()))
            })
            .collect();
        Self { bonds, sulfurs }
    }

    /// The atoms of `chains` a copy of them is tracked by.
    fn tracked(&self, chains: &HashSet<ChainIndex>) -> Vec<AtomIndex> {
        let mut atoms = self
            .bonds
            .iter()
            .flat_map(|link| link.atoms.into_iter().zip(link.chains))
            .chain(self.sulfurs.iter().copied())
            .filter(|(_, chain)| chains.contains(chain))
            .map(|(atom, _)| atom)
            .collect::<Vec<_>>();
        atoms.sort_unstable();
        atoms.dedup();
        atoms
    }
}

/// Bonds the free cysteine sulfurs of different copies that lie within
/// bonding distance, nearest pairs first, each sulfur once, and returns them.
fn bond_disulfides(
    links: &ChainLinks,
    placed: &[PlacedCopy],
    copied: &Structure,
    editor: &mut TopologyEditor,
) -> Result<Vec<[AtomIndex; 2]>, TopologyEditError> {
    let sulfur = Element::from_symbol("S").expect("sulfur");
    let mut sulfurs = Vec::<(usize, AtomIndex, Point3)>::new();
    for (index, copy) in placed.iter().enumerate() {
        for (atom, _) in &links.sulfurs {
            let Some(&handle) = copy.atoms.get(atom) else {
                continue;
            };
            let point = copied
                .position(handle)
                .expect("copied atoms have positions")
                .scaled(ANGSTROM_PER_NM);
            sulfurs.push((index, handle, point));
        }
    }
    // A sulfur within bonding distance of a metal that thiolates bind, a
    // transition or post-transition metal, may coordinate it, as a
    // coordination record states for the asymmetric unit.
    let metals = copied
        .topology()
        .atoms()
        .filter(|(_, atom)| binds_thiolates(atom.element))
        .map(|(handle, atom)| {
            let point = copied
                .position(handle)
                .expect("copied atoms have positions")
                .scaled(ANGSTROM_PER_NM);
            (atom.element, point)
        })
        .collect::<Vec<_>>();
    sulfurs.retain(|&(_, _, point)| {
        !metals
            .iter()
            .any(|&metal| within_bonding_distance((sulfur, point), metal))
    });
    // Sorted along x, each sulfur meets only those within bonding reach on x.
    let reach = 2.0 * covalent_bonding_radius(sulfur).0 + COVALENT_BOND_TOLERANCE_ANGSTROM;
    sulfurs.sort_by(|a, b| a.2.x.total_cmp(&b.2.x).then(a.1.cmp(&b.1)));
    let mut pairs = Vec::new();
    for (index, &(left_copy, left, left_point)) in sulfurs.iter().enumerate() {
        for &(right_copy, right, right_point) in &sulfurs[index + 1..] {
            if right_point.x - left_point.x > reach {
                break;
            }
            if left_copy != right_copy
                && within_bonding_distance((sulfur, left_point), (sulfur, right_point))
            {
                pairs.push((
                    (left_point - right_point).norm(),
                    left.min(right),
                    left.max(right),
                ));
            }
        }
    }
    // Ties fall to copy order, so the result does not depend on the sweep.
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));
    let mut bonded = HashSet::new();
    let mut created = Vec::new();
    for (_, left, right) in pairs {
        if bonded.contains(&left) || bonded.contains(&right) {
            continue;
        }
        bonded.extend([left, right]);
        editor.add_bond(left, right, BondOrder::Single)?;
        created.push([left, right]);
    }
    Ok(created)
}

/// Whether `element` is a metal other than an alkali or alkaline-earth
/// metal, as zinc, iron, copper, or mercury, which cysteine coordinates.
fn binds_thiolates(element: Element) -> bool {
    is_metal(element) && !is_s_block_metal(element.atomic_number())
}

/// A chain identifier with an operation's name appended, or as it is under
/// the identity.
fn copy_name(id: &str, suffix: Option<&str>) -> String {
    match suffix {
        Some(suffix) => format!("{id}-{suffix}"),
        None => id.to_owned(),
    }
}
