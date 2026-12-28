//! Building an assembly's structure: its copies, the bonds between them, and
//! what the copies lose.
use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use crate::algorithms::{
    covalent_bonding_radius, is_metal, within_bonding_distance, COVALENT_BOND_TOLERANCE_ANGSTROM,
};
use crate::ccd::is_cysteine;
use crate::diagnostics::Cancellation;
use crate::math::Point3;
use crate::molecule::valence_model::is_s_block_metal;
use crate::molecule::{
    AtomId, BondOrder, Element, Molecule, StereoCarrier, StereoElement, StereoElementKind,
};
use crate::parallel::Run;
use crate::structure::{Structure, StructureEditor, StructureError};
use crate::topology::edit::{EditAtomId, EditCorrespondence};
use crate::topology::{
    AtomSelection, ChainId, InstanceAtomId, InstanceBondId, Topology, TopologyAtomIndex,
};
use crate::units::ANGSTROM;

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
    /// A copy keeps the chemistry, perception, hierarchy, occupancies, B
    /// factors and entity properties of its atoms; copies of one molecule share
    /// its definition. A copy under the identity keeps its chains'
    /// identifiers. Any other copy appends its operation's name to them, label
    /// and author alike, on its chains and atom sites, as wwPDB assembly files
    /// name copies: chain `A` under operator `2` becomes `A-2`, under the
    /// product of `12` and `60` `A-12-60`.
    /// Atoms come in generator, operation and source dense order;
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
        let topology = structure.shared_topology();
        let links = ChainLinks::of(&topology);
        let mut editor = StructureEditor::new();
        let mut copies = HashSet::<(ChainId, String)>::new();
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
                .map(|chain| (chain.id(), chain.label_id()))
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
            // The atoms joining copies tracks each copy by: the ends of bonds that leave
            // the generator's chains, and sulfurs that can form disulfides.
            let sources = PartSources::new(part.topology(), &selection);
            let listed_ids = chains.iter().map(|(id, _)| *id).collect::<HashSet<_>>();
            let tracked = links.tracked(&listed_ids);
            let in_part = if whole {
                tracked.iter().map(|&atom| (atom, atom)).collect()
            } else {
                let tracked = tracked.iter().copied().collect::<HashSet<_>>();
                selection
                    .atom_ids()
                    .zip(part.topology().atom_ids().iter().copied())
                    .filter(|(atom, _)| tracked.contains(atom))
                    .collect::<HashMap<_, _>>()
            };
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
                let mapping = editor
                    .append_moved_copy(
                        &part,
                        operation.rotation,
                        operation.translation,
                        &|label, author| {
                            (
                                copy_name(label, suffix.as_deref()),
                                author.map(|author| copy_name(author, suffix.as_deref())),
                            )
                        },
                    )
                    .map_err(edit)?;
                lost_stereo.extend(lost.iter().map(|atoms| AssemblyStereoLoss {
                    atoms: atoms.clone(),
                    operation: operation.name(),
                }));
                placed.push(PlacedCopy {
                    generator: generator_index,
                    operation: operation_index,
                    chains: listed_ids.clone(),
                    handles: mapping.atoms.values().copied().collect(),
                    sources: sources.clone(),
                    atoms: in_part
                        .iter()
                        .map(|(&atom, part_atom)| (atom, mapping.atoms[part_atom]))
                        .collect(),
                });
            }
        }
        if placed.is_empty() {
            return Err(AssemblyError::NoAtoms {
                assembly: self.id.clone(),
            });
        }
        Cancellation::poll(cancellation).map_err(cancelled)?;
        let cut_bonds = self
            .join_copies(&links, &placed, &mut editor)
            .map_err(edit)?;
        Cancellation::poll(cancellation).map_err(cancelled)?;
        let disulfides = bond_disulfides(&links, &placed, &mut editor).map_err(edit)?;
        let (structure, published) = editor.finish_with_correspondence().map_err(edit)?;
        let correspondence =
            self.correspondence(topology, structure.shared_topology(), &placed, &published);
        let created_bonds = disulfides
            .into_iter()
            .map(|atoms| AssemblyBond {
                atoms: atoms
                    .map(|atom| published.atom(atom).expect("bonded atoms are published").0),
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
        published: &EditCorrespondence,
    ) -> AssemblyCorrespondence {
        // Every published atom is an atom of one copy, so each entry is set.
        let mut source_atom_indices = vec![TopologyAtomIndex::new(0); target.atom_count()];
        let mut atom_copies = vec![0; target.atom_count()];
        for (index, copy) in placed.iter().enumerate() {
            for (&handle, &atom) in copy.handles.iter().zip(copy.sources.0.iter()) {
                let (_, target) = published.atom(handle).expect("copied atoms are published");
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
        editor: &mut StructureEditor,
    ) -> Result<Vec<AssemblyCut>, StructureError> {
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
) -> Vec<Vec<InstanceAtomId>> {
    let mut in_part = None::<HashMap<InstanceAtomId, InstanceAtomId>>;
    let mut lost = Vec::new();
    for instance in topology.instances() {
        let molecule = instance.molecule();
        let id = |atom| InstanceAtomId::new(instance.id(), atom);
        for (_, element) in molecule.stereo_elements() {
            let focus = stereo_focus(molecule, element);
            let carriers = stereo_carriers(element);
            let selected =
                |atoms: &[AtomId]| atoms.iter().all(|&atom| selection.contains(id(atom)));
            if !focus.iter().any(|&atom| selection.contains(id(atom)))
                || (selected(&focus) && selected(&carriers))
            {
                continue;
            }
            // A subset keeps an element whose cut carrier its capping hands
            // to an implicit hydrogen.
            if selected(&focus) {
                let map = in_part.get_or_insert_with(|| {
                    selection
                        .atom_ids()
                        .zip(part.atom_ids().iter().copied())
                        .collect()
                });
                let mut mapped = focus.iter().map(|&atom| map[&id(atom)]).collect::<Vec<_>>();
                mapped.sort_unstable();
                let kept = part.instance(mapped[0].instance()).is_some_and(|target| {
                    let molecule = target.molecule();
                    molecule.stereo_elements().any(|(_, kept)| {
                        let mut atoms = stereo_focus(molecule, kept)
                            .into_iter()
                            .map(|atom| InstanceAtomId::new(target.id(), atom))
                            .collect::<Vec<_>>();
                        atoms.sort_unstable();
                        atoms == mapped
                    })
                });
                if kept {
                    continue;
                }
            }
            lost.push(focus.into_iter().map(id).collect());
        }
    }
    lost
}

/// A tetrahedral center, the two atoms of a double bond or axis, or the
/// ends and the center of a cumulene.
fn stereo_focus(molecule: &Molecule, element: &StereoElement) -> Vec<AtomId> {
    match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => vec![stereo.center],
        StereoElementKind::DoubleBond(stereo) => vec![stereo.left, stereo.right],
        StereoElementKind::Allene(stereo) => vec![stereo.left, stereo.center, stereo.right],
        StereoElementKind::Axis(stereo) => molecule
            .bond(stereo.axis)
            .map(|bond| vec![bond.a(), bond.b()])
            .unwrap_or_default(),
    }
}

/// The atoms an element's carriers name.
fn stereo_carriers(element: &StereoElement) -> Vec<AtomId> {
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
    chains: HashSet<ChainId>,
    /// The draft handles of its tracked atoms, by source atom.
    atoms: HashMap<InstanceAtomId, EditAtomId>,
    /// The draft handles of all its atoms, in the order of `sources`.
    handles: Vec<EditAtomId>,
    sources: PartSources,
}

/// The source atom of each atom of the part of a structure a generator
/// copies, in the order of the part's atom identifiers. The generator's
/// copies share it.
#[derive(Clone)]
struct PartSources(Arc<[TopologyAtomIndex]>);

impl PartSources {
    /// `part` holds the atoms of `selection` in the source's dense order.
    fn new(part: &Topology, selection: &AtomSelection) -> Self {
        let mut sources = part
            .atom_ids()
            .iter()
            .zip(selection.indices())
            .map(|(&atom, &source)| (atom, source))
            .collect::<Vec<_>>();
        sources.sort_unstable_by_key(|&(atom, _)| atom);
        Self(sources.into_iter().map(|(_, source)| source).collect())
    }
}

/// A bond of the source between two chains.
struct ChainLink {
    bond: InstanceBondId,
    atoms: [InstanceAtomId; 2],
    chains: [ChainId; 2],
    order: BondOrder,
}

/// What building copies needs of the source's bonds: those between chains,
/// and the cysteine sulfurs free to form a disulfide.
struct ChainLinks {
    bonds: Vec<ChainLink>,
    sulfurs: Vec<(InstanceAtomId, ChainId)>,
}

impl ChainLinks {
    fn of(topology: &Topology) -> Self {
        let chain = |atom: crate::topology::AtomView<'_>| atom.chain().map(|chain| chain.id());
        let bonds = topology
            .bonds()
            .filter_map(|bond| {
                let atoms = bond.atoms();
                let [Some(left), Some(right)] = atoms.map(chain) else {
                    return None;
                };
                (left != right).then(|| ChainLink {
                    bond: bond.id(),
                    atoms: atoms.map(|atom| atom.id()),
                    chains: [left, right],
                    order: bond.bond().order(),
                })
            })
            .collect();
        let sulfur = Element::from_symbol("S").expect("sulfur");
        let sulfurs = topology
            .atoms()
            .filter(|atom| atom.atom().element == sulfur)
            .filter_map(|atom| {
                let site = atom.atom_site()?;
                let residue = site.residue();
                let cysteine = is_cysteine(residue.name());
                let named = site
                    .metadata()
                    .label_atom_id()
                    .or(site.metadata().auth_atom_id());
                let free = atom.neighbors().all(|neighbor| {
                    neighbor.atom().element.atomic_number() != 1
                        && neighbor.residue().map(|other| other.id()) == Some(residue.id())
                });
                (cysteine && named == Some("SG") && free).then(|| (atom.id(), residue.chain().id()))
            })
            .collect();
        Self { bonds, sulfurs }
    }

    /// The atoms of `chains` a copy of them is tracked by.
    fn tracked(&self, chains: &HashSet<ChainId>) -> Vec<InstanceAtomId> {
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
    editor: &mut StructureEditor,
) -> Result<Vec<[EditAtomId; 2]>, StructureError> {
    let sulfur = Element::from_symbol("S").expect("sulfur");
    let mut sulfurs = Vec::<(usize, EditAtomId, Point3)>::new();
    for (index, copy) in placed.iter().enumerate() {
        for (atom, _) in &links.sulfurs {
            let Some(&handle) = copy.atoms.get(atom) else {
                continue;
            };
            let point = editor
                .position(handle)
                .expect("copied atoms are live")
                .value_in(ANGSTROM)
                .expect("positions are lengths");
            sulfurs.push((index, handle, point));
        }
    }
    // A sulfur within bonding distance of a metal that thiolates bind, a
    // transition or post-transition metal, may coordinate it, as a
    // coordination record states for the asymmetric unit.
    let metals = editor
        .topology()
        .atoms()
        .filter(|(_, atom)| binds_thiolates(atom.element))
        .map(|(handle, atom)| {
            let point = editor
                .position(handle)
                .expect("live atoms have positions")
                .value_in(ANGSTROM)
                .expect("positions are lengths");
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
