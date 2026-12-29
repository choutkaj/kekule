//! Molecules, the connected components of a topology's bonds, and unique
//! molecules, the classes of molecules equal up to atom order.
use std::collections::HashMap;
use std::fmt;
use std::sync::Arc;

use super::{AtomIndex, BondIndex, EditMap, MoleculeClass, Topology};
use crate::algorithms::{canonical_certificate, dense_ranks, CanonicalCertificate, LabelStereo, LabelingGraph};
use crate::fixed_u32_id::FixedId;
use crate::molecule::{
    Atom, AxisOrientation, DoubleBondOrientation, StereoCarrier, StereoElement, StereoElementId,
    StereoElementKind, StereoFocus, StereoGroupKind, TetrahedralOrientation,
};

/// The connected components of a topology: each molecule's atoms and bonds
/// in topology order, molecules ordered by their first atom.
#[derive(Debug)]
pub(crate) struct Components {
    atom_molecules: Vec<u32>,
    atom_starts: Vec<u32>,
    atoms: Vec<AtomIndex>,
    bond_starts: Vec<u32>,
    bonds: Vec<BondIndex>,
    stereo_starts: Vec<u32>,
    stereo: Vec<StereoElementId>,
}

impl Components {
    fn of(topology: &Topology) -> Self {
        let atom_count = topology.atom_count();
        let mut atom_molecules = vec![u32::MAX; atom_count];
        let mut count = 0u32;
        let mut stack = Vec::new();
        for start in 0..atom_count {
            if atom_molecules[start] != u32::MAX {
                continue;
            }
            atom_molecules[start] = count;
            stack.push(AtomIndex::from_index(start));
            while let Some(atom) = stack.pop() {
                for neighbor in topology.neighbors(atom).expect("dense atoms are live") {
                    if atom_molecules[neighbor.index()] == u32::MAX {
                        atom_molecules[neighbor.index()] = count;
                        stack.push(neighbor);
                    }
                }
            }
            count += 1;
        }
        let molecules = count as usize;
        let (atom_starts, atoms) = group(
            molecules,
            (0..atom_count).map(|atom| (atom_molecules[atom], AtomIndex::from_index(atom))),
        );
        let (bond_starts, bonds) = group(
            molecules,
            topology
                .bonds()
                .map(|(index, bond)| (atom_molecules[bond.a().index()], index)),
        );
        let (stereo_starts, stereo) = group(
            molecules,
            topology.stereo_elements().map(|(id, element)| {
                let atom = match element.kind.focus() {
                    StereoFocus::Atom(atom) => atom,
                    StereoFocus::Bond(bond) => topology.bond(bond).expect("stereo names live bonds").a(),
                };
                (atom_molecules[atom.index()], id)
            }),
        );
        Self {
            atom_molecules,
            atom_starts,
            atoms,
            bond_starts,
            bonds,
            stereo_starts,
            stereo,
        }
    }

    fn len(&self) -> usize {
        self.atom_starts.len() - 1
    }
}

/// Groups `items` by their group number, keeping their order in each group.
fn group<T: Copy>(groups: usize, items: impl Iterator<Item = (u32, T)>) -> (Vec<u32>, Vec<T>) {
    let items = items.collect::<Vec<_>>();
    let mut starts = vec![0u32; groups + 1];
    for &(group, _) in &items {
        starts[group as usize + 1] += 1;
    }
    for group in 0..groups {
        starts[group + 1] += starts[group];
    }
    let mut next = starts.clone();
    let mut grouped = Vec::with_capacity(starts[groups] as usize);
    // Fill in order: items arrive in index order, so each group stays sorted.
    let mut slots = vec![None; starts[groups] as usize];
    for (group, item) in items {
        let slot = &mut next[group as usize];
        slots[*slot as usize] = Some(item);
        *slot += 1;
    }
    grouped.extend(slots.into_iter().map(|item| item.expect("every slot is filled")));
    (starts, grouped)
}

impl Topology {
    pub(crate) fn components(&self) -> &Components {
        self.components
            .get_or_init(|| Arc::new(Components::of(self)))
    }

    /// The number of molecules.
    pub fn molecule_count(&self) -> usize {
        self.components().len()
    }

    /// The molecules, ordered by their first atom.
    ///
    /// ```
    /// let topology = kekule::smiles::to_topology("O.CCO.[Na+]")?;
    /// let sizes: Vec<_> = topology.molecules().map(|m| m.atom_count()).collect();
    /// assert_eq!(sizes, [1, 3, 1]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn molecules(&self) -> impl ExactSizeIterator<Item = Molecule<'_>> + DoubleEndedIterator {
        (0..self.molecule_count()).map(move |index| Molecule::new(self, index))
    }

    /// Molecule `index` in the order of [`Self::molecules`], or `None` when
    /// there are not that many.
    pub fn molecule(&self, index: usize) -> Option<Molecule<'_>> {
        (index < self.molecule_count()).then(|| Molecule::new(self, index))
    }

    /// The molecule holding `atom`, or `None` when `atom` names no atom.
    pub fn molecule_of(&self, atom: AtomIndex) -> Option<Molecule<'_>> {
        let index = *self.components().atom_molecules.get(atom.index())?;
        Some(Molecule::new(self, index as usize))
    }

    /// Whether the topology is one molecule: it has atoms and they are all
    /// connected.
    pub fn is_connected(&self) -> bool {
        self.molecule_count() == 1
    }

    /// The molecules grouped by equal represented chemistry: atoms, bonds,
    /// and stereo equal up to atom order. Each class names a representative,
    /// its first molecule, and maps the atoms of every member onto it.
    ///
    /// Molecules whose canonical labeling exceeds its search bounds, and
    /// molecules with atropisomeric axes, join a class only when they equal
    /// its representative in atom order.
    ///
    /// ```
    /// let topology = kekule::smiles::to_topology("O.CCO.O.[H]O[H].OCC")?;
    /// let unique = topology.unique_molecules();
    /// // Water, ethanol, and water with explicit hydrogens.
    /// assert_eq!(unique.len(), 3);
    /// let ethanol = &unique.classes()[1];
    /// assert_eq!(ethanol.members().len(), 2);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn unique_molecules(&self) -> UniqueMolecules {
        UniqueMolecules::of(self)
    }
}

/// One connected component of a [`Topology`]'s bonds: its atoms and bonds in
/// topology order.
#[derive(Clone, Copy)]
pub struct Molecule<'a> {
    topology: &'a Topology,
    index: usize,
}

impl fmt::Debug for Molecule<'_> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("Molecule")
            .field("index", &self.index)
            .field("atoms", &self.atoms())
            .finish()
    }
}

impl PartialEq for Molecule<'_> {
    fn eq(&self, other: &Self) -> bool {
        std::ptr::eq(self.topology, other.topology) && self.index == other.index
    }
}

impl<'a> Molecule<'a> {
    fn new(topology: &'a Topology, index: usize) -> Self {
        Self { topology, index }
    }

    /// The topology holding this molecule.
    pub const fn topology(self) -> &'a Topology {
        self.topology
    }

    /// This molecule's position in [`Topology::molecules`].
    pub const fn index(self) -> usize {
        self.index
    }

    /// The atoms, in topology order.
    pub fn atoms(self) -> &'a [AtomIndex] {
        let components = self.topology.components();
        &components.atoms[components.atom_starts[self.index] as usize
            ..components.atom_starts[self.index + 1] as usize]
    }

    /// The bonds, in topology order.
    pub fn bonds(self) -> &'a [BondIndex] {
        let components = self.topology.components();
        &components.bonds[components.bond_starts[self.index] as usize
            ..components.bond_starts[self.index + 1] as usize]
    }

    /// The represented stereo elements focused on this molecule.
    pub(crate) fn stereo_ids(self) -> &'a [StereoElementId] {
        let components = self.topology.components();
        &components.stereo[components.stereo_starts[self.index] as usize
            ..components.stereo_starts[self.index + 1] as usize]
    }

    /// The number of atoms.
    pub fn atom_count(self) -> usize {
        self.atoms().len()
    }

    /// The number of bonds.
    pub fn bond_count(self) -> usize {
        self.bonds().len()
    }

    /// Whether `atom` is one of this molecule's atoms.
    pub fn contains(self, atom: AtomIndex) -> bool {
        self.topology
            .components()
            .atom_molecules
            .get(atom.index())
            .is_some_and(|&molecule| molecule as usize == self.index)
    }

    /// The sum of the atoms' formal charges.
    pub fn formal_charge(self) -> i64 {
        self.atoms()
            .iter()
            .map(|&atom| i64::from(self.payload(atom).formal_charge))
            .sum()
    }

    /// This molecule's class, derived from its atoms, bonds, and residues.
    pub fn class(self) -> MoleculeClass {
        super::classification::molecule_class(self)
    }

    /// A copy of this molecule as a topology of its own, with the atoms,
    /// bonds, stereo, hierarchy rows, and property rows of this molecule and
    /// without perception, and the map from this topology's indices to the
    /// copy's. Chains and residues without atoms of the molecule are left
    /// out.
    pub fn to_topology(self) -> (Topology, EditMap) {
        self.topology
            .induced(self.atoms())
            .expect("a whole molecule cuts no bond")
    }

    fn payload(self, atom: AtomIndex) -> &'a Atom {
        self.topology.atom(atom).expect("molecule atoms are live")
    }
}

/// Classes of a topology's molecules with equal represented chemistry, from
/// [`Topology::unique_molecules`], in the order of their representatives.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UniqueMolecules {
    classes: Vec<UniqueMolecule>,
    molecule_classes: Vec<u32>,
}

/// One class of [`UniqueMolecules`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UniqueMolecule {
    members: Vec<UniqueMember>,
}

/// One member of a [`UniqueMolecule`]: a molecule and, for each atom of the
/// representative in its order, the member's atom in its place.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UniqueMember {
    molecule: usize,
    atoms: Vec<AtomIndex>,
}

impl UniqueMember {
    /// The member's position in [`Topology::molecules`].
    pub fn molecule(&self) -> usize {
        self.molecule
    }

    /// For each atom of the representative, in the representative's atom
    /// order, the member's atom in its place.
    pub fn atoms(&self) -> &[AtomIndex] {
        &self.atoms
    }
}

impl UniqueMolecule {
    /// The representative's position in [`Topology::molecules`].
    pub fn representative(&self) -> usize {
        self.members[0].molecule
    }

    /// Every member, the representative first and the others in molecule
    /// order.
    pub fn members(&self) -> &[UniqueMember] {
        &self.members
    }
}

impl UniqueMolecules {
    /// The classes, ordered by their representatives.
    pub fn classes(&self) -> &[UniqueMolecule] {
        &self.classes
    }

    /// The number of classes.
    pub fn len(&self) -> usize {
        self.classes.len()
    }

    /// Whether the topology has no molecules.
    pub fn is_empty(&self) -> bool {
        self.classes.is_empty()
    }

    /// The class of molecule `molecule`, by its position in
    /// [`Topology::molecules`], or `None` when there is no such molecule.
    pub fn class_of(&self, molecule: usize) -> Option<usize> {
        self.molecule_classes
            .get(molecule)
            .map(|&class| class as usize)
    }

    /// Values given per atom of each class's representative, in the
    /// representative's atom order, expanded to one value per topology atom:
    /// each member atom takes the value of the representative atom it maps
    /// onto. `per_class` holds one list per class.
    ///
    /// # Errors
    ///
    /// [`LengthMismatch`](crate::diagnostics::LengthMismatch) of classes, or
    /// of values when a list does not have one value per atom of its
    /// representative.
    pub fn expand_atom_values<T: Clone>(
        &self,
        topology: &Topology,
        per_class: &[impl AsRef<[T]>],
    ) -> Result<Vec<T>, crate::failure::LengthMismatch> {
        use crate::failure::{Countable, LengthMismatch};
        if per_class.len() != self.classes.len() {
            return Err(LengthMismatch::new(
                Countable::Molecule,
                self.classes.len(),
                per_class.len(),
            ));
        }
        let mut values = vec![None; topology.atom_count()];
        for (class, values_of_class) in self.classes.iter().zip(per_class) {
            let values_of_class = values_of_class.as_ref();
            let atoms = class.members[0].atoms.len();
            if values_of_class.len() != atoms {
                return Err(LengthMismatch::new(
                    Countable::Value,
                    atoms,
                    values_of_class.len(),
                ));
            }
            for member in &class.members {
                for (&atom, value) in member.atoms.iter().zip(values_of_class) {
                    values[atom.index()] = Some(value.clone());
                }
            }
        }
        Ok(values
            .into_iter()
            .map(|value| value.expect("every atom is in one molecule"))
            .collect())
    }

    fn of(topology: &Topology) -> Self {
        let mut classes: Vec<UniqueMolecule> = Vec::new();
        let mut molecule_classes = vec![0u32; topology.molecule_count()];
        // A molecule equal to an earlier one in atom order takes its class and
        // its map, as positions in its own atom order, without labeling.
        let mut exact = HashMap::<ExactKey, (usize, Arc<[usize]>)>::new();
        let mut canonical =
            HashMap::<(Vec<AtomKey>, CanonicalCertificate), (usize, Vec<usize>)>::new();
        for molecule in topology.molecules() {
            let atoms = molecule.atoms();
            let key = ExactKey::of(molecule);
            let (class, positions) = if let Some((class, positions)) = exact.get(&key) {
                (*class, Arc::clone(positions))
            } else {
                let labeled = canonical_form(molecule);
                let matched = labeled
                    .as_ref()
                    .and_then(|(form, _)| canonical.get(form));
                let (class, positions) = match (matched, &labeled) {
                    (Some((class, representative_order)), Some((_, order))) => {
                        // Label `l` names representative position
                        // `representative_order[l]` and member position
                        // `order[l]`.
                        let mut positions = vec![0; atoms.len()];
                        for (&representative, &member) in representative_order.iter().zip(order) {
                            positions[representative] = member;
                        }
                        (*class, Arc::<[usize]>::from(positions))
                    }
                    _ => {
                        let class = classes.len();
                        classes.push(UniqueMolecule {
                            members: Vec::new(),
                        });
                        if let Some((form, order)) = labeled {
                            canonical.insert(form, (class, order));
                        }
                        (class, (0..atoms.len()).collect())
                    }
                };
                exact.insert(key, (class, Arc::clone(&positions)));
                (class, positions)
            };
            classes[class].members.push(UniqueMember {
                molecule: molecule.index(),
                atoms: positions.iter().map(|&position| atoms[position]).collect(),
            });
            molecule_classes[molecule.index()] = class as u32;
        }
        Self {
            classes,
            molecule_classes,
        }
    }
}

/// The payload of one atom as unique molecules compare it.
type AtomKey = (
    u8,
    Option<std::num::NonZeroU16>,
    i8,
    Option<(u8, Option<u8>)>,
    Option<u8>,
    Option<std::num::NonZeroU32>,
);

fn atom_key(atom: &Atom) -> AtomKey {
    (
        atom.element.atomic_number(),
        atom.isotope,
        atom.formal_charge,
        atom.radical
            .map(|radical| (radical.electron_count(), radical.spin_multiplicity())),
        match atom.hydrogens {
            crate::molecule::ImplicitHydrogens::Fixed(count) => Some(count),
            crate::molecule::ImplicitHydrogens::Inferred => None,
        },
        atom.atom_map,
    )
}

/// A molecule's chemistry in its own atom order: atoms, bonds as local
/// endpoint pairs, and stereo over local atoms.
#[derive(Debug, PartialEq, Eq, Hash)]
struct ExactKey {
    atoms: Vec<AtomKey>,
    bonds: Vec<(u32, u32, u8)>,
    stereo: Vec<String>,
}

impl ExactKey {
    fn of(molecule: Molecule<'_>) -> Self {
        let topology = molecule.topology();
        let local = Local::of(molecule);
        let atoms = molecule
            .atoms()
            .iter()
            .map(|&atom| atom_key(topology.atom(atom).expect("molecule atoms are live")))
            .collect();
        let bonds = molecule
            .bonds()
            .iter()
            .map(|&bond| {
                let bond = topology.bond(bond).expect("molecule bonds are live");
                (local.atom(bond.a()), local.atom(bond.b()), bond.order as u8)
            })
            .collect();
        let stereo = stereo_of(molecule)
            .map(|(element, group)| {
                let mut element = element.clone();
                element.map_references(
                    |atom| AtomIndex::new(local.atom(atom)),
                    |bond| BondIndex::new(local.bond(bond)),
                );
                format!("{:?}{group:?}", element.kind)
            })
            .collect();
        Self {
            atoms,
            bonds,
            stereo,
        }
    }
}

/// Local positions of a molecule's atoms and bonds.
struct Local<'a> {
    molecule: Molecule<'a>,
}

impl<'a> Local<'a> {
    fn of(molecule: Molecule<'a>) -> Self {
        Self { molecule }
    }

    fn atom(&self, atom: AtomIndex) -> u32 {
        self.molecule
            .atoms()
            .binary_search(&atom)
            .expect("references stay in their molecule") as u32
    }

    fn bond(&self, bond: BondIndex) -> u32 {
        self.molecule
            .bonds()
            .binary_search(&bond)
            .expect("references stay in their molecule") as u32
    }
}

/// The stereo elements of a molecule with the kind of their group.
fn stereo_of<'a>(
    molecule: Molecule<'a>,
) -> impl Iterator<Item = (&'a StereoElement, Option<StereoGroupKind>)> + 'a {
    let topology = molecule.topology();
    molecule.stereo_ids().iter().map(move |&id| {
        let element = topology.stereo_element(id).expect("components name live stereo");
        let group = element.group.map(|group| {
            topology
                .stereo_group(group)
                .expect("an element's group is live")
                .kind
        });
        (element, group)
    })
}

/// The canonical form of a molecule, its atom payloads in label order and
/// the certificate of its labeling, with the molecule position of each label;
/// `None` past the labeling's bounds or with an atropisomeric axis.
fn canonical_form(molecule: Molecule<'_>) -> Option<((Vec<AtomKey>, CanonicalCertificate), Vec<usize>)> {
    const MAX_STATES: usize = 10_000;
    const MAX_WORK: usize = 10_000_000;
    let topology = molecule.topology();
    let atoms = molecule.atoms();
    let local = Local::of(molecule);
    let keys = atoms
        .iter()
        .map(|&atom| atom_key(topology.atom(atom).expect("molecule atoms are live")))
        .collect::<Vec<_>>();
    let initial = dense_ranks(&keys);
    let mut adjacency = vec![Vec::new(); atoms.len()];
    for &bond in molecule.bonds() {
        let bond = topology.bond(bond).expect("molecule bonds are live");
        let (a, b) = (local.atom(bond.a()) as usize, local.atom(bond.b()) as usize);
        adjacency[a].push((b, bond.order as u8));
        adjacency[b].push((a, bond.order as u8));
    }
    for neighbors in &mut adjacency {
        neighbors.sort_unstable();
    }
    let carrier = |carrier: StereoCarrier| match carrier {
        StereoCarrier::Atom(atom) => local.atom(atom) as usize,
        StereoCarrier::ImplicitHydrogen => atoms.len(),
        StereoCarrier::ImplicitLonePair => atoms.len() + 1,
    };
    let mut stereo = Vec::new();
    let mut stereo_atoms = vec![false; atoms.len()];
    let mut element_groups = Vec::new();
    for (element, group) in stereo_of(molecule) {
        for &atom in atoms {
            if element.references_atom(atom) {
                stereo_atoms[local.atom(atom) as usize] = true;
            }
        }
        stereo.push(match &element.kind {
            StereoElementKind::Tetrahedral(value) => LabelStereo::Tetrahedral {
                center: local.atom(value.center) as usize,
                carriers: value.carriers.iter().copied().map(carrier).collect(),
                clockwise: value.orientation == Some(TetrahedralOrientation::Clockwise),
            },
            StereoElementKind::DoubleBond(value) => LabelStereo::DoubleBond {
                left: local.atom(value.left) as usize,
                right: local.atom(value.right) as usize,
                left_carrier: carrier(value.left_carrier),
                right_carrier: carrier(value.right_carrier),
                together: value.orientation == Some(DoubleBondOrientation::Together),
            },
            StereoElementKind::Allene(value) => LabelStereo::Allene {
                center: local.atom(value.center) as usize,
                left: local.atom(value.left) as usize,
                right: local.atom(value.right) as usize,
                left_carrier: carrier(value.left_carrier),
                right_carrier: carrier(value.right_carrier),
                clockwise: value.orientation == Some(AxisOrientation::Clockwise),
            },
            StereoElementKind::Axis(_) => return None,
        });
        element_groups.push((element.group, group));
    }
    // Groups by their position among the molecule's elements.
    let mut groups = Vec::<(StereoGroupKind, Vec<usize>)>::new();
    let mut group_positions = HashMap::new();
    for (position, (id, kind)) in element_groups.iter().enumerate() {
        if let (Some(id), Some(kind)) = (id, kind) {
            let entry = *group_positions.entry(*id).or_insert_with(|| {
                groups.push((*kind, Vec::new()));
                groups.len() - 1
            });
            groups[entry].1.push(position);
        }
    }
    let graph = LabelingGraph {
        adjacency,
        initial,
        stereo,
        groups,
        stereo_atoms,
    };
    let (order, certificate) = canonical_certificate(graph, MAX_STATES, MAX_WORK).ok()?;
    let mut payloads = keys.clone();
    payloads.sort_unstable();
    payloads.dedup();
    Some(((payloads, certificate), order))
}
