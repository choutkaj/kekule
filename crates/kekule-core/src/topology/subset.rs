//! Induced subsets of a topology: [`Topology::subset`], the copies that
//! [`Molecule::to_topology`](super::Molecule::to_topology) makes, and
//! [`Topology::in_hierarchy_order`].
use std::collections::BTreeMap;

use crate::diagnostics::{EditError, TopologyMismatch};
use crate::fixed_u32_id::FixedId;
use crate::{
    molecule::ImplicitHydrogens,
    stereo::{StereoCarrier, StereoElement, StereoElementKind, StereoGroup},
};

use super::editor::fixed_counts::{bond_valence, settle};
use super::hierarchy::{Hierarchy, ResidueRecord};
use super::{
    AtomIndex, AtomSelection, BondIndex, ChainIndex, EditMap, Molecule, ResidueIndex, Topology,
    TopologyEditor,
};

impl Topology {
    /// The topology of the atoms `selection` holds, with the bonds between
    /// them, and the map from this topology's indices to the subset's.
    ///
    /// Atoms, bonds, residues, and chains keep their order; residues and
    /// chains without a selected atom are dropped. A subset may cut molecules
    /// freely. A cut caps the selected atom with hydrogens: a fixed
    /// implicit-hydrogen count gains one per unit of bond valence the cut
    /// takes, as [`TopologyEditor::remove_atoms`] of the other atoms leaves
    /// it: never at a metal, and only up to the smallest valence the atom
    /// allows at or above what remains. Inferred counts follow on
    /// perception. Stereo elements that name an atom outside the selection
    /// are dropped, unless the cut atom is a protium carrier that capping
    /// replaces with the center's one implicit hydrogen. Atom, bond,
    /// residue, and chain properties follow; owner properties and
    /// perception do not.
    ///
    /// ```
    /// use kekule::{smiles, topology::AtomSelection};
    ///
    /// let topology = smiles::read("CCO.[OH2]")?;
    /// let water = AtomSelection::from_atoms(topology.clone(), [kekule::topology::AtomIndex::new(3)])?;
    /// let (subset, map) = topology.subset(&water)?;
    /// assert_eq!(subset.atom_count(), 1);
    /// assert_eq!(map.atom(kekule::topology::AtomIndex::new(3)).map(|atom| atom.index()), Some(0));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::TopologyMismatch`](crate::diagnostics::EditErrorKind::TopologyMismatch)
    /// when `selection` belongs to another layout, and
    /// [`EditErrorKind::HydrogenCountOverflow`](crate::diagnostics::EditErrorKind::HydrogenCountOverflow)
    /// when capping would pass 255 hydrogens.
    pub fn subset(&self, selection: &AtomSelection) -> Result<(Topology, EditMap), EditError> {
        if !self.shares_layout(selection.topology()) {
            return Err(EditError::topology_mismatch(TopologyMismatch::Selection));
        }
        self.induced(selection.indices())
    }

    /// This topology with its atoms in hierarchy order: each residue's atoms in
    /// residue order, keeping their own order, then the atoms outside the
    /// hierarchy molecule by molecule, in molecule order. Bonds, residues,
    /// chains, stereo, and properties are kept; only atom indices change, as
    /// the map says, and [`Geometry::remap`](crate::structure::Geometry::remap)
    /// carries coordinates through it. Formats that group records by residue,
    /// such as PDB, write atoms in topology order and need this order.
    ///
    /// ```
    /// use kekule::smiles;
    ///
    /// let topology = smiles::read("CCO")?;
    /// let (ordered, map) = topology.in_hierarchy_order();
    /// assert_eq!(ordered.atom_count(), 3);
    /// assert_eq!(map.atom(kekule::topology::AtomIndex::new(2)).map(|atom| atom.index()), Some(2));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn in_hierarchy_order(&self) -> (Topology, EditMap) {
        let mut atoms = Vec::with_capacity(self.atom_count());
        for residue in 0..self.residue_count() {
            let start = atoms.len();
            atoms.extend_from_slice(
                self.hierarchy
                    .residue_atoms(ResidueIndex::from_index(residue)),
            );
            atoms[start..].sort_unstable();
        }
        for molecule in self.molecules() {
            let start = atoms.len();
            atoms.extend(
                molecule
                    .atom_indices()
                    .iter()
                    .filter(|&&atom| self.hierarchy.atom_residue(atom).is_none()),
            );
            atoms[start..].sort_unstable();
        }
        let (mut topology, map) = self
            .induced(&atoms)
            .expect("a reordering cuts no bond and adds no atom");
        *std::sync::Arc::make_mut(&mut topology.properties).owner_mut() =
            self.properties.owner().clone();
        (topology, map)
    }

    /// [`Self::subset`] of the unique `atoms`, in their order.
    pub(crate) fn induced(&self, atoms: &[AtomIndex]) -> Result<(Topology, EditMap), EditError> {
        let mut atom_map = vec![None; self.atom_count()];
        for (new, &old) in atoms.iter().enumerate() {
            atom_map[old.index()] = Some(AtomIndex::from_index(new));
        }
        let selected = |atom: AtomIndex| atom_map[atom.index()].is_some();
        let mut editor = TopologyEditor::unsettled();
        editor.check_room(atoms.len(), 0)?;
        let mut cuts = false;
        for &atom in atoms {
            let mut value = self.require_atom(atom)?.clone();
            let mut before = 0;
            let mut after = 0;
            for (_, bond) in self.require_incident_bonds(atom)? {
                before += bond_valence(bond.order);
                if selected(bond.other_atom(atom).expect("the bond joins the atom")) {
                    after += bond_valence(bond.order);
                }
            }
            if before != after {
                cuts = true;
                let settled = settle(&value, 0, 0, before, after)
                    .map_err(|count| EditError::hydrogen_count_overflow(atom, count))?;
                if let Some(settled) = settled {
                    value.hydrogens = ImplicitHydrogens::Fixed(settled.count);
                    value.radical = settled.radical;
                }
            }
            editor.add_atom(value)?;
        }
        let mut bonds = Vec::new();
        for &atom in atoms {
            for (bond, value) in self.require_incident_bonds(atom)? {
                let other = value.other_atom(atom).expect("the bond joins the atom");
                if other > atom && selected(other) {
                    bonds.push(bond);
                }
            }
        }
        bonds.sort_unstable();
        let mut bond_map = vec![None; self.bond_count()];
        for &bond in &bonds {
            let value = self.require_bond(bond)?;
            let a = atom_map[value.a().index()].expect("a selected endpoint");
            let b = atom_map[value.b().index()].expect("a selected endpoint");
            bond_map[bond.index()] = Some(editor.add_bond_unpruned(a, b, value.order)?);
        }

        // A cut protium of an atom whose capped count is exactly one is that
        // implicit hydrogen.
        let capped_hydrogen = |editor: &TopologyEditor, focus: AtomIndex, carrier: AtomIndex| {
            !selected(carrier)
                && self.atom(carrier).is_some_and(|atom| {
                    atom.element.atomic_number() == 1
                        && atom.isotope.is_none_or(|mass| mass.get() == 1)
                })
                && atom_map[focus.index()].is_some_and(|target| {
                    editor
                        .atom(target)
                        .is_some_and(|atom| atom.hydrogens == ImplicitHydrogens::Fixed(1))
                })
        };
        let mut elements = BTreeMap::new();
        for (id, element) in self.stereo_elements() {
            let Some(element) = self.remap_stereo(
                element,
                |atom| atom_map[atom.index()],
                |bond| bond_map[bond.index()],
                |focus, carrier| capped_hydrogen(&editor, focus, carrier),
            ) else {
                continue;
            };
            // A copy that cuts no bond keeps the stereo as it stands; only
            // a cut changes what the stereo's atoms carry.
            let copied = if cuts {
                editor.add_stereo_element(element)?
            } else {
                editor.copy_stereo_element(element)?
            };
            elements.insert(id, copied);
        }
        for (_, group) in self.stereo_groups() {
            let members = group
                .members
                .iter()
                .filter_map(|member| elements.get(member).copied())
                .collect::<Vec<_>>();
            if !members.is_empty() {
                editor.add_stereo_group(StereoGroup {
                    kind: group.kind,
                    members,
                })?;
            }
        }
        // A copy that cuts no bond holds chemistry this topology already
        // holds, so it needs no publication checks. Crate projections of
        // drafts that would fail them, such as the stereo recheck's, copy
        // their molecules too.
        let (mut topology, _) = if cuts {
            editor.publish()?
        } else {
            editor.publish_validated()
        };

        let mut residue_map = vec![None; self.residue_count()];
        let mut chain_map = vec![None; self.chain_count()];
        let mut held = vec![false; self.residue_count()];
        for &atom in atoms {
            if let Some(residue) = self.hierarchy.atom_residue(atom) {
                held[residue.index()] = true;
            }
        }
        let mut chains = Vec::new();
        let mut chain_rows = Vec::new();
        let mut residues = Vec::new();
        let mut residue_rows = Vec::new();
        for (old, &kept) in held.iter().enumerate() {
            if !kept {
                continue;
            }
            let record = self
                .hierarchy
                .residue(ResidueIndex::from_index(old))
                .expect("a residue of the topology");
            let chain = *chain_map[record.chain.index()].get_or_insert_with(|| {
                chains.push(
                    self.hierarchy
                        .chain(record.chain)
                        .expect("a chain of the topology")
                        .clone(),
                );
                chain_rows.push(record.chain.index());
                ChainIndex::from_index(chains.len() - 1)
            });
            residue_map[old] = Some(ResidueIndex::from_index(residues.len()));
            residues.push(ResidueRecord {
                chain,
                labels: record.labels.clone(),
            });
            residue_rows.push(old);
        }
        topology.hierarchy = std::sync::Arc::new(Hierarchy::new(
            chains,
            residues,
            atoms
                .iter()
                .map(|&atom| {
                    self.hierarchy
                        .atom_residue(atom)
                        .and_then(|residue| residue_map[residue.index()])
                })
                .collect(),
            atoms
                .iter()
                .map(|&atom| {
                    self.hierarchy
                        .atom_names(atom)
                        .cloned()
                        .expect("selected atoms have name rows")
                })
                .collect(),
        ));
        let atom_rows = atoms.iter().map(|atom| atom.index()).collect::<Vec<_>>();
        let bond_rows = bonds.iter().map(|bond| bond.index()).collect::<Vec<_>>();
        let mut properties = self
            .properties
            .select(&atom_rows, &bond_rows, &chain_rows, &residue_rows)
            .map_err(EditError::property)?;
        properties.owner_mut().clear();
        topology.properties = std::sync::Arc::new(properties);
        let mut map = EditMap::new(atom_map, bond_map, self.atom_count(), topology.atom_count());
        map.set_hierarchy((chain_map, residue_map));
        Ok((topology, map))
    }

    /// `element` with its references mapped into a subset, or `None` when it
    /// names an atom or bond outside it that capping does not replace.
    fn remap_stereo(
        &self,
        element: &StereoElement,
        atom: impl Fn(AtomIndex) -> Option<AtomIndex>,
        bond: impl Fn(BondIndex) -> Option<BondIndex>,
        capped_hydrogen: impl Fn(AtomIndex, AtomIndex) -> bool,
    ) -> Option<StereoElement> {
        let chain_bond = match &element.kind {
            StereoElementKind::DoubleBond(stereo) => Some(stereo.bond),
            StereoElementKind::Allene(stereo) => self
                .incident_bonds(stereo.center)
                .and_then(|mut bonds| bonds.next())
                .map(|(bond, _)| bond),
            _ => None,
        };
        if let Some(chain) = chain_bond.and_then(|bond| self.cumulated_chain(bond))
            && chain
                .bonds()
                .iter()
                .any(|&chain_bond| bond(chain_bond).is_none())
        {
            return None;
        }
        let carrier = |focus: AtomIndex, source| match source {
            StereoCarrier::Atom(source) if capped_hydrogen(focus, source) => {
                Some(StereoCarrier::ImplicitHydrogen)
            }
            StereoCarrier::Atom(source) => atom(source).map(StereoCarrier::Atom),
            other => Some(other),
        };
        let mut kind = element.kind.clone();
        match &mut kind {
            StereoElementKind::Tetrahedral(stereo) => {
                let center = stereo.center;
                stereo.center = atom(center)?;
                for value in &mut stereo.carriers {
                    *value = carrier(center, *value)?;
                }
            }
            StereoElementKind::DoubleBond(stereo) => {
                stereo.bond = bond(stereo.bond)?;
                stereo.left_carrier = carrier(stereo.left, stereo.left_carrier)?;
                stereo.right_carrier = carrier(stereo.right, stereo.right_carrier)?;
                stereo.left = atom(stereo.left)?;
                stereo.right = atom(stereo.right)?;
            }
            StereoElementKind::Axis(stereo) => {
                stereo.axis = bond(stereo.axis)?;
                for value in &mut stereo.carriers {
                    *value = match *value {
                        StereoCarrier::Atom(source) => StereoCarrier::Atom(atom(source)?),
                        other => other,
                    };
                }
            }
            StereoElementKind::Allene(stereo) => {
                stereo.center = atom(stereo.center)?;
                stereo.left_carrier = carrier(stereo.left, stereo.left_carrier)?;
                stereo.right_carrier = carrier(stereo.right, stereo.right_carrier)?;
                stereo.left = atom(stereo.left)?;
                stereo.right = atom(stereo.right)?;
            }
        }
        Some(StereoElement::new(kind))
    }
}

impl Molecule<'_> {
    /// The atoms, bonds, and stereo of this molecule as a topology of its
    /// own, in time proportional to the molecule: atom `i` is
    /// `self.atoms()[i]` and stereo element `k` is `self.stereo_ids()[k]`.
    /// Unlike [`Self::to_topology`], it carries no hierarchy or properties.
    pub fn chemistry(self) -> Topology {
        let topology = self.topology();
        let atoms = self.atom_indices();
        let bonds = self.bond_indices();
        let atom = |source: AtomIndex| self.local_index(source).map(AtomIndex::from_index);
        let bond = |source: BondIndex| bonds.binary_search(&source).ok().map(BondIndex::from_index);
        let mut editor = TopologyEditor::unsettled();
        for &source in atoms {
            let value = topology.atom(source).expect("a live atom").clone();
            editor
                .add_atom(value)
                .expect("room for the molecule's atoms");
        }
        for &source in bonds {
            let value = topology.bond(source).expect("a live bond");
            let (a, b) = (atom(value.a()), atom(value.b()));
            editor
                .add_bond_unpruned(
                    a.expect("a molecule atom"),
                    b.expect("a molecule atom"),
                    value.order,
                )
                .expect("room for the molecule's bonds");
        }
        let mut groups = BTreeMap::<_, Vec<_>>::new();
        for &source in self.stereo_ids() {
            let element = topology.stereo_element(source).expect("a live element");
            let copied = topology
                .remap_stereo(element, atom, bond, |_, _| false)
                .expect("a whole molecule holds its stereo");
            let id = editor
                .copy_stereo_element(copied)
                .expect("room for the molecule's stereo");
            if let Some(group) = element.group {
                groups.entry(group).or_default().push(id);
            }
        }
        for (group, members) in groups {
            let kind = topology.stereo_group(group).expect("a live group").kind;
            editor
                .add_stereo_group(StereoGroup { kind, members })
                .expect("room for the molecule's groups");
        }
        editor.publish_validated().0
    }
}
