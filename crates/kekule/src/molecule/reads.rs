//! The represented-chemistry reads that [`Molecule`](super::Molecule) and
//! [`MoleculeEditor`](super::MoleculeEditor) both answer from their graph.
//!
//! Both owners keep their graph private, so each gets the same inherent read
//! methods from [`graph_reads!`].

/// Implements the graph reads on an owner whose `graph` field holds its
/// graph, plus the crate's checked lookups and slot counts.
macro_rules! graph_reads {
    ($owner:ty) => {
        impl $owner {
            /// Number of atoms.
            pub fn atom_count(&self) -> usize {
                self.graph.atom_count()
            }

            /// Number of bonds.
            pub fn bond_count(&self) -> usize {
                self.graph.bond_count()
            }

            /// The sum of the asserted formal charges; it needs no perception.
            pub fn formal_charge(&self) -> i64 {
                self.graph.formal_charge()
            }

            /// One atom, or `None` when `id` names no atom.
            pub fn atom(&self, id: $crate::molecule::AtomId) -> Option<&$crate::molecule::Atom> {
                self.graph.atom(id)
            }

            /// Atoms with their IDs, in ascending ID order.
            pub fn atoms(
                &self,
            ) -> impl ExactSizeIterator<Item = ($crate::molecule::AtomId, &$crate::molecule::Atom)>
                   + DoubleEndedIterator
                   + '_ {
                self.graph.atoms()
            }

            /// Atom IDs in ascending order.
            pub fn atom_ids(
                &self,
            ) -> impl ExactSizeIterator<Item = $crate::molecule::AtomId> + DoubleEndedIterator + '_
            {
                self.graph.atom_ids()
            }

            /// One bond, or `None` when `id` names no bond.
            pub fn bond(&self, id: $crate::molecule::BondId) -> Option<&$crate::molecule::Bond> {
                self.graph.bond(id)
            }

            /// Bonds with their IDs, in ascending ID order.
            pub fn bonds(
                &self,
            ) -> impl ExactSizeIterator<Item = ($crate::molecule::BondId, &$crate::molecule::Bond)>
                   + DoubleEndedIterator
                   + '_ {
                self.graph.bonds()
            }

            /// Bond IDs in ascending order.
            pub fn bond_ids(
                &self,
            ) -> impl ExactSizeIterator<Item = $crate::molecule::BondId> + DoubleEndedIterator + '_
            {
                self.graph.bond_ids()
            }

            /// Neighbours of one atom in adjacency order, or `None` when `id`
            /// names no atom.
            pub fn neighbors(
                &self,
                id: $crate::molecule::AtomId,
            ) -> Option<impl ExactSizeIterator<Item = $crate::molecule::AtomId> + '_> {
                self.graph.neighbors(id)
            }

            /// Bonds incident to one atom in adjacency order, or `None` when
            /// `id` names no atom.
            pub fn incident_bonds(
                &self,
                id: $crate::molecule::AtomId,
            ) -> Option<
                impl ExactSizeIterator<Item = ($crate::molecule::BondId, &$crate::molecule::Bond)>
                    + '_,
            > {
                self.graph.incident_bonds(id)
            }

            /// The bond joining two atoms, or `None` when they are not bonded
            /// or either names no atom.
            pub fn bond_between(
                &self,
                a: $crate::molecule::AtomId,
                b: $crate::molecule::AtomId,
            ) -> Option<$crate::molecule::BondId> {
                self.graph.bond_between(a, b)
            }

            /// One represented stereo element, or `None` when `id` names no
            /// element.
            pub fn stereo_element(
                &self,
                id: $crate::molecule::StereoElementId,
            ) -> Option<&$crate::molecule::StereoElement> {
                self.graph.stereo_element(id)
            }

            /// Represented stereo elements with their IDs, in ascending ID
            /// order.
            pub fn stereo_elements(
                &self,
            ) -> impl ExactSizeIterator<
                Item = ($crate::molecule::StereoElementId, &$crate::molecule::StereoElement),
            > + DoubleEndedIterator
                   + '_ {
                self.graph.stereo_elements()
            }

            /// Represented stereo element IDs in ascending order.
            pub fn stereo_element_ids(
                &self,
            ) -> impl ExactSizeIterator<Item = $crate::molecule::StereoElementId>
                   + DoubleEndedIterator
                   + '_ {
                self.graph.stereo_element_ids()
            }

            /// One enhanced stereo group, or `None` when `id` names no group.
            pub fn stereo_group(
                &self,
                id: $crate::molecule::StereoGroupId,
            ) -> Option<&$crate::molecule::StereoGroup> {
                self.graph.stereo_group(id)
            }

            /// Enhanced stereo groups with their IDs, in ascending ID order.
            pub fn stereo_groups(
                &self,
            ) -> impl ExactSizeIterator<
                Item = ($crate::molecule::StereoGroupId, &$crate::molecule::StereoGroup),
            > + DoubleEndedIterator
                   + '_ {
                self.graph.stereo_groups()
            }

            /// The maximal chain of cumulated double bonds through `bond`, in
            /// the direction from [`Bond::a`]($crate::molecule::Bond::a) to
            /// [`Bond::b`]($crate::molecule::Bond::b). Every bond of a chain
            /// gives the same chain, reversed when it is stored in the other
            /// direction.
            ///
            /// `None` when `bond` is absent or not double, and when the chain
            /// closes into a ring and so has no ends.
            ///
            /// In a topology,
            /// [`InstanceAtomId::new`]($crate::topology::InstanceAtomId::new)
            /// qualifies the chain's atoms with the instance.
            ///
            /// ```
            /// use kekule::smiles;
            /// use kekule::stereo::CumulatedChainCenter;
            ///
            /// // Penta-2,3-diene, an allene.
            /// let molecule = smiles::to_molecules("CC=C=CC")?.remove(0);
            /// let atoms: Vec<_> = molecule.atom_ids().collect();
            /// let bond = molecule.bond_between(atoms[1], atoms[2]).unwrap();
            ///
            /// let chain = molecule.cumulated_chain(bond).unwrap();
            /// assert_eq!(chain.atoms(), &atoms[1..4]);
            /// assert_eq!(chain.center(), CumulatedChainCenter::Atom(atoms[2]));
            /// # Ok::<(), Box<dyn std::error::Error>>(())
            /// ```
            pub fn cumulated_chain(
                &self,
                bond: $crate::molecule::BondId,
            ) -> Option<$crate::molecule::CumulatedChain> {
                self.graph.cumulated_chain(bond)
            }

            /// Atom slots, deleted ones included; per-atom scratch arrays have
            /// this length.
            #[allow(dead_code, reason = "each owner uses a different subset")]
            pub(crate) fn atom_slot_count(&self) -> usize {
                self.graph.atom_slot_count()
            }

            /// Bond slots, deleted ones included.
            #[allow(dead_code, reason = "each owner uses a different subset")]
            pub(crate) fn bond_slot_count(&self) -> usize {
                self.graph.bond_slot_count()
            }

            #[allow(dead_code, reason = "each owner uses a different subset")]
            pub(crate) fn require_atom(
                &self,
                id: $crate::molecule::AtomId,
            ) -> Result<&$crate::molecule::Atom, $crate::molecule::MoleculeError> {
                self.graph.require_atom(id)
            }

            #[allow(dead_code, reason = "each owner uses a different subset")]
            pub(crate) fn require_bond(
                &self,
                id: $crate::molecule::BondId,
            ) -> Result<&$crate::molecule::Bond, $crate::molecule::MoleculeError> {
                self.graph.require_bond(id)
            }

            #[allow(dead_code, reason = "each owner uses a different subset")]
            pub(crate) fn require_neighbors(
                &self,
                id: $crate::molecule::AtomId,
            ) -> Result<
                impl ExactSizeIterator<Item = $crate::molecule::AtomId> + '_,
                $crate::molecule::MoleculeError,
            > {
                self.graph.require_neighbors(id)
            }

            #[allow(dead_code, reason = "each owner uses a different subset")]
            pub(crate) fn require_incident_bonds(
                &self,
                id: $crate::molecule::AtomId,
            ) -> Result<
                impl ExactSizeIterator<Item = ($crate::molecule::BondId, &$crate::molecule::Bond)>
                    + '_,
                $crate::molecule::MoleculeError,
            > {
                self.graph.require_incident_bonds(id)
            }

            #[allow(dead_code, reason = "each owner uses a different subset")]
            pub(crate) fn require_bond_between(
                &self,
                a: $crate::molecule::AtomId,
                b: $crate::molecule::AtomId,
            ) -> Result<Option<$crate::molecule::BondId>, $crate::molecule::MoleculeError> {
                self.graph.require_bond_between(a, b)
            }

            #[allow(dead_code, reason = "each owner uses a different subset")]
            pub(crate) fn require_stereo_element(
                &self,
                id: $crate::molecule::StereoElementId,
            ) -> Result<&$crate::molecule::StereoElement, $crate::molecule::MoleculeError> {
                self.graph.require_stereo_element(id)
            }
        }
    };
}

graph_reads!(super::Molecule);
graph_reads!(super::MoleculeEditor);
