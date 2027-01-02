//! The represented-chemistry reads that [`Topology`](super::Topology) and
//! [`TopologyEditor`](super::TopologyEditor) both answer from their graph.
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
            pub fn atom(&self, id: $crate::topology::AtomIndex) -> Option<&$crate::molecule::Atom> {
                self.graph.atom(id)
            }

            /// Atoms with their indices, in ascending index order.
            pub fn atoms(
                &self,
            ) -> impl ExactSizeIterator<Item = ($crate::topology::AtomIndex, &$crate::molecule::Atom)>
                   + DoubleEndedIterator
                   + '_ {
                self.graph.atoms()
            }

            /// Atom indices in ascending order.
            pub fn atom_indices(
                &self,
            ) -> impl ExactSizeIterator<Item = $crate::topology::AtomIndex> + DoubleEndedIterator + '_
            {
                self.graph.atom_indices()
            }

            /// One bond, or `None` when `id` names no bond.
            pub fn bond(&self, id: $crate::topology::BondIndex) -> Option<&$crate::molecule::Bond> {
                self.graph.bond(id)
            }

            /// Bonds with their indices, in ascending index order.
            pub fn bonds(
                &self,
            ) -> impl ExactSizeIterator<Item = ($crate::topology::BondIndex, &$crate::molecule::Bond)>
                   + DoubleEndedIterator
                   + '_ {
                self.graph.bonds()
            }

            /// Bond indices in ascending order.
            pub fn bond_indices(
                &self,
            ) -> impl ExactSizeIterator<Item = $crate::topology::BondIndex> + DoubleEndedIterator + '_
            {
                self.graph.bond_indices()
            }

            /// Neighbors of one atom in adjacency order, or `None` when `id`
            /// names no atom.
            pub fn neighbors(
                &self,
                id: $crate::topology::AtomIndex,
            ) -> Option<impl ExactSizeIterator<Item = $crate::topology::AtomIndex> + '_> {
                self.graph.neighbors(id)
            }

            /// Bonds incident to one atom in adjacency order, or `None` when
            /// `id` names no atom.
            pub fn incident_bonds(
                &self,
                id: $crate::topology::AtomIndex,
            ) -> Option<
                impl ExactSizeIterator<Item = ($crate::topology::BondIndex, &$crate::molecule::Bond)>
                    + '_,
            > {
                self.graph.incident_bonds(id)
            }

            /// The bond joining two atoms, or `None` when they are not bonded
            /// or either names no atom.
            pub fn bond_between(
                &self,
                a: $crate::topology::AtomIndex,
                b: $crate::topology::AtomIndex,
            ) -> Option<$crate::topology::BondIndex> {
                self.graph.bond_between(a, b)
            }

            /// One represented stereo element, or `None` when `id` names no
            /// element.
            pub fn stereo_element(
                &self,
                id: $crate::stereo::StereoElementId,
            ) -> Option<&$crate::stereo::StereoElement> {
                self.graph.stereo_element(id)
            }

            /// Represented stereo elements with their indices, in ascending
            /// index order.
            pub fn stereo_elements(
                &self,
            ) -> impl ExactSizeIterator<
                Item = ($crate::stereo::StereoElementId, &$crate::stereo::StereoElement),
            > + DoubleEndedIterator
                   + '_ {
                self.graph.stereo_elements()
            }

            /// Represented stereo element IDs in ascending order.
            pub fn stereo_element_ids(
                &self,
            ) -> impl ExactSizeIterator<Item = $crate::stereo::StereoElementId>
                   + DoubleEndedIterator
                   + '_ {
                self.graph.stereo_element_ids()
            }

            /// One enhanced stereo group, or `None` when `id` names no group.
            pub fn stereo_group(
                &self,
                id: $crate::stereo::StereoGroupId,
            ) -> Option<&$crate::stereo::StereoGroup> {
                self.graph.stereo_group(id)
            }

            /// Enhanced stereo groups with their indices, in ascending index
            /// order.
            pub fn stereo_groups(
                &self,
            ) -> impl ExactSizeIterator<
                Item = ($crate::stereo::StereoGroupId, &$crate::stereo::StereoGroup),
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
            /// ```
            /// use kekule::smiles;
            /// use kekule::stereo::CumulatedChainCenter;
            ///
            /// // Penta-2,3-diene, an allene.
            /// let molecule = smiles::read("CC=C=CC")?;
            /// let atoms: Vec<_> = molecule.atom_indices().collect();
            /// let bond = molecule.bond_between(atoms[1], atoms[2]).unwrap();
            ///
            /// let chain = molecule.cumulated_chain(bond).unwrap();
            /// assert_eq!(chain.atoms(), &atoms[1..4]);
            /// assert_eq!(chain.center(), CumulatedChainCenter::Atom(atoms[2]));
            /// # Ok::<(), Box<dyn std::error::Error>>(())
            /// ```
            pub fn cumulated_chain(
                &self,
                bond: $crate::topology::BondIndex,
            ) -> Option<$crate::stereo::CumulatedChain> {
                self.graph.cumulated_chain(bond)
            }

            /// Whether `atom` lies inside a cumulated chain: it has exactly
            /// two bonds, both double.
            pub fn is_cumulated_interior(&self, atom: $crate::topology::AtomIndex) -> bool {
                self.graph.is_cumulated_interior(atom)
            }

            /// The ends of the cumulated chain whose middle atom is `center`,
            /// each with its chain neighbor, in chain order: `Some` when the
            /// chain has an even number of double bonds, as an allene does.
            pub fn allene_chain_ends(
                &self,
                center: $crate::topology::AtomIndex,
            ) -> Option<[($crate::topology::AtomIndex, $crate::topology::AtomIndex); 2]> {
                self.graph.allene_chain_ends(center)
            }

            /// The ends of the cumulated chain whose middle bond is `bond`,
            /// each with its chain neighbor, in chain order: `Some` when the
            /// chain has an odd number, at least three, of double bonds, as a
            /// butatriene does.
            pub fn odd_cumulene_ends(
                &self,
                bond: $crate::topology::BondIndex,
            ) -> Option<[($crate::topology::AtomIndex, $crate::topology::AtomIndex); 2]> {
                self.graph.odd_cumulene_ends(bond)
            }

            /// The ends of the chain of the allene assertion `stereo`, `left`
            /// then `right`, each with its chain neighbor; `None` when they
            /// are not the ends of the cumulated chain centered at its center.
            pub fn allene_stereo_ends(
                &self,
                stereo: &$crate::stereo::AlleneStereo,
            ) -> Option<[($crate::topology::AtomIndex, $crate::topology::AtomIndex); 2]> {
                self.graph.allene_stereo_ends(stereo)
            }

            /// Puts `element` in the canonical form this topology stores:
            /// carriers in canonical order, the orientation following, as
            /// an editor stores an added element.
            pub fn canonicalize_stereo_element(&self, element: &mut $crate::stereo::StereoElement) {
                self.graph.canonicalize_stereo_element(element);
            }

            #[allow(dead_code, reason = "each owner uses a different subset")]
            #[doc(hidden)]
            pub fn require_atom(
                &self,
                id: $crate::topology::AtomIndex,
            ) -> Result<&$crate::molecule::Atom, $crate::diagnostics::EditError> {
                self.graph.require_atom(id)
            }

            #[allow(dead_code, reason = "each owner uses a different subset")]
            #[doc(hidden)]
            pub fn require_bond(
                &self,
                id: $crate::topology::BondIndex,
            ) -> Result<&$crate::molecule::Bond, $crate::diagnostics::EditError> {
                self.graph.require_bond(id)
            }

            #[allow(dead_code, reason = "each owner uses a different subset")]
            #[doc(hidden)]
            pub fn require_neighbors(
                &self,
                id: $crate::topology::AtomIndex,
            ) -> Result<
                impl ExactSizeIterator<Item = $crate::topology::AtomIndex> + '_,
                $crate::diagnostics::EditError,
            > {
                self.graph.require_neighbors(id)
            }

            #[allow(dead_code, reason = "each owner uses a different subset")]
            #[doc(hidden)]
            pub fn require_incident_bonds(
                &self,
                id: $crate::topology::AtomIndex,
            ) -> Result<
                impl ExactSizeIterator<Item = ($crate::topology::BondIndex, &$crate::molecule::Bond)>
                    + '_,
                $crate::diagnostics::EditError,
            > {
                self.graph.require_incident_bonds(id)
            }

            #[allow(dead_code, reason = "each owner uses a different subset")]
            #[doc(hidden)]
            pub fn require_bond_between(
                &self,
                a: $crate::topology::AtomIndex,
                b: $crate::topology::AtomIndex,
            ) -> Result<Option<$crate::topology::BondIndex>, $crate::diagnostics::EditError> {
                self.graph.require_bond_between(a, b)
            }

            #[allow(dead_code, reason = "each owner uses a different subset")]
            pub(crate) fn require_stereo_element(
                &self,
                id: $crate::stereo::StereoElementId,
            ) -> Result<&$crate::stereo::StereoElement, $crate::diagnostics::EditError> {
                self.graph.require_stereo_element(id)
            }
        }
    };
}

pub(crate) use graph_reads;
