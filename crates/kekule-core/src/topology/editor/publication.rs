//! Publication of a draft as a [`Topology`], and the canonical oxohalogen
//! representation it requires.
use crate::diagnostics::EditError;
use crate::draft::{Draft, DraftError};
use crate::molecule::valence_model::explicit_valence_in;
use crate::molecule::{Atom, BondOrder};

use super::super::graph::Graph;
use super::{AtomIndex, BondIndex, EditMap, Topology, TopologyEditor};

impl TopologyEditor {
    /// Validates the draft and publishes it with dense indices, after
    /// completing a pending stereo recheck
    /// ([`Self::complete_stereo_recheck`]), with the [`EditMap`] from draft
    /// indices to published ones; on failure, returns the draft as it was
    /// with the error, for repair through [`DraftError::into_draft`].
    ///
    /// Live atoms, bonds, chains, and residues keep their draft order;
    /// residues are numbered in chain order. A draft whose atoms, bonds,
    /// stereo, and hierarchy did not change keeps its source's layout and
    /// perception; one whose chemistry changed has none.
    ///
    /// ```
    /// use kekule::molecule::{Atom, BondOrder, Element};
    /// use kekule::topology::{AtomIndex, TopologyEditor};
    ///
    /// let mut editor = TopologyEditor::new();
    /// let first = editor.add_atom(Atom::new(Element::C))?;
    /// let removed = editor.add_atom(Atom::new(Element::C))?;
    /// let last = editor.add_atom(Atom::new(Element::C))?;
    /// editor.add_bond(first, last, BondOrder::Single)?;
    /// editor.remove_atom(removed)?;
    /// let (topology, map) = editor.finish()?;
    ///
    /// assert_eq!(map.atom(last), Some(AtomIndex::new(1)));
    /// assert_eq!(map.atom(removed), None);
    /// assert_eq!(topology.atom_count(), 2);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::HydrogenDeficit`](crate::diagnostics::EditErrorKind::HydrogenDeficit)
    /// while an atom owes hydrogens,
    /// [`EditErrorKind::InvalidStereo`](crate::diagnostics::EditErrorKind::InvalidStereo)
    /// for inconsistent stereo, and
    /// [`EditErrorKind::UnnormalizedOxohalogen`](crate::diagnostics::EditErrorKind::UnnormalizedOxohalogen).
    pub fn finish(self) -> Result<(Topology, EditMap), DraftError<Self, EditError>> {
        self.attempt()
    }

    /// The error [`Self::finish`] would return, leaving the draft unchanged:
    /// the draft is checked as completing a pending stereo recheck
    /// ([`Self::complete_stereo_recheck`]) would leave it.
    ///
    /// # Errors
    ///
    /// As [`Self::finish`].
    pub fn validate(&self) -> Result<(), EditError> {
        self.check()
    }

    /// [`Self::finish`] for internal callers, which drop the draft on
    /// failure.
    pub(crate) fn publish(mut self) -> Result<(Topology, EditMap), EditError> {
        self.complete_structural_recheck();
        self.check()?;
        Ok(self.publish_validated())
    }

    /// Applies Kekule's canonical oxohalogen representation (the RDKit halogen
    /// cleanup): each neutral Cl, Br, or I with only oxygen neighbors and
    /// explicit valence 3, 5, or 7 becomes `[X+n]` with its `n` oxo double
    /// bonds rewritten as single bonds to `[O-]`. Returns the rewritten
    /// halogens; a rewrite clears perception, like any chemistry edit.
    /// Publication rejects unnormalized oxohalogens instead of rewriting them
    /// silently.
    ///
    /// ```
    /// use kekule::diagnostics::{EditError, EditErrorKind};
    /// use kekule::molecule::{Atom, BondOrder, Element};
    /// use kekule::topology::TopologyEditor;
    /// let mut editor = TopologyEditor::new();
    /// let chlorine = editor.add_atom(Atom::new(Element::from_symbol("Cl").unwrap()))?;
    /// for order in [BondOrder::Single, BondOrder::Double, BondOrder::Double, BondOrder::Double] {
    ///     let oxygen = editor.add_atom(Atom::new(Element::from_symbol("O").unwrap()))?;
    ///     editor.add_bond(chlorine, oxygen, order)?;
    /// }
    /// assert!(matches!(
    ///     editor.validate().as_ref().map_err(EditError::kind),
    ///     Err(EditErrorKind::UnnormalizedOxohalogen { .. })
    /// ));
    /// assert_eq!(editor.normalize_oxohalogens(), [chlorine]);
    /// let (perchlorate, _) = editor.finish()?;
    /// assert_eq!(perchlorate.atom(chlorine).map(|atom| atom.formal_charge()), Some(3));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// `kekule::standardization::oxohalogen_rewrites` gives the same rewrite of
    /// a topology without applying it.
    pub fn normalize_oxohalogens(&mut self) -> Vec<AtomIndex> {
        let rewrites = oxohalogen_rewrites(&self.graph);
        let mut halogens = Vec::with_capacity(rewrites.len());
        for (halogen, oxygens) in rewrites {
            // Explicit valence is at most seven, hence at most three oxo
            // bonds. Out-of-model graphs are left for valence validation.
            let formal_charge = i8::try_from(oxygens.len()).expect("at most three oxo bonds");
            self.graph_mut()
                .atom_mut(halogen)
                .expect("live halogen")
                .formal_charge = formal_charge;
            for (oxygen_id, bond_id) in oxygens {
                self.graph_mut()
                    .atom_mut(oxygen_id)
                    .expect("live oxygen")
                    .formal_charge = -1;
                self.graph_mut()
                    .bond_mut(bond_id)
                    .expect("live oxo bond")
                    .order = BondOrder::Single;
                self.prune_stereo_for_bond(bond_id);
            }
            halogens.push(halogen);
        }
        halogens
    }

    /// Publishes a draft that passed the checks, or whose chemistry was
    /// copied whole from a topology: canonicalizes stored stereo, which drops
    /// perception computed before it changed, and renumbers densely.
    pub(crate) fn publish_validated(mut self) -> (Topology, EditMap) {
        if self.canonicalize_stored_stereo_elements() {
            self.stereo_changed();
        }
        self.into_dense()
    }
}

// Validation is cheaper than publication, so recovery checks the draft
// instead of publishing a copy.
impl Draft for TopologyEditor {
    type Published = (Topology, EditMap);
    type Error = EditError;

    fn into_published(self) -> Result<(Topology, EditMap), EditError> {
        self.publish()
    }

    fn check(&self) -> Result<(), EditError> {
        if self.structural_recheck_changes() {
            let mut pruned = self.clone();
            pruned.complete_structural_recheck();
            return pruned.check();
        }
        self.debug_assert_storage();
        self.check_hydrogen_deficits()?;
        if let Some(issue) = self.stereo_violations().into_iter().next() {
            return Err(EditError::invalid_stereo(issue));
        }
        if let Some(atom) = unnormalized_oxohalogens(&self.graph).first() {
            return Err(EditError::unnormalized_oxohalogen(*atom));
        }
        Ok(())
    }

    fn attempt(self) -> Result<(Topology, EditMap), DraftError<Self, EditError>> {
        // Pruning changes the draft, so a failed attempt prunes a copy and
        // returns the draft as it was, its pending recheck included.
        if self.has_pending_stereo_recheck() {
            let mut pruned = self.clone();
            pruned.complete_structural_recheck();
            return match pruned.check() {
                Ok(()) => Ok(pruned.publish_validated()),
                Err(error) => Err(DraftError::new(error, self)),
            };
        }
        match self.check() {
            Ok(()) => Ok(self.publish_validated()),
            Err(error) => Err(DraftError::new(error, self)),
        }
    }
}

/// Each neutral in-model oxohalogen, in atom order, with its oxo oxygens and
/// their bonds in the order of the halogen's bonds: the rewrite of
/// [`TopologyEditor::normalize_oxohalogens`]. Each neutral in-model oxohalogen
/// of `topology` with its oxo oxygens and their bonds: the kernel of
/// [`oxohalogen_rewrites`](kekule_chem::standardization::oxohalogen_rewrites).
#[doc(hidden)]
pub fn oxohalogen_oxo_bonds(topology: &Topology) -> Vec<(AtomIndex, Vec<(AtomIndex, BondIndex)>)> {
    oxohalogen_rewrites(topology.graph())
}

/// [`oxohalogen_oxo_bonds`] of a graph.
pub(crate) fn oxohalogen_rewrites(graph: &Graph) -> Vec<(AtomIndex, Vec<(AtomIndex, BondIndex)>)> {
    unnormalized_oxohalogens(graph)
        .into_iter()
        .map(|halogen| (halogen, oxo_bonds_to_oxygen(graph, halogen)))
        .collect()
}

/// Neutral in-model oxohalogens that still carry oxo double bonds.
fn unnormalized_oxohalogens(graph: &Graph) -> Vec<AtomIndex> {
    graph
        .atoms()
        .filter_map(|(atom_id, atom)| {
            (atom.formal_charge == 0
                && matches!(atom.element.symbol(), "Cl" | "Br" | "I")
                && is_rdkit_oxohalogen(graph, atom_id, atom)
                && !oxo_bonds_to_oxygen(graph, atom_id).is_empty())
            .then_some(atom_id)
        })
        .collect()
}

fn is_rdkit_oxohalogen(graph: &Graph, atom_id: AtomIndex, atom: &Atom) -> bool {
    // RDKit 2026.03.3 halogenCleanup: oxygen-only neighbors and represented
    // explicit valence 3, 5 or 7. Bridging ester oxygen is allowed. This reads
    // represented bond/H contributions, never a perception.
    let explicit =
        explicit_valence_in(graph, atom_id) + usize::from(atom.hydrogens.represented_count());
    if !matches!(explicit, 3 | 5 | 7) {
        return false;
    }
    graph
        .incident_bonds(atom_id)
        .into_iter()
        .flatten()
        .all(|(_, bond)| {
            graph
                .atom(bond.other_atom(atom_id).expect("the bond joins the atom"))
                .is_some_and(|neighbor| neighbor.element.symbol() == "O")
        })
}

fn oxo_bonds_to_oxygen(graph: &Graph, atom_id: AtomIndex) -> Vec<(AtomIndex, BondIndex)> {
    graph
        .incident_bonds(atom_id)
        .into_iter()
        .flatten()
        .filter_map(|(bond_id, bond)| {
            if bond.order != BondOrder::Double {
                return None;
            }
            let oxygen_id = bond.other_atom(atom_id).expect("the bond joins the atom");
            let oxygen = graph.atom(oxygen_id)?;
            (oxygen.element.symbol() == "O").then_some((oxygen_id, bond_id))
        })
        .collect()
}
