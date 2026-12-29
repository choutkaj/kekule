//! Publication of a draft as a [`Molecule`], and the canonical oxohalogen
//! representation it requires.
use crate::draft::{Draft, DraftError};
use crate::molecule::valence_model::explicit_valence;
use crate::molecule::*;

impl MoleculeEditor {
    /// Publishes represented chemistry with dense IDs, after
    /// [`Self::prune_ineligible_stereo`].
    ///
    /// Live atoms, bonds, stereo elements, and stereo groups are renumbered
    /// `0..n` in their draft order, so deleted draft slots never survive
    /// publication. Use [`Self::finish_with_correspondence`] to translate draft
    /// IDs. Unchanged chemistry retains its installed perception; graph edits
    /// invalidate affected perception when they occur. Install reconstructed
    /// perception on the resulting [`Molecule::install_perception`].
    ///
    /// ```compile_fail
    /// use kekule::{molecule::MoleculeEditor, perception::Perception};
    /// let mut editor = MoleculeEditor::new();
    /// editor.install_perception(Perception::default()).unwrap();
    /// ```
    pub fn finish(self) -> Result<Molecule, MoleculePublicationError> {
        self.publish().map(|(molecule, _)| molecule)
    }

    /// Publishes like [`Self::finish`] and maps every surviving draft ID to its
    /// published ID. Without deletions the correspondence is the identity.
    ///
    /// ```
    /// use kekule::molecule::{Atom, AtomIndex, BondOrder, Element, MoleculeEditor};
    ///
    /// let carbon = || Atom::new(Element::from_symbol("C").unwrap());
    /// let mut editor = MoleculeEditor::new();
    /// let first = editor.add_atom(carbon())?;
    /// let removed = editor.add_atom(carbon())?;
    /// let last = editor.add_atom(carbon())?;
    /// editor.add_bond(first, last, BondOrder::Single)?;
    /// editor.delete_atom(removed)?;
    /// let (molecule, ids) = editor.finish_with_correspondence()?;
    ///
    /// assert_eq!(ids.atom(last), Some(AtomIndex::new(1)));
    /// assert_eq!(ids.atom(removed), None);
    /// assert_eq!(molecule.atom_ids().collect::<Vec<_>>(), [AtomIndex::new(0), AtomIndex::new(1)]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn finish_with_correspondence(
        self,
    ) -> Result<(Molecule, MoleculeCorrespondence), MoleculePublicationError> {
        self.publish().map(|(molecule, compaction)| {
            (
                molecule,
                MoleculeCorrespondence::from_compaction(&compaction),
            )
        })
    }

    /// The error [`Self::finish`] would return, leaving the draft unchanged:
    /// the draft is checked as [`Self::prune_ineligible_stereo`] would leave
    /// it.
    pub fn validate(&self) -> Result<(), MoleculePublicationError> {
        self.check()
    }

    /// Publishes after [`Self::prune_ineligible_stereo`], or returns the
    /// editor, so pruned, for repair through [`DraftError::into_draft`].
    pub fn try_finish(self) -> Result<Molecule, DraftError<Self, MoleculePublicationError>> {
        self.attempt()
    }
}

// Validation is cheaper than publication, so recovery checks the draft
// instead of publishing a copy.
impl Draft for MoleculeEditor {
    type Published = Molecule;
    type Error = MoleculePublicationError;

    fn into_published(self) -> Result<Molecule, MoleculePublicationError> {
        self.finish()
    }

    fn check(&self) -> Result<(), MoleculePublicationError> {
        if self.stereo_check_changes() {
            let mut pruned = self.clone();
            pruned.prune_ineligible_stereo();
            return pruned.check();
        }
        if self.graph().atom_count() == 0 {
            return Err(MoleculePublicationError::EmptyGraph);
        }
        self.debug_assert_storage();
        if !self.graph().is_connected() {
            let components = self.graph().connected_components().len();
            return Err(MoleculePublicationError::Disconnected { components });
        }
        if let Some(issue) = stereo_violations(self.graph()).into_iter().next() {
            return Err(MoleculePublicationError::InvalidStereo(issue));
        }
        if let Some(atom) = unnormalized_oxohalogens(self.graph()).first() {
            return Err(MoleculePublicationError::UnnormalizedOxohalogen { atom: *atom });
        }
        Ok(())
    }

    fn attempt(mut self) -> Result<Molecule, DraftError<Self, MoleculePublicationError>> {
        self.prune_ineligible_stereo();
        match self.check() {
            Ok(()) => Ok(self.publish_validated().0),
            Err(error) => Err(DraftError::new(error, self)),
        }
    }
}

impl MoleculeEditor {
    /// Applies Kekule's canonical oxohalogen representation (the RDKit halogen
    /// cleanup): each neutral Cl, Br, or I with only oxygen neighbors and
    /// explicit valence 3, 5, or 7 becomes `[X+n]` with its `n` oxo double
    /// bonds rewritten as single bonds to `[O-]`. Returns the rewritten
    /// halogens; a rewrite clears perception and owner annotations, like any
    /// chemistry edit. Publication rejects unnormalized oxohalogens instead of
    /// rewriting them silently.
    ///
    /// ```
    /// use kekule::molecule::{Atom, BondOrder, Element, MoleculeEditor, MoleculePublicationError};
    /// let mut editor = MoleculeEditor::new();
    /// let chlorine = editor.add_atom(Atom::new(Element::from_symbol("Cl").unwrap()))?;
    /// for order in [BondOrder::Single, BondOrder::Double, BondOrder::Double, BondOrder::Double] {
    ///     let oxygen = editor.add_atom(Atom::new(Element::from_symbol("O").unwrap()))?;
    ///     editor.add_bond(chlorine, oxygen, order)?;
    /// }
    /// assert!(matches!(
    ///     editor.validate(),
    ///     Err(MoleculePublicationError::UnnormalizedOxohalogen { .. })
    /// ));
    /// assert_eq!(editor.normalize_oxohalogens(), [chlorine]);
    /// let perchlorate = editor.finish()?;
    /// assert_eq!(perchlorate.atom(chlorine).map(|atom| atom.formal_charge()), Some(3));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn normalize_oxohalogens(&mut self) -> Vec<AtomIndex> {
        let halogens = unnormalized_oxohalogens(self.graph());
        for &atom_id in &halogens {
            let oxo_bonds = oxo_bonds_to_oxygen(self.graph(), atom_id);
            // Explicit valence is at most seven, hence at most three oxo bonds.
            // Out-of-model graphs are left for valence validation.
            let formal_charge = i8::try_from(oxo_bonds.len()).expect("at most three oxo bonds");
            self.graph_mut()
                .atom_mut(atom_id)
                .expect("live halogen")
                .formal_charge = formal_charge;
            for (oxygen_id, bond_id) in oxo_bonds {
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
        }
        halogens
    }

    fn publish(mut self) -> Result<(Molecule, SlotCompaction), MoleculePublicationError> {
        self.prune_ineligible_stereo();
        self.validate()?;
        Ok(self.publish_validated())
    }

    /// Canonicalizes stored stereo, which drops perception computed before
    /// it changed, and renumbers densely.
    fn publish_validated(mut self) -> (Molecule, SlotCompaction) {
        if self.canonicalize_stored_stereo_elements() {
            self.clear_perception();
        }
        self.into_dense()
    }
}

/// Rewrites every in-model neutral oxohalogen and canonicalizes stored stereo.
/// Format interpreters apply this to imported chemistry before publication.
pub(crate) fn canonicalize_represented_chemistry(editor: &mut MoleculeEditor) {
    editor.normalize_oxohalogens();
    editor.canonicalize_stored_stereo_elements();
}

/// Neutral in-model oxohalogens that still carry oxo double bonds.
fn unnormalized_oxohalogens<L: SlotLiveness>(graph: &Graph<L>) -> Vec<AtomIndex> {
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

fn is_rdkit_oxohalogen<L: SlotLiveness>(graph: &Graph<L>, atom_id: AtomIndex, atom: &Atom) -> bool {
    // RDKit 2026.03.3 halogenCleanup: oxygen-only neighbors and represented
    // explicit valence 3, 5 or 7. Bridging ester oxygen is allowed. This reads
    // represented bond/H contributions, never installed perception.
    let explicit =
        explicit_valence(graph, atom_id) + usize::from(atom.hydrogens.represented_count());
    if !matches!(explicit, 3 | 5 | 7) {
        return false;
    }
    graph
        .incident_bonds(atom_id)
        .into_iter()
        .flatten()
        .all(|(_, bond)| {
            graph
                .atom(bond.other_atom(atom_id))
                .is_some_and(|neighbor| neighbor.element.symbol() == "O")
        })
}

fn oxo_bonds_to_oxygen<L: SlotLiveness>(
    graph: &Graph<L>,
    atom_id: AtomIndex,
) -> Vec<(AtomIndex, BondIndex)> {
    graph
        .incident_bonds(atom_id)
        .into_iter()
        .flatten()
        .filter_map(|(bond_id, bond)| {
            if bond.order != BondOrder::Double {
                return None;
            }
            let oxygen_id = bond.other_atom(atom_id);
            let oxygen = graph.atom(oxygen_id)?;
            (oxygen.element.symbol() == "O").then_some((oxygen_id, bond_id))
        })
        .collect()
}
