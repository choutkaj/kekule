//! Charge separation of nitrogen and phosphorus drawn with five bonds.
//!
//! Follows `nitrogensCleanup` and `phosphorusCleanup` of RDKit 2026.03.3
//! `MolOps.cpp`; see LICENSE-RDKit.
use crate::molecule::valence_model::explicit_valence_in;
use crate::molecule::BondOrder;
use crate::topology::graph::Graph;
use crate::topology::AtomIndex;
use crate::topology::BondIndex;
use crate::topology::TopologyEditor;

/// Whether [`TopologyEditor::normalize_pnictogens`] separates the N≡N of a
/// nitrogen whose N=O it has just separated. `O=N#N` is the smallest
/// molecule where it matters.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum RepeatedSeparation {
    /// Separate each nitrogen once: `O=N#N` becomes `[O-][N+]#N`, nitrous
    /// oxide.
    Skip,
    /// Separate it again, as RDKit does: `O=N#N` becomes `[O-][N+]=[N-]`,
    /// which has a net charge the input did not have.
    LikeRdkit,
}

impl TopologyEditor {
    /// Rewrites neutral nitrogen and phosphorus drawn with five bonds as
    /// charge-separated forms, by the rules of RDKit's sanitization.
    /// Publication accepts either form, so only a consumer that needs this
    /// one calls it.
    ///
    /// - On a neutral nitrogen of valence five, the first N=O to a neutral
    ///   oxygen becomes `[N+][O-]`. The first N≡N to a neutral nitrogen then
    ///   becomes `[N+]=[N-]`; `repeated` decides for a nitrogen whose N=O was
    ///   separated.
    /// - A neutral phosphorus of valence five with three neighbors, a P=O to a
    ///   neutral oxygen and a double bond to a carbon or nitrogen that is not
    ///   terminal becomes `[P+][O-]`.
    ///
    /// Valence counts bond orders and fixed hydrogens; zero-order and dative
    /// bonds count nothing. Returns the rewritten nitrogens, then the
    /// rewritten phosphorus atoms, each in ID order. A rewrite clears
    /// perception, like any chemistry edit.
    ///
    /// ```
    /// use kekule::topology::RepeatedSeparation;
    /// use kekule::smiles;
    ///
    /// let mut editor = smiles::read("CN(=O)=O", &Default::default())?.topology.into_editor();
    /// let nitrogens = editor.normalize_pnictogens(RepeatedSeparation::Skip);
    /// let (nitromethane, _) = editor.finish()?;
    /// assert_eq!(nitrogens.len(), 1);
    /// let charges: Vec<_> = nitromethane.atoms().map(|(_, atom)| atom.formal_charge()).collect();
    /// assert_eq!(charges, [0, 1, -1, 0]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn normalize_pnictogens(&mut self, repeated: RepeatedSeparation) -> Vec<AtomIndex> {
        // RDKit lists the nitrogens before it changes any.
        let nitrogens = pentavalent(&self.graph, "N");
        let mut separated = vec![false; nitrogens.len()];
        for (element, from, to) in [
            ("O", BondOrder::Double, BondOrder::Single),
            ("N", BondOrder::Triple, BondOrder::Double),
        ] {
            for (&nitrogen, separated) in nitrogens.iter().zip(&mut separated) {
                if *separated && repeated == RepeatedSeparation::Skip {
                    continue;
                }
                let partner = neutral_partners(&self.graph, nitrogen, element, from).next();
                if let Some(partner) = partner {
                    self.separate_charges(nitrogen, partner, to);
                    *separated = true;
                }
            }
        }
        let mut rewritten: Vec<_> = nitrogens
            .into_iter()
            .zip(separated)
            .filter_map(|(nitrogen, separated)| separated.then_some(nitrogen))
            .collect();

        for phosphorus in pentavalent(&self.graph, "P") {
            let graph = &self.graph;
            let bonds: Vec<_> = graph
                .incident_bonds(phosphorus)
                .into_iter()
                .flatten()
                .collect();
            let doubly_bonded_carbon_or_nitrogen = bonds.iter().any(|(_, bond)| {
                let neighbor = bond
                    .other_atom(phosphorus)
                    .expect("the bond joins the atom");
                bond.order == BondOrder::Double
                    && graph
                        .atom(neighbor)
                        .is_some_and(|atom| matches!(atom.element.symbol(), "C" | "N"))
                    && graph
                        .incident_bonds(neighbor)
                        .is_some_and(|bonds| bonds.len() >= 2)
            });
            if bonds.len() != 3 || !doubly_bonded_carbon_or_nitrogen {
                continue;
            }
            let oxygen = neutral_partners(graph, phosphorus, "O", BondOrder::Double).last();
            if let Some(oxygen) = oxygen {
                self.separate_charges(phosphorus, oxygen, BondOrder::Single);
                rewritten.push(phosphorus);
            }
        }
        rewritten
    }

    /// Makes `cation` +1 and the partner -1, with `order` between them.
    fn separate_charges(
        &mut self,
        cation: AtomIndex,
        (bond, anion): (BondIndex, AtomIndex),
        order: BondOrder,
    ) {
        for (atom, charge) in [(cation, 1), (anion, -1)] {
            self.atom_mut(atom)
                .expect("live atom")
                .set_formal_charge(charge);
        }
        self.set_order_unsettled(bond, order).expect("live bond");
    }
}

/// The neutral atoms of the element whose represented valence is five.
fn pentavalent(graph: &Graph, symbol: &str) -> Vec<AtomIndex> {
    graph
        .atoms()
        .filter(|&(id, atom)| {
            atom.element.symbol() == symbol
                && atom.formal_charge == 0
                && explicit_valence_in(graph, id) + usize::from(atom.hydrogens.represented_count())
                    == 5
        })
        .map(|(id, _)| id)
        .collect()
}

/// The neutral neighbors of `atom` of one element that a bond of `order`
/// joins to it, in bond order, each with that bond.
fn neutral_partners<'a>(
    graph: &'a Graph,
    atom: AtomIndex,
    symbol: &'a str,
    order: BondOrder,
) -> impl Iterator<Item = (BondIndex, AtomIndex)> + 'a {
    graph
        .incident_bonds(atom)
        .into_iter()
        .flatten()
        .filter_map(move |(id, bond)| {
            let neighbor = bond.other_atom(atom).expect("the bond joins the atom");
            let value = graph.atom(neighbor)?;
            (bond.order == order && value.element.symbol() == symbol && value.formal_charge == 0)
                .then_some((id, neighbor))
        })
}
