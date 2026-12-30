//! The canonical representation of oxohalogens, which every finished
//! topology holds.
use crate::topology::{AtomIndex, BondIndex, Topology};

/// The canonical form of one oxohalogen: the halogen takes `formal_charge`,
/// one per oxo double bond, and each of those bonds becomes a single bond to
/// an `[O-]`.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct OxohalogenRewrite {
    /// The neutral Cl, Br or I.
    pub halogen: AtomIndex,
    /// The halogen's new charge, its number of oxo double bonds.
    pub formal_charge: i8,
    /// Each oxo oxygen, which takes charge -1, and its bond to the halogen,
    /// which becomes single, in the order of the halogen's bonds.
    pub oxygens: Vec<(AtomIndex, BondIndex)>,
}

/// The rewrites that give each neutral oxohalogen of `molecule` the
/// canonical representation, in atom order: a Cl, Br or I with only oxygen
/// neighbors and explicit valence 3, 5 or 7 becomes `[X+n]` with its `n` oxo
/// double bonds single bonds to `[O-]`, as RDKit's halogen cleanup writes
/// it. [`TopologyEditor::finish`](crate::topology::TopologyEditor::finish)
/// rejects an oxohalogen in any other form, and
/// [`TopologyEditor::normalize_oxohalogens`](crate::topology::TopologyEditor::normalize_oxohalogens)
/// applies these rewrites to a draft.
///
/// A finished topology needs none, so this reads a draft's working state.
///
/// ```
/// use kekule::molecule::{Atom, BondOrder, Element};
/// use kekule::standardization::oxohalogen_rewrites;
/// use kekule::topology::TopologyEditor;
///
/// // Perchloric acid as `OCl(=O)(=O)=O` states it.
/// let mut editor = TopologyEditor::new();
/// let chlorine = editor.add_atom(Atom::new(Element::from_symbol("Cl").unwrap()))?;
/// for order in [BondOrder::Single, BondOrder::Double, BondOrder::Double, BondOrder::Double] {
///     let oxygen = editor.add_atom(Atom::new(Element::O))?;
///     editor.add_bond(chlorine, oxygen, order)?;
/// }
/// let rewrites = oxohalogen_rewrites(editor.as_topology().unwrap());
/// assert_eq!(rewrites.len(), 1);
/// assert_eq!(rewrites[0].halogen, chlorine);
/// assert_eq!(rewrites[0].formal_charge, 3);
/// assert_eq!(rewrites[0].oxygens.len(), 3);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn oxohalogen_rewrites(molecule: &Topology) -> Vec<OxohalogenRewrite> {
    crate::topology::oxohalogen_rewrites(molecule.graph())
        .into_iter()
        .map(|(halogen, oxygens)| OxohalogenRewrite {
            halogen,
            // Explicit valence is at most seven, hence at most three oxo bonds.
            formal_charge: i8::try_from(oxygens.len()).expect("at most three oxo bonds"),
            oxygens,
        })
        .collect()
}
