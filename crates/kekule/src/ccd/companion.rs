//! Reads entries of the wwPDB Protonation Variants Companion Dictionary
//! (`aa-variants-v1.cif`) as protonation variants of their parent components.

use crate::cif::MmcifBlock;
use crate::diagnostics::{DiagnosticKind, FormatError};

use super::dictionary::component_from_block;
use super::{component_error, Component, ComponentBondOrder, ComponentLinking};

/// The entry of `block`, such as `HIS_LL_DHD1`, as a variant of `parent`,
/// `HIS`, named by the rest of its identifier, `LL_DHD1`.
///
/// The companion states the charges of cut-out fragments, not of residues:
/// a linking atom that lost its leaving group carries -1 for the open
/// valence, which reads as 0. The one tautomer it states as a charge-separated
/// form, histidine with its hydrogen on `ND1`, reads as the uncharged form.
/// It flags no leaving atoms, so those of the parent apply.
pub(super) fn variant_from_block(
    block: &MmcifBlock,
    parent: &Component,
) -> Result<Component, FormatError> {
    let mut variant = component_from_block(block)?;
    let code = variant
        .id
        .strip_prefix(parent.id.as_str())
        .and_then(|rest| rest.strip_prefix('_'))
        .filter(|code| !code.is_empty())
        .map(str::to_owned);
    let named = match &variant.parents[..] {
        [] => true,
        [stated] => *stated == parent.id,
        _ => false,
    };
    let Some(code) = code.filter(|_| named) else {
        return Err(component_error(
            DiagnosticKind::InvalidReference,
            None,
            format!(
                "Component {:?} is no protonation variant of component {:?}.",
                variant.id, parent.id
            ),
        ));
    };
    if parent.linking() == ComponentLinking::Peptide {
        for atom in &mut variant.atoms {
            if matches!(atom.name.as_str(), "N" | "C") && atom.formal_charge == Some(-1) {
                atom.formal_charge = Some(0);
            }
        }
    }
    variant.neutralize_charge_separation();
    for atom in &mut variant.atoms {
        if let Some((_, original)) = parent.atom(&atom.name) {
            atom.leaving = original.leaving;
        }
    }
    variant.id.clone_from(&parent.id);
    variant.parents.clone_from(&parent.parents);
    variant.variant = Some(code);
    Ok(variant)
}

impl Component {
    /// Writes each cation double bonded to an atom that an anion joins by a
    /// single bond, `X+=C-Y-`, as `X-C=Y`.
    fn neutralize_charge_separation(&mut self) {
        let charged = |component: &Self, charge| {
            (0..component.atoms.len())
                .filter(|&atom| component.atoms[atom].formal_charge == Some(charge))
                .collect::<Vec<_>>()
        };
        for cation in charged(self, 1) {
            let shift = charged(self, -1).into_iter().find_map(|anion| {
                let from = self.bonds.iter().position(|bond| {
                    bond.order == ComponentBondOrder::Double && bond.atoms.contains(&cation)
                })?;
                let [a, b] = self.bonds[from].atoms;
                let centre = if a == cation { b } else { a };
                let to = self.bonds.iter().position(|bond| {
                    bond.order == ComponentBondOrder::Single
                        && (bond.atoms == [centre, anion] || bond.atoms == [anion, centre])
                })?;
                Some((anion, from, to))
            });
            if let Some((anion, from, to)) = shift {
                self.bonds[from].order = ComponentBondOrder::Single;
                self.bonds[to].order = ComponentBondOrder::Double;
                self.atoms[cation].formal_charge = Some(0);
                self.atoms[anion].formal_charge = Some(0);
            }
        }
    }
}
