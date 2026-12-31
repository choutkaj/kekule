//! Structured SMILES emission; CX atom indices are assigned after traversal.
use std::collections::{BTreeMap, BTreeSet};

use crate::diagnostics::FormatError;
use crate::formats::write_policy::SMILES_WRITE;
use crate::stereo::{StereoElementId, StereoGroupId, StereoGroupKind};
use crate::topology::{AtomIndex, Topology};

use super::cx::group_center;

/// One written SMILES component or record, with the CX fields its atoms
/// need, numbered by output position.
#[derive(Debug, Clone, Default)]
pub(super) struct Emission {
    text: String,
    /// The emitted atom at each output position.
    order: Vec<AtomIndex>,
    /// Each stereo group's members, keyed by the group, so that joining the
    /// parts of one topology rejoins a group that spans molecules.
    groups: Vec<(StereoGroupId, StereoGroupKind, Vec<usize>)>,
    ungrouped: Vec<usize>,
    radicals: Vec<(u8, usize)>,
}

impl Emission {
    /// The emission of `text`, which writes the atoms of `mol` in `order`.
    /// Its stereo centers stay ungrouped until [`Self::regroup`].
    pub(super) fn new(mol: &Topology, text: String, order: &[AtomIndex]) -> Self {
        let centers = mol
            .stereo_elements()
            .filter_map(|(_, element)| group_center(&element.kind))
            .collect::<BTreeSet<_>>();
        let positions = order.iter().enumerate();
        Self {
            text,
            order: order.to_vec(),
            groups: Vec::new(),
            ungrouped: positions
                .clone()
                .filter_map(|(i, atom)| centers.contains(atom).then_some(i))
                .collect(),
            radicals: positions
                .filter_map(|(i, atom)| {
                    let radical = mol
                        .atom(*atom)
                        .expect("emission visits a live atom")
                        .radical()?;
                    // Explicit spin is rejected before writing. Higher
                    // occupancies have no CX code and stay encoded by brackets.
                    let code = match radical.electron_count() {
                        1 => 1,
                        2 => 2,
                        3 => 5,
                        _ => return None,
                    };
                    Some((code, i))
                })
                .collect(),
        }
    }

    /// Names each emitted atom by `name`, the atom of the molecule it was
    /// copied from.
    pub(super) fn rename_atoms(&mut self, name: impl Fn(AtomIndex) -> AtomIndex) {
        for atom in &mut self.order {
            *atom = name(*atom);
        }
    }

    /// Takes each written center's group from `source`, the topology the
    /// emitted atoms are named in, so a group keeps its identity however the
    /// copies written renumbered their groups. `centers` names the stereo
    /// element at each of `source`'s centers.
    pub(super) fn regroup(
        &mut self,
        source: &Topology,
        centers: &BTreeMap<AtomIndex, StereoElementId>,
    ) {
        let written = self
            .groups
            .drain(..)
            .flat_map(|(.., members)| members)
            .chain(self.ungrouped.drain(..))
            .collect::<BTreeSet<_>>();
        for position in written {
            let element = centers[&self.order[position]];
            let group = source
                .stereo_element(element)
                .expect("a center names a live element")
                .group();
            let Some(group) = group else {
                self.ungrouped.push(position);
                continue;
            };
            match self.groups.iter_mut().find(|(id, ..)| *id == group) {
                Some((.., members)) => members.push(position),
                None => {
                    let kind = source.stereo_group(group).expect("a live group").kind;
                    self.groups.push((group, kind, vec![position]));
                }
            }
        }
    }

    /// The groups this emission writes members of that canonical output may
    /// invert: all but absolute ones.
    pub(super) fn invertible_groups(&self) -> impl Iterator<Item = StereoGroupId> + '_ {
        self.groups
            .iter()
            .filter(|(_, kind, _)| *kind != StereoGroupKind::Absolute)
            .map(|(id, ..)| *id)
    }

    pub(super) fn join(parts: Vec<Self>) -> Self {
        let mut result = Self::default();
        for part in parts {
            if !result.text.is_empty() {
                result.text.push('.');
            }
            result.text.push_str(&part.text);
            let offset = result.order.len();
            result.order.extend(part.order);
            for (id, kind, members) in part.groups {
                let members = members.into_iter().map(|member| member + offset);
                match result.groups.iter_mut().find(|(other, ..)| *other == id) {
                    Some((_, _, joined)) => joined.extend(members),
                    None => result.groups.push((id, kind, members.collect())),
                }
            }
            result
                .ungrouped
                .extend(part.ungrouped.into_iter().map(|i| i + offset));
            result.radicals.extend(
                part.radicals
                    .into_iter()
                    .map(|(code, i)| (code, i + offset)),
            );
        }
        result
    }

    pub(super) fn render(&self) -> Result<String, FormatError> {
        let mut absolute = BTreeSet::new();
        let mut and = Vec::new();
        let mut or = Vec::new();
        let mut relative = 0;
        for (_, kind, members) in &self.groups {
            match kind {
                StereoGroupKind::Absolute => absolute.extend(members.iter().copied()),
                StereoGroupKind::And => and.push(members.clone()),
                StereoGroupKind::Or => or.push(members.clone()),
                StereoGroupKind::Relative => relative += 1,
                StereoGroupKind::Racemic => {
                    return Err(SMILES_WRITE.unsupported(
                        "CXSMILES cannot state a racemic stereo group apart from an AND group.",
                    ))
                }
            }
        }
        if relative > 1 {
            return Err(SMILES_WRITE
                .unsupported("CXSMILES cannot state more than one relative stereo group."));
        }
        // The record-level r flag applies to every otherwise ungrouped center.
        // Shield known absolute centers so it cannot weaken their configuration.
        if relative != 0 {
            absolute.extend(self.ungrouped.iter().copied());
        }
        let list = |members: &[usize]| {
            members
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(",")
        };
        let mut fields = Vec::new();
        let mut radicals = BTreeMap::<u8, Vec<usize>>::new();
        for &(code, atom) in &self.radicals {
            radicals.entry(code).or_default().push(atom);
        }
        for (code, atoms) in radicals {
            fields.push(format!("^{code}:{}", list(&atoms)));
        }
        if !absolute.is_empty() {
            fields.push(format!(
                "a:{}",
                list(&absolute.into_iter().collect::<Vec<_>>())
            ));
        }
        and.sort();
        or.sort();
        for (tag, groups) in [("o", or), ("&", and)] {
            for (number, members) in groups.iter().enumerate() {
                fields.push(format!("{tag}{}:{}", number + 1, list(members)));
            }
        }
        if relative != 0 {
            fields.push("r".to_owned());
        }
        if fields.is_empty() {
            Ok(self.text.clone())
        } else {
            Ok(format!("{} |{}|", self.text, fields.join(",")))
        }
    }
}

pub(super) fn validate_groups(mol: &Topology) -> Result<(), FormatError> {
    let mut relative = 0;
    for (_, group) in mol.stereo_groups() {
        if group.kind == StereoGroupKind::Racemic {
            return Err(SMILES_WRITE.unsupported(
                "CXSMILES cannot state a racemic stereo group apart from an AND group.",
            ));
        }
        relative += usize::from(group.kind == StereoGroupKind::Relative);
        for member in &group.members {
            if mol
                .stereo_element(*member)
                .and_then(|element| group_center(&element.kind))
                .is_none()
            {
                return Err(SMILES_WRITE.unsupported(
                    "CXSMILES stereo groups can hold only tetrahedral and allene stereo.",
                ));
            }
        }
    }
    if relative > 1 {
        return Err(
            SMILES_WRITE.unsupported("CXSMILES cannot state more than one relative stereo group.")
        );
    }
    Ok(())
}
