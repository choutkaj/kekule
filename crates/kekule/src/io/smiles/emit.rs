//! Structured SMILES emission; CX atom indices are assigned after traversal.
use std::collections::{BTreeMap, BTreeSet};

use crate::diagnostics::FormatError;
use crate::io::write_policy::SMILES_WRITE;
use crate::molecule::{StereoElementId, StereoElementKind, StereoGroupId, StereoGroupKind};
use crate::topology::AtomIndex;
use crate::topology::Topology;

#[derive(Debug, Clone, Default)]
pub(super) struct Emission {
    pub text: String,
    pub atoms: usize,
    /// The emitted atom at each output position.
    order: Vec<AtomIndex>,
    /// Each stereo group's members, keyed by the group, so that joining the
    /// parts of one topology rejoins a group that spans molecules.
    groups: Vec<(StereoGroupId, StereoGroupKind, Vec<usize>)>,
    ungrouped: Vec<usize>,
    radicals: Vec<(u8, usize)>,
}

impl Emission {
    pub(crate) fn new(mol: &Topology, text: String, order: &[AtomIndex]) -> Self {
        let indices: BTreeMap<_, _> = order.iter().enumerate().map(|(i, &a)| (a, i)).collect();
        let centers: BTreeMap<_, _> = mol
            .stereo_elements()
            .filter_map(|(id, e)| {
                let center = match &e.kind {
                    StereoElementKind::Tetrahedral(s) => s.center,
                    StereoElementKind::Allene(s) => s.center,
                    _ => return None,
                };
                indices.get(&center).map(|&i| (id, i))
            })
            .collect();
        let groups = mol
            .stereo_groups()
            .filter_map(|(id, g)| {
                let mut members: Vec<_> = g
                    .members
                    .iter()
                    .filter_map(|id| centers.get(id).copied())
                    .collect();
                members.sort_unstable();
                (!members.is_empty()).then_some((id, g.kind, members))
            })
            .collect();
        let ungrouped = mol
            .stereo_elements()
            .filter(|(_, e)| e.group.is_none())
            .filter_map(|(id, _)| centers.get(&id).copied())
            .collect();
        Self {
            text,
            atoms: order.len(),
            order: order.to_vec(),
            groups,
            ungrouped,
            radicals: order
                .iter()
                .enumerate()
                .filter_map(|(i, atom)| {
                    let radical = mol
                        .atom(*atom)
                        .expect("emission visits a live atom")
                        .radical?;
                    // Explicit spin remains unsupported by the writer. Higher
                    // occupancies have no CX code and remain encoded by brackets.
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
    pub(crate) fn rename_atoms(&mut self, name: impl Fn(AtomIndex) -> AtomIndex) {
        for atom in &mut self.order {
            *atom = name(*atom);
        }
    }

    /// Takes each written center's group from `source`, the topology the
    /// emitted atoms are named in, so a group keeps its identity however the
    /// copies written renumbered their groups. `centers` names the stereo
    /// element at each of `source`'s centers.
    pub(crate) fn regroup(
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
                .group;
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
    pub(crate) fn invertible_groups(&self) -> impl Iterator<Item = StereoGroupId> + '_ {
        self.groups
            .iter()
            .filter(|(_, kind, _)| *kind != StereoGroupKind::Absolute)
            .map(|(id, ..)| *id)
    }

    pub(crate) fn join(parts: Vec<Self>) -> Self {
        let mut result = Self::default();
        for part in parts {
            if !result.text.is_empty() {
                result.text.push('.');
            }
            result.text.push_str(&part.text);
            result.order.extend(part.order);
            for (id, kind, members) in part.groups {
                let members = members.into_iter().map(|member| member + result.atoms);
                match result.groups.iter_mut().find(|(other, ..)| *other == id) {
                    Some((_, _, joined)) => joined.extend(members),
                    None => result.groups.push((id, kind, members.collect())),
                }
            }
            result
                .ungrouped
                .extend(part.ungrouped.into_iter().map(|i| i + result.atoms));
            result.radicals.extend(
                part.radicals
                    .into_iter()
                    .map(|(code, i)| (code, i + result.atoms)),
            );
            result.atoms += part.atoms;
        }
        result
    }

    pub(crate) fn render(&self) -> Result<String, FormatError> {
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
            if !matches!(
                mol.stereo_element(*member).map(|s| &s.kind),
                Some(StereoElementKind::Tetrahedral(_) | StereoElementKind::Allene(_))
            ) {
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
