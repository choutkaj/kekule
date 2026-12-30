//! Perception of a topology assembled from the perception of its parts, as
//! perception computed once per unique molecule is copied to every member.
use std::collections::{BTreeMap, BTreeSet};

use super::{
    AromaticityPerception, CipPerception, Perception, Ring, RingBasisState, RingMembership,
    RingPerception, RingSet, ValencePerception,
};
use crate::molecule::delocalization::{ConjugationPerception, ResonanceGroup, ResonancePerception};
use crate::molecule::StereoElementId;
use crate::topology::{AtomIndex, BondIndex};

/// The perception of one part and where its atoms, bonds, and stereo
/// elements are in the whole.
pub(crate) struct PerceptionPart<'a> {
    pub(crate) perception: &'a Perception,
    pub(crate) atoms: &'a [AtomIndex],
    pub(crate) bonds: &'a [BondIndex],
    pub(crate) stereo: &'a [Option<StereoElementId>],
}

impl PerceptionPart<'_> {
    fn atom(&self, atom: AtomIndex) -> AtomIndex {
        self.atoms[atom.index()]
    }

    fn bond(&self, bond: BondIndex) -> BondIndex {
        self.bonds[bond.index()]
    }
}

impl Perception {
    /// The perception of a whole of `atoms` atoms and `bonds` bonds that
    /// `parts` cover, in their order. A section is installed only when every
    /// part has it; the first part's model and revision stand for all.
    pub(crate) fn merge(atoms: usize, bonds: usize, parts: &[PerceptionPart<'_>]) -> Self {
        let all = |has: &dyn Fn(&Perception) -> bool| {
            !parts.is_empty() && parts.iter().all(|part| has(part.perception))
        };
        let mut merged = Perception {
            atom_count: atoms,
            bond_count: bonds,
            ..Perception::default()
        };
        if all(&|p| p.valence.is_some()) {
            let first = parts[0].perception.valence.as_ref().expect("checked");
            let mut inferred = BTreeMap::new();
            for part in parts {
                let valence = part.perception.valence.as_ref().expect("checked");
                inferred.extend(
                    valence
                        .inferred_hydrogens
                        .iter()
                        .map(|(&atom, &count)| (part.atom(atom), count)),
                );
            }
            merged.valence = Some(ValencePerception {
                model: first.model,
                revision: first.revision,
                validation: first.validation,
                inferred_hydrogens: inferred,
            });
        }
        if all(&|p| p.rings.is_some()) {
            let mut atom_flags = vec![false; atoms];
            let mut bond_flags = vec![false; bonds];
            for part in parts {
                let membership = &part.perception.rings.as_ref().expect("checked").membership;
                for atom in membership.ring_atom_ids() {
                    atom_flags[part.atom(atom).index()] = true;
                }
                for bond in membership.ring_bond_ids() {
                    bond_flags[part.bond(bond).index()] = true;
                }
            }
            let basis =
                all(&|p| p.rings.as_ref().is_some_and(|rings| rings.basis.is_some())).then(|| {
                    let first = parts[0]
                        .perception
                        .rings
                        .as_ref()
                        .and_then(|r| r.basis.as_ref());
                    let first = first.expect("checked");
                    let mut rings = Vec::new();
                    let mut fallback = false;
                    for part in parts {
                        let basis = part
                            .perception
                            .rings
                            .as_ref()
                            .and_then(|rings| rings.basis.as_ref())
                            .expect("checked");
                        fallback |= basis.depth_first_fallback;
                        for ring in &basis.rings.rings {
                            let mut ring_bonds = ring
                                .bonds
                                .iter()
                                .map(|&bond| part.bond(bond))
                                .collect::<Vec<_>>();
                            ring_bonds.sort_unstable();
                            rings.push(Ring {
                                atoms: ring.atoms.iter().map(|&atom| part.atom(atom)).collect(),
                                bonds: ring_bonds,
                            });
                        }
                    }
                    RingBasisState {
                        model: first.model,
                        revision: first.revision,
                        depth_first_fallback: fallback,
                        rings: RingSet { rings },
                    }
                });
            merged.rings = Some(RingPerception {
                membership: RingMembership {
                    atom_flags,
                    bond_flags,
                },
                basis,
            });
        }
        if all(&|p| p.aromaticity.is_some()) {
            let first = parts[0].perception.aromaticity.as_ref().expect("checked");
            let mut atoms = BTreeSet::new();
            let mut bonds = BTreeSet::new();
            for part in parts {
                let aromaticity = part.perception.aromaticity.as_ref().expect("checked");
                atoms.extend(aromaticity.atoms.iter().map(|&atom| part.atom(atom)));
                bonds.extend(aromaticity.bonds.iter().map(|&bond| part.bond(bond)));
            }
            merged.aromaticity = Some(AromaticityPerception {
                model: first.model,
                revision: first.revision,
                atoms,
                bonds,
            });
        }
        if all(&|p| p.conjugation.is_some()) {
            let first = parts[0].perception.conjugation.as_ref().expect("checked");
            let mut atoms = BTreeSet::new();
            let mut bonds = BTreeSet::new();
            for part in parts {
                let conjugation = part.perception.conjugation.as_ref().expect("checked");
                atoms.extend(conjugation.atoms.iter().map(|&atom| part.atom(atom)));
                bonds.extend(conjugation.bonds.iter().map(|&bond| part.bond(bond)));
            }
            merged.conjugation = Some(ConjugationPerception {
                model: first.model,
                revision: first.revision,
                atoms,
                bonds,
            });
        }
        if all(&|p| p.resonance.is_some()) {
            let first = parts[0].perception.resonance.as_ref().expect("checked");
            let mut groups = Vec::new();
            for part in parts {
                let resonance = part.perception.resonance.as_ref().expect("checked");
                for group in &resonance.groups {
                    let mut atoms = group
                        .atoms
                        .iter()
                        .map(|&atom| part.atom(atom))
                        .collect::<Vec<_>>();
                    atoms.sort_unstable();
                    let mut bonds = group
                        .bonds
                        .iter()
                        .map(|&bond| part.bond(bond))
                        .collect::<Vec<_>>();
                    bonds.sort_unstable();
                    groups.push(ResonanceGroup { atoms, bonds });
                }
            }
            let mut resonance = ResonancePerception::new(first.model, groups);
            resonance.revision = first.revision;
            merged.resonance = Some(resonance);
        }
        if all(&|p| p.cip.is_some()) {
            let first = parts[0].perception.cip.as_ref().expect("checked");
            let mut descriptors = BTreeMap::new();
            for part in parts {
                let cip = part.perception.cip.as_ref().expect("checked");
                descriptors.extend(cip.cip_descriptors.iter().filter_map(|(&id, &descriptor)| {
                    Some((part.stereo.get(id.index()).copied().flatten()?, descriptor))
                }));
            }
            merged.cip = Some(CipPerception {
                revision: first.revision,
                cip_descriptors: descriptors,
            });
        }
        merged
    }
}
