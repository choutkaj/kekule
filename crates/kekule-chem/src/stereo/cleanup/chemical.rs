//! The represented stereo that identity outputs read: what is chemistry.
//!
//! Canonical SMILES, canonical tautomers and CIP descriptors identify
//! chemistry, so they must not depend on whether a caller ran
//! [`cleanup_stereo`]. A subset that cuts a center's substituent keeps its
//! stereo element in `kekule-core`, although the center may no longer be
//! stereogenic; these outputs read stereo through [`chemical_stereo`], which
//! leaves out what cleanup would remove.
use std::borrow::Cow;

use kekule_core::stereo::StereoElementId;
use kekule_core::topology::Topology;

use crate::perception::Perception;

#[cfg(doc)]
use super::cleanup_stereo;
use super::mapped_stereo_elements;
use super::perception::{apply_stereo_cleanup, plan_for_identity};

/// A topology's stereo as identity outputs read it ([`chemical_stereo`]).
#[derive(Debug)]
pub(crate) struct ChemicalStereo<'a> {
    /// The topology without the stereo that is not chemistry. Its atoms and
    /// bonds are the source's.
    pub(crate) topology: Cow<'a, Topology>,
    /// The ID in the source of each stereo element of [`Self::topology`], by
    /// its own ID.
    pub(crate) source_elements: Vec<StereoElementId>,
}

impl ChemicalStereo<'_> {
    /// The stereo elements of the source that [`Self::topology`] leaves out,
    /// in ascending order.
    pub(crate) fn removed(&self, source: &Topology) -> Vec<StereoElementId> {
        source
            .stereo_element_ids()
            .filter(|id| self.source_elements.binary_search(id).is_err())
            .collect()
    }
}

/// `molecule` without the stereo elements [`cleanup_stereo`] removes, with
/// cleanup run again on its result until it removes nothing, so that a
/// topology and its cleaned copy give one result. Only stereo changes.
///
/// Borrowed when nothing is removed, and when cleanup cannot judge the
/// stereo (a molecule past its limits, or one perception fails on): then
/// there is no cleaned copy to differ from, so the represented stereo
/// stands. `perception`, a perception of `molecule`, spares perceiving it
/// again when it is the profile cleanup reads; the plan settles a molecule
/// whose stated stereo its symmetry search cannot remove without searching
/// ([`plan_for_identity`]).
pub(crate) fn chemical_stereo<'a>(
    molecule: &'a Topology,
    perception: Option<&Perception>,
) -> ChemicalStereo<'a> {
    let mut source_elements = molecule.stereo_element_ids().collect::<Vec<_>>();
    let mut topology = Cow::Borrowed(molecule);
    let mut rebound = None;
    while !source_elements.is_empty() {
        // The plan alone, which reads, until it removes something.
        let current = rebound.as_ref().or(perception);
        let Ok(report) = plan_for_identity(&topology, current) else {
            break;
        };
        if report.removed_elements.is_empty() {
            break;
        }
        let Ok((cleaned, map)) = apply_stereo_cleanup(&topology, &report) else {
            break;
        };
        let mut kept = vec![None; cleaned.stereo_element_ids().len()];
        for (old, new) in mapped_stereo_elements(topology.stereo_elements(), &map, &cleaned) {
            kept[new.index()] = Some(source_elements[old.index()]);
        }
        source_elements = kept
            .into_iter()
            .map(|id| id.expect("cleanup keeps the elements it does not remove"))
            .collect();
        // Only stereo changed, so every section cleanup reads holds.
        rebound = current.map(|perception| perception.rebound_to(&cleaned));
        topology = Cow::Owned(cleaned);
    }
    ChemicalStereo {
        topology,
        source_elements,
    }
}
