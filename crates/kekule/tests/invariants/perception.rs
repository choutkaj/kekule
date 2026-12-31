//! Perception derives state; it never rewrites what a molecule represents.

use std::collections::BTreeMap;

use kekule::perception::{Perceived, Perception};
use kekule::smiles::{self, SmilesWriteOptions};
use kekule::topology::AtomIndex;

use crate::corpus::{assert_invariant, molecules};
use crate::support::{cip_labels, try_cip_labels};

/// Perception, reperception and CIP assignment leave represented chemistry
/// untouched, and repeating them reproduces the same derived state.
#[test]
fn perception_is_idempotent_and_never_rewrites_represented_chemistry() {
    let mut failures = Vec::new();
    for sample in molecules() {
        let mut fail = |message: &str| failures.push((sample.label.clone(), message.to_owned()));
        let molecule = &sample.molecule;
        let mut perception = sample.perception();
        if perception == Perception::empty(molecule) {
            fail("perception installed nothing");
        }
        if Perception::of(molecule).unwrap() != perception {
            fail("reperception differs");
        }
        let labels = cip_labels(molecule, &mut perception);
        if cip_labels(molecule, &mut perception) != labels {
            fail("CIP reassignment differs");
        }
    }
    assert_invariant("perception", failures);
}

/// Materializing implicit hydrogens as atoms and collapsing them again keeps
/// the molecule's identity and the descriptor of every stereo focus, followed
/// through the atom correspondence of each transform.
#[test]
fn explicit_hydrogen_round_trip_preserves_identity() {
    let mut failures = Vec::new();
    for sample in molecules() {
        let mut fail = |message: String| failures.push((sample.label.clone(), message));
        let original = &sample.molecule;
        let mut original_perception = sample.perception();
        let canonical = smiles::write(
            Perceived::new(original, &original_perception).unwrap(),
            SmilesWriteOptions::canonical(),
        )
        .map(|(text, _)| text)
        .ok();
        let labels = cip_labels(original, &mut original_perception);
        // Addition keeps every existing atom ID, so the foci are unchanged.
        let mut explicit = original.clone();
        kekule::hydrogens::add_hydrogens(&mut explicit, &original_perception, Default::default())
            .unwrap_or_else(|error| panic!("{}: {error}", sample.label));
        let mut explicit_perception = Perception::of(&explicit).unwrap();
        let mut collapsed = explicit.clone();
        let removal = kekule::hydrogens::remove_hydrogens(&mut collapsed, &explicit_perception)
            .unwrap_or_else(|error| panic!("{}: {error}", sample.label));
        let mut collapsed_perception = Perception::of(&collapsed).unwrap();
        let collapsed_labels = labels
            .iter()
            .map(|(focus, label)| {
                let image = focus.try_map(|atom| {
                    removal
                        .edit_map
                        .atom(AtomIndex::new(u32::try_from(atom).unwrap()))
                        .map(|id| id.index())
                });
                (image, label.clone())
            })
            .collect::<Vec<_>>();
        if collapsed_labels.iter().any(|(image, _)| image.is_none()) {
            fail(format!(
                "collapsed: a stereo focus lost its atoms: {labels:?}"
            ));
            continue;
        }
        let collapsed_labels = collapsed_labels
            .into_iter()
            .map(|(image, label)| (image.unwrap(), label))
            .collect::<BTreeMap<_, _>>();
        for (stage, molecule, perception, expected) in [
            ("explicit", &explicit, &mut explicit_perception, &labels),
            (
                "collapsed",
                &collapsed,
                &mut collapsed_perception,
                &collapsed_labels,
            ),
        ] {
            match try_cip_labels(molecule, perception) {
                Ok(actual) if &actual == expected => {}
                Ok(actual) => fail(format!("{stage}: CIP {actual:?} != {expected:?}")),
                Err(error) => fail(format!("{stage}: CIP failed: {error}")),
            }
        }
        let collapsed_canonical = smiles::write(
            Perceived::new(&collapsed, &collapsed_perception).unwrap(),
            SmilesWriteOptions::canonical(),
        )
        .map(|(text, _)| text)
        .ok();
        if collapsed_canonical != canonical {
            fail(format!(
                "collapsed canonical {collapsed_canonical:?} != {canonical:?}"
            ));
        }
    }
    assert_invariant("hydrogen_round_trip", failures);
}
