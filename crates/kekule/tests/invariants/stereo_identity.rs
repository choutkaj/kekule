//! Identity outputs read only the stereo that is chemistry: a topology and
//! its stereo cleanup give one canonical SMILES and one canonical tautomer,
//! and every stereo element cleanup keeps has one CIP descriptor.

use kekule::perception::{Perceived, Perception};
use kekule::smiles::{self, SmilesWriteOptions};
use kekule::stereo::cip::assign_cip_descriptors;
use kekule::stereo::cleanup::cleanup_stereo;
use kekule::tautomers::canonical_tautomer;
use kekule::topology::{AtomIndex, AtomSelection, Topology};
use kekule_chem::stereo::cleanup::{identity_plan, plan_stereo_cleanup};
use std::collections::BTreeMap;

use crate::corpus::{assert_invariant, molecules};

/// The canonical SMILES of `topology`, or why it has none.
fn canonical_smiles(topology: &Topology) -> String {
    let perception = match Perception::of(topology) {
        Ok(perception) => perception,
        Err(error) => return format!("perception error: {error}"),
    };
    let perceived = Perceived::new(topology, &perception).expect("its own perception");
    smiles::write(perceived, SmilesWriteOptions::canonical())
        .map_or_else(|error| format!("error: {error}"), |(text, _)| text)
}

/// What identifies `topology`: its canonical SMILES and the canonical SMILES
/// of its canonical tautomer.
fn identity(topology: &Topology) -> String {
    let tautomer = canonical_tautomer(topology, &Default::default())
        .map(|canonical| canonical_smiles(&canonical.tautomer.topology))
        .map_err(|error| error.to_string());
    format!(
        "canonical {} | tautomer {tautomer:?}",
        canonical_smiles(topology)
    )
}

/// The CIP descriptors of `topology` by stereo focus, or why it has none.
fn cip(topology: &Topology) -> Result<BTreeMap<String, String>, String> {
    let mut perception = Perception::of(topology).map_err(|error| error.to_string())?;
    let report = assign_cip_descriptors(topology, &mut perception, Default::default())
        .map_err(|error| error.to_string())?;
    Ok((report.assigned.iter())
        .map(|assigned| {
            let element = topology.stereo_element(assigned.element).unwrap();
            (
                format!("{:?}", element.kind.focus()),
                format!("{:?}", assigned.descriptor),
            )
        })
        .collect())
}

/// Whether the CIP descriptors of a topology and of its cleaned copy agree:
/// every element the copy keeps has the same descriptor in both. CIP labels
/// each stated configuration on its own, so an element cleanup removes may
/// still have one in the topology.
fn cip_agrees(raw: &Topology, cleaned: &Topology) -> Result<(), String> {
    let (raw_labels, clean_labels) = (cip(raw), cip(cleaned));
    let (Ok(raw_labels), Ok(clean_labels)) = (&raw_labels, &clean_labels) else {
        return if raw_labels.is_err() == clean_labels.is_err() {
            Ok(())
        } else {
            Err(format!(
                "CIP {raw_labels:?}\n  cleaned: CIP {clean_labels:?}"
            ))
        };
    };
    let kept = (cleaned.stereo_elements())
        .map(|(_, element)| format!("{:?}", element.kind.focus()))
        .collect::<Vec<_>>();
    let raw_kept = (raw_labels.iter())
        .filter(|(focus, _)| kept.contains(focus))
        .collect::<Vec<_>>();
    if raw_kept == clean_labels.iter().collect::<Vec<_>>() {
        Ok(())
    } else {
        Err(format!(
            "CIP {raw_labels:?}\n  cleaned: CIP {clean_labels:?}"
        ))
    }
}

/// Each stereo molecule of the corpus, then every prefix of it and every
/// subset one atom short of it, which keep the stereo they carry.
fn stereo_molecules_and_subsets() -> impl Iterator<Item = (String, Topology)> {
    molecules()
        .into_iter()
        .filter(|sample| sample.molecule.stereo_elements().next().is_some())
        .flat_map(|sample| {
            let molecule = sample.molecule;
            let n = molecule.atom_count();
            let prefixes = (2..n).map(|kept| (0..kept).collect::<Vec<_>>());
            let short = (0..n).map(move |skipped| (0..n).filter(|&atom| atom != skipped).collect());
            let whole = std::iter::once((format!("{}", sample.label), molecule.clone()));
            let label = sample.label;
            whole.chain(prefixes.chain(short).map(move |atoms: Vec<usize>| {
                let selection = AtomSelection::from_atoms(
                    molecule.clone(),
                    atoms.iter().map(|&atom| AtomIndex::new(atom as u32)),
                )
                .unwrap();
                let (subset, _) = molecule.subset(&selection).unwrap();
                (format!("{label} {atoms:?}"), subset)
            }))
        })
}

/// Identity outputs settle the stereo cleanup plan without its symmetry
/// search only where the full plan removes nothing, and otherwise report
/// the full plan's removals.
#[test]
fn identity_cleanup_skips_the_search_only_where_the_plan_removes_nothing() {
    let mut failures = Vec::new();
    let (mut settled, mut searched, mut removing) = (0, 0, 0);
    for (label, molecule) in stereo_molecules_and_subsets() {
        let full = plan_stereo_cleanup(&molecule, Default::default());
        let Ok((identity, skipped)) = identity_plan(&molecule) else {
            continue;
        };
        let full = full.map(|report| report.removed_elements);
        if full.as_ref().is_ok_and(|removed| !removed.is_empty()) {
            removing += 1;
        }
        if skipped {
            settled += 1;
            if full.as_ref().is_ok_and(|removed| !removed.is_empty())
                || !identity.removed_elements.is_empty()
            {
                failures.push((
                    label,
                    format!("settled without the search, but the plan removes {full:?}"),
                ));
            }
        } else {
            searched += 1;
            if let Ok(full) = full {
                if full != identity.removed_elements {
                    failures.push((
                        label,
                        format!("removes {:?}, the plan {full:?}", identity.removed_elements),
                    ));
                }
            }
        }
    }
    assert!(
        settled > 0 && searched > 0 && removing > 0,
        "settled {settled}, searched {searched}, removing {removing}"
    );
    assert_invariant("identity cleanup shortcut", failures);
}

/// Subsets keep the stereo they carry, so cutting a substituent can leave a
/// center that is no longer stereogenic. Every prefix and every
/// one-atom-short subset of each stereo molecule of the corpus that cleanup
/// changes identifies as its cleaned copy does.
#[test]
fn identity_outputs_do_not_depend_on_stereo_cleanup() {
    let mut failures = Vec::new();
    let mut cleaned_subsets = 0;
    for sample in molecules() {
        let molecule = &sample.molecule;
        if molecule.stereo_elements().next().is_none() {
            continue;
        }
        let n = molecule.atom_count();
        let prefixes = (2..n).map(|kept| (0..kept).collect::<Vec<_>>());
        let short = (0..n).map(|skipped| (0..n).filter(|&atom| atom != skipped).collect());
        for atoms in prefixes.chain(short) {
            let selection = AtomSelection::from_atoms(
                molecule.clone(),
                atoms.iter().map(|&atom| AtomIndex::new(atom as u32)),
            )
            .unwrap();
            let (subset, _) = molecule.subset(&selection).unwrap();
            let Ok((cleaned, _, report)) = cleanup_stereo(&subset, Default::default()) else {
                continue;
            };
            if report.removed_elements.is_empty() {
                continue;
            }
            cleaned_subsets += 1;
            let (raw, clean) = (identity(&subset), identity(&cleaned));
            if raw != clean {
                failures.push((
                    format!("{} {atoms:?}", sample.label),
                    format!("{raw}\n  cleaned: {clean}"),
                ));
            }
            if let Err(difference) = cip_agrees(&subset, &cleaned) {
                failures.push((format!("{} {atoms:?}", sample.label), difference));
            }
        }
    }
    assert!(cleaned_subsets > 0, "no subset of the corpus needs cleanup");
    assert_invariant("stereo identity", failures);
}
