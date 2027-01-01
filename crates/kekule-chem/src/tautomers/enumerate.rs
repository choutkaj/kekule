//! The closure of a molecule under the transforms.
//!
//! The control flow, its limits and the treatment of stereo follow RDKit
//! 2026.03.3 `Tautomer.cpp`, Copyright (C) 2018-2021 Susan H. Leung and other
//! RDKit contributors; BSD 3-Clause, see LICENSE-RDKit.
use std::collections::{BTreeSet, HashMap, HashSet};

use super::error;
use super::frame::{Frame, State};
use super::identity::{canonical_key, stale_stereo, Key, Label};
use super::options::TautomerOptions;
use super::pattern::BondView;
use super::set::TautomerCompletion;
use super::transforms::{compiled, CompiledTransform, TautomerTransform};
use crate::diagnostics::ChemistryError;
use kekule_core::diagnostics::{Cancellation, Progress, ProgressCallback};
use kekule_core::hydrogens::RemoveHydrogensReport;
use kekule_core::topology::Topology;
use kekule_core::topology::{AtomIndex, EditMap};
use kekule_core::{
    molecule::{BondOrder, Element},
    stereo::StereoElementId,
};

/// One tautomer found by the closure.
#[derive(Debug)]
pub(super) struct Member {
    pub(super) state: State,
    pub(super) key: Key,
    /// The text of the key with the atoms transforms may not touch marked,
    /// when there are any. Forms that differ only in where those sit are two.
    marked: Option<String>,
    /// The tautomer it was made from, and how; `None` for the input.
    pub(super) origin: Option<Origin>,
}

#[derive(Debug, Clone)]
pub(super) struct Origin {
    pub(super) parent: usize,
    pub(super) transform: TautomerTransform,
    /// Whether the transform was undone.
    pub(super) reversed: bool,
    /// Frame atoms in the order of the transform's pattern.
    pub(super) path: Vec<usize>,
}

impl Member {
    /// Equal for two members that are one tautomer.
    fn identity(&self) -> &str {
        self.marked.as_deref().unwrap_or(&self.key.text)
    }

    fn write_keys(
        &mut self,
        frame: &Frame,
        cleared: &BTreeSet<StereoElementId>,
        mobile: &[bool],
    ) -> Result<(), ChemistryError> {
        self.key = canonical_key(frame, &self.state, cleared, &[])?;
        if mobile.contains(&false) {
            self.marked = Some(canonical_key(frame, &self.state, cleared, mobile)?.text);
        }
        Ok(())
    }
}

/// The tautomers of a molecule before any of them is built.
#[derive(Debug)]
pub(super) struct Closure {
    pub(super) frame: Frame,
    /// Where the input's atoms and bonds are in the frame.
    pub(super) frame_map: EditMap,
    pub(super) removal: RemoveHydrogensReport,
    /// Every form found, the input first, then in the order found. Clearing
    /// stereo can make two of them one tautomer.
    pub(super) members: Vec<Member>,
    /// The first member of each tautomer.
    pub(super) tautomers: Vec<usize>,
    pub(super) completion: TautomerCompletion,
    /// Frame stereo elements that some transform destroys.
    pub(super) cleared: BTreeSet<StereoElementId>,
}

impl Closure {
    pub(super) fn find(
        molecule: &Topology,
        options: &TautomerOptions,
    ) -> Result<Self, ChemistryError> {
        // Progress counts the forms found, of a bound enumeration may end
        // below.
        let bound = options.max_tautomers.max(1);
        let report = |found: usize| {
            ProgressCallback::report_to(options.progress.as_ref(), Progress::of(found, bound));
        };
        report(0);
        Cancellation::poll(options.cancellation.as_ref()).map_err(error::cancelled)?;
        let (frame, state, frame_map, removal) = Frame::new(molecule)?;
        let mobile = mobile_atoms(molecule, options, &frame, &frame_map, &removal)?;
        let labels = Label::all_of(frame.molecule());
        let transforms = compiled()
            .iter()
            .filter(|transform| !options.excluded_transforms.contains(&transform.transform))
            .collect::<Vec<_>>();

        let mut search = Search {
            frame: &frame,
            mobile: &mobile,
            cleared: BTreeSet::new(),
            cleared_at: Vec::new(),
            states: HashMap::new(),
            taken: HashSet::new(),
            keys: HashSet::new(),
            members: Vec::new(),
            applications: 0,
        };
        search.add(state, None)?;
        // What the transforms reach comes first; undoing them starts after.
        let (mut forward, mut backward) = (0, 0);
        let completion = 'closure: loop {
            report(search.members.len());
            Cancellation::poll(options.cancellation.as_ref()).map_err(error::cancelled)?;
            let reversed = forward == search.members.len();
            let from = if !reversed {
                forward += 1;
                forward - 1
            } else if options.reversible && backward < search.members.len() {
                backward += 1;
                backward - 1
            } else {
                break TautomerCompletion::Complete;
            };
            for transform in &transforms {
                let state = &search.members[from].state;
                let paths: Vec<_> = if reversed {
                    let place = search.states[state];
                    let sources = transform.sources(&frame, state, |path| {
                        path.iter().all(|&atom| mobile[atom])
                            && !(search.taken).contains(&(
                                transform.transform,
                                path.to_vec(),
                                place,
                            ))
                    })?;
                    (sources.into_iter())
                        .map(|(path, source)| (path, Some(source)))
                        .collect()
                } else {
                    let paths = transform
                        .pattern
                        .matches(&frame, state, BondView::Localized);
                    paths.into_iter().map(|path| (path, None)).collect()
                };
                if paths.is_empty() {
                    continue;
                }
                search.applications += 1;
                for (path, source) in paths {
                    if !path.iter().all(|&atom| mobile[atom]) {
                        continue;
                    }
                    if search.applications >= options.max_transforms {
                        break 'closure TautomerCompletion::MaxTransforms;
                    }
                    if search.members.len() >= options.max_tautomers {
                        break 'closure TautomerCompletion::MaxTautomers;
                    }
                    let state = &search.members[from].state;
                    let state = match source {
                        Some(source) => Some(source),
                        None => transform.apply(&frame, state, &path)?,
                    };
                    let Some(state) = state else {
                        continue;
                    };
                    let bonds = transform.bonds(&frame, &path);
                    search.cleared.extend(
                        labels
                            .iter()
                            .filter(|label| label.is_destroyed_by(&path, &bonds))
                            .map(|label| label.id),
                    );
                    let origin = Origin {
                        parent: from,
                        transform: transform.transform,
                        reversed,
                        path: path.clone(),
                    };
                    let place = search.add(state, Some(origin))?;
                    if !reversed {
                        search.taken.insert((transform.transform, path, place));
                    }
                }
            }
        };
        report(search.members.len());
        let Search {
            mut cleared,
            cleared_at,
            mut members,
            ..
        } = search;
        clear_stale_stereo(&frame, &members, &labels, &mut cleared)?;
        for (member, cleared_then) in members.iter_mut().zip(cleared_at) {
            if cleared_then < cleared.len() {
                member.write_keys(&frame, &cleared, &mobile)?;
            }
        }
        let mut known = HashSet::new();
        let tautomers = (0..members.len())
            .filter(|&index| known.insert(members[index].identity()))
            .collect();
        Ok(Self {
            frame,
            frame_map,
            removal,
            members,
            tautomers,
            completion,
            cleared,
        })
    }
}

/// The tautomers found so far.
struct Search<'a> {
    frame: &'a Frame,
    /// Whether transforms may touch each frame atom.
    mobile: &'a [bool],
    cleared: BTreeSet<StereoElementId>,
    /// How many elements were cleared when the key of each member was
    /// written.
    cleared_at: Vec<usize>,
    /// Every state seen, in the order seen.
    states: HashMap<State, usize>,
    /// The transforms applied, each with its path and the state it gave.
    /// Undoing one leads back to where it came from.
    taken: HashSet<(TautomerTransform, Vec<usize>, usize)>,
    keys: HashSet<String>,
    members: Vec<Member>,
    applications: usize,
}

impl Search<'_> {
    /// Adds a state unless it or one written the same is known. Returns its
    /// place among the states.
    fn add(&mut self, state: State, origin: Option<Origin>) -> Result<usize, ChemistryError> {
        if let Some(&place) = self.states.get(&state) {
            return Ok(place);
        }
        let place = self.states.len();
        self.states.insert(state.clone(), place);
        let mut member = Member {
            state,
            key: Key::default(),
            marked: None,
            origin,
        };
        member.write_keys(self.frame, &self.cleared, self.mobile)?;
        if self.keys.insert(member.identity().to_owned()) {
            self.cleared_at.push(self.cleared.len());
            self.members.push(member);
        }
        Ok(place)
    }
}

/// Adds to `cleared` the labels that mean nothing in some tautomer without
/// the labels cleared already, such as that of a ring atom whose partner
/// across the ring lost its own.
fn clear_stale_stereo(
    frame: &Frame,
    members: &[Member],
    labels: &[Label],
    cleared: &mut BTreeSet<StereoElementId>,
) -> Result<(), ChemistryError> {
    // What the input states without meaning is not the transforms' doing.
    let exempt = if labels.is_empty() {
        BTreeSet::new()
    } else {
        stale_stereo(frame, &members[0].state, &BTreeSet::new())?
    };
    loop {
        if labels
            .iter()
            .all(|label| cleared.contains(&label.id) || exempt.contains(&label.id))
        {
            return Ok(());
        }
        let mut stale = BTreeSet::new();
        for member in members {
            if member.origin.is_some() || !cleared.is_empty() {
                stale.append(&mut stale_stereo(frame, &member.state, cleared)?);
            }
        }
        if stale.is_subset(&exempt) {
            return Ok(());
        }
        cleared.extend(stale.difference(&exempt));
    }
}

impl CompiledTransform {
    fn bonds(&self, frame: &Frame, path: &[usize]) -> Vec<usize> {
        self.pattern
            .bonds()
            .iter()
            .map(|&(a, b)| {
                frame
                    .bond_between(path[a], path[b])
                    .expect("matched atoms are bonded")
            })
            .collect()
    }

    /// The state after the transform along `path`, or `None` when the result
    /// is not a valid molecule.
    fn apply(
        &self,
        frame: &Frame,
        state: &State,
        path: &[usize],
    ) -> Result<Option<State>, ChemistryError> {
        let mut changed = state.clone();
        // A hydrogen the frame keeps as an atom, such as deuterium, stays.
        if !changed.move_hydrogen(path[0], path[path.len() - 1]) {
            return Ok(None);
        }
        for (index, bond) in self.bonds(frame, path).into_iter().enumerate() {
            changed.orders[bond] = self.product_order(index, changed.orders[bond]);
        }
        for (&atom, &change) in path.iter().zip(self.charge_changes) {
            let Some(charge) = changed.charges[atom].checked_add(change) else {
                return Ok(None);
            };
            changed.charges[atom] = charge;
        }
        changed.settled(frame, path)
    }

    /// The states this transform turns into `state`, each with its path, for
    /// the paths `wanted`.
    ///
    /// None has cumulated double bonds that `state` lacks. The patterns read
    /// them, but undoing an enol to them would give every enone an allenol and
    /// every pyridone a cyclic allene, which no forward transform makes.
    fn sources(
        &self,
        frame: &Frame,
        state: &State,
        wanted: impl Fn(&[usize]) -> bool,
    ) -> Result<Vec<(Vec<usize>, State)>, ChemistryError> {
        let product = (self.orders.iter().enumerate())
            .map(|(index, &order)| self.product_order(index, order))
            .collect::<Vec<_>>();
        let mut sources = Vec::new();
        for path in (self.pattern).product_paths(frame, state, &product, self.charge_changes) {
            if !wanted(&path) {
                continue;
            }
            let bonds = self.bonds(frame, &path);
            let fixed = bonds
                .iter()
                .copied()
                .zip(product.iter().copied())
                .collect::<Vec<_>>();
            let source = state.before(frame, &path, &fixed, |state| {
                let moved = state.move_hydrogen(path[path.len() - 1], path[0]);
                debug_assert!(moved, "a product path ends in a hydrogen");
                for (&bond, &order) in bonds.iter().zip(&self.orders) {
                    state.orders[bond] = order;
                }
                for (&atom, &change) in path.iter().zip(self.charge_changes) {
                    state.charges[atom] = state.charges[atom].saturating_sub(change);
                }
            })?;
            let Some(source) = source else {
                continue;
            };
            let cumulated = |&atom: &usize| {
                source.double_bonds(frame, atom) > 1 && state.double_bonds(frame, atom) < 2
            };
            if !path.iter().any(cumulated)
                && self.pattern.matches_path(frame, &source, &path)
                && self.apply(frame, &source, &path)?.as_ref() == Some(state)
            {
                sources.push((path, source));
            }
        }
        Ok(sources)
    }
}

impl State {
    /// The double bonds of a carbon atom.
    fn double_bonds(&self, frame: &Frame, atom: usize) -> usize {
        if frame.site(atom).element != Element::C {
            return 0;
        }
        (frame.neighbors(atom).iter())
            .filter(|(_, bond)| self.orders[*bond] == BondOrder::Double)
            .count()
    }

    /// Moves a hydrogen, or returns `false` when there is none to move.
    fn move_hydrogen(&mut self, from: usize, to: usize) -> bool {
        let (Some(remaining), Some(gained)) = (
            self.hydrogens[from].checked_sub(1),
            self.hydrogens[to].checked_add(1),
        ) else {
            return false;
        };
        self.hydrogens[from] = remaining;
        self.hydrogens[to] = gained;
        true
    }
}

/// Whether each frame atom may take part in a transform.
fn mobile_atoms(
    molecule: &Topology,
    options: &TautomerOptions,
    frame: &Frame,
    frame_map: &EditMap,
    removal: &RemoveHydrogensReport,
) -> Result<Vec<bool>, ChemistryError> {
    // A removed hydrogen stands for the atom it was bonded to.
    let resolve = |atom: AtomIndex| -> Result<usize, ChemistryError> {
        if molecule.atom(atom).is_none() {
            return Err(error::invalid_atom(atom));
        }
        let heavy = removal
            .removed
            .iter()
            .find(|removed| removed.hydrogen == atom)
            .map_or(atom, |removed| removed.parent);
        let id = frame_map.atom(heavy).expect("a kept atom has a frame atom");
        Ok(id.index())
    };
    let mut mobile = vec![options.mobile_atoms.is_none(); frame.atom_count()];
    for &atom in options.mobile_atoms.iter().flatten() {
        mobile[resolve(atom)?] = true;
    }
    for &atom in &options.fixed_atoms {
        mobile[resolve(atom)?] = false;
    }
    Ok(mobile)
}
