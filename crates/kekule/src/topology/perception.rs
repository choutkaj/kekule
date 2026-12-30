//! Default perception of a topology, computed once per unique molecule and
//! copied to every member.
use std::any::Any;
use std::collections::BTreeMap;
use std::panic::{self, AssertUnwindSafe};
use std::sync::{Arc, Mutex, PoisonError};

use crate::algorithms::perceive_molecule_with;
use crate::failure::Cancellation;
use crate::molecule::perception::{PerceptionPart, PerceptionWarning};
use crate::molecule::{Perception, PerceptionError, StereoElementId, StereoFocus};
use crate::parallel::{map_weighted_ranges, FirstFailure, Progress, Run, Stop};

use super::{AtomIndex, BondIndex, Molecule, Topology, UniqueMolecules};

impl Topology {
    /// Installs the default perception profile: RDKit-like valence and
    /// implicit hydrogens, the default deterministic ring set, RDKit-like
    /// aromaticity and conjugation, and charge-move resonance
    /// delocalization.
    ///
    /// Perception runs once per unique molecule ([`Self::unique_molecules`])
    /// and is copied to the others. It never rewrites represented chemistry,
    /// keeps the layout ([`Self::shares_layout`]), and replaces CIP state.
    /// On failure the installed perception is left as it was.
    ///
    /// ```
    /// let mut topology = kekule::smiles::to_topology("c1ccccc1.c1ccccc1.[Na+]")?;
    /// topology.perceive()?;
    /// let aromaticity = topology.perception().aromaticity().expect("perceived");
    /// assert_eq!(aromaticity.atoms().len(), 12);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// A [`PerceptionError`] naming the step, and the first failing molecule
    /// by its index ([`PerceptionError::molecule`]) when the topology has
    /// several.
    pub fn perceive(&mut self) -> Result<(), PerceptionError> {
        self.perceive_with(Run::default())
    }

    /// [`Self::perceive`] under a [`Run`]. Unique molecules are
    /// independent, so the run's executor perceives them in parallel, in
    /// work items of about equal atom counts. The result, the error, and a
    /// panic are those of perceiving them in order on the calling thread.
    /// Its cancellation is polled between unique molecules and inside each.
    /// Progress counts the unique molecules done.
    ///
    /// # Errors
    ///
    /// As [`Self::perceive`], and a [`PerceptionError`] of kind
    /// [`Cancelled`](crate::perception::PerceptionErrorKind::Cancelled) once
    /// `run`'s cancellation is requested.
    pub fn perceive_with(&mut self, run: Run<'_>) -> Result<(), PerceptionError> {
        if self.molecule_count() <= 1 {
            return perceive_molecule_with(self, run);
        }
        self.perception = self.merged_perception(run)?;
        Ok(())
    }

    /// A copy of this topology with [`Self::perceive`]'s perception, sharing
    /// its layout.
    ///
    /// # Errors
    ///
    /// As [`Self::perceive`].
    pub fn perceived(&self) -> Result<Self, PerceptionError> {
        self.perceived_with(Run::default())
    }

    /// [`Self::perceived`] under a [`Run`], as [`Self::perceive_with`].
    ///
    /// # Errors
    ///
    /// As [`Self::perceive_with`].
    pub fn perceived_with(&self, run: Run<'_>) -> Result<Self, PerceptionError> {
        let mut perceived = self.clone();
        perceived.perceive_with(run)?;
        Ok(perceived)
    }

    /// The conditions installed perception records that a reader may want
    /// to report.
    pub fn perception_warnings(&self) -> Vec<PerceptionWarning> {
        self.perception.warnings()
    }

    /// The perception of each unique molecule, copied to its members.
    fn merged_perception(&self, run: Run<'_>) -> Result<Perception, PerceptionError> {
        let unique = self.unique_molecules();
        let total = unique.len();
        run.report(Progress::of(0, total));
        let perceived = self.perceive_classes(&unique, run)?;
        run.report(Progress::of(total, total));
        // Each molecule's class and membership, found in one pass over the
        // classes, so expansion stays linear in the number of molecules.
        let mut members = vec![None; self.molecule_count()];
        for (class, unique_class) in unique.classes().iter().enumerate() {
            for member in unique_class.members() {
                members[member.molecule()] = Some((class, member));
            }
        }
        let mut maps = Vec::with_capacity(self.molecule_count());
        for molecule in self.molecules() {
            let (class, member) = members[molecule.index()].expect("every molecule has a class");
            let copy = &perceived[class];
            let atoms = member.atoms().to_vec();
            let bonds = copy
                .bonds()
                .map(|(_, bond)| {
                    self.bond_between(atoms[bond.a().index()], atoms[bond.b().index()])
                        .expect("a member has the representative's bonds")
                })
                .collect::<Vec<_>>();
            let stereo = member_stereo(copy, molecule, &atoms, &bonds);
            maps.push((class, atoms, bonds, stereo));
        }
        let parts = maps
            .iter()
            .map(|(class, atoms, bonds, stereo)| PerceptionPart {
                perception: &perceived[*class].perception,
                atoms,
                bonds,
                stereo,
            })
            .collect::<Vec<_>>();
        Ok(Perception::merge(
            self.atom_count(),
            self.bond_count(),
            &parts,
        ))
    }
}

/// Why a unique molecule's perception stopped.
enum Failure {
    Error(PerceptionError),
    /// A panic, resumed on the calling thread.
    Panic(Box<dyn Any + Send>),
}

impl Topology {
    /// Perceives a copy of each class representative of `unique` on `run`'s
    /// executor and returns the copies in class order.
    fn perceive_classes(
        &self,
        unique: &UniqueMolecules,
        run: Run<'_>,
    ) -> Result<Vec<Topology>, PerceptionError> {
        let classes = unique.classes();
        let total = classes.len();
        // Counting and reporting under one lock keeps calls one at a time and
        // their counts nondecreasing.
        let completed = Mutex::new(0usize);
        let failure = Arc::new(FirstFailure::new());
        let weights = classes
            .iter()
            .map(|class| class.members()[0].atoms().len())
            .collect::<Vec<_>>();
        let ranges = map_weighted_ranges(run.executor(), &weights, |range| {
            let mut copies = Vec::with_capacity(range.len());
            for position in range {
                if failure.precedes(position) {
                    return Err(Stop::Superseded);
                }
                let index = classes[position].representative();
                let representative = self.molecule(index).expect("a class names a molecule");
                // A molecule stops once the run is cancelled or an earlier
                // one has failed; only the topology reports progress.
                let cancellation = {
                    let (failure, run) = (Arc::clone(&failure), run.cancellation().cloned());
                    Cancellation::new(move || {
                        failure.precedes(position)
                            || run.as_ref().is_some_and(Cancellation::is_cancelled)
                    })
                };
                let perceived = panic::catch_unwind(AssertUnwindSafe(|| {
                    let (mut copy, _) = representative.to_topology();
                    perceive_molecule_with(&mut copy, Run::new().with_cancellation(&cancellation))
                        .map(|()| copy)
                }));
                let failed = match perceived {
                    Ok(Ok(copy)) => {
                        copies.push(copy);
                        None
                    }
                    Ok(Err(error)) => Some(Failure::Error(error.in_molecule(
                        index,
                        representative.atoms(),
                        representative.bonds(),
                    ))),
                    Err(panic) => Some(Failure::Panic(panic)),
                };
                if let Some(failed) = failed {
                    // After an earlier failure, this one cannot matter,
                    // whether the earlier one stopped it or not.
                    if failure.precedes(position) {
                        return Err(Stop::Superseded);
                    }
                    failure.record(position);
                    return Err(Stop::Error(failed));
                }
                if run.reports_progress() {
                    let mut completed = completed.lock().unwrap_or_else(PoisonError::into_inner);
                    *completed += 1;
                    // The topology reports the last count once all are done.
                    if *completed < total {
                        run.report(Progress::of(*completed, total));
                    }
                }
            }
            Ok(copies)
        });
        let mut copies = Vec::with_capacity(total);
        for range in ranges {
            match range.map_err(Stop::into_error) {
                Ok(range) => copies.extend(range),
                Err(Failure::Error(error)) => return Err(error),
                Err(Failure::Panic(panic)) => panic::resume_unwind(panic),
            }
        }
        Ok(copies)
    }
}

/// For each stereo element of `copy`, the element of `molecule` on the same
/// focus, by the member's `atoms` and `bonds`.
fn member_stereo(
    copy: &Topology,
    molecule: Molecule<'_>,
    atoms: &[AtomIndex],
    bonds: &[BondIndex],
) -> Vec<Option<StereoElementId>> {
    let topology = molecule.topology();
    let by_focus = molecule
        .stereo_ids()
        .iter()
        .filter_map(|&id| {
            let element = topology.stereo_element(id)?;
            Some((element.kind.focus(), id))
        })
        .collect::<BTreeMap<_, _>>();
    copy.stereo_elements()
        .map(|(_, element)| {
            let focus = match element.kind.focus() {
                StereoFocus::Atom(atom) => StereoFocus::Atom(atoms[atom.index()]),
                StereoFocus::Bond(bond) => StereoFocus::Bond(bonds[bond.index()]),
            };
            by_focus.get(&focus).copied()
        })
        .collect()
}

/// Perceives a shared topology: in place when nothing else holds it,
/// otherwise into a new snapshot of the same layout.
pub(crate) fn perceive_shared(
    topology: &mut Arc<Topology>,
    run: Run<'_>,
) -> Result<(), PerceptionError> {
    match Arc::get_mut(topology) {
        Some(topology) => topology.perceive_with(run),
        None => {
            *topology = Arc::new(topology.perceived_with(run)?);
            Ok(())
        }
    }
}
