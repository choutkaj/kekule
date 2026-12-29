//! Default perception of a topology, computed once per unique molecule and
//! copied to every member.
use std::collections::BTreeMap;

use crate::algorithms::perceive_molecule_with;
use crate::molecule::perception::{PerceptionPart, PerceptionWarning};
use crate::molecule::{Perception, PerceptionError, StereoElementId, StereoFocus};
use crate::parallel::{Progress, Run};

use super::{AtomIndex, BondIndex, Molecule, Topology};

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

    /// [`Self::perceive`] under a [`Run`]. Its cancellation is polled
    /// between unique molecules and inside each. Progress counts the unique
    /// molecules done.
    ///
    /// # Errors
    ///
    /// As [`Self::perceive`], and a [`PerceptionError`] of kind
    /// [`Cancelled`](crate::perception::PerceptionErrorKind::Cancelled) once
    /// `run`'s cancellation is requested.
    pub fn perceive_with(&mut self, run: Run<'_>) -> Result<(), PerceptionError> {
        self.perception = self.default_perception(run)?;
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

    fn default_perception(&self, run: Run<'_>) -> Result<Perception, PerceptionError> {
        if self.molecule_count() <= 1 {
            let mut copy = self.clone();
            perceive_molecule_with(&mut copy, run)?;
            return Ok(copy.perception);
        }
        let unique = self.unique_molecules();
        let total = unique.len();
        let mut perceived = Vec::with_capacity(total);
        for (done, class) in unique.classes().iter().enumerate() {
            run.report(Progress::of(done, total));
            let representative = self
                .molecule(class.representative())
                .expect("a class names a molecule");
            let (mut copy, _) = representative.to_topology();
            let local = Run::new();
            let local = match run.cancellation() {
                Some(cancellation) => local.with_cancellation(cancellation),
                None => local,
            };
            if let Err(error) = perceive_molecule_with(&mut copy, local) {
                return Err(error.in_molecule(
                    class.representative(),
                    representative.atoms(),
                    representative.bonds(),
                ));
            }
            perceived.push(copy);
        }
        run.report(Progress::of(total, total));
        let mut maps = Vec::with_capacity(self.molecule_count());
        for molecule in self.molecules() {
            let class = unique
                .class_of(molecule.index())
                .expect("every molecule has a class");
            let member = unique.classes()[class]
                .members()
                .iter()
                .find(|member| member.molecule() == molecule.index())
                .expect("a class lists its members");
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
