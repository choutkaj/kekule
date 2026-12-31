//! Default perception of a topology, computed once per unique molecule and
//! copied to every member.
use std::collections::BTreeMap;

use crate::diagnostics::ChemistryError;
use crate::par::{self, FirstFailure, Stop};
use crate::perception::PerceptionPart;
use crate::perception::{perceive_molecule_under, PerceptionOptions};
use crate::{
    perception::Perception,
    stereo::{StereoElementId, StereoFocus},
};

use crate::topology::{AtomIndex, BondIndex, Molecule, Topology, UniqueMolecules};

impl Perception {
    /// The default perception profile of `topology`
    /// ([`PerceptionOptions::default`]): RDKit-like valence and implicit
    /// hydrogens, the default deterministic ring set, RDKit-like
    /// aromaticity and conjugation, and charge-move resonance
    /// delocalization.
    ///
    /// Perception runs once per unique molecule
    /// ([`Topology::unique_molecules`]) and is copied to the others. It reads
    /// the topology and never changes it. The result records the topology's
    /// layout and fits only topologies of that layout ([`Self::fits`]); an
    /// edit mints a new layout, so the perception of the edited topology is
    /// computed again.
    ///
    /// ```
    /// use kekule::perception::Perception;
    ///
    /// let topology = kekule::smiles::read("c1ccccc1.c1ccccc1.[Na+]", &Default::default())?.topology;
    /// let perception = Perception::of(&topology)?;
    /// let aromaticity = perception.aromaticity().expect("perceived");
    /// assert_eq!(aromaticity.atoms().len(), 12);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// A [`ChemistryError`] naming the step, and the first failing molecule
    /// by its index when the topology has several.
    pub fn of(topology: &Topology) -> Result<Self, ChemistryError> {
        Self::new(topology, &PerceptionOptions::default())
    }

    /// The perception of `topology` under `options`, as [`Self::of`] computes
    /// the default profile. Unique molecules may be perceived in parallel;
    /// the result and the error are those of perceiving them in order.
    ///
    /// # Errors
    ///
    /// As [`Self::of`].
    pub fn new(topology: &Topology, options: &PerceptionOptions) -> Result<Self, ChemistryError> {
        if topology.molecule_count() <= 1 {
            return perceive_molecule_under(topology, options);
        }
        topology.merged_perception(options)
    }
}

impl Topology {
    /// The perception of each unique molecule, copied to its members.
    fn merged_perception(&self, options: &PerceptionOptions) -> Result<Perception, ChemistryError> {
        let unique = self.unique_molecules();
        let perceived = self.perceive_classes(&unique, options)?;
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
            let (copy, _) = &perceived[class];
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
                perception: &perceived[*class].1,
                atoms,
                bonds,
                stereo,
            })
            .collect::<Vec<_>>();
        Ok(Perception::merge(self, &parts))
    }

    /// Perceives a copy of each class representative of `unique`, in work
    /// items of about equal atom counts, and returns the copies in class
    /// order, or the error of the first failing class.
    fn perceive_classes(
        &self,
        unique: &UniqueMolecules,
        options: &PerceptionOptions,
    ) -> Result<Vec<(Topology, Perception)>, ChemistryError> {
        let classes = unique.classes();
        let failure = FirstFailure::new();
        let weights = classes
            .iter()
            .map(|class| class.members()[0].atoms().len())
            .collect::<Vec<_>>();
        let ranges = par::map_weighted_ranges(&weights, |range| {
            let mut copies = Vec::with_capacity(range.len());
            for position in range {
                if failure.precedes(position) {
                    return Err(Stop::Superseded);
                }
                let index = classes[position].representative();
                let representative = self.molecule(index).expect("a class names a molecule");
                let (copy, _) = representative.to_topology();
                match perceive_molecule_under(&copy, options) {
                    Ok(perception) => copies.push((copy, perception)),
                    Err(error) => {
                        failure.record(position);
                        return Err(Stop::Error(error.in_molecule(
                            index,
                            representative.atoms(),
                            representative.bonds(),
                        )));
                    }
                }
            }
            Ok(copies)
        });
        let mut copies = Vec::with_capacity(classes.len());
        for range in ranges {
            copies.extend(range.map_err(Stop::into_error)?);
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
