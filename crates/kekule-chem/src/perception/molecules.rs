//! Default perception of a topology, computed once per unique molecule and
//! copied to every member.
use std::collections::BTreeMap;

use crate::diagnostics::ChemistryError;
use crate::perception::Perception;
use crate::perception::PerceptionPart;
use crate::perception::{perceive_molecule_under, PerceptionOptions};
use kekule_core::par::{self, FirstFailure, Stop};
use kekule_core::stereo::{StereoElementId, StereoFocus};

use kekule_core::topology::{AtomIndex, BondIndex, Molecule, Topology, UniqueMolecules};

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
    /// let topology = kekule::smiles::read("c1ccccc1.c1ccccc1.[Na+]")?;
    /// let perception = Perception::perceive(&topology)?;
    /// let aromaticity = perception.aromaticity().expect("perceived");
    /// assert_eq!(aromaticity.atoms().len(), 12);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// A [`ChemistryError`] naming the step, and the first failing molecule
    /// by its index when the topology has several.
    pub fn perceive(topology: &Topology) -> Result<Self, ChemistryError> {
        let mut perception = Self::perceive_with(topology, &PerceptionOptions::default())?;
        perception.default_profile = true;
        Ok(perception)
    }

    /// The perception of `topology` under `options`, as [`Self::perceive`] computes
    /// the default profile. Unique molecules may be perceived in parallel;
    /// the result and the error are those of perceiving them in order.
    ///
    /// # Errors
    ///
    /// As [`Self::perceive`].
    pub fn perceive_with(
        topology: &Topology,
        options: &PerceptionOptions,
    ) -> Result<Self, ChemistryError> {
        if topology.molecule_count() <= 1 {
            return perceive_molecule_under(topology, options);
        }
        merged_perception(topology, options)
    }
}

/// The perception of each unique molecule, copied to its members.
fn merged_perception(
    topology: &Topology,
    options: &PerceptionOptions,
) -> Result<Perception, ChemistryError> {
    let unique = topology.unique_molecules();
    let perceived = perceive_classes(topology, &unique, options)?;
    // Each molecule's class and membership, found in one pass over the
    // classes, so expansion stays linear in the number of molecules.
    let mut members = vec![None; topology.molecule_count()];
    for (class, unique_class) in unique.classes().iter().enumerate() {
        for member in unique_class.members() {
            members[member.molecule()] = Some((class, member));
        }
    }
    let mut maps = Vec::with_capacity(topology.molecule_count());
    for molecule in topology.molecules() {
        let (class, member) = members[molecule.index()].expect("every molecule has a class");
        let (copy, _) = &perceived[class];
        let atoms = member.atom_indices().to_vec();
        let bonds = copy
            .bonds()
            .map(|(_, bond)| {
                topology
                    .bond_between(atoms[bond.a().index()], atoms[bond.b().index()])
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
    Ok(Perception::merge(topology, &parts))
}

/// Perceives a copy of each class representative of `unique`, in work
/// items of about equal atom counts, and returns the copies in class
/// order, or the error of the first failing class.
fn perceive_classes(
    topology: &Topology,
    unique: &UniqueMolecules,
    options: &PerceptionOptions,
) -> Result<Vec<(Topology, Perception)>, ChemistryError> {
    let classes = unique.classes();
    let failure = FirstFailure::new();
    let weights = classes
        .iter()
        .map(|class| class.members()[0].atom_indices().len())
        .collect::<Vec<_>>();
    let ranges = par::map_weighted_ranges(&weights, |range| {
        let mut copies = Vec::with_capacity(range.len());
        for position in range {
            if failure.precedes(position) {
                return Err(Stop::Superseded);
            }
            let index = classes[position].representative();
            let representative = topology.molecule(index).expect("a class names a molecule");
            let (copy, _) = representative.to_topology();
            match perceive_molecule_under(&copy, options) {
                Ok(perception) => copies.push((copy, perception)),
                Err(error) => {
                    failure.record(position);
                    return Err(Stop::Error(error.in_molecule(
                        index,
                        representative.atom_indices(),
                        representative.bond_indices(),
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
