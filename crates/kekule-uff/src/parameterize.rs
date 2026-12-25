//! The parameterization entry point.
use std::collections::BTreeMap;

use kekule::molecule::AtomId;
use kekule::structure::StructureView;
use kekule::topology::InstanceAtomId;

use crate::atom_types::UffAtomType;
use crate::error::UffError;
use crate::parameters::{UffAngle, UffBond, UffInversion, UffParameters, UffTorsion};
use crate::preparation::prepare;
use crate::terms::{Angle, DefinitionTerms};

/// Assigns UFF atom types and parameters to every atom and interaction of a
/// structure's topology.
///
/// Each molecule definition is typed once, on a private perceived copy, and
/// its terms are repeated for every instance. Typing reads only the
/// topology's chemistry. The coordinates matter only at centers with opposite
/// neighbors, such as the phosphorus of PF5 and the platinum of PtCl4(2-),
/// where the bonds whose directions are most nearly opposite are axial or
/// trans. The resulting parameters describe every structure of the topology.
///
/// ```
/// use kekule::{math::Point3, smiles, structure::{Positions, Structure}};
/// use kekule::units::{Quantity, NANOMETER};
///
/// // Atoms C, O, H, H, H, H: methanol.
/// let topology = smiles::to_topology("[H]C([H])([H])O[H]")?;
/// let points = vec![Point3::new(0.0, 0.0, 0.0); topology.atom_count()];
/// let structure = Structure::new(topology, Positions::new(Quantity::new(points, NANOMETER))?)?;
///
/// let parameters = kekule_uff::parameterize(structure.as_structure_view())?;
/// let labels: Vec<_> = parameters.atom_types().iter().map(|t| t.label()).collect();
/// assert_eq!(labels, ["H_", "C_3", "H_", "H_", "O_3", "H_"]);
/// assert_eq!(parameters.bonds().len(), 5);
/// assert_eq!(parameters.torsions().len(), 3);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// Every error names the molecule definition that failed:
///
/// - [`UffError::ImplicitHydrogens`] if an atom has implicit hydrogens.
/// - [`UffError::UnsupportedBond`] for a zero-order bond, or a dative bond
///   that does not join exactly one metal.
/// - [`UffError::UntypedAtoms`] if an atom's element has no row in the UFF
///   parameter table.
/// - [`UffError::Perception`] or [`UffError::Normalization`] if the
///   definition's chemistry cannot be prepared.
pub fn parameterize(structure: StructureView<'_>) -> Result<UffParameters, UffError> {
    let topology = structure.shared_topology();
    let mut definitions = BTreeMap::new();
    for definition in topology.definitions() {
        let id = definition.id();
        let prepared = prepare(definition.molecule(), id)?;
        definitions.insert(id, DefinitionTerms::new(prepared, id)?);
    }

    let mut atom_types = vec![None; topology.atom_count()];
    let mut approximated = vec![false; topology.atom_count()];
    let mut result = UffParameters {
        topology: topology.clone(),
        atom_types: Vec::new(),
        approximated: Vec::new(),
        bonds: Vec::new(),
        angles: Vec::new(),
        torsions: Vec::new(),
        inversions: Vec::new(),
        excluded: Vec::new(),
    };
    for instance in topology.instances() {
        let terms = &definitions[&instance.definition_id()];
        let qualify = |atom: AtomId| InstanceAtomId::new(instance.id(), atom);
        for (atom, &parameters) in terms.atom_ids().zip(&terms.types) {
            let atom = qualify(atom);
            let index = topology
                .atom_index(atom)
                .expect("instance atoms belong to the topology");
            atom_types[index.index()] = Some(UffAtomType { parameters });
        }
        for &atom in &terms.approximated {
            let index = topology
                .atom_index(qualify(atom))
                .expect("instance atoms belong to the topology");
            approximated[index.index()] = true;
        }
        result.bonds.extend(terms.bonds.iter().map(|bond| UffBond {
            atoms: bond.atoms.map(qualify),
            order: bond.order,
            length: bond.length,
            k: bond.k,
        }));
        let angle = |angle: &Angle| UffAngle {
            atoms: angle.atoms.map(qualify),
            k: angle.k,
            angle: angle.angle,
            periodicity: angle.periodicity,
        };
        result.angles.extend(terms.angles.iter().map(angle));
        let bipyramids = terms.bipyramids.iter().map(|&center| (center, None));
        let oriented = terms
            .oriented
            .iter()
            .map(|&(center, pairs)| (center, Some(pairs)));
        for (center, pairs) in bipyramids.chain(oriented) {
            let origin = structure
                .position(qualify(center))
                .expect("instance atoms have positions")
                .into_value();
            let direction = |atom: AtomId| {
                let point = structure
                    .position(qualify(atom))
                    .expect("instance atoms have positions")
                    .into_value();
                let v = point - origin;
                let norm = v.norm();
                if norm > 0.0 {
                    [v.x / norm, v.y / norm, v.z / norm]
                } else {
                    [0.0; 3]
                }
            };
            let angles = match pairs {
                None => terms.bipyramid_angles(center, direction),
                Some(pairs) => terms.oriented_angles(center, pairs, direction),
            };
            result.angles.extend(angles.iter().map(angle));
        }
        result
            .torsions
            .extend(terms.torsions.iter().map(|torsion| UffTorsion {
                atoms: torsion.atoms.map(qualify),
                k: torsion.k,
                periodicity: torsion.periodicity,
                phase: torsion.phase,
            }));
        result
            .inversions
            .extend(terms.inversions.iter().map(|inversion| UffInversion {
                atoms: inversion.atoms.map(qualify),
                k: inversion.k,
                coefficients: inversion.coefficients,
            }));
        result
            .excluded
            .extend(terms.excluded.iter().map(|pair| pair.map(qualify)));
    }
    result.atom_types = atom_types
        .into_iter()
        .map(|t| t.expect("every topology atom belongs to an instance"))
        .collect();
    result.approximated = topology
        .atom_ids()
        .iter()
        .zip(approximated)
        .filter_map(|(&atom, approximate)| approximate.then_some(atom))
        .collect();
    Ok(result)
}
