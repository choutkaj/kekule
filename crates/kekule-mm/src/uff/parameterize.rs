//! The parameterization entry point.
use kekule_core::structure::StructureView;
use kekule_core::topology::AtomIndex;

use crate::uff::atom_types::UffAtomType;
use crate::uff::parameters::{UffAngle, UffBond, UffInversion, UffParameters, UffTorsion};
use crate::uff::terms::{Angle, MoleculeTerms};
use crate::uff::typing::Prepared;
use crate::ForceFieldError;

/// Assigns UFF atom types and parameters to every atom and interaction of a
/// structure's topology.
///
/// Each unique molecule
/// ([`Topology::unique_molecules`](kekule_core::topology::Topology::unique_molecules))
/// is typed once, on a
/// private perceived copy of its first molecule, and its terms are repeated
/// for every molecule equal to it. Typing reads only the
/// topology's chemistry. The coordinates matter only at centers with opposite
/// neighbors, such as the phosphorus of PF5 and the platinum of PtCl4(2-),
/// where the bonds whose directions are most nearly opposite are axial or
/// trans. The resulting parameters describe every structure of the topology.
///
/// ```
/// use kekule::{math::Point3, smiles, structure::{Positions, Structure}};
///
/// // Atoms C, O, H, H, H, H: methanol.
/// let topology = smiles::read("[H]C([H])([H])O[H]")?;
/// let points = vec![Point3::new(0.0, 0.0, 0.0); topology.atom_count()];
/// let structure = Structure::new(topology, Positions::from_nm(points)?)?;
///
/// let parameters = kekule_mm::uff::parameterize(&structure)?;
/// let labels: Vec<_> = parameters.atom_types().iter().map(|t| t.label()).collect();
/// assert_eq!(labels, ["H_", "C_3", "H_", "H_", "O_3", "H_"]);
/// assert_eq!(parameters.bonds().len(), 5);
/// assert_eq!(parameters.torsions().len(), 3);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// Every error names the molecule that failed, the first of its unique
/// molecule ([`ForceFieldError::molecule`]), and its atoms by their topology
/// indices:
///
/// - [`ForceFieldErrorKind::Chemistry`] if an atom has implicit hydrogens, or
///   the molecule's chemistry cannot be prepared; the source says why.
/// - [`ForceFieldErrorKind::UnsupportedBond`] for a zero-order bond, or a
///   dative bond that does not join exactly one metal.
/// - [`ForceFieldErrorKind::Unparameterized`] if an atom's element has no row
///   in the UFF parameter table.
///
/// [`ForceFieldErrorKind::Chemistry`]: crate::ForceFieldErrorKind::Chemistry
/// [`ForceFieldErrorKind::UnsupportedBond`]: crate::ForceFieldErrorKind::UnsupportedBond
/// [`ForceFieldErrorKind::Unparameterized`]: crate::ForceFieldErrorKind::Unparameterized
pub fn parameterize<'v>(
    structure: impl Into<StructureView<'v>>,
) -> Result<UffParameters, ForceFieldError> {
    let structure = structure.into();
    let topology = structure.shared_topology();
    let unique = topology.unique_molecules();
    let mut classes = Vec::with_capacity(unique.len());
    for class in unique.classes() {
        let representative = topology
            .molecule(class.representative())
            .expect("a class names a molecule");
        classes.push(MoleculeTerms::new(Prepared::new(representative)?)?);
    }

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
    // Terms follow molecule order.
    let mut members = vec![None; topology.molecule_count()];
    for (class, unique_molecule) in unique.classes().iter().enumerate() {
        for member in unique_molecule.members() {
            members[member.molecule()] = Some((class, member));
        }
    }
    for member in members {
        let (class, member) = member.expect("every molecule is a member of one class");
        let terms = &classes[class];
        let qualify = |atom: AtomIndex| member.atom_indices()[atom.index()];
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
                .expect("topology atoms have positions");
            let direction = |atom: AtomIndex| {
                let point = structure
                    .position(qualify(atom))
                    .expect("topology atoms have positions");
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
    let (types, approximated): (Vec<Vec<_>>, Vec<Vec<_>>) = classes
        .iter()
        .map(|terms| {
            let types = terms
                .types
                .iter()
                .map(|&parameters| UffAtomType { parameters });
            let approximated = terms
                .atom_indices()
                .map(|atom| terms.approximated.contains(&atom));
            (types.collect(), approximated.collect())
        })
        .unzip();
    result.atom_types = unique
        .expand_atom_values(&topology, &types)
        .expect("every class has one type per atom");
    let approximated = unique
        .expand_atom_values(&topology, &approximated)
        .expect("every class has one flag per atom");
    result.approximated = topology
        .atom_indices()
        .zip(approximated)
        .filter_map(|(atom, approximate)| approximate.then_some(atom))
        .collect();
    Ok(result)
}
