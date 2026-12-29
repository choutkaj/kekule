//! What an assembly is: its chains and the operations that place their
//! copies.
use std::collections::{BTreeMap, HashSet};

use crate::math::{Matrix3, Vector3};
use crate::topology::Topology;
use crate::units::{Quantity, CANONICAL_LENGTH_UNIT};

/// How far a stated operator's rotation part may be from orthonormal, per
/// entry, and its determinant from 1. Sources state matrices to four to six
/// decimals; mirrors and scalings are far further off. An accepted rotation
/// is made exactly orthonormal, so products of many stay rigid.
pub(crate) const ROTATION_TOLERANCE: f64 = 1.0e-3;

/// Whether `rotation` is a proper rotation: RᵀR the identity and the
/// determinant 1, each entry within `tolerance`.
pub(crate) fn is_rotation(rotation: Matrix3, tolerance: f64) -> bool {
    let gram = rotation.transpose().multiply(rotation).columns();
    let identity = Matrix3::identity().columns();
    let orthonormal = gram.iter().zip(&identity).all(|(column, unit)| {
        (column.x - unit.x).abs() <= tolerance
            && (column.y - unit.y).abs() <= tolerance
            && (column.z - unit.z).abs() <= tolerance
    });
    orthonormal && (rotation.determinant() - 1.0).abs() <= tolerance
}

/// One biological assembly a source states: copies of its chains, each
/// placed by an operation, such as a virus capsid from 60 point-symmetry
/// operators or a dimer from a crystal's two-fold axis.
///
/// [`Self::to_structure`] builds it from the interpreted structure.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Assembly {
    pub(crate) id: String,
    pub(crate) details: Option<String>,
    pub(crate) oligomeric_details: Option<String>,
    pub(crate) oligomeric_count: Option<usize>,
    pub(crate) generators: Vec<AssemblyGenerator>,
}

impl Assembly {
    /// The assembly's identifier, such as `1`.
    pub fn id(&self) -> &str {
        &self.id
    }

    /// How the source describes the assembly, such as `author_defined_assembly`
    /// or `complete icosahedral assembly`. A PDB biomolecule is
    /// `author_defined_assembly`, `software_defined_assembly` or
    /// `author_and_software_defined_assembly` by the units `REMARK 350`
    /// states for it.
    pub fn details(&self) -> Option<&str> {
        self.details.as_deref()
    }

    /// The oligomeric state as stated, such as `dimeric` or `60-meric`.
    pub fn oligomeric_details(&self) -> Option<&str> {
        self.oligomeric_details.as_deref()
    }

    /// The number of polymer chains the source says the assembly holds
    /// (mmCIF only).
    pub const fn oligomeric_count(&self) -> Option<usize> {
        self.oligomeric_count
    }

    /// The chains and the operations that place their copies, in source order.
    pub fn generators(&self) -> &[AssemblyGenerator] {
        &self.generators
    }

    /// The number of atoms [`Self::to_structure`] places from `topology`: the
    /// atoms of each generator's chains, once per operation.
    pub fn atom_count(&self, topology: &Topology) -> usize {
        let mut per_chain = BTreeMap::<&str, usize>::new();
        for chain in topology.chains() {
            *per_chain.entry(chain.label_id()).or_default() += chain
                .residues()
                .map(|residue| residue.atom_sites().len())
                .sum::<usize>();
        }
        self.generators
            .iter()
            .map(|generator| {
                let listed = generator
                    .chains
                    .iter()
                    .map(String::as_str)
                    .collect::<HashSet<_>>();
                let atoms: usize = per_chain
                    .iter()
                    .filter(|(chain, _)| listed.contains(*chain))
                    .map(|(_, count)| count)
                    .sum();
                atoms * generator.operations.len()
            })
            .sum()
    }
}

/// The chains one part of an assembly copies and the operations that place
/// the copies.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AssemblyGenerator {
    pub(crate) chains: Vec<String>,
    pub(crate) operations: Vec<AssemblyOperation>,
}

impl AssemblyGenerator {
    /// The chains, by label identifier: mmCIF `label_asym_id`, or the PDB
    /// chain identifiers `REMARK 350` lists, which PDB chains take as labels.
    pub fn chains(&self) -> &[String] {
        &self.chains
    }

    /// The operations, in the order the source states them; each places one
    /// copy of the chains.
    pub fn operations(&self) -> &[AssemblyOperation] {
        &self.operations
    }
}

/// One operation of an assembly: a rotation, then a translation, from one
/// stated operator or the product of several.
#[derive(Debug, Clone)]
pub struct AssemblyOperation {
    pub(crate) operators: Vec<String>,
    pub(crate) rotation: Matrix3,
    /// In the canonical length unit.
    pub(crate) translation: Vector3,
}

impl AssemblyOperation {
    /// The identifiers of the operators it combines, in the order the source
    /// writes them; the rightmost applies first.
    pub fn operators(&self) -> &[String] {
        &self.operators
    }

    /// The operators' identifiers joined by dashes, such as `2` or `12-60`.
    pub fn name(&self) -> String {
        self.operators.join("-")
    }

    /// The rotation, applied before the translation. Each stated operator's
    /// matrix is made exactly orthonormal.
    pub const fn rotation(&self) -> Matrix3 {
        self.rotation
    }

    /// The translation.
    pub fn translation(&self) -> Quantity<Vector3> {
        Quantity::new(self.translation, CANONICAL_LENGTH_UNIT)
    }

    /// Whether it leaves every point where it is: an identity rotation and
    /// no translation, exactly as stated.
    pub fn is_identity(&self) -> bool {
        self.rotation == Matrix3::identity() && self.translation == Vector3::zero()
    }

    /// Whether it is finite and its rotation proper, within the tolerance
    /// reading allows a stated operator.
    pub(crate) fn is_rigid(&self) -> bool {
        let columns = self.rotation.columns();
        columns
            .iter()
            .chain([&self.translation])
            .all(|v| v.x.is_finite() && v.y.is_finite() && v.z.is_finite())
            && is_rotation(self.rotation, ROTATION_TOLERANCE)
    }

    /// Applies `self` after the rotation and translation given, in place.
    pub(crate) fn apply_after(&self, rotation: &mut Matrix3, translation: &mut Vector3) {
        let moved = self.rotation.transform_vector(*translation);
        *rotation = self.rotation.multiply(*rotation);
        *translation = Vector3::new(
            moved.x + self.translation.x,
            moved.y + self.translation.y,
            moved.z + self.translation.z,
        );
    }
}

/// Operations compare entry by entry, bit for bit, so an operation equals
/// itself and its decoded copy.
impl PartialEq for AssemblyOperation {
    fn eq(&self, other: &Self) -> bool {
        let bits = |rotation: Matrix3, translation: Vector3| {
            let [a, b, c] = rotation.columns();
            [a, b, c, translation].map(|v| [v.x.to_bits(), v.y.to_bits(), v.z.to_bits()])
        };
        self.operators == other.operators
            && bits(self.rotation, self.translation) == bits(other.rotation, other.translation)
    }
}

impl Eq for AssemblyOperation {}
